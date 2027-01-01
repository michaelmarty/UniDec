"""Check wx plot animation controls with a manually driven timer."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestPlotAnimations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.plotting import PlotAnimations
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx, cls.plots, cls.config_type = wx, PlotAnimations, UniDecConfig
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.parent = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.parent.Destroy)
        self.config = self.config_type()
        self.config.initialize()
        self.config.peakplotthresh = 0.5
        self.data = [
            np.array([[100., 1.], [101., 5.], [102., 2.]]),
            np.array([[100., 2.], [101., 4.], [102., 15.]]),
        ]
        self.timer = Mock(side_effect=lambda *args, **kwargs: Mock())
        timers = patch.object(self.plots, "FuncAnimation", self.timer)
        timers.start()
        self.addCleanup(timers.stop)

    def make_window(self, **kwargs):
        window = self.plots.AnimationWindow(self.parent, kwargs.pop("data", self.data), **kwargs)
        return window

    def test_1d_play_pause_step_wrap_and_rescale(self):
        window = self.make_window()
        np.testing.assert_array_equal(window.datalist, self.data)
        axes = window.plot.subplot1
        self.assertEqual(window.xlabel, "m/z (Th)")
        self.assertEqual(window.yvals, [0, 1])
        self.timer.assert_called_once_with(window.plot.figure, window.update, interval=500)
        window.animation._start.assert_called_once()
        self.assertEqual(window.update(0), 0)
        self.assertEqual(window.pos, 0)
        axes.set_xlim(100., 101.)
        axes.set_ylim(0., 6.)
        window.playbutton.SetValue(True)
        window.on_play(None)
        self.assertEqual(window.update(0), 0)
        self.assertEqual(window.pos, 1)
        self.assertEqual(axes.get_title(), "1")
        np.testing.assert_array_equal(axes.lines[0].get_ydata(), self.data[1][:, 1])
        self.assertEqual(axes.get_xlim(), (100., 101.))
        self.assertEqual(axes.get_ylim(), (0., 6.))
        window.playbutton.SetValue(False)
        window.on_play(None)
        window.update(0)
        self.assertEqual(window.pos, 1)
        window.on_next(None)
        self.assertEqual(window.pos, 0)
        window.ctlautoscale.SetValue(True)
        window.on_back(None)
        self.assertEqual(window.pos, 1)
        self.assertGreaterEqual(axes.get_ylim()[1], 15.)
        self.assertGreaterEqual(axes.get_xlim()[1], 102.)

    def test_2d_contours_switch_frames_and_optionally_preserve_zoom(self):
        x, y = np.meshgrid(np.arange(100., 105.), np.arange(1., 5.), indexing="ij")
        grid = np.column_stack((x.ravel(), y.ravel(), (x - 99 + y).ravel()))
        alternate = grid.copy()
        alternate[:, 2] = grid[:, 2] ** 2
        window = self.make_window(data=[grid, alternate], config=self.config, mode="2D",
                                  yvals=["first", "second"], pksmode="CCS")
        self.assertTrue(window.ctlautoscale.GetValue())
        self.assertEqual(window.xlabel, "CCS")
        original_collections = tuple(window.plot.subplot1.collections)
        window.on_next(None)
        self.assertEqual(window.plot.subplot1.get_title(), "second")
        self.assertNotEqual(tuple(window.plot.subplot1.collections), original_collections)
        window.ctlautoscale.SetValue(False)
        window.plot.subplot1.set_xlim(101, 103)
        window.plot.subplot1.set_ylim(2, 3)
        window.on_back(None)
        self.assertEqual(window.plot.subplot1.get_title(), "first")
        self.assertEqual(window.plot.subplot1.get_xlim(), (101, 103))
        self.assertEqual(window.plot.subplot1.get_ylim(), (2, 3))

    def test_mz_overlay_filters_missing_ignored_and_below_threshold_peaks(self):
        tables = np.array([[[100., 1.], [101., 5.]], [[101., 4.], [102., 15.]]])
        displayed = SimpleNamespace(ignore=0, mztab=tables, mztab2=tables, color="blue", marker="o")
        empty = np.empty((2, 0, 2))
        missing = [
            SimpleNamespace(ignore=0, mztab=empty, mztab2=tables),
            SimpleNamespace(ignore=0, mztab=tables, mztab2=empty),
            SimpleNamespace(ignore=1),
        ]
        window = self.make_window(config=self.config, pks=SimpleNamespace(peaks=[displayed, *missing]))
        self.assertEqual(len(window.plot.subplot1.lines[-1].get_xdata()), 0)
        window.on_next(None)
        profile, markers = window.plot.subplot1.lines
        np.testing.assert_array_equal(profile.get_ydata(), [2., 4., 15.])
        np.testing.assert_array_equal(markers.get_xdata(), [102.])
        np.testing.assert_array_equal(markers.get_ydata(), [15.])

    def test_mass_overlay_uses_nearest_point_and_refreshes_each_frame(self):
        peaks = [
            SimpleNamespace(ignore=0, mass=101.8, color="green", marker="x"),
            SimpleNamespace(ignore=0, mass=101.1, color="red", marker="o"),
            SimpleNamespace(ignore=1),
        ]
        window = self.make_window(config=self.config, pks=SimpleNamespace(peaks=peaks), pksmode="mass")
        self.assertEqual(window.xlabel, "Mass (Da)")
        self.assertTrue(window.testkda)
        self.assertEqual(window.plot.subplot1.lines[-1].get_color(), "red")
        window.on_next(None)
        self.assertEqual(len(window.plot.subplot1.lines), 2)
        self.assertEqual(window.plot.subplot1.lines[-1].get_color(), "green")

    def test_rate_change_restarts_timer_and_plot_error_stops_it(self):
        window = self.make_window()
        previous = window.animation
        window.frslider.SetValue(175)
        window.update_framerate(None)
        previous._stop.assert_called_once_with()
        self.timer.assert_called_with(window.plot.figure, window.update, interval=175)
        window.animation._start.assert_called_once_with()
        with patch.object(window.plot, "repaint", side_effect=ValueError("drawing failed")):
            window.on_next(None)
        window.animation._stop.assert_called_once_with()
        window.animation._stop.reset_mock()
        window.on_close(None)
        window.animation._stop.assert_called_once_with()
        self.app.Yield()

    def test_close_still_destroys_window_when_timer_is_unavailable(self):
        window = self.make_window()
        window.animation = None
        window.on_close(None)
        self.app.Yield()
        self.assertFalse(window)

    def test_save_dialog_exports_every_frame_and_cancel_keeps_position(self):
        window = self.make_window()
        with TemporaryDirectory() as directory:
            path = Path(directory, "frame.png")
            with patch.object(self.plots.FileDialogs, "save_file_dialog", side_effect=[None, str(path)]):
                window.on_save_fig()
                self.assertEqual(window.pos, 0)
                self.assertEqual(list(Path(directory).iterdir()), [])
                window.on_save_fig()
            self.assertEqual(sorted(p.name for p in Path(directory).iterdir()), ["frame0.png", "frame1.png"])
            for frame_path in Path(directory).iterdir():
                self.assertEqual(frame_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
