"""Tests for rendering projected ion-mobility cube faces."""

from importlib.util import find_spec
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestCubePlot(unittest.TestCase):
    def setUp(self):
        import wx
        from unidec.modules.plotting.plot3d import CubePlot

        app = wx.GetApp()
        if app is None:
            app = wx.App(False)
            self.addCleanup(app.Destroy)
        frame = wx.Frame(None)
        self.addCleanup(app.Yield)
        self.addCleanup(frame.Destroy)
        self.plot = CubePlot(frame)

    def draw_cube(self):
        self.plot.cubeplot(
            [0, 200], [50, 100, 200], [1, 2, 3, 4],
            np.arange(6).reshape(2, 3),
            np.arange(8).reshape(2, 4),
            np.arange(12).reshape(3, 4),
            xlab="Mass", ylab="Drift", zlab="Charge", cmap="viridis",
        )

    def test_draws_three_faces_with_axis_and_colorbar_labels(self):
        self.draw_cube()
        axes = self.plot.subplot1
        self.assertGreaterEqual(len(axes.collections), 3)
        self.assertEqual([text.get_text() for text in axes.texts[-3:]], ["Charge", "Mass", "Drift"])
        self.assertEqual([text.get_text() for text in self.plot.cbar.ax.get_yticklabels()], ["0", "%", "100"])
        self.assertEqual([grid.shape for grid in self.plot.isogrids()],
                         [(2, 3), (2, 3), (2, 4), (2, 4), (3, 4), (3, 4)])
        self.assertTrue(self.plot.flag)

    def test_tick_labels_follow_projected_coordinates_and_hide_endpoints(self):
        self.draw_cube()
        plot = self.plot
        axes = plot.figure.add_subplot()
        plot.xticloc = np.array([0., .2, .7, 1.])
        plot.yticloc = np.array([0., 1., 2.])
        plot.zticloc = np.array([0., 1.5, 3.])
        plot.isoticks(axes, "black")
        plot.isolabels([0, 50., 150., 200], [50, 120., 200], [1, 2.5, 4], axes, "black")
        self.assertEqual(len(axes.lines), 16)
        self.assertEqual([text.get_text() for text in axes.texts], ["50.0", "150", "120", "2"])
        for text, coordinate in zip(axes.texts, [(0, -.03, .8), (0, -.03, .3), (0, .5, 1.03), (.5, -.03, 0)]):
            np.testing.assert_allclose(text.get_position(), plot.isometric_projection(*coordinate)[:2, 0])

    def test_repaint_memory_error_leaves_cube_available(self):
        with patch.object(self.plot, "repaint", side_effect=MemoryError):
            self.draw_cube()
        self.assertTrue(self.plot.flag)
