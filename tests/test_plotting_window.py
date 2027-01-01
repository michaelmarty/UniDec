"""Exercise the embedded wx plot canvas, its actions, and event lifecycle."""

from contextlib import redirect_stdout
from importlib.util import find_spec
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from matplotlib import rc_context
import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestPlottingWindow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.plotting import PlottingWindow

        cls.wx, cls.window = wx, PlottingWindow
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)
        self.plot = self.window.PlottingWindowBase(self.frame)
        self.axes = self.plot.figure.add_subplot()
        self.plot.subplot1 = self.axes
        self.axes.plot([0, 2, 4], [1, 3, 5])
        keys = patch.object(self.wx, "GetKeyState", side_effect=lambda key: key in self.keys)
        self.keys = set()
        keys.start()
        self.addCleanup(keys.stop)

    def test_canvas_survives_each_plot_constructor_and_network_clear(self):
        for cls, is2d in ((self.window.Plot1d, False), (self.window.Plot2d, True), (self.window.PlotAny, True)):
            with self.subTest(cls=cls):
                plot = cls(self.frame, parent=self.frame, integrate=1, smash=2, swoop=True, figsize=(3, 4))
                self.assertIs(plot.figure.canvas, plot.canvas)
                self.assertIs(plot.canvas.GetParent(), plot)
                self.assertEqual(tuple(plot.figure.get_size_inches()), (3, 4))
                self.assertEqual((plot.is2d, plot.int, plot.smash, plot.swoop), (is2d, 1, 2, True))
                self.assertIs(plot.parent, self.frame)
        hybrid = self.window.PlotAny(self.frame)
        hybrid.plotrefreshtop([1, 2], [3, 4])
        self.assertEqual(len(hybrid.subplot1.lines), 1)
        network = self.window.NetworkFrame(self.frame)
        network.axes.plot([1, 2], [2, 4])
        original = network.axes
        network.clear_frame()
        self.assertNotIn(original, network.figure.axes)
        self.assertEqual(network.figure.axes, [network.axes])
        self.assertTrue(network.flag)

    def test_repaint_retains_zoom_and_rebuilds_each_selector(self):
        self.plot.repaint()
        self.plot.zoom.set_manual(1, 3)
        self.plot.zoom.set_manual_y(2, 4)
        self.plot.zoom.lflag = 1
        self.plot.repaint()
        self.assertEqual(self.axes.get_xlim(), (1, 3))
        self.assertEqual(self.axes.get_ylim(), (2, 4))
        self.assertEqual(self.plot.zoom.lflag, 1)
        self.plot.repaint(setupzoom=False)
        self.assertEqual(self.axes.get_xlim(), (1, 3))
        self.plot.repaint(resetzoom=True)
        self.assertEqual(self.axes.get_xlim(), (0, 4))
        self.assertEqual(self.plot.zoomvals[:2], [0, 4])
        for mode, cls in (("span", self.window.ZoomSpan), ("fixed_span", self.window.NoZoomSpan),
                          ("box", self.window.ZoomBox)):
            self.plot.setup_zoom([self.axes], mode, groups=[1])
            self.assertIsInstance(self.plot.zoom, cls)
            self.assertEqual(self.plot.zoom.lflag, 1)

    def test_empty_plot_can_repaint_before_axes_or_selector_exist(self):
        blank = self.window.PlottingWindowBase(self.frame)
        for setup in (True, False):
            blank.repaint(setupzoom=setup)
            self.assertIsNone(blank.zoom)
            self.assertIsNone(blank.zoomvals)
        self.plot.zoomvals = [1, 3, 2, 4]
        self.plot.repaint(setupzoom=False)
        self.assertEqual(self.axes.get_xlim(), (1, 3))
        self.assertEqual(self.axes.get_ylim(), (2, 4))
        self.plot.mouse_activate(None)
        self.assertTrue(self.plot.mouse_active)
        self.plot.mouse_inactivate(None)
        self.assertFalse(self.plot.mouse_active)

    def test_middle_click_figure_dialog_and_control_parameters(self):
        with patch.object(self.window.FileDialogs, "save_file_dialog", side_effect=[None, "spectrum.pdf"]),                 patch.object(self.plot, "save_figure") as save:
            self.plot.on_release(SimpleNamespace(button=1))
            self.plot.on_release(SimpleNamespace(button=3))
            self.plot.on_release(SimpleNamespace(button=2))
            save.assert_not_called()
            self.keys.add(self.wx.WXK_DOWN)
            self.plot.on_release(SimpleNamespace(button=1))
            save.assert_called_once_with("spectrum.pdf")

        self.keys = {self.wx.WXK_CONTROL}
        with patch.object(self.window, "DoubleInputDialog") as create, rc_context():
            dialog = create.return_value
            dialog.ShowModal.side_effect = [self.wx.ID_CANCEL, self.wx.ID_OK, self.wx.ID_OK]
            middle = SimpleNamespace(button=2)
            self.plot.on_release(middle)
            dialog.value, dialog.value2 = "lines.markersize", "8"
            self.plot.on_release(middle)
            self.assertEqual(self.window.rcParams["lines.markersize"], 8)
            dialog.value, dialog.value2 = "aspect", "equal"
            self.plot.on_release(middle)
            self.assertEqual(self.axes.get_aspect(), 1)

    def test_axis_range_dialogs_validate_and_cancel_without_changing_limits(self):
        self.plot.repaint()
        for key, read_limits in ((self.wx.WXK_ALT, self.axes.get_xlim), (self.wx.WXK_SHIFT, self.axes.get_ylim)):
            self.keys = {key}
            middle = SimpleNamespace(button=2)
            initial = read_limits()
            with patch.object(self.window, "DoubleInputDialog") as create:
                dialog = create.return_value
                dialog.ShowModal.side_effect = [self.wx.ID_CANCEL, self.wx.ID_OK, self.wx.ID_OK]
                self.plot.on_release(middle)
                self.assertEqual(read_limits(), initial)
                dialog.value, dialog.value2 = "bad", "3.5"
                with redirect_stdout(io.StringIO()) as log:
                    self.plot.on_release(middle)
                self.assertIn("Error converting string to float", log.getvalue())
                self.assertEqual(read_limits(), initial)
                dialog.value = "1.5"
                self.plot.on_release(middle)
                self.assertEqual(read_limits(), (1.5, 3.5))

    def test_label_shortcuts_with_and_without_active_selector(self):
        for key, button in ((self.wx.WXK_ALT, 1), (self.wx.WXK_SPACE, 2)):
            self.keys = {key}
            event = SimpleNamespace(button=button)
            self.plot.zoom = None
            with redirect_stdout(io.StringIO()) as log:
                self.plot.on_release(event)
            self.assertIn("Could not switch on labels", log.getvalue())
            self.plot.repaint()
            self.assertEqual(self.plot.zoom.lflag, 0)
            self.plot.on_release(event)
            self.assertEqual(self.plot.zoom.lflag, 1)

    def test_export_shortcuts_write_data_and_copy_a_real_bitmap(self):
        with TemporaryDirectory() as directory:
            path = str(Path(directory) / "spectrum.txt")
            with patch.object(self.window.FileDialogs, "save_file_dialog", side_effect=[None, path]) as dialog:
                self.plot.on_key(SimpleNamespace(key="escape"))
                with redirect_stdout(io.StringIO()) as log:
                    self.plot.on_key(SimpleNamespace(key="ctrl+u"))
                self.assertIn("Data object empty", log.getvalue())
                dialog.assert_not_called()
                self.plot.data = np.array([[1, 4], [2, 5]])
                self.plot.on_key(SimpleNamespace(key="ctrl+u"))
                self.assertFalse(Path(path).exists())
                self.plot.on_key(SimpleNamespace(key="ctrl+u"))
                np.testing.assert_allclose(np.loadtxt(path), self.plot.data)

        with patch.object(self.wx, "TheClipboard") as clipboard,                 patch.object(self.window.os, "remove", wraps=self.window.os.remove) as remove:
            clipboard.Open.side_effect = [False, True]
            self.plot.on_key(SimpleNamespace(key="ctrl+c"))
            clipboard.SetData.assert_not_called()
            self.plot.on_key(SimpleNamespace(key="ctrl+c"))
            bitmap = clipboard.SetData.call_args.args[0].GetBitmap()
            self.assertTrue(bitmap.IsOk())
            self.assertGreater(bitmap.GetWidth(), 100)
            clipboard.Close.assert_called_once_with()
            self.assertEqual(remove.call_count, 2)
            for call in remove.call_args_list:
                self.assertFalse(Path(call.args[0]).exists())

    def test_resize_coalesces_valid_sizes_and_ignores_stale_or_destroyed_windows(self):
        self.plot.active_size = self.wx.Size(300, 200)
        with patch.object(self.plot, "GetSize") as size, patch.object(self.wx, "CallAfter") as schedule:
            for dimensions, enabled in (((300, 200), 1), ((400, 240), 0), ((99, 240), 1), ((400, 99), 1)):
                self.plot.resize = enabled
                size.return_value = self.wx.Size(*dimensions)
                self.plot.size_handler()
            schedule.assert_not_called()
            for dimensions in ((350, 240), (460, 280)):
                size.return_value = self.wx.Size(*dimensions)
                self.plot.size_handler()
            schedule.assert_called_once_with(self.plot._apply_pending_resize)
        with patch.object(self.wx, "CallAfter"):
            schedule.call_args.args[0]()
        self.assertEqual(tuple(self.plot.active_size), (460, 280))
        self.assertEqual(tuple(self.plot.canvas.GetSize()), (460, 280))
        np.testing.assert_allclose(self.plot.figure.get_size_inches() * self.plot.figure.dpi, [460, 280])
        with patch.object(self.plot, "set_resize") as resize:
            self.plot._apply_pending_resize()
            self.plot._pending_size = self.plot.active_size
            self.plot._apply_pending_resize()
            with patch.object(self.plot, "IsBeingDeleted", return_value=True):
                self.plot._apply_pending_resize()
            with patch.object(self.plot, "IsBeingDeleted", side_effect=RuntimeError("window deleted")):
                self.plot._apply_pending_resize()
            resize.assert_not_called()
        self.plot.on_idle(None)
        self.plot.resize = 0
        self.plot.on_size(None)
        self.assertFalse(self.plot.resizeflag)
        self.plot.resize = 1
        self.plot.on_size(None)
        self.assertTrue(self.plot.resizeflag)
        self.plot.on_idle(None)
        self.assertFalse(self.plot.resizeflag)
