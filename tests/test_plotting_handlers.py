"""Regression tests for span selection and figure export."""

from importlib.util import find_spec
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
import numpy as np

from tests._test_support import has_gui_display
from unidec.modules.plotting.NoZoomSpan import NoZoomSpan
from unidec.modules.plotting.PlotBase import PlotBase
from unidec.modules.plotting.ZoomSpan import ZoomSpan


class TestSpanHandlers(unittest.TestCase):
    def setUp(self):
        figure = Figure()
        self.canvas = FigureCanvasAgg(figure)
        self.axes = figure.add_subplot()
        self.axes.plot(range(5), [0, 4, 16, 36, 64])
        self.parent = Mock()
        self.onselect = Mock()
        self.onmove = Mock()

    def make_span(self, span_type, **kwargs):
        span = span_type([self.axes], self.onselect, parent=self.parent, useblit=True,
                         onmove_callback=self.onmove, **kwargs)
        self.canvas.draw()
        self.assertIsNotNone(span.background)
        return span

    def event(self, x, button=1, outside=False):
        return SimpleNamespace(xdata=x, ydata=None, button=button,
                               inaxes=None if outside else self.axes)

    def test_standard_span_filters_buttons_and_autoscales_y(self):
        span = self.make_span(ZoomSpan, minspan=3)
        label = self.axes.text(4, 60, "label")
        self.assertIsNone(span.press(self.event(3, button=3)))
        self.assertIsNone(span.pressv)

        self.assertIs(span.press(self.event(3)), False)
        self.assertTrue(span.rect[0].get_visible())
        self.assertIs(span.onmove(self.event(0.5)), False)
        self.parent.on_newxy.assert_called_once_with(0.5, None)
        self.onmove.assert_called_once_with(0.5, 3, [0], 0, 0)
        self.assertEqual(span.rect[0].get_x(), 0.5)
        self.assertEqual(span.rect[0].get_width(), 2.5)
        self.assertIsNone(span.release(self.event(0.5)))
        self.onselect.assert_not_called()

        span.press(self.event(3.5))
        self.assertIs(span.release(self.event(0.5)), False)
        self.assertEqual(self.axes.get_xlim(), (0.5, 3.5))
        self.assertEqual(self.axes.get_ylim(), (4, 36))
        self.onselect.assert_called_once_with(0.5, 3.5, [0], 0, 0)
        self.assertFalse(span.rect[0].get_visible())
        self.assertFalse(label.get_visible())
        self.assertIsNone(span.pressv)

        span.press(self.event(2))
        span.release(self.event(2))
        self.assertEqual(self.axes.get_xlim(), (0, 4))
        self.assertEqual(self.axes.get_ylim(), (0, 64 * 1.03))
        self.assertTrue(label.get_visible())

    def test_fixed_span_dispatches_scans_and_zooms_x_only(self):
        span = self.make_span(NoZoomSpan, minspan=0, zoombutton=3)
        self.assertEqual(span.rect[0].get_edgecolor(), to_rgba("blue", 0.2))
        original_x = self.axes.get_xlim()
        original_y = self.axes.get_ylim()

        span.press(self.event(3))
        span.onmove(self.event(1))
        self.onmove.assert_called_once_with(1, 3, [4], 0, 0)
        self.assertIs(span.release(self.event(None, outside=True)), False)
        self.parent.on_scans_selected.assert_called_once_with(1, 3)
        self.assertEqual(self.axes.get_xlim(), original_x)
        self.assertEqual(self.axes.get_ylim(), original_y)

        span.press(self.event(2))
        self.assertIsNone(span.release(self.event(2)))
        self.parent.on_scans_selected.assert_called_with(2, 2)
        self.assertEqual(span.rect[0].get_width(), 0.01)

        span.press(self.event(1, button=3))
        self.assertIs(span.release(self.event(3, button=3)), False)
        self.assertEqual(self.axes.get_xlim(), (1, 3))
        self.assertEqual(self.axes.get_ylim(), original_y)
        self.assertEqual(self.parent.on_scans_selected.call_count, 2)
        self.onselect.assert_not_called()

        span.press(self.event(2, button=3))
        span.release(self.event(2, button=3))
        self.assertEqual(self.axes.get_xlim(), (0, 4))
        self.assertEqual(self.axes.get_ylim(), (0, 64 * 1.03))


class TestPlotBaseExport(unittest.TestCase):
    def test_programmatic_save_filters_options_and_skips_missing_path(self):
        plot = PlotBase()
        with patch.object(plot.figure, "savefig") as savefig:
            self.assertIsNone(plot.on_save_fig(None, None))
            savefig.assert_not_called()
            plot.on_save_fig(None, "default.svg")
            savefig.assert_called_once_with("default.svg", transparent=True, dpi=None)
            plot.on_save_fig(None, "custom.png", transparent=False, dpi=120, bbox_inches="tight")
            savefig.assert_called_with("custom.png", transparent=False, dpi=120)

        output = io.BytesIO()
        with rc_context({"savefig.format": "png"}):
            plot.on_save_fig(None, output)
        self.assertTrue(output.getvalue().startswith(b"\x89PNG\r\n\x1a\n"))


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestPlottingWindowHandlers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.plotting import PlottingWindow

        cls.wx = wx
        cls.plotting = PlottingWindow
        cls.app = wx.App(False)
        cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.frame.Destroy)
        self.plot = self.plotting.PlottingWindowBase(self.frame)

    def test_fixed_span_posts_scan_event_to_bound_handler(self):
        axes = self.plot.figure.add_subplot()
        axes.plot(range(5), range(5))
        selection = Mock()
        self.plot.Bind(self.plot.EVT_SCANS_SELECTED, selection)
        self.plot.setup_zoom([axes], "fixed_span")
        self.plot.zoom.press(SimpleNamespace(xdata=3, inaxes=axes, button=1))
        self.plot.zoom.release(SimpleNamespace(xdata=1, inaxes=axes, button=1))
        selection.assert_called_once()
        event = selection.call_args.args[0]
        self.assertEqual((event.smin, event.smax, event.GetId()), (1, 3, self.plot.GetId()))

    def test_window_save_dialog_and_direct_export(self):
        with patch.object(self.plotting.FileDialogs, "save_file_dialog", side_effect=(None, "plot.pdf")) as dialog:
            with patch.object(self.plot, "save_figure") as save:
                self.plot.on_save_fig_dialog(None)
                self.plot.on_save_fig(None, None)
                save.assert_not_called()
                self.plot.on_save_fig_dialog(None)
                save.assert_called_once_with("plot.pdf")
                self.plot.on_save_fig(None, "plot.svg", transparent=False, dpi=72)
                save.assert_called_with("plot.svg", transparent=False, dpi=72)
            self.assertEqual(dialog.call_count, 2)

    def make_fft_window(self, multiple, directory=None):
        from unidec.metaunidec import metafft
        from unidec.modules import fft_window

        data = np.array([[100., 1.], [110., 4.], [120., 2.]])
        window_class = metafft.FFTWindow if multiple else fft_window.FFTWindow
        with patch.object(window_class, "makeplot"):
            window = window_class(self.frame, [data, data] if multiple else data, directory=directory)
        self.addCleanup(window.Destroy)
        return window

    def click_menu(self, window, item):
        event = self.wx.CommandEvent(self.wx.EVT_MENU.typeId, item.GetId())
        self.assertTrue(window.GetEventHandler().ProcessEvent(event))

    def test_fft_save_menus_export_populated_plots_as_png_and_pdf(self):
        for multiple in (False, True):
            with self.subTest(multiple=multiple), TemporaryDirectory() as directory:
                window = self.make_fft_window(multiple, directory)
                plots = (window.plot1, window.plot2, window.plot3, window.plot4)
                for plot in plots:
                    plot.figure.add_subplot().plot([1, 2], [3, 4])
                menu = window.GetMenuBar().GetMenu(0)
                items = {item.GetItemLabelText(): item for item in menu.GetMenuItems()}
                for extension, inactive, signature in (
                        ("png", 2, b"\x89PNG\r\n\x1a\n"), ("pdf", 3, b"%PDF-")):
                    for index, plot in enumerate(plots, start=1):
                        plot.flag = index != inactive
                    self.click_menu(window, items[f"Save Figures as {extension.upper()}"])
                    paths = sorted(Path(directory).glob(f"*.{extension}"))
                    self.assertEqual([path.name for path in paths],
                                     [f"FFTFigure{i}.{extension}" for i in range(1, 5) if i != inactive])
                    for path in paths:
                        with path.open("rb") as stream:
                            self.assertEqual(stream.read(len(signature)), signature)

    def test_fft_add_line_menu_draws_and_repaints_only_for_numeric_input(self):
        from unidec.modules import miscwindows

        for multiple in (False, True):
            with self.subTest(multiple=multiple):
                window = self.make_fft_window(multiple)
                plot = window.plot2
                axes = plot.figure.add_subplot()
                plot.subplot1 = axes
                axes.set_xlim(103, 117)
                dialog = Mock()
                with patch.object(miscwindows, "SingleInputDialog", return_value=dialog) as create, \
                        patch.object(plot, "repaint", wraps=plot.repaint) as repaint:
                    for value in ("750.5", "760", "bad input", None):
                        dialog.value = value
                        self.click_menu(window, window.menuaddline)
                    create.assert_called_with(window)
                    self.assertEqual(create.call_count, 4)
                    dialog.initialize_interface.assert_called_with(title="Add Line", message="Add Line at Value: ")
                    self.assertEqual(dialog.ShowModal.call_count, 4)
                    self.assertEqual(repaint.call_count, 2)
                self.assertEqual(len(axes.lines), 2)
                for line, value in zip(axes.lines, (750.5, 760.)):
                    np.testing.assert_array_equal(line.get_xdata(), [103, 117])
                    np.testing.assert_array_equal(line.get_ydata(), [value, value])
                    self.assertEqual(line.get_color(), plot.tickcolor)
                self.assertEqual(axes.get_xlim(), (103, 117))
