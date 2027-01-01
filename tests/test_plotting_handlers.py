"""Regression tests for span selection and figure export."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import assert_figure_exports, has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestPlottingWindowHandlers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.plotting import PlottingWindow

        cls.wx = wx
        cls.plotting = PlottingWindow
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)
        self.plot = self.plotting.PlottingWindowBase(self.frame)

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
                for extension, inactive in (("png", 2), ("pdf", 3)):
                    for index, plot in enumerate(plots, start=1):
                        plot.flag = index != inactive
                    self.click_menu(window, items[f"Save Figures as {extension.upper()}"])
                    paths = sorted(Path(directory).glob(f"*.{extension}"))
                    self.assertEqual([path.name for path in paths],
                                     [f"FFTFigure{i}.{extension}" for i in range(1, 5) if i != inactive])
                    assert_figure_exports(self, directory, [path.stem for path in paths], (extension,))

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
