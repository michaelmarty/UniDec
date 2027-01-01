"""Cover shared wx frame layout, event routing, and figure export."""

from importlib.util import find_spec
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, call, patch

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMainwindowBase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.gui_elements import mainwindow_base
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx = wx
        cls.module = mainwindow_base
        cls.config_type = UniDecConfig
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.config = self.config_type()
        self.config.iconfile = None
        self.presenter = Mock(eng=SimpleNamespace(version="1.2.3"))
        self.frame = self.make_frame()
        self.frame._setup_status_bar()

    def make_frame(self, **kwargs):
        with patch.object(self.module.os.path, "isfile", return_value=False):
            frame = self.module.MainwindowBase(self.presenter, "Shared window", self.config, **kwargs)
        self.addCleanup(self.destroy, frame)
        return frame

    def destroy(self, frame):
        if frame and not frame.IsBeingDeleted():
            frame.Destroy()
        self.app.Yield()

    def test_icon_from_config_and_unreadable_explicit_icon(self):
        wx = self.wx
        filename = str(Path(self.module.__file__).resolve().parents[2] / "bin" / "logo.ico")
        self.config.iconfile = filename
        frame = self.module.MainwindowBase(self.presenter, "Config icon", self.config)
        self.addCleanup(self.destroy, frame)
        self.assertEqual(frame.icon_path, os.path.abspath(filename))
        with patch.object(wx, "Icon", side_effect=OSError("invalid icon")) as icon:
            frame = self.module.MainwindowBase(self.presenter, "Explicit icon", self.config, iconfile=filename)
            self.addCleanup(self.destroy, frame)
        icon.assert_called_once_with(filename, wx.BITMAP_TYPE_ANY)
        self.assertIsNone(frame.icon_path)
        self.assertIsNone(self.frame.icon_path)

    def test_auto_layout_uses_display_width_and_preserves_explicit_choice(self):
        cases = (
            (3600, 1000, 0, 2000), (2200, 1000, 0, 1500),
            (1800, 1000, 0, 1200), (1500, 1000, 0, 1000),
            (1000, 1000, 0, 800), (999, 1000, 1, 800),
            (999, 900, 0, 800),
        )
        for width, cutoff, tabbed, window_width in cases:
            with self.subTest(width=width, cutoff=cutoff):
                self.config.figsize = (3, 2)
                self.frame.displaysize = (width, 800)
                self.assertEqual(self.frame._setup_spectrum_layout(None, cutoff), window_width)
                self.assertEqual(self.frame.tabbed, tabbed)
        for explicit in (0, 1):
            self.assertIsNone(self.frame._setup_spectrum_layout(explicit, 1000))
            self.assertEqual(self.frame.tabbed, explicit)

    def test_scrolled_spectrum_windows_fit_the_plot_panel_on_linux(self):
        from unidec.modules.gui_elements.CDWindow import CDMainwindow, MyFileDropTarget
        from unidec.modules.mainwindow import Mainwindow

        layout = self.module.MainwindowBase._setup_spectrum_layout

        def linux_layout(frame, tabbed, tabbed_below):
            frame.system = "Linux"
            return layout(frame, tabbed, tabbed_below)

        for frame_type in (Mainwindow, CDMainwindow):
            with self.subTest(frame=frame_type.__name__):
                config = self.config_type()
                config.initialize_system_paths()
                if frame_type is CDMainwindow:
                    config.cdms_defaults()
                presenter = Mock(eng=Mock(version="1.2.3"), recent_files=[])
                with (
                    patch.object(self.module.MainwindowBase, "_setup_spectrum_layout", linux_layout),
                    patch.object(self.module.MainwindowBase, "launch"),
                ):
                    frame = frame_type(presenter, "Scrolled plots", config, tabbed=0)
                self.addCleanup(self.destroy, frame)
                self.assertEqual(frame.tabbed, 0)
                self.assertIs(frame.splitterwindow.GetWindow1(), frame.plotpanel)
                self.assertGreater(frame.plotpanel.GetSizer().GetMinSize().height, 0)

        with (
            patch("unidec.modules.gui_elements.file_drop.os.path.isdir", return_value=True),
            patch("builtins.print") as output,
        ):
            MyFileDropTarget(self.frame).OnDropFiles(0, 0, ["first.raw", "second.raw"])
        output.assert_called_once_with("Error: Is Directory")
        self.presenter.on_batch.assert_not_called()
        self.presenter.on_batch_raw.assert_not_called()

    def test_im_mode_leaves_other_notebook_sections_alone(self):
        from unidec.modules.IM_mainwindow import IMMainwindow

        notebook = self.wx.Notebook(self.frame)
        panel = self.wx.Panel(notebook)
        notebook.AddPage(panel, "Existing page")
        IMMainwindow.add_mode_tabs(self.frame, notebook, "other", {})
        self.assertEqual(notebook.GetPageCount(), 1)
        self.assertEqual(notebook.GetPageText(0), "Existing page")

    def test_spectrum_drop_routes_single_files_and_batches(self):
        from unidec.modules.gui_elements.file_drop import BatchSpectrumFileDropTarget, SpectrumFileDropTarget

        with TemporaryDirectory() as directory:
            root = Path(directory)
            raw = root / "directory.raw"
            raw.mkdir()
            text = str(root / "spectrum.txt")
            raw_file = str(root / "file.raw")
            state = str(root / "state.zip")
            for name in ("conf.dat", "sample_conf.dat"):
                config = str(root / name)
                with self.subTest(config=name):
                    target = SpectrumFileDropTarget(self.frame)
                    target.OnDropFiles(0, 0, [config])
                    self.presenter.import_config.assert_called_once_with(config)
                    self.presenter.reset_mock()

            for files, expected in (
                ([str(raw)], call.on_raw_open(0, str(raw))),
                ([state], call.on_load_state(0, state)),
                ([text], call.on_open_file("spectrum.txt", directory)),
                ([raw_file], call.on_open_file("file.raw", directory)),
                ([str(raw), str(root / "second.raw")],
                 call.on_batch_raw(0, [str(raw), str(root / "second.raw")], clip=False)),
                ([text, raw_file], call.on_batch(batchfiles=[text, raw_file])),
                ([], None),
            ):
                with self.subTest(files=files):
                    target = BatchSpectrumFileDropTarget(self.frame)
                    target.OnDropFiles(0, 0, files)
                    self.assertEqual(self.presenter.mock_calls, [expected] if expected else [])
                    self.presenter.reset_mock()

            files = [text, raw_file]
            with patch("builtins.print") as output:
                SpectrumFileDropTarget(self.frame).OnDropFiles(0, 0, files)
            output.assert_called_once_with("Error in file drop", files)
            self.assertEqual(self.presenter.mock_calls, [])

    def test_cd_menu_routes_intensity_scale(self):
        from unidec.modules.gui_elements.CDMenu import CDMenu

        self.config.initialize_system_paths()
        self.config.cdms_defaults()
        self.presenter.recent_files = []
        self.frame.tabbed = 0
        menu = CDMenu(self.frame, self.config, self.presenter, tabbed=0)
        self.frame.SetMenuBar(menu.menuBar)
        for event_id, scale in ((501, "Linear"), (502, "Logarithmic"), (503, "Square Root")):
            self.assertTrue(self.frame.ProcessEvent(self.wx.CommandEvent(self.wx.EVT_MENU.typeId, event_id)))
            self.assertEqual(self.config.intscale, scale)
        self.assertEqual(self.presenter.on_replot.call_args_list, [call(), call(), call()])

        with patch.object(self.wx, "MessageBox") as message:
            menu.on_reset(None)
        message.assert_called_once_with("Reset to Factory Default", "Info", self.wx.OK | self.wx.ICON_INFORMATION)

    def test_chrom_window_uses_engine_config_and_routes_plot_and_drop_events(self):
        from unidec.modules.gui_elements.ChromWindow import ChromDropTarget, ChromWindow

        self.config.initialize_system_paths()
        self.presenter.eng = Mock(version="1.2.3", config=self.config, dia_ptcr_enabled=False)
        self.presenter.recent_files = []
        frame = ChromWindow(self.presenter, "Chromatogram")
        self.addCleanup(self.destroy, frame)
        self.assertIs(frame.config, self.config)

        with (
            patch.object(frame, "reset_zoom") as reset_zoom,
            patch.multiple(frame, **{name: Mock() for name in ("plot1", "plot2", "plot7", "plot3", "plot5")}),
        ):
            frame.clear_plots()
            for name in ("plot1", "plot2", "plot7", "plot3", "plot5"):
                getattr(frame, name).clear_plot.assert_called_once_with()
            reset_zoom.assert_called_once_with()
        frame.on_motion(1.25, 2.5)
        self.assertEqual(frame.GetStatusBar().GetStatusText(6), "x=1.2500 y=2.50")
        with patch.object(frame, "SetStatusText", side_effect=RuntimeError("window closing")) as status:
            frame.on_motion(1.25, 2.5)
            status.assert_called_once_with("x=1.2500 y=2.50", number=6)

        target = frame.panel.GetDropTarget()
        self.assertIsInstance(target, ChromDropTarget)
        self.presenter.reset_mock()
        for files, expected in (
            (["conf.dat"], call.import_config("conf.dat")),
            (["sample_conf.dat"], call.import_config("sample_conf.dat")),
            (["sample.mzML"], call.open_file("sample.mzML")),
            (["one.mzML", "two.mzML"], call.batch_run(["one.mzML", "two.mzML"])),
            ([], None),
        ):
            with self.subTest(files=files):
                target.OnDropFiles(0, 0, files)
                self.assertEqual(self.presenter.mock_calls, [expected] if expected else [])
                self.presenter.reset_mock()

    def test_meta_window_chooses_plot_sizes_and_honors_an_explicit_layout(self):
        from unidec.metaunidec.mudview import Mainwindow

        self.config.initialize_system_paths()
        self.presenter.eng = Mock(version="1.2.3", dia_ptcr_enabled=False)
        self.presenter.recent_files = []
        for width, tabbed, expected_tabbed in (
            (1599, None, 1),
            (1600, None, 0),
            (1800, None, 0),
            (2100, None, 0),
            (3600, None, 0),
            (1200, 0, 0),
        ):
            with (
                self.subTest(width=width, tabbed=tabbed),
                patch.object(self.wx, "GetDisplaySize", return_value=(width, 900)),
                patch.object(Mainwindow, "launch"),
            ):
                frame = Mainwindow(self.presenter, "MetaUniDec", self.config, tabbed=tabbed)
                try:
                    self.assertEqual(frame.tabbed, expected_tabbed)
                finally:
                    self.destroy(frame)

    def test_meta_drop_routes_projects_csv_and_spectra(self):
        from unidec.metaunidec.mudview import MyFileDropTarget

        target = MyFileDropTarget(self.frame)
        for files, expected in (
            (["project.hdf5"], call.open_file("project.hdf5")),
            (["samples.csv"], call.open_csv("samples.csv")),
            (["a.txt", "b.txt"], call.add_files(["a.txt", "b.txt"])),
        ):
            with self.subTest(files=files):
                target.OnDropFiles(0, 0, files)
                self.assertEqual(self.presenter.mock_calls, [expected])
                self.presenter.reset_mock()

    def test_unidec_menu_routes_intensity_scale(self):
        from unidec.modules.gui_elements.ud_menu import main_menu

        self.config.initialize_system_paths()
        self.presenter.eng = Mock(version="1.2.3")
        self.presenter.recent_files = []
        self.frame.tabbed = 0
        menu = main_menu(self.frame, self.config, self.presenter, tabbed=0)
        self.frame.SetMenuBar(menu.menuBar)
        for event_id, scale in ((502, "Logarithmic"), (503, "Square Root"), (501, "Linear")):
            self.assertTrue(self.frame.ProcessEvent(self.wx.CommandEvent(self.wx.EVT_MENU.typeId, event_id)))
            self.assertEqual(self.config.intscale, scale)

    def test_splitters_control_layout_and_resizing(self):
        wx, frame = self.wx, self.frame
        outer, inner, peaks, controls = frame._create_splitters(70)
        self.assertIs(inner.GetWindow1(), peaks)
        self.assertIs(inner.GetWindow2(), controls)
        frame._set_splitter_sash_behavior(outer, inner)
        self.assertEqual([pane.GetMinimumPaneSize() for pane in (outer, inner)], [20, 20])
        self.assertEqual([pane.GetSashGravity() for pane in (outer, inner)], [0.99, 0.5])
        frame.controls = wx.Panel(controls, size=(80, 60))
        frame._layout_controls(controls)
        self.assertIs(controls.GetSizer().GetItem(0).GetWindow(), frame.controls)
        self.assertEqual(frame.GetStatusBar().GetFieldsCount(), 7)

        frame.plotpanel = wx.Panel(outer, size=(201, 100))
        plot = wx.Panel(frame.plotpanel)
        frame.resize_plots()
        self.assertEqual(plot.GetMinSize(), wx.Size(100, -1))
        outer.SplitVertically(frame.plotpanel, inner)
        frame._layout_splitter(outer)
        self.assertIs(frame.GetSizer().GetItem(0).GetWindow(), outer)
        for layout, owner, child, panel in ((frame._layout_controls, controls, frame.controls, controls),
                                            (frame._layout_splitter, frame, outer, outer)):
            owner.GetSizer().Detach(child)
            with patch.object(wx.BoxSizer, "Fit", autospec=True) as fit:
                layout(panel, fit=False)
                fit.assert_not_called()

    def test_scrolling_layout_platform_paths_and_delayed_resize(self):
        wx, frame = self.wx, self.frame
        for system, existing, expected_fit in (("Linux", None, 1), ("Linux", True, 0), ("Windows", None, 0)):
            with self.subTest(system=system, existing=existing):
                frame.system = system
                frame.plotpanel = existing
                panel = self.module.scrolled.ScrolledPanel(frame)
                sizer = wx.BoxSizer(wx.VERTICAL)
                sizer.Add(wx.Panel(panel, size=(100, 100)))
                with patch.object(sizer, "Fit", wraps=sizer.Fit) as fit:
                    frame._layout_scrolling_plots(panel, sizer)
                self.assertIs(panel.GetSizer(), sizer)
                self.assertEqual(fit.call_count, expected_fit)
                frame.plotpanel = panel
                with patch.object(panel, "SetFocus") as focus:
                    panel.GetEventHandler().ProcessEvent(wx.FocusEvent(wx.EVT_SET_FOCUS.typeId))
                focus.assert_called_once_with()
        with patch.object(frame, "resize", wraps=frame.resize) as resize:
            frame.onIdle(None)
            resize.assert_not_called()
            frame.onResize(None)
            self.assertTrue(frame.resizeflag)
            frame.onIdle(None)
            self.assertFalse(frame.resizeflag)
            resize.assert_called_once_with()

    def test_switch_layout_replaces_plot_panel_in_splitter_or_sizer(self):
        wx = self.wx
        for split in (True, False):
            with self.subTest(split=split):
                frame = self.make_frame()
                parent = wx.SplitterWindow(frame, size=(400, 200)) if split else wx.Panel(frame)
                frame.tabbed = False
                previous = frame.plotpanel = wx.Panel(parent)
                if split:
                    other = wx.Panel(parent)
                    parent.SplitVertically(previous, other)
                else:
                    sizer = wx.BoxSizer(wx.HORIZONTAL)
                    parent.SetSizer(sizer)
                    sizer.Add(previous, 1, wx.EXPAND)
                menu = wx.Menu()
                self.addCleanup(menu.Destroy)
                item = menu.Append(wx.ID_ANY, "Plots")
                frame.menu = SimpleNamespace(menufliptabbed=item)
                with patch.object(frame, "_create_plot_panel", create=True,
                                  side_effect=lambda owner: wx.Notebook(owner) if frame.tabbed else wx.Panel(owner)) as create:
                    frame.set_plot_layout(False)
                    create.assert_not_called()
                    frame.set_plot_layout(True)
                    self.assertIsInstance(frame.plotpanel, wx.Notebook)
                    self.assertEqual(item.GetItemLabelText(), "Switch to Single Plot Window")
                    frame.set_plot_layout(False)
                    self.assertNotEqual(frame.plotpanel, previous)
                    self.assertEqual(item.GetItemLabelText(), "Switch to Tabbed Plots Mode")
                if split:
                    self.assertIs(parent.GetWindow1(), frame.plotpanel)
                    self.assertIs(parent.GetWindow2(), other)
                else:
                    self.assertIs(sizer.GetItem(0).GetWindow(), frame.plotpanel)

    def test_shortcuts_and_peak_events_dispatch_to_presenter(self):
        from unidec.modules.gui_elements.peaklistsort import PeakListCtrlPanel

        wx, frame = self.wx, self.frame
        shortcut = wx.NewIdRef()
        custom = Mock()
        frame.setup_shortcuts([["A", custom, shortcut]])
        self.assertTrue(frame.GetAcceleratorTable().IsOk())
        for identifier, handler in ((shortcut, custom), (frame.defaultshortcuts[0][2], self.presenter.open_most_recent)):
            event = wx.CommandEvent(wx.EVT_MENU.typeId, int(identifier))
            self.assertTrue(frame.GetEventHandler().ProcessEvent(event))
            handler.assert_called_once_with(event)

        for meta in (False, True):
            frame.peakpanel = panel = PeakListCtrlPanel(frame)
            frame.bind_peakpanel(meta)
            routes = (
                ("DELETE_SELECTION_2", "on_delete"),
                ("CHARGE_STATE", "on_charge_states_mud" if meta else "on_charge_states"),
                ("DIFFERENCES", "on_differences"), ("MASSES", "on_label_masses"),
                ("AREAS", "on_label_integral"), ("NAMES", "on_label_names"), ("COLOR_PEAKS", "on_color_peaks"),
            )
            for event_name, handler in routes:
                event = wx.CommandEvent(getattr(panel, "EVT_" + event_name).typeId, panel.GetId())
                event.SetEventObject(panel)
                self.assertTrue(panel.GetEventHandler().ProcessEvent(event))
                getattr(self.presenter, handler).assert_called_with(event)

    def test_controls_cursor_clear_open_and_close_commands(self):
        frame = self.frame
        frame.controls, frame.menu, frame.peakpanel = Mock(), Mock(), Mock()
        frame.import_config_to_gui()
        frame.export_gui_to_config()
        frame.on_defaults(None)
        self.assertEqual(frame.controls.mock_calls, [call.import_config_to_gui(), call.export_gui_to_config()])
        frame.menu.on_defaults.assert_called_once_with(None)
        plot = Mock()
        zoom_only = Mock(spec=["reset_zoom", "cursor_callback"])
        frame.plots = [plot, zoom_only]
        frame.bind_plot_cursor()
        for current in frame.plots:
            self.assertEqual(current.cursor_callback, frame.on_motion)
        plot.cursor_callback(12.345, 6.789)
        expected = "x=12.35 y=6.79"
        self.assertEqual(frame.GetStatusBar().GetStatusText(6), expected)
        for point in ((None, 1), (1, None), ("invalid", 1)):
            plot.cursor_callback(*point)
            self.assertEqual(frame.GetStatusBar().GetStatusText(6), expected)
        frame.clear_plots()
        plot.clear_plot.assert_called_once_with()
        for current in frame.plots:
            current.reset_zoom.assert_called_once_with()
        frame.peakpanel.clear_list.assert_called_once_with()
        frame.peakpanel = None
        frame.clear_plots()
        self.config.opencommand, self.config.udir = "open ", "path with spaces"
        with patch.object(self.module.os, "system", side_effect=[0, OSError("unavailable")]) as system:
            frame.on_open_dir(None)
            frame.on_open_dir(None)
        self.assertEqual(system.call_args_list, [call('open "path with spaces"')] * 2)
        with patch.object(self.wx, "MessageDialog") as dialog:
            frame.on_about(None)
        self.assertIn("UniDec GUI version 1.2.3", dialog.call_args.args[1])
        self.assertEqual(dialog.return_value.mock_calls, [call.ShowModal(), call.Destroy()])
        frame.launch()
        self.assertTrue(frame.IsShown())
        with patch.object(frame, "Close") as close:
            frame.on_exit()
        close.assert_called_once_with(True)

    def test_figure_export_formats_and_configured_names(self):
        frame = self.frame
        self.config.outfname = "sample"
        used, empty = Mock(flag=True), Mock(flag=False)
        frame.plots = [used, empty]
        frame.plotnames = ["Spectrum", "Mass"]
        for extension in ("eps", "pdf", "png"):
            with self.subTest(extension=extension):
                used.reset_mock()
                path = f"sample_Spectrum.{extension}"
                if extension == "png":
                    frame.on_save_figure_png(None, dpi=200)
                    self.assertEqual(frame.pngs, [[1, path]])
                    used.on_save_fig.assert_called_once_with(0, path, dpi=200)
                else:
                    result = getattr(frame, "on_save_figure_" + extension)(None)
                    self.assertEqual(result, ([1], [[1, path]]))
                    used.on_save_fig.assert_called_once_with(0, path)
                self.assertEqual(frame.GetStatusBar().GetStatusText(5), f"Saved to .{extension}")
                empty.on_save_fig.assert_not_called()
        frame.on_save_figure_small(None)
        used.on_save_fig.assert_called_with(0, "sample_Thumb_Spectrum.pdf")
        self.assertEqual(used.resize, 1)
        used.size_handler.assert_called_once_with()
        self.assertEqual(frame.GetStatusBar().GetStatusText(5), "Saved to Thumbnails")

    def test_figure_dialog_cancel_unchanged_dimensions_and_custom_export(self):
        wx, frame = self.wx, self.frame
        plot = Mock(flag=True, cbar=None)
        plot.GetSize.return_value = (400, 300)
        frame.plots, frame.plotnames = [plot], ["Spectrum"]
        default_rect = [0.11, 0.11, 0.8, 0.8]
        with patch.object(wx, "ScreenDC") as screen, patch.object(self.module.miscwindows, "SaveFigureDialog") as dialog:
            screen.return_value.GetPPI.return_value = (100, 100)
            controls = dialog.return_value
            controls.ShowModal.return_value = wx.ID_CANCEL
            self.assertEqual(frame.on_save_figure_dialog(None), ([], []))
            controls.initialize_interface.assert_called_once_with(self.config)
            plot.on_save_fig.assert_not_called()

            controls.configure_mock(directory="exports", header="custom", extension="pdf", transparent=True,
                                    dpi="180", figsize=[4, 3], rect=default_rect)
            controls.ShowModal.return_value = wx.ID_OK
            path = os.path.join("exports", "custom_Spectrum.pdf")
            self.assertEqual(frame.on_save_figure_dialog(None), ([1], [[1, path]]))
            plot.on_save_fig.assert_called_once_with(0, path, transparent=True, dpi=180)
            plot.canvas.SetSize.assert_not_called()

            controls.rect = [0.2, 0.2, 0.6, 0.7]
            controls.dpi = ""
            self.assertEqual(frame.on_save_figure_dialog(None), ([1], [[1, path]]))
            plot.on_save_fig.assert_called_with(0, path, transparent=True, dpi=None)
            plot.canvas.SetSize.assert_called_once_with((400, 300))
            self.assertEqual(plot.resize, 1)
            plot.size_handler.assert_called_once_with()
            self.assertEqual(frame.GetStatusBar().GetStatusText(5), "Saved Figures")

            controls.figsize, controls.rect = [5, 3], default_rect
            frame.on_save_figure_dialog(None)
            plot.canvas.SetSize.assert_called_with((500, 300))

    def test_shrink_applies_default_or_explicit_rectangle_to_colorbar(self):
        frame = self.frame
        plot = Mock(flag=True)
        frame.figsize = (4, 2)
        with patch.object(self.wx, "ScreenDC") as screen:
            screen.return_value.GetPPI.return_value = (100, 120)
            frame.shrink_figure(plot)
            self.assertEqual(plot.resize, 0)
            plot.canvas.SetSize.assert_called_once_with((400, 240))
            plot.subplot1.set_position.assert_called_once_with([0.11, 0.11, 0.8, 0.8])
            rect = [0.2, 0.25, 0.6, 0.5]
            frame.plots = [plot]
            self.assertEqual(frame.shrink_all_figures(figsize=(3, 4), rect=rect), [plot])
        plot.canvas.SetSize.assert_called_with((300, 480))
        plot.subplot1.set_position.assert_called_with(rect)
        left, bottom, width, height = plot.cbar.ax.set_position.call_args.args[0]
        self.assertAlmostEqual(left, 0.82)
        self.assertAlmostEqual(width, 0.18)
        self.assertEqual((bottom, height), (0.25, 0.5))
        self.assertEqual(plot.repaint.call_count, 2)
