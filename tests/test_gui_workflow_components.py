"""Exercise reusable controls through their normal wxPython interfaces."""

from importlib.util import find_spec
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import has_gui_display

if find_spec("wx"):
    import wx.html  # Registers its HTML support, which fails after another test destroys its wx.App


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestGUIWorkflowComponents(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx

        cls.wx = wx
        cls.app = wx.App.Get() or wx.App(False)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.destroy_window, self.frame)

    def destroy_window(self, window):
        if window:
            window.Destroy()
        self.app.Yield()

    def make_spectrum_list(self):
        from unidec.metaunidec.gui_elements.list_ctrls import ListCtrlPanel

        spectra = [
            SimpleNamespace(index=0, var1=1.25, var2="control", name="first"),
            SimpleNamespace(index=1, var1="treated", var2=2.5, name="second"),
        ]
        dataset = SimpleNamespace(spectra=spectra, len=2, v1name="Time", v2name="Sample", export_hdf5=Mock())
        config = SimpleNamespace(spectracmap="viridis")
        presenter = Mock(eng=SimpleNamespace(data=dataset, config=config), chrommode=False)
        panel = ListCtrlPanel(self.frame, presenter)
        panel.list.populate(dataset)
        return panel, presenter, dataset

    def test_htcd_list_filters_chromatograms_and_dispatches_using_source_indices(self):
        from unidec.modules.gui_elements import HTCD_ListCtrls as controls

        colours = (None, "red", "[0, 1, 0, 1]", "[0 0 1 1]", "unknown", 7)
        traces = [SimpleNamespace(index=i, ignore=i == 0, color=color)
                  for i, color in enumerate(colours)]
        traces.append(SimpleNamespace(index=6, ignore=False, color=None))
        dataset = SimpleNamespace(chromatograms=traces)
        presenter = Mock(eng=SimpleNamespace(config=object(), cc=dataset))
        panel = controls.ListCtrlPanel(self.frame, presenter)
        rows = panel.list
        traces[1].label, traces[1].sum = "Active", 12
        rows.populate(dataset)
        self.assertIs(rows.get_data(), dataset)
        self.assertEqual(rows.GetItemCount(), 6)
        self.assertEqual(rows.GetItemText(0, 1), "Active")
        self.assertEqual(rows.GetItemText(1, 1), "")
        self.assertEqual(rows.GetItemText(1, 2), "-1")
        for row, colour in enumerate((self.wx.RED, self.wx.GREEN, self.wx.BLUE, self.wx.BLACK, self.wx.BLACK)):
            self.assertEqual(rows.GetItemBackgroundColour(row), colour)
        with patch.object(panel, "PopupMenu") as popup:
            panel.on_right_click(None)
            del panel.popupID1
            panel.on_right_click(None)
            popup.assert_called_once()

        for callback in (panel.on_popup_one, panel.on_popup_four, panel.on_popup_five,
                         panel.on_popup_seven, panel.on_popup_ten):
            callback(None)
        presenter.on_ignore_repopulate.assert_not_called()
        rows.Select(1)
        panel.on_popup_ten()
        presenter.on_autocorr2.assert_called_once_with(2)
        with patch.object(controls, "choose_row_colour", return_value=[1, 0, 0, 1]):
            panel.on_popup_seven()
        self.assertEqual(traces[2].color, [1, 0, 0, 1])
        panel.on_popup_five(None)
        self.assertEqual([trace.index for trace in traces if not trace.ignore], [2])
        rows.populate(dataset)
        rows.Select(0)
        panel.on_popup_four(None)
        self.assertFalse(any(trace.ignore for trace in traces))
        rows.populate(dataset)
        rows.Select(0)
        panel.on_popup_four(None)
        self.assertTrue(traces[0].ignore)
        panel.on_popup_one(None)
        self.assertEqual([trace.index for trace in dataset.chromatograms], list(range(1, 7)))
        panel.on_popup_eleven(None)
        self.assertEqual(dataset.chromatograms, [])

    def test_preset_menu_preserves_nested_menu_ids_and_filters(self):
        from unidec.modules.isolated_packages import preset_manager

        with TemporaryDirectory() as directory:
            root = Path(directory)
            expected = [root / name for name in ("root.dat", "one/a.dat", "one/two/b.dat",
                                                "one/two/three/c.dat")]
            extra = [root / name for name in ("one/two/three/four/too-deep.dat", "one/two/three/other.txt",
                                             "one/two/skip/ignored.dat", "bad_unidecfiles/ignored.dat",
                                             "UniDec_Figures_and_Files/ignored.dat")]
            for path in expected + extra:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.touch()
            with redirect_stdout(StringIO()) as output:
                menu, entries = preset_manager.make_preset_menu(
                    root, "_unidecfiles", topi=3100, ext=".dat", exclude_dir_list=["skip"])
            self.addCleanup(menu.Destroy)
            self.assertEqual({Path(path) for _, path, _ in entries}, set(expected))
            self.assertEqual([item.GetId() for _, _, item in entries], list(range(3100, 3104)))
            self.assertIn("Max Recursion Depth", output.getvalue())
            allowed, entries = preset_manager.make_preset_menu(root, ext=None, exclude_ext=".txt")
            self.addCleanup(allowed.Destroy)
            self.assertNotIn(str(extra[1]), entries[:, 1])
            missing, entries = preset_manager.make_preset_menu(root / "missing")
            self.addCleanup(missing.Destroy)
            self.assertEqual(entries.size, 0)

    def test_preset_menu_sorts_names_when_the_file_system_does_not(self):
        from unidec.modules.isolated_packages import preset_manager

        with TemporaryDirectory() as directory:
            names = ["b.dat", "C.dat", "a.dat"]
            for name in names:
                Path(directory, name).touch()
            with patch.object(preset_manager.os, "listdir", return_value=names):
                menu, entries = preset_manager.make_preset_menu(directory)
            self.addCleanup(menu.Destroy)
            self.assertEqual([Path(path).name for _, path, _ in entries], ["a.dat", "b.dat", "C.dat"])

    def test_preset_browser_opens_selected_entry_and_reports_an_empty_menu(self):
        from unidec.modules.isolated_packages import preset_manager

        with TemporaryDirectory() as directory:
            sample = Path(directory) / "preset.dat"
            sample.touch()
            window = preset_manager.TestWindow(directory=directory)
            self.addCleanup(self.destroy_window, window)
            item_id = int(window.masterd[0, 0])
            event = self.wx.CommandEvent(self.wx.EVT_MENU.typeId, item_id)
            with redirect_stdout(StringIO()) as output:
                window.ProcessEvent(event)
                window.masterd = np.array([])
                window.on_defaults(event)
            self.assertIn(str(sample), output.getvalue())
            self.assertIn("too many indices", output.getvalue())
            with patch.object(preset_manager, "DEFAULT_PRESET_DIR", directory):
                menu, entries = preset_manager.make_preset_menu()
            self.addCleanup(menu.Destroy)
            self.assertEqual(entries[0, 1], str(sample))

    def test_spectrum_list_values_reordering_and_palette_fallback(self):
        panel, _, dataset = self.make_spectrum_list()
        rows = panel.list
        self.assertEqual([rows.GetColumn(i).GetText() for i in (1, 2)], ["Time", "Sample"])
        self.assertEqual([row[:4] for row in rows.get_list()],
                         [[0, 1.25, "control", "first"], [1, "treated", 2.5, "second"]])
        original = list(dataset.spectra)
        rows.SetItem(0, 0, "1")
        rows.SetItem(1, 0, "0")
        rows.freeze_reorder = True
        self.assertEqual([row[0] for row in rows.get_list()], [1, 0])
        dataset.export_hdf5.assert_not_called()
        rows.freeze_reorder = False
        self.assertEqual([row[3] for row in rows.get_list()], ["second", "first"])
        self.assertEqual(dataset.spectra, original[::-1])
        dataset.export_hdf5.assert_called_once_with()

        rows.recolor()
        rows.config.spectracmap = "unknown palette"
        rows.recolor()
        np.testing.assert_array_equal(dataset.spectra[0].color, rows.colors[0])
        dataset.spectra[0] = SimpleNamespace(index=0)
        rows.populate(dataset)
        self.assertEqual(rows.get_list()[0][:4], [0, 0., 0., ""])
        rows.clear_list()
        self.assertEqual(rows.get_list(), [])
        rows.add_line()
        rows.add_line("added", 4)
        self.assertEqual([row[:4] for row in rows.get_list()], [[0, 0., 0., ""], [1, "added", 4., ""]])

    def test_spectrum_list_menu_dispatch_and_selection_changes(self):
        from unidec.metaunidec.gui_elements import list_ctrls

        panel, presenter, _ = self.make_spectrum_list()
        rows = panel.list
        menu_labels = []

        def inspect_menu(menu):
            menu_labels.append([item.GetItemLabelText() for item in menu.GetMenuItems()])

        with patch.object(panel, "PopupMenu", side_effect=inspect_menu):
            panel.on_right_click(None)
            presenter.chrommode = True
            panel.on_right_click(None)
            del panel.popupID1
            panel.on_right_click(None)
        self.assertEqual(len(menu_labels), 2)
        self.assertNotIn("Make Selection", menu_labels[0])
        self.assertIn("Make Selection", menu_labels[1])
        self.assertIn("Open Spectrum in UniDec", menu_labels[1])

        rows.Select(1)
        for callback, method in (
            (panel.on_popup_two, presenter.make_top),
            (panel.on_popup_eight, presenter.make_selection),
            (panel.on_popup_ten, presenter.on_autocorr2),
            (panel.on_popup_eleven, presenter.on_fft_window2),
            (panel.on_popup_twelve, presenter.on_open_ud),
        ):
            callback(None)
            method.assert_called_once_with(1)
        panel.on_popup_three(None)
        self.assertEqual(rows.GetItemText(0, 2), "2.5")
        with patch.object(list_ctrls, "choose_row_colour", return_value=[0, 0, 0, 1]):
            panel.on_popup_seven()
        presenter.on_color_change.assert_called_once_with(1, [0, 0, 0, 1])

        panel.on_popup_four(None)
        presenter.on_ignore.assert_called_once_with([1])
        self.assertTrue(rows.freeze_reorder)
        rows.Select(0)
        panel.on_popup_four(None)
        presenter.on_repopulate.assert_called_once_with()
        self.assertEqual(rows.GetItemCount(), 2)
        rows.Select(1)
        panel.on_popup_five(None)
        presenter.on_isolate.assert_called_once_with([1])
        self.assertEqual(rows.GetItemText(0, 3), "second")
        rows.Select(0)
        for callback, method in (
            (panel.on_popup_two, presenter.make_top),
            (panel.on_popup_eight, presenter.make_selection),
            (panel.on_popup_twelve, presenter.on_open_ud),
        ):
            method.reset_mock()
            callback(None)
            method.assert_called_once_with(1)
        panel.on_popup_one(None)
        presenter.on_delete_spectrum.assert_called_once_with(indexes=[1])

    def test_metaunidec_help_topics_render_in_the_requested_parent(self):
        import wx.html
        from unidec.metaunidec.mudhelp import HelpDlg

        topics = [
            "Welcome to MetaUniDec", "The Spectra Table", "Plot Window", "Peak Window", "Data Processing",
            "UniDec Parameters", "Additional Filters/Restraints", "Peak Selection, Extraction, and Plotting",
            "Additional Plotting Parameters", "Auto Import Chromatograms", "Presets", "Batch Assign Configs",
            "The Peak Width Tool", "Mass and Oligomer Tools", "Auto Match Peak", "Animate",
            "autocorrelation", "Fast Fourier Transforms", "baseline automatically", "ERROR",
        ]
        for number, expected in enumerate(topics, start=1):
            with self.subTest(topic=number):
                help_window = HelpDlg(number, self.frame)
                try:
                    self.assertEqual(help_window.GetParent(), self.frame)
                    self.assertEqual(help_window.GetTitle(), "Help")
                    html, = help_window.GetChildren()
                    self.assertIsInstance(html, wx.html.HtmlWindow)
                    self.assertIn(expected, html.ToText())
                finally:
                    help_window.Destroy()
        # MetaUniDec opens its help topics without a parent.
        help_window = HelpDlg(1)
        self.addCleanup(help_window.Destroy)
        self.assertIsNone(help_window.GetParent())
        self.assertEqual(help_window.GetTitle(), "Help")

    @staticmethod
    def periodic_spectra():
        mz = np.arange(100., 4100.)
        return [np.column_stack((mz + offset, (1 + np.cos(mz * 2 * np.pi / 750)) ** 3))
                for offset in (0, 25)]

    def test_meta_fft_replots_spectra_and_recovers_from_plotting_errors(self):
        from contextlib import ExitStack
        from unidec.metaunidec import metafft
        from unidec.modules.unidecstructure import UniDecConfig

        config = UniDecConfig()
        with patch.object(self.wx, "GetDisplaySize", return_value=(1920, 1080)):
            window = metafft.FFTWindow(self.frame, self.periodic_spectra(), [5, 10], config, directory="figures")
        self.addCleanup(self.destroy_window, window)
        self.assertEqual(window.directory, "figures")
        np.testing.assert_allclose(window.peakvals, [750, 750], atol=3)
        np.testing.assert_array_equal(window.plot4.subplot1.lines[0].get_xdata(), [5, 10])
        self.assertTrue(window.plot2.flag)
        self.assertEqual(len(window.plot1.subplot1.lines), 2)

        window.ctlbinsize.SetValue("invalid")
        window.ctlminmz.SetValue("invalid")
        window.ctlmin.SetValue("742")
        window.ctlmax.SetValue("invalid")
        separation = config.separation
        window.ctlsep.SetValue("invalid")
        with ExitStack() as stack:
            for plot, method in ((window.plot1, "plotrefreshtop"), (window.plot2, "contourplot"),
                                 (window.plot3, "plotrefreshtop"), (window.plot4, "plotrefreshtop")):
                stack.enter_context(patch.object(plot, method, side_effect=RuntimeError("render failed")))
            window.makeplot()
        self.assertEqual(window.binsize, 1)
        self.assertEqual([window.minmz, window.maxmz], window.xlims)
        self.assertEqual(window.diffrange, [740, 770])
        self.assertEqual(config.separation, separation)
        self.assertTrue(all(not plot.flag for plot in (window.plot1, window.plot2, window.plot3, window.plot4)))
        window.on_close(None)

    def test_meta_fft_normalizes_supplied_spectra_and_keeps_default_indices(self):
        from unidec.metaunidec import metafft

        data = self.periodic_spectra()
        with patch.object(self.wx, "GetDisplaySize", return_value=(1280, 800)):
            window = metafft.FFTWindow(self.frame, data)
        self.addCleanup(self.destroy_window, window)
        np.testing.assert_array_equal(window.xvals, [0, 1])
        expected = np.array(data)
        # (1 + cos(theta))**3 has a sampled maximum of 8 in both spectra.
        expected[:, :, 1] /= 8
        np.testing.assert_allclose(window.datalist, expected, atol=1e-15)

    def test_shared_list_helpers_handle_missing_cells_selection_and_colors(self):
        from unidec.modules.gui_elements import list_controls as controls
        from unidec.DataCollector import ListCtrlPanel

        wx = self.wx
        panel = ListCtrlPanel(self.frame, list_type="Y")
        rows = panel.list
        rows.populate([["initial", "a", "-"]])
        self.assertEqual(controls.selected_rows(rows), [])
        rows.populate([["one", "a", "-", "first"], ["two", "b", "--"]], [[0, 0, 0], [1, 1, 1]])
        self.assertEqual(rows.GetItemText(1, 3), "All")
        self.assertEqual(rows.GetItemTextColour(0), wx.Colour(250, 250, 250))
        self.assertEqual(rows.GetItemTextColour(1), wx.Colour(0, 0, 0))
        panel.fill_down(1)
        self.assertEqual(rows.GetItemText(1, 1), "b")
        rows.Select(0)
        rows.Select(1)
        self.assertEqual(controls.selected_rows(rows), [0, 1])
        panel.fill_down(1, selected_only=True)
        self.assertEqual(rows.GetItemText(1, 1), "a")
        controls.set_row_colour(rows, 1, [1, 0, 0], contrast=False)
        self.assertEqual(rows.GetItemBackgroundColour(1), wx.RED)
        chooser = Mock()
        chooser.ShowModal.side_effect = [wx.ID_CANCEL, wx.ID_OK]
        chooser.GetColourData.return_value.GetColour.return_value = wx.BLUE
        with patch.object(wx, "ColourDialog", return_value=chooser):
            self.assertEqual(controls.choose_row_colour(rows, 1), [1., 0., 0., 1.])
            self.assertEqual(controls.choose_row_colour(rows, 1), [0., 0., 1., 1.])
        self.assertEqual(rows.GetItemBackgroundColour(1), wx.BLUE)
        self.assertEqual(chooser.Destroy.call_count, 2)
        with patch.object(rows, "PopupMenu") as popup:
            controls.show_delete_menu(rows)
            rows.popupID1 = wx.NewIdRef()
            controls.show_delete_menu(rows)
            popup.assert_called_once()
        panel.on_popup_one(None)
        self.assertEqual(rows.GetItemCount(), 0)
        rows.add_line("more")
        panel.on_popup_two(None)
        self.assertEqual(rows.GetItemCount(), 0)
        rows.add_line("again")
        rows.clear_list()
        self.assertEqual(rows.GetItemCount(), 0)

    def test_collector_drop_distinguishes_projects_and_spectrum_files(self):
        from unidec.modules.gui_elements.list_controls import DCDropTarget
        from unidec.DataCollector import ListCtrlPanel

        panel = ListCtrlPanel(self.frame, list_type="Y")
        window = SimpleNamespace(ypanel=panel, load=Mock())
        drop = DCDropTarget(window)
        self.assertEqual(drop.OnDropFiles(0, 0, ["project.json"]), 0)
        window.load.assert_called_once_with("project.json")
        self.assertEqual(drop.OnDropFiles(0, 0, []), 1)
        self.assertEqual(drop.OnDropFiles(0, 0, ["first.txt"]), 0)
        self.assertEqual(drop.OnDropFiles(0, 0, ["second.txt", "third.txt"]), 0)
        self.assertEqual([panel.list.GetItemText(i) for i in range(3)], ["first.txt", "second.txt", "third.txt"])

    def test_shared_marker_dialog_can_be_closed_without_a_selection(self):
        from unidec.modules.gui_elements.peaklistsort import SelectMarker
        from unidec.modules.peakstructure import Peaks

        peaks = Peaks()
        peaks.add_peaks(np.array([[100., 1.]]))
        peaks.default_params()
        original = peaks.peaks[0].textmarker
        dialog = SelectMarker(self.frame)
        self.wx.CallAfter(dialog.Close)
        dialog.initialize_interface(peaks, 0)
        self.assertEqual(peaks.peaks[0].textmarker, original)

    def test_biopolymer_calculates_the_selected_chemistry_and_accepts_the_mass(self):
        from unidec.modules.biopolymertools import calc_dna_mass, calc_pep_mass, calc_rna_mass
        from unidec.modules.isolated_packages.biopolymer_calculator import BiopolymerFrame

        dialog = BiopolymerFrame(self.frame)
        self.addCleanup(self.destroy_window, dialog)
        for kind, end, sequence, expected in (
            (0, 0, "PEPTIDE", calc_pep_mass("PEPTIDE")),
            (1, 1, "ACGU", calc_rna_mass("ACGU", fiveend="MP")),
            (2, 2, "ACGT", calc_dna_mass("ACGT", fiveend="TP")),
            (3, 0, "ACGT", 2 * calc_dna_mass("ACGT", fiveend="OH")),
        ):
            with self.subTest(kind=kind, end=end):
                dialog.ctltype.SetSelection(kind)
                dialog.ctltyperna.SetSelection(end)
                dialog.ctlseq.SetValue(sequence)
                dialog.calculate()
                self.assertAlmostEqual(float(dialog.ctlmass.GetValue()), expected)
        self.wx.CallAfter(dialog.close_ok)
        self.assertEqual(dialog.ShowModal(), 0)
        self.wx.CallAfter(dialog.Close)
        self.assertEqual(dialog.ShowModal(), self.wx.ID_CANCEL)

    def test_file_dialogs_forward_options_and_remember_only_accepted_paths(self):
        from unidec.modules.isolated_packages import FileDialogs as dialogs

        wx = self.wx
        path = str(Path("data") / "spectrum.txt")
        folder = str(Path(path).parent)
        cases = [
            (dialogs.save_file_dialog, ("Save", "*.txt", "out.txt"), "FileDialog",
             (None, "Save", "initial", "out.txt", "*.txt", wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT), path, folder),
            (dialogs.open_file_dialog, ("Open", "*.txt"), "FileDialog",
             (None, "Open", "initial", "", "*.txt", wx.FD_OPEN | wx.FD_FILE_MUST_EXIST), path, folder),
            (dialogs.open_file_dialog, ("Open", "*.txt", "chosen.txt"), "FileDialog",
             (None, "Open", "", "chosen.txt", "*.txt", wx.FD_OPEN | wx.FD_FILE_MUST_EXIST), path, folder),
            (dialogs.open_multiple_files_dialog, ("Open", "*.txt"), "FileDialog",
             (None, "Open", "", "", "*.txt", wx.FD_OPEN | wx.FD_MULTIPLE | wx.FD_FILE_MUST_EXIST),
             [path], "initial"),
            (dialogs.open_dir_dialog, ("Folder",), "DirDialog", (None, "Folder", "initial"), path, path),
            (dialogs.open_single_dir_dialog, ("Folder", "explicit"), "DirDialog",
             (None, "Folder", "explicit"), path, path),
        ]
        for callback, args, constructor, expected_args, result, new_default in cases:
            for status, expected, final_default in ((wx.ID_OK, result, new_default),
                                                    (wx.ID_CANCEL, None, "initial")):
                with self.subTest(dialog=callback.__name__, args=args, status=status):
                    dialog = Mock()
                    dialog.ShowModal.return_value = status
                    dialog.GetPath.return_value = path.encode()
                    dialog.GetPaths.return_value = [path]
                    with patch.object(dialogs, "default_dir", "initial"), \
                            patch.object(wx, constructor, return_value=dialog) as create:
                        self.assertEqual(callback(*args), expected)
                        self.assertEqual(dialogs.default_dir, final_default)
                    create.assert_called_once_with(*expected_args)
                    dialog.Destroy.assert_called_once_with()

    def test_multiple_folder_dialog_normalizes_drive_labels_including_drive_roots(self):
        from unidec.modules.isolated_packages import FileDialogs as dialogs

        dialog = Mock()
        dialog.ShowModal.side_effect = [self.wx.ID_OK, self.wx.ID_CANCEL]
        dialog.GetPaths.return_value = [r"System (C:)\raw", "Data (D:)", "/data/run(1)", r"E:\real"]
        with patch.object(dialogs, "default_dir", "initial"), \
                patch.object(dialogs.MDD, "MultiDirDialog", return_value=dialog) as create:
            self.assertEqual(dialogs.open_multiple_dir_dialog("Folders", None),
                             [r"C:\raw", "D:\\", "/data/run(1)", r"E:\real"])
            self.assertEqual(create.call_args.kwargs["defaultPath"], "initial")
            self.assertIsNone(dialogs.open_multiple_dir_dialog("Folders", "explicit"))
            self.assertEqual(create.call_args.kwargs["defaultPath"], "explicit")
        self.assertEqual(dialog.Destroy.call_count, 2)

    def test_ultrameta_peak_list_round_trips_data_and_changes_selected_markers(self):
        from unidec.metaunidec.gui_elements import um_list_ctrl

        wx = self.wx
        presenter = Mock()
        panel = um_list_ctrl.ListCtrlPanel(self.frame, presenter, markers=["○", "△"])
        rows = panel.list
        rows.populate([["○", "100", "a", "red"], "x", ""])
        rows.add_line(3.9, "+")
        rows.add_line("invalid", "+")
        self.assertEqual(rows.get_list(),
                         [["○", "100", "a", "red"], ["x", "", "", ""],
                          ["+", "3", "3", "From File Above"], ["○", "0", "0", "From File Above"]])
        with patch.object(panel, "PopupMenu") as popup:
            panel.on_right_click(None)
            popup.assert_called_once()
            del panel.popupID1
            panel.on_right_click(None)
            popup.assert_called_once()
        panel.on_popup_seven(None)
        presenter.on_run.assert_not_called()
        rows.Select(0)
        rows.Select(1)
        original_dialog = um_list_ctrl.SelectMarker

        def marker_dialog(parent):
            dialog = original_dialog(parent)
            wx.CallAfter(dialog.Close)
            return dialog

        with patch.object(um_list_ctrl, "SelectMarker", side_effect=marker_dialog):
            panel.on_popup_seven(None)
        self.assertEqual(rows.GetItemText(0), "○")
        presenter.on_run.assert_not_called()

        def accept_marker(parent):
            dialog = original_dialog(parent)
            wx.CallAfter(dialog.on_close, wx.CommandEvent(wx.EVT_BUTTON.typeId, 1))
            return dialog

        with patch.object(um_list_ctrl, "SelectMarker", side_effect=accept_marker):
            panel.on_popup_seven(None)
        self.assertEqual([rows.GetItemText(i) for i in (0, 1)], ["△", "△"])
        presenter.on_run.assert_called_once_with()

    def test_ultrameta_file_list_fills_only_selected_rows_and_dispatches_actions(self):
        from unidec.metaunidec.gui_elements.um_list_ctrl import ListCtrlPanel

        presenter = Mock()
        panel = ListCtrlPanel(self.frame, presenter, list_type="Y")
        rows = panel.list
        rows.populate([["first.hdf5", "blue", "-", "sample"]], colors=[[0, 0, 1]])
        rows.add_line("second.hdf5")
        rows.add_line("third.hdf5", "red", "--")
        self.assertEqual([row[:4] for row in rows.get_list()],
                         [["first.hdf5", "blue", "-", "sample"], ["second.hdf5", "k", "-", ""],
                          ["third.hdf5", "red", "--", ""]])
        with patch.object(panel, "PopupMenu") as popup:
            panel.on_right_click(None)
            popup.assert_called_once()
        rows.Select(0)
        rows.Select(2)
        panel.on_popup_three(None)
        panel.on_popup_four(None)
        panel.on_popup_five(None)
        self.assertEqual(rows.get_list()[2][1:4], ["blue", "-", "sample"])
        self.assertEqual(rows.get_list()[1][1:4], ["k", "-", ""])
        panel.on_popup_six(None)
        panel.on_popup_eight(None)
        presenter.load_x_from_peaks.assert_called_once_with(index=0)
        presenter.open_file_in_meta.assert_called_once_with(index=0)
        with self.assertRaisesRegex(ValueError, "Unknown UltraMeta list type"):
            ListCtrlPanel(self.frame, presenter, list_type="invalid")

    def test_biopolymer_modeless_close_destroys_dialog(self):
        from unidec.modules.isolated_packages import biopolymer_calculator

        dialog = biopolymer_calculator.BiopolymerFrame(self.frame)
        dialog.Show()
        self.assertTrue(dialog.IsShown())
        dialog.close_ok()
        self.app.Yield()
        self.assertFalse(dialog)
        dialog = biopolymer_calculator.BiopolymerFrame(self.frame)
        dialog.Show()
        dialog.Close()
        self.app.Yield()
        self.assertFalse(dialog)

    def test_autocorrelation_plots_repeating_peaks_and_clears_zero_data(self):
        from unidec.modules.AutocorrWindow import AutocorrWindow
        from unidec.modules.unidecstructure import UniDecConfig

        config = UniDecConfig()
        masses = np.arange(200.)
        intensity = sum(np.exp(-((masses - center) / 2) ** 2) for center in (30, 60, 90, 120))
        dialog = AutocorrWindow(self.frame)
        self.addCleanup(self.destroy_window, dialog)
        dialog.initalize_dialog(config, np.column_stack((masses, intensity)), window=5)
        rows = dialog.listpanel.list
        differences = [float(rows.GetItemText(i, 1)) for i in range(rows.GetItemCount())]
        self.assertIn(30., differences)
        self.assertTrue(dialog.plot1.flag)
        dialog.massdat[:, 1] = 0
        dialog.run_autocorr(None)
        self.assertEqual(rows.GetItemCount(), 0)
        self.assertFalse(dialog.plot1.flag)
        self.wx.CallAfter(dialog.on_close, None)
        self.assertEqual(dialog.ShowModal(), self.wx.ID_OK)

    def test_autocorrelation_plots_a_single_peak_without_list_markers(self):
        from unidec.modules.AutocorrWindow import AutocorrWindow
        from unidec.modules.unidecstructure import UniDecConfig

        masses = np.arange(60.)
        intensity = np.zeros_like(masses)
        intensity[30] = 1.
        dialog = AutocorrWindow(self.frame)
        self.addCleanup(self.destroy_window, dialog)
        config = UniDecConfig()
        config.normthresh = 0
        config.peakthresh = 0.1
        dialog.initalize_dialog(config, np.column_stack((masses, intensity)))
        self.assertTrue(dialog.plot1.flag)
        self.assertEqual(dialog.listpanel.list.GetItemCount(), 0)
        self.wx.CallAfter(dialog.Close)
        self.assertEqual(dialog.ShowModal(), self.wx.ID_CANCEL)

    def test_uccd_refreshes_chromatogram_list_once(self):
        from unittest.mock import patch

        with patch.object(self.wx, "App", return_value=self.app):
            from unittest.mock import patch

            import numpy as np

            from unidec.UniChromCD import UniChromCDApp
            from unidec.modules.gui_elements import HTCD_ListCtrls

            with patch.object(UniChromCDApp, "on_load_default"):
                app = UniChromCDApp(ignore_args=True)

            try:
                frame = app.view
                panel = frame.chrompanel
                rows = panel.list
                chromatograms = app.eng.cc
                app.eng.farray = np.empty((0, 3))
                data = np.array([[1.0, 2.0], [2.0, 3.0]])
                for label in ("First", "Second", "Third"):
                    chromatograms.add_chromatogram(data, label=label)
                rows.populate(chromatograms)

                with (
                    patch.object(rows, "populate", wraps=rows.populate) as populate,
                    patch.object(app, "makeplot1"),
                    patch.object(app, "save_chroms"),
                    patch.object(app, "plot_mass_for_eic"),
                ):
                    def check_rows(*labels):
                        populate.assert_called_once_with(chromatograms)
                        populate.reset_mock()
                        assert [rows.GetItemText(row, 1) for row in range(rows.GetItemCount())] == list(labels)

                    rows.Select(0)
                    panel.on_popup_four(None)
                    check_rows("Second", "Third")

                    rows.Select(1)
                    assert panel.get_selected() == [2]
                    with patch.object(app, "on_autocorr2") as autocorr:
                        panel.on_popup_ten()
                        autocorr.assert_called_once_with(2)
                    with patch.object(HTCD_ListCtrls, "choose_row_colour", return_value=(1, 0, 0, 1)) as colour:
                        panel.on_popup_seven()
                        colour.assert_called_once_with(rows, 1)
                    check_rows("Second", "Third")
                    assert chromatograms.chromatograms[2].color == (1, 0, 0, 1)
                    rows.Select(1)
                    panel.on_popup_five(None)
                    check_rows("Third")

                    rows.Select(0)
                    panel.on_popup_four(None)
                    check_rows("First", "Second", "Third")

                    rows.Select(0)
                    panel.on_popup_four(None)
                    check_rows("Second", "Third")
                    rows.Select(0)
                    panel.on_popup_one(None)
                    check_rows("First", "Third")
                    panel.on_popup_eleven(None)
                    check_rows()

            finally:
                app.view.Destroy()
                app.wx_app.Yield()
