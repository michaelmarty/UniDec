"""Exercise Mass and Oligomer Tools with real wx controls and small mass tables."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, call, patch
import warnings

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMassTools(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import masstools
        from unidec.modules.peakstructure import Peaks

        cls.wx = wx
        cls.tools = masstools
        cls.peaks_type = Peaks
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name)
        self.table = self.folder / "common.csv"
        self.table.write_text("Ligand,80,User\nProtein,100,Other\n", encoding="utf-8")
        self.config = SimpleNamespace(
            masslist=[100., 200.], oligomerlist=[[0, 100, 0, 2, "A"], [0, 180, 0, 1, "B"]],
            matchlist=[], matchtolerance=15, masstablefile=str(self.table), peakcmap="viridis",
        )
        self.peaks = self.peaks_type()
        self.peaks.add_peaks(np.array([[194., 1.], [101., 2.], [550., 3.]]))
        output = patch("builtins.print")
        self.output = output.start()
        self.addCleanup(output.stop)

    def dialog(self, massdat=None):
        dialog = self.tools.MassSelection(None)
        self.addCleanup(self.destroy, dialog)
        dialog.init_dialog(self.config, self.peaks, massdat=massdat)
        return dialog

    def destroy(self, window):
        if window:
            window.Destroy()
        self.app.Yield()

    def click(self, dialog, label):
        button = self.wx.FindWindowByLabel(label, dialog)
        event = self.wx.CommandEvent(self.wx.EVT_BUTTON.typeId, button.GetId())
        event.SetEventObject(button)
        self.assertTrue(button.GetEventHandler().ProcessEvent(event))

    def list_rows(self, control):
        return [[control.GetItem(i, col).GetText() for col in range(control.GetColumnCount())]
                for i in range(control.GetItemCount())]

    def select_rows(self, control, *indexes):
        for i in range(control.GetItemCount()):
            control.Select(i, i in indexes)

    def test_dialog_builds_controls_and_restores_saved_match_results(self):
        self.config.matchlist = [[101.], [100.], [1.], ["1[A]"]]
        dlg = self.dialog()
        self.assertEqual(dlg.GetTitle(), "Mass and Oligomer Tools")
        self.assertEqual([dlg.notebook.GetPageText(i) for i in range(2)], ["Oligomer Mode", "Site Mode"])
        self.assertEqual(dlg.masslistbox.get_list(), [100., 200.])
        self.assertEqual(dlg.matchlistbox.get_list(), [[101., 100., 1., "1[A]"]])
        self.assertIs(dlg.matchlist, self.config.matchlist)
        self.assertEqual(set(dlg.commonmassespanel.get_list()[:, 0]), {"Ligand", "Protein"})
        self.assertEqual(dlg.get_site_headers(), ["Site 1"])
        dlg.matchlistbox.clear()
        self.assertEqual(dlg.matchlistbox.get_list(), [])

    def test_missing_common_table_does_not_prevent_dialog_opening(self):
        self.table.unlink()
        dlg = self.dialog()
        self.assertEqual(dlg.commonmassespanel.GetItemCount(), 0)
        self.output.assert_any_call("Unable to load common masses")

    def test_mass_list_buttons_and_context_delete(self):
        dlg = self.dialog()
        control = dlg.masslistbox
        self.click(dlg, "Manual Add Species")
        self.assertEqual(control.get_list(), [100., 200., 0.])
        self.select_rows(control, 0, 2)
        control.on_masslist_delete(None)
        self.assertEqual(control.get_list(), [200.])
        self.click(dlg, "Populate from Peak List")
        np.testing.assert_array_equal(control.get_list(), self.peaks.masses)
        dlg.pks = None
        dlg.pop_from_peaks(None)
        self.output.assert_any_call("Pick peaks first")
        self.click(dlg, "Clear List")
        self.assertEqual(control.get_list(), [])

    def test_oligomer_edits_accept_named_and_old_unnamed_rows(self):
        dlg = self.dialog()
        ctrl = dlg.oligomerlistbox
        self.click(dlg, "Clear Oligomer List")
        self.click(dlg, "Add Oligomer Species")
        ctrl.add_line(1, 100, 0, 2, "Named")
        self.assertCountEqual(ctrl.get_list(), [[0., 0., 0, 1, "A"], [1., 100., 0, 2, "Named"]])
        ctrl.populate([[2, 100, 0, 2], [3, 4], [4, 180, 0, 1, "Valid"]])
        self.assertEqual(self.list_rows(ctrl), [
            ["2", "100", "0", "2", ""], ["3", "", "", "", ""], ["4", "180", "0", "1", "Valid"],
        ])
        self.select_rows(ctrl, 1)
        ctrl.on_oligo_delete(None)
        self.assertEqual(len(ctrl.get_list()), 2)

    def test_sequence_calculator_applies_only_positive_accepted_masses(self):
        dlg = self.dialog()
        for control, column in ((dlg.masslistbox, 0), (dlg.oligomerlistbox, 1)):
            self.select_rows(control, 0)
            for result, mass, valid in ((0, "151.5", True), (0, "0", False),
                                        (0, "bad", False), (self.wx.ID_CANCEL, "50", False)):
                with self.subTest(control=type(control).__name__, mass=mass, result=result):
                    old = self.list_rows(control)[0][column]
                    calculator = Mock(mass=mass)
                    calculator.ShowModal.return_value = result
                    with patch.object(self.tools.biopolymer_calculator, "BiopolymerFrame", return_value=calculator):
                        control.on_biopolymer()
                    self.assertEqual(self.list_rows(control)[0][column], mass if valid else old)
                    calculator.Destroy.assert_called_once_with()

    def test_context_menus_offer_actions_for_each_list_and_match_mode(self):
        dlg = self.dialog()
        for ctrl, handler, labels in (
            (dlg.masslistbox, dlg.masslistbox.on_right_click_masslist, ("Calculate Mass from Sequence", "Delete")),
            (dlg.oligomerlistbox, dlg.oligomerlistbox.on_right_click_oligolist,
             ("Calculate Mass from Sequence", "Add to Common Masses", "Delete")),
            (dlg.commonmassespanel, dlg.commonmassespanel.on_right_click,
             ("Add to Oligomer Builder", "Add to Site Mode", "Delete", "Delete All", "Repopulate")),
            (dlg.matchlistbox, dlg.matchlistbox.on_right_click, ("View Alternates",)),
            (dlg.matchlistbox, dlg.matchlistbox.on_right_click, ("Select Match",)),
        ):
            if labels == ("Select Match",):
                ctrl.mode = 1
            with patch.object(ctrl, "PopupMenu") as popup, patch.object(self.wx, "Menu") as menu:
                handler(None)
                popup.assert_called_once_with(menu.return_value)
                self.assertEqual(tuple(c.args[1] for c in menu.return_value.Append.call_args_list), labels)
                menu.return_value.Destroy.assert_called_once_with()
        for ctrl, handler in ((dlg.masslistbox, dlg.masslistbox.on_right_click_masslist),
                              (dlg.matchlistbox, dlg.matchlistbox.on_right_click)):
            del ctrl.popupID1
            with patch.object(self.wx, "Menu") as menu:
                handler(None)
                menu.assert_not_called()

    def test_common_mass_menu_transfers_multiple_selections_and_can_reset(self):
        dlg = self.dialog()
        common = dlg.commonmassespanel
        self.assertEqual(common.get_selection().size, 0)
        dlg.oligomerlistbox.on_add_to_common(None)
        self.assertEqual(common.GetItemCount(), 2)
        self.select_rows(dlg.oligomerlistbox, 0, 1)
        dlg.oligomerlistbox.on_add_to_common(None)
        self.assertCountEqual(common.get_list()[:, 0], ["Ligand", "Protein", "A", "B"])
        dlg.on_add_new_common_mass(None)
        self.assertEqual(common.GetItemCount(), 5)
        self.select_rows(common, 0, 1)
        picked = common.get_selection().tolist()
        common.on_transfer(None)
        self.assertEqual(dlg.notebook.GetSelection(), 0)
        for name, mass, _ in picked:
            self.assertIn([0., float(mass), 0, 1, name], dlg.oligomerlistbox.get_list())
        common.on_transfer_site(None)
        self.assertEqual(dlg.notebook.GetSelection(), 1)
        dlg.get_site_df()
        self.assertTrue({row[0] for row in picked}.issubset(set(dlg.sdf["Name"])))
        self.assertIs(common.GetListCtrl(), common)
        self.assertIs(common.itemDataMap, common.data)
        self.assertTrue(all(isinstance(row[1], float) for row in common.data))
        common.on_delete(None)
        self.assertEqual(common.GetItemCount(), 3)
        common.clear()
        self.assertEqual(common.GetItemCount(), 0)
        self.assertEqual(common.itemDataMap, [])
        common.repopulate(None)
        self.assertCountEqual(common.get_list()[:, 0], ["Ligand", "Protein"])

    def test_common_mass_files_round_trip_single_rows_and_quoted_names(self):
        dlg = self.dialog()
        ctrl = dlg.commonmassespanel
        ctrl.clear()
        dlg.add_to_common_masses("Sugar, labeled", 123.4, "User")
        path = self.folder / "saved.csv"
        with patch.object(self.tools.FileDialogs, "save_file_dialog", side_effect=[None, str(path)]):
            dlg.on_save_common_masses(None)
            self.assertFalse(path.exists())
            dlg.on_save_common_masses(None)
        ctrl.clear()
        with patch.object(self.tools.FileDialogs, "open_file_dialog", side_effect=[None, str(path)]):
            dlg.on_load_common_masses(None)
            self.assertEqual(ctrl.GetItemCount(), 0)
            dlg.on_load_common_masses(None)
        self.assertEqual(ctrl.get_list().tolist(), [["Sugar, labeled", "123.4", "User"]])
        headed = self.folder / "headed.csv"
        headed.write_text("Name,Mass,Type\nLigand,25,User\n", encoding="utf-8")
        dlg.load_common_masses(headed)
        self.assertEqual(ctrl.get_list().tolist(), [["Ligand", "25", "User"]])
        headed.write_text("", encoding="utf-8")
        dlg.load_common_masses(headed)
        self.assertEqual(ctrl.GetItemCount(), 0)


    def test_site_grid_numbers_columns_and_uses_base_mass_and_positive_weights(self):
        dlg = self.dialog()
        grid = dlg.ss.ss
        self.click(dlg, "Add Column")
        self.assertEqual(dlg.get_site_headers(), ["Site 1", "Site 2"])
        grid.InsertCols(3)
        dlg.on_add_col(newcolindex=3)
        self.assertEqual(dlg.get_site_headers(), ["Site 1", "Site 3", "Site 2"])
        self.click(dlg, "Clear All")
        self.click(dlg, "Add Row")
        self.assertGreater(grid.GetNumberRows(), 0)
        path = self.folder / "narrow-sites.csv"
        path.write_text("Name,Mass,Site 1\nFree,0,1\nLigand,80,1\n", encoding="utf-8")
        dlg.import_sites(path)
        self.assertEqual(dlg.get_site_headers(), ["Site 1"])
        dlg.ctlsitebasemass.SetValue("100")
        masses, indexes, names = dlg.get_site_masses_names()
        np.testing.assert_array_equal(masses, [100., 180.])
        np.testing.assert_array_equal(indexes, [[0], [1]])
        np.testing.assert_array_equal(names, [["Free", "Ligand"]])
        dlg.ctlsitebasemass.SetValue("invalid")
        dlg.get_site_df()
        self.assertEqual(dlg.basemass, 0)
        self.assertEqual(dlg.sdf["Mass"].tolist(), [0., 80.])

    def test_mass_import_accepts_single_or_multiple_masses_and_ignores_invalid_first_value(self):
        dlg = self.dialog()
        path = self.folder / "masses.txt"
        with patch.object(self.tools.FileDialogs, "open_file_dialog", return_value=None) as choose:
            dlg.on_import_masses(None)
            self.assertEqual(dlg.masslistbox.get_list(), [100., 200.])
            choose.return_value = str(path)
            for data, expected in (
                ("150\n", [150.]), ("0\n250\n", [150.]), ("40\n80\n", [40., 80.]), ("", [40., 80.]),
            ):
                with self.subTest(data=data):
                    path.write_text(data, encoding="utf-8")
                    with warnings.catch_warnings():
                        warnings.filterwarnings("ignore", message="loadtxt: input contained no data")
                        dlg.on_import_masses(None)
                    self.assertEqual(dlg.masslistbox.get_list(), expected)

    def test_oligomer_import_accepts_legacy_and_current_single_and_multiple_rows(self):
        dlg = self.dialog()
        path = self.folder / "oligos.txt"
        with patch.object(self.tools.FileDialogs, "open_file_dialog", return_value=None) as choose:
            dlg.on_import_oligos(None)
            self.assertEqual(len(dlg.oligomerlistbox.get_list()), 2)
            choose.return_value = str(path)
            for data, expected in (
                ("1 80 0 2 Legacy\n", [[1., 80., 0, 2, "Legacy"]]),
                ("2 90 0 1\n", [[2., 90., 0, 1, ""]]),
                ("3 70 0 2 A\n4 60 0 3 B\n", [[3., 70., 0, 2, "A"], [4., 60., 0, 3, "B"]]),
            ):
                with self.subTest(data=data):
                    path.write_text(data, encoding="utf-8")
                    dlg.on_import_oligos(None)
                    self.assertCountEqual(dlg.oligomerlistbox.get_list(), expected)

    def test_site_import_applies_file_headers_and_preserves_existing_grid_on_cancel(self):
        dlg = self.dialog()
        path = self.folder / "sites.csv"
        path.write_text("Name,Mass,Site 1,Site 2\nLigand,80,1,0\n", encoding="utf-8")
        with patch.object(self.tools.FileDialogs, "open_file_dialog", side_effect=[None, str(path)]):
            dlg.on_import_sites()
            self.assertEqual(dlg.get_site_headers(), ["Site 1"])
            dlg.on_import_sites()
        self.assertEqual(dlg.get_site_headers(), ["Site 1", "Site 2"])
        dlg.get_site_df()
        self.assertEqual(dlg.sdf.to_dict("records"), [{"Name": "Ligand", "Mass": 80., "Site 1": 1., "Site 2": 0.}])

    def test_simulation_interpolates_inside_distribution_and_zeros_outside(self):
        dlg = self.dialog()
        dlg.on_simulate(None)
        self.assertEqual(self.peaks.changed, 0)
        self.output.assert_any_call("No mass distribution loaded, cannot simulate peaks.")
        dlg.massdat = np.array([[100., 2.], [200., 10.]])
        dlg.masslistbox.populate([50., 150., 200., 250.])
        self.click(dlg, "Simulate These Masses")
        np.testing.assert_array_equal(self.peaks.masses, [50., 150., 200., 250.])
        np.testing.assert_array_equal(self.peaks.heights, [0., 6., 10., 0.])
        self.assertEqual(self.peaks.changed, 1)

    def test_autocorrelation_requires_a_mass_distribution(self):
        dlg = self.dialog()
        with patch.object(self.tools, "AutocorrWindow") as window:
            dlg.on_autocorr_window(None)
            window.assert_not_called()
            dlg.massdat = np.array([[100., 2.], [200., 10.]])
            self.click(dlg, "View Autocorrelation Plot")
            window.assert_called_once_with(dlg)
        window.return_value.initalize_dialog.assert_called_once_with(self.config, dlg.massdat)
        window.return_value.ShowModal.assert_called_once_with()

    def test_populating_mass_list_distinguishes_isolated_mixed_and_site_masses(self):
        dlg = self.dialog()
        self.click(dlg, "Populate from Isolated Oligomers")
        self.assertEqual(dlg.masslistbox.get_list(), [100., 180., 200.])
        self.click(dlg, "Populate from All Possible Oligomers")
        self.assertEqual(dlg.masslistbox.get_list(), [100., 180., 200., 280., 380.])
        dlg.add_line_to_ss("Ligand", 80)
        dlg.ctlsitebasemass.SetValue("100")
        self.click(dlg, "Populate from Site Mode")
        self.assertEqual(dlg.notebook.GetSelection(), 1)
        self.assertEqual(dlg.masslistbox.get_list(), [100., 180.])
        self.assertIsNone(dlg.oligomasslist)
        dlg.on_check_for_alt_match()
        self.assertIsNotNone(dlg.diffmatrix)

    def test_matching_buttons_use_distinct_candidate_lists_and_update_peaks(self):
        dlg = self.dialog()
        self.click(dlg, "Match Isolated Oligomers")
        self.assertEqual(dlg.matchtype, "isolated")
        self.assertEqual(dlg.notebook.GetSelection(), 0)
        self.assertEqual(dlg.matchlistbox.get_list()[:2], [[194., 200., -6., "2[A] "], [101., 100., 1., "1[A] "]])
        self.click(dlg, "Match Mixed Oligomers")
        self.assertEqual(dlg.matchtype, "all")
        self.assertIn(280., dlg.oligomasslist)
        self.assertIsNone(dlg.diffmatrix)
        dlg.add_line_to_ss("Ligand", 80)
        dlg.ctlsitebasemass.SetValue("100")
        dlg.set_tolerance(20)
        self.click(dlg, "Site Matching")
        self.assertEqual(dlg.matchtype, "site")
        self.assertEqual(dlg.notebook.GetSelection(), 1)
        self.assertEqual(dlg.matchlistbox.get_list()[0][:3], [194., 180., 14.])
        self.assertIn("Ligand", self.peaks.peaks[0].label)
        self.assertEqual(dlg.matchlistbox.mode, 0)

    def test_check_alternates_before_any_match_and_highlight_counts(self):
        dlg = self.dialog()
        ctrl = dlg.matchlistbox
        with patch.object(ctrl, "color_item", wraps=ctrl.color_item) as color:
            self.click(dlg, "Check Alternates")
        self.assertEqual(color.call_args_list, [
            call(0, [1, 1, 0]), call(1, [0, 1, 0]), call(2, [1, 0, 0]),
        ])
        self.assertTrue(np.array_equal(np.min(np.abs(dlg.diffmatrix), axis=1), [6., 1., 170.]))
        dlg.ctlmatcherror.SetValue("")
        dlg.on_check_for_alt_match()
        self.assertIsNone(dlg.tolerance)
        dlg.on_view_alt(0)
        self.assertEqual(ctrl.GetItemCount(), len(dlg.oligomasslist))

    def test_empty_and_unknown_match_modes_leave_alternate_view_closed(self):
        dlg = self.dialog()
        dlg.oligomerlistbox.clear()
        dlg.on_match(type="unknown")
        self.output.assert_any_call("Match type not recognized")
        dlg.matchtype = None
        dlg.on_view_alt()
        self.output.assert_any_call("ERROR: Need to specify the Potential Oligomers")
        self.assertIsNone(dlg.diffmatrix)
        self.assertEqual(dlg.matchlistbox.GetItemCount(), 0)
        dlg.oligomerlistbox.add_line(0, 100, 0, 2, "A")
        dlg.on_check_for_alt_match()
        self.assertIsNotNone(dlg.diffmatrix)
        dlg.oligomerlistbox.clear()
        dlg.on_match_all()
        self.assertIsNone(dlg.diffmatrix)
        dlg.matchlistbox.mode = 2
        dlg.on_view_alt()
        self.assertEqual(dlg.matchlistbox.mode, 2)

    def test_view_alternates_from_list_and_apply_selected_match(self):
        dlg = self.dialog()
        self.click(dlg, "Match Mixed Oligomers")
        ctrl = dlg.matchlistbox
        dlg.on_view_alt(-1)
        self.assertEqual(ctrl.mode, 0)
        dlg.on_view_alt()
        self.assertEqual(ctrl.mode, 1)
        self.assertEqual(dlg.peakindex, 0)
        rows = ctrl.get_list()
        self.assertEqual({row[1] for row in rows}, {180., 200.})
        self.assertNotEqual(ctrl.GetItemBackgroundColour(0), ctrl.GetItemBackgroundColour(1))
        dlg.on_view_alt(None)
        dlg.on_view_alt(-1)
        self.assertEqual(ctrl.mode, 1)
        target = next(i for i, row in enumerate(rows) if row[1] == 180.)
        self.select_rows(ctrl, target)
        ctrl.on_view_alt()
        self.assertEqual(ctrl.mode, 0)
        peak = self.peaks.peaks[0]
        self.assertEqual((peak.match, peak.matcherror, peak.label), (180., 14., "1[B] "))
        self.assertEqual(ctrl.get_list()[0], [194., 180., 14., "1[B] "])
        dlg.on_view_alt(2)
        self.assertEqual(ctrl.GetItemCount(), 0)
        self.assertEqual(ctrl.mode, 1)

    def test_site_alternate_with_one_candidate_and_unreadable_color_fallback(self):
        dlg = self.dialog()
        dlg.add_line_to_ss("Ligand", 80)
        dlg.ctlsitebasemass.SetValue("100")
        dlg.set_tolerance(20)
        dlg.on_match_sites()
        dlg.on_view_alt(0)
        ctrl = dlg.matchlistbox
        row, = ctrl.get_list()
        self.assertEqual(row[:3], [194., 180., 14.])
        self.assertIn("Ligand", row[3])
        self.assertEqual(ctrl.GetItemBackgroundColour(0), self.wx.Colour(255, 255, 255))
        ctrl.color_item(0, None)
        self.assertEqual(ctrl.GetItemBackgroundColour(0), self.wx.Colour(255, 255, 255))
        dlg.on_view_alt(0)
        self.assertIn("Ligand", self.peaks.peaks[0].label)

    def test_accept_filters_nonpositive_entries_and_persists_edits(self):
        dlg = self.dialog()
        dlg.masslistbox.populate([0., 150., -10.])
        dlg.oligomerlistbox.add_line()
        dlg.on_match_all()
        dlg.set_tolerance(10)
        with patch.object(dlg, "Destroy") as destroy, patch.object(dlg, "EndModal") as end:
            self.click(dlg, "Ok")
            destroy.assert_called_once_with()
            end.assert_called_once_with(self.wx.ID_OK)
        self.assertEqual(self.config.matchtolerance, 10.)
        np.testing.assert_array_equal(self.config.masslist, [150.])
        self.assertEqual(len(self.config.oligomerlist), 2)
        np.testing.assert_array_equal(self.config.matchlist[:, 0], ["194.0", "200.0", "-6.0", "2[A] "])

    def test_cancel_preserves_config_and_nonmodal_accept_can_clear_lists(self):
        dlg = self.dialog()
        dlg.masslistbox.clear()
        dlg.oligomerlistbox.clear()
        with patch.object(dlg, "Destroy") as destroy, patch.object(dlg, "EndModal") as end:
            self.click(dlg, "Cancel")
            destroy.assert_called_once_with()
            end.assert_called_once_with(self.wx.ID_CANCEL)
        self.assertEqual(self.config.masslist, [100., 200.])
        self.assertEqual(len(self.config.oligomerlist), 2)
        with patch.object(dlg, "Destroy") as destroy, patch.object(dlg, "EndModal", side_effect=RuntimeError):
            dlg.on_close(None)
            destroy.assert_called_once_with()
        self.assertEqual(self.config.masslist, [])
        self.assertEqual(self.config.oligomerlist, [])

    def test_match_all_preserves_explicit_tolerance(self):
        frame = self.dialog()
        frame.set_tolerance(10)
        frame.on_match_all()
        frame.on_check_for_alt_match()
        frame.on_view_alt()
        self.assertEqual(frame.matchtype, "all")
        self.assertEqual(frame.tolerance, 10.)
        self.assertEqual(frame.matchlistbox.mode, 1)
