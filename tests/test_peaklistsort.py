"""Peak-list interactions with real wx list controls."""

from importlib.util import find_spec
import unittest
from unittest.mock import Mock, patch

from tests._test_support import has_gui_display
from unidec.modules.peakstructure import Peaks


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestPeakListSort(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules.gui_elements import peaklistsort

        cls.module = peaklistsort
        cls.wx = peaklistsort.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)
        self.pks = Peaks()
        self.pks.add_peaks([(2000, 10), (300.25, 2), (500, 1)])
        self.pks.default_params()
        for i, peak in enumerate(self.pks.peaks):
            peak.label = ["Large", "Small", "Middle"][i]
            peak.color = [(0, 0, 0), (1, 1, 1), (0.5, 0.5, 0.5)][i]
            peak.avgmass = peak.mass + 0.12345
            peak.area = 5 + i
            peak.centroid = peak.mass + 1
            peak.dscore, peak.mscore = 0.8, 0.75
            peak.avgcharge, peak.zs = 3, [2, 4]
            peak.apexvar1, peak.avgvar1, peak.integral = 1.25, 1.5, 7.5
            peak.errorFWHM, peak.errormean, peak.errorreplicate = 0.25, 0.5, 0.75
        self.panel = self.make_panel()
        self.rows = self.panel.list_ctrl

    def make_panel(self, **kwargs):
        panel = self.module.PeakListCtrlPanel(self.frame, **kwargs)
        panel.add_data(self.pks)
        return panel

    def bind_mock(self, event):
        # Recorded wx events must be released before the app is destroyed.
        callback = Mock()
        self.addCleanup(callback.reset_mock)
        self.panel.Bind(event, callback)
        return callback

    def column(self, col):
        return [self.rows.GetItemText(row, col) for row in range(self.rows.GetItemCount())]

    def test_header_sorts_numerically_and_refresh_preserves_selected_peaks(self):
        self.rows.Select(0)
        event = self.wx.ListEvent(self.wx.wxEVT_LIST_COL_CLICK, self.rows.GetId())
        event.SetColumn(1)
        event.SetEventObject(self.rows)
        self.rows.GetEventHandler().ProcessEvent(event)
        self.assertEqual(self.column(1), ["300.25", "500", "2,000"])
        self.assertEqual(self.rows.GetFirstSelected(), 2)
        self.panel.add_data(self.pks, collab1="Avg Mass")
        self.assertEqual(self.panel.GetSortState(), (1, 1))
        self.assertEqual(self.column(4), ["Small", "Middle", "Large"])
        self.assertEqual(self.panel._item_mass(self.rows.GetFirstSelected()), 2000)
        self.panel.SortListItems(2, 0)
        self.assertEqual(self.column(2), ["10.00", "2.00", "1.00"])
        self.panel.SortListItems(4)
        self.assertEqual(self.column(4), ["Large", "Middle", "Small"])

    def test_population_modes_and_missing_values(self):
        self.pks.peaks[2].ignore = 1
        for show, label, value in [
            ("avgcharge", "Avg. Charge", "3"), ("zs", "Z", "2, 4"),
            ("integral", "Integral", "7.50"), ("area", "Area", "5.00"),
            ("diff", "Diff.", "0"), ("mscore", "DScore", "75.0"),
            ("dscore", "DScore", "80.0"), ("other", "Area", ""),
        ]:
            with self.subTest(show=show):
                self.panel.add_data(self.pks, show=show, show2="apexvar1")
                self.assertEqual(self.rows.GetColumn(3).GetText(), label)
                self.assertEqual(self.column(2), ["1.25", "1.25"])
                self.assertEqual(self.rows.GetItemText(0, 3), value)
        self.pks.peaks[0].area = None
        self.panel.add_data(self.pks, show2="avgvar1")
        self.assertEqual(self.column(2), ["1.50", "1.50"])
        self.assertEqual(self.column(3), ["", "6.00"])
        self.assertEqual(self.rows.GetItemTextColour(0), self.module.white_text)
        self.panel.SortListItems(3)
        self.assertEqual(self.column(3), ["6.00", ""])
        self.panel.add_data(self.pks, show2="unknown")
        self.assertEqual(self.column(2), ["", ""])
        self.panel.clear_list()
        self.assertEqual(self.rows.GetItemCount(), 0)
        self.assertFalse(self.panel.remove)

    def test_isodec_formats_mass_and_preserves_exact_selection(self):
        panel = self.make_panel(isodec=True)
        row = panel.list_ctrl
        self.assertEqual(row.GetItemText(1, 1), "300.250")
        row.Select(1)
        panel.add_data(self.pks, collab1="Avg Mass")
        self.assertEqual(row.GetItemText(1, 1), "300.373")
        self.assertEqual(panel._item_mass(row.GetFirstSelected()), 300.25)

    def test_menu_entries_vary_with_view_and_uncertainty(self):
        def labels(panel):
            result = []
            with patch.object(panel, "PopupMenu", side_effect=lambda menu: result.extend(
                item.GetItemLabelText() for item in menu.GetMenuItems()
            )):
                panel.on_right_click()
            return result

        self.assertIn("Color By Score", labels(self.panel))
        self.panel.errorsdisplayed = True
        self.assertIn("Hide Uncertainties", labels(self.panel))
        self.assertIn("Plot Image", labels(self.make_panel(meta=True)))
        self.assertNotIn("Centroid and Uncertainty", labels(self.make_panel(isodec=True)))
        del self.panel.popupID1
        self.assertEqual(labels(self.panel), [])

    def test_ignore_isolate_and_repopulate(self):
        self.rows.Select(0)
        self.rows.Select(1)
        callback = self.bind_mock(self.panel.EVT_DELETE_SELECTION_2)
        self.panel.on_popup_one()
        self.assertEqual(self.column(4), ["Middle"])
        self.assertEqual([p.ignore for p in self.pks.peaks], [1, 1, 0])
        self.panel.on_popup_three()
        self.rows.Select(1)
        self.rows.Select(2)
        self.panel.on_popup_two()
        self.assertEqual(self.column(4), ["Small", "Middle"])
        self.assertEqual([p.ignore for p in self.pks.peaks], [1, 0, 0])
        self.assertEqual(callback.call_count, 3)

    def test_selected_and_all_label_actions_dispatch(self):
        self.rows.Select(0)
        self.rows.Select(2)
        for event, selected, all_peaks in [
            ("EVT_CHARGE_STATE", "on_popup_four", None),
            ("EVT_MASSES", "on_popup_ten", "on_popup_eleven"),
            ("EVT_NAMES", "on_popup_label_names_select", "on_popup_label_names_all"),
            ("EVT_AREAS", "on_popup_label_areas_select", "on_popup_label_areas_all"),
            ("EVT_COLOR_PEAKS", "on_popup_color_peaks", "on_popup_color_peaks_all"),
        ]:
            callback = self.bind_mock(getattr(self.panel, event))
            getattr(self.panel, selected)()
            self.assertEqual(self.panel.selection2, [2000, 500])
            callback.assert_called_once()
            if all_peaks:
                callback.reset_mock()
                getattr(self.panel, all_peaks)()
                self.assertEqual(self.panel.selection2, [2000, 300.25, 500])
                callback.assert_called_once()

    def test_uncertainty_and_difference_use_peak_identity_after_sorting(self):
        self.panel.SortListItems(1)
        self.rows.Select(0)
        self.panel.on_popup_seven()
        self.assertEqual(self.column(1), ["301.25", "501", "2001"])
        self.assertEqual(self.rows.GetColumn(4).GetText(), "Mean Error")
        self.pks.peaks[0].errormean = self.pks.peaks[2].errormean = -1
        self.panel.on_popup_seven()
        self.assertEqual(self.rows.GetColumn(4).GetText(), "Replicate Error")
        self.panel.on_popup_six()
        self.assertEqual(self.panel.selection2, 300.25)
        self.assertEqual(float(self.rows.GetItemText(0, 3)), 0)
        self.panel.on_popup_consec_diff()
        self.assertEqual(self.rows.GetColumn(3).GetText(), "Diff.")
        self.panel.on_popup_eight()
        self.assertEqual(self.column(1), ["300.25", "500", "2,000"])
        meta = self.make_panel(meta=True)
        meta.on_popup_eight()
        self.assertEqual(meta.list_ctrl.GetColumn(3).GetText(), "")

    def test_color_marker_rename_and_image_actions(self):
        for row in (0, 1):
            self.rows.Select(row)
        mock_dialog = Mock()
        with patch.object(self.wx, "ColourDialog", return_value=mock_dialog):
            mock_dialog.ShowModal.return_value = self.wx.ID_CANCEL
            self.panel.on_popup_five()
            self.assertEqual(self.pks.peaks[0].color, (0, 0, 0))
            mock_dialog.ShowModal.return_value = self.wx.ID_OK
            for level, text in [(10, self.module.white_text), (245, self.module.black_text)]:
                mock_dialog.GetColourData.return_value.GetColour.return_value = self.wx.Colour(level, level, level)
                self.panel.on_popup_five()
                for row in (0, 1):
                    self.assertEqual(self.rows.GetItemTextColour(row), text)
                    self.assertEqual(self.pks.peaks[row].color, [level / 255] * 3)
        with patch.object(self.module.SelectMarker, "show_markers", autospec=True) as show_markers:
            show_markers.side_effect = lambda dialog, markers: dialog.on_close(Mock(GetId=Mock(return_value=1)))
            with patch.object(self.module.SelectMarker, "EndModal"):
                self.panel.on_popup_nine()
        self.assertEqual(self.column(0)[:2], [self.pks.textmarkers[1]] * 2)
        dialog = Mock(value="Renamed")
        with patch.object(self.module.miscwindows, "SingleInputDialog", return_value=dialog):
            dialog.ShowModal.return_value = self.wx.ID_CANCEL
            self.panel.on_popup_rename()
            self.assertEqual(self.rows.GetItemText(0, 4), "Large")
            dialog.ShowModal.return_value = self.wx.ID_OK
            self.panel.on_popup_rename()
        self.assertEqual(self.rows.GetItemText(0, 4), "Renamed")
        callback = self.bind_mock(self.panel.EVT_IMAGE)
        self.panel.on_popup_image()
        self.assertEqual(callback.call_args.args[0].id, 0)
        self.panel.on_popup_scorecolor()
        self.assertEqual(self.rows.GetColumn(3).GetText(), "DScore")

    def test_copy_basic_full_and_unavailable_clipboard(self):
        clipboard = Mock()
        with patch.object(self.wx, "TheClipboard", clipboard), patch.object(self.wx, "MessageBox") as warning:
            self.panel.on_popup_twelve()
            self.assertEqual(clipboard.SetData.call_args.args[0].GetText(), self.pks.copy(type="Basic"))
            self.panel.on_popup_twelve_full()
            self.assertEqual(clipboard.SetData.call_args.args[0].GetText(), self.pks.copy(type="Full"))
            clipboard.Open.return_value = False
            self.panel.on_popup_twelve()
            warning.assert_called_once()
