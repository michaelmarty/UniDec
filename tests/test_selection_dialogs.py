"""Regression tests for Manual Selection and Smash Selection."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import has_gui_display


# Each dialog keeps its own config field and labels.
DIALOGS = (
    ("ManualSelection", "manuallist", "Manually Assign Masses", "Manually Set Masses", "Manual List"),
    ("SmashSelection", "smashlist", "Select Noise Peaks to Smash", "Define Smash Range", "Smash List"),
)
MODES = (
    (0, 0, ("m/z value (Th)", "+/-"), "Normalized Intensity"),
    (1, 0, ("m/z value (Th)", "+/-", "Arrival Time (ms)", "+/-"), "Arrival Time (ms)"),
    (0, 1, ("m/z value (Th)", "+/-", "Charge", "+/-"), "Charge"),
)


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestSelectionDialogs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import ManualSelectionWindow
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx = wx
        cls.selection = ManualSelectionWindow
        cls.config_type = UniDecConfig
        cls.app = wx.App(False)
        cls.addClassCleanup(cls.app.Destroy)

    def make_dialog(self, name, field, imflag, cdmsflag, row, *, data_available=True):
        config = self.config_type()
        config.imflag = imflag
        config.cdmsflag = cdmsflag
        config.discreteplot = 1
        setattr(config, field, [row])
        data = None
        if data_available:
            if imflag or cdmsflag:
                data = np.array([[100, 3, 1], [100, 5, 2], [120, 3, 3], [120, 5, 4]])
            else:
                data = np.array([[100, 0.5], [120, 1.0]])
        dialog = getattr(self.selection, name)(None)
        self.addCleanup(self.destroy_dialog, dialog)
        dialog.initiate_dialog(config, data)
        return dialog, config

    def destroy_dialog(self, dialog):
        dialog.Destroy()
        self.app.Yield()

    def click(self, dialog, label):
        button = self.wx.FindWindowByLabel(label, dialog)
        event = self.wx.CommandEvent(self.wx.EVT_BUTTON.typeId, button.GetId())
        event.SetEventObject(button)
        self.assertTrue(button.GetEventHandler().ProcessEvent(event))

    def test_layout_and_plot_in_ms_im_and_cd_modes(self):
        for name, field, title, actions, list_label in DIALOGS:
            for imflag, cdmsflag, columns, ylabel in MODES:
                with self.subTest(dialog=name, imflag=imflag, cdmsflag=cdmsflag):
                    row = [110, 5, 4, 0.5][:len(columns)]
                    if field == "manuallist":
                        columns = (*columns, "Charge")
                        row.append(6)
                        if cdmsflag:
                            ylabel = "Arrival Time (ms)"
                    dialog, _ = self.make_dialog(name, field, imflag, cdmsflag, row)
                    control = dialog.masslistbox.list
                    self.assertEqual(dialog.GetTitle(), title)
                    self.assertIsNotNone(self.wx.FindWindowByLabel(actions, dialog))
                    self.assertIsNotNone(self.wx.FindWindowByLabel(list_label, dialog))
                    self.assertEqual(
                        tuple(control.GetColumn(i).GetText() for i in range(control.GetColumnCount())), columns
                    )
                    self.assertEqual(control.get_list(), [row])
                    with patch.object(dialog.plot1, "repaint", wraps=dialog.plot1.repaint) as repaint:
                        self.click(dialog, "Plot Manual Assignments")
                    self.assertEqual(repaint.call_args.kwargs.get("resetzoom", False), field == "smashlist")
                    axes = dialog.plot1.subplot1
                    self.assertEqual(dialog.plot1.ylabel, ylabel)
                    (region,) = [patch for patch in axes.patches if patch.get_visible()]
                    self.assertEqual((region.get_x(), region.get_width()), (105, 10))
                    self.assertEqual((region.get_y(), region.get_height()),
                                     (3.5, 1) if imflag or cdmsflag else (0.5, 0.5))

                    axes.set_xlim(100, 120)
                    axes.set_ylim(2, 6)
                    self.click(dialog, "Add from Plot Zoom Range")
                    added = [110, 10, 4, 2][:len(row) - (field == "manuallist")]
                    if field == "manuallist":
                        added.append(0)
                    self.assertEqual(control.get_list(), [row, added])
                    self.click(dialog, "Manual Add Species")
                    self.assertEqual(control.get_list()[-1], [0] * len(row))

    def test_import_and_delete_selected_rows(self):
        for name, field, *_ in DIALOGS:
            for imflag in (0, 1):
                with self.subTest(dialog=name, imflag=imflag), TemporaryDirectory() as temp:
                    row = [110, 5, 4, 0.5][:2 + 2 * imflag]
                    if field == "manuallist":
                        row.append(6)
                    dialog, _ = self.make_dialog(name, field, imflag, 0, row)
                    control = dialog.masslistbox.list
                    path = Path(temp, "ranges.txt")
                    imported = [125, *row[1:]]
                    for entries, expected in (
                        ([imported], [imported]),
                        ([[1] * (len(row) + 1)], [imported]),
                        ([row, [0] * len(row), imported], [row, [0] * len(row), imported]),
                    ):
                        np.savetxt(path, entries)
                        with patch.object(self.selection.FileDialogs, "open_file_dialog", return_value=path):
                            self.click(dialog, "Import from File")
                        self.assertEqual(control.get_list(), expected)
                    control.Select(0)
                    control.Select(2)
                    panel = dialog.masslistbox
                    event = self.wx.CommandEvent(self.wx.EVT_MENU.typeId, panel.popupID1)
                    self.assertTrue(panel.ProcessEvent(event))
                    self.assertEqual(control.get_list(), [[0] * len(row)])
                    self.click(dialog, "Clear List")
                    self.assertEqual(control.get_list(), [])

    def test_ok_saves_only_selected_mode_and_cancel_retains_config(self):
        for name, field, *_ in DIALOGS:
            with self.subTest(dialog=name):
                row = [110, 5, 6] if field == "manuallist" else [110, 5]
                other_field = "smashlist" if field == "manuallist" else "manuallist"
                dialog, config = self.make_dialog(name, field, 0, 0, row)
                setattr(config, other_field, [[150, 7]])
                control = dialog.masslistbox.list
                edited = [120, *row[1:]]
                control.populate([[0] * len(row), edited])
                with patch.object(dialog, "Destroy"), patch.object(dialog, "EndModal") as end_modal:
                    self.click(dialog, "Cancel")
                    end_modal.assert_called_once_with(self.wx.ID_CANCEL)
                    self.assertEqual(getattr(config, field), [row])
                    end_modal.reset_mock()
                    self.click(dialog, "Ok")
                    end_modal.assert_called_once_with(self.wx.ID_OK)
                    np.testing.assert_array_equal(getattr(config, field), [edited])
                    self.assertEqual(getattr(config, other_field), [[150, 7]])
                    control.clear()
                    self.click(dialog, "Ok")
                    self.assertEqual(getattr(config, field), [])

    def test_smash_can_open_without_plot_data(self):
        dialog, _ = self.make_dialog("SmashSelection", "smashlist", 0, 0, [110, 5], data_available=False)
        self.assertEqual(dialog.masslistbox.list.get_list(), [[110, 5]])
        self.assertFalse(dialog.plot1.flag)
