"""Spreadsheet grid workflows with wx controls and an isolated clipboard."""

from importlib.util import find_spec
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import pandas as pd

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestSpreadsheet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules.isolated_packages import spreadsheet

        cls.module = spreadsheet
        cls.wx = spreadsheet.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)
        self.panel = self.module.SpreadsheetPanel(self.frame, self.frame, 3, 3)
        self.grid = self.panel.ss
        self.panel.set_col_labels(["a", "b", "c"])
        self.clipboard = Mock()
        self.clipboard.Open.return_value = True
        self.start_patch(patch.object(self.wx, "TheClipboard", self.clipboard))
        self.warning = self.start_patch(patch.object(self.wx, "MessageBox"))

    def start_patch(self, patcher):
        self.addCleanup(patcher.stop)
        return patcher.start()

    def event(self, row=-1, col=-1, key=0, ctrl=False, shift=False):
        return Mock(GetRow=Mock(return_value=row), GetCol=Mock(return_value=col),
                    GetPosition=Mock(return_value=self.wx.Point()),
                    GetKeyCode=Mock(return_value=key), ControlDown=Mock(return_value=ctrl),
                    ShiftDown=Mock(return_value=shift))

    def test_dataframe_replacement_resets_links_and_dimensions(self):
        self.grid.set_df(pd.DataFrame({"a": ["report.htm", "x" * 300, "https://example.com", "z"],
                                      "b": [1, 2, 3, 4], "c": [0, 0, 0, 0], "d": [3, 4, 5, 6]}))
        self.assertEqual(self.grid.GetNumberRows(), 4)
        self.assertTrue(self.grid.IsReadOnly(0, 0))
        self.assertTrue(self.grid.GetCellFont(0, 0).GetUnderlined())
        self.assertLessEqual(self.grid.GetColSize(0), 250)
        self.grid.set_df(pd.DataFrame({"result": ["plain"]}))
        self.assertEqual(list(self.grid.get_table()), [{"result": "plain"}])
        self.assertFalse(self.grid.IsReadOnly(0, 0))
        self.assertEqual(self.grid.GetCellTextColour(0, 0), self.grid.GetDefaultCellTextColour())
        self.grid.color_column(0, "black")
        self.grid.set_df(pd.DataFrame({"result": ["new value"]}))
        self.assertEqual(self.grid.GetCellBackgroundColour(0, 0), self.wx.BLACK)
        self.panel.add_col()
        self.grid.clear_all()
        self.assertEqual(self.grid.get_list(), [["", ""]])
        self.grid.delete_all()
        self.assertEqual(self.grid.get_selection(), [])
        self.assertEqual(self.grid.add_line(), 0)

    def test_empty_rows_and_line_insertion(self):
        self.grid.SetCellValue(1, 1, "keep")
        self.grid.remove_empty("b")
        self.assertEqual(self.grid.get_list(), [["", "keep", ""]])
        self.grid.remove_empty()
        self.grid.AppendRows()
        self.assertEqual(self.grid.add_line(a="first", b="unchanged", unknown="ignore"), 0)
        self.assertEqual(self.grid.add_line(a="second"), 1)
        self.grid.add_line(a="third")
        self.grid.AppendRows()
        self.grid.remove_empty()
        self.assertEqual(self.grid.get_df().values.tolist(),
                         [["first", "keep", "0"], ["second", "0", "0"], ["third", "0", "0"]])

    def test_sort_visibility_and_colors(self):
        self.grid.set_df(pd.DataFrame({"n": ["10", "2", "2"], "name": ["z", "b", "a"],
                                      "zero": ["0.0"] * 3, "integer": ["0"] * 3,
                                      "nan": ["nan"] * 3, "blank": [""] * 3}))
        self.grid.sort_by_selected_column(None)
        self.grid.on_hide_columns(None)
        self.start_patch(patch.object(self.grid, "GetSelectedCols", return_value=[0]))
        self.grid.sort_by_selected_column(None)
        self.assertEqual(self.grid.get_list()[0][:2], ["2", "b"])
        self.grid.sort_by_column(0)
        self.assertEqual(self.grid.get_list()[0][:2], ["10", "z"])
        self.grid.sort_by_column(1)
        self.assertEqual(self.grid.get_list()[0][:2], ["2", "a"])
        self.grid.on_hide_columns(None)
        self.assertFalse(self.grid.IsColShown(0))
        self.grid.hide_empty_columns()
        self.assertFalse(self.grid.IsColShown(2))
        for row in range(self.grid.GetNumberRows()):
            self.grid.SetCellValue(row, 5, "")
        self.assertTrue(self.grid.is_empty_column(5))
        self.grid.hide_columns_by_keyword("name")
        self.assertFalse(self.grid.IsColShown(1))
        self.grid.show_columns_by_keyword("name")
        self.assertTrue(self.grid.IsColShown(1))
        self.grid.show_all_columns()
        self.assertTrue(self.grid.IsColShown(0))
        self.grid.color_columns_by_keyword("name", "black")
        self.assertEqual(self.grid.GetCellTextColour(0, 1), self.module.white_text)
        self.grid.color_column(1, "white")
        self.assertEqual(self.grid.GetCellTextColour(0, 1), self.module.black_text)
        self.grid.set_df(pd.DataFrame({"n": ["one"]}))
        self.grid.sort_by_column(0)

    def test_selection_clipboard_clipping_and_undo(self):
        self.grid.SetGridCursor(1, 1)
        self.assertEqual(self.grid.get_selection(), [1, 1, 1, 1])
        with patch.object(self.grid, "GetSelectedRows", return_value=[1, 2]):
            self.assertEqual(list(self.grid.get_selected_rows()), [1, 2])
        with patch.object(self.grid, "GetSelectedCols", return_value=[1, 2]):
            self.assertEqual(self.grid.get_selection(), [0, 1, 2, 2])
        self.grid.SelectBlock(0, 0, 1, 1)
        self.grid.SetCellValue(0, 0, "a")
        self.grid.SetCellValue(1, 1, "b")
        self.grid.cut(None)
        self.assertEqual(self.clipboard.SetData.call_args.args[0].GetText(), "a\t\n\tb\n")
        self.assertEqual(self.grid.GetCellValue(0, 0), "")
        self.grid.undo()
        self.assertEqual(self.grid.GetCellValue(1, 1), "b")
        self.grid.ClearSelection()
        self.clipboard.GetData.side_effect = lambda data: data.SetText("x\ty\tz\r\nu\tv\tw\r\nout\r\n")
        self.grid.paste(None)
        self.assertEqual(self.grid.get_list()[1:], [["", "x", "y"], ["", "u", "v"]])
        self.warning.assert_called_with("Pasted data is out of Grid range", "Warning")
        self.grid.undo()
        self.assertEqual(self.grid.GetCellValue(1, 1), "b")
        self.clipboard.GetData.side_effect = lambda data: data.SetText("one")
        self.grid.paste(None)
        self.assertEqual(self.grid.GetCellValue(1, 1), "one")
        self.clipboard.GetData.side_effect = None
        self.assertFalse(self.grid.paste(None))
        self.clipboard.GetData.side_effect = lambda data: data.SetText("one")
        with patch.object(self.grid, "GetSelectionBlockTopLeft", return_value=[(0, 0), (2, 2)]):
            self.assertEqual(self.grid.copy(None), [])
            self.assertFalse(self.grid.paste(None))
            self.assertEqual(list(self.grid.get_selected_rows()), [])
        self.clipboard.Open.return_value = False
        self.grid.copy(None)
        self.assertFalse(self.grid.paste(None))
        self.warning.assert_called_with("Can't open the clipboard", "Warning")

    def test_label_menus_and_structural_undo(self):
        def popup(menu, position):
            labels.append([item.GetItemLabelText() for item in menu.GetMenuItems() if not item.IsSeparator()])

        labels = []
        with patch.object(self.grid, "PopupMenu", side_effect=popup):
            self.grid.on_cell_right_click(self.event(1, 1))
            self.grid.on_label_right_click(self.event())
            for event in [self.event(row=1), self.event(col=1)]:
                self.grid.on_label_right_click(event)
                with patch.object(self.grid, "IsInSelection", return_value=True):
                    self.grid.on_label_right_click(event)
        self.assertEqual(labels[0], ["Cut", "Copy", "Paste"])
        self.assertIn("Delete row", labels[1])
        self.assertIn("Delete column", labels[3])
        self.grid.undo()
        self.grid.selected_rows = [1]
        self.grid.SetRowLabelValue(1, "middle")
        self.grid.add_rows()
        self.assertEqual(self.grid.GetNumberRows(), 4)
        self.grid.undo()
        self.grid.delete_rows(None)
        self.assertEqual(self.grid.GetNumberRows(), 2)
        self.grid.undo()
        self.assertEqual(self.grid.GetRowLabelValue(1), "middle")
        self.grid.selected_cols = [1]
        self.grid.parent = Mock()
        self.grid.add_cols(None)
        self.grid.parent.on_add_col.assert_called_once_with(None, 2)
        self.grid.parent.on_add_col.side_effect = RuntimeError("no callback")
        self.grid.undo()
        self.grid.add_cols(None)
        self.grid.undo()
        self.grid.SetColLabelValue(1, "b")
        self.grid.delete_cols(None)
        self.assertEqual(self.grid.GetNumberCols(), 2)
        self.grid.undo()
        self.assertEqual(self.grid.GetColLabelValue(1), "b")
        with patch.object(self.module.misc, "SingleInputDialog", return_value=SimpleNamespace(
                ShowModal=Mock(return_value=self.wx.ID_OK), initialize_interface=Mock(), value="renamed")):
            self.grid.rename_col(None)
        self.assertEqual(self.grid.GetColLabelValue(1), "renamed")
        with patch.object(self.module.misc, "SingleInputDialog", return_value=SimpleNamespace(
                ShowModal=Mock(return_value=self.wx.ID_CANCEL), initialize_interface=Mock(), value=None)):
            self.grid.rename_col(None)
        self.assertEqual(self.grid.GetColLabelValue(1), "renamed")
        self.grid.add_history({"type": "unknown"})
        self.grid.undo()
        with patch.object(self.module.misc, "SingleInputDialog", return_value=SimpleNamespace(
                ShowModal=Mock(return_value=self.wx.ID_OK), initialize_interface=Mock(), value="unused")):
            self.grid.selected_cols = []
            self.grid.rename_col(None)

    def test_edit_shortcuts_links_and_save_formats(self):
        self.grid.SetGridCursor(0, 0)
        self.grid.SetCellValue(0, 0, "old")
        self.grid.on_change(Mock(GetEventObject=Mock(return_value=self.grid)))
        self.grid.SetCellValue(0, 0, "new")
        self.grid.on_key(self.event(key=90, ctrl=True))
        self.assertEqual(self.grid.GetCellValue(0, 0), "old")
        for key, ctrl, shift, method in [(67, True, False, "copy"), (322, True, False, "copy"),
                                         (86, True, False, "paste"), (127, False, False, "delete"),
                                         (65, True, False, "SelectAll"), (88, True, False, "cut"),
                                         (322, False, True, "paste")]:
            with self.subTest(key=key, ctrl=ctrl), patch.object(self.grid, method) as handler:
                self.grid.on_key(self.event(key=key, ctrl=ctrl, shift=shift))
                handler.assert_called_once()
        event = self.event(0, 0)
        self.grid.on_key(event)
        self.grid.open_link(event)
        self.assertEqual(event.Skip.call_count, 2)
        self.grid.SetCellValue(0, 0, "report.htm")
        with patch.object(self.module.webbrowser, "open") as browser:
            self.grid.open_link(event)
            self.grid.SetCellValue(0, 0, "https://example.com")
            self.grid.open_link(event)
        self.assertEqual([entry.args[0] for entry in browser.call_args_list], ["report.htm", "https://example.com"])
        self.grid.parent = Mock()
        self.grid.SetCellValue(0, 0, "Open In UniDec")
        self.grid.open_link(event)
        self.grid.parent.open_unidec.assert_called_once_with(0)
        self.grid.save_file()
        with tempfile.TemporaryDirectory() as directory:
            for suffix in (".csv", ".txt", ".xlsx", ".data"):
                path = Path(directory, "table" + suffix)
                self.grid.save_file(str(path))
                result = (pd.read_excel(path) if suffix == ".xlsx"
                          else pd.read_csv(path, sep="\t" if suffix == ".txt" else ","))
                self.assertEqual(result.iloc[0, 0], "Open In UniDec")

    def test_frame_and_wrapping_renderer(self):
        frame = self.module.SpreadsheetFrame(1, 1)
        self.addCleanup(frame.Destroy)
        frame.ss.SetCellValue(0, 0, "A wrapped cell")
        renderer = self.module.CutomGridCellAutoWrapStringRenderer().Clone()
        dc = self.wx.MemoryDC(self.wx.Bitmap(150, 60))
        attr = frame.ss.GetOrCreateCellAttr(0, 0)
        size = renderer.GetBestSize(frame.ss, attr, dc, 0, 0)
        self.assertGreater(size.width, 0)
        for selected in (False, True):
            renderer.Draw(frame.ss, attr, dc, self.wx.Rect(0, 0, 150, 60), 0, 0, selected)

    def test_blank_frame_keeps_requested_grid_dimensions(self):
        frame = self.module.SpreadsheetFrame(12, 8)
        self.addCleanup(frame.Destroy)
        self.assertEqual((frame.ss.GetNumberRows(), frame.ss.GetNumberCols()), (12, 8))
