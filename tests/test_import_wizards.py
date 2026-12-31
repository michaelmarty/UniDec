"""Regression tests for the Waters and MetaUniDec import wizards."""

from importlib.util import find_spec
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import has_gui_display


HAS_GUI = find_spec("wx") and has_gui_display()


def load_tests(loader, tests, pattern):
    return unittest.TestSuite([unittest.FunctionTestCase(run_import_wizard_tests)])


def run_import_wizard_tests():
    if not HAS_GUI:
        raise unittest.SkipTest("wxPython requires a graphical display")
    result = subprocess.run(
        [sys.executable, "-m", "unittest", "-q", "-b", "-f", "tests.test_import_wizards.TestImportWizards"],
        cwd=Path(__file__).resolve().parents[1], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, errors="replace", timeout=120,
    )
    if result.returncode:
        raise AssertionError(result.stdout)


@unittest.skipUnless(HAS_GUI, "wxPython requires a graphical display")
class TestImportWizards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec import ImportWizard as waters
        from unidec.metaunidec.meta_import_wizard import meta_import_wizard as meta

        cls.waters = waters
        cls.meta = meta
        cls.wx = wx
        cls.app = wx.App(False)
        cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.spectrum = self.root / "spectrum.txt"
        self.data = np.array([[100., 1.], [101., 2.], [102., 4.]])
        np.savetxt(self.spectrum, self.data)
        raw = self.root / "sample2.raw"
        raw.mkdir()
        (raw / "_HEADER.TXT").write_text("$$ Sample Description: Test specimen\n", encoding="ascii")
        (self.root / "sample10.raw").mkdir()
        (self.root / "_hidden.raw").mkdir()
        (self.root / ".hidden.txt").touch()

    def make_wizard(self, module):
        with patch.object(module.FileDialogs, "default_dir", str(self.root)):
            wizard = module.ImportWizard(None, dir=str(self.root))
        self.addCleanup(self.destroy_wizard, wizard)
        return wizard

    def destroy_wizard(self, wizard):
        wizard.Destroy()
        self.app.Yield()

    @staticmethod
    def tree_items(wizard):
        tree = wizard.tree
        item, cookie = tree.GetFirstChild(tree.GetRootItem())
        items = {}
        while item.IsOk():
            items[tree.GetItemText(item)] = item
            item, cookie = tree.GetNextChild(tree.GetRootItem(), cookie)
        return items

    def test_tree_filters_paths_and_retains_description_behavior(self):
        for module, names in ((self.waters, ["sample2.raw", "sample10.raw"]),
                              (self.meta, ["sample2.raw", "sample10.raw", "spectrum.txt"])):
            with self.subTest(wizard=module.__name__):
                wizard = self.make_wizard(module)
                items = self.tree_items(wizard)
                self.assertEqual(list(items), names)
                wizard.tree.SelectItem(items["sample2.raw"])
                path = wizard.tree.GetItemData(items["sample2.raw"])
                self.assertEqual(Path(path), self.root / "sample2.raw")
                wizard.my_tree.raw_file_info(path)
                if module is self.waters:
                    self.assertIn("Test specimen", wizard.desc.GetValue())
                else:
                    self.assertEqual(wizard.desc.GetValue(), "")

    def test_tree_events_reload_nested_folders_and_handle_stale_paths(self):
        from unidec.modules.gui_elements import import_wizard as shared

        nested = self.root / "parent" / "child" / "grandchild" / "deep" / "deeper"
        nested.mkdir(parents=True)
        wizard = self.make_wizard(self.meta)
        tree = wizard.tree
        panel = wizard.my_tree
        root = tree.GetRootItem()
        panel.populate_tree()
        self.assertEqual(tree.GetRootItem(), root)
        parent = self.tree_items(wizard)["parent"]
        child = tree.GetFirstChild(parent)[0]
        panel.on_item_expanded(SimpleNamespace(GetItem=lambda: child))
        grandchild = tree.GetFirstChild(child)[0]
        self.assertEqual(tree.GetItemText(grandchild), "grandchild")
        deep = tree.GetFirstChild(grandchild)[0]
        self.assertFalse(tree.GetFirstChild(deep)[0].IsOk())

        no_item = SimpleNamespace(GetItem=self.wx.TreeItemId, Skip=Mock())
        panel.on_selected_changed(no_item)
        panel.on_activate(no_item)
        panel.on_item_expanded(no_item)
        no_item.Skip.assert_called_once_with()
        panel.item = grandchild
        panel.on_activate(None)
        self.assertTrue(tree.IsExpanded(grandchild))
        deep = tree.GetFirstChild(grandchild)[0]
        self.assertEqual(tree.GetItemText(tree.GetFirstChild(deep)[0]), "deeper")
        panel.on_activate(None)
        self.assertFalse(tree.IsExpanded(grandchild))
        panel.on_item_expanded(SimpleNamespace(GetItem=lambda: grandchild))
        self.assertEqual(tree.GetItemText(tree.GetFirstChild(grandchild)[0]), "deep")

        with patch.object(shared.os, "listdir", return_value=["vanished.txt"]):
            panel.reload_children()
        self.assertFalse(tree.GetFirstChild(grandchild)[0].IsOk())
        with patch.object(shared.os, "listdir", side_effect=OSError("folder was removed")):
            panel.reload_children()
        self.assertFalse(tree.GetFirstChild(grandchild)[0].IsOk())

    def test_folder_picker_and_manual_path_changes_repopulate_the_tree(self):
        wizard = self.make_wizard(self.waters)
        new_root = self.root / "chosen"
        new_root.mkdir()
        (new_root / "new.raw").mkdir()
        with patch.object(self.waters.FileDialogs, "open_dir_dialog", side_effect=[None, str(new_root)]):
            wizard.get_folder_path(None)
            self.assertEqual(Path(wizard.folder_path.GetValue()), self.root)
            wizard.get_folder_path(None)
        self.assertEqual(list(self.tree_items(wizard)), ["new.raw"])
        wizard.folder_path.SetValue(str(self.root))
        wizard.on_folder_path_change(None)
        self.assertIn("sample2.raw", self.tree_items(wizard))
        with patch.object(wizard, "Close") as close:
            wizard.close(None)
        close.assert_called_once_with()

    def test_shared_grid_menu_targets_the_clicked_cell_and_resizes_columns(self):
        wizard = self.make_wizard(self.waters)
        grid = wizard.my_grid
        grid.AppendRows(3)
        for row in range(3):
            grid.SetCellValue(row, 0, f"sample{row}.raw")
        grid.SetCellValue(0, 1, "1.5")
        seen_labels = []

        def select_fill_down(menu):
            item, = menu.GetMenuItems()
            seen_labels.append(item.GetItemLabelText())
            menu.ProcessEvent(self.wx.CommandEvent(self.wx.EVT_MENU.typeId, item.GetId()))

        cell = SimpleNamespace(GetRow=lambda: 0, GetCol=lambda: 1)
        with patch.object(grid, "PopupMenu", side_effect=select_fill_down):
            grid.showPopupMenu(cell)
            grid.showPopupMenu(cell)
        self.assertEqual(seen_labels, ["Fill Down", "Fill Down"])
        self.assertEqual([grid.GetCellValue(row, 1) for row in range(3)], ["1.5"] * 3)
        grid.sneaky_resize(3000)
        self.assertGreater(grid.GetColSize(0), grid.GetColSize(1))
        self.assertEqual(grid.GetColSize(grid.GetNumberCols() - 1), 0)
        grid.remove_row(None)
        grid.SelectRow(1)
        with redirect_stdout(StringIO()) as selection:
            grid.remove_row(None)
        self.assertEqual(selection.getvalue().strip(), "[1]")

    def test_fill_down_keeps_mode_specific_overwrite_rule_and_stops_at_a_gap(self):
        for module, expected in ((self.waters, ["new", "new", "new", "new", "", "untouched"]),
                                 (self.meta, ["new", "old", "new", "new", "", "untouched"])):
            with self.subTest(wizard=module.__name__):
                grid = self.make_wizard(module).my_grid
                grid.AppendRows(6)
                for row, (filename, value) in enumerate(zip(
                        ["first", "second", "third", "fourth", "", "last"],
                        ["new", "old", "None", "   ", "", "untouched"])):
                    grid.SetCellValue(row, 0, filename)
                    grid.SetCellValue(row, 1, value)
                grid.row, grid.col = 0, 1
                grid.fill_down(None)
                self.assertEqual([grid.GetCellValue(row, 1) for row in range(6)], expected)
                self.assertEqual(grid.next_free_row(), 4)
                grid.clear_all(None)
                self.assertEqual(grid.next_free_row(), 0)

    def test_waters_descriptions_include_optional_instrument_parameters(self):
        tree = self.make_wizard(self.waters).my_tree
        raw = self.root / "sample2.raw"
        (raw / "_HEADER.TXT").write_text(
            "Ignored header\n$$ Sample Description: Test specimen\n", encoding="ascii")
        (raw / "_extern.inf").write_text("Source=ESI\nVoltage=100\n", encoding="ascii")
        description = tree.raw_description(raw)
        self.assertIn("Test specimen", description)
        self.assertIn("Source=ESI\nVoltage=100\n", description)
        self.assertNotIn("Ignored header", description)
        self.assertEqual(tree.raw_description(self.root / "sample10.raw"), "")

    def test_tag_formatters_preserve_labels_and_report_unknown_keys(self):
        from unidec.metaunidec.meta_import_wizard import MetaTagTypes
        from unidec.modules.waters_import_wizard import TagTypes

        for tags, label in ((MetaTagTypes, "Full Path"), (TagTypes, "File Path")):
            with self.subTest(tags=tags.__name__), redirect_stdout(StringIO()) as console:
                self.assertEqual(tags.format_tag_name(tags.FILE_PATH), label)
                self.assertIsNone(tags.format_tag_name("unrecognized"))
                self.assertIn("Unknown tag_type: unrecognized", console.getvalue())

    def test_meta_grid_reports_headers_with_no_rows_and_grows_on_load(self):
        grid = self.make_wizard(self.meta).my_grid
        grid.set_labels(1)
        labels, rows = grid.get_data()
        self.assertEqual(rows, [])
        self.assertEqual(labels[3], "Scan Start")
        values = [
            ["first", 12, 24, 2, 4, "first.raw"],
            ["second", 14, 28, 5, 9, "second.raw"],
        ]
        grid.load_data(values)
        self.assertEqual(grid.get_data(), (labels, [[str(value) for value in row] for row in values]))

    def test_meta_bounded_import_passes_time_or_scan_range_and_saves_the_result(self):
        import h5py

        importer_module = self.meta.meta_data_importer
        rows = [["Specimen", "12", "24", "2", "4", str(self.spectrum)]]
        for mode, keyword in ((0, "time_range"), (1, "scan_range")):
            with self.subTest(mode=mode):
                project = self.root / f"bounded-{mode}.hdf5"
                with patch.object(importer_module.ImporterFactory, "create_importer") as create:
                    create.return_value.get_avg_scan.return_value = self.data.copy()
                    importer_module.auto_from_wizard(rows, str(project), mode)
                create.assert_called_once_with(str(self.spectrum))
                create.return_value.get_avg_scan.assert_called_once_with(**{keyword: (2., 4.)})
                with h5py.File(project) as hdf:
                    spectrum = hdf["ms_dataset"]["0"]
                    np.testing.assert_allclose(spectrum["raw_data"], self.data)
                    self.assertEqual(spectrum.attrs["name"], "Specimen")

        invalid = self.root / "invalid.hdf5"
        with self.assertRaisesRegex(ValueError, "Unknown MetaUniDec import mode"):
            importer_module.auto_from_wizard(rows, str(invalid), 2)
        self.assertFalse(invalid.exists())

    def test_waters_selected_raw_becomes_the_same_csv_and_converter_input(self):
        from unidec.modules.waters_import_wizard import TagTypes as tt

        wizard = self.make_wizard(self.waters)
        self.assertEqual(wizard.rb.GetSelection(), 2)
        wizard.tree.SelectItem(self.tree_items(wizard)["sample2.raw"])
        raw_path = str(self.root / "sample2.raw")
        fields = dict.fromkeys(wizard.my_grid.col_conv["ms"], "")
        fields.update({tt.TYPE: "ms", tt.FILE_NAME: "sample2.raw", tt.FILE_PATH: raw_path, tt.FUNCTION: 1})
        with patch.object(self.waters.data_importer, "parse_file", return_value=fields) as parse:
            wizard.add_file(None)
        parse.assert_called_once_with(raw_path, exp_type="ms", directory=str(self.root))
        with patch.object(self.waters.FileDialogs, "save_file_dialog", return_value=str(self.root / "waters")):
            exported = Path(wizard.export_file(None))
        self.assertEqual(exported.name, "waters_ionMS_import.csv")
        rows = exported.read_text().splitlines()
        self.assertEqual(rows[0], "ionMS import wizard,MS,")
        self.assertEqual(rows[2].split(",")[:9], ["sample2.raw", "", "", "", "", "1", "", "", raw_path])
        with patch.object(self.waters.data_importer, "auto_from_wizard") as convert:
            wizard.export_then_load(None)
        convert.assert_called_once_with(rows, str(self.root))

    def test_meta_selected_file_and_edited_metadata_are_written_to_hdf5(self):
        import h5py

        wizard = self.make_wizard(self.meta)
        self.assertEqual(wizard.rb.GetSelection(), 0)
        wizard.tree.SelectItem(self.tree_items(wizard)[self.spectrum.name])
        wizard.add_file(None)
        wizard.my_grid.SetCellValue(0, 1, "12")
        wizard.my_grid.SetCellValue(0, 2, "24")
        with patch.object(self.meta.FileDialogs, "save_file_dialog", return_value=str(self.root / "meta")):
            exported = Path(wizard.export_file(None))
        self.assertEqual(exported.name, "meta_import.csv")
        rows = exported.read_text().splitlines()
        self.assertEqual(rows[0], "MetaUniDec Import Wizard,Time,")
        self.assertEqual(rows[2], f"spectrum.txt,12,24,None,None,{self.spectrum},")
        project = self.root / "meta.hdf5"
        wizard.auto(file_path=str(project))
        with h5py.File(project) as hdf:
            dataset = hdf["ms_dataset"]
            spectrum = dataset["0"]
            np.testing.assert_allclose(spectrum["raw_data"], self.data)
            self.assertEqual(float(spectrum.attrs[dataset.attrs["v1name"]]), 12.)
            self.assertEqual(float(spectrum.attrs[dataset.attrs["v2name"]]), 24.)

    def test_waters_export_and_drop_restore_each_mode_and_rows(self):
        from unidec.modules.waters_import_wizard import TagTypes as tt

        source = self.make_wizard(self.waters)
        destination = self.make_wizard(self.waters)
        source.tree.SelectItem(self.tree_items(source)["sample2.raw"])
        raw = str(self.root / "sample2.raw")
        for mode, kind, title in ((0, "linear", "Linear"), (1, "t-wave", "T-wave"),
                                  (2, "ms", "MS"), (3, "ms times", "MS Times")):
            with self.subTest(mode=mode):
                source.rb.SetSelection(mode)
                source.my_grid.EvtDriftType(n=mode)
                fields = dict.fromkeys(source.my_grid.col_conv[kind], "")
                fields.update({tt.TYPE: kind, tt.FILE_NAME: "sample2.raw", tt.FILE_PATH: raw})
                with patch.object(self.waters.data_importer, "parse_file", side_effect=[None, fields]) as parse:
                    source.add_file(None)
                    self.assertEqual(source.my_grid.next_free_row(), 0)
                    source.add_file(None)
                parse.assert_called_with(raw, exp_type=kind, directory=str(self.root))
                path = self.root / ("import_ionMS_import.csv" if mode % 2 else "import.csv")
                with patch.object(self.waters.FileDialogs, "save_file_dialog", return_value=str(path)):
                    self.assertEqual(source.export_file(None), str(path))
                rows = path.read_text().splitlines()
                self.assertEqual(rows[0], f"ionMS import wizard,{title},")
                path.write_text("\n".join(rows[:2] + ["# comment", "", rows[2], ""]))
                destination.rb.SetSelection((mode + 1) % 4)
                destination.my_grid.ClearGrid()
                self.assertTrue(destination.GetDropTarget().OnDropFiles(0, 0, [str(path)]))
                self.assertEqual(destination.rb.GetSelection(), mode)
                self.assertEqual(destination.my_grid.GetCellValue(0, 0), "sample2.raw")
                self.assertEqual(list(destination.my_grid.column_labels().values()),
                                 list(source.my_grid.column_labels().values()))
                with patch.object(self.waters.data_importer, "auto_from_wizard") as converter:
                    source.export_then_load(None)
                self.assertEqual(converter.call_args.args[0][0].lower(), rows[0].lower())
                self.assertEqual(converter.call_args.args[0][2], rows[2])

        second = source.my_grid.next_free_row()
        source.my_grid.SetCellValue(second, 0, "second.raw")
        with patch.object(source.rb, "GetSelection", return_value=-1), \
                patch.object(self.waters.data_importer, "auto_from_wizard") as convert:
            source.export_then_load(None)
        self.assertTrue(convert.call_args.args[0][-1].startswith("second.raw,"))
        with patch.object(self.waters.FileDialogs, "save_file_dialog", return_value=str(path)):
            source.export_file(None)
        self.assertTrue(path.read_text().splitlines()[-1].startswith("second.raw,"))

        folder = self.root / "elsewhere"
        folder.mkdir()
        self.assertTrue(destination.GetDropTarget().OnDropFiles(
            0, 0, [str(folder), str(self.root / "missing")]))
        self.assertEqual(destination.my_tree.path, str(folder))
        self.assertEqual(destination.folder_path.GetValue(), str(folder))

    def test_waters_csv_conversion_and_dialog_cancellation(self):
        wizard = self.make_wizard(self.waters)
        empty = self.root / "empty.csv"
        empty.touch()
        wizard.load_file(empty)
        self.assertEqual(wizard.my_grid.next_free_row(), 0)
        path = self.root / "import.csv"
        path.write_text("ionMS import wizard,Unknown,\nFilename\n# comment\n\nfile.raw\n")
        wizard.load_file(path)
        self.assertEqual(wizard.rb.GetSelection(), 2)
        self.assertEqual(wizard.my_grid.GetCellValue(0, 0), "file.raw")
        path.write_text("Other header\nFilename\nnext.raw\n")
        wizard.load_file(path)
        self.assertEqual(wizard.my_grid.GetCellValue(1, 0), "next.raw")
        path.write_text("ionMS import wizard\nFilename\n")
        wizard.load_file(path)
        self.assertEqual(wizard.rb.GetSelection(), 2)

        with patch.object(self.waters.data_importer, "auto_from_wizard") as convert:
            wizard.auto(None, file_path=path)
            convert.assert_called_once_with(["ionMS import wizard\n", "Filename\n"], str(self.root))
            convert.reset_mock()
            with patch.object(self.waters.FileDialogs, "open_file_dialog", return_value=None):
                wizard.auto(None)
                wizard.auto(None, filtered_lines=["header"])
                wizard.my_grid.ClearGrid()
                wizard.export_then_load(None)
            convert.assert_not_called()
            path.write_text("# comment\n\nheader\nfile.raw\n")
            with patch.object(self.waters.FileDialogs, "open_file_dialog", return_value=str(path)):
                wizard.auto(None)
            convert.assert_called_once_with(["header\n", "file.raw\n"], str(self.root))
        with patch.object(self.waters.FileDialogs, "save_file_dialog", return_value=str(path)):
            self.assertIsNone(wizard.export_file(None))
        with patch.object(self.waters.FileDialogs, "save_file_dialog", return_value=None):
            self.assertIsNone(wizard.export_file(None))

    def test_waters_csv_sets_mode_and_filename(self):
        path = self.root / "import.csv"
        path.write_text("ionMS import wizard,MS Times,\nFilename\nsample2.raw\n")
        wizard = self.make_wizard(self.waters)
        wizard.load_file(str(path))
        self.assertEqual(wizard.rb.GetSelection(), 3)
        self.assertEqual(wizard.my_grid.GetCellValue(0, 0), "sample2.raw")

    def test_mode_event_relabels_and_clears_the_grid(self):
        for module, modes in ((self.waters, [(0, "Pusher"), (1, "Calibration 1"),
                                            (2, "Scan Start"), (3, "Time Start")]),
                              (self.meta, [(0, "Time Start"), (1, "Scan Start")])):
            wizard = self.make_wizard(module)
            for mode, label in modes:
                with self.subTest(wizard=module.__name__, mode=mode):
                    grid = wizard.my_grid
                    grid.SetCellValue(grid.next_free_row(), 0, "previous file")
                    event = self.wx.CommandEvent(self.wx.EVT_RADIOBOX.typeId, wizard.rb.GetId())
                    event.SetEventObject(wizard.rb)
                    event.SetInt(mode)
                    self.assertTrue(wizard.GetEventHandler().ProcessEvent(event))
                    self.assertIn(label, grid.column_labels().values())
                    self.assertEqual(grid.GetCellValue(0, 0), "")

    def test_meta_scan_csv_restores_scan_headers_and_values(self):
        wizard = self.make_wizard(self.meta)
        path = self.root / "scans.csv"
        path.write_text("MetaUniDec Import Wizard,Scans,\n"
                        "File Name,Variable 1,Variable 2,Scan Start,Scan End,Full Path\n"
                        f"first,12,24,2,5,{self.spectrum},\n"
                        f"second,13,25,3,8,{self.spectrum},\n")
        wizard.import_file(file_path=str(path))
        self.assertEqual(wizard.rb.GetSelection(), 1)
        labels, rows = wizard.my_grid.get_data()
        self.assertEqual([labels[3], labels[4]], ["Scan Start", "Scan End"])
        self.assertEqual(rows, [["first", "12", "24", "2", "5", str(self.spectrum)],
                                ["second", "13", "25", "3", "8", str(self.spectrum)]])

    def test_meta_single_row_csv_keeps_quoted_metadata_and_honors_cancel(self):
        wizard = self.make_wizard(self.meta)
        with patch.object(self.meta.FileDialogs, "save_file_dialog", return_value=None), \
                patch.object(self.meta.meta_data_importer, "auto_from_wizard") as convert:
            self.assertIsNone(wizard.export_file(None))
            wizard.auto()
            convert.assert_not_called()
        stem = str(self.root / "time_data")
        with patch.object(self.meta.FileDialogs, "save_file_dialog", return_value=stem):
            self.assertIsNone(wizard.export_file(None))
            wizard.tree.SelectItem(self.tree_items(wizard)["spectrum.txt"])
            with patch.object(self.meta.meta_data_importer, "parse_file", return_value=None):
                wizard.add_file(None)
            self.assertEqual(wizard.my_grid.next_free_row(), 0)
            wizard.add_file(None)
            wizard.my_grid.SetCellValue(0, 1, "sample, β")
            path = wizard.export_file(None)
        self.assertEqual(path, stem + "_import.csv")
        self.assertIn('"sample, β"', Path(path).read_text(encoding="utf-8"))
        exact_path = str(self.root / "chosen.csv")
        with patch.object(self.meta.FileDialogs, "save_file_dialog", return_value=exact_path):
            self.assertEqual(wizard.export_file(None), exact_path)
        self.assertEqual(Path(exact_path).read_bytes(), Path(path).read_bytes())
        wizard.my_grid.ClearGrid()
        blank = self.root / "blank.csv"
        blank.touch()
        with patch.object(self.meta.FileDialogs, "open_file_dialog", side_effect=[None, blank, path]):
            wizard.import_file()
            wizard.import_file()
            self.assertEqual(wizard.my_grid.next_free_row(), 0)
            wizard.import_file()
        self.assertEqual(wizard.my_grid.GetCellValue(0, 1), "sample, β")
        self.assertEqual(wizard.my_grid.next_free_row(), 1)
        with patch.object(self.meta.FileDialogs, "save_file_dialog", return_value="project.hdf5"), \
                patch.object(self.meta.meta_data_importer, "auto_from_wizard") as convert:
            wizard.auto()
        convert.assert_called_once_with(wizard.my_grid.get_data()[1], "project.hdf5", 0)

    def test_meta_conversion_wizard_uses_the_existing_application(self):
        wizard = self.make_wizard(self.meta)
        with patch.object(self.wx, "App") as create_app:
            wizard.on_conversion_wizard()
        self.assertEqual(len([view for view in wizard.GetChildren() if isinstance(view, self.waters.ImportWizard)]), 1)
        create_app.assert_not_called()
        self.assertIs(self.wx.GetApp(), self.app)
