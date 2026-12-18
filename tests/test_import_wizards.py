"""Regression tests for the Waters and MetaUniDec import wizards."""

from importlib.util import find_spec
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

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
