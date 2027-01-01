"""Exercise the UPP spreadsheet and presenter with deterministic batch results."""

from importlib.util import find_spec
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

from tests._test_support import has_gui_display
from unidec.modules.matchtools import calc_pairs
from unidec.modules.peakstructure import Peaks

if find_spec("wx"):
    import wx.html  # Registers its HTML support, which fails after another test destroys its wx.App


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestUPP(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec import UPP

        cls.module = UPP
        cls.wx = UPP.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.addCleanup(self.app.Yield)

    def frame(self, icon=None):
        engine_type = self.module.BPEngine

        def make_engine(parent):
            engine = engine_type(parent)
            if icon is not None:
                engine.eng.config.iconfile = str(icon)
            return engine

        with patch.object(self.module, "BPEngine", side_effect=make_engine):
            frame = self.module.UPPApp()
        self.addCleanup(self.destroy_frame, frame)
        return frame

    def destroy_frame(self, frame):
        if frame:
            frame.Destroy()
            self.app.Yield()

    def table(self, frame, samples=("first.txt", "", "last.txt")):
        frame.ss.set_df(pd.DataFrame({"Sample name": list(samples), "Data Directory": [""] * len(samples)}))

    def files_dialog(self, frame, action, filename=None, multiple=False):
        factory = patch.object(self.wx, "FileDialog")
        with factory as create:
            dialog = create.return_value.__enter__.return_value
            dialog.ShowModal.return_value = self.wx.ID_CANCEL if filename is None else self.wx.ID_OK
            if multiple:
                dialog.GetPaths.return_value = filename
            else:
                dialog.GetPath.return_value = filename
            action(None)
        create.return_value.__exit__.assert_called_once()

    def test_open_save_drop_and_append_use_real_files_and_keep_data_on_failed_load(self):
        frame = self.frame(icon=self.directory / "missing.ico")
        self.assertIsNone(frame.icon_path)
        source = self.directory / "inputs.csv"
        pd.DataFrame({"Sample name": ["sample.txt"], "Notes": ["fresh"]}).to_csv(source, index=False)
        drop = self.module.MyFileDropTarget(frame)
        self.assertFalse(drop.OnDropFiles(0, 0, []))
        self.assertTrue(drop.OnDropFiles(0, 0, [str(source)]))
        self.assertEqual(frame.GetStatusBar().GetStatusText(0), f"Inputs: {source}")
        self.assertFalse(frame.load_file(self.directory / "wrong.dat"))
        self.assertFalse(frame.load_file(self.directory / "missing.csv"))
        self.assertEqual(frame.ss.GetCellValue(0, 0), "sample.txt")
        self.files_dialog(frame, frame.on_load_file)
        self.files_dialog(frame, frame.on_load_file, str(source))
        self.files_dialog(frame, frame.on_add_files, multiple=True)
        added = self.directory / "new.txt"
        self.files_dialog(frame, frame.on_add_files, [str(added)], multiple=True)
        self.assertEqual(frame.ss.GetCellValue(1, 0), "new.txt")
        self.assertEqual(frame.bpeng.rundf.loc[1, "Data Directory"], str(self.directory))
        self.files_dialog(frame, frame.on_save_file)
        dest = self.directory / "output.xlsx"
        self.files_dialog(frame, frame.on_save_file, str(dest))
        self.assertEqual(pd.read_excel(dest)["Sample name"].tolist(), ["sample.txt", "new.txt"])
        frame.clear_all()
        self.assertEqual(frame.ss.get_col_headers(), ["Sample name", "Data Directory"])

    def test_run_all_dispatches_checkbox_values_and_reports_completion(self):
        frame = self.frame()
        frame.useconvbox.SetValue(True)
        frame.usedeconbox.SetValue(False)
        frame.peaklistbox.SetValue(False)
        frame.pngbox.SetValue(True)
        frame.combinedbox.SetValue(False)
        frame.individualbox.SetValue(False)

        def run(**options):
            frame.bpeng.rundf["NumPeaks"] = [3, 5]
            frame.bpeng.outfile = str(self.directory / "results.xlsx")
            frame.bpeng.runtime = 2.5

        with patch.object(frame.bpeng, "run_df", side_effect=run) as processor:
            frame.on_run()
            processor.assert_not_called()
            self.table(frame)
            frame.on_run()
        processor.assert_called_once_with(decon=False, use_converted=True, write_peaks=False, allpng=True,
                                          write_html=False, individual_html=False)
        self.assertEqual(frame.bpeng.rundf["Sample name"].tolist(), ["first.txt", "last.txt"])
        self.assertEqual(frame.ss.GetCellValue(1, 2), "5")
        self.assertTrue(frame.hide_col_flag)
        self.assertEqual(frame.GetStatusBar().GetStatusText(2), "Completed: 2.5 seconds")
        with (
            patch.object(frame.bpeng, "run_df", side_effect=run),
            patch.object(frame, "on_hide_columns") as toggle_columns,
        ):
            frame.on_run()
        toggle_columns.assert_not_called()
        frame.update_progress(1, 4)
        self.assertEqual(frame.GetStatusBar().GetStatusText(2), "Processing file 2 of 4")

    def test_selected_results_merge_at_original_row_after_blank_and_write_outputs(self):
        frame = self.frame()
        self.table(frame)
        processor = frame.bpeng
        processor.outbase = str(self.directory / "selected")
        processor.runtime = 0.25
        processed = []

        def run(df, **options):
            processed.append((df.index.tolist(), df["Sample name"].tolist(), options))
            processor.pks = Peaks()
            processor.pks.add_peaks([[200, 10]])
            return df.assign(NumPeaks=1)

        with patch.object(processor, "run_df", side_effect=run) as runner:
            frame.on_run_selected(rows=[1])
            runner.assert_not_called()
            with patch.object(frame.ss, "get_selected_rows", return_value=iter([2])):
                frame.on_run_selected()
            self.assertEqual(processed[0][:2], ([2], ["last.txt"]))
            self.assertEqual(processed[0][2], dict(decon=True, use_converted=False, write_xlsx=False,
                                                    write_html=False, write_peaks=False, allpng=False,
                                                    individual_html=True))
            output = pd.read_excel(self.directory / "selected_results.xlsx")
            self.assertTrue(pd.isna(output.loc[0, "NumPeaks"]))
            self.assertEqual(output.loc[1, "NumPeaks"], 1)
            self.assertTrue((self.directory / "selected_peaks.xlsx").exists())
            frame.on_run_selected(rows=[0])
            self.assertEqual([peak.mass for peak in processor.pks.peaks], [200, 200])
            self.assertEqual(processor.rundf.at[0, "NumPeaks"], 1)
            output = pd.read_excel(self.directory / "selected_results.xlsx")
            self.assertEqual(output["NumPeaks"].tolist(), [1, 1])
            frame.peaklistbox.SetValue(False)
            with patch.object(processor, "write_peaks") as write_peaks:
                frame.on_run_selected(rows=[0])
            write_peaks.assert_not_called()
        self.assertEqual(processed[-1][1], ["first.txt"])

    def test_open_reports_and_launch_selected_sample_in_all_recipe_modes(self):
        frame = self.frame()
        processor = frame.bpeng
        outfile = self.directory / "results.xlsx"
        outfile.touch()
        with (
            patch.object(self.wx, "LaunchDefaultApplication") as launch,
            patch.object(processor, "open_all_html") as all_reports,
            patch.object(processor, "open_global_html") as global_report,
        ):
            frame.open_results_file(None)
            launch.assert_not_called()
            processor.outfile = str(outfile)
            frame.open_results_file(None)
            launch.assert_called_once_with(str(outfile))
            frame.on_open_all_html(None)
            self.table(frame)
            frame.get_from_gui()
            frame.on_open_all_html(None)
            all_reports.assert_not_called()
            processor.rundf["Reports"] = ""
            frame.on_open_all_html(None)
            all_reports.assert_called_once_with()
            frame.on_open_global_html(None)
            global_report.assert_called_once_with()
        with (
            patch.object(processor, "get_file_path", side_effect=[None, "last.txt", "last.txt", "last.txt"]) as path,
            patch.object(processor, "run_correct_pair") as pair,
            patch.object(processor, "run_dar") as dar,
            patch.object(self.module, "UniDecApp") as presenter,
        ):
            with patch.object(frame.ss, "get_selected_rows", return_value=[]):
                frame.on_open_unidec(None)
            path.assert_not_called()
            with patch.object(frame.ss, "get_selected_rows", return_value=[2]):
                for correct, drug in ((False, False), (True, True), (False, True), (False, False)):
                    processor.correct_pair_mode, processor.dar_mode = correct, drug
                    frame.on_open_unidec(None)
            self.assertEqual(path.call_args.args[0]["Sample name"], "last.txt")
            self.assertEqual(presenter.call_count, 3)
            presenter.assert_called_with(path="last.txt")
            instance = presenter.return_value
            self.assertEqual(instance.after_pick_peaks.call_count, 2)
            self.assertEqual(instance.start.call_count, 3)
            pair.assert_called_once()
            dar.assert_called_once()

    def test_empty_sequences_stay_empty_and_typed_zeros_stay(self):
        frame = self.frame()
        frame.ss.set_df(pd.DataFrame({"Sample name": ["a.txt", "b.txt"], "Tolerance": ["", "5"],
                                      "Sequence 1": ["100", "100"], "Sequence 2": ["", "0"],
                                      "Correct": ["Seq1+Seq2"] * 2}))
        frame.get_from_gui()
        table = frame.bpeng.rundf
        self.assertEqual(table["Sequence 2"].tolist(), ["", "0"])
        self.assertEqual(table["Tolerance"].tolist(), ["0", "5"])
        self.assertEqual([len(calc_pairs(row)[0]) for _, row in table.iterrows()], [0, 1])

    def test_column_visibility_filters_and_color_groups(self):
        frame = self.frame()
        frame.ss.set_df(pd.DataFrame({
            "Sample name": ["sample.txt"], "Data Directory": ["dir"], "Start Time": ["1"],
            "Mono Height": [10], "Correct %": [50], "Unused": [""],
        }))
        frame.color_columns()
        self.assertEqual(frame.ss.GetCellBackgroundColour(0, 0).GetAsString(self.wx.C2S_HTML_SYNTAX), "#D1F2EB")
        frame.on_hide_columns()
        self.assertFalse(frame.ss.IsColShown(2))
        frame.on_hide_columns()
        self.assertTrue(frame.ss.IsColShown(2))
        frame.on_hide_height_columns()
        self.assertFalse(frame.ss.IsColShown(3))
        frame.on_hide_height_columns()
        self.assertTrue(frame.ss.IsColShown(3))
        frame.on_hide_percent_columns()
        self.assertFalse(frame.ss.IsColShown(4))
        frame.on_hide_percent_columns()
        self.assertTrue(frame.ss.IsColShown(4))
        frame.on_hide_empty_columns()
        self.assertFalse(frame.ss.IsColShown(5))
        frame.reset_hidden_columns()
        self.assertTrue(frame.ss.IsColShown(5))

    def test_help_renders_parameter_tables_and_opens_utf8_html(self):
        frame = self.frame()
        fallback = self.module.HelpDlg(2, frame)
        self.assertEqual(fallback.GetTitle(), "Help")
        with patch.object(self.module, "HelpDlg", wraps=self.module.HelpDlg) as help_dialog:
            frame.on_help_page()
            help_dialog.assert_called_once_with()
        dialog = next(window for window in self.wx.GetTopLevelWindows()
                      if isinstance(window, self.module.HelpDlg) and window is not fallback)
        self.addCleanup(dialog.Destroy)
        self.assertIn("Max Drugs", dialog.htmlstr)
        self.assertIn("Data Directory", dialog.htmlstr)
        old_directory = os.getcwd()
        with patch.object(self.module.webbrowser, "open") as launch:
            try:
                os.chdir(self.directory)
                dialog.open_in_browser(None)
            finally:
                os.chdir(old_directory)
        launch.assert_called_once_with("help.html")
        self.assertEqual((self.directory / "help.html").read_text(encoding="utf-8"), dialog.htmlstr)
        frame.on_exit()
        self.app.Yield()

    def test_invalid_icon_leaves_the_pipeline_window_usable(self):
        icon = self.directory / "invalid.ico"
        icon.touch()
        with patch.object(self.wx, "Icon", side_effect=ValueError("invalid icon")):
            frame = self.frame(icon=icon)
        self.assertIsNone(frame.icon_path)
        self.assertEqual(frame.GetTitle(), "UniDec Processing Pipeline")
