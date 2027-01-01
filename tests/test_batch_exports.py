import os
import runpy
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch

import pandas as pd

from unidec import batch
from unidec.modules import peakstructure


class ExportRecordingEngine:
    def __init__(self):
        self.pks = peakstructure.Peaks()
        self.html_str = ""
        self.reset_config()

    def reset_config(self):
        self.config = SimpleNamespace(smashflag=0, peakwindow=999.0)

    def open_file(self, path, **kwargs):
        del kwargs
        self.config.filename = path
        self.config.reportfile = str(Path(path).with_suffix(".html"))

    def autorun(self, **kwargs):
        del kwargs
        name = Path(self.config.filename).name
        values = [[101.0, 11.0]] if name == "first.txt" else [[202.0, 22.0], [203.0, 23.0]]
        self.pks = peakstructure.Peaks()
        self.pks.add_peaks(values)

    def gen_html_report(self, **kwargs):
        del kwargs
        name = Path(self.config.filename).name
        masses = ", ".join(str(peak.mass) for peak in self.pks.peaks)
        self.html_str = (
            f"<h1>{name}</h1>\n<p class=\"sample\">{name}</p>\n"
            f"<table><tr><th>Masses</th><td>{masses}</td></tr></table>\n"
        )
        Path(self.config.reportfile).write_text(
            f"<html>{self.html_str}</html>", encoding="utf-8"
        )
        return self.config.reportfile


class TestBatchExports(unittest.TestCase):
    def test_global_only_reports_keep_duplicate_rows_notes_and_pairing_distinct(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ("first.txt", "second.txt", "unmatched.txt"):
                (root / name).touch()
            variable_mods = root / "variable.csv"
            variable_mods.write_text("Name,Mass\nTag,1\n", encoding="utf-8")
            engine = ExportRecordingEngine()
            engine.gen_html_report = Mock(wraps=engine.gen_html_report)
            parent = Mock()
            processor = batch.UniDecBatchProcessor(parent=parent)
            processor.eng = engine
            processor.filename = None
            processor.top_dir = directory
            frame = pd.DataFrame([
                {"Sample name": "first.txt", "Notes": "paired", "Notes Batch": 7,
                 "Variable Mod File": str(variable_mods), "Fixed Mod File": str(root / "missing.csv")},
                {"Sample name": "first.txt", "Notes": "repeat", "Variable Mod File": "missing.csv"},
                {"Sample name": "second.txt"},
                {"Sample name": "unmatched.txt", "Notes": "no match"},
            ], index=[4, 8, 12, 16]).assign(**{
                "BsAb (Correct)": [100, 101, 202, 999],
                "LC1 Mispair (Incorrect)": 500,
                "LC2 Mispair (Incorrect)": 600,
                "Tolerance (Da)": 0.25,
            })
            previous_directory = os.getcwd()
            try:
                result = processor.run_df(
                    frame, interactive=True, write_xlsx=False, write_peaks=False, individual_html=False,
                )
            finally:
                os.chdir(previous_directory)

            self.assertEqual(parent.update_progress.call_args_list, [call(i, 4) for i in (4, 8, 12, 16)])
            reports = [entry.kwargs for entry in engine.gen_html_report.call_args_list]
            self.assertEqual([report["findex"] for report in reports], [4, 8, None, None])
            self.assertTrue(all(report["interactive"] is False for report in reports))
            self.assertEqual(reports[0]["results_string"],
                             "The BsAb Pairing Calculated is: 100.0<br><br>"
                             "<strong>Notes: </strong>paired<br><br><strong>Notes Batch: </strong>7.0")
            self.assertEqual(reports[1]["results_string"],
                             "The BsAb Pairing Calculated is: 100.0<br><br><strong>Notes: </strong>repeat")
            self.assertEqual(reports[2]["results_string"], "The BsAb Pairing Calculated is: 100.0")
            self.assertEqual(reports[3]["results_string"], "<strong>Notes: </strong>no match")
            self.assertEqual(result["NumPeaks"].tolist(), [1, 1, 2, 2])
            self.assertNotIn("Reports", result)
            self.assertTrue((root / "results_report.html").is_file())

            with patch.object(batch.webbrowser, "open") as open_browser:
                processor.open_global_html()
                processor.global_html_file = str(root / "missing.html")
                processor.open_global_html()
            open_browser.assert_called_once_with(str(root / "results_report.html"))

            peaks = root / "custom-peaks.xlsx"
            results = root / "custom-results.xlsx"
            processor.write_peaks(peaks)
            processor.write_xlsx(results)
            self.assertEqual(pd.read_excel(peaks)["FileNumber"].tolist(), [4, 8, 12, 12, 16, 16])
            self.assertEqual(pd.read_excel(results)["NumPeaks"].tolist(), [1, 1, 2, 2])

    def test_console_batch_reads_csv_and_opens_only_existing_reports(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            (root / "first.txt").touch()
            source = root / "batch.csv"
            pd.DataFrame({"Sample name": ["first.txt", "missing.txt"]}).to_csv(source, index=False)
            previous_directory = os.getcwd()
            try:
                with patch("unidec.engine.UniDec", return_value=ExportRecordingEngine()), \
                        patch.object(sys, "argv", [batch.__file__, str(source)]), \
                        patch.object(batch.webbrowser, "open") as open_browser:
                    runpy.run_path(batch.__file__, run_name="__main__")
            finally:
                os.chdir(previous_directory)

            open_browser.assert_called_once_with(str(root / "first.html"))
            exported = pd.read_excel(root / "batch_results.xlsx", keep_default_na=False)
            self.assertEqual(exported["NumPeaks"].tolist(), [1, 0])
            self.assertEqual(exported["Reports"].tolist(), [str(root / "first.html"), ""])

    def test_relative_batch_keeps_the_callers_working_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            folder = root / "runs"
            folder.mkdir()
            (folder / "first.txt").touch()
            pd.DataFrame({"Sample name": ["first.txt"]}).to_csv(folder / "batch.csv", index=False)
            previous_directory = os.getcwd()
            os.chdir(root)
            try:
                processor = batch.UniDecBatchProcessor()
                processor.eng = ExportRecordingEngine()
                processor.run_file(os.path.join("runs", "batch.csv"))
                self.assertEqual(Path.cwd(), root)
                self.assertEqual(processor.rundf["NumPeaks"].tolist(), [1])
                self.assertTrue((folder / "batch_results.xlsx").is_file())
                # Rows still resolve against the table's folder after the run.
                self.assertEqual(processor.get_file_path(processor.rundf.iloc[0]), str(folder / "first.txt"))
                self.assertEqual(Path.cwd(), root)

                with patch.object(processor, "check_duplicate_filenames", side_effect=RuntimeError("stop")), \
                        self.assertRaisesRegex(RuntimeError, "stop"):
                    processor.run_df()
                self.assertEqual(Path.cwd(), root)
            finally:
                os.chdir(previous_directory)

    def test_console_batch_without_input_prints_usage(self):
        with patch.object(sys, "argv", [batch.__file__]), self.assertRaises(SystemExit) as raised:
            runpy.run_path(batch.__file__, run_name="__main__")
        self.assertEqual(raised.exception.code, "Usage: python -m unidec.batch <batch.csv or batch.xlsx>")

    def test_exports_keep_missing_and_failed_rows_between_successful_samples(self):
        with tempfile.TemporaryDirectory(prefix="unidec-batch-export-") as directory:
            root = Path(directory)
            for name in ("first.txt", "broken.txt", "last.txt"):
                (root / name).write_text("100 1\n", encoding="utf-8")
            frame = pd.DataFrame([
                {"Sample name": name, "Data Directory": directory, "Config File": config,
                 "Config m/z Peak FWHM": width, "Quant Mode": mode}
                for name, config, width, mode in (
                    ("first.txt", "valid.conf", "0.8", "Integral"),
                    ("missing.txt", "unused.conf", "1.5", "Height"),
                    ("broken.txt", "missing.conf", "bad", "Height"),
                    ("last.txt", "valid.conf", "bad", "Height"),
                )
            ], index=[10, 20, 30, 40])
            processor = batch.UniDecBatchProcessor()
            engine = ExportRecordingEngine()
            processor.eng = engine
            processor.filename = str(root / "batch.xlsx")
            processor.top_dir = directory

            def load_config(path):
                if path == "missing.conf":
                    raise FileNotFoundError(path)

            def autorun(**kwargs):
                if Path(engine.config.filename).name == "broken.txt":
                    raise RuntimeError("processing failed")
                ExportRecordingEngine.autorun(engine, **kwargs)

            engine.load_config = Mock(side_effect=load_config)
            engine.autorun = Mock(side_effect=autorun)
            engine.autointegrate = Mock(side_effect=ValueError("no integration bounds"))
            previous_directory = os.getcwd()
            try:
                result = processor.run_df(
                    frame, use_converted=False, write_html=False, individual_html=False,
                )
            finally:
                os.chdir(previous_directory)

            self.assertEqual(result.index.tolist(), [10, 20, 30, 40])
            self.assertEqual(result["Batch Error"].tolist(), ["", "", "autorun: processing failed", ""])
            self.assertNotIn("Reports", result)
            self.assertEqual(engine.load_config.call_args_list, [
                call("valid.conf"), call("missing.conf"), call("valid.conf"),
            ])
            self.assertEqual(engine.autorun.call_args_list, [
                call(auto_peak_width=False, silent=True),
                call(auto_peak_width=True, silent=True),
                call(auto_peak_width=True, silent=True),
            ])
            engine.autointegrate.assert_called_once_with()

            exported = pd.read_excel(root / "batch_results.xlsx", keep_default_na=False)
            self.assertEqual(exported["Sample name"].tolist(), ["first.txt", "missing.txt", "broken.txt", "last.txt"])
            self.assertEqual(exported["NumPeaks"].tolist(), [1, 0, 0, 2])
            self.assertEqual(exported["Batch Error"].tolist(), ["", "", "autorun: processing failed", ""])
            peaks = pd.read_excel(root / "batch_peaks.xlsx")
            self.assertEqual(peaks["Mass"].tolist(), [101, 202, 203])
            self.assertEqual(peaks["FileNumber"].tolist(), [10, 40, 40])

    def test_xlsx_peak_and_html_exports_preserve_row_and_value_associations(self):
        """Two distinct fake results expose row swaps while keeping XLSX and HTML formatting real."""
        with tempfile.TemporaryDirectory(prefix="unidec-batch-export-") as directory:
            root = Path(directory)
            for name in ("first.txt", "second.txt"):
                (root / name).write_text("100 1\n", encoding="utf-8")
            source = root / "batch.xlsx"
            pd.DataFrame(
                [
                    {
                        "Sample name": "first.txt",
                        "Data Directory": directory,
                        "Expected Value": 11.0,
                    },
                    {
                        "Sample name": "second.txt",
                        "Data Directory": directory,
                        "Expected Value": 22.0,
                    },
                ]
            ).to_excel(source, index=False)
            frame = pd.read_excel(source)

            processor = batch.UniDecBatchProcessor()
            processor.eng = ExportRecordingEngine()
            processor.filename = str(source)
            processor.top_dir = directory
            previous_directory = os.getcwd()
            try:
                result = processor.run_df(
                    frame,
                    decon=True,
                    write_html=True,
                    write_xlsx=True,
                    write_peaks=True,
                    individual_html=True,
                )
            finally:
                os.chdir(previous_directory)

            results_path = root / "batch_results.xlsx"
            peaks_path = root / "batch_peaks.xlsx"
            report_path = root / "batch_report.html"
            self.assertTrue(results_path.is_file())
            self.assertTrue(peaks_path.is_file())
            self.assertTrue(report_path.is_file())

            exported = pd.read_excel(results_path)
            self.assertEqual(exported["Sample name"].tolist(), ["first.txt", "second.txt"])
            self.assertEqual(exported["Expected Value"].tolist(), [11, 22])
            self.assertEqual(exported["NumPeaks"].tolist(), [1, 2])
            self.assertEqual([Path(path).name for path in exported["Reports"]], ["first.html", "second.html"])
            self.assertEqual(result["NumPeaks"].tolist(), [1, 2])

            peaks = pd.read_excel(peaks_path)
            self.assertEqual(peaks["Mass"].tolist(), [101, 202, 203])
            self.assertEqual(peaks["FileNumber"].tolist(), [0, 1, 1])
            self.assertEqual([Path(path).name for path in peaks["FileName"]], ["first.txt", "second.txt", "second.txt"])

            html = report_path.read_text(encoding="utf-8")
            self.assertIn("first.txt", html)
            self.assertIn("second.txt", html)
            self.assertIn("101.0", html)
            self.assertIn("202.0, 203.0", html)
            self.assertEqual(html.count("<h1>"), 1)


if __name__ == "__main__":
    unittest.main()
