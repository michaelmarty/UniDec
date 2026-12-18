import os
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pandas as pd

from unidec import batch
from unidec.modules import peakstructure


class TestBatchParameters(unittest.TestCase):
    @staticmethod
    def _engine(**values):
        defaults = dict(
            smashflag=7, peakwindow=-1, peakthresh=-1, masslb=-1, massub=-1,
            minmz=-1, maxmz=-1, startz=-1, endz=-1, massbins=-1, mzsig=-1,
            psfun=-1, integratelb=-1, integrateub=-1, datanorm=-1, subbuff=-1,
            subtype=-1, mzbins=-1, linflag=-1, smooth=-1, peaknorm=-1,
            kernel="unchanged", doubledec=False, smashfile="unchanged",
            import_smashfile=Mock(),
        )
        defaults.update(values)
        return SimpleNamespace(config=SimpleNamespace(**defaults))

    def test_every_numeric_column_accepts_numeric_strings(self):
        engine = self._engine()
        row = {
            "Config Peak Window": "10.5", "Config Peak Thres": "0.2",
            "Config Low Mass": "100", "Config High Mass": "200",
            "Config Low mz": "50", "Config High m/z": "250",
            "Config Low z": "2.0", "Config High z": "20.0",
            "Config Sample Mass Every": "1.5", "Config mz Peak FWHM": "0.8",
            "Config m/z Peak Shape": "2.0", "Config Integral Lower": "90",
            "Config Integral Upper": "210", "Config Data Norm": "1.0",
            "Config Data Subbuff": "5.0", "Config Data Binevery": "3.0",
            "Config Data Lintype": "4.0", "Config Data Smoothing": "2.0",
            "Config Peak Norm": "1.0",
        }
        batch.set_param_from_row(engine, row)
        expected = {
            "peakwindow": 10.5, "peakthresh": 0.2, "masslb": 100.0, "massub": 200.0,
            "minmz": 50.0, "maxmz": 250.0, "startz": 2, "endz": 20,
            "massbins": 1.5, "mzsig": 0.8, "psfun": 2, "integratelb": 90.0,
            "integrateub": 210.0, "datanorm": 1, "subbuff": 5, "subtype": 2,
            "mzbins": 3, "linflag": 4, "smooth": 2, "peaknorm": 1,
        }
        for field, value in expected.items():
            with self.subTest(field=field):
                self.assertEqual(getattr(engine.config, field), value)
        self.assertEqual(engine.config.kernel, "unchanged")

    def test_missing_nan_and_invalid_values_leave_fields_unchanged(self):
        engine = self._engine()
        batch.set_param_from_row(engine, {})
        self.assertEqual(engine.config.peakwindow, -1)
        self.assertEqual(engine.config.smashflag, 0)

        batch.set_param_from_row(engine, {"Config Peak Window": np.nan, "Config Peak Thres": "nan"})
        self.assertEqual(engine.config.peakwindow, -1)
        self.assertEqual(engine.config.peakthresh, -1)

        batch.set_param_from_row(engine, {"Config Peak Window": "bad", "Config Data Norm": "bad"})
        self.assertEqual(engine.config.peakwindow, -1)
        self.assertEqual(engine.config.datanorm, -1)

    def test_invalid_integral_limits_reset_to_unspecified(self):
        engine = self._engine(integratelb=10, integrateub=20)
        batch.set_param_from_row(
            engine,
            {"Config Integral Lower": "bad", "Config Integral Upper": "bad"},
        )
        self.assertIsNone(engine.config.integratelb)
        self.assertIsNone(engine.config.integrateub)

    def test_kernel_and_smash_files_resolve_relative_to_batch_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            kernel = root / "kernel_mass.txt"
            np.savetxt(kernel, [[100.0, 1.0], [101.0, 2.0], [102.0, 1.0]])
            smash = root / "smash.txt"
            np.savetxt(smash, [[100.0, 101.0]])
            engine = self._engine()

            batch.set_param_from_row(
                engine,
                {"DoubleDec Kernel File": kernel.name, "Config Smash File": smash.name},
                directory,
            )

            self.assertEqual(Path(engine.config.kernel), kernel)
            self.assertTrue(engine.config.doubledec)
            self.assertEqual(Path(engine.config.smashfile), smash)
            self.assertEqual(engine.config.smashflag, 1)
            engine.config.import_smashfile.assert_called_once_with()

    def test_kernel_source_file_resolves_generated_mass_file(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "kernel.txt"
            source.write_text("100 1\n101 2\n", encoding="utf-8")
            generated = root / "kernel_unidecfiles" / "kernel_mass.txt"
            generated.parent.mkdir()
            generated.write_text("100 1\n101 2\n", encoding="utf-8")
            self.assertEqual(Path(batch.find_kernel_file(str(source))), generated)
            self.assertIsNone(batch.find_kernel_file(str(root / "missing_mass.txt")))

    def test_kernel_source_prefers_standard_mass_file(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "kernel.txt"
            source.write_text("100 1\n101 2\n", encoding="utf-8")
            generated = root / "kernel_unidecfiles" / "mass.txt"
            generated.parent.mkdir()
            generated.write_text("100 1\n101 2\n", encoding="utf-8")
            self.assertEqual(Path(batch.find_kernel_file(str(source))), generated)


class TestBatchPathsAndTime(unittest.TestCase):
    def test_time_range_defaults_valid_values_and_invalid_values(self):
        self.assertIsNone(batch.get_time_range({}))
        self.assertEqual(batch.get_time_range({"Start Time": "1.5"}), [1.5, 1e12])
        self.assertEqual(batch.get_time_range({"End Time": "4.5"}), [0.0, 4.5])
        self.assertIsNone(batch.get_time_range({"Start Time": "bad"}))

    def test_file_paths_and_duplicate_detection(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "sample.txt"
            path.write_text("100 1\n", encoding="utf-8")
            processor = batch.UniDecBatchProcessor()
            processor.rundf = pd.DataFrame([
                {"Sample name": "sample.txt", "Data Directory": directory},
                {"Sample name": "sample.txt", "Data Directory": directory},
            ])
            expected = os.path.abspath(path)
            self.assertEqual(processor.get_file_path(processor.rundf.iloc[0]), expected)
            self.assertEqual(processor.check_duplicate_filenames(), [expected])


class RecordingEngine:
    def __init__(self):
        self.autorun_peakwindows = []
        self.opened = []
        self.pks = peakstructure.Peaks()
        self.reset_config()

    def reset_config(self):
        self.config = SimpleNamespace(smashflag=0, peakwindow=999.0)

    def open_file(self, path, **kwargs):
        self.opened.append((path, kwargs))

    def autorun(self, **kwargs):
        self.autorun_peakwindows.append(self.config.peakwindow)
        self.pks = peakstructure.Peaks()
        self.pks.add_peaks([[100.0, 1.0]])

    def gen_html_report(self, **kwargs):
        self.html_str = "<p>report</p>"
        return "report.html"


class TestBatchRowOrchestration(unittest.TestCase):
    def test_engine_and_report_exceptions_record_row_error_and_continue(self):
        """Engine failures zero the row; report failures preserve completed peak results."""
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ("first.txt", "second.txt"):
                (root / name).write_text("100 1\n", encoding="utf-8")
            frame = pd.DataFrame([
                {"Sample name": name, "Data Directory": directory, "Correct": 100.0}
                for name in ("first.txt", "second.txt")
            ])
            for stage in ("open_file", "autorun", "gen_html_report"):
                with self.subTest(stage=stage):
                    processor = batch.UniDecBatchProcessor()
                    engine = RecordingEngine()
                    engine.open_file = Mock(wraps=engine.open_file)
                    engine.autorun = Mock(wraps=engine.autorun)
                    failure = RuntimeError("injected " + stage + " failure")
                    original = getattr(engine, stage)
                    calls = 0

                    def fail_once(*args, **kwargs):
                        nonlocal calls
                        calls += 1
                        if calls == 1:
                            raise failure
                        return original(*args, **kwargs)

                    setattr(engine, stage, Mock(side_effect=fail_once))
                    processor.eng = engine

                    result = processor.run_df(
                        frame.copy(), decon=True, write_html=False, write_xlsx=False,
                        write_peaks=False, individual_html=True,
                    )

                    expected_peaks = [1, 1] if stage == "gen_html_report" else [0, 1]
                    self.assertEqual(result["NumPeaks"].tolist(), expected_peaks)
                    self.assertEqual(result["Batch Error"].iloc[1], "")
                    self.assertIn("injected " + stage + " failure", result["Batch Error"].iloc[0])
                    self.assertEqual(len(processor.pks.peaks), sum(expected_peaks))
                    self.assertEqual(
                        [peak.filenumber for peak in processor.pks.peaks],
                        [0, 1] if stage == "gen_html_report" else [1],
                    )
                    if stage == "gen_html_report":
                        self.assertEqual(result["correct Height"].iloc[0], 1.0)

    def test_rows_reset_config_keep_result_association_and_handle_missing_file(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ("first.txt", "second.txt"):
                (root / name).write_text("100 1\n", encoding="utf-8")
            frame = pd.DataFrame([
                {"Sample name": "first.txt", "Data Directory": directory, "Config Peak Window": 10.0},
                {"Sample name": "second.txt", "Data Directory": directory},
                {"Sample name": "missing.txt", "Data Directory": directory},
            ])
            processor = batch.UniDecBatchProcessor()
            engine = RecordingEngine()
            processor.eng = engine

            result = processor.run_df(
                frame, decon=True, write_html=False, write_xlsx=False,
                write_peaks=False, individual_html=False,
            )

            self.assertEqual(engine.autorun_peakwindows, [10.0, 999.0])
            self.assertEqual([Path(item[0]).name for item in engine.opened], ["first.txt", "second.txt"])
            self.assertEqual(result["NumPeaks"].tolist(), [1, 1, 0])
            self.assertEqual(result["Batch Error"].tolist(), ["", "", ""])
            self.assertEqual([p.filenumber for p in processor.pks.peaks], [0, 1])
            self.assertEqual([Path(p.filename).name for p in processor.pks.peaks], ["first.txt", "second.txt"])


class TestBatchDAR(unittest.TestCase):
    def test_max_drugs_includes_the_peak_at_the_limit(self):
        processor = batch.UniDecBatchProcessor()
        row = pd.Series({"Protein Mass": 100.0, "Drug Mass": 10.0, "Max Drugs": 2, "Tolerance (Da)": 0.2})
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[100.0, 1.0], [120.0, 3.0], [130.0, 100.0]])

        result = processor.run_dar(row, pks=peaks)

        self.assertEqual(result["DAR"], 1.5)
        self.assertEqual([peak.label for peak in peaks.peaks], ["ADC+0 Drugs", "ADC+2 Drugs", ""])

    def test_numeric_sequence_and_pair_masses_include_fixed_modifications(self):
        with tempfile.TemporaryDirectory() as directory:
            fixed_mods = Path(directory) / "fixed.csv"
            fixed_mods.write_text("Name,Mass,Number\nTag,10,2\n", encoding="utf-8")
            processor = batch.UniDecBatchProcessor()
            for protein, expected_mass in (("100.0", 125.0), ("A", 114.09), ("Seq1+Seq2", 325.0)):
                with self.subTest(protein=protein):
                    row = pd.Series({
                        "Protein Mass": protein,
                        "Drug Mass": "10.0",
                        "Min Drugs": "0.0",
                        "Max Drugs": "3.0",
                        "Tolerance (Da)": "0.2",
                        "Fixed Mod File": str(fixed_mods),
                        "Global Fixed Mod": "5.0",
                        "Sequence 1": 100.0,
                        "Sequence 2": 200.0,
                        "Apply Fixed Mods": "Seq1",
                    })
                    peaks = peakstructure.Peaks()
                    peaks.add_peaks([[expected_mass, 1.0], [expected_mass + 10.1, 3.0],
                                     [expected_mass + 20.5, 100.0]])

                    result = processor.run_dar(row, pks=peaks)

                    self.assertAlmostEqual(result["DAR"], 0.75)
                    self.assertEqual([peak.label for peak in peaks.peaks], ["ADC+0 Drugs", "ADC+1 Drugs", ""])

    def test_minimum_defaults_to_zero_and_no_matches_return_minus_one(self):
        processor = batch.UniDecBatchProcessor()
        row = pd.Series({"Protein Mass": 100.0, "Drug Mass": 10.0, "Max Drugs": 3, "Tolerance (Da)": 0.2})
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[100.0, 1.0], [110.0, 3.0]])

        for minimum, expected in ((None, 0.75), ("invalid", 0.75), ("1.0", 1.0)):
            with self.subTest(minimum=minimum):
                sample = row.copy()
                if minimum is not None:
                    sample["Min Drugs"] = minimum
                self.assertEqual(processor.run_dar(sample, pks=peaks)["DAR"], expected)

        unmatched = peakstructure.Peaks()
        unmatched.add_peaks([[150.0, 1.0]])
        self.assertEqual(processor.run_dar(row.copy(), pks=unmatched)["DAR"], -1)

    def test_invalid_required_fields_leave_dar_unset_and_report_the_error(self):
        processor = batch.UniDecBatchProcessor()
        valid = {"Protein Mass": 100.0, "Drug Mass": 10.0, "Max Drugs": 3}
        for field, value, message in (
            ("Protein Mass", None, "No Protein Mass Specified"),
            ("Protein Mass", "Seq9", "Error in calculating the protein mass"),
            ("Drug Mass", None, "No Drug Mass Specified"),
            ("Drug Mass", "invalid", "Drug Mass is not a number"),
            ("Max Drugs", None, "No Max Drugs Specified"),
            ("Max Drugs", "invalid", "Max Drugs is not an integer"),
            ("Drug Mass", 0, "DAR Calculation Failed"),
        ):
            with self.subTest(field=field, value=value):
                values = valid.copy()
                if value is None:
                    del values[field]
                else:
                    values[field] = value
                output = StringIO()
                with redirect_stdout(output):
                    result = processor.run_dar(pd.Series(values))
                self.assertNotIn("DAR", result)
                self.assertIn(message, output.getvalue())

    def test_batch_reports_keep_height_integral_and_invalid_results_with_their_rows(self):
        processor = batch.UniDecBatchProcessor()
        engine = RecordingEngine()
        processor.eng = engine

        def supply_peaks(**kwargs):
            engine.pks = peakstructure.Peaks()
            engine.pks.add_peaks([[100.0, 3.0], [110.0, 1.0]])

        def integrate_peaks():
            engine.pks.peaks[0].integral = 1.0
            engine.pks.peaks[1].integral = 3.0

        engine.autorun = supply_peaks
        engine.autointegrate = Mock(side_effect=integrate_peaks)
        engine.gen_html_report = Mock(wraps=engine.gen_html_report)
        with tempfile.TemporaryDirectory() as directory:
            rows = []
            for name, mode, drug_mass in (
                ("height.txt", "Height", "10.0"),
                ("invalid.txt", "Height", "invalid"),
                ("integral.txt", "Integral", "10.0"),
            ):
                (Path(directory) / name).write_text("100 1\n", encoding="utf-8")
                rows.append({
                    "Sample name": name, "Data Directory": directory, "Quant Mode": mode,
                    "Protein Mass": 100.0, "Drug Mass": drug_mass, "Max Drugs": 2, "Tolerance (Da)": 0.2,
                })

            result = processor.run_df(pd.DataFrame(rows), write_html=False, write_xlsx=False, write_peaks=False)

        self.assertEqual(result.at[0, "DAR"], 0.25)
        self.assertTrue(pd.isna(result.at[1, "DAR"]))
        self.assertEqual(result.at[2, "DAR"], 0.75)
        self.assertEqual(result["NumPeaks"].tolist(), [2, 2, 2])
        engine.autointegrate.assert_called_once_with()
        self.assertEqual([call.kwargs["results_string"] for call in engine.gen_html_report.call_args_list], [
            "The Drug-to-Antibody Ratio (DAR) is: 0.25",
            None,
            "The Drug-to-Antibody Ratio (DAR) is: 0.75",
        ])


if __name__ == "__main__":
    unittest.main()
