import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import numpy as np

from unidec.engine import UniDec
from unidec.metaunidec.mudeng import MetaUniDec


class TestAutomaticPeakWidthFailures(unittest.TestCase):
    def test_missing_signal_warns_for_estimate_only_and_raises_when_applying(self):
        engine = MetaUniDec()
        engine.data.data2 = np.array([[100.0, 0.0], [101.0, np.nan], [102.0, np.inf]])
        output = io.StringIO()

        with redirect_stdout(output):
            self.assertIsNone(engine.get_auto_peak_width(set_it=False))

        self.assertIn("Skipping automatic peak width", output.getvalue())
        self.assertIn("positive finite intensity", output.getvalue())
        with self.assertRaisesRegex(ValueError, "positive finite intensity"):
            engine.get_auto_peak_width(set_it=True)


class TestRunUniDecFailures(unittest.TestCase):
    def setUp(self):
        self.engine = UniDec(silent=True)
        self.engine.config.procflag = 1
        self.engine.config.doubledec = False

    def test_preprocesses_before_successful_native_call(self):
        self.engine.config.procflag = 0

        with patch.object(self.engine, "process_data") as process_data, \
                patch.object(self.engine, "check_badness", return_value=0), \
                patch.object(self.engine, "export_config"), \
                patch("unidec.modules.run_binary.unidec_call", return_value=0) as native_call, \
                patch.object(self.engine, "unidec_imports") as imports:
            result = self.engine.run_unidec(silent=True, efficiency=True)

        self.assertEqual(result, 0)
        process_data.assert_called_once_with()
        native_call.assert_called_once_with(self.engine.config, silent=True)
        imports.assert_called_once_with(True)

    def test_invalid_config_prevents_native_call(self):
        with patch.object(self.engine, "check_badness", return_value=1), \
                patch("unidec.modules.run_binary.unidec_call") as native_call, \
                patch.object(self.engine, "unidec_imports") as imports:
            result = self.engine.run_unidec(silent=True)

        self.assertEqual(result, 1)
        native_call.assert_not_called()
        imports.assert_not_called()

    def test_zero_charge_and_mass_smoothing_prevents_native_launch(self):
        self.engine.config.zzsig = self.engine.config.msig = 0
        with redirect_stdout(io.StringIO()) as output, \
                patch("unidec.modules.run_binary.unidec_call") as native_call:
            self.assertEqual(self.engine.run_unidec(silent=True), 1)
        native_call.assert_not_called()
        self.assertIn("Charge and mass smoothing cannot both be zero", output.getvalue())

    def test_chromatogram_smoothing_allows_zero_charge_and_mass_smoothing(self):
        config = self.engine.config
        config.zzsig = config.msig = 0
        for filetype, chromsig, severity in ((1, 1, 0), (1, 0, 1), (1, float("inf"), 1), (0, 1, 1)):
            with self.subTest(filetype=filetype, chromsig=chromsig):
                config.filetype, config.chromsig = filetype, chromsig
                self.assertEqual(config.check_badness()[0], severity)

    def test_native_error_is_propagated_and_stale_results_are_cleared(self):
        self.engine.config.error = 0.9
        self.engine.data.massdat = np.ones((2, 2))
        self.engine.data.massgrid = np.ones(2)
        self.engine.data.fitdat = np.ones(2)
        self.engine.data.mzgrid = np.ones((2, 3))
        self.engine.pks.add_peaks([[100.0, 1.0]])

        with patch.object(self.engine, "check_badness", return_value=0), \
                patch.object(self.engine, "export_config"), \
                patch("unidec.modules.run_binary.unidec_call", return_value=7), \
                patch.object(self.engine, "unidec_imports") as imports:
            result = self.engine.run_unidec(silent=True)

        self.assertEqual(result, 7)
        self.assertTrue(np.isnan(self.engine.config.error))
        imports.assert_not_called()
        self.assertEqual(len(self.engine.pks.peaks), 0)
        for value in (self.engine.data.massdat, self.engine.data.massgrid,
                      self.engine.data.fitdat, self.engine.data.mzgrid):
            self.assertEqual(np.asarray(value).size, 0)

    def test_missing_doubledec_kernel_aborts_before_export(self):
        with tempfile.TemporaryDirectory(prefix="unidec-kernel-") as directory:
            self.engine.config.doubledec = True
            self.engine.config.kernel = str(Path(directory, "missing_kernel.txt"))
            with patch.object(self.engine, "check_badness", return_value=0), \
                    patch.object(self.engine, "export_config") as export_config, \
                    patch("unidec.modules.run_binary.unidec_call") as native_call:
                result = self.engine.run_unidec(silent=True)

        self.assertEqual(result, 1)
        export_config.assert_not_called()
        native_call.assert_not_called()

    def test_valid_doubledec_kernel_and_variable_widths_reach_native_call(self):
        with tempfile.TemporaryDirectory(prefix="unidec-variable-width-") as directory:
            root = Path(directory)
            config = self.engine.config
            config.udir = directory
            config.outfname = str(root / "sample")
            config.default_file_names()
            config.doubledec = True
            config.kernel = str(root / "kernel.txt")
            np.savetxt(config.kernel, [[100., 1.], [101., 0.5]])
            config.variablepw = True
            self.engine.data.data2 = np.array([[100., 1.], [101., 0.5]])
            self.engine.data.fwhmlist = np.array([0.1, 0.2])
            with patch.object(self.engine, "check_badness", return_value=0), \
                    patch("unidec.modules.run_binary.unidec_call", return_value=0) as native_call, \
                    patch.object(self.engine, "unidec_imports") as imports, \
                    redirect_stdout(io.StringIO()) as output:
                self.assertEqual(self.engine.run_unidec(), 0)

            native_call.assert_called_once_with(config, silent=False)
            imports.assert_called_once_with(False)
            np.testing.assert_allclose(np.loadtxt(config.fwhmfile), [0.1, 0.2])
            self.assertIn("R Squared:", output.getvalue())

    def test_invalid_variable_widths_stop_before_native_call(self):
        self.engine.config.variablepw = True
        self.engine.data.data2 = np.array([[100., 1.], [101., 0.5]])
        for widths in ([[0.1, 0.2]], [0.1], [0.1, np.nan], [0.1, 0]):
            with self.subTest(widths=widths):
                self.engine.data.fwhmlist = widths
                with patch.object(self.engine, "check_badness", return_value=0), \
                        patch("unidec.modules.run_binary.unidec_call") as native_call:
                    self.assertEqual(self.engine.run_unidec(silent=True), 1)
                native_call.assert_not_called()
                self.assertIn("finite, positive FWHM", self.engine.last_run_diagnostic)


class TestUniDecOutputImports(unittest.TestCase):
    def _engine_with_paths(self, directory):
        engine = UniDec(silent=True)
        root = Path(directory)
        engine.config.massdatfile = str(root / "mass.txt")
        engine.config.massgridfile = str(root / "massgrid.bin")
        engine.config.fitdatfile = str(root / "fit.bin")
        engine.config.mzgridfile = str(root / "mzgrid.bin")
        engine.config.errorfile = str(root / "missing_error.txt")
        engine.config.outfname = str(root / "output")
        engine.config.startz = 1
        engine.config.endz = 2
        engine.data.data2 = np.array([[100.0, 1.0], [101.0, 3.0]])
        return engine

    def test_empty_and_truncated_mass_outputs_are_rejected(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            mass_path = Path(engine.config.massdatfile)
            for contents in ("", "100\n", "100 1\n101\n"):
                with self.subTest(contents=contents):
                    mass_path.write_text(contents, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "at least two columns"):
                        engine.unidec_imports(efficiency=True)
                    self.assertEqual(engine.data.massdat.size, 0)

    def test_single_mass_row_is_preserved_as_a_two_dimensional_table(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            np.savetxt(engine.config.massdatfile, [[100.0, 2.5]])

            engine.unidec_imports(efficiency=True)

            np.testing.assert_allclose(engine.data.massdat, [[100.0, 2.5]])
            self.assertEqual(engine.data.massdat.shape, (1, 2))
            self.assertEqual(engine.config.massdatnormtop, 2.5)
            self.assertTrue(np.isnan(engine.config.error))

    def test_efficiency_mode_does_not_read_binary_grids(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            np.savetxt(engine.config.massdatfile, [[100.0, 2.5]])

            with patch("unidec.engine.np.fromfile") as fromfile:
                engine.unidec_imports(efficiency=True)

            fromfile.assert_not_called()

    def test_invalid_fit_error_replaces_previous_run_statistic(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            engine.config.aggressiveflag = 2
            mass = [[100.0, 2.5]]
            np.savetxt(engine.config.massdatfile, mass)
            stats = Path(engine.config.errorfile)

            for value in ("-nan(ind)", "nan", "inf", "-1"):
                with self.subTest(value=value):
                    stats.write_text("error = 0.5\n", encoding="utf-8")
                    engine.unidec_imports(efficiency=True)
                    self.assertAlmostEqual(engine.config.error, 0.75)

                    stats.write_text(f"error = {value}\n", encoding="utf-8")
                    with redirect_stdout(io.StringIO()) as output:
                        engine.unidec_imports(efficiency=True)

                    self.assertTrue(np.isnan(engine.config.error))
                    self.assertIn("Warning: UniDec fit error is unavailable", output.getvalue())
                    np.testing.assert_array_equal(engine.data.massdat, mass)

    def test_constant_intensity_has_no_fit_r_squared(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            np.savetxt(engine.config.massdatfile, [[100.0, 2.5]])
            Path(engine.config.errorfile).write_text("error = 0\n", encoding="utf-8")
            engine.data.data2[:, 1] = 1

            with redirect_stdout(io.StringIO()) as output:
                engine.unidec_imports(efficiency=True)

            self.assertTrue(np.isnan(engine.config.error))
            self.assertIn("processed intensity variance", output.getvalue())

    def test_normal_mode_reads_fit_mass_and_mz_grids(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            np.savetxt(engine.config.massdatfile, [[100.0, 2.5]])
            np.asarray([1.0, 2.0], dtype=engine.config.dtype).tofile(engine.config.massgridfile)
            np.asarray([0.5, 0.75], dtype=engine.config.dtype).tofile(engine.config.fitdatfile)
            np.asarray([1.0, 2.0, 3.0, 4.0], dtype=engine.config.dtype).tofile(engine.config.mzgridfile)

            engine.unidec_imports(efficiency=False)

            np.testing.assert_allclose(engine.data.massgrid, [1.0, 2.0])
            np.testing.assert_allclose(engine.data.fitdat, [0.5, 0.75])
            self.assertEqual(np.asarray(engine.data.mzgrid).shape, (4, 3))

    def test_complete_import_restores_input_baseline_and_avgscore(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            engine.config.infname = str(Path(directory) / "input.dat")
            engine.config.aggressiveflag = 1
            expected = np.array([[100., 1.], [101., 3.]])
            np.savetxt(engine.config.infname, expected)
            np.savetxt(engine.config.massdatfile, [[100., 2.5]])
            np.asarray([1., 3.], dtype=engine.config.dtype).tofile(engine.config.fitdatfile)
            np.asarray([0.1, 0.2], dtype=engine.config.dtype).tofile(engine.config.output_file("baseline.bin"))
            np.asarray([1., 2., 3., 4.], dtype=engine.config.dtype).tofile(engine.config.mzgridfile)
            Path(engine.config.errorfile).write_text("error = 0.5\navgscore = 0.8\n", encoding="utf-8")
            engine.data.data2 = np.array([])

            engine.unidec_imports(everything=True)
            np.testing.assert_array_equal(engine.data.data2, expected)
            np.testing.assert_allclose(engine.data.baseline, [0.1, 0.2])
            self.assertAlmostEqual(engine.config.error, 0.75)
            self.assertAlmostEqual(engine.config.avgscore, 0.8)
            self.assertEqual(engine.data.massgrid.size, 0)

            Path(engine.config.output_file("baseline.bin")).unlink()
            np.asarray([1., 2.], dtype=engine.config.dtype).tofile(engine.config.mzgridfile)
            engine.unidec_imports()
            self.assertEqual(engine.data.baseline.size, 0)
            self.assertEqual(engine.data.mzgrid, [])

    def test_fit_stats_reject_wrong_keyword_and_overflowed_r_squared(self):
        with tempfile.TemporaryDirectory(prefix="unidec-output-") as directory:
            engine = self._engine_with_paths(directory)
            np.savetxt(engine.config.massdatfile, [[100., 2.5]])
            engine.data.data2[:, 1] = [0, 0.5]
            for stats, diagnostic in (("unknown = 1", "missing sum of squared errors"),
                                      ("error = 1e308", "non-finite R-squared")):
                with self.subTest(stats=stats):
                    Path(engine.config.errorfile).write_text(stats, encoding="utf-8")
                    with redirect_stdout(io.StringIO()) as output:
                        engine.unidec_imports(efficiency=True)
                    self.assertTrue(np.isnan(engine.config.error))
                    self.assertIn(diagnostic, output.getvalue())


if __name__ == "__main__":
    unittest.main()
