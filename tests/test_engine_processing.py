import io
import os
import sys
import tempfile
import unittest
from contextlib import ExitStack, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch

import numpy as np
from scipy.ndimage import gaussian_filter1d
from UniDecImporter.ImporterFactory import ImporterFactory

from unidec.engine import UniDec
from unidec.modules import run_binary


class TestEngineCommandLine(unittest.TestCase):
    def test_positional_spectrum_and_named_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spectrum = root / "sample.TXT"
            np.savetxt(spectrum, [[100., 1.], [101., 2.]])
            config = root / "settings.dat"
            config.write_text("startz 3\nendz 8\n", encoding="utf-8")
            output = root / "results"
            arguments = ["engine", "--out", str(output), "--config", str(config), str(spectrum)]
            with patch.object(sys, "argv", arguments), patch.object(UniDec, "autorun") as autorun:
                engine = UniDec()
            autorun.assert_called_once_with()
            self.assertEqual(engine.config.startz, 3)
            self.assertEqual(engine.config.endz, 8)
            self.assertEqual(Path(engine.config.confname), root / "results_conf.dat")
            np.testing.assert_allclose(engine.data.rawdata, [[100, 1], [101, 2]])

    def test_explicit_file_overrides_positional_path_and_uses_current_output_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spectrum = root / "sample.txt"
            np.savetxt(spectrum, [[100., 1.], [101., 2.]])
            arguments = ["engine", "-f", str(spectrum), "-o", "results", "other.txt"]
            with patch.object(sys, "argv", arguments), patch.object(os, "getcwd", return_value=directory), \
                    patch.object(UniDec, "autorun") as autorun:
                engine = UniDec()
            autorun.assert_called_once_with()
            self.assertEqual(Path(engine.config.filename), spectrum)
            self.assertEqual(Path(engine.config.confname), root / "results_conf.dat")

    def test_unknown_option_reports_usage_and_unsupported_positional_file_does_not_run(self):
        for arguments, message in ((["--unknown"], "Known options"), (["unsupported.csv"], "")):
            with self.subTest(arguments=arguments):
                with patch.object(sys, "argv", ["engine", *arguments]), \
                        patch.object(UniDec, "open_file") as open_file, redirect_stdout(io.StringIO()) as output:
                    engine = UniDec()
                self.assertIsNone(engine.infile)
                open_file.assert_not_called()
                if message:
                    self.assertIn(message, output.getvalue())


class TestEngineProcessing(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.engine = UniDec(silent=True, ignore_args=True)
        self.config = self.engine.config
        self.config.outfname = str(self.root / "sample")
        self.config.default_file_names()

    def test_autorun_orders_workflow_and_respects_peak_width_switch(self):
        workflow = Mock()
        with ExitStack() as stack:
            for method in ("process_data", "get_auto_peak_width", "run_unidec", "pick_peaks",
                           "autointegrate", "export_params"):
                stack.enter_context(patch.object(self.engine, method, getattr(workflow, method)))
            for automatic_width in (True, False):
                with self.subTest(automatic_width=automatic_width):
                    workflow.reset_mock()
                    self.engine.autorun(auto_peak_width=automatic_width, silent=True)
                    expected = [call.process_data(silent=True)]
                    if automatic_width:
                        expected.append(call.get_auto_peak_width())
                    expected.extend([call.run_unidec(silent=True), call.pick_peaks(),
                                     call.autointegrate(), call.export_params(silent=True)])
                    self.assertEqual(workflow.mock_calls, expected)

    def test_process_data_defaults_bounds_and_rejects_invalid_config(self):
        self.config.minmz = self.config.maxmz = None
        self.engine.data.rawdata = np.array([[99., 0.], [100., 2.], [101., 1.], [102., 0.]])
        self.config.startz = 10
        self.config.endz = 1
        self.assertEqual(self.engine.process_data(), 1)
        self.assertEqual((self.config.minmz, self.config.maxmz), (99, 102))
        self.assertFalse(Path(self.config.infname).exists())

    def test_process_centroid_data_with_isotope_removal_and_noise(self):
        self.config.isomode = 3
        self.config.minmz, self.config.maxmz = 99, 104
        self.engine.data.rawdata = np.array([[99., 1.], [104., 1.]])
        centroided = np.array([[100., 1.], [101., 3.], [102., 1.]])
        self.engine.data.data2 = centroided
        self.config.mzbins = 0
        self.config.subbuff = 0
        self.config.intthresh = 0
        isotope_runtime = Mock()
        isotope_runtime.remove_assigned_peaks.side_effect = lambda data: (data, [])
        with patch.dict(sys.modules, {"isodec.runtime": SimpleNamespace(IsoDecRuntime=lambda: isotope_runtime)}), \
                patch("unidec.engine.np.random.normal", return_value=np.array([-2., 1., 4.])), \
                redirect_stdout(io.StringIO()) as output:
            self.engine.process_data(centroid=True, scramble=True)

        before, after = isotope_runtime.remove_assigned_peaks.call_args_list
        np.testing.assert_allclose(before.args[0], centroided)
        np.testing.assert_allclose(after.args[0][:, 0], centroided[:, 0])
        np.testing.assert_allclose(self.engine.data.data2[:, 1], [0.5, 0.25, 1])
        np.testing.assert_allclose(np.loadtxt(self.config.infname), self.engine.data.data2)
        self.assertEqual(self.config.procflag, 1)
        self.assertIn("Added noise to data", output.getvalue())
        self.assertIn("Data Prep Time", output.getvalue())

    def test_isotope_removal_uses_current_spectrum_and_keeps_zero_edges(self):
        zeros = np.array([[100., 1.], [101., 0.], [102., 0.], [103., 0.], [104., 1.]])
        self.engine.data.data2 = zeros
        isotope_runtime = Mock()
        isotope_runtime.remove_assigned_peaks.return_value = (zeros.copy(), ["assignment"])
        with patch.dict(sys.modules, {"isodec.runtime": SimpleNamespace(IsoDecRuntime=lambda: isotope_runtime)}):
            data, assignments = self.engine.remove_isodists(dropzeros=True)
        self.assertIs(isotope_runtime.remove_assigned_peaks.call_args.args[0], zeros)
        np.testing.assert_array_equal(data[:, 0], [100, 101, 103, 104])
        self.assertEqual(assignments, ["assignment"])
        self.assertEqual(isotope_runtime.config.matchtol, 25)

    def test_cache_write_failure_cleans_temporary_npz_and_keeps_imported_data(self):
        spectrum = self.root / "sample.txt"
        data = np.array([[100., 1.], [101., 3.]])
        np.savetxt(spectrum, data)
        with patch("unidec.engine.os.replace", side_effect=OSError("cache destination is locked")), \
                redirect_stdout(io.StringIO()) as output:
            actual = self.engine.open_file(str(spectrum), silent=True)
        self.assertEqual(output.getvalue().count("Warning: could not update the raw spectrum cache:"), 1)
        self.assertIn("cache destination is locked", output.getvalue())
        np.testing.assert_allclose(actual, data)
        self.assertEqual(list(Path(self.config.udir).glob("*.npz")), [])

    def test_invalid_managed_cache_does_not_replace_current_spectrum(self):
        cache = self.root / "rawdata.npz"
        old = np.array([[500., 1.]])
        self.engine.data.rawdata = old
        for version, mode, data in ((2, "ms", [[100, 1]]), (1, "imms", [[100, 1, 1]]),
                                    (1, "ms", [[100, np.nan]])):
            with self.subTest(version=version, mode=mode, data=data):
                np.savez(cache, unidec_rawdata_version=version, mode=mode, data=data, original_file="sample.txt")
                self.assertIsNone(self.engine._load_managed_raw_cache(cache))
                self.assertIs(self.engine.data.rawdata, old)
        cache.write_bytes(b"incomplete cache")
        self.assertIsNone(self.engine._load_managed_raw_cache(cache))
        self.assertIs(self.engine.data.rawdata, old)

    def test_empty_processed_cache_falls_back_to_raw_spectrum(self):
        spectrum = self.root / "sample.txt"
        data = np.array([[100., 1.], [101., 3.]])
        np.savetxt(spectrum, data)
        self.engine.open_file(str(spectrum), silent=True)
        Path(self.config.infname).write_text("", encoding="utf-8")
        with self.assertWarnsRegex(UserWarning, "input contained no data"):
            reopened = self.engine.open_file(str(spectrum), silent=True)
        np.testing.assert_allclose(reopened, data)
        self.assertEqual(self.config.procflag, 0)

    def test_clean_reopen_replaces_previous_working_files(self):
        spectrum = self.root / "sample.txt"
        data = np.array([[100., 1.], [101., 3.]])
        np.savetxt(spectrum, data)
        self.engine.open_file(str(spectrum), silent=True)
        stale = Path(self.config.udir) / "stale.bin"
        stale.write_bytes(b"previous result")
        reopened = self.engine.open_file(str(spectrum), clean=True, silent=True)
        self.assertFalse(stale.exists())
        self.assertTrue(Path(self.config.udir, "rawdata.npz").is_file())
        np.testing.assert_allclose(reopened, data)

    def test_synthetic_spectra_can_reuse_output_directory_and_pick_centroid_peaks(self):
        install = self.root / "install"
        install.mkdir()
        self.config.UniDecDir = str(install)
        for index in (1, 2):
            self.engine.open_test_spectrum([5000], n=index, silent=True)
            self.assertTrue((self.root / "TestSpectra" / f"test_{index}.txt").is_file())
            self.assertIsNone(self.config.minmz)
            self.assertIsNone(self.config.maxmz)
            self.assertGreater(len(self.engine.data.ztab), 0)
        self.config.mzsig = 1
        first = self.engine.get_spectrum_peaks()
        self.assertGreater(len(first), 0)
        np.testing.assert_allclose(np.loadtxt(self.config.infname, ndmin=2), first, atol=5e-7)
        second = self.engine.get_spectrum_peaks(window=1, threshold=2)
        self.assertEqual(len(second), 0)

    def test_process_mass_data_subtracts_each_baseline_and_resets_peaks(self):
        masses = np.arange(100., 105.)
        self.config.smooth = 0
        self.config.subbuff = -1
        self.config.intthresh = 0.5
        for subtype in (0, 1, 2):
            with self.subTest(subtype=subtype):
                self.config.subtype = subtype
                self.engine.pks.add_peaks([[102, 6]])
                self.engine.data.massdat = np.column_stack((masses, [2, 2, 6, 2, 2]))

                self.engine.process_mass_data()

                self.assertEqual(self.engine.pks.plen, 0)
                np.testing.assert_array_equal(self.engine.data.massdat[:, 0], masses)
                np.testing.assert_allclose(self.engine.data.massdat[:, 1], [0, 0, 1, 0, 0])

    def test_process_mass_data_smooths_before_normalizing_and_thresholding(self):
        self.config.smooth = 1
        self.config.subbuff = 0
        self.config.intthresh = 0.5
        intensity = np.array([0., 0., 8., 0., 0.])
        self.engine.data.massdat = np.column_stack((np.arange(100, 105), intensity))
        smoothed = gaussian_filter1d(intensity, 1)
        expected = smoothed / smoothed.max()
        expected[expected < 0.5] = 0

        self.engine.process_mass_data()

        np.testing.assert_allclose(self.engine.data.massdat[:, 1], expected)

    def test_process_mass_data_keeps_zero_signal_and_empty_arrays(self):
        self.config.smooth = 0
        self.config.subbuff = 0
        self.config.intthresh = 0.5
        for data in (np.empty((0, 2)), np.array([[100., 0.], [101., 0.]])):
            with self.subTest(shape=data.shape):
                self.engine.data.massdat = data.copy()
                self.engine.process_mass_data()
                np.testing.assert_array_equal(self.engine.data.massdat, data)

    def test_setup_peaks_normalizes_and_exports_without_optional_grids(self):
        for mode, factor in ((0, 0.5), (1, 0.08), (2, 0.12)):
            with self.subTest(mode=mode):
                self.config.peaknorm = mode
                self.config.massdatnormtop = 16 if mode else 0
                self.config.batchflag = 1
                self.engine.data.massdat = np.array([[99., 0.], [100., 8.], [101., 16.],
                                                       [102., 0.], [103., 4.], [104., 0.]])
                peaks = np.array([[100., 8.], [103., 4.]])

                self.assertAlmostEqual(self.engine.setup_peaks(peaks), factor)

                self.assertEqual(self.config.massdatnormtop, 16)
                np.testing.assert_allclose([peak.height for peak in self.engine.pks.peaks], [8 / factor, 4 / factor])
                np.testing.assert_allclose(self.engine.data.massdat[:, 1], np.array([0, 8, 16, 0, 4, 0]) / factor)
                np.testing.assert_allclose(np.loadtxt(self.config.peaksfile), peaks, rtol=1e-5)
                self.assertEqual(self.engine.pks.peaks[0].mztab, [])

    def test_setup_peaks_populates_charge_and_observed_intensity_tables(self):
        self.config.peaknorm = 1
        self.config.massdatnormtop = 8
        self.config.adductmass = 1
        self.config.batchflag = 0
        data = self.engine.data
        data.massdat = np.array([[99., 2.], [100., 8.], [101., 2.]])
        data.massgrid = np.array([2., 8., 2.])
        data.ztab = np.array([1])
        data.mzgrid = np.array([[100., 1., 2.], [101., 1., 6.], [102., 1., 2.]])
        data.data2 = np.array([[100., 2.], [101., 9.], [102., 2.]])

        self.engine.setup_peaks(np.array([[100., 8.]]))

        peak = self.engine.pks.peaks[0]
        np.testing.assert_array_equal(peak.mztab, [[101, 6, 1]])
        np.testing.assert_array_equal(peak.mztab2, [[101, 9, 1]])
        self.assertEqual(peak.errorFWHM, 2)
        self.assertEqual(peak.errormean, 0)
        self.assertTrue(Path(self.config.confname).is_file())

    def _add_convolution_peaks(self):
        self.engine.data.data2 = np.array([[100., 1.], [101., 1.], [102., 1.]])
        self.engine.pks.add_peaks([[100., 4.], [102., 7.]])
        for peak, row in zip(self.engine.pks.peaks, ([[100, 4, 0]], [[102, 7, 2]])):
            peak.mztab = np.array(row)
        self.config.mzsig = 0

    def _assert_convolution(self, expected):
        np.testing.assert_array_equal(self.engine.convolve_peaks(), expected)
        np.testing.assert_array_equal([peak.stickdat for peak in self.engine.pks.peaks], expected)
        np.testing.assert_array_equal(self.engine.pks.composite, np.sum(expected, axis=0))
        self.assertTrue(self.engine.pks.convolved)

    def test_convolution_reads_native_rows_and_updates_composite(self):
        self._add_convolution_peaks()
        self.config.cdmsflag = 0
        expected = [[1, 2, 3], [4, 5, 6]]
        with patch.object(run_binary, "unidec_call") as native:
            np.array(expected, dtype=self.config.dtype).tofile(self.config.output_file("conv.bin"))
            native.return_value = 0
            self._assert_convolution(expected)
        native.assert_called_once_with(self.config, conv=True)

    def test_convolution_rebuilds_empty_and_wrong_size_native_outputs(self):
        self._add_convolution_peaks()
        self.config.cdmsflag = 0
        for values in ([], [1, 2, 3]):
            with self.subTest(values=values), patch.object(run_binary, "unidec_call", return_value=0) as native:
                np.array(values, dtype=self.config.dtype).tofile(self.config.output_file("conv.bin"))
                self._assert_convolution([[4, 0, 0], [0, 0, 7]])
                native.assert_called_once_with(self.config, conv=True)

    def test_cd_convolution_builds_species_without_native_dispatch(self):
        self._add_convolution_peaks()
        self.config.cdmsflag = 1
        with patch.object(run_binary, "unidec_call") as native:
            self._assert_convolution([[4, 0, 0], [0, 0, 7]])
        native.assert_not_called()

    def test_convolution_never_reads_stale_native_output_after_a_failed_run(self):
        self._add_convolution_peaks()
        self.config.cdmsflag = 1
        expected = [[4, 0, 0], [0, 0, 7]]
        self._assert_convolution(expected)
        self.config.cdmsflag = 0

        stale = np.full((2, 3), 999., dtype=self.config.dtype)
        stale.tofile(self.config.output_file("conv.bin"))
        with patch.object(run_binary, "unidec_call", return_value=7):
            self.assertIsNone(self.engine.convolve_peaks())
        self.assertFalse(self.engine.pks.convolved)

        np.testing.assert_array_equal([peak.stickdat for peak in self.engine.pks.peaks], expected)
        np.testing.assert_array_equal(self.engine.pks.composite, [4, 0, 7])

    def test_raw_process_routes_vendor_directories_and_existing_caches(self):
        self.config.system = "Windows"
        vendor = self.root / "vendor.raw"
        vendor.mkdir()
        parent = str(self.root)
        self.assertEqual(self.engine.raw_process(str(vendor)), ("vendor.raw", parent))
        (self.root / "vendor_rawdata.txt").touch()
        self.assertEqual(self.engine.raw_process(str(vendor)), ("vendor_rawdata.txt", str(vendor)))
        (vendor / "vendor_rawdata.txt").touch()
        self.assertEqual(self.engine.raw_process(str(vendor), inflag=True), ("vendor_rawdata.txt", str(vendor)))
        self.assertEqual(self.engine.raw_process(self.root / "other.D"), ("other.D", parent))

    def test_raw_process_reports_zip_and_unsupported_vendor_cases(self):
        self.config.system = "Linux"
        for name, message in (("state.zip", "try Load State"), ("vendor.raw", "Error in conversion")):
            with self.subTest(name=name), redirect_stdout(io.StringIO()) as output:
                self.assertEqual(self.engine.raw_process(self.root / name), (None, None))
                self.assertIn(message, output.getvalue())

    def test_reopening_edited_source_replaces_raw_cache_and_ignores_stale_outputs(self):
        source = self.root / "sample.txt"
        before = np.array([[100., 3.], [101., 9.]])
        after = np.array([[100., 6.], [101., 2.]])
        np.savetxt(source, before)
        self.engine.open_file(str(source), silent=True)
        np.savetxt(self.config.infname, before)
        np.savetxt(self.config.massdatfile, before)
        self.engine.open_file(str(source), silent=True)
        self.assertEqual(self.config.procflag, 1)

        np.savetxt(source, after)
        with patch.object(self.engine, "unidec_imports") as load:
            for _ in range(2):
                data = self.engine.open_file(str(source), load_results=True, silent=True)
                self.assertEqual(self.config.procflag, 0)
                np.testing.assert_array_equal(data, after)
            load.assert_not_called()
        with np.load(Path(self.config.udir, "rawdata.npz")) as cache:
            np.testing.assert_array_equal(cache["data"], after)
        np.savetxt(self.config.infname, np.array([[100., 1.], [101., 1 / 3]]))
        data = self.engine.open_file(str(source), silent=True)
        np.testing.assert_array_equal(data[:, 1], [1., 1 / 3])
        self.assertEqual(self.config.procflag, 1)

    def test_reopening_a_different_scan_range_invalidates_processed_data(self):
        source = self.root / "scan.mzML"
        source.touch()
        importer = Mock(polarity="Positive")
        first = np.array([[100., 5.], [101., 7.]])
        second = np.array([[100., 9.], [101., 11.]])
        importer.get_avg_scan.side_effect = [first, second, second]
        with patch.object(ImporterFactory, "create_importer", return_value=importer):
            self.engine.open_file(str(source), time_range=(1, 2), silent=True)
            np.savetxt(self.config.infname, first)
            for _ in range(2):
                data = self.engine.open_file(str(source), time_range=(3, 4), silent=True)
                self.assertEqual(self.config.procflag, 0)
                np.testing.assert_array_equal(data, second)
        with np.load(Path(self.config.udir, "rawdata.npz")) as cache:
            np.testing.assert_array_equal(cache["data"], second)

    def test_open_file_passes_scan_range_and_recovers_corrupt_cache(self):
        source = self.root / "example.mzML"
        source.touch()
        output = self.root / "example_unidecfiles"
        output.mkdir()
        (output / "input.dat").write_text("bad saved data\n", encoding="utf-8")
        (output / "rawdata.npz").write_bytes(b"PK\x03\x04truncated")
        raw = np.array([[100., 4.], [101., 8.]])
        importer = Mock(polarity="Negative")
        importer.get_avg_scan.return_value = raw
        reader_owner = SimpleNamespace()

        with patch.object(ImporterFactory, "create_importer", return_value=importer) as factory, \
                patch.object(self.engine, "unidec_imports") as load, patch.object(self.engine, "pick_peaks") as pick:
            data = self.engine.open_file(str(source), time_range=(1, 3), isodeceng=reader_owner,
                                         load_results=True, silent=True)

        factory.assert_called_once_with(str(source))
        importer.get_avg_scan.assert_called_once_with(time_range=(1, 3))
        importer.close.assert_not_called()
        self.assertIs(reader_owner.reader, importer)
        self.assertLess(self.config.adductmass, 0)
        self.assertEqual(self.config.procflag, 0)
        np.testing.assert_array_equal(data, raw)
        with np.load(output / "rawdata.npz") as cache:
            self.assertEqual(str(cache["original_file"]), source.name)
            np.testing.assert_array_equal(cache["data"], raw)
        load.assert_not_called()
        pick.assert_not_called()

    def test_open_file_reports_empty_import_before_writing_a_raw_cache(self):
        source = self.root / "empty.mzML"
        source.touch()
        importer = Mock()
        importer.get_avg_scan.return_value = np.empty((0, 2))
        with patch.object(ImporterFactory, "create_importer", return_value=importer), \
                redirect_stdout(io.StringIO()) as output, self.assertRaises(ImportError):
            self.engine.open_file(str(source), silent=True)
        self.assertIn("Data Array is Empty", output.getvalue())
        self.assertFalse(Path(self.config.output_file("rawdata.npz")).exists())

    def test_open_file_falls_back_to_vendor_directory_and_restores_processed_data(self):
        source = self.root / "vendor.raw"
        source.mkdir()
        output = self.root / "vendor_unidecfiles"
        output.mkdir()
        processed = np.array([[100., 0.5], [101., 1.]])
        np.savetxt(output / "input.dat", processed)
        importer = Mock(polarity="Positive")
        importer.get_avg_scan.return_value = np.array([[100., 3.], [101., 6.]])

        with patch.object(ImporterFactory, "create_importer", return_value=importer) as factory:
            data = self.engine.open_file("missing-inner-file", str(source), silent=True)

            reopened = self.engine.open_file(str(source), silent=True)

        self.assertEqual(factory.call_args_list, [call(str(source))] * 2)
        self.assertEqual(importer.close.call_count, 2)
        self.assertEqual(self.config.original_file, "vendor.raw")
        self.assertEqual(self.config.procflag, 1)
        np.testing.assert_array_equal(data, processed)
        np.testing.assert_array_equal(reopened, processed)

    def test_makeplot1_renders_data_fit_noise_threshold_and_baseline(self):
        self.engine.data.data2 = np.array([[100., 0.5], [101., 1.0], [102., 0.5]])
        self.engine.data.fitdat = np.array([0.4, 0.9, 0.4])
        self.engine.data.baseline = np.array([0.1, 0.2, 0.1])
        self.config.aggressiveflag = 1
        self.config.intthresh = 0.25

        plot = self.engine.makeplot1(intthresh=True)

        lines = {line.get_label(): line for line in plot.subplot1.lines}
        for label, values in (("Data", [0.5, 1, 0.5]), ("Fit Data", [0.4, 0.9, 0.4]),
                               ("Noise Threshold", [0.25, 0.25, 0.25]), ("Baseline", [0.1, 0.2, 0.1])):
            np.testing.assert_array_equal(lines[label].get_xdata(), [100, 101, 102])
            np.testing.assert_array_equal(lines[label].get_ydata(), values)
