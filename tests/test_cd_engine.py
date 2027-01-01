import os
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np
from matplotlib import pyplot as plt

from unidec.modules import CDEng
from unidec.modules import peakstructure


class TestCDOpenAndRun(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.engine = CDEng.UniDecCD()

    def test_open_cdms_replaces_wrong_mode_cache_with_positive_events(self):
        source = self.root / "ions.dmt"
        source.touch()
        output = self.root / "ions_unidecfiles"
        output.mkdir()
        cache_path = output / "rawdata.npz"
        np.savez(cache_path, data=np.zeros((1, 5)), mode="ms", original_file=source.name)
        events = np.array([[100, 12, 1, 2, 0.5], [101, 0, 1, 3, 0.5],
                           [102, -3, 2, 3, 1], [103, 15, 2, 4, 1]])
        scan = np.array([[100, 2], [101, 3]])
        importer = Mock(thermo_support=True)
        importer.get_cdms_data.return_value = events
        importer.get_single_scan.return_value = scan

        with patch.object(CDEng.ImporterFactory, "create_importer", return_value=importer) as factory, \
                patch.object(CDEng.IT, "get_resolution", return_value=12345) as resolution:
            self.engine.open_cdms_file(str(source))

        factory.assert_called_once_with(str(source), silent=False)
        resolution.assert_called_once_with(scan)
        expected = events[[0, 3]]
        np.testing.assert_array_equal(self.engine.darray, expected)
        np.testing.assert_array_equal(self.engine.data.rawdata, expected[:, :2])
        self.engine.farray[0, 1] = 1
        np.testing.assert_array_equal(self.engine.darray, expected)
        self.assertTrue(np.isfinite(self.engine.noise))
        self.assertEqual(self.engine.res, 12345)
        self.assertEqual((self.engine.config.minmz, self.engine.config.maxmz), (100, 103))
        with np.load(cache_path, allow_pickle=False) as cache:
            self.assertEqual(str(cache["mode"]), "cdms")
            self.assertEqual(str(cache["original_file"]), source.name)
            np.testing.assert_array_equal(cache["data"], expected)

    def test_open_cdms_reads_the_source_again_after_it_changes(self):
        source = self.root / "ions.dmt"
        source.write_text("first")
        cache_path = self.root / "ions_unidecfiles" / "rawdata.npz"
        old, new = (np.array([[mz, 12, 1, 1, 1], [mz + 1, 12, 1, 1, 1]]) for mz in (100, 200))
        importer = Mock(thermo_support=False)

        def open_file(events):
            importer.get_cdms_data.return_value = events
            with patch.object(CDEng.ImporterFactory, "create_importer", return_value=importer) as factory:
                self.engine.open_cdms_file(str(source))
            return Path(factory.call_args.args[0])

        self.assertEqual(open_file(old), source)
        self.assertEqual(open_file(old), cache_path)
        source.write_text("changed")
        self.assertEqual(open_file(new), source)
        with np.load(cache_path) as cache:
            np.testing.assert_array_equal(cache["data"], new)

        # Caches written by older versions have no source key and are judged by file time.
        np.savez(cache_path, data=old, mode="cdms", original_file=source.name)
        age = cache_path.stat().st_mtime
        os.utime(source, (age - 10, age - 10))
        self.assertEqual(open_file(old), cache_path)
        os.utime(source, (age + 10, age + 10))
        self.assertEqual(open_file(new), source)

    def test_open_cdms_rejects_unsupported_or_missing_paths_before_import(self):
        cases = (self.root, self.root / "missing.dmt", self.root / "windows-only.raw")
        with patch.object(CDEng.platform, "system", return_value="Linux"), \
                patch.object(CDEng.ImporterFactory, "create_importer") as factory:
            for path in cases:
                with self.subTest(path=path), self.assertRaises(ImportError):
                    self.engine.open_cdms_file(str(path))
        factory.assert_not_called()

    def test_open_cdms_rejects_events_without_positive_intensity(self):
        source = self.root / "ions.dmt"
        source.touch()
        importer = Mock(thermo_support=False)
        importer.get_cdms_data.return_value = np.array([[100, 0, 1, 1, 1]])
        with patch.object(CDEng.ImporterFactory, "create_importer", return_value=importer), \
                self.assertRaisesRegex(ImportError, "no positive-intensity events"):
            self.engine.open_cdms_file(str(source))
        self.assertFalse(Path(self.engine.config.cdrawextracts).exists())

    def test_bad_cache_metadata_reopens_original_source(self):
        source = self.root / "ions.dmt"
        source.touch()
        output = self.root / "ions_unidecfiles"
        output.mkdir()
        cache_path = output / "rawdata.npz"
        events = np.array([[100, 12, 1, 2, 0.5], [103, 15, 2, 4, 1]])
        importer = Mock(thermo_support=False)
        importer.get_cdms_data.return_value = events
        importer.get_scan_range.return_value = (1, 2)

        for readable in (True, False):
            with self.subTest(readable=readable):
                if readable:
                    np.savez(cache_path, data=events * 2, mode="cdms", original_file="other.dmt")
                else:
                    cache_path.write_bytes(b"invalid cache")
                with patch.object(CDEng.ImporterFactory, "create_importer", return_value=importer) as factory:
                    self.engine.open_file(str(source))
                factory.assert_called_once_with(str(source), silent=False)
                self.assertEqual(self.engine.get_scan_range(), (1, 2))
                with np.load(cache_path, allow_pickle=False) as cache:
                    self.assertEqual(str(cache["original_file"]), source.name)
                    np.testing.assert_array_equal(cache["data"], events)

        # If an unreadable archive was selected directly, only its name is available.
        cache_path.write_bytes(b"invalid cache")
        self.engine.path = str(cache_path)
        self.engine.before_open(refresh=True)
        self.assertEqual(self.engine.config.original_file, cache_path.name)

    def test_failed_cache_replacement_preserves_previous_file_and_cleans_temporary_file(self):
        source = self.root / "ions.dmt"
        source.touch()
        self.engine.path = str(source)
        self.engine.before_open()
        cache_path = Path(self.engine.config.cdrawextracts)
        cache_path.write_bytes(b"previous cache")
        importer = Mock(thermo_support=False)
        importer.get_cdms_data.return_value = np.array([[100, 12, 1, 2, 0.5]])
        log = StringIO()
        with patch.object(CDEng.ImporterFactory, "create_importer", return_value=importer), \
                patch.object(CDEng.os, "replace", side_effect=PermissionError("cache in use")), \
                redirect_stdout(log):
            self.engine.open_cdms_file(str(source), refresh=True)
        self.assertIn("cache in use", log.getvalue())
        self.assertEqual(cache_path.read_bytes(), b"previous cache")
        self.assertEqual(list(cache_path.parent.glob("*.npz")), [cache_path])
        np.testing.assert_array_equal(self.engine.darray, importer.get_cdms_data.return_value)

    def test_native_failure_does_not_replace_saved_mass_spectrum(self):
        engine = self.engine
        config = engine.config
        config.outfname = str(self.root / "run")
        config.default_file_names()
        config.masslb, config.massub = 0, 1000
        config.nativezlb, config.nativezub = -1000, 1000
        engine.mz, engine.ztab = np.array([100, 101]), np.array([2, 3])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = engine.X * engine.Y
        engine.harray = np.array([[1., 2.], [3., 4.]])
        np.savetxt(config.massdatfile, [[200, 8]])

        with patch.object(CDEng.run_binary, "unidec_call", return_value=7) as native:
            with self.assertRaisesRegex(RuntimeError, "exit code 7"):
                engine.run_deconvolution(process_data=False)

        native.assert_called_once_with(config)
        np.testing.assert_array_equal(np.loadtxt(config.infname), [[100, 2, 1], [100, 3, 3],
                                                                  [101, 2, 2], [101, 3, 4]])
        np.testing.assert_array_equal(np.loadtxt(config.massdatfile, ndmin=2), [[200, 8]])
        self.assertIsNone(engine.fit2d)

    def test_run_returns_without_export_for_empty_histogram(self):
        engine = self.engine
        engine.config.outfname = str(self.root / "empty")
        engine.config.default_file_names()
        engine.darray = np.empty((0, 5))
        with patch.object(CDEng.run_binary, "unidec_call") as native:
            self.assertEqual(engine.run_deconvolution(), 0)
            self.assertEqual(engine.run_deconvolution(process_data=False), 0)
        native.assert_not_called()
        self.assertFalse(Path(engine.config.massdatfile).exists())

    def test_native_rejects_charge_smoothing_on_nonunit_grid(self):
        engine = self.engine
        config = engine.config
        config.outfname = str(self.root / "run")
        config.default_file_names()
        config.CDzbins, config.cdzsig = 0.5, 1
        config.masslb, config.massub = 0, 1000
        engine.mz, engine.ztab = np.array([100, 101]), np.array([2, 2.5])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab)
        engine.mass = engine.X * engine.Y
        engine.harray = np.ones((2, 2))
        with patch.object(CDEng.run_binary, "unidec_call") as native:
            self.assertIsNone(engine.decon_external_call_sequential(engine.harray))
            self.assertIsNone(engine.decon_external_call_all(engine.harray[None, ...]))
            self.assertEqual(engine.run_deconvolution(process_data=False), 0)
        native.assert_not_called()
        self.assertFalse(Path(config.massdatfile).exists())

    def test_sequential_native_error_preserves_input_order_and_reports_exit_code(self):
        engine = self.engine
        engine.config.infname = str(self.root / "input.dat")
        engine.config.CDzbins = 1
        engine.mz, engine.ztab = np.array([100, 101, 102]), np.array([2, 3])
        frame = np.array([[1, 2, 3], [4, 5, 6]])
        with patch.object(CDEng.run_binary, "unidec_call", return_value=7) as native, \
                self.assertRaisesRegex(RuntimeError, "exit code 7"):
            engine.decon_external_call_sequential(frame)
        native.assert_called_once_with(engine.config, silent=True)
        np.testing.assert_array_equal(np.loadtxt(engine.config.infname), [
            [100, 2, 1], [100, 3, 4], [101, 2, 2], [101, 3, 5], [102, 2, 3], [102, 3, 6],
        ])

    def test_native_stack_uses_default_time_and_restores_mode_after_error(self):
        engine = self.engine
        config = engine.config
        config.outfname = str(self.root / "run")
        config.default_file_names()
        config.CDzbins = 1
        engine.fulltime = np.array([0.25, 0.5])
        engine.mz, engine.ztab = np.array([100, 101, 102]), np.array([2, 3])
        stack = np.zeros((2, 2, 3))
        with self.assertRaisesRegex(ValueError, "stack must have shape"):
            engine.decon_external_call_all(stack.transpose(0, 2, 1))

        def run(config):
            self.assertEqual(config.cdmsflag, 2)
            result, axes = CDEng.read_uccd_binary(config.uccdfile)
            np.testing.assert_array_equal(axes[0], engine.fulltime)
            np.testing.assert_array_equal(result, stack)
            if config.datanorm == 0:
                CDEng.write_uccd_binary(config.uccddeconfile, *axes, result)
                return 0
            return 7

        with patch.object(CDEng.run_binary, "unidec_call", side_effect=run):
            config.datanorm = 0
            log = StringIO()
            with redirect_stdout(log):
                result = engine.decon_external_call_all(stack)
            self.assertIn("input=0 output=0 relative_change=nan max_scan_change=nan", log.getvalue())
            np.testing.assert_array_equal(result, stack)
            self.assertIsNone(engine.data.fitdat)
            self.assertEqual(config.cdmsflag, 1)

            config.datanorm = 1
            with self.assertRaisesRegex(RuntimeError, "exit code 7"):
                engine.decon_external_call_all(stack)
            self.assertEqual(config.cdmsflag, 1)
            restored = CDEng.UniDecCD()
            restored.load_config(config.confname)
            self.assertEqual(restored.config.cdmsflag, 1)

    def test_normalized_native_stack_reads_output_without_conservation_diagnostics(self):
        engine = self.engine
        config = engine.config
        config.outfname = str(self.root / "run")
        config.default_file_names()
        config.CDzbins, config.datanorm = 1, 1
        engine.mz, engine.ztab = np.array([100, 101, 102]), np.array([2, 3])
        time = np.array([0.25, 0.5])
        stack = np.arange(12.0).reshape(2, 2, 3)
        expected = stack / stack.max()

        def run(config):
            CDEng.write_uccd_binary(config.uccddeconfile, time, engine.mz, engine.ztab, expected)
            return 0

        log = StringIO()
        with patch.object(CDEng.run_binary, "unidec_call", side_effect=run), redirect_stdout(log):
            result = engine.decon_external_call_all(stack, time)
        np.testing.assert_allclose(result, expected)
        self.assertNotIn("UCCD signal conservation", log.getvalue())
        self.assertEqual(config.cdmsflag, 1)


class TestCDCalibrationAndFiltering(unittest.TestCase):
    @staticmethod
    def _engine(**config):
        engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        defaults = dict(CDslope=10.0, CDcalmode=1)
        defaults.update(config)
        engine.config = SimpleNamespace(**defaults)
        engine.noise = 2.0
        return engine

    def test_linear_and_quadratic_calibration_models(self):
        x = np.array([0.0, 1.0, 2.0])
        np.testing.assert_array_equal(CDEng.slopefunc(x, 3.0), [0.0, 3.0, 6.0])
        np.testing.assert_array_equal(CDEng.linearmodel(x, 3.0, 2.0), [2.0, 5.0, 8.0])
        np.testing.assert_array_equal(CDEng.quadraticmodel(x, 2.0, 3.0, 4.0), [4.0, 9.0, 18.0])

    def test_charge_conversion_positive_and_noise_scaled_modes(self):
        engine = self._engine()
        engine.farray = np.array([[100.0, 10.0], [101.0, 20.0], [102.0, 40.0]])
        engine.convert()
        np.testing.assert_allclose(engine.zarray, [1.0, 2.0, 4.0])
        np.testing.assert_allclose(engine.simp_convert(engine.farray[:, 1]), engine.zarray)

        engine.config.CDslope = -5.0
        engine.convert()
        np.testing.assert_allclose(engine.zarray, [1.0, 2.0, 4.0])
        np.testing.assert_allclose(engine.simp_convert(np.array([10.0, 20.0])), [1.0, 2.0])

    def test_unset_calibration_leaves_conversion_unchanged(self):
        engine = self._engine(CDslope=0)
        engine.farray = np.array([[100., 20.]])
        engine.zarray = np.array([2.0])
        engine.convert()
        np.testing.assert_array_equal(engine.zarray, [2.0])
        np.testing.assert_array_equal(engine.simp_convert(engine.farray[:, 1]), [20.0])

    def test_explicit_noise_scaled_calibration_and_optional_filter_ranges(self):
        engine = self._engine(CDcalmode=0)
        events = np.array([[100., 20.], [101., 40.], [102., 60.]])
        engine.farray = events.copy()
        np.testing.assert_array_equal(engine.filter_mz(), events)
        np.testing.assert_array_equal(engine.filter_int(None), events)
        engine.filter_z([1, 3], slope=10)
        self.assertEqual(engine.config.CDslope, 10)
        np.testing.assert_array_equal(engine.farray, events[1:2])
        engine.convert()
        np.testing.assert_array_equal(engine.zarray, [2.0])

    def test_calibration_fits_return_parameters_and_unique_charge_curve(self):
        engine = self._engine()
        charges = np.repeat(np.arange(1., 6.), 2)
        models = (
            (engine.get_fit, [3.], 3 * charges),
            (engine.get_fit_linear, [3., 2.], 3 * charges + 2),
            (engine.get_fit_quadratic, [2., 3., 4.], 2 * charges**2 + 3 * charges + 4),
        )
        for fit, parameters, intensity in models:
            with self.subTest(model=fit.__name__):
                found, curve = fit(np.column_stack((charges, intensity)))
                np.testing.assert_allclose(found, parameters)
                np.testing.assert_allclose(curve, np.column_stack((charges[::2], intensity[::2])))

    def test_mz_filter_keeps_its_limits_and_charge_filter_does_not(self):
        engine = self._engine()
        engine.farray = np.array([
            [100.0, 10.0], [101.0, 20.0], [102.0, 30.0], [103.0, 40.0]
        ])
        engine.filter_mz([100.0, 103.0])
        np.testing.assert_array_equal(engine.farray[:, 0], [100.0, 101.0, 102.0, 103.0])
        engine.filter_mz([100.5, 102.5])
        np.testing.assert_array_equal(engine.farray[:, 0], [101.0, 102.0])

        engine.farray = np.array([[100.0, 10.0], [101.0, 20.0], [102.0, 30.0]])
        engine.filter_z([1.0, 3.0])
        np.testing.assert_array_equal(engine.farray, [[101.0, 20.0]])

    def test_extract_intensities_filters_events_and_scales_signal_to_noise(self):
        engine = self._engine(adductmass=1.0)
        engine.darray = np.array([
            [59.9, 11], [60.5, 10], [61, 12], [61.5, 14], [61, 60], [62.1, 13],
            [61, 6], [61, 5], [40.5, 20], [41, 22], [41.5, 24], [41, 80],
        ], dtype=float)
        original = engine.darray.copy()

        extracts, snextracts = engine.extract_intensities(120, 2, 3, window=1, sdmult=1, noise_mult=3)

        np.testing.assert_array_equal(extracts, [[2, 10], [2, 12], [2, 14], [3, 20], [3, 22], [3, 24]])
        np.testing.assert_array_equal(snextracts, [[2, 5], [2, 6], [2, 7], [3, 10], [3, 11], [3, 12]])
        np.testing.assert_array_equal(engine.darray, original)

    def test_extract_intensities_keeps_later_charges_after_empty_first_window(self):
        engine = self._engine(adductmass=1.0)
        engine.darray = np.array([[41, 20], [41, 22], [25, 30], [25, 32]], dtype=float)

        extracts, snextracts = engine.extract_intensities(120, 2, 5, window=1)

        np.testing.assert_array_equal(extracts, [[3, 20], [3, 22], [5, 30], [5, 32]])
        np.testing.assert_array_equal(snextracts, [[3, 10], [3, 11], [5, 15], [5, 16]])

    def test_extract_intensities_returns_empty_lists_when_no_windows_match(self):
        engine = self._engine(adductmass=1.0)
        engine.darray = np.array([[16, 20]], dtype=float)

        extracts, snextracts = engine.extract_intensities(120, 2, 3, window=1)

        self.assertEqual(extracts, [])
        self.assertEqual(snextracts, [])


class TestCDHistogramAndTransform(unittest.TestCase):
    @staticmethod
    def _engine(**config):
        engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        defaults = dict(
            minmz=-1, maxmz=-1, startz=-1, endz=-1, datanorm=0,
            CDiitflag=False, adductmass=1.0, massbins=10.0,
            masslb=0.0, massub=1000.0, poolflag=0,
        )
        defaults.update(config)
        engine.config = SimpleNamespace(**defaults)
        engine.data = SimpleNamespace()
        return engine

    def test_histogram_keeps_a_small_but_valid_bin_width(self):
        engine = self._engine()
        x, y = np.array([100., 100.5]), np.array([1., 2.])
        engine.farray = np.column_stack((x, np.ones(2), np.zeros((2, 3))))
        engine.zarray = y
        engine.histogram(mzbins=0.5, x=x, y=y, mzrange=[100, 101], zrange=[1, 3])
        self.assertEqual(engine.config.mzbins, 0.5)
        np.testing.assert_allclose(engine.mz, [100, 100.5])
        engine.histogram(mzbins=0.0005, x=x, y=y, mzrange=[100, 101], zrange=[1, 3])
        self.assertEqual(engine.config.mzbins, 1)

    def test_gaussian_response_is_centered_on_its_reference(self):
        np.testing.assert_allclose(CDEng.ndis(np.array([3., 5., 7.]), 5, 2), np.exp([-0.5, 0, -0.5]))

    def test_tiny_histogram_counts_bin_edges_and_unequal_axes(self):
        engine = self._engine()
        x = np.array([100.0, 100.5, 101.0, 102.0, 102.5])
        y = np.array([1.0, 1.0, 2.0, 2.0, 2.5])
        engine.farray = np.column_stack((x, np.ones(len(x)), np.zeros((len(x), 3))))
        engine.zarray = y

        engine.histogram(
            mzbins=1.0, zbins=1.0, x=x, y=y,
            mzrange=[100.0, 103.0], zrange=[1.0, 3.0],
        )

        self.assertEqual(engine.harray.shape, (2, 3))
        np.testing.assert_array_equal(engine.mz, [100.0, 101.0, 102.0])
        np.testing.assert_array_equal(engine.ztab, [1.0, 2.0])
        np.testing.assert_array_equal(engine.harray, [[1.0, 1.0, 0.0], [0.0, 1.0, 2.0]])

    def test_histogram_empty_selection_returns_empty_marker(self):
        engine = self._engine()
        engine.farray = np.empty((0, 5))
        engine.zarray = np.array([])
        self.assertEqual(engine.histogram(x=np.array([]), y=np.array([])), 0)
        self.assertEqual(engine.harray, [])
        self.assertEqual(engine.set_up_hist_axes(), ([], []))
        self.assertEqual(engine.harray, [])

    def test_histogram_axes_use_event_and_charge_arrays_by_default(self):
        engine = self._engine(minmz=None, maxmz=None, startz=1, endz=4)
        engine.farray = np.array([[100.3, 10.], [102.7, 20.]])
        engine.zarray = np.array([1.2, 3.7])
        mz_edges, charge_edges = engine.set_up_hist_axes()
        np.testing.assert_array_equal(mz_edges, [99.5, 100.5, 101.5, 102.5, 103.5])
        np.testing.assert_array_equal(charge_edges, [0.5, 1.5, 2.5, 3.5, 4.5])
        engine.histogram()
        self.assertEqual(engine.harray.sum(), 2)
        self.assertEqual(engine.harray[-1, -1], 1)

    def test_automatic_axes_give_a_single_integer_event_one_bin_per_dimension(self):
        engine = self._engine(minmz=None, maxmz=None, startz=1, endz=10)
        engine.histogram(x=np.array([100.]), y=np.array([5.]))
        np.testing.assert_array_equal(engine.harray, [[1.]])

    def test_fixed_mz_axis_keeps_ions_in_last_half_bin(self):
        engine = self._engine(minmz=-100, maxmz=-103, startz=1, endz=4)
        engine.histogram(x=np.array([100., 102.75, 103.]), y=np.array([2., 2., 2.]))
        np.testing.assert_array_equal(engine.mz, [100, 101, 102, 103])
        np.testing.assert_array_equal(engine.harray, [[1, 0, 0, 2]])

    def test_weighted_histogram_uses_configured_axes_and_normalizes_nonzero_bins(self):
        engine = self._engine(minmz=-100, maxmz=-103, startz=-1, endz=-4, CDiitflag=True, datanorm=1)
        engine.farray = np.array([[100, 7, 1, 2, 1], [100, 7, 2, 3, 2], [102, 8, 2, 10, 2]])
        engine.zarray = np.array([1, 1, 2])

        engine.histogram(mzbins=0)

        self.assertEqual(engine.config.mzbins, 1)
        np.testing.assert_array_equal(engine.mz, [100, 101, 102, 103])
        np.testing.assert_array_equal(engine.ztab, [1, 2])
        np.testing.assert_array_equal(engine.harray, [[0.5, 0, 0, 0], [0, 0, 1, 0]])

        engine.histogram(mzrange=[200, 203], zrange=[1, 3])
        np.testing.assert_array_equal(engine.harray, np.zeros((2, 3)))

    def test_injection_time_weighting_is_off_until_the_user_turns_it_on(self):
        engine = CDEng.UniDecCD()
        self.assertIs(engine.config.CDiitflag, False)
        engine.config.CDiitflag = True
        engine.reset_config()
        self.assertIs(engine.config.CDiitflag, False)
        # The fourth column holds the weights. They must not matter while the flag is off.
        engine = self._engine(minmz=100, maxmz=102, startz=1, endz=2)
        engine.farray, engine.zarray = np.array([[100, 7, 1, 5, 1], [100, 7, 2, 9, 2]]), np.array([1, 1])
        engine.histogram()
        self.assertEqual(np.sum(engine.harray), 2)

    def test_centroid_overlap_filter_keeps_isolated_ions_and_singletons(self):
        engine = self._engine()
        events = np.array([[100, 8], [105, 7], [106, 8], [112, 9], [115, 6]])
        engine.farray = events.copy()
        np.testing.assert_array_equal(engine.filter_centroid_all(mz_threshold=0), events)
        np.testing.assert_array_equal(engine.filter_centroid_all(mz_threshold=1), events[[0, 3, 4]])

        for size in (0, 1):
            with self.subTest(size=size):
                engine.farray = events[:size].copy()
                np.testing.assert_array_equal(engine.filter_centroid_all(), events[:size])

    def test_centroid_overlap_filter_compares_only_ions_from_the_same_scan(self):
        engine = self._engine()
        # Ions close in m/z but in different scans were measured separately.
        events = np.array([[100, 8, 1], [110, 7, 1], [100.2, 8, 2], [100.6, 9, 2], [120, 9, 2], [120.1, 6, 3]])
        engine.farray = events.copy()
        np.testing.assert_array_equal(engine.filter_centroid_all(mz_threshold=1), events[[0, 1, 4, 5]])
        # The rows can come in any order, and the ions that stay keep theirs.
        engine.farray = events[[2, 0, 4, 1, 5, 3]]
        np.testing.assert_array_equal(engine.filter_centroid_all(mz_threshold=1), events[[0, 4, 1, 5]])

    def test_scan_compression_does_not_change_which_ions_overlap(self):
        for compress in (0, 2):
            with self.subTest(compress=compress), tempfile.TemporaryDirectory() as directory:
                engine = CDEng.UniDecCD()
                engine.config.startz, engine.config.endz = 1, 4
                engine.config.CDslope, engine.config.CDcalmode, engine.config.CDres = 10, 1, 1
                engine.config.CDScanCompress = compress
                engine.config.infname = Path(directory) / "input.dat"
                engine.darray = np.array([[100, 15, 2, 1, 1], [110, 15, 2, 1, 1], [100, 15, 3, 1, 2], [105, 15, 3, 1, 2]])
                self.assertEqual(engine.process_data(transform=False), 1)
                np.testing.assert_array_equal(engine.farray[:, 0], [100, 110, 100, 105])
                np.testing.assert_array_equal(engine.farray[:, 2], [1, 1, 1, 1] if compress else [2, 2, 3, 3])

    def test_ucd_process_data_selects_events_and_smashes_histogram_bins(self):
        engine = self._engine(
            minmz=50, maxmz=54, startz=1, endz=3, CDScanStart=2, CDScanEnd=3,
            CDScanCompress=1, CDres=0, CDslope=10.0, CDcalmode=1, mzbins=1, CDzbins=1,
            smooth=0, smoothz=0, intthresh=0, reductionpercent=0, subbuff=0, subbufz=0,
            smashrange=(51, 53), smashlist=[(53, 1, 3, 1)], smashflag=1,
        )
        engine.pks = peakstructure.Peaks()
        # The retained events span both included scans and both charge bins.
        selected = [
            (51, 20, 2), (52, 20, 2), (53.25, 20, 2),
            (51, 32, 3), (52, 32, 3), (53.25, 32, 3),
        ]
        rejected = [
            (51, 20, 1), (51, 20, 4), (49.9, 20, 2), (54.1, 20, 2),
            (51, 10, 2), (51, 40, 2),
        ]
        engine.darray = np.array([(mz, signal, scan, 1, scan / 60) for mz, signal, scan in selected + rejected])
        original = engine.darray.copy()

        with tempfile.TemporaryDirectory() as directory:
            engine.config.infname = Path(directory) / "input.txt"
            self.assertEqual(engine.process_data(transform=False), 1)
            np.testing.assert_array_equal(np.loadtxt(engine.config.infname), [[51, 2], [52, 0], [53, 1]])

        np.testing.assert_array_equal(engine.darray, original)
        np.testing.assert_array_equal(engine.farray[:, :3], selected)
        np.testing.assert_array_equal(engine.mz, [51, 52, 53])
        np.testing.assert_array_equal(engine.ztab, [2, 3])
        np.testing.assert_array_equal(engine.harray, [[1, 0, 1], [1, 0, 0]])

    def test_malformed_scan_settings_can_be_ignored_independently(self):
        engine = CDEng.UniDecCD()
        engine.config.minmz, engine.config.maxmz = 50, 56
        engine.config.startz, engine.config.endz = 1, 4
        engine.config.CDslope, engine.config.CDcalmode = 10, 1
        engine.config.CDres = 0
        engine.darray = np.array([[51, 15, 1, 1, 1], [52, 22, 2, 1, 2], [54, 35, 3, 1, 3]])
        with tempfile.TemporaryDirectory() as directory:
            engine.config.infname = Path(directory) / "input.dat"
            for start, stop, scans in (("invalid", "2", [1, 2]), ("2", None, [2, 3]), (4, 5, [])):
                with self.subTest(start=start, stop=stop):
                    engine.config.CDScanStart, engine.config.CDScanEnd = start, stop
                    self.assertEqual(engine.process_data(transform=False), int(bool(scans)))
                    np.testing.assert_array_equal(engine.farray[:, 2], scans)

    def test_histogram_threshold_and_reduction_remove_only_the_low_bins(self):
        engine = self._engine(smooth=0, smoothz=0, intthresh=2, reductionpercent=50,
                              subbuff=0, subbufz=0, smashrange=[], smashlist=[])
        engine.harray = np.array([[1., 2., 3.], [0., 4., 5.]])
        result = engine.hist_data_prep()
        np.testing.assert_array_equal(result, [[0, 0, 0], [0, 0, 5]])

    def test_histogram_explicit_filters_preserve_shape_across_frames(self):
        engine = self._engine(smashrange=[], smashlist=[], smashflag=0)
        engine.X, engine.Y = np.meshgrid([11., 21., 31.], [1., 2.])
        engine.mass = (engine.X - 1) * engine.Y
        stack = np.arange(1., 13.).reshape(2, 2, 3)
        expected = stack.copy()
        expected[:, 0, 0] = 0
        expected[:, 1, 2] = 0
        np.testing.assert_array_equal(engine.hist_mass_filter(stack.copy(), (20, 40)), expected)

        expected = stack.copy()
        expected[:, :, 1] = 0
        np.testing.assert_array_equal(engine.hist_filter_smash(stack.copy(), (11, 31)), expected)
        self.assertEqual(engine.config.smashrange, (11, 31))

        # At offset 1.7 only charge 2 at mass 20 exceeds the native-charge bound.
        np.testing.assert_array_equal(engine.hist_nativeZ_filter([-1000, 1.7], stack.copy()),
                                      [[[1, 2, 3], [0, 5, 6]], [[7, 8, 9], [0, 11, 12]]])

    def test_transform_empty_histogram_returns_without_replacing_mass_data(self):
        engine = self._engine()
        engine.harray = np.empty((0, 0))
        engine.mz = engine.ztab = np.array([])
        engine.mass = engine.harray.copy()
        previous = np.array([[20, 1]])
        engine.data.massdat = previous
        self.assertEqual(engine.transform(), 0)
        self.assertIs(engine.data.massdat, previous)

    def test_charge_axis_preprocessing_smooths_only_the_charge_dimension(self):
        engine = self._engine(smooth=0, smoothz=1, smoothdt=4, subbuff=0, subbufz=0, subbufdt=3,
                              intthresh=0, reductionpercent=0, smashrange=[], smashlist=[])
        histogram = np.zeros((9, 3))
        histogram[4, 1] = 1
        expected = np.zeros((9, 3))
        expected[:, 1] = [0.000133830624614742, 0.00443186162003127, 0.0539911274207044,
                          0.241971445656601, 0.398943469356098, 0.241971445656601,
                          0.0539911274207044, 0.00443186162003127, 0.000133830624614742]
        np.testing.assert_allclose(engine.hist_data_prep(histogram), expected, atol=1e-14)

    def test_charge_axis_baseline_uses_charge_buffer(self):
        engine = self._engine(smooth=0, smoothz=0, smoothdt=0, subbuff=0, subbufz=1, subbufdt=3,
                              intthresh=0, reductionpercent=0, smashrange=[], smashlist=[])
        histogram = np.full((5, 3), 2.)
        histogram[2, 1] = 7
        np.testing.assert_array_equal(engine.hist_data_prep(histogram),
                                      [[0, 0, 0], [0, 0, 0], [0, 5, 0], [0, 0, 0], [0, 0, 0]])

    def test_data_reduction_uses_only_occupied_histogram_bins(self):
        engine = self._engine()
        harray = np.array([[0.0, 1.0, 0.0], [2.0, 0.0, 3.0], [0.0, 4.0, 0.0]])

        result = engine.hist_datareduction(harray, 50)

        np.testing.assert_array_equal(result, [[0.0, 0.0, 0.0], [0.0, 0.0, 3.0], [0.0, 4.0, 0.0]])

    def test_data_reduction_handles_empty_and_boundary_percentages(self):
        engine = self._engine()
        empty = np.zeros((2, 2))
        np.testing.assert_array_equal(engine.hist_datareduction(empty, 100), empty)

        harray = np.array([[0.0, 1.0], [2.0, 3.0]])
        np.testing.assert_array_equal(engine.hist_datareduction(harray.copy(), 0), harray)
        np.testing.assert_array_equal(engine.hist_datareduction(harray.copy(), 100), np.zeros((2, 2)))

    def test_mass_transform_uses_mz_minus_adduct_times_charge(self):
        engine = self._engine()
        engine.histogram(mzbins=10, zbins=1, x=np.array([11., 21.]), y=np.array([1., 2.]),
                         mzrange=[11, 31], zrange=[1, 3])
        np.testing.assert_array_equal(engine.mass, [[10.0, 20.0], [20.0, 40.0]])
        harray = np.array([[1.0, 2.0], [3.0, 4.0]])

        result = engine.transform(harray=harray)

        expected_massdat = np.array([
            [0.0, 0.0], [10.0, 1.0], [20.0, 5.0], [30.0, 0.0],
            [40.0, 4.0], [50.0, 0.0], [60.0, 0.0],
        ])
        np.testing.assert_array_equal(result.massdat, expected_massdat)
        self.assertEqual(engine.config.massdatnormtop, 5.0)

    def test_mass_transform_conserves_total_signal_in_both_modes(self):
        harray = np.array([[1.0, 2.0], [3.0, 4.0]])
        for poolflag in (0, 1):
            with self.subTest(poolflag=poolflag):
                engine = self._engine(poolflag=poolflag)
                engine.histogram(mzbins=10, zbins=1, x=np.array([11., 21.]), y=np.array([1., 2.]),
                                 mzrange=[11, 31], zrange=[1, 3])
                np.testing.assert_array_equal(engine.mass, [[10, 20], [20, 40]])

                result = engine.transform(harray=harray)

                self.assertAlmostEqual(np.sum(result.massdat[:, 1]), 10)
                engine.harray = harray.copy()
                engine.transform_mzmass()
                self.assertAlmostEqual(np.sum(engine.data.mzmassgrid), np.sum(harray))

    def test_mass_integration_keeps_single_occupied_bin_and_empty_rows(self):
        engine = self._engine(poolflag=0)
        engine.mz = np.array([11., 21., 31.])
        engine.ztab = np.array([1., 2., 3.])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = (engine.X - engine.config.adductmass) * engine.Y
        harray = np.array([[2., 3., 0.], [0., 7., 0.], [0., 0., 0.]])

        result = engine.transform(harray=harray)
        mass_grid = result.massgrid.reshape((-1, 3))
        np.testing.assert_allclose(mass_grid.sum(axis=0), [5, 7, 0])
        np.testing.assert_allclose(result.massdat[result.massdat[:, 0] == 40, 1], [7])

        empty_result = engine.transform(harray=np.zeros_like(harray))
        self.assertEqual(empty_result.massdat.shape, (0, 2))
        self.assertEqual(empty_result.massgrid.size, 0)

    def test_mz_mass_grid_preserves_signal_per_column_and_zeros(self):
        engine = self._engine(poolflag=1)
        engine.harray = np.empty((0, 0))
        self.assertEqual(engine.transform_mzmass(), 0)

        engine.mz = np.array([11., 21., 31.])
        engine.ztab = np.array([1., 2.])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = (engine.X - engine.config.adductmass) * engine.Y
        engine.harray = np.array([[2., 2., 0.], [4., 6., 0.]])
        mass_axis = np.arange(0, 71, 10)
        engine.data.massdat = np.column_stack((mass_axis, np.zeros_like(mass_axis)))

        engine.transform_mzmass()

        expected = np.zeros((len(mass_axis), len(engine.mz)))
        expected[1:3, 0] = [2, 4]
        # Interpolation adds the midpoint, then scales the column from 12 to 8.
        expected[2:5, 1] = np.array([2, 4, 6]) * (2 / 3)
        np.testing.assert_allclose(engine.data.mzmassgrid, expected)
        np.testing.assert_allclose(engine.data.mzmassgrid.sum(axis=0), [6, 8, 0])

    def test_mass_axis_uses_occupied_bins_and_clips_padding_to_configured_bounds(self):
        engine = self._engine(masslb=90, massub=210)
        engine.harray = np.array([[0., 5., 0.], [0., 7., 0.]])
        engine.mass = np.array([[10., 100., 1000.], [20., 200., 2000.]])

        np.testing.assert_array_equal(engine.create_mass_axis(), np.arange(90, 210, 10))
        self.assertEqual(engine.create_mass_axis(harray=np.zeros_like(engine.harray)), 0)

    def test_signed_config_mass_bounds_preserve_in_range_cd_counts_and_axis(self):
        counts = np.array([[1., 2., 3., 4., 5.]])
        for lower, upper in ((-5000, -50000), (5000, -50000), (-5000, 50000)):
            with self.subTest(lower=lower, upper=upper):
                engine = self._engine(masslb=lower, massub=upper, massbins=100)
                engine.mass = np.array([[4900., 5000., 8000., 50000., 50100.]])
                filtered = engine.hist_mass_filter(counts.copy())
                np.testing.assert_array_equal(filtered, [[0., 2., 3., 4., 0.]])
                np.testing.assert_array_equal(engine.create_mass_axis(harray=counts), np.arange(5000, 50000, 100))

    def test_transform_uses_external_grid_axes_without_replacing_engine_data(self):
        engine = self._engine(poolflag=1)
        engine.X, engine.Y = np.meshgrid([11, 21, 31], [1, 2], indexing="xy")
        original_data = engine.data
        target = SimpleNamespace()
        mz, charge = np.array([41., 51.]), np.array([2.])
        mass = (mz - engine.config.adductmass) * charge[:, None]

        result = engine.transform(np.array([[3., 4.]]), dataobj=target, ztab=charge, mass=mass, mz=mz)

        self.assertIs(result, target)
        self.assertIs(engine.data, original_data)
        np.testing.assert_array_equal(result.data2, [[41, 3], [51, 4]])
        np.testing.assert_array_equal(result.zdat, [[2, 7]])
        np.testing.assert_array_equal(result.mzgrid, [[41, 2, 3], [51, 2, 4]])
        self.assertAlmostEqual(result.massdat[:, 1].sum(), 7)

    def test_interpolated_mass_total_counts_only_signal_inside_the_limits(self):
        cases = (
            # 90 of the signal is above the upper limit.
            ([100., 110., 500.], [1., 2., 90.], 50, 200, 3),
            # The mass at 95 is inside the limits but past the last sampled mass, 90.
            ([80., 95., 110.], [2., 5., 2.], 90, 100, 5),
            # Masses exactly at the limits count.
            ([90., 100., 110.], [2., 5., 4.], 90, 110, 11),
        )
        for mass, intensity, lower, upper, total in cases:
            with self.subTest(mass=mass):
                engine = self._engine(poolflag=1, masslb=lower, massub=upper)
                engine.mz, engine.ztab = np.array(mass), np.array([1.])
                engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab)
                engine.mass = engine.X.copy()
                engine.harray = np.array([intensity])
                self.assertAlmostEqual(engine.transform().massdat[:, 1].sum(), total)

    def test_mz_mass_grid_total_counts_only_signal_inside_the_limits(self):
        engine = self._engine(poolflag=1, masslb=50, massub=200)
        engine.mz, engine.ztab = np.array([100.]), np.array([1., 2., 5.])
        engine.mass = engine.ztab[:, None] * engine.mz
        engine.harray = np.array([[1.], [2.], [90.]])
        engine.data.massdat = np.column_stack((np.arange(50, 200, 10), np.zeros(15)))
        engine.transform_mzmass()
        self.assertAlmostEqual(engine.data.mzmassgrid.sum(), 3)

    def test_interpolated_mass_transform_keeps_an_empty_charge_row_zero(self):
        engine = self._engine(poolflag=1)
        engine.mz = np.array([11., 21., 31.])
        engine.ztab = np.array([1., 2.])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab)
        engine.mass = (engine.X - engine.config.adductmass) * engine.Y
        engine.harray = np.array([[1., 3., 2.], [0., 0., 0.]])

        result = engine.transform()

        grid = result.massgrid.reshape(-1, 2)
        np.testing.assert_array_equal(grid[:, 1], 0)
        np.testing.assert_allclose(result.massdat[:, 1].sum(), 6)


class TestCDPeakShapeKernel(unittest.TestCase):
    def test_charge_only_blur_has_no_mz_component_and_preserves_integer_axes(self):
        engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        engine.config = SimpleNamespace(mzsig=0, zsig=2, CDzbins=1, psfunz=0)
        engine.mz, engine.ztab = np.arange(4) + 1, np.arange(3) + 1
        engine.make_kernel()
        offsets = np.arange(3, dtype=float)
        weights = np.exp2(-offsets**2) + np.exp2(-(offsets - 3)**2)
        np.testing.assert_allclose(engine.kernel[:, 0], weights / weights.sum())
        np.testing.assert_array_equal(engine.kernel[:, 1:], 0)
        np.testing.assert_allclose(CDEng.ndis(np.array([-2., 0., 2.]), 0, 2), [np.exp(-0.5), 1, np.exp(-0.5)])


class TestCDDiagnosticPlots(unittest.TestCase):
    def test_simulated_distribution_and_plotted_projections(self):
        engine = CDEng.UniDecCD()
        engine.mz = np.arange(1000., 6000., 1000.)
        engine.ztab = np.arange(10., 13.)
        engine.sim_dist()
        self.assertEqual(engine.harray.shape, (3, 5))
        self.assertEqual(engine.harray.argmax(), np.ravel_multi_index((2, 2), (3, 5)))
        self.assertEqual(engine.harray.max(), 1)
        self.assertEqual(engine.config.rawflag, 1)

        # Smaller, asymmetric data keeps both axis projections distinguishable.
        engine.harray = np.array([[0., 1., 2., 3., 4.], [4., 0., 0., 0., 0.], [0., 2., 1., 0., 0.]])
        engine.data.massdat = np.array([[10000., 4.], [20000., 13.]])
        engine.data.mzmassgrid = np.array([[4., 0., 0., 0., 0.], [0., 3., 3., 3., 4.]])
        for plot, grid, vertical, has_contours in (
            (engine.plot_add, engine.harray, engine.ztab, False),
            (engine.plot_hist, engine.harray, engine.ztab, True),
            (engine.plot_mzmass_hist, engine.data.mzmassgrid, engine.data.massdat[:, 0], True),
        ):
            with self.subTest(plot=plot.__name__):
                figure = plt.figure()
                try:
                    with patch.object(plt, "show") as show:
                        plot()
                    self.assertEqual(show.call_count, int(has_contours))
                    self.assertEqual(len(figure.axes), 3 if has_contours else 2)
                    if has_contours:
                        self.assertTrue(figure.axes[0].collections)
                    for line_axis, grid_axis, coordinates in zip(figure.axes[-2:], (0, 1), (engine.mz, vertical)):
                        line, = line_axis.lines
                        projection = grid.sum(axis=grid_axis)
                        np.testing.assert_array_equal(line.get_xdata(), coordinates)
                        np.testing.assert_allclose(line.get_ydata(), projection / projection.max())
                finally:
                    plt.close(figure)


if __name__ == "__main__":
    unittest.main()
