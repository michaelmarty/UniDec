import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch

import h5py
import numpy as np

from unidec.modules.ChromEng import ChromEngine, plot_intensity
from unidec.modules import dia_ptcr
from unidec.modules.unidecstructure import UniDecConfig


class TestUniChromWorkflow(unittest.TestCase):
    def test_scan_selection_records_the_arithmetic_midpoint(self):
        engine = ChromEngine()
        engine.chromdat = SimpleNamespace(
            get_avg_scan=lambda **kw: np.array([[100, 3], [101, 5]]),
            get_times_from_scans=lambda scans: (1., 2., 3.),
        )
        engine.get_data_from_scans([4, 10])
        self.assertEqual(engine.attrs["scanmid"], 7)

    def test_data_and_extract_normalization_default_to_off(self):
        engine = ChromEngine()
        config = engine.config
        self.assertEqual((config.datanorm, config.exnorm), (0, 0))

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "sample.hdf5")
            engine.data.new_file(str(path))
            config.datanorm = config.exnorm = 1
            config.read_hdf5(str(path), project=True)
            self.assertEqual((config.datanorm, config.exnorm), (0, 0))

            config.datanorm = config.exnorm = 1
            config.write_hdf5(str(path))
            engine.reset_config()
            self.assertEqual((config.datanorm, config.exnorm), (0, 0))
            config.read_hdf5(str(path), project=True)
            self.assertEqual((config.datanorm, config.exnorm), (1, 1))

    def test_legacy_outputs_are_discovered_without_redirecting_project_writes(self):
        with tempfile.TemporaryDirectory(prefix="unichrom-legacy-outputs-") as directory:
            root = Path(directory)
            project = root / "sample.hdf5"
            project.touch()
            legacy_directory = root / "UniDec_Figures_and_Files"
            legacy_directory.mkdir()
            legacy_output = legacy_directory / "sample_report.html"
            legacy_output.write_text("legacy", encoding="utf-8")

            engine = ChromEngine()
            engine.setup_filenames(str(project))

            self.assertEqual(Path(engine.find_output_file("report.html")), legacy_output)
            self.assertEqual(Path(engine.config.output_file("report.html")),
                             root / "sample_unidecfiles" / "report.html")

    def test_unichrom_settings_round_trip_through_hdf5(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "config.hdf5")
            config = UniDecConfig()
            self.assertEqual(config.UClineardecon, 1)
            self.assertEqual(config.UCtype, 0)
            self.assertEqual(config.chromatogram_type, 0)
            self.assertEqual(config.chromatogram_norm, 0)
            self.assertFalse(config.calc_unichrom_scores)
            config.UClineardecon = 0
            config.UCtype = 1
            config.chromatogram_type = 1
            config.chromatogram_norm = 1
            config.calc_unichrom_scores = True
            config.write_hdf5(str(path))
            with h5py.File(path, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["UClineardecon"], 0)
                self.assertEqual(hdf["config"].attrs["UCtype"], 1)
                self.assertEqual(hdf["config"].attrs["chromatogram_type"], 1)
                self.assertEqual(hdf["config"].attrs["chromatogram_norm"], 1)
                self.assertTrue(hdf["config"].attrs["calc_unichrom_scores"])
            restored = UniDecConfig()
            restored.read_hdf5(str(path))
            self.assertEqual(restored.UClineardecon, 0)
            self.assertEqual(restored.UCtype, 1)
            self.assertEqual(restored.chromatogram_type, 1)
            self.assertEqual(restored.chromatogram_norm, 1)
            self.assertTrue(restored.calc_unichrom_scores)

            with h5py.File(path, "a") as hdf:
                del hdf["config"].attrs["chromatogram_type"]
                del hdf["config"].attrs["chromatogram_norm"]
                del hdf["config"].attrs["calc_unichrom_scores"]
            legacy = UniDecConfig()
            legacy.read_hdf5(str(path))
            self.assertEqual(legacy.chromatogram_type, 0)
            self.assertEqual(legacy.chromatogram_norm, 0)
            self.assertFalse(legacy.calc_unichrom_scores)

    def test_plot_intensity_normalizes_without_changing_stored_data(self):
        data = np.array([[0.0, 2.0], [1.0, 4.0]])
        original = data.copy()

        np.testing.assert_allclose(plot_intensity(data, normalize=True), [0.5, 1.0])
        np.testing.assert_array_equal(data, original)
        np.testing.assert_array_equal(plot_intensity(data), data[:, 1])
        np.testing.assert_array_equal(plot_intensity(np.zeros((2, 2)), normalize=True), [0.0, 0.0])

    def test_selected_chromatogram_uses_configured_cache(self):
        engine = object.__new__(ChromEngine)
        engine.config = Mock(chromatogram_type=0)
        engine.ticdat = "tic"
        engine.bpcdat = "bpc"

        self.assertEqual(engine.get_selected_chromatogram(), ("tic", "Total Ion Chromatogram"))

        engine.config.chromatogram_type = 1
        self.assertEqual(engine.get_selected_chromatogram(), ("bpc", "Base Peak Chromatogram"))

    def test_peak_detection_uses_selected_bpc(self):
        engine = object.__new__(ChromEngine)
        engine.config = Mock(chromatogram_type=1, chrom_peak_width=2)
        engine.ticdat = np.array([[0.0, 100.0], [1.0, 1.0], [2.0, 100.0]])
        engine.bpcdat = np.array([[0.0, 2.0], [1.0, 8.0], [2.0, 2.0]])

        with patch("unidec.modules.ChromEng.ud.gsmooth", side_effect=lambda data, width: data), \
                patch("unidec.modules.ChromEng.ud.noise_level2", return_value=0.25), \
                patch("unidec.modules.ChromEng.ud.peakdetect_nonlinear", return_value=[]) as detect:
            self.assertEqual(engine.get_chrom_peaks(), ([], []))

        detected = detect.call_args.args[0]
        np.testing.assert_array_equal(detected[:, 0], engine.bpcdat[:, 0])
        np.testing.assert_array_equal(detected[:, 1], [0.0, 1.0, 0.0])
        self.assertEqual(detect.call_args.kwargs, {"window": 2, "threshold": 0.25})

    def test_time_parsing_uses_selected_bpc_axis(self):
        engine = object.__new__(ChromEngine)
        engine.config = Mock(chromatogram_type=1, time_window=2, time_start=None, time_end=None)
        engine.ticdat = np.array([[0.0, 1.0], [1.0, 1.0], [2.0, 1.0]])
        engine.bpcdat = np.array([[10.0, 1.0], [12.0, 1.0], [14.0, 1.0]])
        engine.data = Mock()
        engine.attrs = {"source": "bpc"}
        engine.chromdat = Mock(times=[10., 12., 14.], scans=[1, 2, 3])
        engine.get_data_from_times = Mock(return_value="spectrum")

        engine.add_regular_times()

        self.assertEqual(
            engine.get_data_from_times.call_args_list,
            [call(10.0, 12.0), call(12.0, 14.0)],
        )

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_opening_chromatogram_caches_tic_and_bpc(self, create_importer):
        tic = [[0.0, 10.0], [1.0, 20.0]]
        bpc = [[0.0, 4.0], [1.0, 7.0]]
        importer = create_importer.return_value
        importer.get_polarity.return_value = "Positive"
        importer.get_tic.return_value = tic
        importer.get_bpc.return_value = bpc
        importer.scans = [1, 2]

        engine = object.__new__(ChromEngine)
        engine.data = Mock()
        engine.setup_filenames = Mock()
        engine.clear = Mock()
        engine.open = Mock()
        engine.update_history = Mock()

        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory, "sample.raw"))
            self.assertFalse(engine.load_mzml(path, load_hdf5=False))

        create_importer.assert_called_once_with(path)
        importer.get_tic.assert_called_once_with()
        importer.get_bpc.assert_called_once_with()
        np.testing.assert_array_equal(engine.ticdat, tic)
        np.testing.assert_array_equal(engine.bpcdat, bpc)

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_chromatogram_can_route_hdf5_cache_to_managed_path(self, create_importer):
        importer = create_importer.return_value
        importer.get_polarity.return_value = "Positive"
        importer.get_tic.return_value = [[0.0, 1.0], [1.0, 2.0]]
        importer.get_bpc.return_value = [[0.0, 0.5], [1.0, 1.5]]
        importer.scans = [1, 2]

        engine = object.__new__(ChromEngine)
        engine.data = Mock()
        engine.setup_filenames = Mock()
        engine.clear = Mock()
        engine.open = Mock()
        engine.update_history = Mock()

        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory, "input", "sample.mzML")
            managed = Path(directory, "work", "operation-1", "sample.hdf5")
            engine.load_mzml(str(source), load_hdf5=False, output_path=managed)

        self.assertEqual(engine.outpath, str(managed))
        engine.setup_filenames.assert_called_once_with(str(managed))
        engine.data.new_file.assert_called_once_with(str(managed))
        engine.open.assert_called_once_with(str(managed))

    def test_chromatogram_folder_gets_retention_time_metadata(self):
        engine = object.__new__(ChromEngine)
        engine.chromdat = Mock()
        engine.chromdat.get_avg_scan.return_value = "spectrum"
        engine.chromdat.get_times_from_scans.return_value = (1.0, 1.4, 1.8)

        self.assertEqual(engine.get_data_from_scans((10, 12)), "spectrum")

        self.assertEqual(engine.attrs["retention_time"], 1.4)

    @patch("unidec.modules.ChromEng.metaunidec_call", return_value=0)
    def test_chrom_widths_dispatch_and_restore_results(self, call):
        for width in (2.5, 0):
            with self.subTest(width=width):
                call.reset_mock()
                engine = object.__new__(ChromEngine)
                engine.config = Mock()
                engine.config.chromsig = width
                engine.pks = Mock()
                engine.data = Mock()
                engine.check_badness = Mock(return_value=0)
                engine.update_history = Mock()

                result = engine.run_unidec()

                self.assertEqual(result, 0)
                engine.config.write_hdf5.assert_called_once_with()
                call.assert_called_once_with(engine.config)
                engine.data.import_hdf5.assert_called_once_with()
                engine.update_history.assert_called_once_with()


class TestChromEngineSelections(unittest.TestCase):
    def setUp(self):
        self.engine = ChromEngine()
        self.engine.data = Mock()
        self.engine.data.spectra = []
        self.engine.ticdat = np.column_stack((np.arange(6.), [0, 2, 5, 3, 2, 0]))
        self.engine.config.time_start = self.engine.config.time_end = None
        self.engine.config.time_window = 2
        self.engine.config.scan_window = 2
        self.engine.config.sw_time_window = 1
        self.engine.chromdat = Mock(times=np.arange(6.), scans=np.arange(6))
        self.engine.get_data_from_times = Mock(return_value=[[100, 2]])
        self.engine.get_data_from_scans = Mock(return_value=[[100, 3]])

    def test_time_and_scan_window_selections(self):
        engine = self.engine
        engine.add_regular_times()
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(0, 2), call(2, 4), call(4, 6)])
        engine.get_data_from_times.reset_mock()
        engine.add_regular_scans()
        self.assertEqual(engine.get_data_from_scans.call_args_list, [call([0, 1]), call([2, 3]), call([4, 5])])
        engine.get_data_from_scans.reset_mock()
        engine.config.time_start, engine.config.time_end = 1, 3
        engine.add_regular_times()
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(1, 3)])
        engine.add_regular_scans()
        self.assertEqual(engine.get_data_from_scans.call_args_list, [call([1, 2]), call([3, 3])])

    def test_regular_scan_windows_use_every_scan_once(self):
        engine = self.engine
        for first, last, window, expected in (
            (1, 30, 10, [[1, 10], [11, 20], [21, 30]]),
            (5, 12, 3., [[5, 7], [8, 10], [11, 12]]),  # Scan numbers above the number of scans
            (1, 3, .25, [[1, 1], [2, 2], [3, 3]]),
        ):
            with self.subTest(first=first, window=window):
                engine.chromdat.scans = np.arange(first, last + 1)
                engine.chromdat.times = np.arange(first, last + 1) / 60
                engine.config.scan_window = window
                engine.get_data_from_scans.reset_mock()
                engine.add_regular_scans()
                self.assertEqual([c.args[0] for c in engine.get_data_from_scans.call_args_list], expected)

    def test_scans_outside_the_time_limits_are_excluded(self):
        engine = self.engine
        del engine.get_data_from_times  # Use the real selection
        nearest = engine.chromdat.get_scans_from_times
        engine.config.time_start, engine.config.time_end = .6, 3.4  # Nearest scans are 1 and 3
        engine.chromdat.times = np.array([0, .55, 1.5, 2.5, 3.5, 4.5])  # Scans 1 and 4 are just outside
        engine.add_regular_scans()
        self.assertEqual(engine.get_data_from_scans.call_args_list, [call([2, 3])])
        engine.get_data_from_scans.reset_mock()
        engine.add_regular_times()  # 0.6 to 2.6, then 2.6 to 3.4 without scans
        self.assertEqual(engine.get_data_from_scans.call_args_list, [call([2, 3])])
        self.assertEqual(engine.data.add_data.call_count, 2)
        engine.config.time_start, engine.config.time_end = 1.6, 2.4
        engine.get_data_from_scans.reset_mock()
        engine.add_regular_scans()
        engine.add_regular_times()
        engine.get_data_from_scans.assert_not_called()
        nearest.assert_not_called()

        # Scans at a limit count as inside, even when their times were stored as 32-bit numbers.
        engine.chromdat.times = np.array([0, .1, .7, 1.1, 1.3, 2], dtype=np.float32)
        self.assertEqual(engine.get_scans_inside_times(.1, 1.3), [1, 4])
        self.assertEqual(engine.get_scans_inside_times(.7, 1.1), [2, 3])
        engine.chromdat.times = np.array([0, 50, 99, 100, 101, 102], dtype=np.float32)
        self.assertEqual(engine.get_scans_inside_times(98, 99.999997), [2, 2])
        engine.chromdat.times = np.array([0, .55, 1.5, 2.5, 3.5, 4.5])

        # One time, or a selection between two scans, still uses the nearest scans.
        nearest.return_value = [2, 2]
        for selection in ([1.6, 1.6], [1.6, 1.9]):
            engine.get_data_from_times(*selection)
            nearest.assert_called_with(selection)
            engine.get_data_from_scans.assert_called_with([2, 2])

    def test_regular_time_windows_keep_a_last_or_only_scan(self):
        engine = self.engine
        engine.config.time_start, engine.config.time_end = 5, 7  # Only the last scan is inside
        engine.add_regular_times()
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(5, 7)])
        engine.get_data_from_times.reset_mock()
        engine.config.time_start, engine.config.time_end = 6, 7
        engine.add_regular_times()
        engine.get_data_from_times.assert_not_called()
        engine.config.time_start = engine.config.time_end = None
        engine.ticdat = np.array([[0, 2.]])
        engine.chromdat = Mock(times=[0], scans=[1])
        engine.add_regular_times()
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(0, 2)])

    def test_sliding_window_honors_bounds_and_repairs_zero_offset(self):
        engine = self.engine
        engine.config.sw_scan_offset = 0
        engine.config.time_start, engine.config.time_end = 1, 4
        engine.add_sliding_window()
        self.assertEqual(engine.config.sw_scan_offset, 1)
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(1, 2), call(2, 3), call(3, 4)])
        engine.get_data_from_times.reset_mock()
        engine.config.sw_scan_offset = 2
        engine.config.time_start = engine.config.time_end = None
        engine.add_sliding_window()
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(0, 1), call(2, 3), call(4, 5)])

    def test_manual_and_explicit_ranges_preserve_metadata(self):
        engine = self.engine
        engine.mzdata = [[100, 2]]
        engine.scans = [2, 4, 1.25, 2.5]
        engine.attrs = {"timestart": 1.25, "timeend": 2.5}
        engine.add_manual_selection()
        engine.data.add_data.assert_called_once_with(engine.mzdata, name="1.25", attrs=engine.attrs, export=False)
        engine.add_list_times([0, 2], [1, 4])
        self.assertEqual(engine.get_data_from_times.call_args_list, [call(0, 1), call(2, 4)])
        engine.add_list_times([], [])
        self.assertEqual(engine.get_data_from_times.call_count, 2)
        self.assertEqual(engine.get_minmax_times(), (0, 5))
        engine.data.spectra = [SimpleNamespace(attrs=engine.attrs)]
        starts, ends = engine.get_times()
        np.testing.assert_array_equal(starts, [1.25])
        np.testing.assert_array_equal(ends, [2.5])
        engine.reset_vars(export=False)
        engine.data.export_hdf5.assert_not_called()
        self.assertEqual((engine.data.v1name, engine.data.v2name), ("timemid", "scanstart"))

    def test_isolation_groups_are_used_for_scan_selections(self):
        engine = self.engine
        attrs = {dia_ptcr.SETPOINT: 100, dia_ptcr.WIDTH: 5}
        spectrum = [[100, 2]]
        engine.dia_ptcr = Mock(spectra=Mock(return_value=[(spectrum, attrs)]))
        with self.assertRaisesRegex(ValueError, "isolation setpoint"):
            engine.add_regular_times()
        engine.add_regular_scans()
        engine.data.add_data.assert_called_once_with(spectrum, name="100", attrs=attrs, export=False)
        engine.reset_vars(export=False)
        self.assertEqual((engine.data.v1name, engine.data.v2name), (dia_ptcr.SETPOINT, dia_ptcr.WIDTH))
        engine.data.export_hdf5.assert_not_called()

    def test_peak_ranges_filter_bad_widths_and_obey_time_bounds(self):
        engine = self.engine
        peaks = np.array([[0, .5], [2, 1], [5, .5]])
        widths = [(1, [-.5, .5]), (2, [1, 3]), (1, [4.5, 5.5])]
        with patch("unidec.modules.ChromEng.ud.gsmooth", side_effect=lambda data, width: data), \
                patch("unidec.modules.ChromEng.ud.peakdetect_nonlinear", return_value=peaks), \
                patch("unidec.modules.ChromEng.ud.calc_FWHM", side_effect=widths * 3):
            engine.add_chrom_peaks()
            self.assertEqual(engine.get_data_from_times.call_args_list, [call(1, 3)])
            engine.config.time_start, engine.config.time_end = 2, 4
            engine.add_chrom_peaks()
            self.assertEqual(engine.get_data_from_times.call_count, 1)
            good_peaks, ranges = engine.get_chrom_peaks(window=1)
        np.testing.assert_array_equal(good_peaks, [[2, 1]])
        self.assertEqual(ranges, [[1, 3]])

    def test_empty_short_and_constant_chromatograms_add_no_peaks(self):
        engine = self.engine
        engine.config.time_start, engine.config.time_end = 1, 4
        for trace in (None, np.empty((0, 2)), np.array([[0, 2]]), np.column_stack((range(6), [1.] * 6))):
            with self.subTest(trace=trace):
                engine.ticdat = trace
                engine.add_chrom_peaks()
                self.assertEqual(engine.chrompeaks_tranges, [])
        engine.get_data_from_times.assert_not_called()

    def test_invalid_deconvolution_settings_prevent_native_dispatch(self):
        self.engine.check_badness = Mock(return_value=1)
        with patch("unidec.modules.ChromEng.metaunidec_call") as native:
            self.assertEqual(self.engine.run_unidec(), 1)
        native.assert_not_called()

    def test_failed_native_deconvolution_leaves_project_unloaded(self):
        self.engine.check_badness = Mock(return_value=0)
        with patch.object(self.engine.config, "write_hdf5"), \
                patch("unidec.modules.ChromEng.metaunidec_call", return_value=4), \
                patch.object(self.engine, "update_history") as history:
            self.assertEqual(self.engine.run_unidec(), 4)
        self.engine.data.import_hdf5.assert_not_called()
        history.assert_not_called()


class TestChromEngineProjectRecovery(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.engine = ChromEngine()
        self.importer = Mock(scans=[1], get_tic=Mock(return_value=[[0, 1]]),
                             get_bpc=Mock(return_value=[[0, 1]]))
        importer = patch("unidec.modules.ChromEng.ImporterFactory.create_importer", return_value=self.importer)
        self.addCleanup(importer.stop)
        self.create_importer = importer.start()

    def test_hdf5_reopens_raw_and_recovers_from_failed_candidate(self):
        project = self.root / "source.hdf5"
        bad_candidate = self.root / "source.raw"
        bad_candidate.touch()
        candidate = self.root / "source.d"
        candidate.mkdir()
        self.create_importer.side_effect = [ValueError("unsupported data"), self.importer]
        with patch("unidec.modules.ChromEng.chrom_file_exts", [".raw", ".d"]):
            self.assertTrue(self.engine.open_chrom(str(project)))
        self.assertEqual(self.engine.path, str(candidate))
        self.assertEqual(self.engine.outpath, str(project))
        self.assertEqual(self.create_importer.call_args_list, [call(str(bad_candidate)), call(str(candidate))])
        with self.assertRaises(FileNotFoundError):
            self.engine.open_hdf5_file(str(self.root / "missing.hdf5"))

    def test_mzml_gzip_and_existing_project_open_failure(self):
        source = self.root / "sample.MzML.gz"
        project = self.root / "sample.hdf5"
        project.touch()
        with patch.object(self.engine, "open", side_effect=OSError("unreadable project")) as load:
            self.assertFalse(self.engine.load_mzml(str(source), dia_ptcr_mode=False))
        load.assert_called_once_with(str(project))
        self.assertEqual(self.engine.outpath, str(project))

    def test_new_project_can_carry_current_settings(self):
        self.engine.config.time_window = 3.5
        source = str(self.root / "sample.raw")
        self.assertFalse(self.engine.load_mzml(source, carry_config=True, dia_ptcr_mode=False))
        self.assertEqual(self.engine.config.time_window, 3.5)
        with h5py.File(self.engine.outpath, "r") as project:
            self.assertEqual(project["config"].attrs["time_window"], 3.5)

    def test_dia_reader_closes_after_invalid_data_or_project_axis(self):
        source = str(self.root / "source.raw")
        project = self.root / ("source" + dia_ptcr.PROJECT_SUFFIX + ".hdf5")
        project.touch()
        with patch("unidec.modules.ChromEng.dia_ptcr.DIAPTCRScans", side_effect=ValueError("invalid scan")):
            with self.assertRaisesRegex(ValueError, "invalid scan"):
                self.engine.load_mzml(source, output_path=project, dia_ptcr_mode=True)
        self.importer.close.assert_called_once_with()
        self.importer.close.reset_mock()

        def open_incompatible_project(path):
            self.engine.data.len = 1
            self.engine.data.v1name = "timemid"

        reader = Mock(traces=Mock(return_value=(np.zeros((1, 2)), np.zeros((1, 2)))))
        with patch("unidec.modules.ChromEng.dia_ptcr.DIAPTCRScans", return_value=reader), \
                patch.object(self.engine, "open", side_effect=open_incompatible_project):
            with self.assertRaisesRegex(ValueError, "different axis"):
                self.engine.load_mzml(source, output_path=project, dia_ptcr_mode=True)
        self.importer.close.assert_called_once_with()
        reader.spectra.assert_not_called()


if __name__ == "__main__":
    unittest.main()
