import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
from UniDecImporter.ImporterFactory import ImporterFactory

from unidec.engine import UniDec
from unidec.modules import run_binary
from unidec.modules.IMEng import UniDec as ModuleUniDecIM
from unidec.modules.IMEng import UniDecIM

from tests._test_support import configure_synthetic_triangle, require_native, synthetic_triangle


class TestEngineModeSplit(unittest.TestCase):
    def test_native_reconstruction_uses_processed_axis_after_cropping(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = UniDecIM(ignore_args=True, silent=True)
            require_native(Path(engine.config.UniDecPath).is_file(), "Requires native UniDec")
            spectrum = synthetic_triangle()
            mz, dt = np.meshgrid(spectrum[:, 0], [8., 9., 10., 11., 12.], indexing="ij")
            intensity = spectrum[:, 1, None] * [0, .5, 1, .5, 0]
            path = Path(directory, "cropped_im.txt")
            np.savetxt(path, np.column_stack((mz.ravel(), dt.ravel(), intensity.ravel())))
            engine.open_file(path.name, directory, silent=True)
            configure_synthetic_triangle(engine)
            engine.config.__dict__.update(minmz=490, maxmz=512, twaveflag=2, tcal1=8,
                                          tcal2=1, edc=0, ccslb=60, ccsub=100, ccsbins=1,
                                          poolflag=0)
            engine.process_data(silent=True)
            processed = engine.data.data3.copy()
            engine.process_data(silent=True)
            np.testing.assert_array_equal(engine.data.data3, processed)
            self.assertEqual(engine.run_unidec(silent=True), 0)
            engine.pick_peaks()
            reconstruction = engine.convolve_peaks()
            self.assertEqual(engine.pks.masses.tolist(), [1000])
            self.assertEqual(reconstruction.shape, (1, 20))
            np.testing.assert_array_equal(engine.data.data2[:, 0], np.arange(491, 511))
            self.assertEqual(len(engine.data.rawdata), 50)
            plot = Mock()
            engine.makeplot1(plot=plot)
            np.testing.assert_array_equal(plot.plotrefreshtop.call_args.args[0], np.arange(491, 511))
            self.assertAlmostEqual(engine.center_of_mass()[0], 1000, delta=0.1)
            engine.export_params(silent=True)
            exported = np.loadtxt(engine.config.output_file("peakparam.dat"), skiprows=1, ndmin=2)
            self.assertEqual(exported[0, 0], 1000)
            archive = Path(directory, "state.zip")
            engine.save_state(str(archive))
            restored = UniDecIM(ignore_args=True, silent=True)
            self.assertTrue(restored.load_state(str(archive)))
            np.testing.assert_array_equal(restored.data.data2[:, 0], np.arange(491, 511))
            self.assertEqual(restored.convolve_peaks().shape, (1, 20))
            self.assertEqual(len(restored.data.rawdata), 50)

    def test_synthetic_im_peak_exports_mass_charge_and_area(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = UniDecIM(ignore_args=True, silent=True)
            require_native(Path(engine.config.UniDecPath).is_file(), "Requires native UniDec")
            spectrum = synthetic_triangle()
            mz, dt = np.meshgrid(spectrum[:, 0], np.arange(8, 13), indexing="ij")
            # Drift projection has total weight 2, doubling the 6 Da peak area.
            intensity = spectrum[:, 1, None] * [0, 0.5, 1, 0.5, 0]
            path = Path(directory, "synthetic_im.txt")
            np.savetxt(path, np.column_stack((mz.ravel(), dt.ravel(), intensity.ravel())))
            engine.open_file(path.name, directory, silent=True)
            configure_synthetic_triangle(engine)
            engine.config.__dict__.update(twaveflag=2, tcal1=8, tcal2=1, edc=0,
                                          ccslb=60, ccsub=100, ccsbins=1, poolflag=0)

            self.assertIsNone(engine.process_data(silent=True))
            self.assertEqual(engine.run_unidec(silent=True), 0)
            engine.pick_peaks()
            engine.export_params(silent=True)

            self.assertEqual(engine.pks.masses.tolist(), [1000])
            self.assertAlmostEqual(engine.pks.peaks[0].integral, 12, delta=0.02)
            exported = np.loadtxt(engine.config.output_file("peakparam.dat"), skiprows=1, ndmin=2)
            np.testing.assert_allclose(exported[:, [0, 2, 4, 5]], [[1000, 2, 2, 12]], atol=0.02, rtol=0)

    def test_ms_engine_remains_in_ms_mode_after_reset(self):
        engine = UniDec(ignore_args=True)
        self.assertEqual(engine.config.imflag, 0)
        engine.config.imflag = 1
        engine.reset_config()
        self.assertEqual(engine.config.imflag, 0)

    def test_im_engine_remains_in_im_mode_after_reset(self):
        engine = UniDecIM(ignore_args=True)
        self.assertEqual(engine.config.imflag, 1)
        engine.config.imflag = 0
        engine.reset_config()
        self.assertEqual(engine.config.imflag, 1)

    def test_im_engine_reuses_common_unidec_workflow(self):
        self.assertTrue(issubclass(UniDecIM, UniDec))
        self.assertIs(ModuleUniDecIM, UniDecIM)
        self.assertIs(UniDecIM.run_unidec, UniDec.run_unidec)
        self.assertIs(UniDecIM.pick_peaks, UniDec.pick_peaks)


class TestIMEngineIO(unittest.TestCase):
    def test_processing_projects_and_restarts_from_raw_triplets(self):
        self.engine.data.rawdata3 = self.triplets.copy()
        self.engine.data.rawdata = np.array([[100., 3.], [101., 7.]])
        self.engine.data.data2 = self.engine.data.rawdata.copy()
        self.config.minmz, self.config.maxmz = 100, 101
        self.config.mindt, self.config.maxdt = 1, 2
        mz, dt = np.meshgrid([100.5], [1., 2.], indexing="ij")
        with patch.object(self.engine, "check_badness", return_value=0), patch(
            "unidec.modules.IMEng.IM_func.process_data_2d",
            return_value=(mz, dt, np.array([[0.25, 1.]])),
        ) as process:
            for _ in range(2):
                self.engine.process_data(silent=True)
                np.testing.assert_array_equal(self.engine.data.data2, [[100.5, 1.25]])
                for actual, expected in zip(process.call_args.args[:3], self.triplets.T):
                    np.testing.assert_array_equal(actual, expected)
        np.testing.assert_array_equal(self.engine.data.rawdata3, self.triplets)
        np.testing.assert_array_equal(self.engine.data.rawdata, [[100, 3], [101, 7]])

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.engine = UniDecIM(ignore_args=True, silent=True)
        self.config = self.engine.config
        self.config.outfname = str(self.root / "im")
        self.config.default_file_names()
        self.triplets = np.array([[100., 1., 1.], [100., 2., 2.], [101., 1., 3.], [101., 2., 4.]])

    def _write_cache(self, **overrides):
        cache = self.root / "rawdata.npz"
        values = dict(data=self.triplets, unidec_rawdata_version=1, mode="imms", original_file="sample.raw")
        values.update(overrides)
        np.savez(cache, **values)
        return cache

    def test_managed_cache_does_not_load_unsupported_or_invalid_arrays(self):
        data = self.engine.data
        for fields in ({"unidec_rawdata_version": 2}, {"mode": "ms"}, {"data": np.zeros(4)},
                       {"data": self.triplets[:, :2]}, {"data": self.triplets * np.nan}):
            with self.subTest(fields=fields):
                self.assertIsNone(self.engine._load_managed_raw_cache(self._write_cache(**fields)))
                self.assertEqual(data.rawdata.size, 0)
                self.assertEqual(data.rawdata3.size, 0)
        cache = self.root / "rawdata.npz"
        cache.write_bytes(b"invalid cache")
        self.assertIsNone(self.engine._load_managed_raw_cache(cache))

    def test_open_reuses_valid_im_cache_without_using_a_vendor_reader(self):
        sparse = np.delete(self.triplets, 1, axis=0)
        cache = self._write_cache(data=sparse)
        with patch.object(ImporterFactory, "create_importer") as importer:
            projection = self.engine.open_file(str(cache), silent=True)

        importer.assert_not_called()
        self.assertEqual(Path(self.config.udir), self.root)
        self.assertEqual(self.config.original_file, "sample.raw")
        self.assertEqual(self.config.procflag, 0)
        np.testing.assert_array_equal(projection, [[100, 1], [101, 7]])
        np.testing.assert_array_equal(self.engine.data.rawdata3, [[100, 1, 1], [100, 2, 0],
                                                                  [101, 1, 3], [101, 2, 4]])

    def test_open_routes_wrong_cache_mode_to_importer_and_writes_im_triplets(self):
        cache = self._write_cache(mode="ms")
        importer = Mock(polarity="Positive")
        importer.get_imms_avg_scan.return_value = self.triplets.copy()

        with patch.object(ImporterFactory, "create_importer", return_value=importer) as factory:
            projection = self.engine.open_file(str(cache), time_range=(1, 2), silent=True)

        factory.assert_called_once_with(str(cache))
        importer.get_imms_avg_scan.assert_called_once_with(mzbins=self.config.mzbins, time_range=(1, 2))
        importer.close.assert_called_once_with()
        np.testing.assert_array_equal(projection, [[100, 3], [101, 7]])
        with np.load(self.config.output_file("rawdata.npz"), allow_pickle=False) as output:
            self.assertEqual(str(output["mode"]), "imms")
            np.testing.assert_array_equal(output["data"], self.triplets)

    def test_raw_process_requires_converter_output_and_reuses_it(self):
        source = self.root / "sample.RAW"
        source.mkdir()
        self.config.system = "Windows"
        destination = source / "sample_imraw.txt"
        with patch.object(run_binary, "exe_call", return_value=0) as converter:
            self.assertEqual(self.engine.raw_process(str(source), inflag=True, binsize=2), (None, None))
            args = converter.call_args.args[0]
            self.assertEqual(args[args.index("-i") + 1], str(destination))
            self.assertEqual(args[args.index("--im_bin") + 1], 2)

        def write_result(args):
            np.savetxt(args[args.index("-i") + 1], self.triplets)
            return 0

        with patch.object(run_binary, "exe_call", side_effect=write_result) as converter:
            expected = (destination.name, str(source))
            self.assertEqual(self.engine.raw_process(str(source), inflag=True, binsize=2), expected)
            self.assertEqual(self.engine.raw_process(str(source), inflag=True, binsize=2), expected)
            converter.assert_called_once()
        np.testing.assert_array_equal(np.loadtxt(destination), self.triplets)

    def test_raw_process_rejects_archives_and_non_windows_raw_but_passes_through_agilent(self):
        with patch.object(run_binary, "exe_call") as converter:
            for name, system, expected in (
                ("sample.zip", "Windows", (None, None)),
                ("sample.D", "Windows", ("sample.D", str(self.root))),
                ("sample.raw", "Linux", (None, None)),
                ("sample.txt", "Windows", (None, None)),
            ):
                with self.subTest(name=name, system=system):
                    self.config.system = system
                    self.assertEqual(self.engine.raw_process(str(self.root / name)), expected)
            converter.assert_not_called()

    def test_processing_fills_missing_limits_before_rejecting_bad_configuration(self):
        data = self.engine.data
        data.rawdata3 = self.triplets.copy()
        data.rawdata = np.array([[100., 3.], [101., 7.]])
        self.config.minmz = self.config.maxmz = None
        self.config.mindt, self.config.maxdt = None, "unset"
        self.config.startz, self.config.endz = 10, 5
        self.assertEqual(self.engine.process_data(), 1)
        self.assertEqual((self.config.minmz, self.config.maxmz, self.config.mindt, self.config.maxdt), (100, 101, 1, 2))
        self.assertEqual(self.config.procflag, 0)
        self.assertFalse(Path(self.config.infname).exists())

    def test_processing_writes_normalized_im_grid_in_native_row_order(self):
        self.config.minmz, self.config.maxmz = 99, 102
        self.config.mindt, self.config.maxdt = 0, 3
        self.config.pusher = 0
        self.config.mzbins = 0
        self.config.smooth = self.config.smoothdt = 0
        self.config.subbuff = self.config.subbufdt = 0
        self.config.detectoreffva = 0
        self.engine.data.rawdata3 = self.triplets.copy()
        self.engine.data.rawdata = np.array([[100., 3.], [101., 7.]])

        with patch.object(self.engine, "check_badness", return_value=0):
            self.assertIsNone(self.engine.process_data())

        expected = [[100, 1, 0.25], [100, 2, 0.5], [101, 1, 0.75], [101, 2, 1]]
        np.testing.assert_array_equal(self.engine.data.data3, expected)
        np.testing.assert_array_equal(np.fromfile(self.config.infname, dtype=np.float32).reshape(-1, 3), expected)
        self.assertEqual(self.config.procflag, 1)

    def _write_native_outputs(self):
        config = self.config
        np.savetxt(config.massdatfile, [[200, 3], [201, 7]])
        np.savetxt(config.output_file("ccs.txt"), [[50, 4], [51, 6]])
        Path(config.errorfile).write_text("error 0.25\n", encoding="utf-8")
        outputs = {config.massgridfile: [1, 2, 3, 4], config.fitdatfile: [2, 4, 6, 8],
                   config.output_file("baseline.bin"): [0.1, 0.2, 0.3, 0.4],
                   config.output_file("massccs.bin"): [1, 2, 3, 4], config.output_file("ccsz.bin"): [4, 3, 2, 1],
                   config.output_file("mzgrid.bin"): [1, 2, 3, 4, 5, -1, 7, 8]}
        for path, values in outputs.items():
            np.array(values, dtype=config.dtype).tofile(path)

    def test_native_success_imports_mass_ccs_fit_and_charge_grids(self):
        self.config.startz, self.config.endz = 2, 3
        self.config.procflag = 1
        self.config.aggressiveflag = 2
        self.engine.data.data3 = self.triplets.copy()

        def native_success(*args, **kwargs):
            self._write_native_outputs()
            return 0

        with patch.object(self.engine, "check_badness", return_value=0), \
                patch.object(run_binary, "unidec_call", side_effect=native_success) as native:
            self.assertEqual(self.engine.run_unidec(silent=True), 0)

        native.assert_called_once_with(self.config, silent=True)
        data = self.engine.data
        np.testing.assert_array_equal(data.massdat, [[200, 3], [201, 7]])
        np.testing.assert_array_equal(data.ccsdata, [[50, 4], [51, 6]])
        np.testing.assert_array_equal(data.massccs, [[1, 2], [3, 4]])
        np.testing.assert_array_equal(data.ccsz, [[4, 3], [2, 1]])
        np.testing.assert_array_equal(data.fitdat2d, [[100, 1, 2], [100, 2, 4], [101, 1, 6], [101, 2, 8]])
        np.testing.assert_array_equal(data.fitdat, [6, 14])
        np.testing.assert_array_equal(data.mzgrid, [[100, 2, 4], [100, 3, 6], [101, 2, 12], [101, 3, 8]])
        np.testing.assert_allclose(data.baseline, [0.1, 0.2, 0.3, 0.4])
        self.assertEqual(self.config.error, 0.25)

    def test_efficiency_import_accepts_one_mass_row_without_large_outputs(self):
        np.savetxt(self.config.massdatfile, [[200, 3]])
        np.savetxt(self.config.output_file("ccs.txt"), [[50, 4]])
        Path(self.config.errorfile).write_text("error 0.25\n", encoding="utf-8")

        self.engine.unidec_imports(efficiency=True)

        np.testing.assert_array_equal(self.engine.data.massdat, [[200, 3]])
        np.testing.assert_array_equal(self.engine.data.ccsdata, [[50, 4]])
        self.assertEqual(self.config.massdatnormtop, 3)
        self.assertEqual(self.engine.data.fitdat.size, 0)

    def test_complete_import_projects_binary_and_legacy_text_triplets(self):
        self._write_native_outputs()
        Path(self.config.massgridfile).unlink()
        Path(self.config.output_file("baseline.bin")).unlink()
        self.config.startz, self.config.endz = 2, 3
        for binary, aggressive in ((True, 1), (False, 0)):
            with self.subTest(binary=binary, aggressive=aggressive):
                self.config.aggressiveflag = aggressive
                if binary:
                    self.triplets.astype(np.float32).tofile(self.config.infname)
                else:
                    np.savetxt(self.config.infname, self.triplets)
                self.engine.unidec_imports(everything=True)
                np.testing.assert_array_equal(self.engine.data.data3, self.triplets)
                np.testing.assert_array_equal(self.engine.data.data2, [[100, 3], [101, 7]])
                np.testing.assert_array_equal(self.engine.data.fitdat, [6, 14])
                self.assertEqual(self.engine.data.massgrid.size, 0)
                self.assertEqual(self.engine.data.baseline.size, 0)

    def test_peak_convolution_uses_projected_data(self):
        self.engine.data.data2 = np.array([[100., 3.], [101., 7.]])
        self.config.mzsig = 0
        self.engine.pks.add_peaks([[200, 7]])
        self.engine.pks.peaks[0].mztab = np.array([[100, 3, 0], [101, 7, 1]])
        np.testing.assert_array_equal(self.engine.convolve_peaks(), [[3, 7]])
        np.testing.assert_array_equal(self.engine.pks.composite, [3, 7])

    def test_legacy_state_restores_data_results_and_requests_peak_picking(self):
        source = self.root / "legacy_scan.txt"
        np.savetxt(source, self.triplets)
        self.engine.open_file(str(source), simple_output=False, silent=True)
        self.config.startz, self.config.endz = 2, 3
        self.engine.export_config()
        processed = self.triplets.copy()
        processed[:, 2] /= 4
        processed.astype(np.float32).tofile(self.config.infname)
        self._write_native_outputs()
        np.savetxt(self.config.peaksfile, [[200, 3]])
        archive = self.root / "legacy.zip"
        self.engine.save_state(str(archive))

        restored = UniDecIM(ignore_args=True, silent=True)
        with patch.object(restored, "pick_peaks") as pick:
            self.assertTrue(restored.load_state(str(archive)))
        pick.assert_called_once_with()
        self.assertEqual(restored.config.procflag, 1)
        np.testing.assert_array_equal(restored.data.rawdata3, self.triplets)
        np.testing.assert_array_equal(restored.data.data3, processed)
        np.testing.assert_array_equal(restored.data.data2, [[100, 0.75], [101, 1.75]])
        np.testing.assert_array_equal(restored.data.massdat, [[200, 3], [201, 7]])

    def test_short_state_distinguishes_raw_only_from_invalid_processed_data(self):
        cache = self._write_cache()
        archive = self.root / "state.zip"
        with zipfile.ZipFile(archive, "w") as state:
            state.write(cache, cache.name)
        self.assertTrue(self.engine.load_state(str(archive)))
        self.assertEqual(self.config.procflag, 0)
        np.testing.assert_array_equal(self.engine.data.data2, [[100, 3], [101, 7]])

        with zipfile.ZipFile(archive, "a") as state:
            state.writestr("input.dat", np.array([1, 2], dtype=np.float32).tobytes())
        self.assertFalse(self.engine.load_state(str(archive)))
        self.assertEqual(self.config.procflag, 0)

    def test_state_without_im_data_is_rejected_before_opening_a_spectrum(self):
        archive = self.root / "bad.zip"
        cache = self._write_cache(mode="ms")
        with patch.object(self.engine, "open_file") as open_file:
            for member in (None, cache):
                with self.subTest(member=member), zipfile.ZipFile(archive, "w") as state:
                    if member is not None:
                        state.write(member, member.name)
                self.assertFalse(self.engine.load_state(str(archive)))
            open_file.assert_not_called()

    def test_im_plot_dispatches_data_and_fit_and_tolerates_unavailable_panels(self):
        self.engine.data.data3 = self.triplets
        self.engine.data.fitdat2d = self.triplets.copy()
        data_plot, fit_plot = Mock(), Mock()
        with patch("unidec.modules.IMEng.plot2d.Plot2dBase", side_effect=[data_plot, fit_plot]) as factory:
            self.engine.makeplot1im()
        self.assertEqual(factory.call_count, 2)
        data_plot.contourplot.assert_called_once_with(
            self.triplets, self.config, xlab="m/z (Th)", ylab="Arrival Time (ms)", title="IM-MS Data",
        )
        fit_plot.contourplot.assert_not_called()

        data_plot.contourplot.side_effect = ValueError("missing data")
        self.engine.makeplot1im(data_plot, fit_plot, imfit=True)
        fit_plot.contourplot.assert_called_once_with(
            self.engine.data.fitdat2d, self.config, xlab="m/z (Th)", ylab="Arrival Time (ms)", title="IM-MS Fit",
        )
        fit_plot.contourplot.side_effect = ValueError("missing fit")
        self.engine.makeplot1im(data_plot, fit_plot, imfit=True)
        self.assertEqual(fit_plot.contourplot.call_count, 2)

    def test_native_failure_skips_import_of_files_left_by_a_prior_run(self):
        self._write_native_outputs()
        self.config.procflag = 1
        self.engine.data.data3 = self.triplets.copy()
        with patch.object(self.engine, "check_badness", return_value=0), \
                patch.object(run_binary, "unidec_call", return_value=7):
            self.assertEqual(self.engine.run_unidec(silent=True), 7)

        self.assertEqual(self.engine.data.massdat.size, 0)
        self.assertEqual(self.engine.data.ccsdata.size, 0)
        self.assertEqual(self.engine.data.fitdat.size, 0)
        self.assertTrue(np.isnan(self.config.error))
        np.testing.assert_array_equal(self.engine.data.data3, self.triplets)
