from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from unidec.metaunidec import mudeng
from unidec.metaunidec.mudeng import MetaUniDec
from unidec.metaunidec.mudstruct import Spectrum


def _new_project(directory):
    engine = MetaUniDec()
    path = str(Path(directory, "collection.hdf5"))
    engine.setup_filenames(path)
    engine.data.new_file(path)
    return engine


class TestMetaUniDecPeakOperations(unittest.TestCase):
    def test_peak_heights_preserve_each_spectrums_charge_and_observed_intensity(self):
        engine = MetaUniDec()
        engine.config.adductmass = 1
        engine.pks.add_peaks([[100, 10]])
        for multiplier in (1, 2):
            spectrum = SimpleNamespace(data2=np.column_stack(([50, 51, 101, 102],
                                                              np.array([10, 20, 30, 40]) * multiplier)),
                                       ztab=np.array([1, 2]), mzgrid=np.arange(8) * multiplier)
            engine.data.spectra.append(spectrum)
        with patch.object(engine, "sum_masses") as sum_masses:
            engine.peaks_heights()
        sum_masses.assert_called_once_with()
        peak = engine.pks.peaks[0]
        np.testing.assert_array_equal(peak.mztab[:, :, 0], [[101, 51], [101, 51]])
        np.testing.assert_array_equal(peak.mztab[:, :, 1], [[4, 3], [8, 6]])
        np.testing.assert_array_equal(peak.mztab2[:, :, 1], [[30, 20], [60, 40]])

    def test_scan_peak_picking_records_native_results_and_exports_extracts(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.config.massbins = 1
            engine.config.exnorm = 0
            engine.config.peaknorm = 0
            engine.data.var1 = np.array([1, 3])
            engine.data.exgrid = np.ones((1, 2))
            engine.data.massdat = np.array([[98, 0], [99, 1], [100, 6], [101, 1], [102, 0]])
            for height in (2, 4):
                spectrum = Spectrum("ms_dataset", str(height), engine)
                spectrum.peaks = np.array([[100., height, .8]])
                spectrum.massdat = engine.data.massdat
                spectrum.pks.add_peaks(spectrum.peaks, scores_included=True)
                engine.data.spectra.append(spectrum)
            with patch.object(mudeng, "metaunidec_call", return_value=0) as native, \
                    patch.object(engine.data, "import_hdf5") as reload, patch.object(engine, "sum_masses"):
                engine.pick_scanpeaks()
            native.assert_called_once_with(engine.config, "-scanpeaks")
            reload.assert_called_once_with()
            self.assertEqual(engine.out, 0)
            np.testing.assert_array_equal(engine.pks.peaks[0].extracts, [2, 4])
            np.testing.assert_array_equal(np.loadtxt(engine.config.output_file("extracts.txt")),
                                          [[0, 1, 3], [100, 2, 4]])

    def test_picking_scan_peaks_again_gives_the_same_extracts(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.config.massbins, engine.config.exnorm, engine.config.peaknorm = 1, 0, 0
            for value in (1, 3):
                engine.data.add_data(np.array([[100., 1.], [101., 2.]]))
                engine.data.spectra[-1].var1 = value
            engine.data.export_hdf5()

            def native(*args, **kwargs):
                with h5py.File(engine.config.hdf_file, "a") as hdf:
                    for i, peaks in enumerate(([[100., 4., .8], [150., 2., .7]], [[100., 5., .8], [150., 2., .7]])):
                        group = hdf[f"ms_dataset/{i}"]
                        if "peaks" in group:
                            del group["peaks"]
                        group["peaks"] = peaks
                return 0

            engine.data.massdat = np.array([[99., 0.], [100., 9.], [101., 0.], [150., 4.], [151., 0.]])
            for attempt in range(3):
                with self.subTest(attempt=attempt), patch.object(mudeng, "metaunidec_call", side_effect=native), \
                        patch.object(engine, "sum_masses"), patch("unidec.metaunidec.mudeng.ud.peaks_error_FWHM"), \
                        patch.object(engine, "peaks_error_replicates"), patch.object(engine, "export_params"):
                    engine.pick_scanpeaks()
                    np.testing.assert_allclose([p.extracts for p in engine.pks.peaks], [[4, 5], [2, 2]])

    def test_eic_integration_writes_apex_and_weighted_position(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.data.var1 = np.array([0, 1, 2, 3, 4])
            engine.peaks_eic_integrate()
            output = Path(engine.config.output_file("peaks_apexes.txt"))
            self.assertFalse(output.exists())
            engine.pks.add_peaks([[100, 4, .7]], scores_included=True)
            engine.pks.peaks[0].extracts = np.array([0, 2, 4, 2, 0])
            engine.peaks_eic_integrate()
            np.testing.assert_allclose(np.loadtxt(output, skiprows=1), [100, 4, .7, 8, 2, 2])

    def test_image_rows_preserve_pixel_order_and_peak_selection(self):
        engine = MetaUniDec()
        engine.pks.add_peaks([[100, 10], [200, 20]])
        engine.pks.peaks[1].extracts = np.array([5, 6, 7])
        engine.data.var1 = [1, 2, 1]
        engine.data.var2 = [2, 1, 1]
        np.testing.assert_array_equal(engine.generate_image(peak_index=1), [[1, 2, 5], [2, 1, 6], [1, 1, 7]])


class TestMetaUniDecExtractFits(unittest.TestCase):
    def test_unsupported_fit_writes_no_parameters(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.data.var1 = np.array([1, 2])
            engine.data.exgrid = np.array([[2, 4]])
            engine.fit_data(fit="unsupported")
            self.assertEqual(engine.data.fits, [])
            self.assertEqual(engine.data.fitgrid, [])
            self.assertEqual(Path(engine.config.output_file("fits.txt")).read_text(), "")

    def test_linear_fit_persists_parameters_and_traces_in_hdf5_and_text(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.data.var1 = np.array([1, 2, 3, 4])
            engine.data.exgrid = np.array([[5, 7, 9, 11], [7, 6, 5, 4]])
            expected_fits = [[2, 3], [-1, 8]]
            expected_traces = [[5, 7, 9, 11], [7, 6, 5, 4]]
            with h5py.File(engine.data.filename, "a") as hdf:
                hdf.create_group("peaks")["peakdata"] = [[100, 5], [200, 7]]

            engine.fit_data(fit="lin")

            np.testing.assert_allclose(engine.data.fits, expected_fits)
            np.testing.assert_allclose(engine.data.fitgrid, expected_traces)
            with h5py.File(engine.data.filename, "r") as hdf:
                np.testing.assert_allclose(hdf["peaks/fits"], expected_fits)
                np.testing.assert_allclose(hdf["peaks/fit_extracts"], expected_traces)
                np.testing.assert_array_equal(hdf["peaks/peakdata"], [[100, 5], [200, 7]])
            np.testing.assert_allclose(np.loadtxt(engine.config.output_file("fits.txt")), expected_fits)
            np.testing.assert_allclose(np.loadtxt(engine.config.output_file("fitgrid.txt")), expected_traces)
            np.testing.assert_array_equal(np.loadtxt(engine.config.output_file("exgrid.txt")),
                                          [[1, 2, 3, 4], *expected_traces])

    def test_nonlinear_modes_dispatch_with_scan_positions_and_peak_intensities(self):
        for mode, solver, params in (("exp", "exp_fit", [0.5, 10]), ("sig", "sig_fit", [2, 1, 6, 0])):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                engine = _new_project(directory)
                engine.data.var1 = np.array([1, 2, 3, 4])
                engine.data.exgrid = np.array([[3, 5, 6, 6]])
                fitted_trace = [3, 4, 5, 6]

                with patch(f"unidec.metaunidec.mudeng.ud.{solver}", return_value=(params, fitted_trace)) as fit:
                    engine.fit_data(fit=mode)

                fit.assert_called_once()
                positions, intensities = fit.call_args.args
                np.testing.assert_array_equal(positions, [1, 2, 3, 4])
                np.testing.assert_array_equal(intensities, [3, 5, 6, 6])
                np.testing.assert_array_equal(engine.data.fits, [params])
                np.testing.assert_array_equal(engine.data.fitgrid, [fitted_trace])


class TestMetaUniDecReplicateUncertainty(unittest.TestCase):
    def test_weights_each_replicates_strongest_in_window_mass_and_skips_missing_matches(self):
        engine = MetaUniDec()
        engine.config.peakwindow = 3
        engine.pks.add_peaks([[100, 10]])
        replicates = []
        for index, points in enumerate(([[90, 90], [98, 1], [99, 0.5]],
                                        [[101, 1], [102, 3], [110, 100]],
                                        [[90, 50], [110, 60]])):
            spectrum = Spectrum("ms_dataset", str(index), engine)
            spectrum.massdat = np.array(points)
            replicates.append(spectrum)

        engine.peaks_error_replicates(engine.pks, replicates, engine.config)

        # Masses 98 and 102 with weights 1 and 3 have mean 101 and variance 3.
        self.assertAlmostEqual(engine.pks.peaks[0].errorreplicate, np.sqrt(3))

    def test_all_replicates_missing_a_peak_leave_its_default_error_finite(self):
        engine = MetaUniDec()
        engine.config.peakwindow = 3
        engine.pks.add_peaks([[100, 10]])
        outside_window = Spectrum("ms_dataset", "0", engine)
        outside_window.massdat = np.array([[90, 50], [110, 60]])
        empty = Spectrum("ms_dataset", "1", engine)
        empty.massdat = np.empty((0, 2))

        engine.peaks_error_replicates(engine.pks, [outside_window, empty], engine.config)

        self.assertEqual(engine.pks.peaks[0].errorreplicate, 0)


class TestMetaUniDecThreeColumnExports(unittest.TestCase):
    def test_exports_mass_grid_and_peak_extracts_in_scan_order(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.data.var1 = np.array([20, 10])
            engine.data.massgrid = np.array([[[100, 2], [110, 0], [120, 3]],
                                             [[100, 4], [110, -1], [120, 5]]])
            engine.pks.add_peaks([[105, 4], [115, 5]])
            engine.pks.peaks[0].extracts = np.array([0, 4])
            engine.pks.peaks[1].extracts = np.array([3, 5])

            engine.export_3column()

            for filename, expected in (
                ("2D_decon_3col.txt", [[20, 100, 2], [20, 120, 3], [10, 100, 4], [10, 120, 5]]),
                ("extracts_3col_peaks.txt", [[20, 105, 0], [10, 105, 4], [20, 115, 3], [10, 115, 5]]),
            ):
                with self.subTest(filename=filename):
                    path = Path(engine.config.output_file(filename))
                    with path.open(encoding="utf-8") as stream:
                        self.assertEqual(stream.readline().rstrip("\n"), "Var1\tMass\tIntensity")
                        np.testing.assert_array_equal(np.loadtxt(stream, delimiter="\t"), expected)

    def test_builds_missing_mass_grid_and_skips_extract_file_when_there_are_no_peaks(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = _new_project(directory)
            engine.data.var1 = np.array([15])

            def build_mass_grid(refresh):
                engine.data.massgrid = np.array([[[100, 3], [110, 1]]])

            with patch.object(engine, "sum_masses", side_effect=build_mass_grid) as sum_masses:
                engine.export_3column()

            sum_masses.assert_called_once_with(refresh=True)
            path = engine.config.output_file("2D_decon_3col.txt")
            np.testing.assert_array_equal(np.loadtxt(path, delimiter="\t", skiprows=1), [[15, 100, 3], [15, 110, 1]])
            self.assertFalse(Path(engine.config.output_file("extracts_3col_peaks.txt")).exists())


class TestMetaUniDecPeakQuantitation(unittest.TestCase):
    def setUp(self):
        self.engine = MetaUniDec()
        self.engine.config.massbins = 1.0
        self.engine.config.peaknorm = 0
        self.engine.config.exnorm = 0
        for index, peaks in enumerate((
            [[100.0, 4.0, 0.9], [110.0, 2.0, 0.5]],
            [[100.2, 6.0, 0.9], [112.0, 3.0, 0.8]],
            [],
        )):
            spectrum = Spectrum("ms_dataset", str(index), self.engine)
            spectrum.peaks = np.array(peaks, dtype=float).reshape(-1, 3)
            spectrum.pks.add_peaks(spectrum.peaks, scores_included=True)
            self.engine.data.spectra.append(spectrum)

    def _set_collection_peaks(self):
        combined = self.engine.combine_scanpeaks()
        self.engine.pks.add_peaks(combined, scores_included=True)

    def _assert_extractions(self, expected):
        np.testing.assert_allclose(self.engine.data.exgrid, expected)
        np.testing.assert_allclose([peak.extracts for peak in self.engine.pks.peaks], expected)

    def test_merge_close_peaks_and_keep_peaks_at_window_boundary_distinct(self):
        for mode, expected_heights in (
            (0, [10, 2, 3]),
            (1, [1, 0.2, 0.3]),
            (2, [10 / 15, 2 / 15, 3 / 15]),
        ):
            with self.subTest(peaknorm=mode):
                self.engine.config.peaknorm = mode
                combined = self.engine.combine_scanpeaks()

                np.testing.assert_allclose(combined[:, 0], [100.1, 110, 112])
                np.testing.assert_allclose(combined[:, 1], expected_heights)
                np.testing.assert_allclose(combined[:, 2], [0.9, 0.5, 0.8])
                self.assertEqual(
                    [[peak.index for peak in spectrum.pks.peaks] for spectrum in self.engine.data.spectra],
                    [[0, 1], [0, 2], []],
                )

    def test_merge_uses_original_height_for_mass_and_score_in_either_order(self):
        self.engine.config.massbins = 10
        for first, second in (([1000, 5, 0.4], [1010, 5, 0.8]), ([1010, 5, 0.8], [1000, 5, 0.4])):
            with self.subTest(first=first):
                for spectrum, peak in zip(self.engine.data.spectra, (first, second)):
                    spectrum.peaks = np.array([peak])
                    spectrum.pks = type(spectrum.pks)()
                    spectrum.pks.add_peaks(spectrum.peaks, scores_included=True)
                np.testing.assert_allclose(self.engine.combine_scanpeaks(), [[1005, 10, 0.6]])

    def test_scan_extractions_normalize_by_spectrum_or_peak(self):
        self._set_collection_peaks()
        # Include a peak with no assigned intensity to exercise a zero row.
        self.engine.pks.add_peaks([[130, 1, 0.7]], scores_included=True)
        self.engine.data.exgrid = np.zeros((4, 3))
        for mode, expected in (
            (0, [[4, 6, 0], [2, 0, 0], [0, 3, 0], [0, 0, 0]]),
            (1, [[1, 1, 0], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0]]),
            (2, [[2 / 3, 2 / 3, 0], [1 / 3, 0, 0], [0, 1 / 3, 0], [0, 0, 0]]),
            (3, [[2 / 3, 1, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]]),
            (4, [[0.4, 0.6, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]]),
        ):
            with self.subTest(exnorm=mode):
                self.engine.config.exnorm = mode
                self.engine.scanpeaks_extracts()
                self._assert_extractions(expected)

    def test_empty_extraction_grid_requests_native_scan_peaks(self):
        self._set_collection_peaks()
        with (
            patch.object(self.engine, "sum_masses") as sum_masses,
            patch("unidec.metaunidec.mudeng.metaunidec_call", return_value=0) as native_call,
            patch.object(self.engine.data, "import_hdf5") as reload_data,
        ):
            self.engine.scanpeaks_extracts()

        sum_masses.assert_called_once_with()
        native_call.assert_called_once_with(self.engine.config, "-scanpeaks")
        reload_data.assert_called_once_with()
        self._assert_extractions([[4, 6, 0], [2, 0, 0], [0, 3, 0]])

    def test_score_filter_keeps_matching_rows_and_renormalizes(self):
        self._set_collection_peaks()
        self.engine.data.exgrid = np.zeros((3, 3))
        self.engine.scanpeaks_extracts()
        self.engine.config.exnorm = 2

        with (
            patch("unidec.metaunidec.mudeng.ud.peaks_error_FWHM"),
            patch.object(self.engine, "peaks_error_replicates"),
            patch.object(self.engine, "export_params"),
        ):
            self.engine.filter_peaks(minscore=0.5)

        np.testing.assert_allclose(self.engine.pks.masses, [100.1, 112])
        np.testing.assert_allclose(self.engine.pks.heights, [10, 3])
        np.testing.assert_allclose([peak.dscore for peak in self.engine.pks.peaks], [0.9, 0.8])
        self._assert_extractions([[1, 2 / 3, 0], [0, 1 / 3, 0]])

    def test_score_filter_clears_peaks_when_none_exceeds_cutoff(self):
        self._set_collection_peaks()
        with patch.object(self.engine, "export_params") as export_params:
            self.engine.filter_peaks(minscore=1.0)

        self.assertEqual(self.engine.pks.plen, 0)
        export_params.assert_not_called()
