from contextlib import redirect_stdout
from io import StringIO
from types import SimpleNamespace
import unittest

import numpy as np

from unidec import tools
from unidec.modules.peakstructure import Peaks
from unidec.modules.unidecstructure import UniDecConfig


class TestNearest(unittest.TestCase):
    def test_upper_interval_chooses_closest_point(self):
        array = np.array([0.0, 1.0, 2.0])

        self.assertEqual(tools.nearest(array, 1.1), 1)
        self.assertEqual(tools.nearest(array, 1.9), 2)
        self.assertEqual(tools.nearest(array, 2.1), 2)


class TestPeakDetection(unittest.TestCase):
    def test_nonlinear_window_uses_axis_distance_and_keeps_first_of_tied_points(self):
        data = np.array([
            [10, 3], [10.1, 7], [10.25, 7], [12, 6], [12.1, 2], [20, 10], [23, 5],
        ])
        config = SimpleNamespace(peakwindow=0.3, peakthresh=0.5)

        result = tools.peakdetect_nonlinear(data, config=config)

        np.testing.assert_array_equal(result, [[10.1, 7], [12, 6], [20, 10]])

    def test_isolated_peaks_and_edges(self):
        data = np.array([[0.0, 3.0], [1.0, 0.0], [2.0, 2.0], [3.0, 0.0], [4.0, 4.0]])
        expected = np.array([[0.0, 3.0], [2.0, 2.0], [4.0, 4.0]])
        np.testing.assert_array_equal(tools.peakdetect(data, window=1, norm=False), expected)

    def test_equal_height_neighbors_select_first(self):
        data = np.array([[0.0, 0.0], [1.0, 2.0], [2.0, 2.0], [3.0, 0.0]])
        np.testing.assert_array_equal(tools.peakdetect(data, window=1, norm=False), [[1.0, 2.0]])

    def test_threshold_is_strict(self):
        data = np.array([[0.0, 0.0], [1.0, 2.0], [2.0, 0.0], [3.0, 4.0], [4.0, 0.0]])
        np.testing.assert_array_equal(
            tools.peakdetect(data, window=1, threshold=0.5, norm=True),
            [[3.0, 4.0]],
        )

    def test_window_suppresses_smaller_neighbor(self):
        data = np.array([[0.0, 0.0], [1.0, 3.0], [2.0, 0.0], [3.0, 4.0], [4.0, 0.0]])
        np.testing.assert_array_equal(tools.peakdetect(data, window=1, norm=False), [[1.0, 3.0], [3.0, 4.0]])
        np.testing.assert_array_equal(tools.peakdetect(data, window=2, norm=False), [[3.0, 4.0]])

    def test_empty_input(self):
        self.assertEqual(tools.peakdetect(np.empty((0, 2))).shape, (0,))

    def test_singleton_and_all_zero_inputs(self):
        np.testing.assert_array_equal(tools.peakdetect(np.array([[10.0, 2.0]])), [[10.0, 2.0]])
        self.assertEqual(tools.peakdetect(np.array([[10.0, 0.0], [11.0, 0.0]])).shape, (0,))


class TestGridAndPeakMerging(unittest.TestCase):
    def test_merge_spectrum_interpolates_on_reference_axis_and_zero_fills(self):
        reference = np.column_stack(([-1, 0, 1, 2, 3], [99] * 5))
        source = np.array([[0, 2], [2, 6]])
        np.testing.assert_array_equal(
            tools.mergedata(reference, source), [[-1, 0], [0, 2], [1, 4], [2, 6], [3, 0]]
        )

    def test_merge_2d_linear_grid_returns_flat_values_in_reference_order(self):
        x2, y2 = np.meshgrid([0, 2], [0, 2])
        x1, y1 = np.meshgrid([-1, 1, 3], [0.5, 1.5])
        values = 2 * x2 + 3 * y2 + 1
        np.testing.assert_allclose(tools.mergedata2d(x1, y1, x2, y2, values), [0, 4.5, 0, 0, 7.5, 0])

    def test_merge_2d_nearest_uses_source_value_outside_the_grid(self):
        x2, y2 = np.meshgrid([0, 2], [0, 2])
        x1, y1 = np.meshgrid([0.25, 3], [0.25])
        values = np.array([[1, 5], [7, 11]])
        np.testing.assert_array_equal(tools.mergedata2d(x1, y1, x2, y2, values, method="nearest"), [1, 5])

    def test_merge_peaks_keeps_closest_candidate_strictly_inside_window(self):
        reference = np.array([[10, 9], [20, 8], [30, 7]])
        candidates = np.array([[11, 2], [12, 99], [23, 80], [34, 70]])
        np.testing.assert_array_equal(tools.mergepeaks(reference, candidates, 3), [[11, 2], [20, 0], [30, 0]])
        np.testing.assert_array_equal(reference, [[10, 9], [20, 8], [30, 7]])


class TestPeakWidth(unittest.TestCase):
    def test_measures_first_threshold_crossings_on_an_irregular_axis(self):
        data = np.array([[0, 0], [1, 2], [3, 4], [4, 3], [7, 2], [8, 0]], dtype=float)

        self.assertEqual(tools.calc_FWHM(3, data), (6, [1, 7]))
        self.assertEqual(tools.calc_FWHM(3, data, factor=0.25), (8, [0, 8]))

    def test_clips_width_to_sampled_axis_when_crossing_is_missing(self):
        data = np.array([[2, 2], [4, 3], [8, 4]], dtype=float)

        self.assertEqual(tools.calc_FWHM(8, data), (6, [2, 8]))
        self.assertEqual(tools.calc_FWHM(2, data[:1]), (0, [2, 2]))

    def test_peak_widths_remain_finite_when_height_scaling_raises(self):
        data = np.array([[9.0, 0.0], [10.0, 3.0], [11.0, 0.0]])
        peaks = Peaks()
        peaks.add_peaks([[10.0, 0.0]])

        with np.errstate(divide="raise"):
            tools.peaks_error_FWHM(peaks, data)

        self.assertEqual(peaks.peaks[0].intervalFWHM, [9.0, 11.0])
        np.testing.assert_array_equal(peaks.fwhms, [2.0])
        np.testing.assert_array_equal(peaks.centroids, [10.0])


class TestPeakReconstruction(unittest.TestCase):
    def setUp(self):
        self.config = UniDecConfig()

    def test_sticks_use_last_intensity_at_a_shared_bin_and_mask_consecutive_zeros(self):
        data = np.column_stack((np.arange(100.0, 106.0), [1, 0, 0, 1, 0, 1]))
        peaks = Peaks()
        peaks.add_peaks([[1000, 10], [2000, 20]])
        peaks.peaks[0].mztab = np.array([[100, 2, 0], [100.1, 3, 0], [101, 5, 1], [104, 7, 4]])
        peaks.peaks[1].mztab = np.array([[102, 6, 2], [104, 4, 4], [105, 8, 5]])
        self.config.mzsig = 0

        result = tools.makeconvspecies(data, peaks, self.config)

        expected = [[3, 0, 0, 0, 7, 0], [0, 0, 0, 0, 4, 8]]
        np.testing.assert_array_equal(result, expected)
        np.testing.assert_array_equal(peaks.peaks[0].stickdat, expected[0])
        np.testing.assert_array_equal(peaks.peaks[1].stickdat, expected[1])
        np.testing.assert_array_equal(peaks.composite, [3, 0, 0, 0, 11, 8])
        self.assertTrue(peaks.convolved)

    def test_uniform_spacing_convolves_each_peak_shape_at_the_stick_position(self):
        axis = 100 + np.arange(65) * 0.5
        data = np.column_stack((axis, np.ones_like(axis)))
        center = 32
        self.config.mzsig = 1
        self.config.mzbins = 0.5
        profiles = ([1 / 16, 0.5, 1, 0.5, 1 / 16], [0.2, 0.5, 1, 0.5, 0.2],
                    [1 / 16, 0.5, 1, 0.5, 0.2])
        for linflag in (0, 3, 5):
            for shape, profile in enumerate(profiles):
                with self.subTest(linflag=linflag, shape=shape):
                    self.config.linflag = linflag
                    self.config.psfun = shape
                    peaks = Peaks()
                    peaks.add_peaks([[1000, 4]])
                    peaks.peaks[0].mztab = np.array([[axis[center], 4, center]])

                    result = tools.makeconvspecies(data, peaks, self.config)

                    self.assertEqual(result.shape, (1, len(axis)))
                    self.assertEqual(np.argmax(result[0]), center)
                    np.testing.assert_allclose(result[0, center - 2:center + 3], np.array(profile) * 4, rtol=1e-6)
                    np.testing.assert_array_equal(peaks.composite, result[0])

    def test_smart_constant_spacing_selects_the_uniform_kernel(self):
        from unittest.mock import patch
        from unidec.modules import reconstruction

        axis = np.arange(100., 165.)
        peaks = Peaks()
        peaks.add_peaks([[1000, 4]])
        peaks.peaks[0].mztab = np.array([[101., 4., 1.]])
        self.config.linflag, self.config.mzbins = 5, 1
        self.config.mzsig, self.config.psfun = 2.35482, 0
        with patch.object(reconstruction, 'nonlinstickconv',
                          side_effect=AssertionError('Constant m/z must use the uniform kernel')):
            result = tools.makeconvspecies(np.column_stack((axis, np.ones(len(axis)))), peaks, self.config)
        np.testing.assert_allclose(result[0, :3], [4 * np.exp(-.5), 4, 4 * np.exp(-.5)], atol=1e-12)

    def test_irregular_spacing_uses_mz_offsets_and_excludes_window_boundaries(self):
        offsets = np.array([-30, -10, -2, -1, 0, 0.5, 2, 10, 30], dtype=float)
        axis = 120 + offsets
        data = np.column_stack((axis, np.ones_like(axis)))
        self.config.mzsig = 2
        self.config.linflag = 2
        gaussian = 2 ** (-offsets ** 2)
        lorentzian = 1 / (1 + offsets ** 2)
        for shape, expected in (
            (0, np.where(np.abs(offsets) < 10, gaussian, 0)),
            (1, np.where(np.abs(offsets) < 30, lorentzian, 0)),
            (2, np.where(np.abs(offsets) < 30, np.where(offsets <= 0, gaussian, lorentzian), 0)),
        ):
            with self.subTest(shape=shape):
                self.config.psfun = shape
                peaks = Peaks()
                peaks.add_peaks([[1000, 3]])
                peaks.peaks[0].mztab = np.array([[120, 3, 4]])

                result = tools.makeconvspecies(data, peaks, self.config)

                np.testing.assert_allclose(result, [3 * expected], rtol=1e-6)
                np.testing.assert_array_equal(peaks.composite, result[0])

    def test_convolved_spectrum_masks_only_adjacent_zero_intensity_bins(self):
        data = np.column_stack((np.arange(100.0, 107.0), [1, 0, 0, 1, 0, 1, 1]))
        peaks = Peaks()
        peaks.add_peaks([[1000, 4]])
        peaks.peaks[0].mztab = np.array([[103, 4, 3]])
        self.config.mzsig = 2
        self.config.linflag = 2
        self.config.psfun = 0

        result = tools.makeconvspecies(data, peaks, self.config)

        expected = 4 * np.array([1 / 512, 0, 0, 1, 0.5, 1 / 16, 1 / 512])
        np.testing.assert_allclose(result, [expected], rtol=1e-6)
        np.testing.assert_array_equal(peaks.peaks[0].stickdat, result[0])
        np.testing.assert_array_equal(peaks.composite, result[0])

    def test_speedy_shape_keeps_only_points_strictly_within_two_widths(self):
        axis = np.array([-4, -2, -1, 0, 1, 2, 4], dtype=float)
        result = tools.make_peak_shape(axis, 3, 2, 0, speedy=True)

        np.testing.assert_allclose(result, [0, 1 / 16, 0.5, 1, 0.5, 1 / 16, 0], rtol=1e-6)
        np.testing.assert_array_equal(tools.make_peak_shape(axis, 99, 2, 0), np.zeros_like(axis))

    def test_empty_peak_collection_keeps_a_zero_composite(self):
        peaks = Peaks()
        self.config.mzsig = 0
        data = np.array([[100, 1], [101, 1]])

        result = tools.makeconvspecies(data, peaks, self.config)

        self.assertEqual(result.size, 0)
        np.testing.assert_array_equal(peaks.composite, [0, 0])
        self.assertTrue(peaks.convolved)


class TestNumericalSpectrumHelpers(unittest.TestCase):
    def test_autocorrelation_ratio_and_centroid_cutoff(self):
        x = np.arange(9.0)
        for intensity, expected in (
            ([0, 0, 0, 0, 5, 0, 0, 0, 0], 0),
            ([0, 0, 0, 1, 2, 1, 0, 0, 0], 2 / 3),
            (np.zeros(9), 0),
        ):
            with self.subTest(intensity=intensity):
                data = np.column_stack((x, intensity))
                self.assertAlmostEqual(tools.get_autocorr_ratio(data), expected)
                self.assertTrue(tools.is_centroided(data, cutoff=0.75))
                self.assertEqual(tools.is_centroided(data), expected < 0.5)

    def test_centroid_detection_handles_short_and_zero_spectra(self):
        for counts, expected in (([], 0), ([7], 0), ([0], 0), ([0, 0], 0),
                                 ([1, 1], .5), ([1, 2], .4)):
            with self.subTest(counts=counts):
                data = np.column_stack((np.arange(len(counts)), counts))
                self.assertAlmostEqual(tools.get_autocorr_ratio(data), expected)
                self.assertEqual(tools.is_centroided(data), expected < .5)

    def test_noise_estimates_use_baseline_points_and_include_cutoff_ties(self):
        spectrum = np.column_stack((np.arange(6.0), [1, 3, 100, 200, 3, 1]))
        self.assertAlmostEqual(tools.auto_noise_level(spectrum, buffer=2), 7)

        trace = np.column_stack((np.arange(8.0), [100, 3, 1, 3, 100, 1, 3, 100]))
        self.assertAlmostEqual(tools.noise_level2(trace, percent=0.5, number_stddevs=2), (11 + 2 * np.sqrt(24)) / 5)


class TestChargeGridExtraction(unittest.TestCase):
    def setUp(self):
        self.grid = np.array([[10, 1, 10], [10, 2, 20], [20, 1, 20],
                              [20, 2, 40], [30, 1, 30], [30, 2, 60]])
        self.peaks = Peaks()
        self.peaks.add_peaks([[9, 1], [29, 1], [38, 1]])
        self.expected = np.array([
            [[10, 0, 0], [5.5, 0, 0]],
            [[30, 0, 2], [15.5, 31, 1]],
            [[39, 0, 2], [20, 40, 1]],
        ])

    def test_interpolates_only_interior_mz_and_preserves_nearest_spectrum_indices(self):
        table = tools.make_peaks_mztab(self.grid, self.peaks, adductmass=1)
        np.testing.assert_array_equal(table, self.expected)

        spectrum = np.array([[10, 3], [20, 5], [30, 7]])
        observed = tools.make_peaks_mztab_spectrum(self.grid, self.peaks, spectrum, table)

        np.testing.assert_array_equal(observed[:, :, 1], [[3, 3], [7, 5], [7, 5]])
        np.testing.assert_array_equal(observed[:, :, [0, 2]], table[:, :, [0, 2]])
        np.testing.assert_array_equal(table, self.expected)
        for i, peak in enumerate(self.peaks.peaks):
            np.testing.assert_array_equal(peak.mztab, table[i])
            np.testing.assert_array_equal(peak.mztab2, observed[i])

    def test_indexed_spectra_append_separate_charge_tables(self):
        for index, scale in enumerate((1, 2)):
            grid = self.grid.copy()
            grid[:, 2] *= scale
            spectrum = np.column_stack(([10, 20, 30], np.array([3, 5, 7]) * scale))
            table = tools.make_peaks_mztab(grid, self.peaks, adductmass=1, index=index)
            tools.make_peaks_mztab_spectrum(grid, self.peaks, spectrum, table, index=index)

        for i, peak in enumerate(self.peaks.peaks):
            np.testing.assert_array_equal(peak.mztab[0], self.expected[i])
            np.testing.assert_array_equal(peak.mztab[1][:, 1], self.expected[i, :, 1] * 2)
            np.testing.assert_array_equal(peak.mztab2[0][:, 1], [[3, 3], [7, 5], [7, 5]][i])
            np.testing.assert_array_equal(peak.mztab2[1][:, 1], peak.mztab2[0][:, 1] * 2)


class TestMassAnalysis(unittest.TestCase):
    def test_polydispersity_is_the_ratio_of_weight_and_number_average_masses(self):
        masses = np.array([10.0, 30.0])
        intensities = np.array([3.0, 1.0])

        self.assertAlmostEqual(tools.mass_weighted_average(masses, intensities), 20.0)
        self.assertAlmostEqual(tools.polydispersity_index(np.column_stack((masses, intensities))), 4 / 3)

    def test_native_charge_and_mass_predictions_round_trip_through_mz(self):
        masses = np.array([1_000.0, 10_000.0, 100_000.0])
        expected_charges = 0.0467 * masses ** 0.533
        expected_mz = masses / expected_charges

        np.testing.assert_allclose(tools.simchargefit(masses), expected_charges)
        np.testing.assert_allclose(tools.predict_mz_from_mass(masses), expected_mz)
        np.testing.assert_allclose(tools.predict_mass_from_mz(expected_mz), masses)
        np.testing.assert_allclose(tools.simchargefit_mz(expected_mz), expected_charges)
        np.testing.assert_allclose(tools.get_z_offset(masses, expected_charges + 2), 2)

    def test_adjacent_charge_states_recover_the_neutral_mass_and_charges(self):
        mass = 10000.0
        for adduct in (0., 1.007276467, -1.007276467, 22.989218):
            with self.subTest(adduct=adduct):
                result = tools.solve_for_mass(mass / 10 + adduct, mass / 9 + adduct, adductmass=adduct)
                np.testing.assert_allclose(result, (mass, 10, 9), rtol=0, atol=1e-9)

    def test_confidence_quantiles_match_standard_two_sided_intervals(self):
        self.assertAlmostEqual(tools.get_tvalue(10, ci=0.95), 2.228138852, places=8)
        self.assertAlmostEqual(tools.get_zvalue(ci=0.95), 1.959963985, places=8)

    def test_mass_tolerances_include_the_boundary(self):
        measured = np.array([999.0, 1000.0, 1001.0, 1002.0])
        expected = [True, True, True, False]
        for compare, tolerance in ((tools.within_abs, 1), (tools.within_ppm, 1000)):
            with self.subTest(compare=compare.__name__):
                np.testing.assert_array_equal(compare(1000, measured, tolerance), expected)
                python_compare = getattr(compare, "py_func", compare)
                np.testing.assert_array_equal(python_compare(1000, measured, tolerance), expected)

    def test_charge_state_uncertainty_uses_configured_window_when_fwhm_is_zero(self):
        massdat = np.column_stack((np.arange(7.0, 14.0), np.ones(7)))
        grid = np.zeros((7, 3))
        grid[2, 0] = 4
        grid[4, 1] = 12
        grid[3, 2] = 0.1
        grid[6, :] = 100
        peaks = Peaks()
        peaks.add_peaks([[10.0, 1.0]])
        peak = peaks.peaks[0]
        peak.errorFWHM = 0

        tools.peaks_error_mean(peaks, grid.ravel(), [1, 2, 3], massdat, SimpleNamespace(peakwindow=2))

        np.testing.assert_array_equal(peak.errormasses, [9, 11, 10])
        np.testing.assert_array_equal(peak.errorints, [4, 12, 0.1])
        self.assertAlmostEqual(peak.errormean, np.sqrt(0.75))

    def test_subtract_and_divide_weights_peaks_and_keeps_annotation_order(self):
        peaks = Peaks()
        peaks.add_peaks([[14, 50], [22, 1], [29, 80], [32, 3]])
        zero_repeat, first, ignored, second = peaks.peaks
        ignored.ignore = 1

        self.assertEqual(tools.subtract_and_divide(peaks, 10, 10), 11.25)
        result = tools.subtract_and_divide(peaks, 10, 10, outputall=True)
        self.assertEqual(result, (11.25, [12, 11], [1, 3], [1, 2], [22, 32]))
        self.assertEqual((first.sdnum, first.sdval), (1, 12))
        self.assertEqual((second.sdnum, second.sdval), (2, 11))
        self.assertEqual((ignored.sdnum, ignored.sdval), (0, 0))
        self.assertEqual((zero_repeat.sdnum, zero_repeat.sdval), (0, 0))

    def test_subtract_and_divide_raises_when_no_peak_contributes_weight(self):
        for rows in ([[14, 50]], [[22, 0]]):
            peaks = Peaks()
            peaks.add_peaks(rows)
            with self.subTest(rows=rows), self.assertRaises(ZeroDivisionError):
                tools.subtract_and_divide(peaks, 10, 10)

    def test_simple_mass_defect_centering_and_units(self):
        cases = [(1, 1, 6), (1, 0, 0.75), (0, 1, -2), (0, 0, -0.25)]
        for center, units, expected in cases:
            with self.subTest(center=center, units=units):
                self.assertEqual(tools.simple_mass_defect(22, 8, center, units), expected)

    def test_simple_mass_defect_zero_reference_returns_no_result(self):
        with redirect_stdout(StringIO()) as output:
            result = tools.simple_mass_defect(22, 0)
        self.assertEqual(result, (None,) * 5)
        self.assertIn("Reference Mass is 0", output.getvalue())


class TestKendrickAnalysis(unittest.TestCase):
    def test_integrates_a_mass_only_column_as_zero_signal(self):
        with np.errstate(divide="raise", invalid="raise"):
            projection, flattened, mass, defect, intensity = tools.kendrick_analysis(
                np.array([[10], [18]]), 8, nbins=2, transformmode=0,
            )

        np.testing.assert_array_equal(mass, [[8, 8], [16, 16]])
        np.testing.assert_array_equal(defect, [[2, 2], [2, 2]])
        np.testing.assert_array_equal(intensity, np.zeros((2, 2)))
        np.testing.assert_array_equal(projection, [[2, 0], [2, 0]])
        np.testing.assert_array_equal(flattened, [[8, 2, 0], [8, 2, 0], [16, 2, 0], [16, 2, 0]])

    def test_interpolates_zero_signal_without_dividing_by_zero(self):
        data = np.array([[10, 0], [14, 0], [18, 0]])
        with np.errstate(divide="raise", invalid="raise"):
            projection, _, _, _, intensity = tools.kendrick_analysis(data, 8, nbins=2)

        np.testing.assert_array_equal(projection, [[2, 0], [6, 0]])
        np.testing.assert_array_equal(intensity, np.zeros((2, 2)))

    def test_integrates_selected_masses_with_centered_fractional_defects(self):
        data = np.array([[2, 100], [10, 1], [14, 2], [18, 3], [22, 4], [30, 100]])

        projection, flattened, mass, defect, intensity = tools.kendrick_analysis(
            data, 8, centermode=0, nbins=2, transformmode=0, xaxistype=0, massrange=(10, 22),
        )

        np.testing.assert_array_equal(mass, [[8, 8], [16, 16], [24, 24]])
        np.testing.assert_array_equal(defect, [[-0.25, 0.25]] * 3)
        np.testing.assert_array_equal(intensity, [[0, 0.25], [0.5, 0.75], [1, 0]])
        np.testing.assert_array_equal(projection, [[-0.25, 1.5], [0.25, 1]])
        np.testing.assert_array_equal(flattened, [
            [8, -0.25, 0], [8, 0.25, 0.25], [16, -0.25, 0.5],
            [16, 0.25, 0.75], [24, -0.25, 1], [24, 0.25, 0],
        ])

    def test_interpolates_mass_unit_defects_and_zero_fills_outside_data(self):
        data = np.array([[10, 2], [14, 6], [18, 8]])

        projection, _, mass, defect, intensity = tools.kendrick_analysis(data, 8, nbins=3)

        np.testing.assert_array_equal(mass, [[8, 8, 8], [16, 16, 16]])
        np.testing.assert_array_equal(defect, [[2, 4, 6], [2, 4, 6]])
        np.testing.assert_array_equal(intensity, [[0.25, 0.5, 0.75], [1, 0, 0]])
        np.testing.assert_array_equal(projection, [[2, 1.25], [4, 0.5], [6, 0.75]])

    def test_zero_repeat_mass_returns_no_map(self):
        self.assertEqual(tools.kendrick_analysis(np.array([[10, 1]]), 0), (None,) * 5)


if __name__ == "__main__":
    unittest.main()
