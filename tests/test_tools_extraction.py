import unittest
from contextlib import redirect_stdout
from io import StringIO
from unittest.mock import patch

import numpy as np

from unidec import tools
from unidec.modules import extraction
from unidec.modules.fitting import ldis, splitdis


class TestDataExtraction(unittest.TestCase):
    def setUp(self):
        self.data = np.array([[10.0, 0.0], [11.0, 1.0], [12.0, 4.0], [13.0, 1.0], [14.0, 0.0]])

    def test_center_of_mass_needs_both_limits_to_crop(self):
        data = np.array([[10., 1.], [20., 1.], [30., 4.]])
        self.assertAlmostEqual(extraction.center_of_mass(data, 15, 35)[0], 28)
        for start, end in ((None, None), (15, None), (None, 25)):
            self.assertAlmostEqual(extraction.center_of_mass(data, start, end)[0], 25)

    def test_hand_computable_windowed_modes(self):
        data = np.column_stack((np.arange(10., 17.), [0, 1, 8, 5, 3, 0.5, 0]))
        expected = {
            0: 5.0,
            1: 8.0,
            2: 16.75,
            3: 12.657142857142857,
            4: 12.0,
            5: 12.384615384615385,
            6: 12.588235294117647,
            7: 12.430730478589421,
            8: 12.268182672429994,
            9: 12.280898876404494,
            10: 12.196232339089482,
            12: 15.0,
        }
        for mode, value in expected.items():
            with self.subTest(mode=mode):
                self.assertAlmostEqual(tools.data_extract(data, 13.0, mode, window=2.5), value)

    def test_thresholded_center_modes_without_window_use_filtered_length(self):
        data = np.column_stack((np.arange(10., 17.), [0, 1, 8, 5, 3, 0.5, 0]))
        for mode, expected in ((3, 12.657142857142857), (4, 12), (5, 12.384615384615385),
                               (6, 12.588235294117647), (7, 12.430730478589421),
                               (8, 12.268182672429994), (9, 12.280898876404494),
                               (10, 12.196232339089482)):
            with self.subTest(mode=mode):
                self.assertAlmostEqual(tools.data_extract(data, 13.0, mode), expected)

    def test_half_height_modes_use_the_highest_point_inside_the_window(self):
        data = np.column_stack((np.arange(10., 20.), [0, 1, 4, 3, 1, 0, 0, 0, 100, 0]))
        for mode, power in ((9, 2), (10, 3)):
            with self.subTest(mode=mode):
                expected = np.average([12, 13], weights=[4 ** power, 3 ** power])
                self.assertAlmostEqual(tools.data_extract(data, 12., mode, window=2.5), expected)
                self.assertEqual(tools.data_extract(data, 12., mode), 18)
                self.assertEqual(tools.data_extract(data, 50., mode, window=2.5), 0)

    def test_unknown_mode_returns_zero(self):
        self.assertEqual(tools.data_extract(self.data, 12.0, 999, window=1.0), 0)

    def test_point_and_windowless_area_use_nearest_height(self):
        self.assertEqual(tools.data_extract(self.data, 12.1, 1, window=0), 4)
        self.assertEqual(tools.data_extract(self.data, 10.0, 0), 0)
        self.assertEqual(tools.data_extract(self.data, 14.0, 1, window=0, zero_edge=False), 0)
        self.assertEqual(tools.data_extract(self.data[1:-1], 13.0, 0), 0)
        self.assertEqual(tools.data_extract(self.data[1:-1], 13.0, 0, zero_edge=False), 1)
        with redirect_stdout(StringIO()) as console:
            self.assertEqual(tools.data_extract(self.data, 12.1, 2), 4)
        self.assertIn("Using Peak Height Instead", console.getvalue())

    def test_windowless_local_maximum_can_walk_to_either_edge(self):
        for intensity, target, expected in (
            ([0, 1, 2, 3, 4], 10, 4),
            ([4, 3, 2, 1, 0], 14, 4),
            ([0, 1, 4, 1, 0], 11, 4),
            ([0, 3, 1, 5, 0], 11, 3),
        ):
            with self.subTest(intensity=intensity, target=target):
                data = np.column_stack((self.data[:, 0], intensity))
                self.assertEqual(tools.data_extract(data, target, 1), expected)
        self.assertEqual(tools.data_extract(self.data[2:3], 12, 1), 4)

    def test_empty_local_maximum_windows_return_zero(self):
        self.assertEqual(extraction.localmax(self.data[:, 1], 3, 3), 0)
        self.assertEqual(extraction.localmaxpos(self.data, 20, 30), 0)
        self.assertEqual(extraction.localmax2(self.data[:, 1], 1, 2), 4)

    def test_single_integration_sample_contributes_its_height(self):
        area, rows = tools.integrate(self.data, 12, 13)
        self.assertEqual(area, 4)
        np.testing.assert_array_equal(rows, [[12, 4]])

    def test_center_of_mass_applies_strict_relative_threshold(self):
        data = np.array([[10, 3], [11, 6], [13, 4], [15, 2]])
        center, spread = tools.center_of_mass(data, relative_cutoff=.5)
        self.assertAlmostEqual(center, 11.8)
        self.assertAlmostEqual(spread, np.sqrt(.96))
        self.assertEqual(tools.center_of_mass(data, 20, 25, relative_cutoff=.5), (0, 0))

    def test_thresholded_unbounded_area_includes_both_ends(self):
        with redirect_stdout(StringIO()) as console:
            self.assertEqual(tools.data_extract(self.data, 12, 12), 5)
            zero_signal = np.column_stack((self.data[:, 0], np.zeros(5)))
            self.assertEqual(tools.data_extract(zero_signal, 12, 12), 0)
        self.assertIn("Using entire data range", console.getvalue())
        self.assertEqual(tools.data_extract(self.data, 12, 12, window=.01), 0)

    def test_grid_extraction_keeps_row_order_and_fractional_values(self):
        data = np.array([[10., .1], [11., 1.25], [12., 2.5], [13., .25]])
        targets = np.array([[12, 11], [10, 12]])
        np.testing.assert_array_equal(extraction.data_extract_grid(data, targets), [[2.5, 1.25], [0, 2.5]])

    def test_automatic_width_area_matches_analytic_unit_fwhm_gaussian(self):
        x = np.linspace(-5.0, 5.0, 1001)
        intensity = np.exp(-4.0 * np.log(2.0) * x ** 2)
        data = np.column_stack((x, intensity))
        expected_area = np.sqrt(np.pi / np.log(2.0)) / 2.0
        self.assertAlmostEqual(
            tools.data_extract(data, 0.0, extract_method=11, window=4.0),
            expected_area,
            places=10,
        )

    def test_area_estimate_uses_whole_trace_without_window(self):
        x = np.linspace(10, 20, 501)
        for profile, coefficient in (
            (ldis, np.pi / 2),
            (splitdis, np.sqrt(np.pi / np.log(2)) / 4 + np.pi / 4),
        ):
            with self.subTest(profile=profile.__name__):
                data = np.column_stack((x, profile(x, 15, 1.2, a=3)))
                self.assertAlmostEqual(tools.data_extract(data, 15, 11), 3 * 1.2 * coefficient, places=5)

    def test_area_estimate_returns_zero_when_window_contains_no_samples(self):
        self.assertEqual(tools.data_extract(self.data, 12, 11, window=.01), 0)

    def test_nonfinite_inputs_raise_before_extraction(self):
        """Non-finite spectra, targets, and windows are invalid extraction inputs."""
        for value in (np.nan, np.inf, -np.inf):
            for column in (0, 1):
                with self.subTest(value=value, column=column):
                    data = self.data.copy()
                    data[2, column] = value
                    original = data.copy()
                    with self.assertRaisesRegex(ValueError, "finite"):
                        tools.data_extract(data, 12.0, 0, window=1.0)
                    np.testing.assert_array_equal(data, original)

            for argument in ("target", "window"):
                with self.subTest(value=value, argument=argument):
                    original = self.data.copy()
                    kwargs = {"x": 12.0, "window": 1.0}
                    kwargs[argument if argument == "window" else "x"] = value
                    with self.assertRaisesRegex(ValueError, "finite"):
                        tools.data_extract(self.data, extract_method=0, **kwargs)
                    np.testing.assert_array_equal(self.data, original)


class TestMatrixExtraction(unittest.TestCase):
    def setUp(self):
        self.matrix = np.array([[1, 8, 3, 50], [9, 2, 6, 100]])
        self.mz = np.array([10, 12, 14, 16])
        self.mass = self.mz * 100

    def test_nearest_maximum_and_sum_extract_one_value_per_spectrum(self):
        for axis, midpoint, window in ((self.mz, 14, 2), (self.mass, 1400, 200)):
            for method, expected in ((0, [3, 6]), (1, [8, 6]), (2, [11, 8])):
                with self.subTest(midpoint=midpoint, method=method):
                    result = tools.extract_from_data_matrix(axis, self.matrix, midpoint, method, window)
                    np.testing.assert_array_equal(result, expected)

    def test_out_of_range_point_selection_uses_nearest_edge(self):
        for midpoint, edge in ((9, 0), (17, -1)):
            with self.subTest(midpoint=midpoint):
                result = tools.extract_from_data_matrix(self.mz, self.matrix, midpoint)
                np.testing.assert_array_equal(result, self.matrix[:, edge])

    def test_empty_window_has_zero_sum_and_no_maximum(self):
        for midpoint, window in ((12, 0.1), (20, 1)):
            with self.subTest(midpoint=midpoint):
                result = tools.extract_from_data_matrix(self.mz, self.matrix, midpoint, 2, window)
                np.testing.assert_array_equal(result, [0, 0])
                with self.assertRaises(ValueError):
                    tools.extract_from_data_matrix(self.mz, self.matrix, midpoint, 1, window)

    def test_unsupported_method_reports_error_and_returns_empty_result(self):
        with redirect_stdout(StringIO()) as console:
            result = tools.extract_from_data_matrix(self.mz, self.matrix, 12, extract_method=99)
        self.assertEqual(result, [])
        self.assertIn("Grid Extraction Method Not Recognized", console.getvalue())


class TestAutocorrelationAndPeakWidth(unittest.TestCase):
    def test_autocorrelation_locates_repeated_spacing_and_normalizes_zero_lag(self):
        data = np.column_stack((np.arange(21.0) * 0.5, np.zeros(21)))
        data[[2, 8, 14], 1] = 1

        corr, peaks = tools.autocorr(data, window=2)

        np.testing.assert_allclose(corr[[4, 10, 16]], [[-3, 2 / 3], [0, 1], [3, 2 / 3]], atol=1e-12)
        np.testing.assert_allclose(peaks[np.argmax(peaks[:, 1])], [3, 2 / 3], atol=1e-12)

    def test_gaussian_width_uses_second_spacing_when_first_window_is_too_small(self):
        x = np.linspace(10, 20, 321)
        y = 2 + 5 * np.exp(-4 * np.log(2) * ((x - 15) / 0.8) ** 2)
        data = np.column_stack((x, y))
        candidates = np.array([[0.0625, 0.99], [2.5, 0.70]])

        with patch.object(extraction, "autocorr", return_value=(None, candidates)):
            width, shape, position = tools.auto_peak_width(data)

        self.assertEqual(shape, 0)
        self.assertAlmostEqual(position, 15)
        self.assertAlmostEqual(width, 0.8, places=4)

    def test_single_peak_respects_explicit_lorentzian_model(self):
        x = np.linspace(10, 20, 201)
        y = 2 + 5 / (1 + ((x - 15) / 0.6) ** 2)

        width, shape, position = tools.auto_peak_width(np.column_stack((x, y)), psfun=1, singlepeak=True)

        self.assertEqual(shape, 1)
        self.assertAlmostEqual(position, 15)
        self.assertAlmostEqual(width, 1.2, places=4)

    def test_width_uses_first_spacing_when_it_supplies_enough_points(self):
        x = np.linspace(10, 20, 201)
        data = np.column_stack((x, 2 + 5 * np.exp(-4 * np.log(2) * ((x - 15) / .8) ** 2)))
        for spacing in (.2, 2):
            with self.subTest(spacing=spacing):
                peaks = np.array([[spacing, 1]])
                with patch.object(extraction, "autocorr", return_value=(None, peaks)):
                    width, shape, position = tools.auto_peak_width(data, psfun=0)
                self.assertAlmostEqual(width, .8, places=4)
                self.assertEqual((shape, position), (0, 15))

    def test_width_warns_if_the_only_spacing_leaves_few_points(self):
        x = np.arange(10, 21, dtype=float)
        data = np.column_stack((x, 2 + 5 * np.exp(-4 * np.log(2) * ((x - 15) / 3) ** 2)))
        with (
            patch.object(extraction, "autocorr", return_value=(None, np.array([[2.1, 1]]))),
            redirect_stdout(StringIO()) as console,
        ):
            width, shape, position = tools.auto_peak_width(data, psfun=0)
        self.assertIn("Very small range", console.getvalue())
        self.assertAlmostEqual(width, 3, places=4)
        self.assertEqual((shape, position), (0, 15))


class TestExtractNormalization(unittest.TestCase):
    def test_all_normalization_modes_and_mutation_contract(self):
        source = np.array([[1.0, 0.0], [3.0, 1.0]])
        cases = {
            0: np.array([[1.0, 0.0], [3.0, 1.0]]),
            1: np.array([[1.0 / 3.0, 0.0], [1.0, 1.0]]),
            2: np.array([[0.25, 0.0], [0.75, 1.0]]),
            3: np.array([[1.0, 0.0], [1.0, 1.0 / 3.0]]),
            4: np.array([[1.0, 0.0], [0.75, 0.25]]),
        }
        for mode, expected in cases.items():
            with self.subTest(mode=mode):
                grid = source.copy()
                result = tools.normalize_extracts(grid, mode)
                self.assertIs(result, grid)
                np.testing.assert_allclose(result, expected)

    def test_zero_rows_and_columns_remain_finite(self):
        for mode in (1, 2, 3, 4):
            with self.subTest(mode=mode):
                grid = np.zeros((2, 2))
                np.testing.assert_array_equal(tools.normalize_extracts(grid, mode), np.zeros((2, 2)))
                self.assertTrue(np.all(np.isfinite(grid)))

    def test_nonfinite_grid_raises_before_mutation(self):
        """Validation precedes every in-place row or column normalization."""
        for mode in range(5):
            for value in (np.nan, np.inf, -np.inf):
                with self.subTest(mode=mode, value=value):
                    grid = np.array([[1.0, value], [2.0, 3.0]])
                    original = grid.copy()
                    with self.assertRaisesRegex(ValueError, "finite"):
                        tools.normalize_extracts(grid, mode)
                    np.testing.assert_array_equal(grid, original)


if __name__ == "__main__":
    unittest.main()
