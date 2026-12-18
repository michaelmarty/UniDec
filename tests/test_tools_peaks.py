import unittest

import numpy as np

from unidec import tools


class TestNearest(unittest.TestCase):
    def test_upper_interval_chooses_closest_point(self):
        array = np.array([0.0, 1.0, 2.0])

        self.assertEqual(tools.nearest(array, 1.1), 1)
        self.assertEqual(tools.nearest(array, 1.9), 2)
        self.assertEqual(tools.nearest(array, 2.1), 2)


class TestPeakDetection(unittest.TestCase):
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


class TestPeakWidth(unittest.TestCase):
    def test_measures_first_threshold_crossings_on_an_irregular_axis(self):
        data = np.array([[0, 0], [1, 2], [3, 4], [4, 3], [7, 2], [8, 0]], dtype=float)

        self.assertEqual(tools.calc_FWHM(3, data), (6, [1, 7]))
        self.assertEqual(tools.calc_FWHM(3, data, factor=0.25), (8, [0, 8]))

    def test_clips_width_to_sampled_axis_when_crossing_is_missing(self):
        data = np.array([[2, 2], [4, 3], [8, 4]], dtype=float)

        self.assertEqual(tools.calc_FWHM(8, data), (6, [2, 8]))
        self.assertEqual(tools.calc_FWHM(2, data[:1]), (0, [2, 2]))


class TestKendrickAnalysis(unittest.TestCase):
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
