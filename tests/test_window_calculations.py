"""Check the calculations behind the native charge, 2D extraction, and mass defect windows without opening one."""
import unittest
from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from unidec.modules import mass_defect_tools, mass_grid_tools, offset_tools
from unidec.tools import predict_charge


class TestOffsetTools(unittest.TestCase):
    def test_offsets_are_measured_from_the_predicted_native_charge(self):
        offsets = offset_tools.charge_offsets([10000., 40000.], [5., 10., 15.])
        self.assertEqual(offsets.shape, (2, 3))
        assert_allclose(offsets[1], np.array([5, 10, 15]) - predict_charge(40000.))

    def test_offset_totals_include_the_lower_limit_only(self):
        offsets, intensity = np.array([[-1., 0., 1.]]), np.array([[1., 10., 100.]])
        assert_array_equal(offset_tools.total_by_offset(offsets, intensity, 0, 1), [[0, 11], [.5, 110]])

    def test_selection_uses_a_box_or_a_gaussian_cut_at_three_widths(self):
        offsets, intensity = np.array([[-6., -2., 0., 2., 6.]]), np.full((1, 5), 2.)
        assert_array_equal(offset_tools.select_offset(offsets, intensity, 0, 2), [[0, 2, 2, 0, 0]])
        half = 2 * np.exp(-.5)
        assert_allclose(offset_tools.select_offset(offsets, intensity, 0, 2, gaussian=True),
                        [[2 * np.exp(-4.5), half, 2, half, 0]])
        assert_array_equal(offset_tools.select_offset(offsets, intensity, 0, 0, gaussian=True), np.zeros((1, 5)))

    def test_peak_heights_use_the_window_and_areas_need_a_range(self):
        spectrum = np.column_stack((np.arange(5.), [0., 1., 4., 2., 3.]))
        peaks = [SimpleNamespace(mass=1.2, integralrange=[1, 4]), SimpleNamespace(mass=2, integralrange=[])]
        heights, areas = offset_tools.extract_peaks([spectrum, spectrum * [1, 2]], peaks, 2)
        assert_array_equal(heights, [[4, 4], [8, 8]])
        # The range from 1 up to 4 holds the points at 1, 2, and 3.
        assert_allclose(areas, [[5.5, 0], [11, 0]])


class TestMassGridTools(unittest.TestCase):
    def test_binding_constant_and_energy_follow_the_double_mutant_ratio(self):
        ratio, energy, each = mass_grid_tools.get_kd([1., 4., 9.], [2., 1., 3.], l=2)
        self.assertAlmostEqual(ratio, 2 * 9 / (3 * 1))
        self.assertAlmostEqual(energy, -8.31446261815324e-3 * 298.15 * np.log(6))
        self.assertAlmostEqual(each, energy / 2)
        self.assertAlmostEqual(mass_grid_tools.get_kd([1., 4.], [2., 1.], units="kcal/mol")[1],
                               -0.00198720425864083 * 298.15 * np.log(8))

    def test_combination_masses_and_extracted_grids_line_up(self):
        numbers1, numbers2, masses = mass_grid_tools.combination_masses(100, 10, 3, [0, 1], [0, 1, 2])
        assert_array_equal(masses, [[100, 103, 106], [110, 113, 116]])
        spectra = [np.column_stack((np.arange(98., 119.), np.arange(98., 119.) * k)) for k in (1, 2)]
        grids = mass_grid_tools.extract_mass_grids(spectra, masses, 0, 0)
        assert_allclose(grids[1], masses / 116)
        assert_allclose(grids[0], masses / 232)
        assert_array_equal(mass_grid_tools.grid_to_triplets(numbers1, numbers2, masses)[4], [1, 1, 113])

    def test_blank_grids_and_positions_stay_zero(self):
        assert_array_equal(mass_grid_tools.scale_to_peak(np.zeros(3)), np.zeros(3))
        grids = np.array([[[1., 0.]], [[3., 0.]]])
        assert_array_equal(mass_grid_tools.average_position(grids, np.array([10., 20.])), [[17.5, 0]])


class TestMassDefectTools(unittest.TestCase):
    def test_totals_share_one_scale_across_spectra(self):
        mass = np.array([100., 150., 200.])
        spectra = [np.column_stack((mass, values)) for values in ([1., 0., 0.], [1., 4., 0.])]
        # kendrick_analysis scales each spectrum to its own maximum before they are added.
        data1d, data2d, grids = mass_defect_tools.total_mass_defects(spectra, 100, nbins=2, transformmode=0)
        assert_allclose(grids, [[[1, 0], [0, 0]], [[.25, 1], [0, 0]]])
        assert_allclose(data1d, [[0, 1.25], [50, 1]])
        assert_allclose(data2d, [[100, 0, 1], [100, 50, .8], [200, 0, 0], [200, 50, 0]])

    def test_projections_run_from_zero_to_one_or_stay_flat(self):
        grids = np.array([[[1., 2.], [1., 4.]], [[3., 3.], [3., 3.]]])
        assert_array_equal(mass_defect_tools.scaled_projections(grids), [[0, 1], [0, 0]])

    def test_repeat_mass_fit_recovers_slope_and_intercept(self):
        # Peaks at 10 + 101 n, seen against a reference mass of 100.
        numbers, defects = np.arange(1., 5.), np.arange(10., 16.)
        x, y = np.meshgrid(numbers * 100, defects, indexing="ij")
        z = np.where(np.isclose(y, 10 + x / 100), 1., 0.)
        z[3] *= .05
        data = np.column_stack((x.ravel(), y.ravel(), z.ravel()))
        used, masses, intensity, fit = mass_defect_tools.fit_repeat_mass(data, 100, .1)
        assert_array_equal(used, [1, 2, 3])
        assert_array_equal(masses, [111, 212, 313])
        assert_array_equal(intensity, [1, 1, 1])
        assert_allclose(fit, [101, 10])
        data[:, 1] /= 100
        assert_allclose(mass_defect_tools.fit_repeat_mass(data, 100, .1, fractional=True)[3], [101, 10])
        self.assertIsNone(mass_defect_tools.fit_repeat_mass(data, 100, 1))

    def test_repeat_mass_fit_counts_repeats_across_a_defect_near_half(self):
        # The last two masses are nearer to the next hundred, so their defects are negative.
        masses, intensity = np.array([148., 249., 351., 453.]), [1., 2., 1., 1.]
        x, y = np.meshgrid(np.arange(1., 6.) * 100, np.arange(-50., 50.), indexing="ij")
        z = np.zeros_like(x)
        for mass, height in zip(masses, intensity):
            z[np.isclose(x + y, mass)] = height
        data = np.column_stack((x.ravel(), y.ravel(), z.ravel()))
        used, found, _, fit = mass_defect_tools.fit_repeat_mass(data, 100, .1)
        assert_array_equal(used, [1, 2, 3, 4])
        assert_array_equal(found, masses)
        assert_allclose(fit[0], 101.5, atol=.5)

    def test_mean_mass_ignores_signal_up_to_ten_percent(self):
        data = np.array([[100., 0., 1.], [100., 1., 10.], [200., 0., 3.], [200., 1., 1.]])
        defects, means = mass_defect_tools.mean_mass_by_defect(data)
        assert_array_equal(defects, [0, 1])
        assert_allclose(means, [175, 100])

    def test_extracted_and_fitted_grids_have_one_row_per_position(self):
        axis = np.arange(3.)
        spectra = [np.array([1., 2., 3.]), np.array([4., 5., 6.])]
        assert_array_equal(mass_defect_tools.extract_defects(axis, spectra, [0, 2], 0, 0), [[1, 4], [3, 6]])

        def fitter(data, mds, maxshift):
            return np.array([[x, maxshift, data[int(x), 1] * 10] for x in mds]), data[:, 1] + 1

        grid, fits, curves = mass_defect_tools.fit_defects(axis, spectra, [0, 2], fitter, maxshift=7)
        assert_array_equal(grid, [[10, 40], [30, 60]])
        assert_array_equal(fits, [[[0, 7, 10], [2, 7, 30]], [[0, 7, 40], [2, 7, 60]]])
        assert_array_equal(curves, [[2, 3, 4], [5, 6, 7]])

    def test_bound_total_counts_each_bound_unit(self):
        grid = np.array([[1., 2.], [3., 4.], [5., 6.]])
        assert_array_equal(mass_defect_tools.free_and_bound(grid), [[1, 2], [13, 16]])
        assert_array_equal(grid, [[1, 2], [3, 4], [5, 6]])


if __name__ == "__main__":
    unittest.main()
