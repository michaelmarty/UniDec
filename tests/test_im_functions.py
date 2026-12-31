import unittest

import numpy as np
from scipy.ndimage import gaussian_filter, minimum_filter

from unidec.modules import IM_functions as im
from unidec.modules.unidecstructure import UniDecConfig


class TestIMProcessing(unittest.TestCase):
    def test_compression_averages_each_column_and_keeps_partial_final_block(self):
        mz, drift = np.meshgrid([100., 102., 105.], [1., 2.], indexing="ij")
        intensity = np.array([[1., 2.], [3., 6.], [5., 10.]])
        output = im.compress_2d(mz, drift, intensity, 2)
        for actual, expected in zip(output, ([[101, 101], [105, 105]], [[1, 2], [1, 2]], [[2, 4], [5, 10]])):
            np.testing.assert_array_equal(actual, expected)

    def test_fine_grid_preserves_interior_intensity_and_excludes_edges(self):
        x = [100., 101., 103.25, 104.75, 105., 106.]
        intensities = np.array([[90, 90], [2, 4], [4, 8], [8, 4], [80, 80], [70, 70]])
        mz, drift, observed = im.linearize_2d(x, [1, 2], intensities, 1)
        np.testing.assert_array_equal(mz[:, 0], [100, 101, 102, 103, 104, 105])
        np.testing.assert_array_equal(drift[0], [1, 2])
        np.testing.assert_array_equal(observed, [[0, 0], [2, 4], [0, 0], [3, 6], [3, 3], [6, 3]])

        # The nearest output index is 9, although the input has only three rows.
        _, _, fine = im.linearize_2d([100., 109.25, 112.], [1], np.array([[0], [8], [0]]), 1)
        self.assertEqual(fine.sum(), 8)
        np.testing.assert_array_equal(fine[9:11, 0], [6, 2])

    def test_processing_applies_pusher_rebinning_smoothing_baseline_and_efficiency(self):
        config = UniDecConfig()
        config.pusher = 500
        config.minmz, config.maxmz = None, None
        config.mindt, config.maxdt = -1, -1
        config.mzbins = 1
        config.smooth, config.smoothdt = 0.5, 0.7
        config.subbuff, config.subbufdt = 1, 1
        config.detectoreffva = 1
        mz, drift = np.meshgrid(np.arange(99., 106.), [2., 4., 6., 8.], indexing="ij")
        intensity = np.ones(mz.shape)
        intensity[3:5, 1:3] = [[5, 9], [3, 7]]
        x, y, output = im.process_data_2d(mz.ravel(), drift.ravel(), intensity.ravel(), config)
        self.assertEqual((config.minmz, config.maxmz, config.mindt, config.maxdt), (99, 105, 1, 4))
        np.testing.assert_array_equal(x[:, 0], [100, 101, 102, 103])
        np.testing.assert_array_equal(y[0], [2, 3])
        smoothed = gaussian_filter(np.array([[0., 0.], [1., 1.], [5., 9.], [0., 0.]]), [0.5, 0.7])
        baseline = gaussian_filter(minimum_filter(smoothed, size=3), [2, 2])
        efficiency = -np.expm1(-1620 * (1 / x) ** 1.75)
        expected = np.maximum(smoothed - baseline, 0) / efficiency
        np.testing.assert_allclose(output, expected / expected.max())

    def test_processing_smooths_along_either_axis_alone(self):
        mz, drift = np.meshgrid(np.arange(99., 106.), np.arange(6.), indexing="ij")
        intensity = np.ones(mz.shape)
        intensity[3, 2] = 9
        for smooth in ((0, 0), (0.5, 0), (0, 0.5)):
            with self.subTest(smooth=smooth):
                config = UniDecConfig()
                config.minmz, config.maxmz, config.mindt, config.maxdt = None, None, -1, -1
                config.mzbins, config.subbuff, config.subbufdt, config.detectoreffva = 0, 0, 0, 0
                config.smooth, config.smoothdt = smooth
                output = im.process_data_2d(mz.ravel(), drift.ravel(), intensity.ravel(), config)[2]
                expected = im.smooth_2d(intensity[1:-1, 1:-1], *smooth) if any(smooth) else intensity[1:-1, 1:-1]
                np.testing.assert_allclose(output, expected / expected.max())


class TestIMCalibrations(unittest.TestCase):
    def test_twave_inverse_calibrations_include_mass_dependent_delay(self):
        config = UniDecConfig()
        config.gasmass, config.edc = 28., 40.
        mass, charge = np.array([980., 1960.]), np.array([2., 4.])
        reduced_mass = 1 / (1 / mass + 1 / config.gasmass)
        target_time = np.array([2., 3.])
        expected = target_time + 0.04 * np.sqrt(490.)
        cases = (
            (im.calc_twave_dt_log, 2., 0.5, np.exp(2 * np.log(target_time) + 0.5)),
            (im.calc_twave_dt_linear, 2., 0.5, 2 * target_time + 0.5),
            (im.calc_twave_dt_power, 2., 0.5, 2 * np.sqrt(target_time)),
        )
        for inverse, coefficient, exponent_or_offset, reduced_ccs in cases:
            with self.subTest(calibration=inverse.__name__):
                config.tcal1, config.tcal2 = coefficient, exponent_or_offset
                ccs = reduced_ccs * charge / np.sqrt(reduced_mass)
                np.testing.assert_allclose(inverse(mass, charge, ccs, config), expected)

    def test_linear_ccs_caches_constant_and_rejects_nonpositive_reduced_mass(self):
        config = UniDecConfig()
        config.temp, config.volt, config.driftlength = 25., 900., 0.25
        config.pressure, config.gasmass, config.tnaught = 760., 28., 0.7
        config.ccsconstant = 0
        mass, charge = np.array([1000., 2000.]), np.array([2., 4.])
        ccs = np.array([140., 210.])
        drift = im.calc_linear_dt(mass, charge, ccs, config)
        # Independent Mason-Schamp evaluation with these instrument settings.
        self.assertAlmostEqual(drift[0], 217.51935344243756, places=9)
        self.assertAlmostEqual(im.calc_linear_ccs(1000., 2., 2., config), 0.8394084619771658, places=12)
        np.testing.assert_allclose(im.calc_linear_ccs(mass, charge, drift, config), ccs)
        self.assertGreater(config.ccsconstant, 0)
        config.volt *= 2
        np.testing.assert_allclose(im.calc_linear_ccs(mass, charge, drift, config), ccs)
        self.assertEqual(im.calc_linear_ccs(0., 2., 3., config), 0)

    def test_native_ccs_selects_gas_specific_calibration(self):
        np.testing.assert_allclose(im.calc_native_ccs(1000., 4.), 4.06739 * 1000 ** 0.629424)
        np.testing.assert_allclose(im.calc_native_ccs(1000., 28.), 5.33111 * 1000 ** 0.613072)
