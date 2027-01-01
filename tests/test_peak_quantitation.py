import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from unittest.mock import Mock

import numpy as np

from unidec import tools
from unidec.engine import UniDec
from unidec.modules import MassFitter, peakstructure
from unidec.modules.unidecstructure import UniDecConfig


class TestPeakIntegrationAndNormalization(unittest.TestCase):
    def test_rectangular_areas_and_overlapping_windows(self):
        data = np.column_stack((np.arange(7.0), np.ones(7)))
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[2.0, 1.0], [4.0, 1.0]])
        peaks.integrate(data, lb=-1.0, ub=2.0)
        np.testing.assert_array_equal(peaks.areas, [2.0, 2.0])
        self.assertEqual(peaks.peaks[0].integralrange, [1.0, 4.0])
        self.assertEqual(peaks.peaks[1].integralrange, [3.0, 6.0])

    def test_zero_zero_uses_peak_height(self):
        data = np.column_stack((np.arange(5.0), np.ones(5)))
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[2.0, 7.0]])

        peaks.integrate(data, lb=0.0, ub=0.0)

        self.assertEqual(peaks.peaks[0].integral, 7.0)
        self.assertEqual(peaks.peaks[0].integralrange, [])
        np.testing.assert_array_equal(peaks.areas, [7.0])

    def test_automatic_explicit_and_invalid_integration_bounds(self):
        config = UniDecConfig()
        config.peakwindow = 5.0
        self.assertEqual(config.resolved_integration_bounds(), (-5.0, 5.0))

        config.integratelb = None
        config.integrateub = 3.0
        self.assertEqual(config.resolved_integration_bounds(), (-5.0, 3.0))

        config.integratelb = -1.0
        config.integrateub = 2.0
        self.assertEqual(config.resolved_integration_bounds(), (-1.0, 2.0))

        # Only legacy file import maps (-1, -1) to automatic bounds.
        config.integratelb = -1.0
        config.integrateub = -1.0
        with self.assertRaisesRegex(ValueError, "less than upper"):
            config.resolved_integration_bounds()
        self.assertEqual((config.integratelb, config.integrateub), (-1.0, -1.0))

        config.integratelb = 0.0
        config.integrateub = 0.0
        self.assertIsNone(config.resolved_integration_bounds())

        for lower, upper in ((2.0, 1.0), (1.0, 1.0), (np.nan, 2.0)):
            with self.subTest(lower=lower, upper=upper):
                config.integratelb = lower
                config.integrateub = upper
                with self.assertRaises(ValueError):
                    config.resolved_integration_bounds()

    def test_engine_zero_zero_autointegration_uses_height(self):
        engine = UniDec(silent=True)
        engine.config.peaknorm = 0
        engine.config.integratelb = 0.0
        engine.config.integrateub = 0.0
        engine.data.massdat = np.array([[9.0, 1.0], [10.0, 4.0], [11.0, 1.0]])
        engine.pks = peakstructure.Peaks()
        engine.pks.add_peaks([[10.0, 4.0]])

        engine.autointegrate()

        peak = engine.pks.peaks[0]
        self.assertEqual(peak.integral, peak.height)
        self.assertEqual(peak.integral, 4.0)
        self.assertEqual(peak.integralrange, [])

    def test_all_peak_normalization_modes(self):
        expected = {
            0: ([1.0, 2.0], [2.0, 4.0]),
            1: ([50.0, 100.0], [50.0, 100.0]),
            2: ([100.0 / 3.0, 200.0 / 3.0], [100.0 / 3.0, 200.0 / 3.0]),
        }
        for mode, (heights, integrals) in expected.items():
            with self.subTest(mode=mode):
                engine = UniDec(silent=True)
                engine.pks = peakstructure.Peaks()
                engine.pks.add_peaks([[100.0, 1.0], [200.0, 2.0]])
                engine.pks.peaks[0].integral = 2.0
                engine.pks.peaks[1].integral = 4.0
                engine.config.peaknorm = mode
                engine.normalize_peaks()
                np.testing.assert_allclose([p.height for p in engine.pks.peaks], heights)
                np.testing.assert_allclose([p.integral for p in engine.pks.peaks], integrals)


class TestOxidationQuantitation(unittest.TestCase):
    def setUp(self):
        self.engine = UniDec(silent=True)
        self.engine.pks.add_peaks([[116.0, 4.0], [200.0, 100.0], [100.0, 8.0], [132.0, 2.0]])
        self.engine.pks.peaks[1].ignore = 1
        self.engine.data.massdat = np.array([
            [98, 0], [99, 0], [100, 8], [101, 0], [102, 30],
            [114, 0], [115, 4], [116, 4], [117, 4], [118, 30],
            [130, 0], [131, 0], [132, 2], [133, 0], [134, 30],
            [146, 0], [147, 0], [148, 0], [149, 0], [150, 30],
            [200, 100],
        ], dtype=float)

    def test_zero_bounds_use_heights_at_16_da_steps_from_the_tallest_included_peak(self):
        self.engine.config.integratelb = 0
        self.engine.config.integrateub = 0

        # Heights 8, 4, 2, and 0 give (4 + 2*2) / 14 oxidations per molecule.
        np.testing.assert_allclose(self.engine.oxidation_analysis(), [1, 0.5, 0.25, 0, 4 / 7])

    def test_integration_uses_areas_and_excludes_the_upper_boundary(self):
        self.engine.config.integratelb = -2
        self.engine.config.integrateub = 2

        # Unit-spaced trapezoids give areas 8, 10, 2, and 0. The signal
        # at each upper bound lies outside the integration window.
        np.testing.assert_allclose(self.engine.oxidation_analysis(), [0.8, 1, 0.2, 0, 0.7])


class TestOligomerMatchQuantitation(unittest.TestCase):
    def setUp(self):
        self.engine = UniDec(silent=True)
        self.engine.pks.add_peaks([[48.0, 12.0], [80.0, 6.0], [96.0, 9.0]])
        self.engine.config.oligomerlist = np.array([
            [0, 16, 0, 3, "A"],
            [0, 16, 2, 4, "B"],
        ], dtype=object)
        # The second column contains counts above B's minimum count of two.
        self.engine.altindexes = [
            np.array([[1, 0], [0, 1]]),
            np.array([[2, 1], [1, 2]]),
            np.array([[2, 2]]),
        ]
        self.engine.matchcounts = np.array([2, 2, 1])
        # match() returns full counts, with the minimum already included.
        self.engine.matchindexes = np.array([[0, 3], [2, 3], [2, 4]])

    def test_equal_splits_conserve_intensity_and_support_each_normalization(self):
        for normmode, expected in (
            (0, [6, 9, 12]),
            (1, [2 / 9, 1 / 3, 4 / 9]),
            (2, [0.5, 0.75, 1]),
        ):
            with self.subTest(normmode=normmode):
                totals, per_peak = self.engine.get_summed_match_intensities(1, normmode=normmode, get_2d=True)
                np.testing.assert_array_equal(totals[:, 0], [2, 3, 4])
                np.testing.assert_allclose(totals[:, 1], expected)
                np.testing.assert_allclose(per_peak, np.array([[6, 0, 0], [6, 3, 0], [0, 3, 9]]) / 9)

    def test_probabilities_are_normalized_per_peak_and_missing_counts_get_no_signal(self):
        # Peak one contributes 3 to B=2 and 9 to B=3. Peak two
        # contributes all 6 to B=3.
        # The final peak matches only B=4, which has no compatible weight.
        probabilities = np.array([[3, 3], [2, 1]])
        totals, per_peak = self.engine.get_summed_match_intensities(1, probarray=probabilities, get_2d=True)

        np.testing.assert_array_equal(totals, [[2, 3], [3, 15], [4, 0]])
        np.testing.assert_allclose(per_peak, np.array([[3, 0, 0], [9, 6, 0], [0, 0, 0]]) / 9)

    def test_zero_compatible_weights_return_zero_totals_and_per_peak_values(self):
        probabilities = np.array([[2, 0], [3, 0], [4, 0]])
        totals, per_peak = self.engine.get_summed_match_intensities(1, probarray=probabilities, get_2d=True)

        np.testing.assert_array_equal(totals, [[2, 0], [3, 0], [4, 0]])
        np.testing.assert_array_equal(per_peak, np.zeros((3, 3)))

    def test_primary_only_uses_full_peak_heights(self):
        totals = self.engine.get_summed_match_intensities(1, alts=False)
        totals_with_detail, per_peak = self.engine.get_summed_match_intensities(1, alts=False, get_2d=True)

        np.testing.assert_array_equal(totals, [[3, 18], [4, 9]])
        np.testing.assert_array_equal(totals_with_detail, totals)
        np.testing.assert_array_equal(per_peak, [[1, 0.5, 0], [0, 0, 0.75]])

    def test_primary_only_reports_the_counts_found_by_match(self):
        # Two and three copies of B weigh 32 and 48. Nothing matches 200.
        self.engine.pks = type(self.engine.pks)()
        self.engine.pks.add_peaks([[32.0, 12.0], [48.0, 6.0], [200.0, 9.0]])
        self.engine.match(tolerance=1)
        np.testing.assert_array_equal(self.engine.matchindexes[:, 1], [2, 3, 0])
        totals = self.engine.get_summed_match_intensities(1, alts=False)
        np.testing.assert_array_equal(totals, [[0, 9], [2, 12], [3, 6]])


class TestPeakLinearRegression(unittest.TestCase):
    def setUp(self):
        self.engine = UniDec(silent=True)
        self.engine.config.molig = 100.0

    def test_fit_weights_by_squared_height_and_excludes_ignored_peaks(self):
        self.engine.pks.add_peaks([[112, 2], [217, 1], [312, 2], [380, 100]])
        self.engine.pks.peaks[-1].ignore = 1

        fit, rsquared = self.engine.linear_regression_peaks()

        # The squared weights in the objective are 16, 1, 16. The
        # middle peak is 5 Da high, shifting the intercept by 5/33 Da.
        shift = 5 / 33
        np.testing.assert_allclose(fit, [100, 12 + shift])
        sse = 2 * shift**2 + (5 - shift)**2
        self.assertAlmostEqual(rsquared, 1 - sse / (20_000 + 50 / 3))

    def test_refits_after_dropping_a_low_intensity_outlier(self):
        self.engine.pks.add_peaks([[112, 10], [212, 10], [245, 1], [312, 10], [412, 10]])

        fit, rsquared = self.engine.linear_regression_peaks()

        np.testing.assert_allclose(fit, [100, 12])
        self.assertAlmostEqual(rsquared, 1)

    def test_refit_r_squared_uses_inlier_masses(self):
        self.engine.pks.add_peaks([[112, 10], [216, 10], [245, 1], [312, 10], [412, 10]])
        fit, rsquared = self.engine.linear_regression_peaks()
        expected_masses = np.array([112, 216, 312, 412])
        np.testing.assert_allclose(fit, [99.6, 14])
        residuals = expected_masses - (99.6 * np.arange(1, 5) + 14)
        self.assertAlmostEqual(rsquared, 1 - (residuals ** 2).sum() / ((expected_masses - 263.) ** 2).sum())

    def test_all_outliers_keep_the_initial_fit_when_refit_is_underdetermined(self):
        self.engine.pks.add_peaks([[100, 2], [240, 2], [260, 2], [400, 2]])
        fit, rsquared = self.engine.linear_regression_peaks()
        np.testing.assert_allclose(fit, [92, 20])
        self.assertAlmostEqual(rsquared, 1 - 2 * (12**2 + 36**2) / 45200)

    def test_leftover_mass_does_not_change_the_repeat_mass(self):
        self.engine.config.molig = 760
        errors = np.array([3, -4, 2, -3, 1])
        for leftover, intercept in ((0, 0), (370, 370), (390, -370), (600, -160)):
            with self.subTest(leftover=leftover):
                self.engine.pks = peakstructure.Peaks()
                self.engine.pks.add_peaks(np.column_stack((np.arange(5, 10) * 760 + leftover + errors, [1, 2, 3, 2, 1])))
                fit, _ = self.engine.linear_regression_peaks()
                np.testing.assert_allclose(fit, [760, intercept], atol=8)
                self.assertAlmostEqual(fit[0], 760, delta=1)

    def test_repeats_are_counted_from_the_tallest_peak(self):
        masses = [160, 300, 416]  # The last count depends on which peak the others are compared with
        np.testing.assert_array_equal(tools.count_repeats(masses, [1, 9, 3], 100), [2, 3, 4])
        np.testing.assert_array_equal(tools.count_repeats(masses, [9, 1, 3], 100), [2, 3, 5])

    def test_missing_repeat_mass_returns_zero_fit(self):
        self.engine.config.molig = 0
        self.engine.pks.add_peaks([[112, 2], [212, 3]])

        self.assertEqual(self.engine.linear_regression_peaks(), ([0, 0], 0))

    def test_configured_repeat_mass_with_no_included_peaks_reports_no_fit(self):
        self.engine.pks.add_peaks([[112, 2]])
        self.engine.pks.peaks[0].ignore = 1

        with redirect_stdout(StringIO()) as output:
            self.assertEqual(self.engine.linear_regression_peaks(), ([0, 0], 0))
        self.assertIn("No included peaks", output.getvalue())

    def test_too_few_usable_repeat_counts_report_no_fit(self):
        for peaks in ([[112, 2]], [[12, 2]], [[112, 0], [212, 0]], [[112, 2], [212, 0]], [[112, 2], [113, 2]]):
            with self.subTest(peaks=peaks):
                self.engine.pks = peakstructure.Peaks()
                self.engine.pks.add_peaks(peaks)
                with redirect_stdout(StringIO()) as output:
                    self.assertEqual(self.engine.linear_regression_peaks(), ([0, 0], 0))
                self.assertIn("at least two", output.getvalue())


class TestFwhmAndFitting(unittest.TestCase):
    def test_symmetric_triangular_peak_has_known_fwhm_and_centroid(self):
        data = np.array([[0.0, 0.0], [1.0, 2.0], [2.0, 4.0], [3.0, 2.0], [4.0, 0.0]])
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[2.0, 4.0]])
        tools.peaks_error_FWHM(peaks, data)
        peak = peaks.peaks[0]
        self.assertEqual(peak.errorFWHM, 2.0)
        self.assertEqual(peak.intervalFWHM, [1.0, 3.0])
        self.assertEqual(peak.centroid, 2.0)
        self.assertFalse(peak.badFWHM)

    def test_asymmetric_width_caps_longer_side_and_updates_collection(self):
        data = np.array([[-9, 0], [-2, 8], [0, 10], [1, 5], [2, 0]], dtype=float)
        for direction, bounds in ((1, [-3, 1]), (-1, [-1, 3])):
            with self.subTest(direction=direction):
                spectrum = data.copy()
                spectrum[:, 0] *= direction
                if direction == -1:
                    spectrum = spectrum[::-1]
                peaks = peakstructure.Peaks()
                peaks.add_peaks([[0, 2]])
                tools.peaks_error_FWHM(peaks, spectrum)

                peak = peaks.peaks[0]
                self.assertTrue(peak.badFWHM)
                self.assertEqual(peak.intervalFWHM, bounds)
                self.assertEqual(peak.errorFWHM, 4)
                self.assertAlmostEqual(peak.centroid, -direction * 16 / 18)
                np.testing.assert_array_equal(peaks.fwhms, [4])
                np.testing.assert_allclose(peaks.centroids, [-direction * 16 / 18])

    def test_fwhm_stops_at_sampled_edges_when_signal_stays_above_threshold(self):
        data = np.array([[0.0, 7.0], [1.0, 9.0], [2.0, 8.0]])
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[1.0, 9.0]])
        tools.peaks_error_FWHM(peaks, data)

        peak = peaks.peaks[0]
        self.assertEqual(peak.intervalFWHM, [0.0, 2.0])
        self.assertEqual(peak.errorFWHM, 2.0)
        self.assertEqual(peak.centroid, 1.0)
        self.assertFalse(peak.badFWHM)

    def test_mass_fitter_initial_guesses(self):
        data = np.array([[10.0, 4.0], [20.0, 6.0]])
        for options, widths in (((), [500.0, 500.0]), (("microguess",), [0.1, 10.0])):
            with self.subTest(options=options):
                fitter = MassFitter.MassFitter(data, data, 0, *options)
                np.testing.assert_array_equal(fitter.initguess, [[10.0, widths[0], 4.0],
                                                                [20.0, widths[1], 6.0]])

        guesses = np.array([[10.0, 2.0, 5.0, 0.5, 4.0], [20.0, 3.0, 6.0, 1.0, 6.0]])
        fitter = MassFitter.MassFitter(data, guesses, 0)
        expected = [[10.0, 2.0, 8.0 * np.sqrt(2 * np.pi)], [20.0, 3.0, 18.0 * np.sqrt(2 * np.pi)]]
        np.testing.assert_allclose(fitter.initguess, expected)

    def test_two_gaussian_fit_recovers_centers_widths_and_areas(self):
        x = np.linspace(-8.0, 8.0, 321)
        expected = np.array([[2.0, 1.5, 2.0], [-2.0, 1.0, 3.0]])
        y = np.zeros_like(x)
        for center, fwhm, area in expected:
            sigma = fwhm / np.sqrt(8.0 * np.log(2.0))
            y += area / (sigma * np.sqrt(2.0 * np.pi)) * np.exp(-0.5 * ((x - center) / sigma) ** 2)
        fitter = MassFitter.MassFitter(
            np.column_stack((x, y)), np.array([[2.2, 2.0], [-1.8, 3.0]]), 0, "smallguess"
        )
        for options, expected_rows in (((), expected), (("sort",), expected[::-1])):
            with self.subTest(options=options):
                fit_data, parameters = fitter.perform_fit(*options)
                np.testing.assert_allclose(parameters, expected_rows, atol=1e-5)
                np.testing.assert_allclose(fit_data, y, atol=1e-6)

    def test_mass_model_uses_the_peak_area_and_preserves_zero_model(self):
        data = np.array([[-1.0, 1.0], [0.0, 8.0], [1.0, 1.0]])
        peak = np.array([[0.0, 2.0, 1.0]])
        height = np.sqrt(np.log(2.0) / np.pi)  # Unit-area Gaussian with a FWHM of 2
        model = MassFitter.make_mass_list(data, peak, 0, peak)
        np.testing.assert_allclose(model, [height / 2, height, height / 2])

        zero_area = np.array([[0.0, 2.0, 0.0]])
        zero_model = MassFitter.make_mass_list(data, zero_area, 0, peak)
        np.testing.assert_array_equal(zero_model, [0.0, 0.0, 0.0])

    def test_mass_model_penalizes_negative_area(self):
        data = np.array([[-1.0, 1.0], [0.0, 8.0], [1.0, 1.0]])
        peak = np.array([[0.0, 2.0, 1.0]])
        positive = MassFitter.make_mass_list(data, peak, 0, peak)
        negative_area = np.array([[0.0, 2.0, -1.0]])
        penalized = MassFitter.make_mass_list(data, negative_area, 0, peak)
        np.testing.assert_allclose(penalized, -0.1 * positive)

    def test_charge_state_mass_uncertainty_has_known_weighted_standard_deviation(self):
        massdat = np.column_stack((np.arange(8.0, 13.0), np.ones(5)))
        charge_grid = np.array(
            [
                [0.0, 0.0],
                [1.0, 0.0],
                [0.0, 0.0],
                [0.0, 3.0],
                [0.0, 0.0],
            ]
        )
        peaks = peakstructure.Peaks()
        peaks.add_peaks([[10.0, 1.0]])
        peaks.peaks[0].errorFWHM = 1.0

        tools.peaks_error_mean(
            peaks,
            charge_grid.ravel(),
            np.array([1.0, 2.0]),
            massdat,
            SimpleNamespace(peakwindow=10.0),
        )

        peak = peaks.peaks[0]
        np.testing.assert_array_equal(peak.errormasses, [9.0, 11.0])
        np.testing.assert_array_equal(peak.errorints, [1.0, 3.0])
        self.assertAlmostEqual(peak.errormean, np.sqrt(0.75), places=12)


class TestPeakFilteringAndExport(unittest.TestCase):
    def test_filter_cutoff_is_strict(self):
        engine = UniDec(silent=True)
        engine.pks = peakstructure.Peaks()
        engine.pks.add_peaks([[100.0, 1.0], [200.0, 2.0], [300.0, 3.0]])
        for peak, score in zip(engine.pks.peaks, [0.39, 0.40, 0.41]):
            peak.dscore = score
        engine.pick_peaks = Mock()
        engine.dscore = Mock()
        engine.setup_peaks = Mock()
        engine.filter_peaks(minscore=0.40)
        np.testing.assert_array_equal(engine.setup_peaks.call_args.args[0], [[300.0, 3.0]])

    def test_peak_parameter_export_columns_and_values(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = UniDec(silent=True)
            engine.config.outfname = str(Path(directory, "result"))
            engine.config.batchflag = 1
            engine.config.peaknorm = 0
            engine.config.integratelb = -1.0
            engine.config.integrateub = 2.0
            engine.config.mzsig = 0.5
            engine.data.massdat = np.column_stack((np.arange(7.0), np.ones(7)))
            engine.data.ztab = np.array([1.0, 2.0])
            engine.pks = peakstructure.Peaks()
            engine.pks.add_peaks([[2.0, 3.0]])
            peak = engine.pks.peaks[0]
            peak.mztab = np.array([[10.0, 1.0], [11.0, 3.0]])
            peak.centroid = 2.0
            peak.errorFWHM = 2.0
            peak.errormean = 0.25
            peak.dscore = 0.8

            engine.export_params(silent=True)

            exported = np.atleast_2d(np.loadtxt(engine.config.outfname + "_peakparam.dat"))
            self.assertEqual(exported.shape, (1, 10))
            expected = [2.0, 0.875, 1.75, np.sqrt(0.1875), 3.0, 2.0, 2.0, 2.0, 0.25, 0.8]
            np.testing.assert_allclose(exported[0], expected, rtol=1e-5, atol=1e-5)

    def test_postfit_export_uses_fit_width_area_fraction_and_replicate_error(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = UniDec(silent=True)
            engine.config.outfname = str(Path(directory, "postfit"))
            engine.config.batchflag = 1
            engine.config.peaknorm = 0
            engine.config.integratelb = -1.0
            engine.config.integrateub = 1.0
            engine.config.mzsig = 0.5
            engine.data.massdat = np.column_stack((np.arange(5.0), np.ones(5)))
            engine.data.ztab = np.array([1.0, 2.0])
            engine.pks = peakstructure.Peaks()
            engine.pks.add_peaks([[2.0, 3.0]])
            peak = engine.pks.peaks[0]
            peak.mztab = np.array([[10.0, 1.0], [11.0, 3.0]])
            peak.centroid = 2.0
            peak.errorFWHM = 1.5
            peak.errorreplicate = 0.4
            peak.dscore = 0.8
            engine.massfit = np.array([[2.0, 1.2, 5.0]])

            engine.export_params(e="PostFit", silent=True)

            header = Path(engine.config.outfname + "_peakparam.dat").read_text().splitlines()[0]
            self.assertEqual(header.lstrip("# ").split(), [
                "Mass", "MassStdGuess", "AvgCharge", "StdDevCharge", "HeightFraction",
                "FitFWHM", "FitAreaFraction", "MassCentroid", "MassFWHM",
                "MassErrorReplicate", "DScore",
            ])
            exported = np.atleast_2d(np.loadtxt(engine.config.outfname + "_peakparam.dat"))
            self.assertEqual(exported.shape, (1, 11))
            expected = [
                2.0,
                0.875,
                1.75,
                np.sqrt(0.1875),
                1.0,
                1.2,
                1.0,
                2.0,
                1.5,
                0.4,
                0.8,
            ]
            np.testing.assert_allclose(exported[0], expected, rtol=1e-5, atol=1e-5)


class TestChargeStatePeakReporting(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.engine = UniDec(ignore_args=True)
        self.engine.config.outfname = str(Path(directory.name, "result"))
        self.output_path = Path(directory.name, "result_chargepeaks.txt")
        self.engine.data.ztab = np.array([2, 4, 6])
        # Two m/z bins, each with three charge-state intensities.
        self.engine.data.mzgrid = np.array([
            [100, 2, 1], [100, 4, 2], [100, 6, 0],
            [101, 2, 3], [101, 4, 6], [101, 6, 4],
        ], dtype=float)

    def test_reports_and_exports_charge_totals_in_each_normalization_mode(self):
        for mode, heights in ((0, [4, 8, 4]), (1, [50, 100, 50]), (2, [25, 50, 25])):
            with self.subTest(peaknorm=mode):
                self.engine.config.peaknorm = mode
                self.engine.pks.add_peaks([[1234, 10]])
                expected = np.column_stack(([2, 4, 6], heights))

                np.testing.assert_array_equal(self.engine.get_charge_peaks(), expected)

                np.testing.assert_array_equal(np.loadtxt(self.output_path), expected)
                np.testing.assert_array_equal(self.engine.pks.masses, [2, 4, 6])
                np.testing.assert_array_equal(self.engine.pks.heights, heights)
                peaks = self.engine.pks.peaks
                self.assertEqual([peak.label for peak in peaks], ["2", "4", "6"])
                np.testing.assert_array_equal([peak.stickdat for peak in peaks], [[1, 3], [2, 6], [0, 4]])

    def test_missing_grid_preserves_mass_peaks_and_skips_export(self):
        self.engine.data.mzgrid = np.empty((0, 3))
        self.engine.pks.add_peaks([[1234, 10]])
        mass_peaks = self.engine.pks

        self.assertIsNone(self.engine.get_charge_peaks())

        self.assertIs(self.engine.pks, mass_peaks)
        self.assertFalse(self.output_path.exists())

    def test_zero_signal_stays_zero_with_normalization(self):
        self.engine.data.mzgrid[:, 2] = 0
        expected = [[2, 0], [4, 0], [6, 0]]
        for mode in (1, 2):
            with self.subTest(peaknorm=mode):
                self.engine.config.peaknorm = mode
                with np.errstate(divide="raise", invalid="raise"):
                    np.testing.assert_array_equal(self.engine.get_charge_peaks(), expected)
                np.testing.assert_array_equal(np.loadtxt(self.output_path), expected)


class TestPeakScoreComponents(unittest.TestCase):
    def test_mzstack_uses_one_dimensional_fit_data_for_uniqueness_score(self):
        engine = UniDec(silent=True)
        engine.config = SimpleNamespace(massbins=1.0, adductmass=0.0, orbimode=0)
        engine.data = SimpleNamespace(
            data2=np.array([[4.0, 9.0], [5.0, 9.0], [6.0, 9.0]]),
            fitdat=np.array([1.0, 2.0, 3.0]),
            ztab=np.array([1.0]),
            mzgrid=np.array([[4.0, 1.0, 1.0], [5.0, 1.0, 2.0], [6.0, 1.0, 3.0]]),
        )
        engine.pks = peakstructure.Peaks()
        engine.pks.add_peaks([[5.0, 2.0]])
        peak = engine.pks.peaks[0]
        peak.intervalFWHM = [4.0, 6.0]

        with patch.object(engine, "get_mzstack", wraps=engine.get_mzstack) as get_mzstack:
            engine.pks_uscore(xfwhm=1)

        get_mzstack.assert_called_once_with(xfwhm=1, fitdat=True)
        np.testing.assert_allclose(np.asarray(peak.mzstack[0][:, 1], dtype=float), engine.data.fitdat)
        self.assertEqual(peak.uscore, 1.0)

        engine.pks_uscore(xfwhm=1, uscore_fitdat=False)
        np.testing.assert_allclose(np.asarray(peak.mzstack[0][:, 1], dtype=float), engine.data.data2[:, 1])

    def test_hand_computable_score_components_and_combined_score(self):
        engine = UniDec(silent=True)
        engine.config = SimpleNamespace(
            massbins=1.0,
            adductmass=1.0,
            orbimode=0,
            error=0.8,
        )
        engine.data = SimpleNamespace(
            ztab=np.array([1.0, 2.0]),
            massdat=np.array([[9.0, 0.5], [10.0, 2.0], [11.0, 0.5]]),
        )
        engine.pks = peakstructure.Peaks()
        engine.pks.add_peaks([[10.0, 2.0]])
        peak = engine.pks.peaks[0]
        peak.intervalFWHM = [9.0, 11.0]
        peak.badFWHM = False
        peak.zstack = np.array(
            [
                [9.0, 10.0],
                [1.0, 1.0],
                [2.0, 2.0],
            ]
        )
        peak.mzstack = np.array(
            [
                np.array([[1.0, 1.0, 1.0], [2.0, 1.0, 1.0]]),
                np.array([[1.0, 2.0, 1.0], [2.0, 2.0, 1.0]]),
            ],
            dtype=object,
        )

        with (
            patch.object(engine, "get_zstack"),
            patch.object(engine, "get_mzstack"),
        ):
            engine.pks_mscore()
            engine.pks_uscore(power=1)
            engine.pks_csscore()
            engine.pks_fscore()
            self.assertEqual(peak.mscore, 1.0)
            self.assertEqual(peak.uscore, 0.75)
            self.assertEqual(peak.cs_score, 1.0)
            self.assertEqual(peak.fscore, 1.0)

            engine.dscore(power=1)

        self.assertEqual(peak.dscore, 0.75)
        self.assertEqual(peak.lscore, 0.75)
        self.assertAlmostEqual(engine.pks.uniscore, 0.6, places=12)

    def test_all_zero_evidence_produces_finite_zero_scores(self):
        """A picked location without mass, m/z, charge, or height evidence scores zero."""
        engine = UniDec(silent=True)
        engine.config = SimpleNamespace(
            massbins=1.0,
            adductmass=0.0,
            orbimode=0,
            error=1.0,
        )
        engine.data = SimpleNamespace(
            ztab=np.array([1.0, 2.0]),
            massdat=np.array([[9.0, 0.0], [10.0, 0.0], [11.0, 0.0]]),
            massgrid=np.zeros(6),
            data2=np.array([[4.0, 0.0], [5.0, 0.0], [6.0, 0.0]]),
            fitdat=np.zeros(3),
            mzgrid=np.array([
                [4.0, 1.0, 1.0], [4.0, 2.0, 1.0],
                [5.0, 1.0, 1.0], [5.0, 2.0, 1.0],
                [6.0, 1.0, 1.0], [6.0, 2.0, 1.0],
            ]),
        )
        engine.pks = peakstructure.Peaks()
        engine.pks.add_peaks([[10.0, 0.0]])
        peak = engine.pks.peaks[0]
        peak.intervalFWHM = [9.0, 11.0]

        engine.dscore()

        np.testing.assert_array_equal(peak.mdist[:, 1], 0)
        np.testing.assert_array_equal(peak.zdist[:, 1], 0)
        scores = np.array([
            peak.mscore, peak.uscore, peak.cs_score, peak.fscore,
            peak.lscore, peak.dscore, engine.pks.uniscore,
        ])
        self.assertTrue(np.isfinite(scores).all())
        np.testing.assert_array_equal(scores, 0)

    def test_asymmetric_bad_fwhm_applies_minimum_penalty(self):
        engine = UniDec(silent=True)
        engine.config = SimpleNamespace(massbins=1.0)
        engine.data = SimpleNamespace(
            massdat=np.array(
                [
                    [6.0, 1.5],
                    [7.0, 1.5],
                    [8.0, 1.8],
                    [9.0, 1.9],
                    [10.0, 2.0],
                    [11.0, 1.0],
                ]
            )
        )
        engine.pks = peakstructure.Peaks()
        engine.pks.add_peaks([[10.0, 2.0]])
        peak = engine.pks.peaks[0]
        peak.intervalFWHM = [7.0, 11.0]
        peak.badFWHM = True

        engine.pks_fscore()

        self.assertEqual(peak.fscore, 0.5)

        # Reflect the same peak to check the other asymmetric shoulder.
        engine.data.massdat = engine.data.massdat[::-1].copy()
        engine.data.massdat[:, 0] = 20 - engine.data.massdat[:, 0]
        peak.intervalFWHM = [9., 13.]
        engine.pks_fscore()
        self.assertEqual(peak.fscore, 0.5)

    def test_fwhm_penalties_for_neighbors_on_both_sides(self):
        for intensities, expected in (([0, 1, 1.5, 2, 1.25, 0.5, 0], 0.375),
                                      ([0, 0.25, 0.5, 2, 0.5, 0.25, 0], 1)):
            with self.subTest(intensities=intensities):
                engine = UniDec(silent=True)
                engine.config.massbins = 1
                engine.data.massdat = np.column_stack((np.arange(7., 14.), intensities))
                engine.pks.add_peaks([[9, intensities[2]], [10, 2], [11, intensities[4]]])
                for peak in engine.pks.peaks:
                    peak.badFWHM = False
                    peak.intervalFWHM = [peak.mass, peak.mass]
                engine.pks.peaks[1].intervalFWHM = [8, 12]
                engine.pks_fscore()
                self.assertEqual(engine.pks.peaks[1].fscore, expected)


if __name__ == "__main__":
    unittest.main()
