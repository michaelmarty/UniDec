import contextlib
import io
from math import factorial
import unittest
import warnings
from unittest.mock import patch

import numpy as np
from matplotlib import pyplot as plt
from numpy.testing import assert_allclose
from scipy.optimize import OptimizeWarning

from unidec.modules import fitting
from unidec.modules.isolated_packages import MD_Fitter


class TestMassDefectFitting(unittest.TestCase):
    @staticmethod
    def spectrum(center=0.32, width=0.04):
        x = np.linspace(0., 1., 201)
        y = 2. + 5. * np.exp(-4 * np.log(2) * ((x - center) / width) ** 2)
        return np.column_stack((x, y))

    def test_model_penalizes_excess_shift_and_negative_amplitudes(self):
        data = self.spectrum()
        peak = np.array([0.32, 0.04, 2.])
        expected = MD_Fitter.make_mass_list(data, peak, 0, [0.32])
        self.assertAlmostEqual(expected.max(), 7.)
        assert_allclose(MD_Fitter.make_mass_list(data, peak, 0, [0.31], maxshift=0.02), expected)
        assert_allclose(MD_Fitter.make_mass_list(data, peak, 0, [0.28], maxshift=0.02), expected / 10.)
        negative = np.array([peak, [0.70, 0.04, -1.]])
        self.assertAlmostEqual(MD_Fitter.make_mass_list(data, negative, 0, [0.32, 0.70]).max(), 0.7)
        assert_allclose(MD_Fitter.make_mass_list(data, np.empty((0, 3)), 0, []), 0.)

        residuals = MD_Fitter.error_function(peak, data, 0, [0.32], 3, None)
        assert_allclose(residuals, (data[:, 1] - expected) ** 2)
        self.assertAlmostEqual(MD_Fitter.error_function2(peak, data, 0, [0.32], 3, None), residuals.sum())

    def test_fit_recovers_gaussian_center_and_width_with_automatic_shift(self):
        data = self.spectrum()
        with contextlib.redirect_stdout(io.StringIO()) as console:
            params, fitted = MD_Fitter.MD_Fitter(data, [0.30], maxshift=0.05, widthguess=0.05)
        self.assertIn("Guess for shift:", console.getvalue())
        assert_allclose(params[0, :2], [0.32, 0.04], atol=1e-4)
        assert_allclose(fitted, data[:, 1], atol=1e-4)

    def test_excessive_auto_shift_uses_unshifted_centers_and_selects_best_trial(self):
        data = self.spectrum(center=0.52)
        trials = [
            np.array([[0.52, 0.06, 1.]]),
            np.array([[0.52, 0.04, 1.]]),
            np.array([[0.52, 0.05, 1.]]),
        ]
        with (
            patch.object(MD_Fitter, "least_squares_minimize", side_effect=trials) as fit,
            contextlib.redirect_stdout(io.StringIO()) as console,
        ):
            params, fitted = MD_Fitter.MD_Fitter(data, [0.30], maxshift=0.05, widthguess=0.04)
        self.assertIn("Shift Guess too High", console.getvalue())
        assert_allclose([entry.args[1][:2] for entry in fit.call_args_list],
                        [[0.30, 0.03], [0.30, 0.04], [0.30, 0.05]])
        assert_allclose(params, trials[1])
        assert_allclose(fitted, data[:, 1], atol=1e-4)

    def test_flat_data_has_zero_peak_areas_and_requires_mass_defects(self):
        data = np.column_stack((np.linspace(0., 1., 21), np.full(21, 6.)))
        for defects in (None, []):
            with self.subTest(defects=defects), self.assertRaisesRegex(ValueError, "at least one mass defect"):
                MD_Fitter.MD_Fitter(data, defects)
        with np.errstate(divide="raise", invalid="raise"):
            fit, fitted = MD_Fitter.MD_Fitter(data, [0.3, 0.7], widthguess=0.04)
        assert_allclose(fit, [[0.3, 0.04, 0.], [0.7, 0.04, 0.]])
        assert_allclose(fitted, np.zeros(len(data)))

    def test_explicit_shift_and_component_plot(self):
        data = self.spectrum()
        with contextlib.redirect_stdout(io.StringIO()):
            fit, _ = MD_Fitter.MD_Fitter(data.copy(), [0.30], shiftguess=0.02)
        assert_allclose(fit[0, :2], [0.32, 0.04], atol=1e-4)
        figure = plt.figure()
        self.addCleanup(plt.close, figure)
        with patch.object(plt, "show") as show, contextlib.redirect_stdout(io.StringIO()):
            MD_Fitter.MD_Fitter(data.copy(), [0.30], plot=True)
        show.assert_called_once_with()
        curves, areas = figure.axes
        self.assertEqual(len(curves.lines), 3)
        self.assertEqual(len(areas.patches), 1)
        assert_allclose(curves.lines[0].get_ydata(), curves.lines[1].get_ydata(), atol=1e-4)


class TestFitting(unittest.TestCase):
    def test_peak_profiles_normalization_and_limits(self):
        x = np.array([-1., 0., 1.])
        assert_allclose(fitting.ndis(x, 0, 2, a=6), [3, 6, 3], rtol=1e-6)
        assert_allclose(fitting.ldis(x, 0, 2, a=6), [3, 6, 3])
        assert_allclose(fitting.splitdis(x, 0, 2, a=6), [3, 6, 3])
        assert_allclose(fitting.splitdis(np.array([-1, 0, 2]), 0, 2), [0.5, 1, 0.2])
        self.assertAlmostEqual(fitting.splitdis(0., 0, 2), 1)
        self.assertAlmostEqual(fitting.splitdis(2., 0, 2), 0.2)
        self.assertAlmostEqual(fitting.ndis_std(0, 0, 2, norm_area=True), 1 / (2 * np.sqrt(2 * np.pi)))
        self.assertAlmostEqual(fitting.ldis(0, 0, 2, norm_area=True), 1 / np.pi)
        self.assertAlmostEqual(fitting.splitdis(0., 0, 2, norm_area=True), 1 / (np.pi * 0.83723895067))
        assert_allclose(fitting.voigt(x, sigma=0, gamma=1, amp=2, background=1), [2, 3, 2])
        assert_allclose(fitting.voigt(x, sigma=1, gamma=0), [np.exp(-0.5), 1, np.exp(-0.5)])
        assert_allclose(fitting.voigt(x, sigma=1, gamma=0, background=1), 1 + np.exp([-0.5, 0, -0.5]))
        general = fitting.voigt(x, amp=2, background=1)
        self.assertAlmostEqual(general[1], 3)
        self.assertLess(general[0], general[1])
        self.assertAlmostEqual(general[0], general[2])

    def test_invalid_peak_parameters_and_unknown_shape(self):
        x = np.arange(3.)
        for shape in range(3):
            for params in ((-1, 0, 1, 0), (1, 0, -1, 0), (1, 0, 1, -1)):
                with self.subTest(shape=shape, params=params):
                    assert_allclose(fitting.psfit(x, *params, psfun=shape), [0, 0, 0])
        with contextlib.redirect_stdout(io.StringIO()):
            params, errors, curve = fitting.fit_peak(x, x, 9, 2, 1, 3, 4)
        assert_allclose(params, [1, 2, 3, 4])
        assert_allclose(errors, [1, 1, 1, 1])
        self.assertIsNone(curve)

    def test_isolated_peak_fit_recovers_four_shapes(self):
        x = np.linspace(-8, 8, 161)
        for shape in range(4):
            params = (1.5, 0.25, 4, 0.2) if shape < 3 else (0.25, 0.9, 0.4, 4, 0.2)
            y = fitting.psfit(x, *params, psfun=shape) if shape < 3 else fitting.voigt(x, *params)
            with self.subTest(shape=shape):
                results, curve = fitting.isolated_peak_fit(x, y, shape)
                assert_allclose(results[:, 0], params, atol=1e-6)
                assert_allclose(curve, y, atol=1e-8)
                self.assertTrue(np.isfinite(results[:, 1]).all())

    def test_exponential_fit_with_and_without_background(self):
        x = np.linspace(0, 5, 81)
        pure = 2 * np.exp(-1.5 * x)
        params, curve = fitting.exp_fit(x.tolist(), pure)
        assert_allclose(params, [1.5, 2])
        assert_allclose(curve, pure)
        params, curve = fitting.exp_fit(x, pure + 0.4, gguess=1, aguess=1, bguess=0.1)
        assert_allclose(params, [1.5, 2, 0.4])
        assert_allclose(curve, pure + 0.4)

    def test_linear_polynomial_and_sigmoid_fits(self):
        x = np.linspace(-4, 4, 61)
        line = 2 * x - 3
        params, curve = fitting.lin_fit(x, line)
        assert_allclose(params, [2, -3])
        assert_allclose(curve, line, atol=1e-12)
        quadratic = 2 * x**2 - 3 * x + 4
        params, curve = fitting.poly_fit(np.column_stack((x, quadratic)), degree=2, weights=x**2 + 1)
        assert_allclose(params, [2, -3, 4])
        assert_allclose(curve, quadratic)
        sigmoid_x = x + 5
        sigmoid = 4 / (1 + np.exp(-2 * (sigmoid_x - 5.3))) + 0.5
        params, curve = fitting.sig_fit(sigmoid_x, sigmoid)
        assert_allclose(params, [5.3, 2, 4, 0.5])
        assert_allclose(curve, sigmoid)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            _, curve = fitting.sig_fit(sigmoid_x, np.full_like(sigmoid_x, 3))
        assert_allclose(curve, 3)

    def test_gaussian_fit_with_default_cleanup_and_explicit_guesses(self):
        x = np.linspace(-8, 8, 81)
        signal = np.exp(-0.5 * ((x - 1) / 0.5)**2)
        with contextlib.redirect_stdout(io.StringIO()):
            raised = signal + 0.2
            params = fitting.gaussfit(x, raised, sguess=0.4)
            raw_params = fitting.gaussfit(x, 2 * signal, mguess=1.2, sguess=0.4, aguess=1.5, cleanup=False)
        assert_allclose(params, [1, 0.5, 1])
        assert_allclose(raw_params, [1, 0.5, 2])
        assert_allclose(raised, signal + 0.2)

    def test_poisson_fit_and_binomial_optimizer_contract(self):
        x = np.arange(9)
        expected = 5 * np.exp(-2) * np.array([2.**k / factorial(k) for k in x])
        params, curve = fitting.poisson_fit(x, expected)
        assert_allclose(params, [2, 5])
        assert_allclose(curve, expected)
        x = np.arange(5)
        expected = np.array([1, 4, 6, 4, 1], dtype=float)
        with patch.object(fitting, "curve_fit", return_value=([4, 0.5, 16], None)) as optimize:
            with contextlib.redirect_stdout(io.StringIO()):
                params, curve = fitting.binomial_fit(x, expected)
        self.assertIs(optimize.call_args.args[0], fitting.binomial)
        assert_allclose(optimize.call_args.kwargs["p0"], [4, 0.5, 6])
        assert_allclose(params, [4, 0.5, 16])
        assert_allclose(curve, expected)

    def test_mixed_poisson_limits_components_to_their_multiples(self):
        x = np.arange(9)
        single = fitting.poisson(x, 2, 5)
        double = fitting.poisson(x, 4, 7) * (x % 2 == 0)
        y = single + double + 0.1
        data = np.column_stack((x, y))
        curve, sums, moments = fitting.multipoisson([2, 5, 4, 7, 0.1], data, [1, 2], background=True)
        assert_allclose(curve, y)
        assert_allclose(sums, [single.sum(), double.sum()])
        assert_allclose(moments, [x @ single, x @ double])
        initial = fitting.mpinit(data, [1, 4], background=True)
        assert_allclose(initial[2:], [0, max(y[::4]), 0])
        negative = np.array([2, -2., 4, 7, 0.1])
        assert_allclose(fitting.mperror(negative, data, [1, 2], True), single**2)

    def test_complex_poisson_with_default_and_explicit_oligomers(self):
        x = np.arange(18)
        expected = fitting.multipoisson([3, 8, 5, 2], np.column_stack((x, x * 0.)), [1, 2])[0]
        data = np.column_stack((x, expected))
        for oligomers in (None, [1, 2]):
            with self.subTest(oligomers=oligomers), contextlib.redirect_stdout(io.StringIO()):
                _, curve, sums, moments = fitting.complex_poisson(data, oligomers)
            assert_allclose(curve, expected, atol=1e-4)
            self.assertAlmostEqual(np.sum(sums), np.sum(curve))
            self.assertAlmostEqual(np.sum(moments), x @ curve)
