import contextlib
import io
import runpy
import unittest
from unittest.mock import patch

from matplotlib import pyplot as plt
import numpy as np

from unidec import tools
from unidec.modules import MassSpecBuilder


class TestMassSpectrumBuilder(unittest.TestCase):
    @staticmethod
    def _charge_areas(resolution, fix_undersampling):
        mass = 10_000
        (spectrum, charges), params = MassSpecBuilder.simple_spectrum2(
            [mass], resolution=resolution, zwidth=1, fix_undersampling=fix_undersampling,
        )
        centers = (mass + 1.00727647 * charges) / charges
        areas = np.array([
            np.sum(spectrum[np.abs(spectrum[:, 0] - center) < 5, 1]) for center in centers
        ])
        return areas / np.sum(areas), tools.ndis_std(charges, params[0, 2], 1, norm_area=True)

    def test_undersampling_fix_preserves_high_resolution_charge_areas(self):
        for resolution in (5_000, 100_000):
            with self.subTest(resolution=resolution):
                observed, expected = self._charge_areas(resolution, True)
                np.testing.assert_allclose(observed, expected / np.sum(expected), atol=1e-12)

        legacy, expected = self._charge_areas(5_000, False)
        self.assertGreater(np.max(np.abs(legacy - expected / np.sum(expected))), 0.1)

    def test_explicit_resolution_and_charge_override_parameter_defaults(self):
        params = MassSpecBuilder.simple_params([100, 240], intlist=[2, 3], rlist=[50, 60], zlist=[1, 2])
        np.testing.assert_array_equal(params, [[100, 2, 1, 0, 2], [240, 4, 2, 0, 3]])
        self.assertEqual(MassSpecBuilder.get_zrange(params), [1, 2])
        self.assertEqual(MassSpecBuilder.get_mzrange(params, padding=5), [45, 245])
        spectrum, charges = MassSpecBuilder.simple_spectrum([100], zlist=[1], padding=5, adductmass=0)
        np.testing.assert_array_equal(charges, [1])
        np.testing.assert_array_equal(spectrum[np.argmax(spectrum[:, 1])], [100, 1])

    def test_zero_sampled_area_places_peak_at_nearest_grid_point(self):
        spectrum, _ = MassSpecBuilder.make_mass_spectrum(
            [[6.1, 0.001, 1, 0, 1]], zrange=(1, 1), mzrange=(0, 10), mz_bin_size=2, adductmass=0,
        )
        np.testing.assert_array_equal(spectrum, [[0, 0], [2, 0], [4, 0], [6, 1], [8, 0]])

    def test_nonfinite_peak_area_is_rejected(self):
        with patch.object(tools, "make_peak_shape", return_value=np.array([np.nan])):
            with self.assertRaisesRegex(ValueError, "Peak area is not finite"):
                MassSpecBuilder.make_mass_spectrum([[1, 1, 1, 0, 1]], zrange=(1, 1), mzrange=(0, 2))

    def test_baseline_noise_and_scrambling_apply_in_order(self):
        settings = dict(zrange=(1, 1), mzrange=(0, 4), adductmass=0)
        params = [[1.1, 0.001, 1, 0, 1]]
        raw = np.array([0., 1., 0., 0.])
        curved = raw + 0.25 * np.sin(np.pi * np.arange(4) / 4)
        spectrum, _ = MassSpecBuilder.make_mass_spectrum(params, baseline=0.25, scramble=False, **settings)
        np.testing.assert_allclose(spectrum[:, 1], curved / curved.max())

        noise = np.array([-0.5, 0., 0.5, 0.])

        def reverse(intensities):
            intensities[:] = intensities[::-1]

        with patch.object(np.random, "normal", return_value=noise) as normal, \
                patch.object(np.random, "shuffle", side_effect=reverse) as shuffle:
            spectrum, _ = MassSpecBuilder.make_mass_spectrum(params, baseline=-1, noise=0.5, scramble=True, **settings)
        normal.assert_called_once_with(0, 0.5, size=4)
        shuffle.assert_called_once()
        np.testing.assert_array_equal(spectrum[:, 0], np.arange(4))
        np.testing.assert_array_equal(spectrum[:, 1], [0.5, 1, 1, 0])

    def test_isotopic_spectrum_scales_clusters_and_accepts_charge_overrides(self):
        def isotope_distribution(mass, **kwargs):
            return np.array([[mass, 4.], [mass + 2, 2.]])

        for charges, intensities, expected_charges, peaks in (
            (None, None, [1], {100: 1, 102: 0.5, 240: 1, 242: 0.5}),
            ([1, 2], [2, 1], [1, 2], {100: 1, 102: 0.5, 120: 0.5, 121: 0.25}),
        ):
            with self.subTest(charges=charges), contextlib.redirect_stdout(io.StringIO()), \
                    patch.object(MassSpecBuilder.iso, "calc_averagine_isotope_dist", side_effect=isotope_distribution):
                spectrum, ztab = MassSpecBuilder.isotopic_spectrum(
                    [100, 240], chargelist=charges, intlist=intensities, padding=5, adductmass=0,
                )
                np.testing.assert_array_equal(ztab, expected_charges)
                np.testing.assert_allclose(spectrum[:, 1], [peaks.get(mz, 0) for mz in spectrum[:, 0]], atol=1e-12)

    def test_module_example_draws_a_normalized_spectrum(self):
        with plt.rc_context(), patch.object(plt, "show") as show:
            figure = plt.figure()
            self.addCleanup(plt.close, figure)
            runpy.run_path(MassSpecBuilder.__file__, run_name="__main__")
            show.assert_called_once_with()
            line, = figure.axes[0].lines
            self.assertGreater(len(line.get_xdata()), 1)
            self.assertAlmostEqual(np.max(line.get_ydata()), 1)


if __name__ == "__main__":
    unittest.main()
