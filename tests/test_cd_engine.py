import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from unidec.modules import CDEng, IM_functions
from unidec.modules import peakstructure


class TestCDCalibrationAndFiltering(unittest.TestCase):
    @staticmethod
    def _engine(**config):
        engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        defaults = dict(CDslope=10.0, CDcalmode=1)
        defaults.update(config)
        engine.config = SimpleNamespace(**defaults)
        engine.noise = 2.0
        return engine

    def test_linear_and_quadratic_calibration_models(self):
        x = np.array([0.0, 1.0, 2.0])
        np.testing.assert_array_equal(CDEng.slopefunc(x, 3.0), [0.0, 3.0, 6.0])
        np.testing.assert_array_equal(CDEng.linearmodel(x, 3.0, 2.0), [2.0, 5.0, 8.0])
        np.testing.assert_array_equal(CDEng.quadraticmodel(x, 2.0, 3.0, 4.0), [4.0, 9.0, 18.0])

    def test_charge_conversion_positive_and_noise_scaled_modes(self):
        engine = self._engine()
        engine.farray = np.array([[100.0, 10.0], [101.0, 20.0], [102.0, 40.0]])
        engine.convert()
        np.testing.assert_allclose(engine.zarray, [1.0, 2.0, 4.0])

        engine.config.CDslope = -5.0
        engine.convert()
        np.testing.assert_allclose(engine.zarray, [1.0, 2.0, 4.0])
        np.testing.assert_allclose(engine.simp_convert(np.array([10.0, 20.0])), [1.0, 2.0])

    def test_mz_and_charge_filter_boundaries_are_exclusive(self):
        engine = self._engine()
        engine.farray = np.array([
            [100.0, 10.0], [101.0, 20.0], [102.0, 30.0], [103.0, 40.0]
        ])
        engine.filter_mz([100.0, 103.0])
        np.testing.assert_array_equal(engine.farray[:, 0], [101.0, 102.0])

        engine.farray = np.array([[100.0, 10.0], [101.0, 20.0], [102.0, 30.0]])
        engine.filter_z([1.0, 3.0])
        np.testing.assert_array_equal(engine.farray, [[101.0, 20.0]])

    def test_extract_intensities_filters_events_and_scales_signal_to_noise(self):
        engine = self._engine(adductmass=1.0)
        engine.darray = np.array([
            [60, 11], [60.5, 10], [61, 12], [61.5, 14], [61, 60], [62, 13],
            [61, 6], [61, 5], [40.5, 20], [41, 22], [41.5, 24], [41, 80],
        ], dtype=float)
        original = engine.darray.copy()

        extracts, snextracts = engine.extract_intensities(120, 2, 3, window=1, sdmult=1, noise_mult=3)

        np.testing.assert_array_equal(extracts, [[2, 10], [2, 12], [2, 14], [3, 20], [3, 22], [3, 24]])
        np.testing.assert_array_equal(snextracts, [[2, 5], [2, 6], [2, 7], [3, 10], [3, 11], [3, 12]])
        np.testing.assert_array_equal(engine.darray, original)

    def test_extract_intensities_keeps_later_charges_after_empty_first_window(self):
        engine = self._engine(adductmass=1.0)
        engine.darray = np.array([[41, 20], [41, 22], [25, 30], [25, 32]], dtype=float)

        extracts, snextracts = engine.extract_intensities(120, 2, 5, window=1)

        np.testing.assert_array_equal(extracts, [[3, 20], [3, 22], [5, 30], [5, 32]])
        np.testing.assert_array_equal(snextracts, [[3, 10], [3, 11], [5, 15], [5, 16]])

    def test_extract_intensities_returns_empty_lists_when_no_windows_match(self):
        engine = self._engine(adductmass=1.0)
        engine.darray = np.array([[16, 20]], dtype=float)

        extracts, snextracts = engine.extract_intensities(120, 2, 3, window=1)

        self.assertEqual(extracts, [])
        self.assertEqual(snextracts, [])


class TestCDHistogramAndTransform(unittest.TestCase):
    @staticmethod
    def _engine(**config):
        engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        defaults = dict(
            minmz=-1, maxmz=-1, startz=-1, endz=-1, datanorm=0,
            CDiitflag=False, adductmass=1.0, massbins=10.0,
            masslb=0.0, massub=1000.0, poolflag=0,
        )
        defaults.update(config)
        engine.config = SimpleNamespace(**defaults)
        engine.data = SimpleNamespace()
        engine.invinjtime = None
        return engine

    def test_tiny_histogram_counts_bin_edges_and_unequal_axes(self):
        engine = self._engine()
        x = np.array([100.0, 100.5, 101.0, 102.0, 102.5])
        y = np.array([1.0, 1.0, 2.0, 2.0, 2.5])
        engine.farray = np.column_stack((x, np.ones(len(x)), np.zeros((len(x), 3))))
        engine.zarray = y

        engine.histogram(
            mzbins=1.0, zbins=1.0, x=x, y=y,
            mzrange=[100.0, 103.0], zrange=[1.0, 3.0],
        )

        self.assertEqual(engine.harray.shape, (2, 3))
        np.testing.assert_array_equal(engine.mz, [100.0, 101.0, 102.0])
        np.testing.assert_array_equal(engine.ztab, [1.0, 2.0])
        np.testing.assert_array_equal(engine.harray, [[1.0, 1.0, 0.0], [0.0, 1.0, 2.0]])

    def test_histogram_empty_selection_returns_empty_marker(self):
        engine = self._engine()
        engine.farray = np.empty((0, 5))
        engine.zarray = np.array([])
        self.assertEqual(engine.histogram(x=np.array([]), y=np.array([])), 0)
        self.assertEqual(engine.harray, [])

    def test_ucd_process_data_selects_events_and_smashes_histogram_bins(self):
        engine = self._engine(
            minmz=50, maxmz=54, startz=1, endz=3, CDScanStart=2, CDScanEnd=3,
            CDScanCompress=1, CDres=0, CDslope=10.0, CDcalmode=1, mzbins=1, CDzbins=1,
            smooth=0, smoothz=0, intthresh=0, reductionpercent=0, subbuff=0, subbufz=0,
            smashrange=(51, 53), smashlist=[(53, 1, 3, 1)], smashflag=1,
        )
        engine.pks = peakstructure.Peaks()
        # The retained events span both included scans and both charge bins.
        selected = [
            (51, 20, 2), (52, 20, 2), (53.25, 20, 2),
            (51, 32, 3), (52, 32, 3), (53.25, 32, 3),
        ]
        rejected = [
            (51, 20, 1), (51, 20, 4), (50, 20, 2), (54, 20, 2),
            (51, 10, 2), (51, 40, 2),
        ]
        engine.darray = np.array([(mz, signal, scan, 1, scan / 60) for mz, signal, scan in selected + rejected])
        original = engine.darray.copy()

        with tempfile.TemporaryDirectory() as directory:
            engine.config.infname = Path(directory) / "input.txt"
            self.assertEqual(engine.process_data(transform=False), 1)
            np.testing.assert_array_equal(np.loadtxt(engine.config.infname), [[51, 2], [52, 0], [53, 1]])

        np.testing.assert_array_equal(engine.darray, original)
        np.testing.assert_array_equal(engine.farray[:, :3], selected)
        np.testing.assert_array_equal(engine.mz, [51, 52, 53])
        np.testing.assert_array_equal(engine.ztab, [2, 3])
        np.testing.assert_array_equal(engine.harray, [[1, 0, 1], [1, 0, 0]])

    def test_charge_axis_preprocessing_matches_the_legacy_calculation(self):
        engine = self._engine(smooth=0, smoothz=0.7, smoothdt=4, subbuff=0, subbufz=1, subbufdt=3,
                              intthresh=0, reductionpercent=0, smashrange=[], smashlist=[])
        histogram = np.array([[0., 2., 8.], [10., 3., 1.], [0., 3., 4.], [1., 1., 0.]])
        smoothed = IM_functions.smooth_2d(histogram, 0.7, 0)
        expected = IM_functions.subtract_complex_2d(
            smoothed.T, SimpleNamespace(subbuff=0, subbufdt=1)
        ).T

        np.testing.assert_array_equal(engine.hist_data_prep(histogram), expected)

    def test_data_reduction_uses_only_occupied_histogram_bins(self):
        engine = self._engine()
        harray = np.array([[0.0, 1.0, 0.0], [2.0, 0.0, 3.0], [0.0, 4.0, 0.0]])

        result = engine.hist_datareduction(harray, 50)

        np.testing.assert_array_equal(result, [[0.0, 0.0, 0.0], [0.0, 0.0, 3.0], [0.0, 4.0, 0.0]])

    def test_data_reduction_handles_empty_and_boundary_percentages(self):
        engine = self._engine()
        empty = np.zeros((2, 2))
        np.testing.assert_array_equal(engine.hist_datareduction(empty, 100), empty)

        harray = np.array([[0.0, 1.0], [2.0, 3.0]])
        np.testing.assert_array_equal(engine.hist_datareduction(harray.copy(), 0), harray)
        np.testing.assert_array_equal(engine.hist_datareduction(harray.copy(), 100), np.zeros((2, 2)))

    def test_mass_transform_uses_mz_minus_adduct_times_charge(self):
        engine = self._engine()
        engine.mz = np.array([11.0, 21.0])
        engine.ztab = np.array([1.0, 2.0])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = (engine.X - engine.config.adductmass) * engine.Y
        np.testing.assert_array_equal(engine.mass, [[10.0, 20.0], [20.0, 40.0]])
        harray = np.array([[1.0, 2.0], [3.0, 4.0]])

        result = engine.transform(harray=harray)

        expected_massdat = np.array([
            [0.0, 0.0], [10.0, 1.0], [20.0, 5.0], [30.0, 0.0],
            [40.0, 4.0], [50.0, 0.0], [60.0, 0.0],
        ])
        np.testing.assert_array_equal(result.massdat, expected_massdat)
        self.assertEqual(engine.config.massdatnormtop, 5.0)

    def test_mass_transform_conserves_total_signal_in_both_modes(self):
        harray = np.array([[1.0, 2.0], [3.0, 4.0]])
        for poolflag in (0, 1):
            with self.subTest(poolflag=poolflag):
                engine = self._engine(poolflag=poolflag)
                engine.mz = np.array([11.0, 21.0])
                engine.ztab = np.array([1.0, 2.0])
                engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
                engine.mass = (engine.X - engine.config.adductmass) * engine.Y

                result = engine.transform(harray=harray)

                self.assertAlmostEqual(np.sum(result.massdat[:, 1]), np.sum(harray))
                engine.harray = harray.copy()
                engine.transform_mzmass()
                self.assertAlmostEqual(np.sum(engine.data.mzmassgrid), np.sum(harray))


class TestCDRichardsonLucy(unittest.TestCase):
    @staticmethod
    def _engine(observed, **config):
        engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        defaults = dict(
            psig=0, beta=0, cdzsig=0, msig=0, mzsig=1, zsig=0,
            numit=200, datanorm=0, rawflag=1,
        )
        defaults.update(config)
        engine.config = SimpleNamespace(**defaults)
        engine.harray = observed.copy()
        engine.data = SimpleNamespace()
        engine.pks = peakstructure.Peaks()
        engine.ztab = np.arange(observed.shape[0]) + 1
        engine.mz = np.arange(observed.shape[1]) + 1
        return engine

    def test_one_iteration_with_asymmetric_blur_matches_hand_calculation(self):
        """A two-tap blur has an explicit forward sum and reversed adjoint."""
        observed = np.array([[2.0, 4.0, 2.0, 0.0, 0.0]])
        engine = self._engine(observed, numit=1)
        engine.kernel = np.array([[0.75, 0.25, 0.0, 0.0, 0.0]])
        engine.ckernel = np.array([[0.75, 0.0, 0.0, 0.0, 0.25]])
        # Forward blur is [3/2, 7/2, 5/2, 1/2, 0]; dividing observations
        # gives [4/3, 8/7, 4/5, 0, 0]. Apply the adjoint and multiply by D.
        expected = np.array([[18 / 7, 148 / 35, 6 / 5, 0.0, 0.0]])

        result = engine.decon_core()

        np.testing.assert_allclose(result, expected, atol=1e-12)
        expected_fit = 0.75 * expected[0] + 0.25 * np.roll(expected[0], 1)
        np.testing.assert_allclose(engine.data.fitdat, expected_fit * engine.fit_scale, atol=1e-12)
        np.testing.assert_array_equal(observed, [[2.0, 4.0, 2.0, 0.0, 0.0]])

    def test_known_blurred_impulse_reconstructs_source_and_forward_fit(self):
        """A unit-sum three-tap blur spreads an eight-count impulse to 2,4,2."""
        source = np.zeros((3, 5))
        source[1, 2] = 8.0
        observed = (0.5 * source + 0.25 * np.roll(source, 1, axis=1)
                    + 0.25 * np.roll(source, -1, axis=1))
        engine = self._engine(observed)
        engine.kernel = np.zeros_like(source)
        engine.kernel[0, [0, 1, -1]] = [0.5, 0.25, 0.25]
        engine.ckernel = engine.kernel.copy()

        result = engine.decon_core()

        # The iterative solver stops at a relative-change threshold of 1e-4;
        # require recovery to within 1% of source amplitude, not exact inversion.
        np.testing.assert_allclose(result, source, atol=0.08, rtol=0)
        self.assertTrue(np.all(np.isfinite(result)))
        self.assertTrue(np.all(result >= 0))
        self.assertAlmostEqual(np.sum(result), 8.0, places=10)
        forward = (0.5 * result + 0.25 * np.roll(result, 1, axis=1)
                   + 0.25 * np.roll(result, -1, axis=1))
        np.testing.assert_allclose(forward, observed, atol=0.08, rtol=0)
        np.testing.assert_allclose(
            engine.data.fitdat,
            np.sum(forward * engine.fit_scale, axis=0),
            atol=1e-12,
        )

    def test_zero_width_kernel_preserves_singleton_axes_and_optional_normalization(self):
        """With blur and regularizers disabled, the operator is the identity."""
        for shape in ((1, 1), (1, 5), (3, 1), (3, 5)):
            for normalize in (0, 1):
                with self.subTest(shape=shape, normalize=normalize):
                    observed = np.arange(1.0, np.prod(shape) + 1).reshape(shape)
                    engine = self._engine(observed, mzsig=0, datanorm=normalize)
                    engine.mz = np.arange(shape[1], dtype=float)
                    engine.ztab = np.arange(shape[0], dtype=float)
                    expected = observed / np.max(observed) if normalize else observed
                    engine.data.data2 = np.column_stack((engine.mz, np.sum(expected, axis=0)))
                    engine.make_kernel()

                    result = engine.decon_core()

                    self.assertEqual(result.shape, shape)
                    np.testing.assert_allclose(result, expected, atol=1e-12)
                    # Fit evidence stays on the measured scale even when the
                    # returned deconvolution is normalized to a maximum of one.
                    np.testing.assert_allclose(engine.data.fitdat, np.sum(observed, axis=0), atol=1e-12)


class TestCDDistributionSmoothing(unittest.TestCase):
    def setUp(self):
        self.engine = CDEng.UniDecCD.__new__(CDEng.UniDecCD)
        self.engine.config = SimpleNamespace(adductmass=1.0, cdzsig=1.0, msig=1.0, molig=2.0, mzbins=1.0)
        self.engine.mz = np.arange(1.0, 5.0)
        self.engine.ztab = np.arange(1.0, 4.0)
        self.engine.mass = self.engine.ztab[:, None] * (self.engine.mz - 1.0)
        self.intensity = np.array([[0, 2, 4, 8], [1, 3, 5, 9], [10, 20, 30, 40]], dtype=float)

    def test_charge_smoothing_remaps_mass_and_reuses_neighbor_indices(self):
        # Adjacent charge rows use the nearest m/z bin for the same mass.
        # At the end of the charge axis the current row supplies its own values.
        upper = np.array([[1, 1, 3, 5], [10, 20, 20, 30], [10, 20, 30, 40]])
        lower = np.array([[0, 2, 4, 8], [0, 4, 4, 8], [1, 5, 9, 9]])
        geometric = np.cbrt((upper + 1) * (self.intensity + 1) * (lower + 1)) - 1
        np.testing.assert_allclose(self.engine.filter_zdist(self.intensity), geometric)

        self.engine.config.cdzsig = -0.5
        weighted = (0.5 * upper + self.intensity + 0.5 * lower) / 3
        with patch.object(self.engine, "setup_zsmooth", wraps=self.engine.setup_zsmooth) as setup:
            np.testing.assert_allclose(self.engine.filter_zdist(self.intensity, setup=False), weighted)
        setup.assert_not_called()

    def test_mass_smoothing_uses_charge_dependent_offsets_and_reuses_neighbor_indices(self):
        # A two-unit mass offset shifts the rows by 2, 1, and 1 bins.
        # Shifts beyond the m/z axis use the original bin's intensity.
        upper = np.array([[4, 8, 4, 8], [3, 5, 9, 9], [20, 30, 40, 40]])
        lower = np.array([[0, 2, 0, 2], [1, 1, 3, 5], [10, 10, 20, 30]])
        geometric = np.cbrt((upper + 1) * (self.intensity + 1) * (lower + 1)) - 1
        np.testing.assert_allclose(self.engine.filter_mdist(self.intensity), geometric)

        self.engine.config.msig = -0.5
        weighted = (0.5 * upper + self.intensity + 0.5 * lower) / 3
        with patch.object(self.engine, "setup_msmooth", wraps=self.engine.setup_msmooth) as setup:
            np.testing.assert_allclose(self.engine.filter_mdist(self.intensity, setup=False), weighted)
        setup.assert_not_called()


if __name__ == "__main__":
    unittest.main()
