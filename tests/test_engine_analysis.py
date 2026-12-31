import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from unidec.engine import UniDec


class TestEngineAnalysis(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.engine = UniDec(ignore_args=True)
        self.config = self.engine.config
        self.config.outfname = str(self.root / "sample")
        self.config.default_file_names()

    def test_center_of_mass_uses_default_distribution_and_explicit_limits(self):
        self.engine.data.massdat = np.array([[10., 1.], [20., 2.], [30., 1.]])
        np.testing.assert_allclose(self.engine.center_of_mass(), [20, np.sqrt(50)])
        explicit = np.array([[10., 9.], [20., 1.], [30., 3.], [40., 7.]])
        np.testing.assert_allclose(self.engine.center_of_mass(explicit, (10, 40)),
                                   [27.5, np.sqrt(18.75)])

    def test_score_stacks_and_charge_score_by_hand(self):
        engine, config = self.engine, self.config
        config.adductmass, config.massbins = 1, 10
        engine.data.ztab = np.arange(1, 6)
        mass = np.arange(60., 141., 10)
        engine.data.massdat = np.column_stack((mass, np.zeros(9)))
        # Both charge directions fall and then rise again: 0.2 to 0.5, and 0.3 to 0.6.
        charges = np.array([.5, .2, 1., .3, .6])
        engine.data.massgrid = np.outer(np.ones(9), charges).ravel()
        engine.data.data2 = np.column_stack((np.arange(20., 131., 10), np.arange(12.)))
        engine.data.fitdat = engine.data.data2[:, 1] * 10
        engine.data.mzgrid = np.column_stack((np.zeros((60, 2)), np.arange(60.)))
        engine.pks.add_peaks([[100, 1]])
        peak = engine.pks.peaks[0]
        # An undefined lower half width falls back to one mass bin.
        peak.intervalFWHM = [100, 115]

        engine.get_zstack(xfwhm=2)
        np.testing.assert_array_equal(peak.zstack[0], [90, 100, 110, 120])  # 80 and 130 are the open limits
        engine.pks_csscore()
        self.assertAlmostEqual(peak.cs_score, 1 - .6 / 2.6)

        engine.get_mzstack(xfwhm=2)
        # Charge 1 covers 81 to 131 and charge 2 covers 41 to 66.
        np.testing.assert_array_equal(peak.mzstack[0][:, 0], [90, 100, 110, 120, 130])
        np.testing.assert_array_equal(peak.mzstack[0][:, 1], [70, 80, 90, 100, 110])
        np.testing.assert_array_equal(peak.mzstack[1].astype(float), [[50, 30, 16], [60, 40, 21]])

    def test_charge_offset_transform_interpolates_and_normalizes(self):
        self.engine.data.ztab = np.array([2, 3, 4])
        masses = np.array([1000., 2000., 3000.])
        self.engine.data.massdat = np.column_stack((masses, [6., 12., 18.]))
        self.engine.data.massgrid = np.array([1., 2., 3., 2., 4., 6., 3., 6., 9.])

        offsets, grid = self.engine.mass_grid_to_f_grid()

        np.testing.assert_allclose(np.diff(offsets), 0.5)
        self.assertEqual(grid.shape, (len(masses) * len(offsets),))
        grid = grid.reshape(len(masses), len(offsets))
        self.assertEqual(grid.min(), 0)
        self.assertEqual(grid.max(), 1)
        self.assertEqual(np.unravel_index(grid.argmax(), grid.shape)[0], 2)

    def test_fit_all_masses_recovers_a_gaussian_and_stores_the_result(self):
        mass = np.linspace(90, 110, 101)
        intensity = np.exp(-4 * np.log(2) * ((mass - 100) / 3) ** 2)
        self.engine.data.massdat = np.column_stack((mass, intensity))
        self.engine.peakparams = np.array([[100, 3, 2, 0, 1]])
        self.config.psfun = 0

        fit, parameters = self.engine.fit_all_masses()

        np.testing.assert_allclose(fit, intensity, atol=1e-7)
        np.testing.assert_allclose(parameters[0, :2], [100, 3], atol=1e-7)
        self.assertIs(fit, self.engine.massfitdat)
        self.assertIs(parameters, self.engine.massfit)

    def test_estimated_areas_follow_peak_shape(self):
        self.engine.estimate_areas()
        self.engine.pks.add_peaks([[100, 5]])
        peak = self.engine.pks.peaks[0]
        peak.errorFWHM = 3
        gauss = np.sqrt(np.pi / np.log(2)) / 2
        lorentz = np.pi / 2
        for shape, coefficient in enumerate((gauss, lorentz, (gauss + lorentz) / 2)):
            with self.subTest(shape=shape):
                self.config.psfun = shape
                self.engine.estimate_areas()
                self.assertAlmostEqual(peak.estimatedarea, 15 * coefficient)
        self.config.psfun = 3
        peak.estimatedarea = 7
        self.engine.estimate_areas()
        self.assertEqual(peak.estimatedarea, 7)

    def test_pick_peaks_without_signal_leaves_empty_peak_list(self):
        self.engine.data.massdat = np.array([[99., 0.], [100., 0.], [101., 0.]])
        with redirect_stdout(io.StringIO()) as output:
            self.assertEqual(self.engine.pick_peaks().size, 0)
        self.assertEqual(self.engine.pks.plen, 0)
        self.assertIn("No peaks detected", output.getvalue())

    def test_normalization_handles_missing_and_zero_peaks(self):
        with redirect_stdout(io.StringIO()) as output:
            self.engine.normalize_peaks()
        self.assertIn("No Peaks Detected", output.getvalue())
        self.config.peaknorm = 1
        self.engine.pks.add_peaks([[100., 0.]])
        peak = self.engine.pks.peaks[0]
        peak.integral = 0
        self.engine.normalize_peaks()
        self.assertEqual((peak.height, peak.integral), (0, 0))

    def test_setup_peaks_with_zero_height_keeps_finite_normalization(self):
        self.config.peaknorm = 1
        self.engine.data.massdat = np.array([[99., 0.], [100., 0.], [101., 0.]])
        with np.errstate(divide="raise", invalid="raise"):
            norm = self.engine.setup_peaks(np.array([[100., 0.]]))
        self.assertEqual(norm, 1)
        self.assertEqual(self.config.massdatnorm, 0)
        self.assertEqual(self.engine.pks.peaks[0].height, 0)

    def test_setup_peaks_recovers_when_distribution_for_fwhm_is_missing(self):
        self.config.peaknorm = 0
        self.config.massdatnormtop = 10
        self.engine.data.massdat = np.empty((0, 2))
        with redirect_stdout(io.StringIO()) as output:
            self.assertEqual(self.engine.setup_peaks(np.array([[100., 5.]])), 0.5)
        self.assertEqual(self.engine.pks.peaks[0].height, 10)
        self.assertIn("Error in FWHM calculation", output.getvalue())
        np.testing.assert_allclose(np.loadtxt(self.config.peaksfile), [100, 10])

    def test_height_based_integration_returns_each_charge_height(self):
        self.config.integratelb = self.config.integrateub = 0
        self.config.peaknorm = 0
        self.engine.pks.add_peaks([[100., 5.]])
        peak = self.engine.pks.peaks[0]
        peak.mztab = [[101., 2.], [51., 3.]]

        np.testing.assert_allclose(self.engine.autointegrate(ztab=[1, 2]), [[2, 3]])
        self.assertEqual(peak.integral, 5)
        self.assertEqual(peak.integralrange, [])

    def test_export_params_falls_back_to_height_and_reports_unknown_charge(self):
        self.config.peaknorm = 0
        self.engine.data.ztab = np.array([1, 2])
        self.engine.pks.add_peaks([[100., 5.]])
        peak = self.engine.pks.peaks[0]
        peak.mztab = [[101., 0.], [51., 0.]]
        with redirect_stdout(io.StringIO()) as output:
            self.engine.export_params()
        self.assertIn("Unable to autointegrate", output.getvalue())
        self.assertIn("Substituting heights for areas", output.getvalue())
        params = np.loadtxt(self.config.output_file("peakparam.dat"))
        np.testing.assert_allclose(params[[0, 2, 3, 4, 5]], [100, -1, -1, 5, 5])
        np.testing.assert_allclose(np.loadtxt(self.config.output_file("mzpeakdata.dat")), [101, 51])

    def test_empty_export_and_filter_report_missing_peaks(self):
        self.engine.data.massdat = np.array([[99., 0.], [100., 0.], [101., 0.]])
        with redirect_stdout(io.StringIO()) as output:
            self.engine.filter_peaks()
            self.engine.export_params()
            self.engine.pks_csscore()
        self.assertIn("No peaks present", output.getvalue())
        self.assertIn("No Peaks Found with Scores Above", output.getvalue())
        self.assertIn("Pick Peaks First", output.getvalue())
        self.assertIn("Make sure you get peaks first", output.getvalue())
        self.assertEqual(self.engine.pks.plen, 0)
        self.assertFalse(Path(self.config.output_file("peakparam.dat")).exists())

    def test_score_stacks_use_mass_bins_for_collapsed_fwhm_and_scale_orbitrap(self):
        self.config.massbins = 2
        self.config.adductmass = 0
        self.config.orbimode = 1
        self.engine.data.ztab = np.array([2])
        self.engine.data.massdat = np.array([[98., 1.], [99., 2.], [100., 3.], [101., 2.], [102., 1.]])
        self.engine.data.massgrid = self.engine.data.massdat[:, 1].copy()
        mz = self.engine.data.massdat[:, 0] / 2
        self.engine.data.data2 = np.column_stack((mz, self.engine.data.massgrid * 2))
        self.engine.data.mzgrid = np.column_stack((mz, np.full(len(mz), 2), self.engine.data.massgrid))
        self.engine.pks.add_peaks([[100., 3.]])
        peak = self.engine.pks.peaks[0]
        peak.intervalFWHM = [100, 100]

        self.engine.pks_csscore(xfwhm=1)
        np.testing.assert_allclose(peak.zstack, [[99, 100, 101], [2, 3, 2]])
        self.assertEqual(peak.cs_score, 1)
        self.engine.pks_uscore(xfwhm=1, uscore_fitdat=False)
        np.testing.assert_allclose(np.asarray(peak.mzstack[0], dtype=float)[:, 0], mz)
        self.assertEqual(peak.uscore, 1)

    def test_spectrum_plot_uses_raw_fallback_and_honors_axis_controls(self):
        data = np.array([[99., 1.], [100., 2.], [101., 1.]])
        self.engine.data.data2 = data * [1, 2]
        self.engine.data.rawdata = data
        self.engine.data.massdat = data
        self.engine.pks.add_peaks([[100., 2.]])

        with patch.object(plt, "show") as show:
            fig, ax1, ax2 = self.engine.make_plot(massrange=(80, 120))
            self.addCleanup(plt.close, fig)
            self.assertEqual(ax2.get_xlim(), (80, 120))
            np.testing.assert_allclose(ax1.lines[0].get_ydata(), [2, 4, 2])
            show.assert_called_once_with()

        self.engine.data.data2 = np.array([])
        self.engine.data.massdat = np.array([])
        fig, ax1, ax2 = self.engine.make_plot(show=False)
        self.addCleanup(plt.close, fig)
        np.testing.assert_allclose(ax1.lines[0].get_ydata(), [1, 2, 1])
        self.assertEqual(len(ax2.lines), 0)
        self.assertEqual(ax2.get_xlim(), (-1900, 2100))

        fig, _, ax2 = self.engine.make_plot(autorange=False, show=False)
        self.addCleanup(plt.close, fig)
        self.assertEqual(ax2.get_xlim(), (0, 1))

    def test_label_plot_distinguishes_correct_unmatched_and_incorrect_peaks(self):
        self.engine.pks.add_peaks([[100., 1.], [200., 2.], [300., 3.]])
        fig, ax = plt.subplots()
        self.addCleanup(plt.close, fig)
        self.engine.label_plot_correct(ax, ["Correct: A", "", "Wrong: C"])
        self.assertEqual([line.get_color() for line in ax.lines], ["g", "y", "r"])
        self.assertEqual([text.get_text() for text in ax.texts], ["Correct: A", "Wrong: C"])
        self.assertEqual([text.get_position() for text in ax.texts], [(100, 6), (300, 8)])

    def test_dot_plot_marks_centroided_peaks_and_optional_fit(self):
        self.engine.data.rawdata = np.array([[99., 0.], [100., 2.], [101., 0.]])
        self.engine.data.data2 = np.array([[100., 1.]])
        self.engine.data.fitdat = np.array([0.8])
        self.config.reductionpercent = -1
        plot = self.engine.makeplot1()
        self.assertEqual([line.get_label() for line in plot.subplot1.lines], ["Data", "Peaks", "Fit Data"])
        self.assertEqual(plot.subplot1.lines[-1].get_marker(), "s")
        self.engine.makeplot1(plot=plot, imfit=False)
        self.assertEqual([line.get_label() for line in plot.subplot1.lines], ["Data", "Peaks"])
        self.engine.data.fitdat = np.array([0.8, 0.1])
        self.engine.makeplot1(plot=plot)
        self.assertEqual([line.get_label() for line in plot.subplot1.lines], ["Data", "Peaks"])

    def test_plot_survives_invalid_reduction_and_mismatched_fit(self):
        self.engine.data.data2 = np.array([[99., 0.], [100., 1.], [101., 0.]])
        self.engine.data.fitdat = np.array([0.8])
        self.config.reductionpercent = ""
        self.config.aggressiveflag = 1
        plot = self.engine.makeplot1(config=self.config)
        self.assertEqual(self.config.reductionpercent, 0)
        self.assertEqual([line.get_label() for line in plot.subplot1.lines], ["Data"])
        self.assertIsNone(plot.subplot1.get_legend())

        self.engine.data.fitdat = np.array([0., 0.8, 0.])
        self.engine.makeplot1(plot=plot, imfit=False)
        self.assertEqual([line.get_label() for line in plot.subplot1.lines], ["Data"])

        self.config.batchflag = 1
        with patch.object(plot, "repaint") as repaint:
            self.assertIs(self.engine.makeplot1(plot=plot), plot)
        repaint.assert_not_called()
