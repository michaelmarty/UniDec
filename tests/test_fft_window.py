"""Tests for single-spectrum FFT plotting and region comparisons."""

from importlib.util import find_spec
import io
from contextlib import redirect_stdout
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestFFTWindow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import fft_window

        cls.wx = wx
        cls.fft = fft_window
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def make_window(self, display_width=1200, config=None, directory=None):
        mz = np.arange(401., 3401., 2.)
        data = np.column_stack((mz, 1.1 + np.cos(2 * np.pi * mz / 750)))
        with patch.object(self.wx, "GetDisplaySize", return_value=(display_width, 900)):
            frame = self.fft.FFTWindow(None, data, config=config, directory=directory)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.destroy, frame)
        return frame

    @staticmethod
    def destroy(frame):
        if frame:
            frame.Close()

    def test_initial_fft_plots_and_invalid_control_fallback(self):
        frame = self.make_window()
        self.assertTrue(all(plot.flag for plot in (frame.plot1, frame.plot2, frame.plot3)))
        grid = self.fft.win_fft_grid(frame.rawdata, frame.binsize, frame.wbin,
                                     frame.window_fwhm, frame.diffrange)
        spacing = np.unique(grid[:, 1])
        expected = grid[:, 2].reshape(-1, len(spacing)).sum(axis=0)
        np.testing.assert_allclose(frame.diffdat[:, 0], spacing)
        np.testing.assert_allclose(frame.diffdat[:, 1], expected / expected.max())
        self.assertAlmostEqual(frame.diffdat[:, 1].max(), 1)
        frame.ctlbinsize.SetValue("bad")
        frame.ctlwbin.SetValue("bad")
        frame.ctlmin.SetValue("bad")
        frame.ctlnorm.SetValue(False)
        frame.getfromgui()
        self.assertEqual((frame.binsize, frame.wbin, frame.diffrange, frame.norm), (1, 500, [700, 800], False))
        frame.ctlfwhm.SetValue("bad")
        frame.getfromgui()
        self.assertEqual(frame.window_fwhm, 500)
        frame.Close()
        self.assertEqual(frame.config.molig, 500)

    def test_compare_regions_use_fft_grid_coordinates_and_shared_scale(self):
        config = self.fft.unidecstructure.UniDecConfig()
        config.initialize()
        frame = self.make_window(display_width=1800, config=config, directory="fft-output")
        self.assertIs(frame.config, config)
        self.assertEqual(frame.directory, "fft-output")
        zoom = frame.plot2.zoom
        frame.on_compare_regions()
        self.assertTrue(zoom.comparemode)
        frame.on_compare_regions()
        self.assertFalse(zoom.comparemode)
        frame.on_compare_regions()
        zoom.comparexvals = [401]
        zoom.compareyvals = [700]
        frame.on_compare_regions()
        self.assertEqual(zoom.comparexvals, [])
        self.assertIn("select", frame.comparetext.GetLabel())

        mz = np.array([401., 601., 801., 1001.])
        spacing = np.array([701.25, 702.25, 703.25, 704.25])
        x, y = np.meshgrid(mz, spacing, indexing="ij")
        intensities = np.array([[1, 2, 3, 4], [2, 4, 6, 8], [4, 8, 12, 16], [8, 16, 24, 32]])
        grid = np.column_stack((x.ravel(), y.ravel(), intensities.ravel()))
        with patch.object(self.fft, "win_fft_grid", return_value=grid):
            for xs, ys in (([401, 401], [701, 704]), ([401, 801], [701, 701])):
                zoom.comparexvals, zoom.compareyvals = xs, ys
                frame.on_compare_regions()
                self.assertIn("Line or point", frame.comparetext.GetLabel())
                self.assertFalse(zoom.comparemode)
                frame.on_compare_regions()
            zoom.comparexvals = [801, 401, 601, 1001]
            zoom.compareyvals = [704, 701, 701, 704]
            frame.on_compare_regions()
        self.assertEqual(frame.comparetext.GetLabel(), "Plot Created")
        self.assertFalse(zoom.comparemode)
        lines = frame.plot4.subplot1.lines
        self.assertEqual(len(lines), 2)
        np.testing.assert_allclose(lines[0].get_xdata(), spacing[:3])
        np.testing.assert_allclose(lines[0].get_ydata(), np.array([3, 6, 9]) / 18)
        np.testing.assert_allclose(lines[1].get_ydata(), np.array([6, 12, 18]) / 18)

    def test_peak_fitting_ignores_empty_arrays_and_clips_fit_at_edges(self):
        frame = self.make_window()
        frame.on_get_peaks(data=np.empty((0, 2)))
        frame.on_get_peaks(data=np.column_stack(([1, 2], [0, 0])))
        spacing = np.arange(700., 721., .5)
        values = np.exp(-((spacing - 701.) ** 2) / 2)
        frame.diffdat = np.column_stack((spacing, values))
        with redirect_stdout(io.StringIO()) as output:
            frame.on_get_peaks()
        self.assertIn("Peak value: 701.0", output.getvalue())
        self.assertAlmostEqual(float(output.getvalue().split("Peak Fit: ")[1].split()[0]), 701, places=5)
        with patch.object(self.fft.fitting, "isolated_peak_fit", side_effect=RuntimeError("did not converge")), \
                redirect_stdout(io.StringIO()) as output:
            frame.on_get_peaks()
        self.assertIn("Peak fit failed: did not converge", output.getvalue())

    def test_failed_plot_draws_clear_the_existing_figures(self):
        frame = self.make_window()
        with patch.object(frame.plot1, "plotrefreshtop", side_effect=ValueError("1D")), \
                patch.object(frame.plot2, "contourplot", side_effect=ValueError("2D")), \
                patch.object(frame.plot3, "plotrefreshtop", side_effect=ValueError("sum")):
            frame.makeplot()
        self.assertFalse(any(plot.flag for plot in (frame.plot1, frame.plot2, frame.plot3)))
        frame.config = None
        frame.Close()
