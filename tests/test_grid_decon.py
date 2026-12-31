"""Tests for grid extraction, iteration, and figure export."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestGridDecon(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import GridDecon

        cls.grid = GridDecon
        cls.wx = wx
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def make_window(self, config=None, directory=None):
        mz = np.arange(40., 125.)
        data = np.column_stack((mz, mz - 39))
        frame = self.grid.GridDeconWindow(None, data, config=config, directory=directory)
        self.addCleanup(self.destroy, frame)
        return frame

    def destroy(self, frame):
        if frame:
            frame.on_close()
            self.app.Yield()

    def test_separated_mz_grid_recovers_relative_intensities_in_all_modes(self):
        mz = np.array([[51., 61.], [101., 121.]])
        observed = np.array([[1., 3.], [2., 4.]])
        np.testing.assert_array_equal(self.grid.make_pmat(mz, 1), np.eye(4))
        np.testing.assert_array_equal(self.grid.grid_unidec(mz, observed, numit=0), observed)
        for mode in range(3):
            with self.subTest(mode=mode):
                actual = self.grid.grid_unidec(mz, observed, fwhm=1, mode=mode, zsig=0)
                np.testing.assert_allclose(actual, observed / 4)
        with self.assertRaises(SystemExit):
            self.grid.grid_unidec(mz, observed, mode=-1)

        # Four overlapping sigma-1 Gaussians, clipped by 0.001 and normalized.
        # The observation is their independent convolution with [1, 3, 2, 4].
        mz = np.array([[100., 101.], [102., 103.]])
        observed = np.array([[3.127826358122217, 5.356289401485837],
                             [6.3774273285536, 5.625801967640989]])
        for mode, expected in enumerate((
            [[0.43440053712658017, 0.7819738724023912], [0.9783382882656717, 1]],
            [[0.28117531770204734, 0.7326488539287701], [1, 0.8949561733992532]],
            [[0.3326375122339739, 0.791416158029116], [1, 0.6988222569583531]],
        )):
            with self.subTest(overlap_mode=mode):
                np.testing.assert_allclose(
                    self.grid.grid_unidec(mz, observed, numit=1, fwhm=2.35482, mode=mode, zsig=0),
                    expected, atol=1e-12)

    def test_configured_window_extracts_then_exports_both_figures(self):
        config = self.grid.unidecstructure.UniDecConfig()
        config.initialize()
        config.oligomerlist = [[100, 20, 0, 1]]
        config.startz, config.endz = 1, 2
        config.mzsig, config.msig, config.zzsig = 1, 0, 0
        config.discreteplot = 0
        config.griddecon = [0] * 10
        with TemporaryDirectory() as directory:
            config.dirname = directory
            frame = self.make_window(config)
            np.testing.assert_array_equal(frame.mzgrid, [[101, 51], [121, 61]])
            np.testing.assert_array_equal(frame.igrid, [[62, 12], [82, 22]])
            frame.deconvolve(None)
            np.testing.assert_allclose(frame.igrid, np.array([[62, 12], [82, 22]]) / 82)
            frame.on_save_fig(None)
            frame.on_save_figPDF(None)
            for suffix in ("png", "pdf"):
                for index in (1, 2):
                    path = Path(directory, f"Extract2DFigure{index}.{suffix}")
                    self.assertGreater(path.stat().st_size, 0)
            with patch.object(frame.plot1, "on_save_fig") as save1, patch.object(frame.plot2, "on_save_fig") as save2:
                frame.plot1.flag = frame.plot2.flag = False
                frame.on_save_fig(None)
                frame.on_save_figPDF(None)
                save1.assert_not_called()
                save2.assert_not_called()
            self.destroy(frame)
            self.assertEqual(config.discreteplot, 0)

    def test_default_config_explicit_directory_and_invalid_controls(self):
        from os import getcwd

        with patch.object(self.grid.GridDeconWindow, "extract", autospec=True) as extract:
            default = self.make_window()
            frame = self.make_window(directory="chosen-output")
        self.assertEqual(default.directory, getcwd())
        self.assertEqual(frame.directory, "chosen-output")
        self.assertEqual(extract.call_count, 2)
        self.assertEqual(frame.config.cmap, "viridis")
        frame.ctlwindow.SetValue("invalid")
        frame.getfromgui()
        self.assertEqual(frame.params[6], 0)
        frame.ctlm0.SetValue("invalid")
        frame.getfromgui()
        self.assertEqual(frame.params[0], 98868)

    def test_failed_plots_clear_previous_figures(self):
        config = self.grid.unidecstructure.UniDecConfig()
        config.initialize()
        config.oligomerlist = [[100, 20, 0, 1]]
        config.startz, config.endz = 1, 2
        frame = self.make_window(config, ".")
        with patch.object(frame.plot1, "plotrefreshtop", side_effect=ValueError("1D")):
            with patch.object(frame.plot2, "contourplot", side_effect=ValueError("2D")):
                frame.makeplot()
        self.assertFalse(frame.plot1.flag)
        self.assertFalse(frame.plot2.flag)
