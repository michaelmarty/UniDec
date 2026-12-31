"""Extract known mass grids through the wx controls, plots, and exports."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import assert_figure_exports, has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestExtract2D(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules import Extract2D

        cls.module = Extract2D
        cls.wx = Extract2D.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.parent = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.parent.Destroy)
        self.params = [100, 10, 2, 0, 2, 0, 1, 0, 0]
        x = np.array([99, 100, 102, 110, 112, 120, 122, 123])
        self.data = [np.column_stack((x, values))
                     for values in ([0, 2, 8, 4, 4, 6, 2, 0], [0, 6, 0, 2, 4, 2, 0, 0])]

    def frame(self, **kwargs):
        options = dict(data_list=self.data, directory=self.directory, params=self.params, yvals=[10, 30])
        return self.module.Extract2DPlot(self.parent, **(options | kwargs))

    def test_total_grid_and_navigation_keep_original_spectra_and_export_projections(self):
        before = [data.copy() for data in self.data]
        frame = self.frame(header="Sample")
        expected_mass = [[100, 102], [110, 112], [120, 122]]
        np.testing.assert_array_equal(frame.massgrid, expected_mass)
        expected_total = [[1, 1], [0.75, 1], [1, 0.25]]
        grid = np.loadtxt(self.directory / "Sample_grid_2D_Extract.txt")
        np.testing.assert_allclose(grid[:, 2].reshape(3, 2), expected_total)
        projection = np.loadtxt(self.directory / "Sample_total_2D_Extract.txt")
        np.testing.assert_allclose(projection, [[0, 2], [1, 1.75], [2, 1.25]])
        frame.on_next()
        self.assertEqual(frame.pos, 0)
        frame.ctlnorm.SetValue(True)
        frame.on_next()
        self.assertEqual(frame.normflag, 1)
        frame.on_back()
        self.assertEqual(frame.pos, 0)
        np.testing.assert_allclose(frame.data1d[:, 1], [1.25, 1, 1])
        np.testing.assert_allclose(np.loadtxt(self.directory / "Sample_grid_2D_Extract0.txt")[:, 2],
                                   np.array([2, 8, 4, 4, 6, 2]) / 8)
        frame.on_wap(None)
        expected = [(25 + 10) / 2, ((2 * 10 + 30) / 3 + 20) / 2, (15 + 10) / 2]
        np.testing.assert_allclose(np.loadtxt(self.directory / "Sample_WAP_2D_Extract.txt")[:, 1], expected)
        for original, data in zip(before, self.data):
            np.testing.assert_array_equal(original, data)
        self.assertEqual(self.params, [100, 10, 2, 0, 2, 0, 1, 0, 0])
        frame.on_close()
        self.assertEqual(frame.config.discreteplot, frame.storediscrete)

    def test_single_and_zero_signal_grid_use_finite_values_and_empty_controls(self):
        zero = self.data[0].copy()
        zero[:, 1] = 0
        config = self.module.unidecstructure.UniDecConfig()
        config.udir = str(self.directory)
        params = self.params.copy()
        params[6] = 0
        frame = self.frame(data_list=[zero], directory=None, config=config, yvals=None, params=params)
        self.assertEqual(frame.output_directory(), str(self.directory))
        np.testing.assert_array_equal(frame.yvals, [0])
        np.testing.assert_array_equal(frame.igrid, np.zeros((1, 3, 1)))
        frame.on_wap(None)
        np.testing.assert_array_equal(frame.data1d[:, 1], [0, 0, 0])
        frame.on_next()
        self.assertEqual(frame.normflag, 1)

        with patch.object(self.module.os, "getcwd", return_value=str(self.directory)):
            empty = self.frame(data_list=[], params=None, directory=None, yvals=None)
        self.assertEqual(empty.params[0], 98601)
        empty.on_back()
        empty.on_wap(None)
        self.assertEqual(empty.pos, -1)

    def test_batch_exports_use_per_input_paths_and_reject_partial_parameter_edits(self):
        first = self.directory / "first"
        second = self.directory / "second"
        first.mkdir()
        second.mkdir()
        config = self.module.unidecstructure.UniDecConfig()
        frame = self.frame(directory=[first, second], config=config)
        frame.ctlm0.SetValue("105")
        frame.ctlm1min.SetValue("bad")
        frame.on_all_next()
        self.assertEqual(frame.params, self.params)
        frame.ctlm1min.SetValue("3")
        frame.on_total()
        self.assertEqual(frame.params, self.params)
        frame.ctlm1min.SetValue("0")
        frame.ctlm2min.SetValue("5")
        frame.on_wap(None)
        self.assertEqual(frame.params, self.params)
        frame.ctlm0.SetValue("100")
        frame.ctlm2min.SetValue("0")
        frame.ctlwindow.SetValue("bad")
        frame.on_all_next()
        self.assertEqual(frame.params[7], 0)
        self.assertEqual(frame.pos, 1)
        for folder in (first, second):
            self.assertTrue((folder / "Extract_grid_2D_Extract0.txt").exists())
        frame.on_save_fig(None)
        frame.on_save_figPDF(None)
        assert_figure_exports(self, second, ("Extract2DFigure1", "Extract2DFigure2"))
        frame.plot2.flag = False
        (second / "Extract2DFigure2.png").unlink()
        frame.on_save_fig(None)
        self.assertFalse((second / "Extract2DFigure2.png").exists())

    def test_failed_plots_clear_only_the_affected_axes(self):
        frame = self.frame()
        with (
            patch.object(frame.plot2, "contourplot", side_effect=RuntimeError("contour")),
            patch.object(frame.plot1, "plotrefreshtop", side_effect=RuntimeError("projection")),
            patch.object(frame.plot1, "clear_plot", wraps=frame.plot1.clear_plot) as clear_projection,
            patch.object(frame.plot2, "clear_plot", wraps=frame.plot2.clear_plot) as clear_contours,
        ):
            frame.on_next()
            frame.on_total()
            frame.on_wap(None)
        self.assertEqual(clear_projection.call_count, 3)
        self.assertEqual(clear_contours.call_count, 3)

    def test_fit_dispatch_and_canceled_dialog(self):
        frame = self.frame()
        # 10 * Poisson(k; 2), evaluated independently for k=0..7.
        expected = [1.353352832366127, 2.706705664732254, 2.706705664732254,
                    1.804470443154836, 0.902235221577418, 0.3608940886309672,
                    0.1202980295436557, 0.03437086558390164]
        frame.data1d = np.column_stack((np.arange(8), expected))
        frame.on_fit2(None)
        np.testing.assert_allclose(frame.plot1.subplot1.lines[-1].get_ydata(), expected, atol=1e-6)
        fitted = np.array([1., 3., 2.])
        frame.data1d = np.array([[0, 1.25], [1, 3], [2, 2]])
        peaks = np.empty((0, 2))
        with (
            patch.object(self.module.ud, "peakdetect", return_value=peaks),
            patch.object(self.module, "MassFitter") as fitter,
            patch.object(self.module.ud, "poisson_fit", return_value=([2], fitted)) as poisson,
            patch.object(self.module.ud, "binomial_fit", return_value=([1], fitted)) as binomial,
            patch.object(self.module.ud, "complex_poisson",
                         return_value=([1], fitted, None, np.array([0., 2.]))) as multip,
        ):
            fitter.return_value.perform_fit.return_value = (fitted, np.array([[3, 3]]))
            frame.on_fit(None)
            np.testing.assert_allclose(fitter.call_args.args[1], [[0, 1.25]])
            frame.on_fit2(None)
            frame.on_fit3(None)
            with patch.object(self.module.miscwindows, "SingleInputDialog") as create:
                dialog = create.return_value
                dialog.ShowModal.side_effect = [self.wx.ID_CANCEL, self.wx.ID_OK]
                dialog.value = "1,3"
                frame.on_fit4(None)
                multip.assert_not_called()
                frame.on_fit4(None)
                frame.run_multip("invalid")
            self.assertEqual(poisson.call_count, 1)
            self.assertEqual(binomial.call_count, 1)
            self.assertEqual(multip.call_count, 1)
            np.testing.assert_array_equal(multip.call_args.args[1], [1, 3])
        np.testing.assert_array_equal(frame.plot1.subplot1.lines[-1].get_ydata(), fitted)

    def test_initialization_preserves_the_supplied_spectrum(self):
        frame = self.frame()
        np.testing.assert_array_equal(frame.datalist[0], self.data[0])
