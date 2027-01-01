"""Exercise Kendrick mass defect controls, projections, and export workflows."""

from contextlib import redirect_stdout
from importlib.util import find_spec
from io import StringIO
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import assert_figure_exports, has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMassDefects(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules import MassDefects
        from unidec.modules.peakstructure import Peaks

        cls.module = MassDefects
        cls.peaks_type = Peaks
        cls.wx = MassDefects.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        mass = np.arange(100., 301.)
        self.spectrum = np.column_stack((mass, np.exp(-((mass - 170.) / 15.) ** 2)))
        self.other = np.column_stack((mass + 0.1, np.exp(-((mass - 245.) / 21.) ** 2)))
        self.config = self.module.unidecstructure.UniDecConfig()
        self.config.defectparams = [12, 0, 1, 0, -1, -1]

    def window(self, spectra=None, **kwargs):
        kwargs.setdefault("config", self.config)
        kwargs.setdefault("directory", str(self.directory))
        kwargs.setdefault("value", 50.)
        frame = self.module.MassDefectWindow(None, [self.spectrum] if spectra is None else spectra, **kwargs)
        self.addCleanup(self.app.Yield)
        self.addCleanup(lambda: frame and frame.Destroy())
        return frame

    def plot_doubles(self, frame):
        plots = []
        for index in range(1, 7):
            plot = Mock(flag=True, tickcolor="red", kdnorm=1.)
            plot.subplot1.get_xlim.return_value = (0., 300.)
            plot.subplot1.get_ylim.return_value = (0., 1.)
            setattr(frame, f"plot{index}", plot)
            plots.append(plot)
        return plots

    def test_total_and_single_projection_navigation_and_output(self):
        self.config.outfname = "sample"
        frame = self.window([self.spectrum, self.other], yvals=["5", "10"])
        self.assertTrue(frame.total)
        self.assertTrue(frame.flag2)
        self.assertEqual(frame.igrids.shape[0], 2)
        self.assertEqual(frame.igrids.shape[-1], 12)
        np.testing.assert_allclose(frame.datalist[0, :, 0], frame.datalist[1, :, 0])
        np.testing.assert_allclose(frame.datasum[:, 1], frame.datalist[:, :, 1].sum(axis=0))
        np.testing.assert_allclose(frame.data1d[:, 1], frame.igrids.sum(axis=(0, 1)))
        original = str(self.directory / "sample_Total_2D_Mass_Defects.txt")
        np.testing.assert_allclose(np.loadtxt(original), frame.data2d)
        with patch.object(self.module.ud, "kendrick_analysis", wraps=self.module.ud.kendrick_analysis) as transform:
            frame.makeplottotal()
            transform.assert_not_called()
            frame.on_next(None)
            self.assertEqual(frame.pos, 0)
            self.assertFalse(frame.total)
            self.assertEqual(self.config.defectcomparefiles[:2],
                             [str(self.directory / "5.0_2D_Mass_Defects.txt"), original])
            frame.on_back(None)
            self.assertEqual(frame.pos, 1)
            frame.makeplot()
            self.assertEqual(self.config.defectcomparefiles[1], str(self.directory / "5.0_2D_Mass_Defects.txt"))
            frame.makeplottotal()
            self.assertEqual(transform.call_count, 5)
        with patch.object(self.module.MassDefectExtractor, "MassDefectExtractorWindow") as extract, \
                patch.object(self.module, "MassDefectCompareWindow") as compare:
            frame.on_extract_window()
            frame.on_compare_window()
        self.assertEqual(self.config.kendrickmass, 50.)
        self.assertIs(extract.call_args.args[1], frame.dat3)
        np.testing.assert_array_equal(extract.call_args.args[3], [5., 10.])
        compare.assert_called_once_with(frame, None, config=self.config)

    def test_total_recomputes_for_reference_mass_and_fits_signed_defects(self):
        masses = np.concatenate([center + np.arange(-20., 21.) for center in (200, 300, 400)])
        peak_masses = np.array([190., 290., 390.])
        spectrum = np.column_stack((masses, np.isin(masses, peak_masses).astype(float)))
        self.config.defectparams = [9, 0, 0, 0, -1, -1]
        frame = self.window([spectrum, spectrum], value=60.)
        plot1, *_ = self.plot_doubles(frame)
        frame.ctlm0.SetValue("100")
        frame.getfromgui()
        for units in (0, 1):
            with self.subTest(units=units):
                frame.radiobox3.SetSelection(units)
                frame.makeplottotal()
                np.testing.assert_array_equal(np.unique(frame.data2d[:, 0]), [200, 300, 400])
                frame.on_linear_regression()
                np.testing.assert_array_equal(plot1.colorplotMD.call_args.args[0], [2, 3, 4])
                np.testing.assert_allclose(plot1.colorplotMD.call_args.args[1], peak_masses)
                self.assertIn("Intercept: -10.0", plot1.addtext.call_args.args[0])

    def test_known_defect_maps_and_saved_projections(self):
        spectrum = np.array([[10., 1], [14, 2], [18, 3], [22, 4]])
        self.config.defectparams = [2, 0, 0, 0, -1, -1]
        frame = self.window([spectrum], value=8.)
        np.testing.assert_allclose(frame.data2d, [
            [8, -0.25, 0], [8, 0.25, 0.25], [16, -0.25, 0.5],
            [16, 0.25, 0.75], [24, -0.25, 1], [24, 0.25, 0]])
        np.testing.assert_allclose(frame.data1d, [[-0.25, 1.5], [0.25, 1]])
        np.testing.assert_allclose(np.loadtxt(self.directory / "Total_1D_Mass_Defects.txt"),
                                   [[-0.25, 1.5], [0.25, 1]])
        frame.radiobox2.SetSelection(1)
        frame.radiobox3.SetSelection(1)
        frame.makeplottotal()
        np.testing.assert_allclose(frame.data2d, [
            [8, 2, 0.25], [8, 6, 0.5], [16, 2, 0.75], [16, 6, 1]])
        np.testing.assert_allclose(frame.data1d, [[2, 1], [6, 1.5]])

    def test_defaults_and_total_recovery_use_single_plot(self):
        with self.assertRaisesRegex(ValueError, "At least one"):
            self.window([])
        with patch.object(self.module.MassDefectWindow, "makeplottotal", side_effect=OSError("write failed")), \
                patch.object(self.module.os, "getcwd", return_value=str(self.directory)):
            frame = self.window(config=None, directory=None, value=None)
        self.assertEqual(frame.m0, 760.076)
        self.assertEqual(frame.directory, str(self.directory))
        self.assertFalse(frame.flag2)
        self.assertFalse(frame.total)
        self.assertEqual(frame.pos, 0)
        self.assertTrue((self.directory / "01D_Mass_Defects.txt").is_file())
        frame.on_save_fig(None)
        frame.on_save_fig_pdf(None)
        assert_figure_exports(self, self.directory, ("MassDefectFigure3",))

    def test_controls_units_bounds_and_invalid_transform(self):
        frame = self.window()
        frame.ctlm0.SetValue("nonnumeric")
        frame.getfromgui()
        self.assertEqual(frame.m0, 50.)
        frame.ctlm0.SetValue("0")
        with patch.object(self.module.ud, "kendrick_analysis") as transform:
            frame.makeplot()
            frame.makeplottotal()
            frame.ctlm0.SetValue("50")
            frame.ctlwindow.SetValue("invalid")
            frame.makeplot()
            frame.makeplottotal()
        transform.assert_not_called()
        frame.ctlwindow.SetValue("12")
        frame.radiobox3.SetSelection(1)
        frame.ctllowmass.SetValue("140")
        frame.getfromgui()
        self.assertEqual(frame.massrange, [140., 10000000000])
        frame.ctlhighmass.SetValue("260")
        frame.makeplot()
        self.assertEqual(frame.factor, 50.)
        self.assertEqual(frame.ylab, "Mass Defect (Da)")
        self.assertEqual(frame.massrange, [140., 260.])
        self.assertTrue(np.all((frame.plotdat[:, 0] >= 140) & (frame.plotdat[:, 0] <= 260)))
        frame.makeplottotal()
        self.assertEqual(frame.plotdat.shape, frame.datasum[39:160].shape)
        with patch.object(frame, "Destroy") as destroy:
            frame.on_close(None)
        destroy.assert_called_once()
        self.assertEqual(frame.config.molig, 50.)
        with patch.object(frame, "config", None), patch.object(frame, "Destroy") as destroy:
            frame.on_close(None)
        destroy.assert_called_once()

    def test_zero_signal_and_invalid_colormap(self):
        empty = np.column_stack((self.spectrum[:, 0], np.zeros(len(self.spectrum))))
        self.config.peakcmap = "missing-colormap"
        frame = self.window([empty, empty], yvals=["control", "sample"])
        self.assertEqual(frame.colormap.name, "rainbow")
        np.testing.assert_array_equal(frame.yvals, [0, 1])
        np.testing.assert_array_equal(frame.data2d[:, 2], 0.)
        np.testing.assert_array_equal(frame.dat3, 0.)
        frame.yvals = None
        frame.make_list_plots()
        np.testing.assert_array_equal(frame.yvals, [0, 1])
        np.testing.assert_array_equal(np.loadtxt(self.directory / "Mass_Defect_Grid.txt"), 0.)

    def test_plot_and_file_failures_leave_other_plots_available(self):
        frame = self.window([self.spectrum, self.other])
        plots = self.plot_doubles(frame)
        for plot, name in zip(plots, ["colorplotMD", "contourplot", "plotrefreshtop",
                                       "colorplotMD", "plotrefreshtop", "contourplot"]):
            getattr(plot, name).side_effect = RuntimeError("plot failed")
        with patch.object(self.module.np, "savetxt", side_effect=OSError("write failed")):
            frame.makeplot()
            frame.make_list_plots()
        for plot in plots:
            plot.clear_plot.assert_called_once()
        frame.makeplottotal()
        for plot in plots:
            self.assertEqual(plot.clear_plot.call_count, 2)

    def test_peak_overlay_uses_the_same_units_as_contour(self):
        pks = self.peaks_type()
        pks.add_peaks([[115., 10.], [240., 4.]])
        frame = self.window(pks=pks)
        datafile = self.directory / "Peaks_Mass_Defects.txt"
        frame.on_peaks(None)
        np.testing.assert_allclose(np.loadtxt(datafile), [[100., 0.3], [200., 0.8]])
        frame.radiobox3.SetSelection(1)
        frame.makeplot()
        frame.on_peaks(None)
        np.testing.assert_allclose(np.loadtxt(datafile), [[100., 15.], [200., 40.]])
        original = datafile.read_bytes()
        frame.ctlm0.SetValue("0")
        frame.on_peaks(None)
        frame.ctlm0.SetValue("50")
        frame.pks = self.peaks_type()
        frame.on_peaks(None)
        self.assertEqual(original, datafile.read_bytes())

    def test_figure_formats_include_only_available_plots(self):
        self.config.outfname = "fig"
        frame = self.window([self.spectrum, self.other])
        plots = self.plot_doubles(frame)
        for index, plot in enumerate(plots):
            plot.flag = index % 2 == 0
        frame.on_save_fig(None)
        frame.on_save_fig_pdf(None)
        for index, plot in enumerate(plots, 1):
            if plot.flag:
                assert_figure_exports(self, self.directory, (f"fig_MassDefectFigure{index}",),
                                      save=plot.on_save_fig)
            else:
                plot.on_save_fig.assert_not_called()
        for plot in plots:
            plot.flag = not plot.flag
        frame.on_save_fig(None)
        frame.on_save_fig_pdf(None)
        for plot in plots:
            self.assertEqual(plot.on_save_fig.call_count, 2)

    def test_prediction_lines_and_oligomer_label_offsets(self):
        frame = self.window([self.spectrum, self.other])
        _, plot2, _, _, plot5, plot6 = self.plot_doubles(frame)
        dialog = Mock(value="115")
        with patch.object(self.module.miscwindows, "SingleInputDialog", return_value=dialog):
            frame.on_add_line(None)
            np.testing.assert_allclose(plot2.subplot1.plot.call_args.args[1], (0.3, 0.3))
            plot6.subplot1.get_ylim.side_effect = RuntimeError("plot unavailable")
            dialog.value = "0.25"
            frame.on_add_line(None)
            plot6.subplot1.get_ylim.side_effect = None
            np.testing.assert_allclose(plot2.subplot1.plot.call_args.args[1], (0.25, 0.25))
            dialog.value = "invalid"
            frame.on_add_line(None)
            self.assertEqual(plot2.subplot1.plot.call_count, 2)
            frame.datalist = frame.datalist[:1]
            frame.xtype = 1
            dialog.value = "12"
            frame.on_add_line(None)
            np.testing.assert_allclose(plot2.subplot1.plot.call_args.args[1], (12., 12.))

        dialog = Mock(values=["100", "50", "0", "2", "1"])
        with patch.object(self.module.miscwindows, "MultiInputDialog", return_value=dialog):
            frame.xtype = 0
            frame.datalist = np.stack([self.spectrum, self.spectrum])
            frame.on_add_multilines(None)
            annotations = [entry.args for entry in plot2.addtext.call_args_list]
            self.assertEqual([args[0] for args in annotations], ["0", "1", "2"])
            self.assertGreater(annotations[0][1], annotations[1][1])
            self.assertGreater(annotations[1][1], annotations[2][1])
            plot5.addtext.side_effect = RuntimeError("plot unavailable")
            frame.on_add_multilines(None)
            frame.datalist = frame.datalist[:1]
            frame.xtype = 1
            frame.on_add_multilines(None)
            self.assertEqual(plot2.addtext.call_args.args[2], 200.)
            dialog.values = ["invalid"]
            frame.on_add_multilines(None)
            self.assertEqual(plot2.addtext.call_count, 9)

    def test_fit_labels_regression_and_center_of_mass(self):
        frame = self.window()
        plot1, _, plot3, *_ = self.plot_doubles(frame)
        defect = np.array([0., 0.2, 0.4])
        frame.data1d = np.column_stack((defect, [2., 6., 3.]))
        peaks = np.array([[0., 2.], [0.4, 3.]])
        fit = Mock()
        fit.perform_fit.return_value = (np.ones(3), np.array([[-1.], [0.2], [1.]]))
        with patch.object(self.module.ud, "peakdetect", return_value=peaks), \
                patch.object(self.module, "MassFitter", return_value=fit) as fitter:
            frame.on_fit(None)
            np.testing.assert_allclose(fitter.call_args.args[0][:, 1], [0., 4., 1.])
            self.assertEqual(plot3.addtext.call_count, 2)
            frame.on_label_peaks()
            self.assertEqual(plot3.addtext.call_count, 6)
            mass, defects = np.meshgrid([100., 150., 200.], defect, indexing="ij")
            frame.data2d = np.column_stack((mass.ravel(), defects.ravel(), np.diag([1., 1., 1.]).ravel()))
            frame.config.peakthresh = 0.1
            frame.m0, frame.xtype = 50, 1
            frame.on_linear_regression()
            self.assertEqual(plot1.addtext.call_args.args[0],
                             "Slope: 50.2\nIntercept: -0.4\nInt./RefMass: -0.008")
            output = StringIO()
            with redirect_stdout(output):
                frame.on_com()
            self.assertIn("0.0 125.0", output.getvalue())
            self.assertIn("0.4 175.0", output.getvalue())
            np.testing.assert_allclose(plot1.plotrefreshtop.call_args.args[1], [100., 150., 200.])
