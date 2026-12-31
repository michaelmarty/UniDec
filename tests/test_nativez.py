"""Charge-offset extraction, fitting, and persistence in the wx dialog."""

from importlib.util import find_spec
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import assert_figure_exports, has_gui_display
from unidec.modules.peakstructure import Peaks


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestNativeZ(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules import nativez

        cls.module = nativez
        cls.wx = nativez.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.config = self.module.UniDecConfig()
        self.config.outfname = str(Path(folder.name) / "sample")
        self.config.udir = folder.name
        self.config.massbins = 1
        self.config.peakwindow = 1
        self.mass = np.array([1000., 1001., 1002., 1003., 1004.])
        self.charge = np.array([2, 3, 4])
        self.grid = np.array([[1, 0, 0], [2, 3, 0], [5, 0, 6], [2, 4, 0], [1, 0, 0]])
        self.pks = Peaks()
        self.pks.add_peaks([(1002, 5), (1003, 4)])
        self.pks.peaks[0].integralrange = [1001, 1003]

    def offset(self, value, color=(255, 0, 0, 255)):
        offset = self.module.Zoffset()
        offset.make(value, 1, 0, color, "o")
        return offset

    def dialog(self, saved=True):
        if saved:
            self.config.zoffs = [self.offset(0, (255, 0, 0)), self.offset(1)]
        with patch.object(self.wx, "GetDisplaySize", return_value=(900, 800)):
            dialog = self.module.NativeZ(self.frame)
        dialog.initialize_interface(self.mass, self.charge, self.grid.ravel(), self.config, self.pks)
        return dialog

    def test_default_detection_and_reset(self):
        with patch.object(self.wx, "GetDisplaySize", return_value=(2000, 1400)):
            dialog = self.module.NativeZ(self.frame)
        dialog.initialize_interface(self.mass, self.charge, self.grid, None, self.pks)
        np.testing.assert_array_equal(dialog.igrid, self.grid)
        self.assertTrue(dialog.zoffs)
        self.assertEqual(dialog.zlistctrl.ultimateList.GetItemCount(), len(dialog.zoffs))
        with patch.object(dialog.plot7, "plot_native_z", side_effect=RuntimeError("plot unavailable")):
            dialog.make_plot_7(None)
        peaks = np.column_stack((np.linspace(-4, 3, 8), np.ones(8)))
        with patch.object(self.module.ud, "peakdetect", return_value=peaks):
            dialog.on_reset(None)
        self.assertEqual(dialog.zlistctrl.ultimateList.GetItemCount(), 8)
        self.assertEqual(dialog.zlistctrl.return_data()[7].marker, dialog.zlistctrl.return_data()[0].marker)

    def test_fit_delete_and_replot_use_edited_rows(self):
        dialog = self.dialog()
        rows = dialog.zlistctrl.ultimateList
        self.assertEqual(tuple(rows.GetItemWindow(0, col=3).GetColour()), (255, 0, 0, 255))
        dialog.on_add(None)
        rows.SetStringItem(2, 0, "50")
        rows.GetItemWindow(0, col=6).SetValue("-1")
        rows.GetItemWindow(0, col=7).SetValue("2")
        dialog.on_replot(None)
        self.assertEqual(dialog.zoffs[0].nstate, -1)
        self.assertEqual(dialog.zoffs[0].extractwidth, 2)
        self.assertEqual(dialog.zoffs[2].intensity, 0)
        dialog.on_delete(Mock(GetId=Mock(return_value=dialog.zoffs[2].id)))
        self.assertEqual(rows.GetItemCount(), 2)
        fits = [[-0.25, 1, 2], [1.25, 0.5, 3]]
        with patch.object(self.module.MassFitter, "MassFitter") as fitter:
            fitter.return_value.perform_fit.return_value = (None, fits)
            dialog.fit(None)
            fitter.return_value.perform_fit.assert_called_once_with("nonorm", "smallguess")
            np.testing.assert_allclose(fitter.call_args.args[1][:, 0], [0, 1])
            self.assertEqual(rows.GetItem(0, 0).GetText(), "-0.25")
            self.assertAlmostEqual(dialog.zoffs[1].intensity, 3 / (0.5 * np.sqrt(2 * np.pi)))
            self.assertEqual(dialog.plot1.subplot1.lines[-1].get_label(), "Fit")
            fitter.reset_mock()
            with patch.object(rows, "DeleteItemWindow", side_effect=RuntimeError("window already deleted")):
                dialog.zlistctrl.super_delete()
            dialog.fit(None)
            fitter.assert_not_called()

    def test_box_and_gaussian_extraction_exports(self):
        dialog = self.dialog()
        offsets = np.array([-1., 0., 2.])
        dialog.offset_grid = np.tile(offsets, (len(self.mass), 1))
        dialog.ctlmassoffset.SetValue("25")
        dialog.zlistctrl.ultimateList.GetItemWindow(1, col=6).SetValue("1")
        dialog.extract(None)
        actual = np.loadtxt(self.config.output_file("extracted_intensities0.txt"))
        np.testing.assert_allclose(actual, np.column_stack((self.mass, self.grid[:, :2].sum(axis=1))))
        shifted = np.loadtxt(self.config.output_file("extracted_intensities1.txt"))
        np.testing.assert_allclose(shifted[:, 0], self.mass + 25)
        np.testing.assert_allclose(shifted[:, 1], self.grid[:, 1])
        heights = np.loadtxt(self.config.output_file("total_extracted_heights.txt"))
        np.testing.assert_array_equal(heights[:, :2], [[1002, 40], [1003, 40]])
        np.testing.assert_allclose(heights[:, 2], [5 / 6, 1])
        self.assertEqual(dialog.plot4.subplot1.get_xlabel(), "Subunit Number")
        areas = np.loadtxt(self.config.output_file("extracted_areas.txt"))
        np.testing.assert_array_equal(areas, [[5, 0], [0, 0]])

    def test_peak_extraction_without_peaks_or_signal_and_save_failure(self):
        dialog = self.dialog()
        for missing in (None, Peaks(), Mock(masses=None)):
            dialog.pks = missing
            dialog.peak_extract()
        dialog.pks = self.pks
        dialog.offset_grid.fill(100)
        dialog.extract(None)
        np.testing.assert_array_equal(np.loadtxt(self.config.output_file("extracted_heights.txt")), np.zeros((2, 2)))
        self.assertFalse(dialog.plot3.flag)
        self.assertFalse(Path(self.config.output_file("extracted_areas.txt")).exists())
        with patch.object(self.module.np, "savetxt", side_effect=OSError("read-only")) as save:
            dialog.peak_extract()
        save.assert_called_once()

    def test_save_active_figures_and_modal_config_updates(self):
        dialog = self.dialog()
        with patch.object(dialog.plot1, "on_save_fig") as save1, patch.object(dialog.plot2, "on_save_fig") as save2:
            dialog.save_figures(None)
        save1.assert_called_once_with(None, self.config.output_file("NativeZ_Figure1.pdf"))
        save2.assert_not_called()
        path = Path(self.config.output_file("NativeZ_Figure7.pdf"))
        assert_figure_exports(self, path.parent, (path.stem,), ("pdf",))

        dialog.ctlmassoffset.SetValue("42")
        dialog.ctlfilt.SetSelection(1)
        self.wx.CallAfter(dialog.on_close, None)
        self.assertEqual(dialog.ShowModal(), self.wx.ID_OK)
        self.assertEqual(self.config.massoffset, 42)
        self.assertEqual(self.config.extractshape, 1)
        canceled = self.dialog(saved=False)
        canceled.ctlmassoffset.SetValue("17")
        self.wx.CallAfter(canceled.on_close_cancel, None)
        self.assertEqual(canceled.ShowModal(), self.wx.ID_CANCEL)
        self.assertEqual(self.config.massoffset, 42)
