"""Exercise the plots and file controls in the mass defect comparison window."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMassDefectComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules.isolated_packages import MD_compare

        cls.module = MD_compare
        cls.wx = MD_compare.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.first_path = str(Path(directory.name) / "first.txt")
        self.second_path = str(Path(directory.name) / "second.txt")
        masses = np.repeat([100., 200., 300.], 2)
        defects = np.tile([0.25, 0.75], 3)
        self.first = np.column_stack((masses, defects, [1., 2., 3., 1., 1., 2.]))
        self.second = np.column_stack((masses, defects, [3., 1., 2., 4., 1., 1.]))
        np.savetxt(self.first_path, self.first)
        np.savetxt(self.second_path, self.second)

    def window(self, **kwargs):
        frame = self.module.MassDefectCompareWindow(None, **kwargs)
        self.addCleanup(self.destroy, frame)
        return frame

    def destroy(self, frame):
        if frame and not frame.IsBeingDeleted():
            frame.Destroy()
        self.app.Yield()

    def assert_overlay(self, frame):
        self.assertTrue(frame.plot1.flag)
        self.assertTrue(frame.plot2.flag)
        images = frame.plot3.subplot1.images
        self.assertEqual(len(images), 3)
        for image, dataset in zip(images[1:], (self.first, self.second)):
            intensities = dataset[:, 2].reshape(3, 2).T
            np.testing.assert_allclose(image.get_array(), intensities / intensities.max())

    def test_in_memory_data_renders_and_cancel_preserves_the_comparison(self):
        data = [self.first, self.second]
        frame = self.window(datalist=data)
        self.assertIs(frame.datalist, data)
        self.assertEqual(frame.ctlf1.GetValue(), "")
        self.assertEqual(frame.ctlf2.GetValue(), "")
        self.assert_overlay(frame)
        with patch.object(self.wx, "FileDialog") as choose:
            choose.return_value.ShowModal.return_value = self.wx.ID_CANCEL
            frame.on_f1button()
            frame.on_f2button()
        self.assertEqual(choose.return_value.Destroy.call_count, 2)
        self.assertIs(frame.datalist, data)
        self.assert_overlay(frame)

    def test_file_controls_rerender_and_clear_stale_plots(self):
        config = self.module.unidecstructure.UniDecConfig()
        config.defectcomparefiles = [self.first_path, self.second_path]
        config.defectparams = [20, 0, 1, 0]
        config.outfname = "comparison"
        frame = self.window(config=config)
        self.assertEqual((frame.nbins, frame.transformmode, frame.centermode, frame.xtype), (20, 0, 1, 0))
        self.assertEqual(frame.outfname, "comparison_")
        self.assert_overlay(frame)

        frame.ctlf1.SetValue(self.first_path + ".missing")
        frame.on_replot()
        self.assertIsNone(frame.datalist[0])
        self.assertTrue(frame.plot2.flag)
        self.assertFalse(frame.plot1.flag)
        self.assertFalse(frame.plot3.flag)
        with patch.object(self.wx, "FileDialog") as choose:
            dialog = choose.return_value
            dialog.ShowModal.return_value = self.wx.ID_OK
            dialog.GetPath.return_value = self.first_path
            frame.on_f1button()
            self.assert_overlay(frame)
            dialog.GetPath.return_value = self.second_path + ".missing"
            frame.on_f2button()
            self.assertTrue(frame.plot1.flag)
            self.assertFalse(frame.plot2.flag)
            self.assertFalse(frame.plot3.flag)
            dialog.GetPath.return_value = self.second_path
            frame.on_f2button()
            self.assert_overlay(frame)
        self.assertEqual(dialog.Destroy.call_count, 3)
        self.assertTrue(frame.Close())
        self.app.Yield()

    def test_empty_window_allows_later_file_selection(self):
        frame = self.window()
        self.assertEqual(frame.datalist, [None, None])
        self.assertFalse(frame.plot3.flag)
        frame.ctlf1.SetValue(self.first_path)
        frame.ctlf2.SetValue(self.second_path)
        frame.on_replot()
        self.assert_overlay(frame)

    def test_comparison_overlay_can_preserve_mass_units(self):
        frame = self.window()
        self.first[:, 0] *= 1000
        self.second[:, 0] *= 1000
        frame.plot3.make_compare_color_plot(self.first, self.second, test_kda=False, ylab="Mass defect")
        self.assertTrue(frame.plot3.flag)
        self.assertEqual(frame.plot3.datalims, [100_000, 0.25, 300_000, 0.75])
        self.assertEqual(frame.plot3.subplot1.get_ylabel(), "Mass defect")
        self.assertEqual(frame.plot3.subplot1.images[1].get_extent(), [100_000, 300_000, 0.25, 0.75])

    def test_constructor_opens_both_requested_files(self):
        frame = self.window()
        frame.ctlf1.SetValue(self.first_path)
        frame.ctlf2.SetValue(self.second_path)
        frame.on_replot()
        self.assert_overlay(frame)
