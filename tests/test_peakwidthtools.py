"""Fit synthetic profiles through the real one- and two-dimensional dialogs."""

from importlib.util import find_spec
import unittest

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestPeakWidthTools(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import peakwidthtools
        from unidec.modules.unidecstructure import UniDecConfig
        from unidec.tools import make_peak_shape

        cls.wx, cls.tools, cls.config_type = wx, peakwidthtools, UniDecConfig
        cls.shape = staticmethod(make_peak_shape)
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)
        self.config = self.config_type()
        self.config.initialize()
        self.config.psfun = 1
        self.config.mzsig, self.config.dtsig, self.config.zzsig = 1., 0.5, 3.
        self.mz = np.linspace(94., 106., 81)
        self.dt = np.linspace(6., 14., 81)
        self.profile = np.column_stack((self.mz, self.shape(self.mz, 1, 2., 100.)))
        intensities = np.outer(self.profile[:, 1], self.shape(self.dt, 0, 1.2, 10.))
        self.grid = np.column_stack((np.repeat(self.mz, len(self.dt)), np.tile(self.dt, len(self.mz)),
                                     intensities.ravel()))

    def close_modal(self, dialog, handler, result):
        errors = []

        def close():
            try:
                handler(None)
            except Exception as error:
                errors.append(error)
                dialog.EndModal(self.wx.ID_CANCEL)

        self.wx.CallAfter(close)
        code = dialog.ShowModal()
        if errors:
            raise errors[0]
        self.assertEqual(code, result)

    def test_1d_guess_fit_reset_and_apply_peak_width(self):
        dialog = self.tools.PeakTools1d(self.frame)
        dialog.initialize_interface(self.config, self.profile)
        dialog.plot1.subplot1.set_xlim(96, 104)
        dialog.on_plot(None)
        self.assertTrue(np.all((dialog.centdat[:, 0] > 96) & (dialog.centdat[:, 0] < 104)))
        self.assertEqual(dialog.plot1.subplot1.lines[-1].get_label(), "Peak Shape Guess")

        dialog.on_reset(None)
        self.assertEqual(float(dialog.ctlmzsig.GetValue()), 1.)
        np.testing.assert_array_equal(dialog.centdat, self.profile[1:-1])
        dialog.on_fit(None)
        self.assertAlmostEqual(float(dialog.ctlmzsig.GetValue()), 2., places=5)
        self.assertAlmostEqual(float(dialog.resbox.GetValue()), 50., places=4)
        self.assertLess(float(dialog.errorbox.GetValue()), 1e-8)
        self.close_modal(dialog, dialog.on_close, self.wx.ID_OK)
        self.assertAlmostEqual(self.config.mzsig, 2., places=5)
        self.assertEqual(self.config.psfun, 1)

    def test_1d_cancel_preserves_settings(self):
        dialog = self.tools.PeakTools1d(self.frame)
        dialog.initialize_interface(self.config, self.profile)
        dialog.ctlpsfun.SetSelection(2)
        dialog.ctlmzsig.SetValue("4")
        self.close_modal(dialog, dialog.on_close_cancel, self.wx.ID_CANCEL)
        self.assertEqual((self.config.psfun, self.config.mzsig), (1, 1.))

    def test_2d_fit_flips_between_mz_and_drift_and_saves_both_widths(self):
        self.config.imflag = 1
        dialog = self.tools.PeakTools2d(self.frame)
        dialog.initialize_interface(self.grid, self.profile, self.config)
        self.assertEqual(dialog.label, "Drift Time")
        dialog.on_reset(None)
        self.assertEqual(float(dialog.ctlsigguess.GetValue()), 1.)
        dialog.on_plot(None)
        dialog.on_fit(None)
        self.assertAlmostEqual(float(dialog.outmzsig.GetValue()), 2., places=5)

        dialog.on_flip(None)
        np.testing.assert_array_equal(dialog.data[:, 0], self.dt)
        self.assertEqual(dialog.ctlpsfun.GetSelection(), 0)
        self.assertEqual(float(dialog.ctlsigguess.GetValue()), self.config.dtsig)
        dialog.on_reset(None)
        self.assertEqual(float(dialog.ctlsigguess.GetValue()), self.config.dtsig)
        dialog.on_plot(None)
        self.assertEqual(dialog.plot1.subplot1.get_xlabel(), "Drift Time")
        dialog.on_fit(None)
        self.assertAlmostEqual(float(dialog.outdtsig.GetValue()), 1.2, places=5)
        self.assertLess(float(dialog.errorbox.GetValue()), 1e-8)
        dialog.on_flip(None)
        self.assertIs(dialog.data, self.profile)
        self.assertEqual(dialog.ctlpsfun.GetSelection(), 1)
        dialog.on_flip(None)
        self.assertAlmostEqual(float(dialog.ctlsigguess.GetValue()), 1.2, places=5)
        np.testing.assert_allclose(dialog.data[:, 1], self.grid.reshape(len(self.mz), len(self.dt), 3)[40, :, 2])
        dialog.on_flip(None)
        self.close_modal(dialog, dialog.on_close, self.wx.ID_OK)
        self.assertAlmostEqual(self.config.mzsig, 2., places=5)
        self.assertAlmostEqual(self.config.dtsig, 1.2, places=5)
        self.assertEqual(self.config.psfun, 1)

    def test_charge_width_target_and_cancel(self):
        self.config.imflag = 0
        for accept in (False, True):
            with self.subTest(accept=accept):
                dialog = self.tools.PeakTools2d(self.frame)
                dialog.initialize_interface(self.grid, self.profile, self.config, width_field="zzsig")
                self.assertEqual(dialog.label, "Charge")
                dialog.on_flip(None)
                self.assertEqual(float(dialog.ctlsigguess.GetValue()), 3.)
                dialog.on_flip(None)
                self.assertEqual(float(dialog.ctlsigguess.GetValue()), 1.)
                dialog.on_flip(None)
                dialog.outmzsig.SetValue("2")
                dialog.outdtsig.SetValue("4")
                if accept:
                    self.close_modal(dialog, dialog.on_close, self.wx.ID_OK)
                else:
                    self.close_modal(dialog, dialog.on_close_cancel, self.wx.ID_CANCEL)
                self.assertEqual(self.config.zzsig, 4. if accept else 3.)
                self.assertEqual(self.config.dtsig, 0.5)
                self.assertEqual(self.config.psfun, 1)
