"""Exercise UniDec, CD, and MetaUniDec parameter panels with real wx controls."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import has_gui_display
from unidec._version import __version__


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestParameterPanels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.metaunidec.gui_elements import ud_cont_meta
        from unidec.modules.gui_elements import CD_controls, ChromCD_controls, ud_controls
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx = wx
        cls.ms = ud_controls
        cls.cd = CD_controls
        cls.chrom_cd = ChromCD_controls
        cls.meta = ud_cont_meta
        cls.config_type = UniDecConfig
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        dialog = patch.object(self.wx, "MessageBox", side_effect=AssertionError("Unexpected modal dialog"))
        dialog.start()
        self.addCleanup(dialog.stop)

    def make_panel(self, module, *, im=False, chrom=False, icon=None, denoise=False, network=False):
        wx = self.wx
        frame = wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(frame.Destroy)
        frame.CreateStatusBar(5)
        frame.menu = SimpleNamespace(advancedmenu=Mock())
        frame.extractchoices = {0: "Height", 1: "Local Max", 2: "Area"}
        config = self.config_type()
        if module in (self.cd, self.chrom_cd):
            config.cdms_defaults()
        config.imflag = int(im)
        raw = np.array([[210., 4.], [180., 2.]])
        data = SimpleNamespace(rawdata=raw, rawdata3=np.array([[210., 8., 4.], [180., 3., 2.]]),
                               spectra=[SimpleNamespace(rawdata=raw)])
        presenter = Mock(eng=SimpleNamespace(data=data))
        if icon is None:
            icon = Path(__file__).resolve().parents[1] / "unidec" / "bin" / "logo.ico"
        options = {"chrom_mode": chrom} if module is self.meta else {}
        with patch.object(self.ms.denoiser, "available", return_value=denoise), \
                patch.object(config, "net_available", return_value=network):
            panel = module.main_controls(frame, config, presenter, frame, str(icon), **options)
        panel.import_config_to_gui()
        return panel, config, presenter

    def command(self, parent, source, event_type):
        event = self.wx.CommandEvent(event_type.typeId, source.GetId())
        event.SetEventObject(source)
        self.assertTrue(parent.GetEventHandler().ProcessEvent(event))

    def test_smart_binning_dropdown_round_trip_and_unknown_value(self):
        panel, config, _ = self.make_panel(self.ms)
        config.mzbins = .5
        self.assertEqual(list(panel.ctlbintype.GetStrings())[-2:],
                         ['Linear Smart', 'Linear Resolution Smart'])
        for mode in (0, 1, 2, 3, 4, 5, 6, 99, -1):
            with self.subTest(mode=mode):
                config.linflag = mode
                panel.import_config_to_gui()
                expected = mode if 0 <= mode <= 6 else 2
                self.assertEqual(panel.ctlbintype.GetSelection(), expected)
                panel.export_gui_to_config()
                self.assertEqual(config.linflag, expected)
        for mode in (5, 6):
            panel.ctlbintype.SetSelection(mode)
            panel.export_gui_to_config()
            self.assertEqual(config.linflag, mode)

    def test_presenter_parameter_bindings(self):
        import importlib

        cases = (
            ("unidec.Launcher", "UniDecLauncher", dict(launcher_layout=True)),
            ("unidec.GUniDec", "UniDecApp", dict(has_lazy_workflows=True, has_peak_picking_fields=True)),
            ("unidec.UniDecIM", "UniDecIMApp", dict(has_suppression_controls=True)),
            ("unidec.MetaUniDec", "UniDecApp", dict(has_suppression_controls=True,
                                                 has_chrom_width=False, has_peak_picking_fields=True)),
            ("unidec.UniChrom", "ChromApp", dict(has_suppression_controls=True,
                                               has_chrom_width=True, has_chrom_spectrum_menu=True)),
            ("unidec.UniDecCD", "UniDecCDApp", dict(has_full_stack_button=False, has_peak_picking_fields=True)),
            ("unidec.UniChromCD", "UniChromCDApp", dict(has_full_stack_button=True,
                                                     has_cd_chromatogram_type=True)),
        )
        for module_name, class_name, options in cases:
            with self.subTest(module=module_name):
                presenter_type = getattr(importlib.import_module(module_name), class_name)
                with patch.object(self.wx, "App", return_value=self.app), \
                        patch.object(presenter_type, "on_load_default", create=module_name == "unidec.Launcher"), \
                        patch("sys.argv", ["unittest", "-v", "tests.test_parameter_panels"]), \
                        patch("unidec.Launcher.Lview.button8", side_effect=AssertionError("Opened UniChrom")):
                    with patch("sys.argv", ["launcher"]):
                        presenter = presenter_type(ignore_args=True)
                try:
                    with patch.object(self.wx, "App", return_value=self.app):
                        check_window_parameters(presenter, module_name, **options)
                finally:
                    presenter.view.Destroy()
                    self.app.Yield()

    def test_single_parameter_controls_validate_and_save(self):
        from unidec.modules.gui_elements.parameter_controls import NumericParameterCtrl, ParameterRadioBox

        parent = self.wx.Frame(None)
        self.addCleanup(parent.Destroy)
        config = self.config_type()
        radio = ParameterRadioBox(parent, choices=["First", "Second"])
        radio.spec = SimpleNamespace(attribute="imflag")
        radio.selection_type = int
        radio.fallback = None
        config.imflag = 2
        with self.assertRaisesRegex(ValueError, "imflag selection 2 is out of range"):
            radio.load(config)

        numeric = NumericParameterCtrl(parent, "minmz", (-1, -1))
        numeric.SetValue("123.5")
        numeric.save(config)
        self.assertEqual(config.minmz, 123.5)

    def test_configuration_and_range_round_trip(self):
        for module in (self.ms, self.cd, self.chrom_cd, self.meta):
            with self.subTest(module=module.__name__):
                panel, config, presenter = self.make_panel(module)
                self.command(panel.parent, panel.openbutton, self.wx.EVT_BUTTON)
                presenter.on_open.assert_called_once()
                config.minmz, config.maxmz = 111., 222.
                config.adductmass, config.msig, config.molig = -1.25, 2., 42.
                panel.import_config_to_gui()
                self.assertTrue(panel.ctlnegmode.GetValue())
                self.assertIn("42", panel.parent.GetStatusBar().GetStatusText(4))
                self.assertEqual(float(panel.ctlminmz.GetValue()), 111.)
                config.batchflag = 1
                config.minmz = 115.
                panel.import_config_to_gui()
                self.assertEqual(float(panel.ctlminmz.GetValue()), 111.)
                config.batchflag = 2
                panel.import_config_to_gui()
                self.assertEqual(float(panel.ctlminmz.GetValue()), 115.)
                panel.ctlminmz.ChangeValue("")
                panel.ctlmaxmz.ChangeValue("")
                if module in (self.ms, self.meta):
                    panel.ctlbinsize.ChangeValue("0.5")
                panel.export_gui_to_config()
                self.assertEqual((config.minmz, config.maxmz, config.adductmass), (180., 210., -1.25))
                presenter.eng.data.rawdata = np.empty((0, 2))
                presenter.eng.data.spectra[0].rawdata = np.empty((0, 2))
                panel.export_gui_to_config()
                self.assertIsNone(config.minmz)
                self.assertIsNone(config.maxmz)
                if module in (self.ms, self.meta):
                    panel.ctlbinsize.ChangeValue("0")
                    panel.export_gui_to_config()
                    self.assertEqual(config.linflag, 2)

    def test_fold_shortcuts_select_the_expected_sections(self):
        cases = (
            (self.ms, False, ({0, 1}, {2, 3, 4}, {5, 6}, {0, 2, 3, 5})),
            (self.cd, False, ({0, 1}, {2, 3, 4}, {5, 6}, {0, 2, 3, 5})),
            (self.chrom_cd, False, ({0, 1}, {7, 8, 9}, {10, 11}, {0, 2, 7, 8, 10})),
            (self.meta, False, ({0}, {1, 2, 3}, {4, 5}, {0, 1, 2, 4})),
        )
        for module, chrom, expected in cases:
            with self.subTest(module=module.__name__):
                panel, _, _ = self.make_panel(module, chrom=chrom)
                folds = panel.foldpanels
                count = folds.GetCount()
                for button, expanded in zip(
                    (panel.bluebutton, panel.yellowbutton, panel.redbutton, panel.mainbutton,
                     panel.collapsebutton, panel.expandbutton), (*expected, set(), set(range(count))),
                ):
                    self.command(panel.parent, button, self.wx.EVT_BUTTON)
                    self.assertEqual({i for i in range(count) if folds.GetFoldPanel(i).IsExpanded()}, expanded)

    def test_restraint_dialog_cancel_accept_and_reuse(self):
        for module in (self.ms, self.cd, self.meta):
            panel, config, presenter = self.make_panel(module)
            options = []
            if module is not self.cd:
                options.extend([
                    (panel.ctlmanualassign, panel.on_check_manual, presenter.on_manual, "manuallist"),
                    (panel.ctlmasslistflag, panel.on_mass_list, presenter.on_mass_tools, "masslist"),
                ])
            if module is not self.meta:
                options.append((panel.ctlsmashflag, panel.on_check_smash, presenter.on_smash_window, "smashlist"))
            for checkbox, handler, dialog, name in options:
                with self.subTest(module=module.__name__, restraint=name):
                    checkbox.SetValue(True)
                    handler(None)
                    self.assertFalse(checkbox.GetValue())
                    dialog.assert_called_once_with(None)
                    dialog.side_effect = lambda event: setattr(config, name, [[100, 1]])
                    checkbox.SetValue(True)
                    handler(None)
                    self.assertTrue(checkbox.GetValue())
                    handler(None)
                    self.assertEqual(dialog.call_count, 2)

    def test_smoothing_shortcuts_and_custom_values(self):
        for module in (self.ms, self.cd, self.meta):
            panel, config, _ = self.make_panel(module)
            smooth = "1e-6" if module is self.cd else "1"
            z = panel.ctlcdzsig if module is self.cd else panel.ctlzzsig
            for text, checkbox, handler in (
                (z, panel.ctlzsmoothcheck, panel.on_z_smooth),
                (panel.ctlmsig, panel.ctlmsmoothcheck, panel.on_m_smooth),
            ):
                for state in (1, 0, 2):
                    text.ChangeValue("8")
                    checkbox.Set3StateValue(state)
                    handler(None)
                    self.assertEqual(float(text.GetValue()), float(("0", smooth, "8")[state]))
                for value, state in (("0", 0), (smooth, 1), ("8", 2), ("bad", 2)):
                    text.ChangeValue(value)
                    panel.update_quick_controls()
                    self.assertEqual(checkbox.Get3StateValue(), state)
                text.ChangeValue("0")
            for text, choice, settings in (
                (panel.ctlbeta, panel.ctlbselect, panel.betasettings),
                (panel.ctlpsig, panel.ctlpselect, panel.psigsettings),
            ):
                for expected, value in enumerate((*settings[:3], 43)):
                    text.ChangeValue(str(value))
                    panel.update_quick_controls()
                    self.assertEqual(choice.GetSelection(), expected)
                self.assertEqual(settings[3], 43)
                text.ChangeValue("invalid")
                panel.update_quick_controls()
                self.assertEqual(choice.GetSelection(), 3)
                self.assertEqual(settings[3], -1)
                text.ChangeValue("43")
            panel.update_quick_controls()
            panel.on_p_select(None)
            panel.on_b_select(None)
            self.assertEqual((config.psig, config.beta), (43., 43.))
            panel.update_flag = False
            panel.ctlmsig.ChangeValue("9")
            panel.update_quick_controls()
            self.assertEqual(panel.ctlmsmoothcheck.Get3StateValue(), 0)
            panel.on_mousewheel(None)

    def test_peak_width_and_background_quick_controls(self):
        for module in (self.ms, self.meta):
            panel, config, _ = self.make_panel(module)
            config.automzsig, config.autopsfun = 2.5, 1
            for state in (1, 0, 2):
                panel.ctlmzsig.ChangeValue("7")
                panel.ctlpeakwidthcheck.Set3StateValue(state)
                panel.on_pw_check(None)
                self.assertEqual(config.mzsig, (0, 2.5, 7)[state])
            for value, shape, state in (("2.5", 0, 2), ("2.5", 1, 1), ("0", 1, 0), ("bad", 1, 2)):
                panel.ctlmzsig.ChangeValue(value)
                panel.ctlpsfun.SetSelection(shape)
                panel.update_quick_controls()
                self.assertEqual(panel.ctlpeakwidthcheck.Get3StateValue(), state)
        for state in (1, 0, 2):
            panel, config, _ = self.make_panel(self.ms)
            panel.ctlbuff.ChangeValue("8")
            panel.ctlbackcheck.Set3StateValue(state)
            panel.on_backcheck(None)
            self.assertEqual(config.subbuff, (0, 100, 8)[state])
        for value, method, state in (("100", 1, 2), ("100", 2, 1), ("bad", 2, 2)):
            panel.ctlbuff.ChangeValue(value)
            panel.subtypectl.SetSelection(method)
            panel.update_quick_controls()
            self.assertEqual(panel.ctlbackcheck.Get3StateValue(), state)

    def test_ion_mobility_calibration_switch_and_range_fallback(self):
        panel, config, presenter = self.make_panel(self.ms, im=True)
        self.assertFalse(panel.twave)
        panel.ctlvolt.ChangeValue("31")
        panel.ctlmindt.ChangeValue("")
        panel.ctlmaxdt.ChangeValue("")
        panel.export_gui_to_config()
        self.assertEqual((config.volt, config.mindt, config.maxdt), (31., 3., 8.))
        config.twaveflag = next(iter(config.twavedict))
        panel.import_config_to_gui()
        self.assertTrue(panel.twave)
        self.assertFalse(hasattr(panel, "ctlvolt"))
        panel.ctltcal1.ChangeValue("12")
        panel.ctltwavecaltype.SetSelection(len(config.twavedict) - 1)
        panel.export_gui_to_config()
        self.assertEqual(config.tcal1, 12.)
        self.assertEqual(config.twaveflag, list(config.twavedict)[-1])
        config.twaveflag = 0
        panel.import_config_to_gui()
        self.assertFalse(panel.twave)
        self.assertEqual(float(panel.ctlvolt.GetValue()), 31.)
        presenter.eng.data.rawdata3 = np.empty((0, 3))
        panel.ctlmindt.ChangeValue("")
        panel.ctlmaxdt.ChangeValue("")
        panel.export_gui_to_config()
        self.assertIsNone(config.mindt)
        self.assertIsNone(config.maxdt)

    def test_denoising_disables_only_skipped_controls(self):
        panel, _, _ = self.make_panel(self.ms, denoise=True, network=True)
        self.assertTrue(hasattr(panel, "ctlnetflag"))
        for enabled in (True, False):
            panel.ctldenoiseflag.SetValue(enabled)
            panel.update_denoise_controls()
            self.assertTrue(panel.ctlminmz.IsEnabled())
            self.assertTrue(panel.denoise_skipped_controls)
            self.assertTrue(all(ctl.IsEnabled() != enabled for ctl in panel.denoise_skipped_controls))

    def test_cd_prethreshold_and_demultiplex_sections(self):
        panel, config, _ = self.make_panel(self.chrom_cd)
        for text in ("7.5", "nan", "inf", "bad"):
            panel.ctlprethresh.ChangeValue(text)
            panel.update_prethresh(None)
            self.assertEqual(config.CDprethresh, 7.5)
        panel.ctlprethresh.ChangeValue("7.5")
        choices = panel.ctlmultiplexmode.GetStrings()
        for mode in choices:
            panel.ctlmultiplexmode.SetStringSelection(mode)
            panel.update_demultiplex_mode()
            self.assertEqual(panel.foldpanelht.IsExpanded(), "HT" in mode)
            self.assertEqual(panel.foldpanelft.IsExpanded(), "FT" in mode)
            panel.export_gui_to_config()
            self.assertEqual(config.demultiplexmode, mode)
        for mode in ("PP", "unknown"):
            panel.ctlmultiplexmode.Append(mode)
            panel.ctlmultiplexmode.SetStringSelection(mode)
            panel.update_demultiplex_mode()
            self.assertFalse(panel.foldpanelht.IsExpanded())
            self.assertFalse(panel.foldpanelft.IsExpanded())

    def test_config_import_recovers_from_bad_quick_controls(self):
        for module in (self.ms, self.cd, self.meta):
            panel, config, _ = self.make_panel(module)
            with patch.object(panel, "update_quick_controls", side_effect=ValueError("invalid quick value")):
                panel.import_config_to_gui()
            self.assertFalse(panel.IsFrozen())
            self.assertTrue(panel.update_flag)
            if module is self.cd:
                config.adductmass = "invalid"
                panel.import_config_to_gui()
                self.assertFalse(panel.ctlnegmode.GetValue())
                self.assertEqual(config.adductmass, panel.ctladductmass.spec.default)
                continue
            for flag, menu_id in ((0, 401), (1, 402), (2, 403)):
                config.aggressiveflag = flag
                panel.import_config_to_gui()
                panel.parent.menu.advancedmenu.Check.assert_called_with(id=menu_id, check=True)
            del panel.parent.menu
            config.msig = "invalid"
            panel.import_config_to_gui()
            self.assertEqual(panel.parent.GetStatusBar().GetStatusText(4), " ")

    def test_missing_icon_uses_toolbar_default(self):
        with TemporaryDirectory() as directory:
            icon = str(Path(directory) / "missing.ico")
            load_image = self.wx.Image

            def load_other_images(*args, **kwargs):
                if args and args[0] == icon:
                    raise OSError("icon")
                return load_image(*args, **kwargs)

            for module in (self.ms, self.cd, self.meta):
                with self.subTest(module=module.__name__), patch.object(self.wx, "Image", load_other_images):
                    panel, _, _ = self.make_panel(module, icon=icon)
                    self.assertTrue(panel.udbutton.GetBitmap().IsOk())

    def test_toolbar_survives_an_unavailable_art_provider(self):
        for module in (self.ms, self.cd, self.meta):
            with self.subTest(module=module.__name__), \
                    patch.object(self.wx.ArtProvider, "GetBitmap", side_effect=RuntimeError("no toolbar icons")):
                panel, _, presenter = self.make_panel(module)
                self.command(panel.parent, panel.openbutton, self.wx.EVT_BUTTON)
                presenter.on_open.assert_called_once()

    def test_ion_mobility_config_hides_cd_shortcuts_and_skips_meta_menu(self):
        panel, _, _ = self.make_panel(self.cd, im=True)
        self.assertFalse(hasattr(panel, "mainbutton"))
        panel, _, _ = self.make_panel(self.meta, im=True)
        panel.parent.menu.advancedmenu.Check.assert_not_called()

    def test_status_update_retries_without_oligomer_details(self):
        for module in (self.ms, self.meta):
            panel, config, _ = self.make_panel(module)
            config.msig = 2.
            panel.import_config_to_gui()
            set_status = panel.parent.SetStatusText

            def set_blank_only(text, number):
                if text != " ":
                    raise RuntimeError("status update failed")
                set_status(text, number)

            with patch.object(panel.parent, "SetStatusText", side_effect=set_blank_only):
                panel.export_gui_to_config()
            self.assertEqual(panel.parent.GetStatusBar().GetStatusText(4), " ")

    def test_ms_doubledec_kernel_selection_and_managed_output(self):
        panel, config, presenter = self.make_panel(self.ms)
        panel.doubledecflag.SetValue(True)
        panel.on_double_dec(None)
        self.assertTrue(config.doubledec)
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            direct = folder / "sample_mass.txt"
            direct.write_text("1 3\n2 5\n3 4\n", encoding="utf-8")
            presenter.on_open_kernel.return_value = str(direct)
            panel.on_open_kernel(None)
            self.assertEqual(config.kernel, str(direct))
            panel.import_config_to_gui()
            self.assertEqual(panel.doubledecbutton.GetLabel(), direct.stem)
            source = folder / "sample.txt"
            presenter.on_open_kernel.return_value = str(source)
            panel.on_open_kernel(None)
            self.assertEqual(config.kernel, str(direct))
            managed = folder / "sample_unidecfiles" / "mass.txt"
            managed.parent.mkdir()
            managed.write_text(direct.read_text(encoding="utf-8"), encoding="utf-8")
            panel.on_open_kernel(None)
            self.assertEqual(config.kernel, str(managed))
            presenter.on_open_kernel.return_value = None
            panel.on_open_kernel(None)
            self.assertEqual(config.kernel, "")

    def test_meta_empty_project_and_colormap_changes(self):
        panel, config, presenter = self.make_panel(self.meta)
        presenter.eng.data.spectra.clear()
        panel.ctlminmz.ChangeValue("")
        panel.ctlmaxmz.ChangeValue("")
        panel.on_spectra_color_change(None)
        presenter.recolor_spectra.assert_not_called()
        new_selection = (panel.ctlspeccm.GetSelection() + 1) % panel.ctlspeccm.GetCount()
        panel.ctlspeccm.SetSelection(new_selection)
        panel.on_spectra_color_change(None)
        presenter.recolor_spectra.assert_called_once_with()
        self.assertEqual(config.spectracmap, panel.ctlspeccm.GetStringSelection())
        self.assertEqual((config.minmz, config.maxmz), (0., 1e6))

    def test_chrom_mode_switch_and_kernel_validation(self):
        panel, config, _ = self.make_panel(self.meta, chrom=True)
        self.assertTrue(panel.ctlUClineardecon.IsEnabled())
        panel.ctlUClineardecon.SetValue(True)
        panel.ctlUCtype.SetSelection(1)
        panel.on_uctype(object())
        self.assertFalse(panel.ctlUClineardecon.IsEnabled())
        self.assertFalse(panel.ctlUClineardecon.GetValue())
        self.assertEqual(config.UCtype, 1)
        config.UCtype = 19
        panel.import_config_to_gui()
        self.assertEqual(panel.ctlUCtype.GetSelection(), 0)
        self.assertEqual(panel.doubledec_kernel_button.GetLabel(), "Open Kernel...")
        with TemporaryDirectory() as directory, patch.object(self.meta.FileDialogs, "open_file_dialog") as picker, \
                patch.object(self.wx, "MessageBox") as error:
            picker.return_value = None
            panel.on_open_doubledec_kernel(None)
            error.assert_not_called()
            path = Path(directory) / "kernel.txt"
            picker.return_value = str(path)
            for content in (None, "1\n2", "1 nan", "2 1\n1 2", "1 -1\n2 2", "1 0\n2 0"):
                if content is not None:
                    path.write_text(content, encoding="utf-8")
                panel.on_open_doubledec_kernel(None)
                error.assert_called_once()
                error.reset_mock()
                self.assertEqual(np.size(config.kerneldata), 0)
            path.write_text("1 0\n2 2", encoding="utf-8")
            panel.on_open_doubledec_kernel(None)
            error.assert_not_called()
            np.testing.assert_array_equal(config.kerneldata, [[1, 0], [2, 2]])
        config.kernel = ""
        panel.update_doubledec_kernel_button()

    def test_unidec_im_switches_calibration_in_place(self):
        from unittest.mock import patch

        with patch.object(self.wx, "App", return_value=self.app):
            import tempfile
            from pathlib import Path
            from unittest.mock import patch

            import wx

            from unidec.UniDecIM import UniDecIMApp

            with patch.object(UniDecIMApp, "on_load_default"):
                app = UniDecIMApp(ignore_args=True)

            try:
                frame = app.view
                controls = frame.controls
                selector = controls.ctltwave
                peak_list = frame.peakpanel.list_ctrl
                plots = tuple(frame.plots)
                config = app.eng.config
                config.volt = 42.5
                config.tcal1 = 0.25
                app.import_config()
                app.eng.pks.add_peaks([[1000, 1]])
                frame.peakpanel.add_data(app.eng.pks)
                peak_list.Select(0)
                frame.plot1.plotrefreshtop([400, 401], [1, 2], nopaint=True)
                axes = frame.plot1.subplot1
                line = axes.lines[0]
                controls.ctlmasslb.ChangeValue("123.5")
                gas_control = controls.ctlgasmass

                def check_window():
                    assert app.view is frame and frame.controls is controls
                    assert tuple(frame.plots) == plots
                    assert frame.plot1.subplot1 is axes and line in axes.lines
                    assert frame.peakpanel.list_ctrl is peak_list and peak_list.IsSelected(0)
                    assert controls.ctltwave is selector

                for selection, gas in ((1, 28.0134), (0, 4.002602)):
                    selector.SetSelection(selection)
                    event = wx.CommandEvent(wx.EVT_RADIOBOX.typeId, selector.GetId())
                    event.SetEventObject(selector)
                    assert selector.GetEventHandler().ProcessEvent(event)
                    wx.Yield()
                    check_window()
                    assert controls.ctlmasslb.GetValue() == "123.5"
                    assert controls.ctlgasmass is not gas_control
                    gas_control = controls.ctlgasmass
                    assert config.twaveflag == selection and config.gasmass == gas
                    assert controls.ctlgasmass.GetValue() == str(gas)
                    assert controls.twave == bool(selection)
                    if selection:
                        assert controls.ctltcal1.GetValue() == "0.25"
                        assert not hasattr(controls, "ctlvolt")
                    else:
                        assert controls.ctlvolt.GetValue() == "42.5"
                        assert not hasattr(controls, "ctltcal1")

                with tempfile.TemporaryDirectory() as directory:
                    path = Path(directory) / "calibration.conf"
                    path.write_text("twaveflag 5\ngasmass 31.5\ntcal1 2.75\ntcal4 1\n", encoding="utf-8")
                    app.import_config(str(path))
                wx.Yield()
                check_window()
                assert selector.GetSelection() == 1 and controls.twave
                assert controls.ctltwavecaltype.GetStringSelection() == config.twavedict[5]
                assert controls.ctlgasmass.GetValue() == "31.5"
                assert controls.ctltcal1.GetValue() == "2.75"
            finally:
                app.view.Destroy()
                wx.Yield()


def check_window_parameters(app, module_name, has_full_stack_button=None,
                            has_suppression_controls=False, launcher_layout=False,
                            has_chrom_width=None, has_chrom_spectrum_menu=False,
                            has_lazy_workflows=False, has_cd_chromatogram_type=False,
                            has_peak_picking_fields=False):
    """Assertions formerly embedded in each isolated launch smoke test."""
    import importlib
    import numpy as np
    import os
    import sys
    import tempfile
    import types
    from unittest.mock import Mock, patch
    from unidec.modules import denoiser

    module = importlib.import_module(module_name)
    is_isodec = module_name == "unidec.IsoDecGUI"

    def assert_invalid(export, control, text="bad"):
        import wx

        control.SetValue(text)
        with patch.object(wx, "MessageBox") as message:
            try:
                export()
            except ValueError as error:
                assert control.spec.attribute in str(error)
            else:
                raise AssertionError("Invalid parameter was accepted")
        message.assert_called_once()
        assert control.spec.attribute in message.call_args.args[0]
        assert control.GetValue() == text

    assert app.view is not None
    if not launcher_layout:
        import wx

        controls = app.view.controls
        config = app.eng.config
        module_name = module_name
        is_im = module_name == "unidec.UniDecIM"
        is_cd = module_name in ("unidec.UniDecCD", "unidec.UniChromCD")
        background_config = config.idconfig if is_isodec else config
        background_key = "background_subtraction" if is_isodec else "subbuff"
        bindings = [(controls.ctlbuff, background_config, background_key)]
        if is_im or is_cd:
            bindings.append((controls.ctlsubbuffdt, config, "subbufdt" if is_im else "subbufz"))
        assert hasattr(controls, "ctldatareductionpercent") == (not is_im)
        if not is_im:
            bindings.append((controls.ctldatareductionpercent, config, "reductionpercent"))
        if is_isodec:
            bindings.extend(((controls.ctlmassbins, config, "massbins"), (controls.ctlintthresh, config, "intthresh")))
            bindings.extend((getattr(controls, name), config.idconfig, key) for name, key in (
                ("ctlthresh", "peakthresh"), ("ctlmatchtol", "matchtol"),
                ("ctlencodingthresh", "datathreshold"), ("ctlccsthresh", "css_thresh"),
            ))
        has_charge_smoothing = not (is_isodec or is_cd)
        uses_unidec_or_cd_panel = is_cd or is_im or module_name == "unidec.GUniDec"
        assert hasattr(controls, "ctlzzsig") == has_charge_smoothing
        assert hasattr(controls, "ctlsmooth") == uses_unidec_or_cd_panel
        assert hasattr(controls, "ctlmtabsig") == has_charge_smoothing
        if has_charge_smoothing:
            bindings.append((controls.ctlmtabsig, config, "mtabsig"))
            bindings.append((controls.ctlzzsig, config, "zzsig"))
        if uses_unidec_or_cd_panel:
            bindings.append((controls.ctlsmooth, config, "smooth"))
        is_unidec = module_name == "unidec.GUniDec"
        is_uccd = module_name == "unidec.UniChromCD"
        linear_calibration = (
            ("ctlvolt", "volt"),
            ("ctltemp", "temp"),
            ("ctlpressure", "pressure"),
            ("ctlgasmass", "gasmass"),
            ("ctlto", "tnaught"),
            ("ctldriftlength", "driftlength"),
        )
        assert hasattr(controls, "ctlvolt") == (is_im or is_uccd)
        if is_im or is_uccd:
            bindings.extend((getattr(controls, name), config, key) for name, key in linear_calibration)
        if is_uccd:
            bindings.append((controls.ctlccsbins, config, "ccsbins"))
            bindings.extend((getattr(controls, name), config, key) for name, key in (
                ("ctlscancompress", "CDScanCompress"), ("ctlcycleindex", "HTcycleindex"),
                ("ctlhtmaskn", "HTmaskn"), ("ctlhtwin", "HTwin"), ("ctlkernelsmooth", "HTksmooth"),
                ("ctlhttimeshift", "HTtimeshift"), ("ctltimepad", "HTtimepad"),
                ("ctlanalysistime", "HTanalysistime"), ("ctltime1", "HToutputlb"),
                ("ctltime2", "HToutputub"), ("ctlftstart", "FTstart"), ("ctlftend", "FTend"),
                ("ctlftsmooth", "FTsmooth"),
            ))
        if uses_unidec_or_cd_panel:
            assert hasattr(controls, "ctlorbimode") == is_unidec
            # The UniDecNet checkbox appears only when the native build includes the net.
            assert hasattr(controls, "ctlnetflag") == (is_unidec and config.net_available())
            # The UniDecPrep denoiser checkbox appears only when the denoiser is installed (UNIDEC_PREP_DIR).
            assert hasattr(controls, "ctldenoiseflag") == (is_unidec and denoiser.available())
        if is_unidec or is_im:
            bindings.append((controls.ctlaccelvolt, config, "detectoreffva"))
        if is_cd:
            bindings.extend((
                (controls.ctlzbins, config, "CDzbins"),
                (controls.ctlscanstart, config, "CDScanStart"),
                (controls.ctlscanend, config, "CDScanEnd"),
                (controls.ctlcentroid, config, "CDres"),
                (controls.ctlsmoothdt, config, "smoothz"),
                (controls.ctlslope, config, "CDslope"),
                (controls.ctlcdzsig, config, "cdzsig"),
                (controls.ctlzsig, config, "zsig"),
                (controls.ctlprethresh, config, "CDprethresh"),
            ))
        if is_im:
            bindings.extend((
                (controls.ctlpusher, config, "pusher"),
                (controls.ctlsmoothdt, config, "smoothdt"),
                (controls.ctlccslb, config, "ccslb"),
                (controls.ctlccsub, config, "ccsub"),
                (controls.ctlccsbins, config, "ccsbins"),
                (controls.ctldtsig, config, "dtsig"),
                (controls.ctlcsig, config, "ccssig"),
                (controls.ctlnativeccslb, config, "nativeccslb"),
                (controls.ctlnativeccsub, config, "nativeccsub"),
            ))

        original_values = [getattr(target, key) for _, target, key in bindings]
        config.batchflag = 0
        for index, (_, target, key) in enumerate(bindings):
            setattr(target, key, index + 1.5)
        controls.import_config_to_gui()
        assert [control.GetValue() for control, _, _ in bindings] == [
            str(index + 1.5) for index in range(len(bindings))
        ]

        for batchflag in (1, 2):
            config.batchflag = batchflag
            for control, _, _ in bindings:
                control.SetValue("99")
            controls.import_config_to_gui()
            assert all(control.GetValue() == "99" for control, _, _ in bindings)
        for control, _, _ in bindings:
            control.SetValue(" 4.25 ")
        controls.export_gui_to_config()
        assert all(getattr(target, key) == 4.25 for _, target, key in bindings)
        for control, _, _ in bindings:
            control.SetValue("  ")
        assert_invalid(controls.export_gui_to_config, bindings[-1][0])
        assert all(getattr(target, key) == 4.25 for _, target, key in bindings)
        bindings[-1][0].SetValue("")
        controls.export_gui_to_config()
        cd_defaults = {"cdzsig": 1e-6, "zsig": 5} if is_cd else {}
        for control, target, key in bindings:
            assert getattr(target, key) == cd_defaults.get(key, control.spec.default), key
        if is_cd:
            controls.ctlmassbins.SetValue("")
            controls.ctlmassub.SetValue(" ")
            controls.ctlendz.SetValue("")
            controls.export_gui_to_config()
            assert config.massbins == 100 and config.massub == 10000000
            assert config.endz == 200 and controls.ctlendz.GetValue() == "200"

        if is_isodec:
            from contextlib import redirect_stdout
            from io import StringIO

            original_cmap = config.peakcmap
            config.batchflag = 0
            config.peakcmap = "missing-colormap"
            with redirect_stdout(StringIO()) as output:
                controls.import_config_to_gui()
            assert "Could not find the specified color map" in output.getvalue()
            assert controls.ctlpeakcm.GetStringSelection() == "rainbow"
            controls.export_gui_to_config()
            assert config.peakcmap == "rainbow"
            config.peakcmap = original_cmap
            integers = [(controls.ctlwindow, "peakwindow"), (controls.ctlnumit, "knockdown_rounds"),
                        (controls.ctlmaxshift, "maxshift")]
            nested_original = {key: getattr(config.idconfig, key) for _, key in integers}
            config.batchflag = 0
            for _, key in integers:
                setattr(config.idconfig, key, 3.75)
            controls.import_config_to_gui()
            assert all(control.GetValue() == "3" for control, _ in integers)
            for text in (" 4 ", ""):
                for control, _ in integers:
                    control.SetValue(text)
                controls.export_gui_to_config()
                for control, key in integers:
                    result = getattr(config.idconfig, key)
                    assert result == (4 if text else control.spec.default) and type(result) is int
            for text in ("4.25", "bad"):
                assert_invalid(controls.export_gui_to_config, integers[0][0], text)
            for key, value in nested_original.items():
                setattr(config.idconfig, key, value)
            nested_flags = (
                (controls.ctlavgpeakmasses, "avgpeakmasses", True),
                (controls.ctlminusone, "minusoneaszero", True),
                (controls.ctlexportmsalign, "write_msalign", False),
                (controls.ctlexporttsv, "write_tsv", False),
                (controls.ctlreportmultiplemonos, "report_multiple_monoisos", False),
                (controls.ctlwrite_noprec_scans, "write_scans_without_precs", False),
            )
            nested_original = {key: getattr(config.idconfig, key) for _, key, _ in nested_flags}
            for box, key, _ in nested_flags:
                setattr(config.idconfig, key, 2)
            controls.import_config_to_gui()
            assert all(box.GetValue() == expected for box, _, expected in nested_flags)
            controls.export_gui_to_config()
            for _, key, expected in nested_flags:
                result = getattr(config.idconfig, key)
                assert result == expected and type(result) is int
            for key, value in nested_original.items():
                setattr(config.idconfig, key, value)
            bounds = [(controls.ctlmzwindowlb, "integratelb"), (controls.ctlmzwindowub, "integrateub")]
            flags = [(controls.ctlcentroided, "centroided"), (controls.ctldatanorm, "datanorm"),
                     (controls.ctlpublicationmode, "publicationmode"), (controls.ctlverbose, "verbose")]
            normalization = controls.ctlnorm
            assert tuple(normalization.GetString(i) for i in range(normalization.GetCount())) == (
                "None", "Max", "Total"
            )
            original = {key: getattr(config, key) for _, key in bounds + flags}
            original["peaknorm"] = config.peaknorm
            for batchflag in (0, 1, 2):
                config.batchflag = batchflag
                config.integratelb, config.integrateub, config.peaknorm = -3, None, "2"
                for control, key in bounds:
                    control.SetValue("9")
                for box, key in flags:
                    box.SetValue(False)
                    setattr(config, key, 1)
                normalization.SetSelection(0)
                controls.import_config_to_gui()
                assert [control.GetValue() for control, _ in bounds] == (["9", "9"] if batchflag else ["-3", ""])
                assert all(box.GetValue() == (batchflag == 0) for box, _ in flags)
                assert normalization.GetSelection() == (0 if batchflag else 2)
            normalization.SetSelection(2)
            for value in (True, False):
                for box, _ in flags:
                    box.SetValue(value)
                for text, expected in (("-3.5", -3.5), ("0", 0.0), ("", None), ("auto", None)):
                    for control, _ in bounds:
                        control.SetValue(text)
                    controls.export_gui_to_config()
                    assert all(getattr(config, key) == expected for _, key in bounds)
                assert_invalid(controls.export_gui_to_config, bounds[0][0])
                bounds[0][0].SetValue("")
                assert all(getattr(config, key) == value and type(getattr(config, key)) is int for _, key in flags)
            assert config.peaknorm == 2 and type(config.peaknorm) is int
            config.batchflag = 0
            for key, value in original.items():
                setattr(config, key, value)
            controls.import_config_to_gui()

        if module_name in ("unidec.GUniDec", "unidec.UniDecIM"):
            subtype = controls.subtypectl
            original_selection = config.subtype
            assert tuple(subtype.GetItems()) == (
                "Subtract Minimum", "Subtract Line", "Subtract Curved", "Subtract Constant"
            )
            config.subtype = "3"
            for batchflag in (1, 2, 0):
                config.batchflag = batchflag
                subtype.SetSelection(1)
                controls.import_config_to_gui()
                assert subtype.GetSelection() == (1 if batchflag else 3)
            wheel = wx.MouseEvent(wx.EVT_MOUSEWHEEL.typeId)
            wheel.SetEventObject(subtype)
            assert subtype.GetEventHandler().ProcessEvent(wheel)
            assert subtype.GetSelection() == 3
            subtype.SetSelection(2)
            controls.ctlbuff.SetValue("100")
            assert controls.ctlbackcheck.Get3StateValue() == wx.CHK_CHECKED
            subtype.SetSelection(1)
            event = wx.CommandEvent(wx.EVT_CHOICE.typeId, subtype.GetId())
            event.SetEventObject(subtype)
            subtype.GetEventHandler().ProcessEvent(event)
            assert controls.ctlbackcheck.Get3StateValue() == wx.CHK_UNDETERMINED
            controls.ctlbuff.SetValue("0")
            assert controls.ctlbackcheck.Get3StateValue() == wx.CHK_UNCHECKED
            controls.export_gui_to_config()
            assert config.subtype == 1
            preset = controls.ctlbackcheck
            event = wx.CommandEvent(wx.EVT_CHECKBOX.typeId, preset.GetId())
            event.SetEventObject(preset)
            for state, value in ((wx.CHK_CHECKED, 100), (wx.CHK_UNCHECKED, 0)):
                preset.Set3StateValue(state)
                preset.GetEventHandler().ProcessEvent(event)
                assert controls.ctlbuff.GetValue() == str(value)
                assert subtype.GetSelection() == 2
                assert (config.subbuff, config.subtype) == (value, 2)
                assert preset.Get3StateValue() == state
            config.subtype = original_selection

        if has_charge_smoothing:
            preset = controls.ctlzsmoothcheck
            for text, state in (("0", wx.CHK_UNCHECKED), ("1", wx.CHK_CHECKED),
                                ("2.5", wx.CHK_UNDETERMINED)):
                controls.ctlzzsig.SetValue(text)
                assert preset.Get3StateValue() == state
            event = wx.CommandEvent(wx.EVT_CHECKBOX.typeId, preset.GetId())
            event.SetEventObject(preset)
            for state, value in ((wx.CHK_CHECKED, 1), (wx.CHK_UNCHECKED, 0)):
                preset.Set3StateValue(state)
                preset.GetEventHandler().ProcessEvent(event)
                assert controls.ctlzzsig.GetValue() == str(value)
                assert config.zzsig == value

        for (_, target, key), value in zip(bindings, original_values):
            setattr(target, key, value)
        config.batchflag = 0
        controls.import_config_to_gui()
        if is_unidec:
            has_net = hasattr(controls, "ctlnetflag")
            original_flags = config.orbimode, config.netflag
            config.orbimode, config.netflag = 2, 0
            controls.import_config_to_gui()
            assert controls.ctlorbimode.GetValue() is True
            if has_net:
                assert controls.ctlnetflag.GetValue() is False
            for batchflag in (1, 2):
                config.batchflag = batchflag
                controls.ctlorbimode.SetValue(False)
                if has_net:
                    controls.ctlnetflag.SetValue(True)
                controls.import_config_to_gui()
                assert controls.ctlorbimode.GetValue() is False
                if has_net:
                    assert controls.ctlnetflag.GetValue() is True
            controls.export_gui_to_config()
            assert config.orbimode == 0
            assert type(config.orbimode) is int
            if has_net:
                assert config.netflag == 1
                assert type(config.netflag) is int
            config.batchflag = 0
            config.orbimode, config.netflag = original_flags
            controls.import_config_to_gui()
            if hasattr(controls, "ctldenoiseflag"):
                # The denoiser skips the other processing steps, so their controls are grayed out while it is on.
                skipped = controls.denoise_skipped_controls
                assert controls.ctlsmooth in skipped and controls.ctlbinsize in skipped
                assert controls.ctlminmz not in skipped
                original_denoise = config.denoiseflag
                config.denoiseflag = 1
                controls.import_config_to_gui()
                assert controls.ctldenoiseflag.GetValue() is True
                assert not any(control.IsEnabled() for control in skipped)
                assert controls.ctlminmz.IsEnabled()
                controls.ctldenoiseflag.SetValue(False)
                controls.update_denoise_controls()
                assert all(control.IsEnabled() for control in skipped)
                controls.export_gui_to_config()
                assert config.denoiseflag == 0
                config.denoiseflag = original_denoise
                controls.import_config_to_gui()
        if module_name in ("unidec.MetaUniDec", "unidec.UniChrom"):
            isotope, scaling, output = controls.ctlisotopemode, controls.ctlorbimode, controls.ctlmetafast
            assert list(isotope.GetItems()) == ["Isotopes: Off", "Isotopes: Mono", "Isotopes: Average"]
            assert [output.GetString(i) for i in range(output.GetCount())] == ["Full", "Fast"]
            original_modes = config.isotopemode, config.orbimode, config.meta_fast
            config.isotopemode, config.orbimode, config.meta_fast = 2, 2, 1
            for batchflag in (0, 1, 2):
                config.batchflag = batchflag
                isotope.SetSelection(1)
                scaling.SetValue(False)
                output.SetSelection(0)
                controls.import_config_to_gui()
                assert (isotope.GetSelection(), scaling.GetValue(), output.GetSelection()) == (
                    (1, False, 0) if batchflag else (2, True, 1)
                )
            wheel = wx.MouseEvent(wx.EVT_MOUSEWHEEL.typeId)
            wheel.SetEventObject(isotope)
            assert isotope.GetEventHandler().ProcessEvent(wheel)
            controls.export_gui_to_config()
            assert (config.isotopemode, config.orbimode, config.meta_fast) == (1, 0, 0)
            assert type(config.isotopemode) is type(config.orbimode) is type(config.meta_fast) is int
            config.batchflag = 0
            config.isotopemode, config.orbimode, config.meta_fast = original_modes
            controls.import_config_to_gui()
            normalization = controls.ctlnorm2
            assert normalization.GetStrings() == ["None", "Max", "Sum", "Peak Max", "Peak Sum"]
            assert controls.ctlextract.GetItems() == list(app.view.extractchoices.values())
            original_extraction = config.exnorm, config.exchoice, config.exwindow, config.exthresh
            normalization.SetSelection(4)
            controls.ctlextract.SetSelection(2)
            for text, expected in (("2.5", 2.5), ("0", 0.0), ("", 10.0)):
                controls.ctlextractwindow.SetValue(text)
                controls.ctlextractthresh.SetValue(text)
                controls.export_gui_to_config()
                assert config.exwindow == config.exthresh == expected
                assert type(config.exwindow) is type(config.exthresh) is type(expected)
            assert_invalid(controls.export_gui_to_config, controls.ctlextractwindow)
            assert (config.exwindow, config.exthresh) == (10, 10)
            assert (config.exnorm, config.exchoice) == (4, 2)
            config.exnorm, config.exchoice, config.exwindow, config.exthresh = original_extraction
            controls.import_config_to_gui()
        if is_cd:
            flags = [(controls.ctlinjtime, "CDiitflag", int)]
            if is_uccd:
                flags.extend((
                    (controls.ctlnormchrom, "chromatogram_norm", int),
                    (controls.ctlftflatten, "FTflatten", bool),
                    (controls.ctlftapodize, "FTapodize", bool),
                ))
                for mode, collapsed in (("HT", (False, True)), ("FT", (True, False)), ("MRS", (True, True))):
                    config.demultiplexmode = mode
                    config.batchflag = 0
                    controls.import_config_to_gui()
                    assert (controls.foldpanelht.IsExpanded(), controls.foldpanelft.IsExpanded()) == (
                        not collapsed[0], not collapsed[1]
                    )
                config.demultiplexmode = "HT"
                for value, expected in ((" 4 ", 4), ("", controls.ctlmaxscans.spec.default)):
                    controls.ctlmaxscans.SetValue(value)
                    controls.export_gui_to_config()
                    assert config.HTmaxscans == expected and type(config.HTmaxscans) is type(expected)
                assert_invalid(controls.export_gui_to_config, controls.ctlmaxscans, "4.25")
                controls.ctlmaxscans.SetValue("")
            original_flags = [getattr(config, key) for _, key, _ in flags]
            for batchflag in (0, 1, 2):
                config.batchflag = batchflag
                for box, key, _ in flags:
                    box.SetValue(False)
                    setattr(config, key, 1)
                controls.import_config_to_gui()
                assert all(box.GetValue() == (batchflag == 0) for box, _, _ in flags)
            for value in (True, False):
                for box, _, _ in flags:
                    box.SetValue(value)
                controls.export_gui_to_config()
                for _, key, stored_type in flags:
                    assert getattr(config, key) == value and type(getattr(config, key)) is stored_type
            for (_, key, _), value in zip(flags, original_flags):
                setattr(config, key, value)
            config.batchflag = 0
            slope, shape = controls.subtypectl, controls.ctlpsfun2
            assert tuple(slope.GetItems()) == ("Slope: S/N per z", "Slope: Intensity per z")
            assert tuple(shape.GetString(i) for i in range(shape.GetCount())) == (
                "Gaussian", "Lorentzian", "Split L/G"
            )
            original_modes = config.CDcalmode, config.psfunz
            config.CDcalmode, config.psfunz = "1", "2"
            controls.import_config_to_gui()
            assert (slope.GetSelection(), shape.GetSelection()) == (1, 2)
            for batchflag in (1, 2):
                config.batchflag = batchflag
                slope.SetSelection(0)
                shape.SetSelection(1)
                controls.import_config_to_gui()
                assert (slope.GetSelection(), shape.GetSelection()) == (0, 1)
            controls.export_gui_to_config()
            assert (config.CDcalmode, config.psfunz) == (0, 1)

            threshold = controls.ctlprethresh
            for text in (" 3.25 ", "", "bad"):
                threshold.SetValue(text)
                assert config.CDprethresh == 3.25
            assert_invalid(controls.export_gui_to_config, threshold)
            threshold.SetValue("")
            controls.export_gui_to_config()
            assert config.CDprethresh == 0 and threshold.GetValue() == "0.0"

            preset = controls.ctlzsmoothcheck
            for text, state in (("0", wx.CHK_UNCHECKED), ("1e-6", wx.CHK_CHECKED),
                                ("2.5", wx.CHK_UNDETERMINED)):
                controls.ctlcdzsig.SetValue(text)
                assert preset.Get3StateValue() == state
            event = wx.CommandEvent(wx.EVT_CHECKBOX.typeId, preset.GetId())
            event.SetEventObject(preset)
            original_bins = config.CDzbins
            controls.ctlzbins.SetValue("2.5")
            for state, text in ((wx.CHK_CHECKED, "1e-6"), (wx.CHK_UNCHECKED, "0")):
                preset.Set3StateValue(state)
                preset.GetEventHandler().ProcessEvent(event)
                assert controls.ctlcdzsig.GetValue() == text
                assert config.cdzsig == float(text)
                assert controls.ctlzbins.GetValue() == "1"
            config.batchflag = 0
            config.CDcalmode, config.psfunz = original_modes
            config.CDzbins = original_bins
            for (_, target, key), value in zip(bindings, original_values):
                setattr(target, key, value)
            controls.import_config_to_gui()
        if is_im:
            config.twaveflag = 5
            app.on_flip_twave(0)
            assert app.view.controls is controls
            assert controls.twave and not hasattr(controls, "ctlvolt")
            assert list(controls.subtypectl.GetItems()) == config.backgroundchoices
            assert controls.ctlgasmass.GetValue() == "28.0134"
            assert controls.ctltwavecaltype.GetStringSelection() == config.twavedict[5]
            wave_calibration = tuple(("ctl" + key, key) for key in ("tcal1", "tcal2", "tcal3", "tcal4", "edc"))
            original_values = [getattr(config, key) for _, key in wave_calibration]
            for text in (" 2.75 ", ""):
                for name, _ in wave_calibration:
                    getattr(controls, name).SetValue(text)
                controls.export_gui_to_config()
                for name, key in wave_calibration:
                    expected = 2.75 if text else getattr(controls, name).spec.default
                    assert getattr(config, key) == expected
            assert_invalid(controls.export_gui_to_config, controls.ctltcal1)
            controls.ctltcal1.SetValue("")
            controls.ctlgasmass.SetValue("")
            controls.export_gui_to_config()
            assert config.gasmass == 28.0134
            for (name, key), value in zip(wave_calibration, original_values):
                setattr(config, key, value)
            controls.import_config_to_gui()
            assert all(getattr(controls, name).GetValue() == str(getattr(config, key))
                       for name, key in wave_calibration)
            config.twaveflag = 0
            app.on_flip_twave(0)
            controls = app.view.controls
            assert not controls.twave and not hasattr(controls, "ctltcal1")
            assert controls.ctlgasmass.GetValue() == "4.002602"

            from copy import deepcopy
            from unidec.modules import IM_windows

            for cell_type, fields in (
                (0, linear_calibration),
                (1, wave_calibration[:2] + (("ctledc", "edc"), ("ctlgasmass", "gasmass"))),
            ):
                dialog = IM_windows.IMTools(app.view)
                dialog_config = deepcopy(config)
                dialog_config.twaveflag = cell_type
                try:
                    with patch.object(IM_windows.PlottingWindow.Plot2d, "contourplot"):
                        dialog.initialize_interface([], dialog_config)
                    assert dialog.twave == bool(cell_type)
                    for name, key in fields:
                        field = getattr(dialog, name)
                        assert field.GetValue() == str(getattr(dialog_config, key))
                        field.SetValue(" 3.25 ")
                    dialog.get_from_gui(None)
                    assert all(getattr(dialog_config, key) == 3.25 for _, key in fields)
                finally:
                    dialog.Destroy()

            lower, upper = controls.ctlmindt, controls.ctlmaxdt
            data = app.eng.data
            original_range = config.mindt, config.maxdt
            original_rawdata3 = data.rawdata3
            lower.SetValue("3")
            upper.SetValue("4")
            config.mindt, config.maxdt = None, -1
            config.batchflag = 1
            controls.import_config_to_gui()
            assert (lower.GetValue(), upper.GetValue()) == ("3", "4")
            config.batchflag = 2
            controls.import_config_to_gui()
            assert (lower.GetValue(), upper.GetValue()) == ("", "-1")
            config.batchflag = 0

            data.rawdata3 = np.empty((0, 3))
            lower.SetValue("")
            upper.SetValue("auto")
            controls.export_gui_to_config()
            assert (config.mindt, config.maxdt) == (None, None)
            assert lower.GetValue() == ""

            data.rawdata3 = np.array([[400, 8.5, 1], [400, 2.5, 1]])
            upper.SetValue("0")
            assert_invalid(controls.export_gui_to_config, lower)
            assert (config.mindt, config.maxdt) == (None, None)
            lower.SetValue("")
            controls.export_gui_to_config()
            assert (config.mindt, config.maxdt) == (2.5, 0.0)
            lower.SetValue("-1")
            upper.SetValue("7.5")
            controls.export_gui_to_config()
            assert (config.mindt, config.maxdt) == (-1, 7.5)

            data.rawdata3 = original_rawdata3
            config.mindt, config.maxdt = original_range
            controls.import_config_to_gui()
        if uses_unidec_or_cd_panel:
            lower, upper = controls.ctlintlb, controls.ctlintub
            original_bounds = config.integratelb, config.integrateub
            config.integratelb, config.integrateub = -100, "02.50"
            controls.import_config_to_gui()
            assert (lower.GetValue(), upper.GetValue()) == ("-100.0", "2.5")

            config.integratelb = config.integrateub = None
            for batchflag in (1, 2):
                config.batchflag = batchflag
                controls.import_config_to_gui()
                assert (lower.GetValue(), upper.GetValue()) == ("-100.0", "2.5")
            config.batchflag = 0
            controls.import_config_to_gui()
            assert (lower.GetValue(), upper.GetValue()) == ("", "")

            for lower_text, upper_text, expected in (
                (" -3.5 ", "4", (-3.5, 4.0)),
                ("0", "0", (0.0, 0.0)),
                ("", " Auto ", (None, None)),
                (" AUTO ", "", (None, None)),
            ):
                lower.SetValue(lower_text)
                upper.SetValue(upper_text)
                controls.export_gui_to_config()
                assert (config.integratelb, config.integrateub) == expected

            assert_invalid(controls.export_gui_to_config, upper)
            assert (config.integratelb, config.integrateub) == (None, None)
            config.integratelb, config.integrateub = original_bounds
            controls.import_config_to_gui()
    if has_peak_picking_fields or is_isodec:
        controls = app.view.controls
        config = app.eng.config
        data = app.eng.data
        lower, upper = controls.ctlminmz, controls.ctlmaxmz
        rawdata = np.array([[600.5, 1.0], [300.25, 2.0]])
        is_meta = module_name == "unidec.MetaUniDec"
        if is_meta:
            data.spectra = [types.SimpleNamespace(rawdata=np.empty((0, 2)))]
        else:
            data.rawdata = np.empty((0, 2))
        config.minmz, config.maxmz = None, None
        controls.import_config_to_gui()
        assert (lower.GetValue(), upper.GetValue()) == ("", "")
        assert_invalid(controls.export_gui_to_config, lower)
        for low_text, high_text in (("", ""), (" auto ", "None")):
            lower.SetValue(low_text)
            upper.SetValue(high_text)
            controls.export_gui_to_config()
            assert (config.minmz, config.maxmz) == (None, None)

        config.minmz, config.maxmz = 350.0, 550.0
        config.batchflag = 1
        controls.import_config_to_gui()
        assert (lower.GetValue(), upper.GetValue()) == (" auto ", "None")
        config.batchflag = 2
        controls.import_config_to_gui()
        assert (lower.GetValue(), upper.GetValue()) == ("350.0", "550.0")
        config.batchflag = 0
        if is_meta:
            data.spectra = []
            lower.SetValue("")
            controls.export_gui_to_config()
            assert (config.minmz, config.maxmz) == (0.0, 1000000.0)
            data.spectra = [types.SimpleNamespace(rawdata=rawdata)]
        else:
            data.rawdata = rawdata
        for low_text, high_text, expected in (
            ("", "550.0", (None if is_isodec else 300.25, 550.0)),
            ("350.0", "", (350.0, None if is_isodec else 600.5)),
        ):
            lower.SetValue(low_text)
            upper.SetValue(high_text)
            controls.export_gui_to_config()
            assert (config.minmz, config.maxmz) == expected
        if is_isodec:
            with patch.object(app, "on_dataprep_button") as prepare:
                app.on_full()
                prepare.assert_called_once()
            controls.export_gui_to_config()
            assert (config.minmz, config.maxmz) == (300.25, 600.5)
        else:
            if is_meta:
                data.spectra = []
            else:
                data.rawdata = np.empty((0, 2))
            config.minmz, config.maxmz = None, None
            controls.import_config_to_gui()
    if is_isodec:
        assert not hasattr(app.view.controls, "ctlbinsize")
        assert not hasattr(app.view.controls, "ctlbintype")
    if module_name in (
        "unidec.GUniDec", "unidec.UniDecIM", "unidec.UniDecCD",
        "unidec.UniChromCD", "unidec.MetaUniDec", "unidec.UniChrom",
    ):
        from unidec.modules.unidec_parameters import CONVENTIONAL_PARAMETER_SPECS

        controls = app.view.controls
        config = app.eng.config
        bins = controls.ctlbinsize
        specs = {spec.attribute: spec for spec in CONVENTIONAL_PARAMETER_SPECS}
        assert bins in controls.controls and bins.spec is specs["mzbins"]
        original_binning = config.mzbins, config.linflag
        config.mzbins, config.linflag = 0.125, 4
        controls.import_config_to_gui()
        assert bins.GetValue() == "0.125"
        bin_type = getattr(controls, "ctlbintype", None)
        assert (bin_type is not None) == (module_name == "unidec.GUniDec")
        if bin_type is not None:
            assert bin_type in controls.controls and bin_type.spec is specs["linflag"]
            assert list(bin_type.GetStrings()) == [
                "Linear m/z (Constant Δm/z)", "Linear resolution (Constant (m/z)/(Δm/z))",
                "Nonlinear", "Linear Interpolated", "Linear Resolution Interpolated",
                "Linear Smart", "Linear Resolution Smart",
            ]
            assert bin_type.GetSelection() == 4
            bin_type.SetSelection(3)
        bins.SetValue("0.25")
        for batchflag in (1, 2):
            config.batchflag = batchflag
            controls.import_config_to_gui()
            assert bins.GetValue() == "0.25"
            if bin_type is not None:
                assert bin_type.GetSelection() == 3
        config.batchflag = 0
        assert_invalid(controls.export_gui_to_config, bins)
        default_bin = 10 if is_cd else 1 if is_im else 0
        for bin_text, expected_bin in (("0.25", 0.25), ("0", 0.0), ("", default_bin)):
            if bin_type is not None:
                bin_type.SetSelection(3)
            else:
                config.linflag = 4
            bins.SetValue(bin_text)
            controls.export_gui_to_config()
            assert config.mzbins == expected_bin
            expected_flag = 3 if bin_type is not None else 4
            if expected_bin == 0 and (
                bin_type is not None or module_name in ("unidec.MetaUniDec", "unidec.UniChrom")
            ):
                expected_flag = 2
            assert config.linflag == expected_flag
            if bin_type is not None:
                assert bin_type.GetSelection() == expected_flag
        config.mzbins, config.linflag = original_binning
        controls.import_config_to_gui()
    if module_name != "unidec.Launcher":
        import wx
        from unidec.modules.unidec_parameters import CONVENTIONAL_PARAMETER_SPECS

        controls = app.view.controls
        config = app.eng.config
        adduct_config = config.idconfig if is_isodec else config
        mass, negative = controls.ctladductmass, controls.ctlnegmode
        original_mass = adduct_config.adductmass
        is_cd = module_name in ("unidec.UniDecCD", "unidec.UniChromCD")
        is_meta = module_name in ("unidec.MetaUniDec", "unidec.UniChrom")
        proton_mass = 1.007276467
        adduct_spec = next(spec for spec in CONVENTIONAL_PARAMETER_SPECS if spec.attribute == "adductmass")
        assert mass.spec is adduct_spec
        if not is_isodec:
            assert mass in controls.controls

        adduct_config.adductmass = -22.5
        controls.import_config_to_gui()
        assert (mass.GetValue(), negative.GetValue()) == ("-22.5", True)
        adduct_config.adductmass = 22.5
        for batchflag in (1, 2):
            config.batchflag = batchflag
            controls.import_config_to_gui()
            assert (mass.GetValue(), negative.GetValue()) == ("-22.5", True)
        config.batchflag = 0
        controls.import_config_to_gui()
        assert (mass.GetValue(), negative.GetValue()) == ("22.5", False)

        mass.SetValue("22.500")
        controls.export_gui_to_config()
        assert (mass.GetValue(), adduct_config.adductmass) == ("22.500", 22.5)
        for checked, expected in ((True, -22.5), (False, 22.5)):
            negative.SetValue(checked)
            event = wx.CommandEvent(wx.EVT_CHECKBOX.typeId, negative.GetId())
            event.SetEventObject(negative)
            assert negative.GetEventHandler().ProcessEvent(event)
            assert (mass.GetValue(), adduct_config.adductmass) == (str(expected), expected)

        if is_cd:
            adduct_config.adductmass = "invalid"
            negative.SetValue(True)
            controls.import_config_to_gui()
            assert (mass.GetValue(), negative.GetValue(), adduct_config.adductmass) == (
                "invalid", False, proton_mass,
            )
        for checked in (False, True):
            negative.SetValue(checked)
            mass.SetValue("")
            controls.export_gui_to_config()
            expected = -proton_mass if checked else proton_mass
            assert (mass.GetValue(), adduct_config.adductmass) == (str(expected), expected)
            assert_invalid(controls.export_gui_to_config, mass)
            assert adduct_config.adductmass == expected
            mass.SetValue("0")
            controls.export_gui_to_config()
            assert adduct_config.adductmass == 0.0

        adduct_config.adductmass = original_mass
        controls.import_config_to_gui()
    if has_peak_picking_fields:
        import wx
        from unidec.modules.unidec_parameters import CONVENTIONAL_PARAMETER_SPECS

        controls = app.view.controls
        config = app.eng.config
        window, threshold = controls.ctlwindow, controls.ctlthresh
        config.peakwindow, config.peakthresh = 123.5, 0.25
        controls.import_config_to_gui()
        assert (window.GetValue(), threshold.GetValue()) == ("123.5", "0.25")
        window.SetValue("")
        assert_invalid(controls.export_gui_to_config, threshold, "nan")
        assert (config.peakwindow, config.peakthresh) == (123.5, 0.25)
        if module_name == "unidec.GUniDec":
            with (patch.object(config, "config_export") as write_config,
                  patch.object(app.eng, "process_data") as process_data,
                  patch.object(app.eng, "run_unidec") as run_unidec):
                assert_invalid(app.on_unidec_button, threshold)
                assert_invalid(app.on_save_default, threshold)
                write_config.assert_not_called()
                process_data.assert_not_called()
                run_unidec.assert_not_called()
        threshold.SetValue("")
        controls.export_gui_to_config()
        assert (config.peakwindow, config.peakthresh) == (500, 0.1)
        config.default_decon_params()
        controls.import_config_to_gui()
        assert (window.GetValue(), threshold.GetValue()) == ("500", "0.1")

        window.SetValue("250.5")
        threshold.SetValue("0.025")
        button = controls.plotbutton
        event = wx.CommandEvent(wx.EVT_BUTTON.typeId, button.GetId())
        event.SetEventObject(button)
        with (patch.object(config, "config_export"), patch.object(app.eng, "pick_peaks") as pick_peaks,
              patch.object(app, "on_score", create=True), patch.object(app, "peak_plots", create=True)):
            assert button.GetEventHandler().ProcessEvent(event)
            pick_peaks.assert_called_once()
        assert (config.peakwindow, config.peakthresh) == (250.5, 0.025)

        numeric_fields = (
            ("beta", "ctlbeta", 5.0, 10.0),
            ("endz", "ctlendz", 35, 45),
            ("intthresh", "ctlintthresh", 0.1, 0.2),
            ("massbins", "ctlmassbins", 20.0, 25.0),
            ("masslb", "ctlmasslb", 1000.0, -1200.0),
            ("massub", "ctlmassub", 12000.0, -15000.0),
            ("molig", "ctlmolig", 50.0, 60.0),
            ("msig", "ctlmsig", 0.0, 1.5),
            ("mzsig", "ctlmzsig", 0.5, 0.75),
            ("nativezlb", "ctlminnativez", -5.0, -6.0),
            ("nativezub", "ctlmaxnativez", 5.0, 6.0),
            ("numit", "ctlnumit", 75, 90),
            ("peakplotthresh", "ctlthresh2", 0.05, 0.06),
            ("psig", "ctlpsig", 0.5, 1.5),
            ("separation", "ctlsep", 0.025, 0.05),
            ("startz", "ctlstartz", 2, 3),
            ("suppression_satellite", "ctlsuppressionsatellite", 1, 2),
            ("suppression_startit", "ctlsuppressionstartit", 3, 4),
            ("suppression_topn", "ctlsuppressiontopn", 5, 6),
            ("suppression_topx", "ctlsuppressiontopx", 0.25, 0.5),
        )
        specs = {spec.attribute: spec for spec in CONVENTIONAL_PARAMETER_SPECS}
        for attribute, _, initial, _ in numeric_fields:
            setattr(config, attribute, initial)
        controls.import_config_to_gui()
        for attribute, widget, initial, edited in numeric_fields:
            control = getattr(controls, widget)
            assert control in controls.controls and control.spec is specs[attribute], attribute
            assert control.GetValue() == str(initial), attribute
            control.SetValue(str(edited))
        config.batchflag = 1
        controls.import_config_to_gui()
        config.batchflag = 0
        for attribute, widget, _, edited in numeric_fields:
            assert getattr(controls, widget).GetValue() == str(edited), attribute
        controls.export_gui_to_config()
        for attribute, widget, _, edited in numeric_fields:
            value = getattr(config, attribute)
            assert type(value) is type(edited) and value == edited, attribute

        controls.ctlmassbins.SetValue("")
        assert_invalid(controls.export_gui_to_config, controls.ctlnumit, "3.5")
        controls.ctlnumit.SetValue("")
        controls.export_gui_to_config()
        assert config.numit == (50 if module_name == "unidec.UniChrom" else 100)
        assert config.massbins == (100 if is_cd else 10)

        checkboxes = (
            ("datanorm", controls.ctldatanorm),
            ("discreteplot", controls.ctldiscrete),
            ("normthresh", controls.ctlnormpeakthresh),
            ("publicationmode", controls.ctlpublicationmode),
            ("suppression_harmonic", controls.ctlsuppressionharmonic),
        )
        is_cd = module_name == "unidec.UniDecCD"
        pool_labels = ["Integrate", "Interpolate"] if is_cd else ["Integrate", "Interpolate", "Smart"]
        choices = (
            ("peaknorm", controls.ctlnorm, ["None", "Max", "Total"]),
            ("psfun", controls.ctlpsfun, ["Gaussian", "Lorentzian", "Split G/L"]),
            ("rawflag", controls.ctlrawflag, ["Reconvolved/Profile", "Raw/Centroid"]),
            ("poolflag", controls.ctlpoolflag, pool_labels),
        )
        for attribute, _ in checkboxes:
            setattr(config, attribute, 1)
        for attribute, _, labels in choices:
            setattr(config, attribute, len(labels) - 1)
        config.cmap, config.peakcmap = "viridis", "plasma"
        controls.import_config_to_gui()
        assert controls.ctl2dcm.GetStringSelection() == "viridis"
        assert controls.ctlpeakcm.GetStringSelection() == "plasma"
        controls.ctl2dcm.SetStringSelection("magma")
        controls.ctlpeakcm.SetStringSelection("cividis")
        for attribute, checkbox in checkboxes:
            assert checkbox in controls.controls and checkbox.spec is specs[attribute], attribute
            assert checkbox.GetValue() is True, attribute
            checkbox.SetValue(False)
        for attribute, choice, labels in choices:
            assert choice in controls.controls and choice.spec is specs[attribute], attribute
            assert [choice.GetString(i) for i in range(choice.GetCount())] == labels, attribute
            assert choice.GetSelection() == len(labels) - 1, attribute
            choice.SetSelection(0)
        config.batchflag = 1
        controls.import_config_to_gui()
        config.batchflag = 0
        controls.export_gui_to_config()
        assert (config.cmap, config.peakcmap) == ("magma", "cividis")
        for attribute, _ in checkboxes:
            value = getattr(config, attribute)
            assert type(value) is int and value == 0, attribute
        for attribute, _, _ in choices:
            assert getattr(config, attribute) == 0, attribute

        config.cmap, config.peakcmap = "viridis", "unknown-colormap"
        config.poolflag = 2
        controls.import_config_to_gui()
        assert controls.ctl2dcm.GetStringSelection() == "nipy_spectral"
        assert controls.ctlpeakcm.GetStringSelection() == "rainbow"
        assert controls.ctlpoolflag.GetSelection() == (1 if is_cd else 2)
        if hasattr(controls, "ctlspeccm"):
            config.peakcmap, config.spectracmap = "plasma", "unknown-colormap"
            controls.import_config_to_gui()
            assert controls.ctl2dcm.GetStringSelection() == "nipy_spectral"
            assert controls.ctlpeakcm.GetStringSelection() == "rainbow"
            assert controls.ctlspeccm.GetStringSelection() == "rainbow"
    if module_name == "unidec.UniDecIM":
        assert not hasattr(app.view.controls, "ctldatanorm")
        app.eng.config.datanorm = 0
        app.view.controls.export_gui_to_config()
        assert app.eng.config.datanorm == 0
    expected_full_stack_button = has_full_stack_button
    if expected_full_stack_button is not None:
        assert hasattr(app.view.controls, "rununidecstack") is expected_full_stack_button
        app.eng.config.smoothz = 1.5
        app.eng.config.subbufz = 2.5
        app.eng.config.zsig = 3.0
        app.eng.config.cdzsig = -0.5
        app.view.controls.import_config_to_gui()
        assert app.view.controls.ctlsmoothdt.GetValue() == "1.5"
        assert app.view.controls.ctlsubbuffdt.GetValue() == "2.5"
        assert app.view.controls.ctlzsig.GetValue() == "3.0"
        assert app.view.controls.ctlcdzsig.GetValue() == "-0.5"
        assert app.view.controls.subtypectl.GetSelection() == 0
        app.view.controls.subtypectl.SetSelection(1)
        if expected_full_stack_button:
            assert app.eng.config.chromsig == 0
            app.view.controls.ctlchromsig.SetValue("2.5")
        app.view.controls.ctlsmoothdt.SetValue("3.5")
        app.view.controls.ctlsubbuffdt.SetValue("4.5")
        app.eng.config.cdmsflag = 0
        app.view.controls.export_gui_to_config()
        assert app.eng.config.cdmsflag == 1
        assert (app.eng.config.smoothz, app.eng.config.subbufz) == (3.5, 4.5)
        assert (app.eng.config.smoothdt, app.eng.config.subbufdt) == (0, 0)
        assert (app.eng.config.zsig, app.eng.config.cdzsig, app.eng.config.CDcalmode) == (3.0, -0.5, 1)
        if expected_full_stack_button:
            assert app.eng.config.chromsig == 2.5
            assert app.eng.config.dtsig == 0.2
    if has_cd_chromatogram_type:
        assert app.view.controls.ctlchromatogram.GetStrings() == ["TIC", "BPC"]
        assert app.view.controls.ctlchromatogram.GetSelection() == 0
        assert app.view.controls.ctlnormchrom.GetValue() is False
        app.view.controls.ctlchromatogram.SetSelection(1)
        app.view.controls.export_gui_to_config()
        assert app.eng.config.chromatogram_type == 1
    if has_suppression_controls:
        suppression_controls = (
            "ctlsuppressiontopn",
            "ctlsuppressiontopx",
            "ctlsuppressionsatellite",
            "ctlsuppressionharmonic",
            "ctlsuppressionstartit",
        )
        assert all(hasattr(app.view.controls, name) for name in suppression_controls)
    expected_chrom_width = has_chrom_width
    if expected_chrom_width is not None:
        toggle = app.view.menu.dia_ptcr_toggle
        assert toggle.GetMenu() == app.view.menu.advancedmenu
        assert toggle.IsChecked()
        for enabled in (False, True):
            toggle.Check(enabled)
            event = wx.CommandEvent(wx.EVT_MENU.typeId, toggle.GetId())
            event.SetInt(int(enabled))
            assert app.view.GetEventHandler().ProcessEvent(event)
            assert app.eng.should_import_dia_ptcr("sample_DIA_PTCR.raw") is enabled
        assert hasattr(app.view.controls, "ctldtsig") is expected_chrom_width
        if expected_chrom_width:
            config = app.eng.config
            view = app.view
            windows = (
                (view.ctlmin, "time_window"), (view.ctlcpeaks_param1, "chrom_peak_width"),
                (view.ctlswwin, "sw_time_window"), (view.ctlswoffset, "sw_scan_offset"),
                (view.ctlscan, "scan_window"), (view.ctltmin, "time_start"), (view.ctltmax, "time_end"),
            )
            original_windows = {key: getattr(config, key) for _, key in windows}
            for control, key in windows:
                control.SetValue("8")
                setattr(config, key, 2.5)
            config.time_start = None
            app.load_to_gui()
            assert [control.GetValue() for control, _ in windows] == [
                "2.5", "2.5", "2.5", "2", "8", "", "2.5"
            ]
            app.get_from_gui()
            assert [getattr(config, key) for _, key in windows] == [2.5, 2.5, 2.5, 2., 8., None, 2.5]
            assert_invalid(app.get_from_gui, view.ctlmin)
            view.ctlmin.SetValue("")
            app.get_from_gui()
            assert config.time_window == 2.0 and view.ctlmin.GetValue() == "2.0"
            for key, value in original_windows.items():
                setattr(config, key, value)
            app.load_to_gui()
            view.ctlscan.SetValue(str(config.scan_window))
            assert app.eng.config.chromsig == 0
            assert hasattr(app.view.controls, "ctlUClineardecon")
            assert hasattr(app.view.controls, "ctlUCtype")
            assert app.view.controls.ctlUClineardecon.GetValue()
            assert app.view.controls.ctlUCtype.GetSelection() == 0
            assert app.view.ctlchromatogram.GetStrings() == ["TIC", "BPC"]
            assert app.view.ctlchromatogram.GetSelection() == 0
            app.view.ctlchromatogram.SetSelection(1)
            app.eng.ticdat = np.array([[0.0, 1.0]])
            app.eng.bpcdat = np.array([[0.0, 0.5]])
            with patch.object(app, "plot_chrom_shading") as replot:
                app.on_chromatogram_type()
                replot.assert_called_once_with()
            assert app.eng.config.chromatogram_type == 1
            app.view.controls.ctldtsig.SetValue("2.5")
            app.view.controls.ctlUCtype.SetSelection(1)
            app.view.controls.on_uctype()
            app.view.controls.export_gui_to_config()
            assert app.eng.config.chromsig == 2.5
            assert app.eng.config.UCtype == 1
            assert app.eng.config.UClineardecon == 0
            assert not app.view.controls.ctlUClineardecon.IsEnabled()
            assert_invalid(app.view.controls.export_gui_to_config, app.view.controls.ctldtsig)
            assert config.chromsig == 2.5
            app.view.controls.ctldtsig.SetValue("")
            app.view.controls.export_gui_to_config()
            assert config.chromsig == 0.0
            config.UCtype = 9
            app.view.controls.import_config_to_gui()
            assert app.view.controls.ctlUCtype.GetSelection() == 0
            assert app.view.controls.ctlUClineardecon.IsEnabled()
    if launcher_layout:
        buttons = [child for panel in app.view.GetChildren() for child in panel.GetChildren()
                   if child.__class__.__name__ == "Button"]
        labels = [button.GetLabel() for button in buttons]
        assert all("UniDec API Shell" not in label for label in labels)
        import wx
        file_menu = app.view.GetMenuBar().GetMenu(0)
        menu_item_ids = [item.GetId() for item in file_menu.GetMenuItems() if not item.IsSeparator()]
        assert menu_item_ids == [app.view.run_tests_item.GetId(), wx.ID_ABOUT, wx.ID_EXIT]
        from unidec import gui_self_test
        report = {
            "report_path": "report.json",
            "success": True,
            "summary": {status: 0 for status in (
                "pass", "skip", "failure", "timeout", "cancelled")},
        }
        with patch.object(gui_self_test, "run_controller", return_value=report) as run_controller, \
                patch.object(wx, "ProgressDialog"), \
                patch.object(wx, "MessageBox") as message_box:
            app.view.on_run_tests()
            test_thread = app.view.test_thread
            test_thread.join(timeout=5)
            assert not test_thread.is_alive()
            app.wx_app.Yield()
            run_controller.assert_called_once()
            message_box.assert_called_once()
            run_controller.reset_mock()
        with patch.object(wx, "MessageBox") as message_box:
            app.view.on_about()
            assert __version__ in message_box.call_args.args[0]
            message_box.reset_mock()
        with patch.object(app, "on_close") as on_close:
            app.view.on_exit()
            on_close.assert_called_once_with()
    if has_chrom_spectrum_menu:
        app.view.SetStatusText("Existing status", number=3)
        with patch.object(module.MetaUniDecBase, "on_pick_peaks"):
            app.on_pick_peaks()
        assert app.view.GetStatusBar().GetStatusText(3) == "Existing status"
        with patch.object(module.MetaUniDecBase, "on_pick_peaks"):
            app.eng.config.calc_unichrom_scores = True
            app.eng.pks.uniscore = .678
            app.on_pick_peaks()
        assert app.view.GetStatusBar().GetStatusText(3) == "UniScore: 67.8"
        assert not hasattr(app.view, "open_ud_button")
        assert not hasattr(app.view, "run_ud_button")
        assert not hasattr(app.view, "pick_peaks_button_individual")
        assert not hasattr(app.view, "singlepeakpanel")
        assert not hasattr(app.view, "plot2s")
        assert hasattr(app.view.ypanel, "popupID12")
        app.view.plot2.plotrefreshtop(np.array([1.0, 2.0]), np.array([1.0, 2.0]), config=app.eng.config)
        assert np.allclose(app.view.plot2.subplot1.get_position().bounds, [0.11, 0.11, 0.86, 0.8])
        assert not hasattr(app.eng, "unidec_eng")
        raw_data = np.array([[100.0, 1.0], [101.0, 2.0]])
        spectrum = Mock(rawdata=raw_data)
        app.eng.data.spectra = [spectrum]
        app.eng.filename = "sample.raw"
        app.eng.config.rawflag = 3
        with tempfile.TemporaryDirectory() as directory:
            app.eng.config.udir = directory
            from unidec import GUniDec
            with patch.object(GUniDec.UniDecApp, "start") as start:
                launched = app.on_open_ud(0)
            spectrum_path = os.path.join(directory, "sample_spectrum_1.txt")
            config_path = os.path.join(
                directory, "sample_spectrum_1_unidecfiles", "conf.dat")
            assert np.allclose(np.loadtxt(spectrum_path), raw_data)
            assert os.path.isfile(config_path)
            assert launched.eng.config.rawflag == 1
            assert app.eng.config.rawflag == 3
            start.assert_called_once_with()
            launched.view.Destroy()
            launched.wx_app.Yield()
            del launched

def check_lazy_workflows(app):
    import types
    import sys
    from unittest.mock import Mock, patch

    import unidec
    import unidec.modules

    assert "unidec.ImportWizard" not in sys.modules
    wizard_dialog = Mock()
    wizard_module = types.ModuleType("unidec.ImportWizard")
    wizard_module.ImportWizard = Mock(return_value=wizard_dialog)
    with patch.dict(sys.modules, {"unidec.ImportWizard": wizard_module}):
        with patch.object(unidec, "ImportWizard", wizard_module, create=True):
            app.on_import_wizard()
    wizard_module.ImportWizard.assert_called_once_with(app.view, dir=app.eng.config.UniDecDir)
    wizard_dialog.Show.assert_called_once_with()

    assert "unidec.modules.GridDecon" not in sys.modules
    grid_module = types.ModuleType("unidec.modules.GridDecon")
    grid_module.GridDeconWindow = Mock()
    app.eng.data.data2 = np.array([[100.0, 1.0], [101.0, 2.0]])
    with patch.dict(sys.modules, {"unidec.modules.GridDecon": grid_module}):
        with patch.object(unidec.modules, "GridDecon", grid_module, create=True):
            app.on_grid_decon(None)
    grid_module.GridDeconWindow.assert_called_once_with(
        app.view, app.eng.data.data2, config=app.eng.config)
