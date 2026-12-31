"""Exercise the real IsoDec controls and their configuration bindings."""

from importlib.util import find_spec
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import Mock, patch

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestIsoDecControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.gui_elements.IsoDecControls import MainControls
        from unidec.modules.isodec_config import IsoDecConfig
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx, cls.controls_type, cls.iso_config_type, cls.config_type = wx, MainControls, IsoDecConfig, UniDecConfig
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
        self.config.idconfig = self.iso = self.iso_config_type(self.config)
        self.presenter = Mock()
        self.controls = self.controls_type(self.frame, self.config, self.presenter, self.wx.Panel(self.frame))
        self.config.minmz, self.config.maxmz = 100., 500.
        self.iso.phaseres, self.iso.adductmass = 4, -1.25
        self.iso.write_msalign, self.iso.write_tsv = 1, 2
        self.controls.import_config_to_gui()

    @unittest.skipUnless(find_spec("isogen.protein_mods"), "IsoDecGUI requires isogen.protein_mods")
    def test_presenter_parameter_bindings(self):
        from unidec.IsoDecGUI import IsoDecPres
        from tests.test_parameter_panels import check_window_parameters

        with patch.object(self.wx, "App", return_value=self.app), \
                patch.object(IsoDecPres, "on_open_file"), patch("sys.argv", ["isodec"]):
            presenter = IsoDecPres()
        try:
            check_window_parameters(presenter, "unidec.IsoDecGUI")
        finally:
            presenter.view.Destroy()
            self.app.Yield()

    @unittest.skipUnless(find_spec("isogen.protein_mods"), "IsoDecGUI requires isogen.protein_mods")
    def test_dev_startup_file_opens_and_deconvolves_a_spectrum(self):
        from unidec.IsoDecGUI import IsoDecPres
        from unidec.modules import dev_startup

        example = Path(dev_startup.__file__).parents[1] / "bin" / "Example Data" / "IsoDec" / "test2.txt"
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            shutil.copy(example, root)
            (root / "dev_startup.json").write_text(
                '{"IsoDec": {"file": "test2.txt", "run": ["unidec", "plot_peaks"]}}', encoding="utf-8")
            with patch.object(self.wx, "App", return_value=self.app), patch("sys.argv", ["isodec"]), \
                    patch.object(IsoDecPres, "read_recent", return_value=[]), \
                    patch.object(IsoDecPres, "write_to_recent"):
                presenter = IsoDecPres()
                try:
                    with patch.object(dev_startup, "repository_root", return_value=root):
                        dev_startup.run_dev_startup(presenter)
                    self.assertEqual(Path(presenter.top_path), root / "test2.txt")
                    self.assertGreater(len(presenter.eng.pks.peaks), 0)
                    self.assertEqual(presenter.view.peakpanel.list_ctrl.GetItemCount(), len(presenter.eng.pks.peaks))
                finally:
                    presenter.view.Destroy()
                    self.app.Yield()

    def test_imports_legacy_flags_and_exports_numeric_settings_and_polarity(self):
        controls = self.controls
        self.assertTrue(controls.ctlexportmsalign.GetValue())
        self.assertFalse(controls.ctlexporttsv.GetValue())
        self.assertEqual(controls.ctlphaseres.GetSelection(), 0)
        self.assertTrue(controls.ctlnegmode.GetValue())

        controls.ctlminmz.SetValue("125.5")
        controls.ctlmassbins.SetValue("2.5")
        controls.ctlmatchtol.SetValue("4.25")
        controls.ctlexportmsalign.SetValue(False)
        controls.ctlexporttsv.SetValue(True)
        controls.ctltypelist.SetStringSelection("Rna")
        controls.ctlphaseres.SetSelection(1)
        controls.ctlnegmode.SetValue(False)
        controls.export_gui_to_config()

        self.assertEqual((self.config.minmz, self.config.maxmz, self.config.massbins), (125.5, 500., 2.5))
        self.assertEqual((self.iso.matchtol, self.iso.phaseres, self.iso.adductmass), (4.25, 8, 1.25))
        self.assertEqual((self.iso.write_msalign, self.iso.write_tsv, self.iso.analyte_type), (0, 1, "Rna"))
        controls.import_config_to_gui()
        self.assertEqual(controls.ctlphaseres.GetSelection(), 1)
        self.assertFalse(controls.ctlnegmode.GetValue())

        controls.ctlphaseres.SetSelection(0)
        controls.ctlnegmode.SetValue(True)
        self.dispatch(controls.ctlnegmode, self.wx.EVT_CHECKBOX)
        self.assertEqual((self.iso.phaseres, self.iso.adductmass), (4, -1.25))
        self.assertEqual(float(controls.ctladductmass.GetValue()), -1.25)

    def test_batch_import_preserves_current_parameters_and_optionally_loads_mz_limits(self):
        controls = self.controls
        controls.ctlmassbins.SetValue("9")
        controls.ctlmatchtol.SetValue("7")
        self.config.minmz, self.config.maxmz = 200., 600.
        self.config.batchflag = 1
        controls.import_config_to_gui()
        self.assertEqual(float(controls.ctlminmz.GetValue()), 100.)
        self.assertEqual(float(controls.ctlmaxmz.GetValue()), 500.)
        self.config.batchflag = 2
        controls.import_config_to_gui()
        self.assertEqual(float(controls.ctlminmz.GetValue()), 200.)
        self.assertEqual(float(controls.ctlmaxmz.GetValue()), 600.)
        self.assertEqual(controls.ctlmassbins.GetValue(), "9")
        self.assertEqual(controls.ctlmatchtol.GetValue(), "7")
        self.assertFalse(controls.IsFrozen())

    def dispatch(self, control, binder):
        event = self.wx.CommandEvent(binder.typeId, control.GetId())
        event.SetEventObject(control)
        self.assertTrue(self.frame.ProcessEvent(event))

    def test_run_and_fragment_buttons_and_colormap_wheel_binding(self):
        controls = self.controls
        for button, handler in (
            (controls.runallbutton, self.presenter.on_run_all),
            (controls.matchsequencebutton, self.presenter.on_match_sequence),
            (controls.bruteforcebutton, self.presenter.on_brute_force_match),
        ):
            self.dispatch(button, self.wx.EVT_BUTTON)
            handler.assert_called_once()
        self.assertEqual(controls.ctlfragmentation.GetValue(), "ETD")
        self.assertTrue(controls.ctlmultiplemonoisotopics.GetValue())
        self.assertTrue(controls.ctlpeakcm.ProcessEvent(self.wx.MouseEvent(self.wx.wxEVT_MOUSEWHEEL)))
