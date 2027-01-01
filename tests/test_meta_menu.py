"""Check the shared MetaUniDec and UniChrom menu in each window mode."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, call, patch

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMetaMenu(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.metaunidec.gui_elements.ud_menu_meta import meta_menu
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx, cls.menu_type, cls.config_type = wx, meta_menu, UniDecConfig
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def make_menu(self, kind, imflag):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        config = self.config_type()
        config.initialize()
        config.imflag = imflag
        config.presetdir = directory.name
        config.exampledatadir = config.exampledatadirUC = directory.name
        example = Path(directory.name, "example.hdf5" if kind == "Meta" else "example.raw")
        example.touch()
        (Path(directory.name) / "preset.dat").touch()
        frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(frame.Destroy)
        for name in ("on_save_figure_dialog", "on_save_figure_eps", "on_save_figure_pdf",
                     "on_save_figure_png", "on_save_figure_small", "on_open_dir", "on_about", "on_exit"):
            setattr(frame, name, Mock())
        frame.tabbed = False
        frame.plot_layout_menu_text = Mock(return_value=("Plot layout", "Change plot layout"))
        frame.pres = pres = Mock()
        pres.recent_files = ["ignore.raw", "project.hdf5"]
        pres.eng.dia_ptcr_enabled = True
        menu = self.menu_type(frame, config, pres, type=kind)
        frame.SetMenuBar(menu.menuBar)
        return frame, menu, pres, example

    def dispatch(self, frame, item, *, checked=None):
        event = self.wx.CommandEvent(self.wx.EVT_MENU.typeId, item.GetId())
        if checked is not None:
            event.SetInt(int(checked))
        self.assertTrue(frame.ProcessEvent(event))

    def test_chrom_menu_opens_example_and_recent_project_and_toggles_dia(self):
        frame, menu, pres, example = self.make_menu("Chrom", 0)
        from unidec.modules.gui_elements.help_menu import DOCUMENTATION_URL

        help_menu = menu.menuBar.GetMenu(menu.menuBar.FindMenu("Help"))
        [documentation] = help_menu.GetMenuItems()
        with patch("unidec.modules.gui_elements.help_menu.webbrowser.open") as browser:
            self.dispatch(frame, documentation)
        browser.assert_called_once_with(DOCUMENTATION_URL)
        self.assertTrue(menu.dia_ptcr_toggle.IsChecked())
        for flag in (False, True):
            self.dispatch(frame, menu.dia_ptcr_toggle, checked=flag)
            self.assertIs(pres.eng.dia_ptcr_enabled, flag)
        self.dispatch(frame, menu.menuopenhdf5)
        pres.on_open_hdf5.assert_called_once()
        self.dispatch(frame, menu.masterd2[0, 2])
        pres.open_file.assert_called_once_with(str(example))
        menu.update_recent()
        [recent] = menu.menuOpenRecent.GetMenuItems()
        self.assertEqual(recent.GetItemLabelText(), "project.hdf5")
        self.dispatch(frame, recent)
        pres.open_file.assert_called_with("project.hdf5")

    def test_meta_menu_exposes_import_and_help_actions_in_im_mode(self):
        frame, menu, pres, example = self.make_menu("Meta", 1)
        self.assertNotEqual(menu.menuBar.FindMenu("Help"), self.wx.NOT_FOUND)
        self.assertFalse(hasattr(menu, "menuopenhdf5"))
        self.dispatch(frame, menu.wizardmenu)
        pres.on_wizard.assert_called_once()
        self.dispatch(frame, menu.menufliptabbed)
        pres.on_flip_tabbed.assert_called_once()
        self.dispatch(frame, menu.masterd2[0, 2])
        pres.open_file.assert_called_once_with(str(example))

    def test_meta_menu_applies_builtin_and_custom_presets_and_deconvolution_modes(self):
        frame, menu, pres, example = self.make_menu("Meta", 0)
        config = menu.config
        for item, method in (
            (menu.menuDefault0, "default_low_res"), (menu.menuDefault1, "default_high_res"),
            (menu.menuDefault2, "default_decon_params"), (menu.menuDefault3, "default_isotopic_res"),
            (menu.menuDefault4, "default_nanodisc"),
        ):
            with self.subTest(preset=method), patch.object(config, method) as apply_preset:
                self.dispatch(frame, item)
                apply_preset.assert_called_once_with()
        preset_path = str(example.with_name("preset.dat"))
        preset_item, = [item for _, path, item in menu.masterd if path == preset_path]
        self.dispatch(frame, preset_item)
        self.assertEqual(pres.import_config.call_args_list, [call(None)] * 5 + [call(preset_path)])
        pres.import_config.side_effect = OSError("preset was removed")
        self.dispatch(frame, preset_item)
        pres.import_config.side_effect = None
        menu.on_defaults(self.wx.CommandEvent(self.wx.EVT_MENU.typeId, 1004))
        self.assertEqual(pres.import_config.call_args.args, (None,))
        for item_id in (401, 402, 403):
            self.dispatch(frame, menu.advancedmenu.FindItemById(item_id))
            self.assertEqual(config.aggressiveflag, item_id - 401)
        menu.menu_401_403(self.wx.CommandEvent(self.wx.EVT_MENU.typeId, 400))
        self.assertEqual(config.aggressiveflag, 2)

    def test_recent_project_menu_limits_entries_and_refreshes_existing_items(self):
        frame, menu, pres, _ = self.make_menu("Meta", 0)
        pres.recent_files = ["skip.raw", *(f"project{i}.hdf5" for i in range(7))]
        menu.update_recent()
        self.assertEqual([item.GetItemLabelText() for item in menu.menuOpenRecent.GetMenuItems()],
                         [f"project{i}.hdf5" for i in range(5)])
        pres.recent_files = ["replacement.hdf5"]
        menu.update_recent()
        item, = menu.menuOpenRecent.GetMenuItems()
        self.dispatch(frame, item)
        pres.open_file.assert_called_once_with("replacement.hdf5")

    def test_spectrum_menu_uses_shortcuts_and_opens_examples_and_recent_files(self):
        from unidec.modules.gui_elements.menu_base import _SpectrumFileMenu

        frame = self.wx.Frame(None)
        self.addCleanup(frame.Destroy)
        presenter = Mock(recent_files=["ignore.hdf5", "sample.dat"])
        menu = _SpectrumFileMenu(frame, self.config_type(), presenter)
        with TemporaryDirectory() as directory:
            example = Path(directory) / "example.dat"
            example.touch()
            menu._append_examples(directory, shortcuts=True, ext=".dat")
            [[key, callback, item]] = menu.menukeys
            self.assertEqual(key, "1")
            self.assertIs(callback, presenter.on_ex)
            self.dispatch(frame, item)
            presenter.on_open_file.assert_called_once_with(example.name, directory)
            presenter.on_open_file.side_effect = OSError("example was removed")
            self.dispatch(frame, item)
            presenter.on_open_file.side_effect = None
        menu.update_recent()
        item, = menu.menuOpenRecent.GetMenuItems()
        self.dispatch(frame, item)
        presenter.on_open_file.assert_called_with("sample.dat", "")
