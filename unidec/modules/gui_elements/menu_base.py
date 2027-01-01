"""Shared File menu and preset items for the application menus."""

import os

import numpy as np
import wx

from unidec.modules.isolated_packages import preset_manager


def _nearest_menu_index(entries, item_id):
    ids = entries[:, 0].astype(float)
    return np.argmin(np.abs(ids - item_id))


class _FileMenu(wx.Menu):
    def __init__(self, parent, config, pres):
        super(wx.Menu, self).__init__()
        self.pres = pres
        self.config = config
        self.parent = parent

        self.filemenu = wx.Menu()
        self.toolsmenu = wx.Menu()
        self.analysismenu = wx.Menu()
        self.advancedmenu = wx.Menu()
        self.experimentalmenu = wx.Menu()
        self.menuOpenRecent = wx.Menu()

    def _append_examples(self, directory, *, shortcuts=False, **filters):
        self.examplemenu, self.masterd2 = preset_manager.make_preset_menu(
            directory, exclude_dir="_unidecfiles", topi=2500, **filters
        )
        if shortcuts:
            self.menukeys = [
                [str(index), self.pres.on_ex, item] for index, (_, _, item) in enumerate(self.masterd2[:10], 1)
            ]
        self.filemenu.AppendSubMenu(self.examplemenu, "Load Example Data")
        for _, _, item in self.masterd2:
            self.parent.Bind(wx.EVT_MENU, self.on_example_data, item)

    def _open_example_for_id(self, item_id):
        self._load_example(_nearest_menu_index(self.masterd2, item_id))

    def on_example_data(self, e):
        try:
            self._open_example_for_id(e.GetId())
        except Exception as error:
            print(error)

    def _update_recent(self, ext, *, include):
        for item in reversed(self.menuOpenRecent.GetMenuItems()):
            self.menuOpenRecent.DestroyItem(item)

        added = 0
        for file_path in self.pres.recent_files:
            if added >= 5:
                break
            file_ext = os.path.splitext(os.path.basename(file_path))[1]
            if (file_ext == ext) == include:
                self.add_to_recent(file_path)
                added += 1


class _SpectrumFileMenu(_FileMenu):
    def _load_example(self, pos):
        self.load_example_data(pos)

    def load_example_data(self, pos):
        path = self.masterd2[pos, 1]
        directory, filename = os.path.split(path)
        print("Opening Path:", path, filename, directory)
        self.pres.on_open_file(filename, directory)

    def update_recent(self):
        self._update_recent(".hdf5", include=False)

    def add_to_recent(self, file_path):
        directory, filename = os.path.split(file_path)
        item = self.menuOpenRecent.Append(wx.ID_ANY, filename)
        self.parent.Bind(wx.EVT_MENU, lambda e: self.pres.on_open_file(filename, directory), item)


class _PresetHandlers:
    def on_defaults(self, e):
        """Apply the selected built-in preset and refresh the GUI configuration."""
        nid = e.GetId() % 100
        if nid == 0:
            self.config.default_high_res()
        elif nid == 1:
            self.config.default_decon_params()
        elif nid == 2:
            self.config.default_isotopic_res()
        elif nid == 3:
            self.config.default_nanodisc()
        elif nid == 99:
            self.config.default_low_res()
        self.pres.import_config(None)

    def _bind_custom_defaults(self):
        for _, _, item in self.masterd:
            self.parent.Bind(wx.EVT_MENU, self.on_custom_defaults, item)

    def on_custom_defaults(self, e):
        try:
            pos = _nearest_menu_index(self.masterd, e.GetId())
            path = self.masterd[pos, 1]
            print("Opening Config:", path)
            self.pres.import_config(path)
        except Exception as error:
            print(error)


class _BuiltInPresets(_PresetHandlers):
    def _append_default_config_items(self):
        self.menuLoadDefault = self.filemenu.Append(
            wx.ID_ANY, "Load Default Config File", "Load in default configuration file"
        )
        self.menuSaveDefault = self.filemenu.Append(
            wx.ID_ANY, "Save Default Config File", "Save default configuration file"
        )

    def _bind_default_config_items(self):
        self.parent.Bind(wx.EVT_MENU, self.pres.on_save_default, self.menuSaveDefault)
        self.parent.Bind(wx.EVT_MENU, self.pres.on_load_default, self.menuLoadDefault)

    def _build_default_menu(self):
        self.defaultmenu = wx.Menu()
        self.menuDefault2 = self.defaultmenu.Append(
            1001, "UniDec Default", "General Default. Similar to High-Resolution Native."
        )
        self.menuDefault0 = self.defaultmenu.Append(
            999, "Low-resolution Native", "General defaults for low-resolution native MS"
        )
        self.menuDefault1 = self.defaultmenu.Append(
            1000, "High-resolution Native", "Defaults for high-resolution data (Exactive EMR)."
        )
        self.menuDefault3 = self.defaultmenu.Append(
            1002, "Isotopic Resolution", "Defaults for isotopically resolved data."
        )
        self.menuDefault4 = self.defaultmenu.Append(1003, "Nanodiscs", "Defaults for POPC Nanodiscs.")

    def _bind_builtin_defaults(self):
        for item in (self.menuDefault0, self.menuDefault1, self.menuDefault2, self.menuDefault3, self.menuDefault4):
            self.parent.Bind(wx.EVT_MENU, self.on_defaults, item)

    def _append_deconvolution_modes(
        self, subtract_help="Experimental version with automatic baseline subtraction"
    ):
        self.advancedmenu.AppendSeparator()
        self.advancedmenu.Append(401, "Best Mode", "Best UniDec Deconvolution Algorithm", wx.ITEM_RADIO)
        self.advancedmenu.Append(
            402, "Auto Baseline", "Experimental version with automatic baseline fitting", wx.ITEM_RADIO
        )
        self.advancedmenu.Append(403, "Auto Baseline Subtract", subtract_help, wx.ITEM_RADIO)
        for item_id in (401, 402, 403):
            self.parent.Bind(wx.EVT_MENU, self.menu_401_403, id=item_id)

    def menu_401_403(self, event):
        """Update the UniDec deconvolution algorithm selected in the Advanced menu."""
        event_id = event.GetId()
        if event_id in (401, 402, 403):
            self.config.aggressiveflag = event_id - 401
        print(self.config.aggressiveflag)
