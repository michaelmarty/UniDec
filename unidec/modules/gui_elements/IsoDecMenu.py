"""Menu bar for the IsoDec window."""

import os

import wx

from unidec.modules.gui_elements.menu_base import _SpectrumFileMenu
from unidec.modules.gui_elements.help_menu import append_help_menu


class main_menu(_SpectrumFileMenu):
    def __init__(self, parent, config, pres):
        super().__init__(parent, config, pres)

        # File Menu
        self.menuOpen = self.filemenu.Append(
            wx.ID_OPEN,
            "Open File (Text, mzML, or Thermo RAW)\tCtrl+O",
            " Open a Text File in x y text, mzML, or Thermo RAW format",
        )
        self.menuOpenRaw = self.filemenu.Append(

            wx.ID_ANY,
            "Open Waters File",
            " Open a Waters .Raw File",
        )
        self.filemenu.AppendSubMenu(self.menuOpenRecent, "Open Recent File")
        self.filemenu.AppendSeparator()

        self.menupastespectrum = self.filemenu.Append(
            wx.ID_ANY,
            "Get Spectrum From Clipboard\tCtrl+G",
            "Pastes the spectrum, formats, and loads",
        )
        self.filemenu.AppendSeparator()

        # Menu item to reset the config file to default
        self.menuResetConfig = self.filemenu.Append(
            wx.ID_ANY,
            "Set Settings to Default",
            "Resets the settings to default",
        )
        self.parent.Bind(wx.EVT_MENU, self.pres.on_init_config, self.menuResetConfig)
        self.filemenu.AppendSeparator()

        self.menufigdialog = self.filemenu.Append(
            wx.ID_ANY,
            "Save Figure As",
            "Dialog to define path and extension for figure saving",
        )
        # Figure Submenu
        self.figmenu = wx.Menu()

        self.menuSaveFigure0 = self.figmenu.Append(
            wx.ID_ANY, "Save Figures as .pdf", "Save all figures to .pdf format"
        )
        self.menuSaveFigure1s = self.figmenu.Append(
            wx.ID_ANY,
            "Save Figures as PDF thumbnail",
            "Save all figures to small PDF format",
        )
        self.menuSaveFigure1 = self.figmenu.Append(
            wx.ID_ANY, "Save Figures as .eps", "Save all figures to .eps format"
        )
        self.menuSaveFigure2 = self.figmenu.Append(
            wx.ID_ANY, "Save Figures as .png", "Save all figures to .png format"
        )

        self.filemenu.AppendSubMenu(self.figmenu, "Save Figure Presets")
        self.filemenu.AppendSeparator()

        # Example Data
        self._append_examples(
            os.path.join(self.config.exampledatadir, "IsoDec"), shortcuts=True, exclude_ext="hdf5"
        )
        self.filemenu.AppendSeparator()
        self.menuAbout = self.filemenu.Append(
            wx.ID_ABOUT, "&About", " Information about this program"
        )
        self.menuExit = self.filemenu.Append(
            wx.ID_EXIT, "E&xit\tCtrl+Q", " Terminate the Program"
        )

        # Set Events for Menu Bar

        # File Menu
        self.parent.Bind(wx.EVT_MENU, self.pres.on_open, self.menuOpen)
        self.parent.Bind(wx.EVT_MENU, self.pres.on_raw_open, self.menuOpenRaw)

        self.parent.Bind(
            wx.EVT_MENU, self.pres.on_paste_spectrum, self.menupastespectrum
        )

        self.parent.Bind(
            wx.EVT_MENU, self.parent.on_save_figure_dialog, self.menufigdialog
        )
        self.parent.Bind(
            wx.EVT_MENU, self.parent.on_save_figure_pdf, self.menuSaveFigure0
        )
        self.parent.Bind(
            wx.EVT_MENU, self.parent.on_save_figure_eps, self.menuSaveFigure1
        )
        self.parent.Bind(
            wx.EVT_MENU, self.parent.on_save_figure_small, self.menuSaveFigure1s
        )
        self.parent.Bind(
            wx.EVT_MENU, self.parent.on_save_figure_png, self.menuSaveFigure2
        )
        self.parent.Bind(wx.EVT_MENU, self.parent.on_about, self.menuAbout)
        self.parent.Bind(wx.EVT_MENU, self.parent.on_exit, self.menuExit)

        # Add batch process to Tools Menu
        self.menuBatch = self.toolsmenu.Append(
            wx.ID_ANY, "Batch Process Full File", " Batch process all scans in a full file"
        )
        # Bind to self.parent.on_batch
        self.parent.Bind(wx.EVT_MENU, self.pres.on_batch, self.menuBatch)

        self.menuOpenDir = self.advancedmenu.Append(wx.ID_ANY, "Open Saved File Directory",
                                                    "Opens the save directory in the file explorer")
        self.parent.Bind(wx.EVT_MENU, self.parent.on_open_dir, self.menuOpenDir)

        ### Experimental Menu

        self.menuRemoveAssigned = self.experimentalmenu.Append(wx.ID_ANY, "Remove Assigned Peaks", "Experimental: Remove assigned peaks from the current spectrum")

        self.parent.Bind(wx.EVT_MENU, self.pres.on_remove_assigned_peaks, self.menuRemoveAssigned)

        # Setting Menu Bar
        self.menuBar = wx.MenuBar()
        self.menuBar.Append(self.filemenu, "&File")
        self.menuBar.Append(self.toolsmenu, "Tools")
        # self.menuBar.Append(self.analysismenu, "Analysis")
        self.menuBar.Append(self.advancedmenu, "Advanced")
        self.menuBar.Append(self.experimentalmenu, "Experimental")
        append_help_menu(self.parent, self.menuBar)
        self.parent.SetMenuBar(self.menuBar)

    def on_example_data(self, e):
        try:
            self._open_example_for_id(e.GetId())
        except Exception as error:
            try:
                self._open_example_for_id(e)
            except Exception as fallback_error:
                print(error)
                print(fallback_error)
