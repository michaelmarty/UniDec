"""Main window layout for UniChrom."""

from operator import index

import wx
import os
from unidec.metaunidec.gui_elements.list_ctrls import ListCtrlPanel
from unidec.metaunidec.gui_elements.ud_cont_meta import main_controls
from unidec.metaunidec.gui_elements.ud_menu_meta import meta_menu
from unidec.modules.gui_elements import peaklistsort, mainwindow_base
from unidec.modules.gui_elements.parameter_controls import NumericParameterCtrl, add_choice_control
import wx.lib.scrolledpanel as scrolled
from unidec.modules.plotting import PlottingWindow


class ChromWindow(mainwindow_base.MainwindowBase):
    def __init__(self, parent, title, config=None, iconfile=None, *args, **kwargs):
        if config is None:
            config = parent.eng.config
        mainwindow_base.MainwindowBase.__init__(self, parent, title, config, iconfile)
        # wx.Frame.__init__(self, None, title=title)  # ,size=(200,-1))
        self.meta = True
        self.icon_path = self.config.iconfile

        self.datachoices = {0: "Raw Data", 1: "Processed Data", 2: "Zero Charge Mass Spectrum"}
        self.extractchoices = {0: "Height", 1: "Local Max", 2: "Area", 3: "Center of Mass", 4: "Local Max Position"}
        self.extractlabels = {0: "Intensity", 1: "Intensity", 2: "Area", 3: "Mass", 4: "Mass"}

        statusbar_log_silencer = wx.LogNull()
        self.CreateStatusBar(7)
        self.SetStatusWidths([-1, -4, -2, -4, -5, -5, -3])
        del statusbar_log_silencer


        self.menu = meta_menu(self, self.config, self.pres, type="Chrom")
        self.SetMenuBar(self.menu.menuBar)

        self.panel = wx.Panel(self)
        self.panel.SetDropTarget(ChromDropTarget(self))

        self.mainsizer = wx.BoxSizer(wx.HORIZONTAL)

        self.leftsizer = wx.BoxSizer(wx.VERTICAL)
        # noinspection PyUnresolvedReferences
        labelfont = wx.Font(16, wx.DECORATIVE, wx.ITALIC, wx.NORMAL)

        self.ctlsizer = wx.BoxSizer(wx.VERTICAL)
        label = wx.StaticText(self.panel, label="Chromatogram Parsing Tools", size=(300, 30))
        label.SetFont(labelfont)
        self.ctlsizer.Add(label, 0)

        self.window_controls = []
        self.ctlchromatogram = add_choice_control(
            self.window_controls, self.panel, "chromatogram_type", "Chromatogram Type",
            selection_type=index, majorDimension=2, style=wx.RA_SPECIFY_COLS
        )
        self.Bind(wx.EVT_RADIOBOX, self.pres.on_chromatogram_type, self.ctlchromatogram)
        self.ctlsizer.Add(self.ctlchromatogram, 0, wx.EXPAND)

        self.manual_add_button = wx.Button(self.panel, label="Add From Manual Selection")
        self.Bind(wx.EVT_BUTTON, self.pres.on_manual_add, self.manual_add_button)
        self.ctlsizer.Add(self.manual_add_button)

        tsizer0 = wx.BoxSizer(wx.HORIZONTAL)
        self.cpeaksbutton = wx.Button(self.panel, label="Find Chrom. Peaks Near Width:")
        self.Bind(wx.EVT_BUTTON, self.pres.on_chrom_peaks, self.cpeaksbutton)
        tsizer0.Add(self.cpeaksbutton)

        self.ctlcpeaks_param1 = NumericParameterCtrl(self.panel, "chrom_peak_width", (50, 20), parser=float)
        tsizer0.Add(self.ctlcpeaks_param1, 0, wx.ALIGN_CENTER_VERTICAL)
        tsizer0.Add(wx.StaticText(self.panel, label="min"), 0, wx.ALIGN_CENTER_VERTICAL)

        self.ctlsizer.Add(tsizer0)

        tsizer1 = wx.BoxSizer(wx.HORIZONTAL)
        self.timepartbutton = wx.Button(self.panel, label="Partition in Time Steps of:")
        self.Bind(wx.EVT_BUTTON, self.pres.on_timepart, self.timepartbutton)
        tsizer1.Add(self.timepartbutton)

        self.ctlmin = NumericParameterCtrl(self.panel, "time_window", (50, 20), parser=float)
        tsizer1.Add(self.ctlmin, 0, wx.ALIGN_CENTER_VERTICAL)
        tsizer1.Add(wx.StaticText(self.panel, label="min"), 0, wx.ALIGN_CENTER_VERTICAL)

        self.ctlsizer.Add(tsizer1)

        # Add Partition in Scan Steps of control
        tsizer1b = wx.BoxSizer(wx.HORIZONTAL)
        self.scanpartbutton = wx.Button(self.panel, label="Partition in Scan Steps of:")
        self.Bind(wx.EVT_BUTTON, self.pres.on_scanpart, self.scanpartbutton)
        tsizer1b.Add(self.scanpartbutton)

        self.ctlscan = NumericParameterCtrl(self.panel, "scan_window", (50, 20), parser=float)
        tsizer1b.Add(self.ctlscan, 0, wx.ALIGN_CENTER_VERTICAL)
        # tsizer1b.Add(wx.StaticText(self.panel, label="scans"), 0, wx.ALIGN_CENTER_VERTICAL)

        self.ctlsizer.Add(tsizer1b)

        tsizer2 = wx.BoxSizer(wx.HORIZONTAL)
        self.swbutton = wx.Button(self.panel, label="Sliding Window (min):")
        self.Bind(wx.EVT_BUTTON, self.pres.on_sliding_window, self.swbutton)
        tsizer2.Add(self.swbutton)

        self.ctlswwin = NumericParameterCtrl(self.panel, "sw_time_window", (50, 20), parser=float)
        tsizer2.Add(self.ctlswwin, 0, wx.ALIGN_CENTER_VERTICAL)
        tsizer2.Add(wx.StaticText(self.panel, label="Offset (#):"), 0, wx.ALIGN_CENTER_VERTICAL)

        self.ctlswoffset = NumericParameterCtrl(self.panel, "sw_scan_offset", (50, 20), display_type=int, parser=float)
        tsizer2.Add(self.ctlswoffset, 0, wx.ALIGN_CENTER_VERTICAL)
        # tsizer2.Add(wx.StaticText(self.panel, label="min"), 0, wx.ALIGN_CENTER_VERTICAL)

        self.ctlsizer.Add(tsizer2)

        tsizer2 = wx.BoxSizer(wx.HORIZONTAL)
        tsizer2.Add(wx.StaticText(self.panel, label="Time Start:"), 0, wx.ALIGN_CENTER_VERTICAL)
        self.ctltmin = NumericParameterCtrl(self.panel, "time_start", (50, 20))
        tsizer2.Add(self.ctltmin, 0, wx.ALIGN_CENTER_VERTICAL)
        tsizer2.Add(wx.StaticText(self.panel, label="End:"), 0, wx.ALIGN_CENTER_VERTICAL)
        self.ctltmax = NumericParameterCtrl(self.panel, "time_end", (50, 20))
        tsizer2.Add(self.ctltmax, 0, wx.ALIGN_CENTER_VERTICAL)
        # tsizer2.Add(wx.StaticText(self.panel, label="min. Offset:"), 0, wx.ALIGN_CENTER_VERTICAL)
        self.ctlsizer.Add(tsizer2)

        self.window_controls.extend((
            self.ctlmin, self.ctlcpeaks_param1, self.ctlswwin, self.ctlswoffset,
            self.ctlscan, self.ctltmin, self.ctltmax,
        ))
        for control in self.window_controls:
            control.load(self.config)

        self.clear_button = wx.Button(self.panel, label="Clear All Spectra")
        self.Bind(wx.EVT_BUTTON, self.pres.on_clear_spectra, self.clear_button)
        self.ctlsizer.Add(self.clear_button)

        label = wx.StaticText(self.panel, label="Parsed Spectra", size=(300, 30))
        label.SetFont(labelfont)
        self.ctlsizer.Add(label, 0)

        self.leftsizer.Add(self.ctlsizer)

        self.ypanel = ListCtrlPanel(self.panel, self.pres, size=(300, 300))
        self.leftsizer.Add(self.ypanel, 1, wx.EXPAND)

        self.mainsizer.Add(self.leftsizer, 0, wx.EXPAND)

        plotwindow = scrolled.ScrolledPanel(self.panel)
        sizerplot = wx.GridBagSizer()

        figsize = (4.99, 4)
        self.plotc = PlottingWindow.Plot1d(plotwindow, figsize=figsize)  # Chromatogram
        self.plotm = PlottingWindow.Plot1d(plotwindow, figsize=figsize)  # Selection from chromatogram
        self.plot1 = PlottingWindow.Plot1d(plotwindow, smash=1, figsize=figsize,
                                           axes=[0.2, 0.2, 0.75, 0.71])  # MUD Plot 1 m/z cascade
        self.plot2 = PlottingWindow.Plot1d(plotwindow, figsize=figsize,
                                           axes=[0.11, 0.11, 0.86, 0.8])  # MUD Deconvolved Data
        self.plot7 = PlottingWindow.Plot1d(plotwindow, figsize=figsize)  # MUD Extraction
        self.plot3 = PlottingWindow.Plot2d(plotwindow, figsize=figsize)  # MUD 2D m/z vs. time
        self.plot5 = PlottingWindow.Plot2d(plotwindow, figsize=figsize)  # MUD 2D mass vs. time

        # Bind Plotc to the EVT_SCANS_SELECTED event
        self.Bind(self.plotc.EVT_SCANS_SELECTED, self.pres.on_selection_event, self.plotc)

        sizerplot.Add(self.plotc, (0, 0), span=(1, 1), flag=wx.EXPAND)
        sizerplot.Add(self.plot1, (0, 1), span=(1, 1), flag=wx.EXPAND)
        sizerplot.Add(self.plot2, (1, 0), span=(1, 2), flag=wx.EXPAND)
        sizerplot.Add(self.plotm, (2, 0), span=(1, 1), flag=wx.EXPAND)
        sizerplot.Add(self.plot7, (2, 1), span=(1, 1), flag=wx.EXPAND)
        sizerplot.Add(self.plot3, (3, 0), span=(1, 1), flag=wx.EXPAND)
        sizerplot.Add(self.plot5, (3, 1), span=(1, 1), flag=wx.EXPAND)

        self.plots = [self.plotc, self.plot7, self.plot1, self.plot2, self.plotm, self.plot3, self.plot5]
        self.bind_plot_cursor()
        self.plot1.mzlimits_callback = self.pres.on_get_mzlimits
        self.plotnames = ["Chrom_TIC", "ChromFigure_XIC", "ChromFigure_mz", "ChromFigure_mass", "Chrom_mz_selected",
                          "Chrom2Dmz", "Chrom2Dmass"]

        self.plotpanel = plotwindow

        plotwindow.SetSizerAndFit(sizerplot)
        plotwindow.SetupScrolling()

        self.mainsizer.Add(plotwindow, 1, wx.EXPAND)

        self.sizer3 = wx.BoxSizer(wx.VERTICAL)
        label = wx.StaticText(self.panel, label=" Peaks for Parsed Spectra", size=(300, 30))
        label.SetFont(labelfont)
        self.sizer3.Add(label, 0)
        self.peakpanel = peaklistsort.PeakListCtrlPanel(self.panel, meta=True)
        self.bind_peakpanel(meta=True)
        self.sizer3.Add(self.peakpanel, 0, wx.EXPAND)
        self.mainsizer.Add(self.sizer3, 0, wx.EXPAND)

        self.controls = main_controls(
            self, self.config, self.pres, self.panel, self.icon_path, chrom_mode=True
        )
        self.mainsizer.Add(self.controls, 0, wx.EXPAND)

        self.panel.SetSizer(self.mainsizer)
        self.mainsizer.Fit(self)

        self.plotpanel.SetMinSize(wx.Size(-1, -1))
        self.plotpanel.Bind(wx.EVT_SIZE, self.resize_plots)

        keys = [["E", self.pres.on_auto, self.controls.autobutton],
                # ["G", self.pres.on_paste_spectrum, self.menu.menupastespectrum],
                ["R", self.pres.on_unidec_button, self.controls.udbutton],
                ["D", self.pres.on_dataprep_button, self.controls.dataprepbutton],
                ["O", self.pres.on_open, self.menu.openmenu],  # ["I", self.pres.on_integrate],
                ["P", self.pres.on_pick_peaks, self.controls.plotbutton],  # ["K", self.pres.on_plot_peaks],
                # ["C", self.pres.on_plot_composite, self.controls.compositebutton],
                # ["N", self.pres.on_wizard, self.menu.wizardmenu],
                # ["F", self.pres.on_plot_offsets],  # ["Z", self.pres.on_charge_plot],
                # ["L", self.pres.on_load_state], ["S", self.pres.on_save_state],
                # ["B", self.pres.on_batch_run, self.menu.menubatchrun],
                ["Q", self.on_exit, self.menu.menuExit],
                ["T", self.pres.on_mass_tools, self.menu.menuMassFile],
                ["M", self.pres.on_match, self.menu.menumatch],
                ["W", self.pres.on_auto_peak_width, self.menu.menuAutoWidth],
                # ["Z", self.pres.on_undo, self.menu.menuundo],
                # ["Y", self.pres.on_redo, self.menu.menuredo],
                ["H", self.pres.on_gen_html_report, self.menu.menuSaveFigureHTML],
                ["K", self.pres.on_kendrick, self.menu.menukendrick]
                ]
        self.setup_shortcuts(keys)

        self.Centre()
        self.Show(True)

    def clear_plots(self, e=None):
        self.plot1.clear_plot()
        self.plot2.clear_plot()
        self.plot7.clear_plot()
        self.plot3.clear_plot()
        self.plot5.clear_plot()
        self.reset_zoom()

    def export_gui_to_config(self):
        self.controls.export_gui_to_config()
        self.ctlchromatogram.save(self.config)
        self.pres.export_vars()

    def import_config_to_gui(self):
        self.controls.import_config_to_gui()
        self.ctlchromatogram.load(self.config)

    def on_motion(self, xpos, ypos):
        try:
            if xpos is not None and ypos is not None:
                self.SetStatusText("x=%.4f y=%.2f" % (xpos, ypos), number=6)
        except:
            pass


class ChromDropTarget(wx.FileDropTarget):
    """
    Import a dropped _conf.dat file, open a single dropped file, or run several dropped files as a batch.
    """

    def __init__(self, window):
        wx.FileDropTarget.__init__(self)
        self.window = window

    def OnDropFiles(self, x, y, filenames):
        """
        When files are dropped, either open a single file or run in batch.
        """
        if len(filenames) == 1:
            path = filenames[0]
            if os.path.basename(path) == "conf.dat" or path.endswith("_conf.dat"):
                print("Importing Configuration File:", path)
                self.window.pres.import_config(path)
            else:
                self.window.pres.open_file(path)
        elif len(filenames) > 1:
            self.window.pres.batch_run(filenames)
        else:
            print("Error in drag and drop.")
        return 0
