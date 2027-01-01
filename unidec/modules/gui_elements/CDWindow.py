"""Main window layout for UniDecCD."""

import wx
import wx.lib.scrolledpanel as scrolled

from unidec.modules.gui_elements import CD_controls
from unidec.modules.gui_elements import CDMenu
from unidec.modules.plotting import PlottingWindow, plot3d
from unidec.modules import miscwindows
from unidec.modules.gui_elements import peaklistsort
from unidec.modules.gui_elements.file_drop import BatchSpectrumFileDropTarget
from unidec.modules.gui_elements.mainwindow_base import MainwindowBase
from unidec.modules.gui_elements.HTCD_ListCtrls import ListCtrlPanel

__author__ = 'Michael.Marty'


# noinspection PyAttributeOutsideInit,PyUnusedLocal,PyUnusedLocal
class CDMainwindow(MainwindowBase):
    """
    Main UniDec GUI Window.
    """

    chrom_mode = False
    controls_class = CD_controls.main_controls
    menu_class = CDMenu.CDMenu

    def __init__(self, parent, title, config, iconfile=None, tabbed=None):
        """
        initialize window and feed in links to presenter and config.

        :param parent: GUniDec Presenter -> self.pres
        :param title: Window title (string)
        :param config: UniDecConfig object ->self.config
        :param iconfile: Path to the window icon. Default is None, which uses config.iconfile or logo.ico.
        :param tabbed: 1 to put the plots in tabs, 0 to show them together. Default is None, which decides from the display width.
        :return: None
        """
        MainwindowBase.__init__(self, parent, title, config, iconfile, tabbed)

        self._setup_spectrum_layout(tabbed, tabbed_below=1400)

        self.imflag = self.config.imflag

        self.twave = self.config.twaveflag > 0

        self.menu = self.menu_class(self, self.config, self.pres, self.tabbed)
        self.SetMenuBar(self.menu.menuBar)

        self.setup_main_panel()

        keys = [["O", self.pres.on_open, self.menu.menuOpen],
                ["I", self.pres.on_integrate, self.menu.menuintegrate],
                ["E", self.pres.on_auto, self.controls.autobutton],
                ["R", self.pres.on_unidec_button, self.controls.udbutton],
                ["D", self.pres.on_dataprep_button, self.controls.dataprepbutton],
                ["P", self.pres.on_pick_peaks, self.controls.ppbutton],
                ["K", self.pres.on_kendrick, self.menu.menukendrick],
                ["N", self.pres.on_replot, self.controls.replotbutton],
                ["F", self.pres.on_compare2, self.menu.menucompare2],  # ["Z", self.pres.on_charge_plot],
                # ["L", self.pres.on_load_everything, self.menu.menuLoadEverything],
                # ["S", self.pres.on_save_state, self.menu.menuSaveState],
                ["B", self.pres.on_batch, self.menu.menuBatch],
                ["Q", self.on_exit, self.menu.menuExit],
                ["T", self.pres.on_mass_tools, self.menu.menuMassFile],
                ["M", self.pres.on_match, self.menu.menumatch],
                ["W", self.pres.on_auto_peak_width, self.menu.menuAutoWidth],
                ["Z", self.pres.on_undo, self.menu.menuundo],
                ["H", self.pres.on_gen_html_report, self.menu.menuSaveFigureHTML],
                ["Y", self.pres.on_redo, self.menu.menuredo],
                ]

        keys = keys + self.menu.menukeys
        self.setup_shortcuts(keys)
        self.launch()
        pass

    # noinspection PyPep8,PyPep8
    def setup_main_panel(self):
        """
        Lays Out Main Panel. Binds some functions to presenter.
        :return: None
        """
        splitterwindow, splitterwindow2, panelp, panel = self._create_splitters(-270 - self.config.imflag * 20)
        self.splitterwindow = splitterwindow
        self._set_splitter_sash_behavior(splitterwindow, splitterwindow2)
        file_drop_target = MyFileDropTarget(self)
        splitterwindow.SetDropTarget(file_drop_target)
        self.plotpanel = self._create_plot_panel(self.splitterwindow)
        self.splitterwindow.SplitVertically(self.plotpanel, splitterwindow2, sashPosition=-550)

        # ...........................
        #
        #   Sizer for Peaks
        #
        # ...........................

        sizerpeaks = wx.BoxSizer(wx.VERTICAL)
        if self.chrom_mode:
            self.peakpanel = peaklistsort.PeakListCtrlPanel(panelp, size=(300, 500))
        else:
            self.peakpanel = peaklistsort.PeakListCtrlPanel(panelp)
        self.bind_peakpanel()
        sizerpeaks.Add(self.peakpanel, 0, wx.EXPAND)

        if self.chrom_mode:
            self.chrompanel = ListCtrlPanel(panelp, self.pres, size=(300, 300))
            sizerpeaks.Add(self.chrompanel, 0, wx.EXPAND)

        panelp.SetSizer(sizerpeaks)
        sizerpeaks.Fit(self)

        # ..........................
        #
        # Setup Control Panel
        #
        # .............................
        self.controls = self.controls_class(self, self.config, self.pres, panel, self.icon_path)
        self._layout_controls(panel)

        if self.system == "Linux" and self.tabbed != 1:
            self.plotpanel.GetSizer().Fit(splitterwindow)

        self._layout_splitter(splitterwindow)
        self.Layout()

        self._setup_status_bar((-1, -12, -4, -2, -5, -3, -3))
        self._configure_plot_panel()

    def _create_plot_panel(self, parent):
        swoop = self.chrom_mode

        # Tabbed view of plots
        if self.tabbed == 1:
            figsize = self.config.figsize
            plotwindow = wx.Notebook(parent)
            tab1 = wx.Panel(plotwindow)
            tab2 = wx.Panel(plotwindow)
            tab3 = wx.Panel(plotwindow)
            tab4 = wx.Panel(plotwindow)
            tab5 = wx.Panel(plotwindow)
            tab6 = wx.Panel(plotwindow)

            self.plot1 = PlottingWindow.Plot2d(tab1, smash=1, figsize=figsize, swoop=swoop)
            self.plot2 = PlottingWindow.Plot1d(tab2, integrate=0, smash=2, figsize=figsize)
            self.plot3 = PlottingWindow.Plot1d(tab3, figsize=figsize)
            self.plot4 = PlottingWindow.Plot1d(tab4, figsize=figsize)
            self.plot5 = PlottingWindow.Plot2d(tab5, smash=2, figsize=figsize)
            self.plot6 = PlottingWindow.Plot1d(tab6, figsize=figsize)

            miscwindows.setup_tab_box(tab1, self.plot1)
            miscwindows.setup_tab_box(tab2, self.plot2)
            miscwindows.setup_tab_box(tab3, self.plot3)
            miscwindows.setup_tab_box(tab4, self.plot4)
            miscwindows.setup_tab_box(tab5, self.plot5)
            miscwindows.setup_tab_box(tab6, self.plot6)

            if self.chrom_mode:
                tabtic = wx.Panel(plotwindow)
                self.plottic = PlottingWindow.Plot1d(tabtic, figsize=figsize)
                miscwindows.setup_tab_box(tabtic, self.plottic)
                plotwindow.AddPage(tabtic, "Chromatogram")

                decontictab = wx.Panel(plotwindow)
                self.plotdecontic = PlottingWindow.Plot1d(decontictab, figsize=figsize)
                miscwindows.setup_tab_box(decontictab, self.plotdecontic)
                plotwindow.AddPage(decontictab, "Deconvolved Chromatogram")

            plotwindow.AddPage(tab1, "CD-MS Data")
            plotwindow.AddPage(tab3, "Charge Distribution")
            plotwindow.AddPage(tab2, "Mass Distribution")
            plotwindow.AddPage(tab4, "m/z Distribution and Peaks")
            plotwindow.AddPage(tab5, "Mass vs. Charge")
            plotwindow.AddPage(tab6, "Bar Chart")

            if self.chrom_mode:
                tab7 = wx.Panel(plotwindow)
                tab8 = wx.Panel(plotwindow)
                tab9 = wx.Panel(plotwindow)
                tab10 = wx.Panel(plotwindow)
                self.plot7 = PlottingWindow.Plot2d(tab7, figsize=figsize)
                self.plot8 = PlottingWindow.Plot2d(tab8, figsize=figsize)
                self.plot9 = plot3d.CubePlot(tab9, figsize=figsize)
                self.plot10 = plot3d.CubePlot(tab10, figsize=figsize)
                miscwindows.setup_tab_box(tab7, self.plot7)
                miscwindows.setup_tab_box(tab8, self.plot8)
                miscwindows.setup_tab_box(tab9, self.plot9)
                miscwindows.setup_tab_box(tab10, self.plot10)
                plotwindow.AddPage(tab7, "2D Plot Raw")
                plotwindow.AddPage(tab8, "2D Plot HT")
                plotwindow.AddPage(tab9, "3D Plot Raw")
                plotwindow.AddPage(tab10, "3D Plot HT")

        # Scrolled panel view of plots
        else:
            # TODO: Line up plots on left hand side so that they share an m/z axis
            plotwindow = scrolled.ScrolledPanel(parent)
            sizerplot = wx.GridBagSizer()
            figsize = self.config.figsize
            self.plot1 = PlottingWindow.Plot2d(plotwindow, smash=1, figsize=figsize, swoop=swoop)
            self.plot2 = PlottingWindow.Plot1d(plotwindow, integrate=0, smash=2, figsize=figsize)
            self.plot3 = PlottingWindow.Plot1d(plotwindow, figsize=figsize)
            self.plot4 = PlottingWindow.Plot1d(plotwindow, figsize=figsize)
            self.plot5 = PlottingWindow.Plot2d(plotwindow, smash=2, figsize=figsize)
            self.plot6 = PlottingWindow.Plot1d(plotwindow, figsize=figsize)

            i = 0
            if self.chrom_mode:
                self.plottic = PlottingWindow.Plot1d(plotwindow, figsize=figsize)
                sizerplot.Add(self.plottic, (0, 0), span=(1, 1), flag=wx.EXPAND)

                self.plotdecontic = PlottingWindow.Plot1d(plotwindow, figsize=figsize)
                sizerplot.Add(self.plotdecontic, (0, 1), span=(1, 1), flag=wx.EXPAND)
                i += 1

            sizerplot.Add(self.plot1, (i, 0), span=(1, 1), flag=wx.EXPAND)
            sizerplot.Add(self.plot2, (i, 1), span=(1, 1), flag=wx.EXPAND)
            sizerplot.Add(self.plot3, (i + 1, 0), span=(1, 1), flag=wx.EXPAND)
            sizerplot.Add(self.plot4, (i + 1, 1), span=(1, 1), flag=wx.EXPAND)
            sizerplot.Add(self.plot5, (i + 2, 0), span=(1, 1), flag=wx.EXPAND)
            sizerplot.Add(self.plot6, (i + 2, 1), span=(1, 1), flag=wx.EXPAND)

            if self.chrom_mode:
                self.plot7 = PlottingWindow.Plot2d(plotwindow, figsize=figsize)
                self.plot8 = PlottingWindow.Plot2d(plotwindow, figsize=figsize)
                self.plot9 = plot3d.CubePlot(plotwindow, figsize=figsize)
                self.plot10 = plot3d.CubePlot(plotwindow, figsize=figsize)
                sizerplot.Add(self.plot7, (i + 3, 0), span=(1, 1), flag=wx.EXPAND)
                sizerplot.Add(self.plot8, (i + 3, 1), span=(1, 1), flag=wx.EXPAND)
                sizerplot.Add(self.plot9, (i + 4, 0), span=(1, 1), flag=wx.EXPAND)
                sizerplot.Add(self.plot10, (i + 4, 1), span=(1, 1), flag=wx.EXPAND)

            self._layout_scrolling_plots(plotwindow, sizerplot)

        self.plot1.smash_callback = self.pres.on_smash

        if self.chrom_mode:
            self.plot5.Bind(self.plot5.EVT_MZLIMITS, self.pres.on_select_massz_range)
            self.plot1.Bind(self.plot1.EVT_MZLIMITS, self.pres.on_select_mzz_region)
            self.plot2.Bind(self.plot2.EVT_MZLIMITS, self.pres.on_select_mass_range)
            self.plot1.Bind(self.plot1.EVT_SWOOP_DRAG, self.pres.on_select_swoop)
        else:
            self.plot1.mzlimits_callback = self.pres.on_get_mzlimits

        self.plots = [self.plot1, self.plot2, self.plot5, self.plot4, self.plot3, self.plot6]
        self.plotnames = ["Figure1", "Figure2", "Figure5", "Figure4", "Figure3", "Figure6"]

        if self.chrom_mode:
            self.plots = [self.plottic, self.plotdecontic] + self.plots + [self.plot7, self.plot8, self.plot9,
                                                                           self.plot10]
            self.plotnames = ["Chromatogram", "Decon Chromatogram"] + self.plotnames + ["Figure7", "Figure8", "Figure9",
                                                                                        "Figure10"]
            self.plottic.Bind(self.plottic.EVT_SCANS_SELECTED, self.pres.on_select_time_range)
            self.plotdecontic.Bind(self.plotdecontic.EVT_SCANS_SELECTED, self.pres.on_select_time_range_decon)

        self.bind_plot_cursor()

        return plotwindow


class MyFileDropTarget(BatchSpectrumFileDropTarget):
    def _drop_raw_batch(self, filenames):
        print("Error: Is Directory")
