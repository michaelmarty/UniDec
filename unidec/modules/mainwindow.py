"""Main window layout for UniDec."""

import wx
import wx.lib.scrolledpanel as scrolled

from unidec.modules.gui_elements import ud_controls
from unidec.modules.gui_elements import ud_menu
from unidec.modules.plotting import PlottingWindow
from unidec.modules import miscwindows
from unidec.modules.gui_elements import peaklistsort
from unidec.modules.gui_elements.file_drop import BatchSpectrumFileDropTarget
from unidec.modules.gui_elements.mainwindow_base import MainwindowBase

__author__ = 'Michael.Marty'




# noinspection PyAttributeOutsideInit,PyUnusedLocal,PyUnusedLocal
class Mainwindow(MainwindowBase):
    """
    Main UniDec GUI Window.
    """

    mode_imflag = 0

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
        config.imflag = self.mode_imflag
        MainwindowBase.__init__(self, parent, title, config, iconfile, tabbed)

        defaultwidth = self._setup_spectrum_layout(tabbed, tabbed_below=1000)
        if tabbed is None:
            self.defaultwidth = defaultwidth
            self.defaultheight = self.displaysize[1] - 100

        self.imflag = self.config.imflag

        self.twave = self.config.twaveflag > 0

        self.menu = ud_menu.main_menu(self, self.config, self.pres, self.tabbed)
        self.SetMenuBar(self.menu.menuBar)

        self.setup_main_panel()

        keys = [["O", self.pres.on_open, self.menu.menuOpen],
                ["G", self.pres.on_paste_spectrum, self.menu.menupastespectrum],
                ["I", self.pres.on_integrate, self.menu.menuintegrate],
                ["E", self.pres.on_auto, self.controls.autobutton],
                ["R", self.pres.on_unidec_button, self.controls.udbutton],
                ["D", self.pres.on_dataprep_button, self.controls.dataprepbutton],
                ["P", self.pres.on_pick_peaks, self.controls.ppbutton],
                ["K", self.pres.on_kendrick, self.menu.menukendrick],
                #["C", self.pres.on_plot_composite, self.controls.compositebutton],
                ["N", self.pres.on_replot, self.controls.replotbutton],
                ["H", self.pres.on_gen_html_report, self.menu.menuSaveFigureHTML],
                #["F", self.pres.on_plot_offsets, self.menu.menuoffset],  # ["Z", self.pres.on_charge_plot],
                ["L", self.pres.on_load_everything, self.menu.menuLoadEverything],
                ["S", self.pres.on_save_state, self.menu.menuSaveState],
                ["B", self.pres.on_batch, self.menu.menuBatch],
                ["Q", self.on_exit, self.menu.menuExit],
                ["T", self.pres.on_mass_tools, self.menu.menuMassFile],
                ["M", self.pres.on_match, self.menu.menumatch],
                ["W", self.pres.on_auto_peak_width, self.menu.menuAutoWidth],
                ["Z", self.pres.on_undo, self.menu.menuundo],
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
        self._setup_status_bar()
        self.splitterwindow, self.splitterwindow2, panelp, panel = self._create_splitters(
            -270 - self.config.imflag * 20)

        file_drop_target = MyFileDropTarget(self)
        self.splitterwindow.SetDropTarget(file_drop_target)
        self.plotpanel = self._create_plot_panel(self.splitterwindow)
        self.splitterwindow.SplitVertically(self.plotpanel, self.splitterwindow2, sashPosition=-550)

        # ...........................
        #
        #   Sizer for Peaks
        #
        # ...........................
        sizerpeaks = wx.BoxSizer(wx.VERTICAL)
        self.peakpanel = peaklistsort.PeakListCtrlPanel(panelp)
        self.bind_peakpanel()
        sizerpeaks.Add(self.peakpanel, 1, wx.EXPAND)
        panelp.SetSizer(sizerpeaks)
        sizerpeaks.Fit(self)

        # ..........................
        #
        # Setup Control Panel
        #
        # .............................
        self.controls = ud_controls.main_controls(self, self.config, self.pres, panel, self.icon_path)
        self._layout_controls(panel)

        self._set_splitter_sash_behavior(self.splitterwindow, self.splitterwindow2)

        if self.system == "Linux" and self.tabbed != 1:
            self.plotpanel.GetSizer().Fit(self.splitterwindow)

        self._layout_splitter(self.splitterwindow)
        self.Layout()
        self._configure_plot_panel()

    def _create_plot_panel(self, parent):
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

            self.plot1 = PlottingWindow.Plot1d(tab1, smash=1, figsize=figsize)
            self.plot2 = PlottingWindow.Plot1d(tab2, integrate=1, figsize=figsize)
            self.plot3 = PlottingWindow.Plot2d(tab3, figsize=figsize)
            self.plot4 = PlottingWindow.Plot1d(tab4, figsize=figsize)
            self.plot5 = PlottingWindow.Plot2d(tab5, figsize=figsize)
            self.plot6 = PlottingWindow.Plot1d(tab6, figsize=figsize)

            miscwindows.setup_tab_box(tab1, self.plot1)
            miscwindows.setup_tab_box(tab2, self.plot2)
            miscwindows.setup_tab_box(tab3, self.plot3)
            miscwindows.setup_tab_box(tab4, self.plot4)
            miscwindows.setup_tab_box(tab5, self.plot5)
            miscwindows.setup_tab_box(tab6, self.plot6)

            mode_tabs = self.setup_mode_tabbed_plots(plotwindow, figsize)

            plotwindow.AddPage(tab1, "MS Data v. Fit")
            self.add_mode_tabs(plotwindow, "mz", mode_tabs)
            plotwindow.AddPage(tab3, "m/z Grid")
            plotwindow.AddPage(tab2, "Mass Distribution")
            self.add_mode_tabs(plotwindow, "ccs", mode_tabs)

            plotwindow.AddPage(tab4, "Individual Peaks")
            plotwindow.AddPage(tab5, "Mass vs. Charge")
            self.add_mode_tabs(plotwindow, "mass", mode_tabs)
            plotwindow.AddPage(tab6, "Bar Chart")
        # Scrolled panel view of plots
        else:
            # TODO: Line up plots on left hand side so that they share an m/z axis
            plotwindow = scrolled.ScrolledPanel(parent)
            sizerplot = wx.GridBagSizer()
            figsize = self.config.figsize
            self.plot1 = PlottingWindow.Plot1d(plotwindow, smash=1, figsize=figsize, parent=plotwindow)
            self.plot2 = PlottingWindow.Plot1d(plotwindow, integrate=1, figsize=figsize, parent=plotwindow)
            self.plot3 = PlottingWindow.Plot2d(plotwindow, figsize=figsize, parent=plotwindow)
            self.plot4 = PlottingWindow.Plot1d(plotwindow, figsize=figsize, parent=plotwindow)
            self.plot5 = PlottingWindow.Plot2d(plotwindow, figsize=figsize, parent=plotwindow)
            self.plot6 = PlottingWindow.Plot1d(plotwindow, figsize=figsize, parent=plotwindow)

            self.setup_mode_scrolled_plots(plotwindow, figsize)
            self.layout_scrolled_plots(sizerplot)

            self._layout_scrolling_plots(plotwindow, sizerplot)
        self.plots = [self.plot1, self.plot2, self.plot3, self.plot4, self.plot5, self.plot6]
        self.plotnames = ["Figure1", "Figure2", "Figure3", "Figure4", "Figure5", "Figure6"]
        self.extend_mode_plot_metadata()
        self.bind_plot_cursor()
        self.plot1.left_click_callback = self.pres.on_left_click
        self.plot1.smash_callback = self.pres.on_smash
        self.plot1.mzlimits_callback = self.pres.on_get_mzlimits
        self.plot2.integrate_callback = self.pres.on_integrate

        return plotwindow

    def setup_mode_tabbed_plots(self, plotwindow, figsize):
        """Construct mode plots parented by the notebook or its pages."""

    def add_mode_tabs(self, plotwindow, section, panels):
        """Insert mode pages at the ``mz``, ``ccs``, or ``mass`` layout slot."""

    def setup_mode_scrolled_plots(self, plotwindow, figsize):
        """Construct mode plots parented by the scrolling plot window."""

    def layout_scrolled_plots(self, sizer):
        """Place all shared and mode plots in the scrolling layout's sizer."""
        sizer.Add(self.plot1, (0, 0), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(self.plot2, (0, 1), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(self.plot3, (1, 0), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(self.plot4, (1, 1), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(self.plot5, (2, 0), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(self.plot6, (2, 1), span=(1, 1), flag=wx.EXPAND)

    def extend_mode_plot_metadata(self):
        """Append custom plot widgets and export names in matching order."""

    # def resize(self, e=None):
    #     # fullsize = self.splitterwindow.GetSize()
    #     # w2size = self.splitterwindow.GetWindow2().GetSize()
    #     # newwidth = fullsize[0] - w2size[0] -500
    #     # self.plotpanel.SetMinSize((-1, -1))
    #     # self.splitterwindow2.SetMinSize((w2size[0], -1))
    #     # self.Layout()
    #     # self.Refresh()
    #     pass





class MyFileDropTarget(BatchSpectrumFileDropTarget):
    pass
