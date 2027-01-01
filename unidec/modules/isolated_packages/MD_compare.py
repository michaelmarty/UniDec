"""Window for comparing the mass defects of two data sets."""

import numpy as np
import wx
from unidec.modules import unidecstructure
from unidec.modules.plotting import PlottingWindow, ColorPlot


class MassDefectCompareWindow(wx.Frame):
    def __init__(self, parent, datalist=None, filelist=None, config=None, ):
        """
        Open a window that compares the mass defects of two data sets.

        :param parent: Parent window
        :param datalist: Data sets to compare. Default is None, which loads them from filelist.
        :param filelist: Paths of the two files to load. Default is None, which uses config.defectcomparefiles.
        :param config: UniDecConfig object. Default is None, which creates a new one.
        :return: None
        """
        wx.Frame.__init__(self, parent, title="Mass Defect Comparison")  # ,size=(-1,-1))
        file1 = None
        file2 = None
        if datalist is None:
            if filelist is None and config is not None:
                filelist = config.defectcomparefiles
            if filelist is not None:
                file1, file2 = filelist[:2]
            self.get_data(file1, file2)
        else:
            self.datalist = datalist
        self.file1 = file1
        self.file2 = file2

        self.parent = parent

        if config is None:
            self.config = unidecstructure.UniDecConfig()
            self.config.initialize()
            self.config.discreteplot = 0
            self.config.cmap = u"jet"
            self.config.peakcmap = u"rainbow"
            self.config.separation = 0.025
        else:
            self.config = config

        self.config.publicationmode = 0
        self.pos = -1

        self.ylab = "Normalized Mass Defect"
        if self.config.defectparams is not None:
            p = self.config.defectparams
            self.nbins = p[0]
            self.transformmode = p[1]
            self.centermode = p[2]
            self.xtype = p[3]
        else:
            self.nbins = 50
            self.transformmode = 1
            self.centermode = 1
            self.xtype = 0
        self.factor = 1
        self.xlab = ""
        self.outfname = self.config.outfname
        if self.outfname != "":
            self.outfname += "_"
        self.total = False
        self.notchanged = False



        disabled_menu_code = '''
        # Make the menu
        filemenu = wx.Menu()
        if self.datalist.shape[0] > 1:
            extractwindow = filemenu.Append(wx.ID_ANY, "Extract Mass Defect Values",
                                            "Open Window to Extract Mass Defect Values")
            self.Bind(wx.EVT_MENU, self.on_extract_window, extractwindow)
            filemenu.AppendSeparator()

        menu_save_fig_png = filemenu.Append(wx.ID_ANY, "Save Figures as PNG",
                                            "Save all figures as PNG in central directory")
        menu_save_fig_pdf = filemenu.Append(wx.ID_ANY, "Save Figures as PDF",
                                            "Save all figures as PDF in central directory")

        self.Bind(wx.EVT_MENU, self.on_save_fig, menu_save_fig_png)
        self.Bind(wx.EVT_MENU, self.on_save_fig_pdf, menu_save_fig_pdf)

        self.plotmenu = wx.Menu()
        self.menuaddline = self.plotmenu.Append(wx.ID_ANY, "Add Horizontal Line",
                                                "Add Horizontal Line at Specific Y Value")

        self.menuaddmultiline = self.plotmenu.Append(wx.ID_ANY, "Add Multiple Lines",
                                                     "Add Multiple Horizontal Lines at Specific Y Values")

        self.menufit = self.plotmenu.Append(wx.ID_ANY, "Fit Peaks",
                                            "Fit total mass defect peaks")
        self.menupeaks = self.plotmenu.Append(wx.ID_ANY, "Label Peaks",
                                              "Label peaks")
        self.menulinreg = self.plotmenu.Append(wx.ID_ANY, "Linear Regression",
                                               "Linear Regression")
        self.menucom = self.plotmenu.Append(wx.ID_ANY, "Center of Mass", "Center of Mass")

        self.Bind(wx.EVT_MENU, self.on_add_line, self.menuaddline)
        self.Bind(wx.EVT_MENU, self.on_add_multilines, self.menuaddmultiline)
        self.Bind(wx.EVT_MENU, self.on_fit, self.menufit)
        self.Bind(wx.EVT_MENU, self.on_label_peaks, self.menupeaks)
        self.Bind(wx.EVT_MENU, self.on_linear_regression, self.menulinreg)
        self.Bind(wx.EVT_MENU, self.on_com, self.menucom)

        menu_bar = wx.MenuBar()
        menu_bar.Append(filemenu, "&File")
        menu_bar.Append(self.plotmenu, "Plot")
        self.SetMenuBar(menu_bar)'''

        # Setup the GUI
        panel = wx.Panel(self)

        self.plot1 = PlottingWindow.Plot2d(panel)
        self.plot2 = PlottingWindow.Plot2d(panel)
        self.plot3 = ColorPlot.ColorPlot2D(panel)
        # self.plot4 = PlottingWindow.Plot1d(panel)

        sizer = wx.BoxSizer(wx.VERTICAL)
        # plotsizer1 = wx.BoxSizer(wx.HORIZONTAL)
        plotsizer2 = wx.BoxSizer(wx.HORIZONTAL)

        # plotsizer1.Add(self.plot4, 0, wx.EXPAND)
        plotsizer2.Add(self.plot1, 2, wx.EXPAND)
        plotsizer2.Add(self.plot2, 2, wx.EXPAND)
        plotsizer2.Add(self.plot3, 2, wx.EXPAND)

        # sizer.Add(plotsizer1, 1, wx.EXPAND)
        sizer.Add(plotsizer2, 1, wx.EXPAND)

        controlsizer = wx.BoxSizer(wx.HORIZONTAL)

        self.ctlf1 = wx.TextCtrl(panel, value=str(self.file1 or ""), size=(1500, 25))
        self.f1button = wx.Button(panel, label="File 1: ")
        self.Bind(wx.EVT_BUTTON, self.on_f1button, self.f1button)
        controlsizer.Add(self.f1button, 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlf1, 0, wx.ALIGN_CENTER_VERTICAL)

        controlsizer1 = wx.BoxSizer(wx.HORIZONTAL)
        self.ctlf2 = wx.TextCtrl(panel, value=str(self.file2 or ""), size=(1500, 25))
        self.f2button = wx.Button(panel, label="File 2: ")
        self.Bind(wx.EVT_BUTTON, self.on_f2button, self.f2button)
        controlsizer1.Add(self.f2button, 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer1.Add(self.ctlf2, 0, wx.ALIGN_CENTER_VERTICAL)

        controlsizer2 = wx.BoxSizer(wx.HORIZONTAL)
        label = "Replot"
        ReplotButton = wx.Button(panel, label=label)
        controlsizer2.Add(ReplotButton, 0, wx.EXPAND)
        self.Bind(wx.EVT_BUTTON, self.on_replot, ReplotButton)

        '''
        self.radiobox = wx.RadioBox(panel, choices=["Integrate", "Interpolate"], label="Type of Transform")
        controlsizer.Add(self.radiobox, 0, wx.EXPAND)
        self.radiobox.SetSelection(self.transformmode)

        self.radiobox2 = wx.RadioBox(panel, choices=["-0.5:0.5", "0:1"], label="Range")
        controlsizer.Add(self.radiobox2, 0, wx.EXPAND)
        self.radiobox2.SetSelection(self.centermode)

        self.radiobox3 = wx.RadioBox(panel, choices=["Normalized", "Mass (Da)"], label="Mass Defect Units")
        controlsizer.Add(self.radiobox3, 0, wx.EXPAND)
        self.radiobox3.SetSelection(self.xtype)
        '''
        sizer.Add(controlsizer, 0, wx.EXPAND)
        sizer.Add(controlsizer1, 0, wx.EXPAND)
        sizer.Add(controlsizer2, 0, wx.EXPAND)


        panel.SetSizer(sizer)
        sizer.Fit(self)

        self.Bind(wx.EVT_CLOSE, self.on_close)

        self.makeplot(0)

        self.Centre()
        # self.MakeModal(True)
        self.Show(True)
        self.Raise()

    def get_data(self, file1, file2):
        self.datalist = []
        for index, path in enumerate((file1, file2), start=1):
            data = None
            if path:
                try:
                    data = np.loadtxt(path)
                except (OSError, ValueError) as error:
                    print(f"Error with File {index}:", path, error)
            self.datalist.append(data)

    def on_replot(self, e=0):
        self.file1 = self.ctlf1.GetValue()
        self.file2 = self.ctlf2.GetValue()
        self.get_data(self.file1, self.file2)
        self.makeplot(e)

    def on_f1button(self, e=0):
        newfile = self.file_dialog()
        if newfile is not None:
            self.ctlf1.SetValue(newfile)
            self.on_replot()

    def on_f2button(self, e=0):
        newfile = self.file_dialog()
        if newfile is not None:
            self.ctlf2.SetValue(newfile)
            self.on_replot()

    def file_dialog(self, e=0):
        dlg = wx.FileDialog(self, "Choose a data file", '', "", "*.*")
        try:
            if dlg.ShowModal() == wx.ID_OK:
                filename = dlg.GetPath()
                print("Opening: ", filename)
                return filename
        finally:
            dlg.Destroy()

    def makeplot(self, e):
        first, second = self.datalist
        for plot, data in zip((self.plot1, self.plot2), (first, second)):
            if data is None:
                plot.clear_plot()
            else:
                plot.contourplot(data, self.config, xlab=self.xlab, ylab=self.ylab, title="", normflag=1,
                                 test_kda=True)
        if first is not None and second is not None:
            self.plot3.make_compare_color_plot(first, second, xlab=self.xlab, ylab=self.ylab)
        else:
            self.plot3.clear_plot()

    def on_close(self, e):
        """
        Close the window. Will try to set self.config.molig as self.m0.
        :param e: Unused event
        :return: None
        """
        self.Destroy()
        # self.MakeModal(False)

# Main App Execution
if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description="Compare two mass defect grids.")
    parser.add_argument("files", nargs=2)
    args = parser.parse_args()
    app = wx.App(False)
    frame = MassDefectCompareWindow(None, filelist=args.files)
    app.MainLoop()
