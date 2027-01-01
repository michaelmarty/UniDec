"""FFT analysis window for a single spectrum."""

import os
import numpy as np
import wx
from unidec.modules import unidecstructure, fitting
from unidec.modules.plotting import PlottingWindow
from unidec.modules.fft_window_base import FFTWindowBase
from unidec.tools import win_fft_grid, nearest, peakdetect
# import matplotlib.cm as cm
import matplotlib as mpl

__author__ = 'Michael.Marty'


class FFTWindow(FFTWindowBase):
    def __init__(self, parent, data, config=None, directory=None):

        super().__init__(parent, title="FFT Analysis")

        # Setup initial values
        if directory is None:
            self.directory = os.getcwd()
        else:
            self.directory = directory

        if config is None:
            self.config = unidecstructure.UniDecConfig()
            self.config.initialize()
            self.config.discreteplot = 0
        else:
            self.config = config

        self.config.publicationmode = 0

        self.window_fwhm = 500
        self.binsize = 0.5
        self.wbin = 200
        self.diffrange = [700, 800]
        self.norm=True

        self.rawdata = data
        self.rawdata[:, 1] /= np.amax(self.rawdata[:, 1])
        self.xlims = [min(data[:, 0]), max(data[:, 0])]

        # Make the menu
        filemenu = wx.Menu()
        menu_save_fig_png = filemenu.Append(wx.ID_ANY, "Save Figures as PNG",
                                            "Save all figures as PNG in central directory")
        menu_save_fig_pdf = filemenu.Append(wx.ID_ANY, "Save Figures as PDF",
                                            "Save all figures as PDF in central directory")
        self.Bind(wx.EVT_MENU, self.on_save_fig, menu_save_fig_png)
        self.Bind(wx.EVT_MENU, self.on_save_fig_pdf, menu_save_fig_pdf)

        self.plotmenu = wx.Menu()
        self.menuaddline = self.plotmenu.Append(wx.ID_ANY, "Add Horizontal Line",
                                                "Add Horizontal Line at Specific Y Value")
        self.Bind(wx.EVT_MENU, self.on_add_line, self.menuaddline)

        self.menupeaks = self.plotmenu.Append(wx.ID_ANY, "Get Peaks",
                                              "Get Peaks from Spectrum")
        self.Bind(wx.EVT_MENU, self.on_get_peaks, self.menupeaks)

        menu_bar = wx.MenuBar()
        menu_bar.Append(filemenu, "&File")
        menu_bar.Append(self.plotmenu, "Plot")
        self.SetMenuBar(menu_bar)

        # Setup the GUI
        displaysize = wx.GetDisplaySize()
        panel = wx.Panel(self)
        sizer = wx.BoxSizer(wx.VERTICAL)
        plotpanel1 = wx.BoxSizer(wx.HORIZONTAL)
        plotpanel2 = wx.BoxSizer(wx.HORIZONTAL)
        if displaysize[0] < 1700:
            figsize = (4, 3)
        else:
            figsize = (5, 4)
        self.plot1 = PlottingWindow.Plot1d(panel, figsize=figsize)
        self.plot2 = PlottingWindow.Plot2d(panel, figsize=figsize)
        self.plot3 = PlottingWindow.Plot1d(panel, figsize=figsize)
        self.plot4 = PlottingWindow.Plot1d(panel, figsize=figsize)
        plotpanel1.Add(self.plot1, 1, flag=wx.EXPAND)
        plotpanel2.Add(self.plot2, 1, flag=wx.EXPAND)
        plotpanel1.Add(self.plot3, 1, flag=wx.EXPAND)
        plotpanel2.Add(self.plot4, 1, flag=wx.EXPAND)
        self.plot1._axes = [0.1, 0.1, 0.64, 0.8]

        controlsizer = wx.BoxSizer(wx.HORIZONTAL)
        controlsizer2 = wx.BoxSizer(wx.HORIZONTAL)

        self.ctlfwhm = wx.TextCtrl(panel, value=str(self.window_fwhm))
        self.ctlwbin = wx.TextCtrl(panel, value=str(self.wbin))
        self.ctlbinsize = wx.TextCtrl(panel, value=str(self.binsize))
        self.ctlnorm = wx.CheckBox(panel, label="Normalize FFT to Data")
        self.ctlnorm.SetValue(self.norm)
        controlsizer.Add(wx.StaticText(panel, label=" Window FWHM:"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlfwhm, 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(wx.StaticText(panel, label=" Window every:"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlwbin, 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(wx.StaticText(panel, label=" Linearization Bin Size:"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlbinsize, 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlnorm, 0, wx.ALIGN_CENTER_VERTICAL)


        self.ctlmin = wx.TextCtrl(panel, value=str(self.diffrange[0]))
        self.ctlmax = wx.TextCtrl(panel, value=str(self.diffrange[1]))
        controlsizer2.Add(wx.StaticText(panel, label=" Min Difference:"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer2.Add(self.ctlmin, 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer2.Add(wx.StaticText(panel, label=" Max Difference:"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer2.Add(self.ctlmax, 0, wx.ALIGN_CENTER_VERTICAL)

        label = "Replot"
        replotbutton = wx.Button(panel, label=label)
        controlsizer2.Add(replotbutton, 0, wx.EXPAND)
        self.Bind(wx.EVT_BUTTON, self.makeplot, replotbutton)
        comparebutton = wx.Button(panel, label="Compare")
        controlsizer2.Add(comparebutton, 0, wx.EXPAND)
        self.Bind(wx.EVT_BUTTON, self.on_compare_regions, comparebutton)
        self.compareclicks = 0
        self.comparetext = wx.StaticText(panel, label="Click to activate compare mode")
        controlsizer2.Add(self.comparetext, 0, wx.ALIGN_CENTER_VERTICAL)

        sizer.Add(plotpanel1, 0, wx.EXPAND)
        sizer.Add(plotpanel2, 0, wx.EXPAND)
        sizer.Add(controlsizer, 0, wx.EXPAND)
        sizer.Add(controlsizer2, 0, wx.EXPAND)

        panel.SetSizer(sizer)
        sizer.Fit(self)

        self.Bind(wx.EVT_CLOSE, self.on_close)
        self.makeplot()
        self.Centre()
        # self.MakeModal(True)
        self.Show(True)

    def on_close(self, e):
        """
        Close the window. Will try to set self.config.molig as self.m0.
        :param e: Unused event
        :return: None
        """
        try:
            self.config.molig = self.window_fwhm
        except AttributeError:
            pass
        self.Destroy()
        # self.MakeModal(False)

    def getfromgui(self):
        """
        Update parameters from GUI.
        :return: None
        """
        try:
            self.window_fwhm = float(self.ctlfwhm.GetValue())
            try:
                self.binsize = float(self.ctlbinsize.GetValue())
            except ValueError:
                self.binsize = 1
                self.ctlbinsize.SetValue(str(self.binsize))

            try:
                self.wbin = float(self.ctlwbin.GetValue())
            except ValueError:
                self.wbin = 500
                self.ctlwbin.SetValue(str(self.wbin))

            try:
                self.diffrange[0] = float(self.ctlmin.GetValue())
                self.diffrange[1] = float(self.ctlmax.GetValue())
            except ValueError:
                pass

            self.norm=self.ctlnorm.GetValue()
        except ValueError:
            print("Failed to get from gui")

    def makeplot(self, e=None):
        """
        Runs the kendrick analysis on a single of the mass distributions in self.datalist set by self.pos.
        Plots the results in 1D and 2D.
        :return: None
        """
        self.getfromgui()
        data2d = win_fft_grid(self.rawdata, self.binsize, self.wbin, self.window_fwhm, self.diffrange, norm=self.norm)
        self.config.cmap = u'jet'
        try:
            self.plot2.contourplot(data2d, self.config, xlab="m/z (Th)", ylab="Mass Difference", title="", normflag=1)
            self.plot2.subplot1.set_xlim(self.xlims)
        except Exception as e:
            self.plot2.clear_plot()
            print("Failed Plot2", e)
        try:
            self.plot1.plotrefreshtop(self.rawdata[:, 0], self.rawdata[:, 1], "", "m/z (Th)",
                                      "Intensity", "", self.config)
            self.plot1.subplot1.set_xlim(self.xlims)
        except Exception as e:
            self.plot1.clear_plot()
            print("Failed Plot1", e)
        try:
            rowdiff = np.unique(data2d[:, 1])
            rowsums = data2d[:, 2].reshape(-1, len(rowdiff)).sum(axis=0)
            maxsum = np.amax(rowsums)
            tmp = np.divide(rowsums, maxsum, out=np.zeros_like(rowsums), where=maxsum > 0)
            self.diffdat = np.transpose([rowdiff, tmp])
            self.plot3.plotrefreshtop(rowdiff, tmp, xlabel="Mass Difference", ylabel="Intensity")
        except Exception as e:
            self.diffdat = None
            self.plot3.clear_plot()
            print("Failed Plot3", e)

    def on_get_peaks(self, e=None, data=None):
        if data is None:
            data = getattr(self, "diffdat", None)
        if data is None or len(data) == 0:
            return
        print("Data range", np.amin(data[:,0]), "to", np.amax(data[:,0]))
        for p, _ in peakdetect(data, window=1000.):
            index = nearest(data[:, 0], p)
            idiff = max(2, int(3 / self.binsize))
            region = data[max(0, index - idiff):index + idiff + 1]
            print("Peak value:", p)
            if len(region) < 4:
                continue
            try:
                fit, _ = fitting.isolated_peak_fit(region[:, 0], region[:, 1], psfun=0)
            except (RuntimeError, ValueError) as error:
                print("Peak fit failed:", error)
                continue
            print("Peak Fit:", fit[1, 0], "+/-", fit[1, 1])

    def on_compare_regions(self, e=None):
        # First click
        if self.compareclicks == 0:
            self.plot2.zoom.comparemode = True
            self.compareclicks += 1
            self.comparetext.SetLabel("Drag box(es) and click again to compare")
        # Turn off if no boxes were drawn
        elif not self.plot2.zoom.comparexvals:
            self.compareclicks = 0
            self.plot2.zoom.comparexvals = []
            self.plot2.zoom.compareyvals = []
            self.comparetext.SetLabel("Compare Mode Deactivated")
            self.plot2.zoom.comparemode = False
        # Admonish user for not using it correctly
        elif len(self.plot2.zoom.comparexvals) % 2 != 0:
            self.comparetext.SetLabel("Please select 2 or more regions to compare")
            self.compareclicks = 1
            self.plot2.zoom.comparexvals = []
            self.plot2.zoom.compareyvals = []
        else:
            ret = self.createcompareplot()
            if ret == 1:
                self.comparetext.SetLabel("Plot Created")
            self.compareclicks = 0
            self.plot2.zoom.compareyvals = []
            self.plot2.zoom.comparexvals = []
            self.plot2.zoom.comparemode = False

    def createcompareplot(self):
        xvals = self.plot2.zoom.comparexvals
        yvals = self.plot2.zoom.compareyvals
        data2d = win_fft_grid(self.rawdata, self.binsize, self.wbin, self.window_fwhm, self.diffrange, norm=self.norm)
        mz = np.unique(data2d[:, 0])
        differences = np.unique(data2d[:, 1])
        intensities = data2d[:, 2].reshape(len(mz), len(differences))
        regions = []
        for i in range(0, len(xvals), 2):
            x0, x1 = sorted(nearest(mz, x) for x in xvals[i:i + 2])
            y0, y1 = sorted(nearest(differences, y) for y in yvals[i:i + 2])
            if x0 == x1 or y0 == y1:
                self.comparetext.SetLabel("Line or point drawn, please try again.")
                return 0
            regions.append((differences[y0:y1], intensities[x0:x1, y0:y1].sum(axis=0)))
        colors = mpl.colormaps["rainbow"].resampled(len(regions))
        maxsum = max(np.amax(values) for _, values in regions)
        for i, (spacing, values) in enumerate(regions):
            normalized = np.divide(values, maxsum, out=np.zeros_like(values), where=maxsum > 0)
            self.on_get_peaks(data=np.column_stack((spacing, normalized)))
            if i == 0:
                self.plot4.plotrefreshtop(spacing, normalized, color=colors(i),
                                          xlabel="Mass Difference", ylabel="Intensity", linestyle="solid")
            else:
                self.plot4.plotadd(spacing, normalized, colors(i), None)
        self.plot4.repaint()
        return 1


# Main App Execution
if __name__ == "__main__":
    datfile = "C:\\Python\\UniDec3\\TestSpectra\\60.dat"

    data2 = np.loadtxt(datfile)

    app = wx.App(False)
    frame = FFTWindow(None, data2)

    frame.on_get_peaks()
    app.MainLoop()
