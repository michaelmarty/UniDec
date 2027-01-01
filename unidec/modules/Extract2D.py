"""2D grid extraction window for masses made of two repeating units."""

import os
import numpy as np
import wx
import matplotlib as mpl

from unidec.modules import unidecstructure
from unidec.modules.plotting import PlottingWindow
from unidec.modules import miscwindows
from unidec import tools as ud
from unidec.modules.MassFitter import MassFitter
from unidec.modules.mass_grid_tools import (
    average_position, combination_masses, extract_mass_grids, get_kd, grid_to_triplets, scale_to_peak,
)

__author__ = 'Michael.Marty'

"""
Window for extracting intensity values from data to make 2D plots and 1D plots.
"""


class Extract2DPlot(wx.Frame):
    def __init__(self, parent, data_list, config=None, yvals=None, directory=None, header=None, params=None):
        """
        Create wx.Frame and initialzie components
        :param parent: Parent window or panel passed to wx.Frame
        :param data_list: Input data for extraction in a list of arrays (N x 2)
        :param config: UniDecConfig object. If None, will use defaults.
        :param yvals: Position values for corresponding data_list elements.
        For plots, these become the titles. For the Weighted-Average-of-Position (WAP) these are the position values.
        :param directory: Directory for saving files. Default is current working directory.
        :param header: Header for files that are written. Default is "Extract"
        :param params: List of 9 values that define the parameters for extraction.

        0=mass 0
        1=mass 1
        2=mass 2
        3=minimum oligomeric state of mass 1
        4=maximum oligomeric state of mass 1
        5=minimum oligomeric state of mass 2
        6=maximum oligomeric state of mass 2
        7=Error window for finding intensity value
        8=Extract Method

        masses = m0 + m1 * range(min m1, max m1 +1) + m2 * range(min m2, max m2 +1)

        :return: None
        """
        wx.Frame.__init__(self, parent, title="2D Grid Extraction", size=(-1, -1))
        # Make Menu
        self.filemenu = wx.Menu()
        self.menuRunAll = self.filemenu.Append(wx.ID_ANY, "Run Next On All",
                                                   "Run Next on All")
        self.menuSaveFigPNG = self.filemenu.Append(wx.ID_ANY, "Save Figures as PNG",
                                                   "Save all figures as PNG in central directory")
        self.menuSaveFigPDF = self.filemenu.Append(wx.ID_ANY, "Save Figures as PDF",
                                                   "Save all figures as PDF in central directory")
        self.Bind(wx.EVT_MENU, self.on_all_next, self.menuRunAll)
        self.Bind(wx.EVT_MENU, self.on_save_fig, self.menuSaveFigPNG)
        self.Bind(wx.EVT_MENU, self.on_save_figPDF, self.menuSaveFigPDF)

        self.plotmenu = wx.Menu()
        self.menufit = self.plotmenu.Append(wx.ID_ANY, "Fit Gaussians",
                                            "Fit total distribution to a series of Gaussians")
        self.menufit2 = self.plotmenu.Append(wx.ID_ANY, "Fit Poisson",
                                             "Fit total distribution to a Poisson Distribution")
        self.menufit3 = self.plotmenu.Append(wx.ID_ANY, "Fit Binomial",
                                             "Fit total distribution to a Binomial Distribution")
        self.menufit4 = self.plotmenu.Append(wx.ID_ANY, "Fit Multiple Poissons",
                                             "Fit total distribution to multiple Poisson distributions")
        self.Bind(wx.EVT_MENU, self.on_fit, self.menufit)
        self.Bind(wx.EVT_MENU, self.on_fit2, self.menufit2)
        self.Bind(wx.EVT_MENU, self.on_fit3, self.menufit3)
        self.Bind(wx.EVT_MENU, self.on_fit4, self.menufit4)

        self.menuBar = wx.MenuBar()
        self.menuBar.Append(self.filemenu, "&File")
        self.menuBar.Append(self.plotmenu, "Plot")
        self.SetMenuBar(self.menuBar)
        # Initialize Parameters
        if config is None:
            # Default UniDecConfig object
            self.config = unidecstructure.UniDecConfig()
            self.config.initialize()
        else:
            self.config = config
            if directory is None:
                directory = self.config.udir

        if directory is None:
            self.directory = os.getcwd()
        else:
            self.directory = directory

        if header is None:
            self.header = "Extract"
        else:
            self.header = header

        if params is None:
            self.params = [98601, 1400, 352, 0, 7, 0, 1, 100, 1]
        else:
            self.params = list(params)

        self.extractchoices = {0: "Height", 1: "Local Max", 2: "Area", 3: "Center of Mass", 4: "Local Max Position",
                               5: "Estimated Area", 6: "Area 10% Threshold"}

        self.extractdict = {0:0, 1:1, 2:2, 3:3, 4:4, 5:11, 6:12}

        self.datalist = data_list
        self.dlen = len(data_list)
        self.pos = -1
        self.yvals = np.arange(self.dlen) if ud.isempty(yvals) else np.asarray(yvals, dtype=float)
        self.storediscrete = self.config.discreteplot
        self.normflag = 1

        # Setup GUI
        panel = wx.Panel(self)
        sizer = wx.BoxSizer(wx.VERTICAL)
        self.plot1 = PlottingWindow.Plot1d(panel)
        self.plot2 = PlottingWindow.Plot2d(panel)
        self.plot3 = PlottingWindow.Plot1d(panel)
        self.plot4 = PlottingWindow.Plot1d(panel)
        sizer2 = wx.BoxSizer(wx.HORIZONTAL)
        sizer2.Add(self.plot1, 1, wx.EXPAND)
        sizer2.Add(self.plot3, 1, wx.EXPAND)
        sizer.Add(sizer2, 1, wx.EXPAND)
        sizer2 = wx.BoxSizer(wx.HORIZONTAL)
        sizer2.Add(self.plot2, 1, wx.EXPAND)
        sizer2.Add(self.plot4, 1, wx.EXPAND)
        sizer.Add(sizer2, 1, wx.EXPAND)

        controlsizer = wx.BoxSizer(wx.HORIZONTAL)
        controlsizer1 = wx.BoxSizer(wx.HORIZONTAL)

        self.ctlm0 = wx.TextCtrl(panel, value=str(self.params[0]))
        self.ctlm1 = wx.TextCtrl(panel, value=str(self.params[1]))
        self.ctlm2 = wx.TextCtrl(panel, value=str(self.params[2]))
        self.ctlm1min = wx.TextCtrl(panel, value=str(self.params[3]))
        self.ctlm1max = wx.TextCtrl(panel, value=str(self.params[4]))
        self.ctlm2min = wx.TextCtrl(panel, value=str(self.params[5]))
        self.ctlm2max = wx.TextCtrl(panel, value=str(self.params[6]))
        self.ctlwindow = wx.TextCtrl(panel, value=str(self.params[7]))
        self.ctlextract = wx.ComboBox(panel, value=self.extractchoices[self.params[8]], choices=list(self.extractchoices.values()), style=wx.CB_READONLY)

        controlsizer.Add(wx.StaticText(panel, label="Mass 0"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlm0, 0, wx.EXPAND)
        controlsizer.Add(wx.StaticText(panel, label="Mass 1"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlm1, 0, wx.EXPAND)
        controlsizer.Add(wx.StaticText(panel, label="Mass 2"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlm2, 0, wx.EXPAND)
        controlsizer.Add(wx.StaticText(panel, label="Mass Window"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlwindow, 0, wx.EXPAND)
        controlsizer.Add(wx.StaticText(panel, label=" How to extract: "), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer.Add(self.ctlextract, 0, wx.EXPAND)

        if self.dlen > 1:
            self.ctlnorm = wx.CheckBox(panel, label="Normalize")
            controlsizer.Add(self.ctlnorm, 0, wx.EXPAND)
        controlsizer1.Add(wx.StaticText(panel, label="Mass 1 Min #"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer1.Add(self.ctlm1min, 0, wx.EXPAND)
        controlsizer1.Add(wx.StaticText(panel, label="Mass 1 Max #"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer1.Add(self.ctlm1max, 0, wx.EXPAND)
        controlsizer1.Add(wx.StaticText(panel, label="Mass 2 Min #"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer1.Add(self.ctlm2min, 0, wx.EXPAND)
        controlsizer1.Add(wx.StaticText(panel, label="Mass 2 Max #"), 0, wx.ALIGN_CENTER_VERTICAL)
        controlsizer1.Add(self.ctlm2max, 0, wx.EXPAND)

        controlsizer2 = wx.BoxSizer(wx.HORIZONTAL)

        backbutton = wx.Button(panel, label="Back")
        nextbutton = wx.Button(panel, label="Next")
        if self.dlen > 1:
            totalbutton = wx.Button(panel, label="Total")
        else:
            totalbutton = wx.Button(panel, label="Replot")
        # wapbutton = wx.Button(panel, label="WAP")
        if self.dlen > 1:
            controlsizer2.Add(backbutton, 0, wx.EXPAND)
            controlsizer2.Add(nextbutton, 0, wx.EXPAND)
        controlsizer2.Add(totalbutton, 0, wx.EXPAND)
        # if self.dlen > 1:
        # controlsizer2.Add(wapbutton, 0, wx.EXPAND)

        self.Bind(wx.EVT_BUTTON, self.on_back, backbutton)
        self.Bind(wx.EVT_BUTTON, self.on_next, nextbutton)
        self.Bind(wx.EVT_BUTTON, self.on_total, totalbutton)
        # self.Bind(wx.EVT_BUTTON, self.on_wap, wapbutton)

        sizer.Add(controlsizer, 0, wx.EXPAND)
        sizer.Add(controlsizer1, 0, wx.EXPAND)
        sizer.Add(controlsizer2, 0, wx.EXPAND)

        self.Bind(wx.EVT_CLOSE, self.on_close)

        panel.SetSizer(sizer)
        sizer.Fit(self)
        self.on_total()
        self.Centre()
        self.Show(True)

    def getfromgui(self):
        """
        Extract parameters from GUI to self.params

        :return: True if all of the values are valid, False if not
        """
        try:
            masses = [float(control.GetValue()) for control in (self.ctlm0, self.ctlm1, self.ctlm2)]
            bounds = [int(control.GetValue()) for control in
                      (self.ctlm1min, self.ctlm1max, self.ctlm2min, self.ctlm2max)]
        except ValueError:
            print("Failed to get from gui")
            return False
        if bounds[0] > bounds[1] or bounds[2] > bounds[3]:
            print("Minimum oligomer count must be no greater than the maximum")
            return False
        try:
            window = float(self.ctlwindow.GetValue())
        except ValueError:
            window = 0
        self.params[:] = [*masses, *bounds, window, self.ctlextract.GetSelection()]
        self.normflag = int(self.ctlnorm.GetValue()) if self.dlen > 1 else 1
        return True

    def output_directory(self):
        if isinstance(self.directory, (str, os.PathLike)):
            return self.directory
        return self.directory[self.pos]

    def makegrid(self):
        """
        Make grid of mass values for potential combinations of m1 and m2 + m0.
        :return: None
        """
        self.m1range = np.arange(self.params[3], self.params[4] + 1)
        self.m2range = np.arange(self.params[5], self.params[6] + 1)
        self.m1grid, self.m2grid, self.massgrid = combination_masses(
            self.params[0], self.params[1], self.params[2], self.m1range, self.m2range)

    def extractall(self):
        """
        Extract intensity values from self.datalist for mass values in self.massgrid.
        :return: None
        """
        # TODO: Optimize function. It currently preforms the extraction on all every time but doesn't need to...
        method = self.extractdict[self.params[8]]
        self.igrid = extract_mass_grids(self.datalist, self.massgrid, method, self.params[7])
        self.makedataplot()

    def makedataplot(self):
        i = self.pos
        data = self.datalist[i]
        intensity = scale_to_peak(data[:, 1])
        self.plot3.plotrefreshtop(data[:, 0], intensity, "Data", "Mass", "Intensity", "", self.config, test_kda=True)
        window = self.params[7]
        # max = np.amax(data[:, 1])
        for n, m in enumerate(self.massgrid.ravel()):
            low = (m - window) / self.plot3.kdnorm
            maximum = np.ravel(self.igrid[i])[n]
            w = window * 2 / self.plot3.kdnorm
            self.plot3.add_rect(low, 0, w, maximum, alpha=0.35, nopaint=True)
        self.plot3.repaint()
        self.makebarchart()

    def makebarchart(self):
        i = self.pos
        if len(self.m2range) < 2:
            self.plot4.clear_plot()
            return
        mutant = scale_to_peak(self.igrid[i][:, 0])
        wt = scale_to_peak(self.igrid[i][:, 1])
        lval = len(mutant)-1
        units="kJ/mol"
        x = []
        y = []
        col = []
        lab = []
        for n in range(lval):
            if min(mutant[n:n + 2].min(), wt[n:n + 2].min()) > 0:
                print(n, " =", get_kd(mutant, wt, n, 1, units=units), units)
            x.append(2*n)
            y.append(mutant[n])
            lab.append(str(n))
            col.append("b")
            x.append(2*n+1)
            y.append(wt[n])
            lab.append(" ")
            col.append("g")
        self.plot4.barplottop(x, y, lab, col, "Number of Bound Lipids", "Intensity", repaint=True)

    def makeplot(self):
        """
        Make the 2D and 1D plots for element self.pos in data_list.
        :return: None
        """
        i = self.pos
        dat = grid_to_triplets(self.m1grid, self.m2grid, self.igrid[i])
        self.config.discreteplot = 1
        # self.config.cmap="jet"
        title = str(self.yvals[i])
        d = self.output_directory()

        try:
            self.plot2.contourplot(dat, self.config, xlab="mass 1", ylab="mass 2", title=title, normflag=self.normflag,
                                   normrange=[0, 1])
            outfile = os.path.join(d, self.header + "_grid_2D_Extract"+ str(self.params[8])+".txt")
            np.savetxt(outfile, dat)
            print("Saved to:", outfile)
        except Exception as e:
            self.plot2.clear_plot()
            print("Failed Plot2a", e)

        try:
            self.plot1.plotrefreshtop(np.unique(self.m1grid), np.sum(self.igrid[i], axis=1), title, "mass 1",
                                      "Total Intensity", "", self.config, test_kda=False, nopaint=False)
            self.data1d = np.transpose([np.unique(self.m1grid), np.sum(self.igrid[i], axis=1)])
        except Exception as e:
            self.plot1.clear_plot()
            print("Failed Plot1a", e)

    def makeplottotal(self):
        """
        Make the 2D and 1D plots for the sum of all arrays in data_list. Write outputs to _grid_2D_Extract.txt and
        _total_2D_Extract.txt.
        """
        grid = np.sum(self.igrid, axis=0)
        dat = grid_to_triplets(self.m1grid, self.m2grid, grid)
        self.config.discreteplot = 1
        # self.config.cmap="jet"
        newdir = self.output_directory()


        try:
            self.plot2.contourplot(dat, self.config, xlab="mass 1", ylab="mass 2", title="Total Extraction", normflag=0,
                                   normrange=[np.amin(grid), np.amax(grid)])
            outfile = os.path.join(newdir, self.header + "_grid_2D_Extract.txt")
            np.savetxt(outfile, dat)
        except Exception as e:
            self.plot2.clear_plot()
            print("Failed Plot2", e)

        try:
            self.plot1.plotrefreshtop(np.unique(self.m1grid), scale_to_peak(np.sum(grid, axis=1)),
                                      "Total Projection", "mass 1",
                                      "Total Intensity", "", self.config, test_kda=False, nopaint=False)
            outputdata = np.transpose([np.unique(self.m1grid), np.sum(grid, axis=1)])
            self.data1d = outputdata

            for d in range(len(self.m2range)):
                data = scale_to_peak(grid[:, d])
                color = mpl.colormaps["viridis"](d / len(self.m2range))
                self.plot1.plotadd(np.unique(self.m1grid), data, colval=color)
            self.plot1.repaint()

            outfile = os.path.join(newdir, self.header + "_total_2D_Extract.txt")
            print(outfile)
            np.savetxt(outfile, outputdata)
        except Exception as e:
            self.plot1.clear_plot()
            print("Failed Plot1", e)

    def makeplotwap(self):
        """
        Calculates the weighted average of position (WAP) for each element in the intensity grid.
        Writes 1D output to _WAP_2D_Extract.txt.
        :return: None
        """
        grid = average_position(self.igrid, self.yvals)
        dat = grid_to_triplets(self.m1grid, self.m2grid, grid)
        try:
            self.plot2.contourplot(dat, self.config, xlab="mass 1", ylab="mass 2", title="Weighted Average of Position",
                                   normflag=0, normrange=[np.amin(grid), np.amax(grid)])
        except Exception as e:
            self.plot2.clear_plot()
            print("Failed Plot2", e)
        try:
            self.plot1.plotrefreshtop(np.unique(self.m1grid), np.average(grid, axis=1), "Average Projection", "mass 1",
                                      "Average Position", "", self.config, test_kda=False, nopaint=False)
            outputdata = np.transpose([np.unique(self.m1grid), np.average(grid, axis=1)])
            self.data1d = outputdata

            d = self.output_directory()

            outfile = os.path.join(d, self.header + "_WAP_2D_Extract.txt")
            np.savetxt(outfile, outputdata)
        except Exception as e:
            self.plot1.clear_plot()
            print("Failed Plot1", e)

    def on_close(self, e=None):
        """
        Close the window and restore self.config.discreteplot to its original value.
        """
        print("Closing")
        self.config.discreteplot = self.storediscrete
        self.Destroy()

    def on_back(self, e=None):
        """
        Plot the extraction from the previous array in data_list.
        :param e: Unused event
        """
        self.move(-1)

    def on_next(self, e=None):
        """Plot the next spectrum, wrapping at the end of the list."""
        self.move(1)

    def move(self, step):
        if self.dlen and self.getfromgui():
            self.pos = (self.pos + step) % self.dlen
            self.makegrid()
            self.extractall()
            self.makeplot()

    def on_all_next(self, e=None):
        if not self.getfromgui():
            return
        self.makegrid()
        for self.pos in range(self.dlen):
            self.extractall()
            self.makeplot()

    def on_total(self, e=None):
        """
        Extract all and plot total.
        :param e: Unused event
        :return: None
        """
        if self.dlen and self.getfromgui():
            self.makegrid()
            self.extractall()
            self.makeplottotal()

    def on_wap(self, e):
        """
        Extract all and plot weighted average of position.
        :param e: Unused event
        :return: None
        """
        if self.dlen and self.getfromgui():
            self.makegrid()
            self.extractall()
            self.makeplotwap()

    def on_save_fig(self, e):
        self.save_figures(e, "png")

    def on_save_figPDF(self, e):
        self.save_figures(e, "pdf")

    def save_figures(self, event, extension):
        directory = self.output_directory()
        for number, plot in enumerate((self.plot1, self.plot2), start=1):
            if plot.flag:
                filename = os.path.join(directory, f"Extract2DFigure{number}.{extension}")
                plot.on_save_fig(event, filename)

    def on_fit(self, e):
        peaks = ud.peakdetect(self.data1d, window=2)
        peaks = np.concatenate((peaks.reshape(-1, 2), [[0, np.amin(self.data1d[:, 1])]]))
        fitdat, fits = MassFitter(self.data1d, peaks, 3, "microguess").perform_fit()
        print("Fits:", fits[:, 0])

        self.plot1.plotadd(self.data1d[:, 0], fitdat, "green", nopaint=False)
        self.plot1.repaint()

    def on_fit2(self, e):
        fits, fitdat = ud.poisson_fit(self.data1d[:, 0], self.data1d[:, 1])
        print("Fits:", fits)
        self.plot1.plotadd(self.data1d[:, 0], fitdat, "green", nopaint=False)
        self.plot1.repaint()

    def on_fit3(self, e):
        fits, fitdat = ud.binomial_fit(self.data1d[:, 0], self.data1d[:, 1])
        print("Fits:", fits)
        self.plot1.plotadd(self.data1d[:, 0], fitdat, "green", nopaint=False)
        self.plot1.repaint()

    def on_fit4(self, e):
        dialog = miscwindows.SingleInputDialog(self)
        dialog.initialize_interface(title="Possible Oligomers", message="Potential Oligomers (comma separated): ")
        if dialog.ShowModal() == wx.ID_OK:
            self.run_multip(dialog.value)

    def run_multip(self, string):
        try:
            array = string.split(",")
            array = np.array(array).astype(int)
            fits, fitdat, i1, i2 = ud.complex_poisson(self.data1d, array, background=True)
            print("Fits:", fits)
            self.plot1.plotadd(self.data1d[:, 0], fitdat, "green", nopaint=False)
            self.plot1.subplot1.bar(array, scale_to_peak(i2) * np.amax(self.data1d[:, 1]))
            self.plot1.subplot1.set_ylim(0, np.amax(self.data1d[:, 1]))
            self.plot1.repaint()
        except Exception as e:
            print(e)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Extract a 2D mass grid from a text spectrum.")
    parser.add_argument("spectrum")
    args = parser.parse_args()
    data = np.loadtxt(args.spectrum, ndmin=2)
    app = wx.App(False)
    frame = Extract2DPlot(None, [data])
    app.MainLoop()
