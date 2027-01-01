"""MetaUniDec application for collections of spectra in an HDF5 project."""

import wx.html
import numpy as np
import time
import os
#

import unidec.tools as ud
from unidec.modules import miscwindows
from unidec.modules.hdf5_tools import needs_repacking, repack_hdf5
from unidec.modules.isolated_packages import FileDialogs
import multiprocessing
from unidec.modules.unidec_presbase import UniDecPres
from unidec.metaunidec.mudhelp import HelpDlg

# import FileDialog  # Needed for pyinstaller

__author__ = 'Michael.Marty'


class MetaUniDecBase(UniDecPres):
    """
    Class for MetaUniDec functions that might want to be shared with UniChrom
    """

    opened_hdf5 = None  # The file to compact when it is closed.

    def __init__(self, *args, **kwargs):
        UniDecPres.__init__(self, *args, **kwargs)
        self.chrommode = False

    def start(self):
        """Run the event loop, then compact the last file."""
        super().start()
        self.track_hdf5(None)

    def track_hdf5(self, path):
        """Record the open file and compact the one it replaces if much of it is unused."""
        previous, self.opened_hdf5 = self.opened_hdf5, path
        if previous is None or not os.path.isfile(previous):
            return
        if path is not None and os.path.realpath(path) == os.path.realpath(previous):
            return
        try:
            if needs_repacking(previous):
                print(f"Removed {repack_hdf5(previous) / 1e6:.1f} MB of unused space from {previous}")
        except Exception as error:
            print(f"Could not compact {previous}. {error}")

    def makeplot1(self, e=None):
        """
        Plot the processed spectra in self.view.plot1, offset vertically by config.separation.

        Plots only a subset when there are more spectra than config.crossover.
        """
        spectra = self.eng.data.get_spectra()
        if self.eng.config.datanorm == 0:
            sep = self.eng.config.separation * self.eng.data.get_max_data2()
        else:
            sep = self.eng.config.separation
        try:
            if len(spectra) > int(self.eng.config.crossover):
                mult = int(len(spectra) / self.eng.config.numtot)
                self.view.SetStatusText("Displaying subset of data", number=2)
            else:
                mult = 1
        except:
            mult = 1
        for i, s in enumerate(spectra[::mult]):
            if i == 0:
                self.view.plot1.plotrefreshtop(s.data2[:, 0], s.data2[:, 1], title="Processed Data", xlabel="m/z (Th)",
                                               ylabel="Intensity", label=s.name, config=self.eng.config, color=s.color,
                                               nopaint=True)
            else:
                self.view.plot1.plotadd(s.data2[:, 0], s.data2[:, 1] - i * sep, colval=s.color,
                                        newlabel=s.name)
        self.view.plot1.repaint()
        try:
            self.view.SetStatusText("Data Length: " + str(len(self.eng.data.data2)), number=2)
        except:
            pass

    def makeplot2_mud(self, e=None):
        """
        Plot the zero-charge mass spectra in self.view.plot2, offset vertically by config.separation.

        Plots only a subset when there are more spectra than config.crossover. Outside chromatogram mode, this also
        updates the charge distributions in plot9.
        """
        if self.eng.config.datanorm == 0:
            sep = self.eng.config.separation * self.eng.data.get_max_data2()
        else:
            sep = self.eng.config.separation

        spectra = self.eng.data.get_spectra()
        if len(spectra) > int(self.eng.config.crossover):
            mult = int(len(spectra) / self.eng.config.numtot)
            self.view.SetStatusText("Displaying subset of data", number=2)
        else:
            mult = 1
        for i, s in enumerate(spectra[::mult]):
            if not ud.isempty(s.massdat):
                if i == 0 or not self.view.plot2.flag:
                    self.view.plot2.plotrefreshtop(s.massdat[:, 0], s.massdat[:, 1], title="Zero-Charge Mass Spectrum",
                                                   xlabel="Mass (Da)",
                                                   ylabel="Intensity", label=s.name, config=self.eng.config,
                                                   color=s.color,
                                                   test_kda=True,
                                                   nopaint=True)
                else:
                    self.view.plot2.plotadd(s.massdat[:, 0], s.massdat[:, 1] - i * sep,
                                            colval=s.color, newlabel=s.name)
        self.view.plot2.repaint()
        try:
            if not self.chrommode:
                self.makeplot9()
        except:
            pass

    def makeplot7(self, fitgrid=None):
        """
        Plot the extracted intensity of each peak against variable 1 in self.view.plot7.

        The spectrum index is used if variable 1 is not numeric.

        :param fitgrid: Values for the lines, with one row per peak. Default is None, which uses the extracted
            intensities. The dots always show the extracted intensities.
        :return: None
        """
        try:
            if fitgrid is None:
                fitgrid = self.eng.data.exgrid
            self.view.plot7.clear_plot()
            if not ud.isempty(self.eng.data.exgrid):
                ignore = self.eng.data.get_bool()
                var1 = np.array(self.eng.data.var1)[ignore]
                try:
                    var1 = var1.astype(float)
                    xlabel = self.eng.data.v1name
                except:
                    var1 = np.arange(0, len(self.eng.data.var1))[ignore]
                    xlabel = "Index"

                ylabel = self.view.extractlabels[self.eng.config.exchoice]
                self.view.plot7.clear_plot()
                # self.view.plot7._axes = [0.2, 0.12, 0.75, 0.8]
                for i, p in enumerate(self.eng.pks.peaks):
                    if p.ignore == 0:
                        color = p.color

                        if not self.view.plot7.flag:
                            self.view.plot7.plotrefreshtop(var1, fitgrid[i][ignore],
                                                           title="Extracted Data", xlabel=xlabel
                                                           , ylabel=ylabel, color=color, test_kda=False)
                            self.view.plot7.plotadddot(var1, self.eng.data.exgrid[i][ignore], color, p.marker)
                        else:
                            self.view.plot7.plotadd(var1, fitgrid[i][ignore], color)
                            self.view.plot7.plotadddot(var1, self.eng.data.exgrid[i][ignore], color, p.marker)
                if self.eng.config.exnorm == 1:
                    self.view.plot7.subplot1.set_ylim([0, 1])
                self.view.plot7.repaint()
        except Exception as e:
            print(e)

    def make_waterfall_plots(self, e=None):
        from unidec.modules.plotting.plot_waterfall import WaterfallFrame

        print("Making Waterfall Plots")
        wt = WaterfallFrame(None)
        wt.make_plot(self.eng.data)
        # wt.draw()

    def on_plot_composite(self, e=None):
        """
        Reload the summed results and plot only the summed mass spectrum in self.view.plot2.
        """
        self.export_config()
        self.eng.data.import_grids_and_peaks()
        if not ud.isempty(self.eng.data.massdat):
            self.view.plot2.clear_plot()

            self.view.plot2.plotrefreshtop(self.eng.data.massdat[:, 0], self.eng.data.massdat[:, 1],
                                           title="Zero-Charge Mass Spectrum",
                                           xlabel="Mass (Da)",
                                           ylabel="Intensity", label="Sum", config=self.eng.config,
                                           color="black",
                                           test_kda=True,
                                           nopaint=True)

            self.view.plot2.repaint()
        pass

    def plot_sums(self):
        """
        Add the summed mass spectrum and the peak markers to the spectra in self.view.plot2.
        """
        try:
            maxsums = np.amax(self.eng.data.massdat[:, 1])
            maxpeaks = np.amax([p.height for p in self.eng.pks.peaks])
            self.eng.pks.norm = maxsums / maxpeaks
        except:
            self.eng.pks.norm = 1

        if self.eng.config.datanorm == 0:
            sep = self.eng.config.separation * self.eng.data.get_max_data2()
        else:
            sep = self.eng.config.separation

        if not ud.isempty(self.eng.data.massdat):
            self.view.plot2.plotadd(self.eng.data.massdat[:, 0],
                                    self.eng.data.massdat[:, 1] + sep,
                                    colval="black", newlabel="Sum")
            if self.eng.pks.plen > 0:
                for p in self.eng.pks.peaks:
                    if p.ignore == 0:
                        self.view.plot2.plotadddot(p.mass, p.height * self.eng.pks.norm + sep,
                                                   p.color, p.marker)
            self.view.plot2.repaint()

    def make2dplots(self, e=None):
        """
        Plot variable 1 against m/z in self.view.plot3 and against mass in self.view.plot5.
        """
        self.view.SetStatusText("Making 2D Plots...", number=5)
        self.export_config()
        self.eng.data.import_grids_and_peaks()
        self.makeplot3()
        self.makeplot5()
        self.view.SetStatusText("2D Plots Complete", number=5)

    def makeplot3(self):
        """
        Plot intensity as a function of m/z and variable 1 in self.view.plot3.
        """
        self.view.plot3.clear_plot()
        if not ud.isempty(self.eng.data.mzgrid):
            tstart = time.perf_counter()
            ignore = self.eng.data.get_bool()
            self.view.plot3.contourplot(
                xvals=self.eng.data.mzdat[:, 0], yvals=np.array(self.eng.data.var1)[ignore],
                zgrid=self.eng.data.mzgrid[ignore, :, 1].transpose(),
                config=self.eng.config, title="m/z vs. " + self.eng.data.v1name, test_kda=False, xlab="m/z (Th)",
                ylab=self.eng.data.v1name)
            self.view.plot3.repaint()
            tend = time.perf_counter()
            print("Plot 3: %.2gs" % (tend - tstart))
            pass

    def makeplot5(self):
        """
        Plot intensity as a function of mass and variable 1 in self.view.plot5.
        """
        self.view.plot5.clear_plot()
        if not ud.isempty(self.eng.data.massgrid):
            tstart = time.perf_counter()
            ignore = self.eng.data.get_bool()
            self.view.plot5.contourplot(
                xvals=self.eng.data.massdat[:, 0], yvals=np.array(self.eng.data.var1)[ignore],
                zgrid=self.eng.data.massgrid[ignore, :, 1].transpose(),
                config=self.eng.config, title="Mass vs. " + self.eng.data.v1name, test_kda=True, xlab="Mass (Da)",
                ylab=self.eng.data.v1name)
            tend = time.perf_counter()
            print("Plot 5: %.2gs" % (tend - tstart))
            pass

    def recolor_spectra(self):
        self.view.ypanel.list.recolor()
        self.on_replot()

    def on_full(self, e=None):
        maxmz = np.amax(self.eng.data.spectra[0].rawdata[:, 0])
        minmz = np.amin(self.eng.data.spectra[0].rawdata[:, 0])
        self.view.controls.ctlminmz.SetValue(str(minmz))
        self.view.controls.ctlmaxmz.SetValue(str(maxmz))
        self.on_dataprep_button()

    def make_top(self, index=0):
        """
        Make one spectrum the current processed data, self.eng.data.data2.

        :param index: Index of the spectrum
        :return: None
        """
        print("Top index is now:", index)
        self.eng.data.data2 = self.eng.data.spectra[index].data2

    def on_ignore(self, indexes):
        """
        Hide spectra from the plots and analysis.

        :param indexes: Indexes of the spectra to ignore
        :return: None
        """
        print("Ignoring:", indexes)
        for i in indexes:
            self.eng.data.spectra[i].ignore = 1
        self.on_replot()

    def on_isolate(self, indexes):
        """
        Ignore every spectrum except the selected ones and make the first selected spectrum the current data.

        :param indexes: Indexes of the spectra to keep
        :return: None
        """
        print("Isolating:", indexes)
        for i, spectrum in enumerate(self.eng.data.spectra):
            spectrum.ignore = int(i not in indexes)
        if len(indexes):
            self.make_top(indexes[0])
        self.on_replot(plotsums=False)

    def on_repopulate(self):
        """
        Restore all ignored spectra and replot.
        """
        for s in self.eng.data.spectra:
            s.ignore = 0
        self.on_replot()

    def on_color_change(self, item, color):
        """
        Change the color of a spectrum and replot.

        :param item: Index of the spectrum among those that are not ignored
        :param color: New color
        :return: None
        """
        spectra = self.eng.data.get_spectra()
        spectra[item].color = color
        self.on_replot()

    def rename_var1(self, e=None):
        """
        Ask for a new name for variable 1, then update the list column and plots.
        """
        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface("Variable 1 Name", "Enter Variable 1 name:", defaultvalue=str(self.eng.data.v1name))
        dlg.ShowModal()
        self.eng.data.v1name = dlg.value
        self.view.ypanel.list.rename_column(1, self.eng.data.v1name)
        self.on_replot()

    def rename_var2(self, e=None):
        """
        Ask for a new name for variable 2, then update the list column and plots.
        """
        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface("Variable 2 Name", "Enter Variable 2 name:", defaultvalue=str(self.eng.data.v2name))
        dlg.ShowModal()
        self.eng.data.v2name = dlg.value
        self.view.ypanel.list.rename_column(2, self.eng.data.v2name)
        self.on_replot()

    def export_vars(self):
        """
        Copy variables 1 and 2 from the spectrum list to the spectra and save them to the HDF5 file.
        """
        listdat = self.view.ypanel.list.get_list()
        for row, l in enumerate(listdat):
            # Hidden spectra have no row, so rows and spectra can be numbered differently
            i = self.view.ypanel.list.GetItemData(row)
            self.eng.data.var1[i] = l[1]
            self.eng.data.var2[i] = l[2]
            self.eng.data.spectra[i].var1 = l[1]
            self.eng.data.spectra[i].var2 = l[2]
        self.eng.data.export_vars()

    def on_dataprep_button(self, e=None):
        """
        Process the data with the current settings, estimate the peak width, and plot the processed spectra.
        """
        self.view.SetStatusText("Preparing Data..", number=5)
        self.view.clear_plots()
        self.export_config()
        self.check_badness()
        self.eng.process_data()
        self.on_auto_peak_width(set=False)
        self.makeplot1()
        self.view.SetStatusText("Data Prep Complete", number=5)
        pass

    def on_unidec_button(self, e=None):
        """
        Deconvolve the spectra with the current settings and plot the results.

        :param e: unused event
        :return: None or 0 on success. Otherwise, the exit code.
        """
        self.view.SetStatusText("Running UniDec...", number=5)
        # self.view.clear_plots()
        tstart = time.perf_counter()
        self.export_config()
        self.check_badness()
        result = self.eng.run_unidec()
        if result not in (None, 0):
            self.view.SetStatusText("UniDec failed (exit code %s)" % result, number=5)
            return result
        tend = time.perf_counter()
        self.eng.config.runtime = (tend - tstart)
        self.makeplot1()
        self.makeplot2_mud()
        print("Run Time:", self.eng.config.runtime)
        self.view.SetStatusText("UniDec Done %.2gs" % self.eng.config.runtime, number=5)
        return result

    def on_pick_peaks(self, e=None):
        """
        Pick peaks, extract their intensities, and update the peak panel and plots.
        """
        self.view.SetStatusText("Picking Peaks...", number=5)
        self.export_config()
        self.eng.pick_peaks()
        self.view.peakpanel.add_data(self.eng.pks, show="dscore")
        self.view.peakpanel.meta = True
        self.peak_plots()
        self.view.SetStatusText("Peak Detection and Extraction Complete", number=5)
        pass

    def on_pick_scanpeaks(self, e=None):
        self.view.SetStatusText("Picking Peaks by Scan...", number=5)
        self.export_config()
        self.eng.pick_scanpeaks()
        self.view.peakpanel.add_data(self.eng.pks, show="dscore")
        self.view.peakpanel.meta = True
        self.peak_plots()
        self.view.SetStatusText("ScanPeak Detection and Extraction Complete", number=5)

    def on_filter_peaks_MUD(self, e=None):
        self.on_filter_peaks(e)
        self.view.SetStatusText("UniScore: " + str(round(self.eng.pks.uniscore * 100, 2)), number=3)
        self.peak_plots()

    def on_auto(self, e=None):
        """
        Process the data, run the deconvolution, and pick peaks. Stops if the deconvolution fails.

        :param e: unused event
        :return: None on success. Otherwise, the exit code of the deconvolution.
        """
        self.export_config()
        self.on_dataprep_button()
        result = self.on_unidec_button()
        if result not in (None, 0):
            return result
        self.on_pick_peaks()
        pass

    def import_vars(self, e=None):
        """
        Ask for the metadata names of variables 1 and 2, then load their values from the HDF5 file.
        """
        self.import_config()
        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface("Variable 1 Metadata Name", "Enter Variable 1 Metadata Name:",
                                 defaultvalue=str(self.eng.data.v1name))
        dlg.ShowModal()
        self.eng.data.v1name = dlg.value

        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface("Variable 2 Metadata Name", "Enter Variable 2 Metadata Name:",
                                 defaultvalue=str(self.eng.data.v2name))
        dlg.ShowModal()
        self.eng.data.v2name = dlg.value

        self.eng.data.import_vars(get_vnames=False)
        self.view.ypanel.list.populate(self.eng.data)
        self.on_replot()

    def export_vars_dialog(self, e=None):
        """
        Ask for the metadata names of variables 1 and 2, then save their values to the HDF5 file.
        """
        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface("Variable 1 Metadata Name", "Enter Variable 1 Metadata Name:",
                                 defaultvalue=str(self.eng.data.v1name))
        dlg.ShowModal()
        self.eng.data.v1name = dlg.value

        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface("Variable 2 Metadata Name", "Enter Variable 2 Metadata Name:",
                                 defaultvalue=str(self.eng.data.v2name))
        dlg.ShowModal()
        self.eng.data.v2name = dlg.value
        self.export_vars()

    def on_eic_integrate(self, e=None):
        self.eng.peaks_eic_integrate()
        self.view.peakpanel.clear_list()
        self.view.peakpanel.add_data(self.eng.pks, show="area", show2="apexvar1")

    def on_charge_states_mud(self, e=None):
        self.on_charge_states(plot=self.view.plot1)

    def on_mass_tools(self, e=None, show=True):
        """
        Opens masstools window.

        If a match was performed, it will update plot 6 and the peak panel.
        If the user decides to use simulated masses, it will plot these new peaks.
        :param e: unused event
        :param show: Whether to show the window (True) or just match and return (False)
        :return: None
        """
        from unidec.modules import masstools

        dlg = masstools.MassSelection(self.view)
        dlg.init_dialog(self.eng.config, self.eng.pks, massdat=self.eng.data.massdat)
        if show:
            result = dlg.ShowModal()
        else:
            result = wx.ID_OK
            dlg.on_match_all(0)
            dlg.on_close(0)
        if not ud.isempty(self.eng.config.matchlist) and result == wx.ID_OK:
            if len(self.eng.config.matchlist[3]) == self.eng.pks.plen:
                self.view.SetStatusText("Matching", number=5)
                outdat = np.transpose(self.eng.config.matchlist)
                np.savetxt(self.eng.config.matchfile, outdat, fmt='%s', delimiter=",")
                self.view.peakpanel.add_data(self.eng.pks)
                try:
                    self.makeplot6()
                    self.makeplot8()
                except:
                    pass
            else:
                self.eng.config.matchlist = []

        self.export_config()
        self.view.SetStatusText("Match Done", number=5)
        pass

    def on_autocorr2(self, index):
        """
        Open the autocorrelation window for the mass distribution of one spectrum.

        :param index: Index of the spectrum among those that are not ignored
        :return: None
        """
        from unidec.modules import AutocorrWindow

        spectra = self.eng.data.get_spectra()
        data = spectra[index].massdat
        dlg = AutocorrWindow.AutocorrWindow(self.view)
        dlg.initalize_dialog(self.eng.config, data)
        dlg.ShowModal()

    def on_autocorr_window_mud(self, e=None):
        if ud.isempty(self.eng.data.massdat):
            self.eng.data.import_grids_and_peaks()
        self.on_autocorr_window()

    def on_fft_window2(self, index):
        """
        Open the FFT window for the processed data of one spectrum.

        :param index: Index of the spectrum among those that are not ignored
        :return: None
        """
        from unidec.modules import fft_window

        try:
            spectra = self.eng.data.get_spectra()
        except:
            spectra = self.eng.data.spectra
        data = spectra[index].data2
        fft_window.FFTWindow(self.view, data, self.eng.config)

    def on_kendrick(self, e):
        """
        Open the mass defect window with the mass distributions of all spectra.
        """
        from unidec.modules import MassDefects

        self.eng.data.import_grids_and_peaks()
        MassDefects.MassDefectWindow(self.view, self.eng.data.massgrid, self.eng.config, yvals=self.eng.data.var1,
                                     directory=self.eng.config.udir,
                                     value=self.eng.config.molig)
        pass

    def on_2d_grid(self, e):
        """
        Open the 2D grid extraction window and keep its parameters in self.eng.config.gridparams.
        """
        from unidec.modules import Extract2D

        self.eng.data.import_grids_and_peaks()
        exwindow = Extract2D.Extract2DPlot(self.view, self.eng.data.massgrid, self.eng.config, yvals=self.eng.data.var1,
                                           params=self.eng.config.gridparams,
                                           directory=os.path.split(self.eng.config.outfname)[0])
        self.eng.config.gridparams = exwindow.params

    def on_fft_window(self, e):
        """
        Open the FFT window for the raw data of all spectra.
        """
        from unidec.metaunidec import metafft

        rawdatalist = [s.rawdata for s in self.eng.data.spectra]
        metafft.FFTWindow(self.view, rawdatalist, self.eng.data.var1, self.eng.config)
        pass

    def on_animate_mass(self, e):
        """
        Animate the mass distributions of the spectra.
        """
        from unidec.modules.plotting import PlotAnimations

        self.eng.sum_masses()
        PlotAnimations.AnimationWindow(self.view, self.eng.data.massgrid, self.eng.config, yvals=self.eng.data.var1,
                                       pksmode="mass")

    def on_animate_annotated_mass(self, e=None):
        """
        Animate the mass distributions of the spectra with the peaks marked.
        """
        from unidec.modules.plotting import PlotAnimations

        self.eng.sum_masses()
        PlotAnimations.AnimationWindow(self.view, self.eng.data.massgrid, self.eng.config, pks=self.eng.pks,
                                       pksmode="mass", yvals=self.eng.data.var1)

    def on_animate_mz(self, e):
        """
        Animate the processed m/z spectra.
        """
        from unidec.modules.plotting import PlotAnimations

        # self.eng.sum_masses()
        newgrid = []
        for s in self.eng.data.spectra:
            newgrid.append(s.data2)

        PlotAnimations.AnimationWindow(self.view, newgrid, self.eng.config, yvals=self.eng.data.var1)

    def ensure_full_outputs_for_visualization(self):
        if not self.eng.config.meta_fast:
            return True

        self.view.SetStatusText("Generating charge-resolved outputs...", number=5)
        result = self.eng.ensure_full_outputs()
        if result != 0:
            self.warn("Unable to animate: generation of charge-resolved outputs failed.")
            return False
        self.view.SetStatusText("Charge-resolved outputs ready", number=5)
        return True

    def on_animate_annotated_mz(self, e=None):
        """
        Animate the processed m/z spectra with the peaks marked.

        Generates the charge-resolved outputs first if they are missing.
        """
        from unidec.modules.plotting import PlotAnimations

        if not self.ensure_full_outputs_for_visualization():
            return

        newgrid = []
        for s in self.eng.data.spectra:
            newgrid.append(s.data2)
        self.eng.peaks_heights()
        PlotAnimations.AnimationWindow(self.view, newgrid, self.eng.config, yvals=self.eng.data.var1,
                                       pks=self.eng.pks)

    def on_animate_2d(self, e=None, type="mass"):
        """
        Animate the 2D charge grids of the spectra.

        Asks how many x values to compress together, and generates the charge-resolved outputs first if they are missing.

        :param e: unused event
        :param type: "mass" for mass vs. charge or "mz" for m/z vs. charge
        :return: None
        """
        from unidec.modules import IM_functions
        from unidec.modules.plotting import PlotAnimations

        if not self.ensure_full_outputs_for_visualization():
            return

        dlg = miscwindows.SingleInputDialog(self.view)
        dlg.initialize_interface(title="Set Compression", message="Number of x values to compress:", defaultvalue="10")
        if dlg.ShowModal() == wx.ID_CANCEL:
            return
        self.eng.sum_masses()
        try:
            compress = int(dlg.value)
            if compress > 1:
                print("Compressing Data by:", compress)
        except (ValueError, TypeError, AttributeError):
            print("Unrecognized compression value")
            compress = 0

        print("Loading 2D Data...")
        data2 = []
        for i, s in enumerate(self.eng.data.spectra):
            if type == "mz":
                igrid = s.mzgrid
                mdat = s.data2[:, 0]
            else:
                igrid = s.massgrid
                mdat = s.massdat[:, 0]
            peak = np.amax(igrid)
            if peak != 0:
                igrid = igrid / peak
            mgrid, zgrid = np.meshgrid(mdat, s.ztab, indexing='ij')
            if compress > 1:
                igrid = np.reshape(igrid, mgrid.shape)
                m, z, d = IM_functions.compress_2d(mgrid, zgrid, igrid, compress)
                dat = np.transpose([np.ravel(m), np.ravel(z), np.ravel(d)])
            else:
                dat = np.transpose([np.ravel(mgrid), np.ravel(zgrid), np.ravel(igrid)])
            data2.append(dat)
            print(i, end=' ')
        data2 = np.array(data2)
        print("Loaded 2D Data", data2.shape)
        PlotAnimations.AnimationWindow(self.view, data2, self.eng.config, mode="2D", yvals=self.eng.data.var1,
                                       pksmode=type)

    def on_animate_2d_mass(self, e=None):
        """
        Animate the mass vs. charge grids.
        """
        self.on_animate_2d(type="mass")

    def on_animate_2d_mz(self, e=None):
        """
        Animate the m/z vs. charge grids.
        """
        self.on_animate_2d(type="mz")

    def on_delete_spectrum(self, indexes=None):
        """
        Remove spectra from the HDF5 file and replot.

        :param indexes: Indexes of the spectra to remove. Nothing is removed if None.
        :return: None
        """
        if indexes is not None:
            self.eng.data.remove_data(indexes)
            self.eng.data.import_vars()
            self.view.clear_plots()
            self.view.ypanel.list.populate(self.eng.data)
            # try:
            #    self.eng.pick_peaks()
            # 3except:
            #   pass
            self.on_replot(plotsums=False)

    def on_export_params(self, e=None):
        """
        Runs self.eng.export_params(), which gets critical peak parameters and writes them to a file.
        :param e: event or arguments passed to self.eng.export_params()
        :return: None
        """
        self.eng.export_params(e)

    def recursive_repack_hdf5(self, e=None):
        """Compact every HDF5 file in a folder that the user chooses."""
        repack_dir = FileDialogs.open_dir_dialog(message="Select directory to repack")
        if not repack_dir:
            return
        repacked = compact = failed = 0
        for root, dirs, files in os.walk(repack_dir):
            for name in files:
                if not name.endswith('.hdf5'):
                    continue
                path = os.path.join(root, name)
                try:
                    saved = repack_hdf5(path)
                except Exception as error:
                    failed += 1
                    print(f"Could not compact {path}. {error}")
                    continue
                if saved:
                    repacked += 1
                    print(f"Removed {saved / 1e6:.1f} MB of unused space from {path}")
                else:
                    compact += 1
        summary = f"Repacked: {repacked}. Already compact: {compact}. Failed: {failed}."
        print(summary)
        self.view.SetStatusText(summary, number=5)

    def on_undo(self, e=None):
        """
        Restore the previous settings.
        """
        self.export_config()
        self.eng.undo()
        self.import_config()
        # print "Undo"

    def on_redo(self, e=None):
        """
        Reapply the settings that were last undone.
        """
        self.export_config()
        self.eng.redo()
        self.import_config()
        # print("Redo")

    def makeplot9(self, e=None):
        print("Empty Function 9")

    def makeplot6(self, e=None, show=None):
        print("Empty Function 6")

    def makeplot8(self):
        print("Empty Function 8")


class UniDecApp(MetaUniDecBase):
    """
    Main UniDec GUI Application.

    Presenter contains UniDec engine at self.eng and main GUI window at self.view
    """

    dev_startup_name = "MetaUniDec"

    def __init__(self, *args, **kwargs):
        """
        Create the engine and the main window. All arguments are passed to MetaUniDecBase.
        """
        MetaUniDecBase.__init__(self, *args, **kwargs)
        self.init(*args, **kwargs)
        self.chrommode = False

    def init(self, *args, **kwargs):
        """
        Create the engine and the main window, then open self.infile if it was set at startup.
        """
        from unidec.metaunidec import mudeng, mudview


        self.eng = mudeng.MetaUniDec()

        self.view = mudview.Mainwindow(self, "MetaUniDec", self.eng.config)

        self.recent_files = self.read_recent()
        self.cleanup_recent_file(self.recent_files)
        self.view.menu.update_recent()

        if self.infile is not None:
            self.open_file(self.infile)
            # self.on_dataprep_button(0)
            # self.on_auto(0)

    def on_open(self, e):
        """
        Choose an HDF5 file in a dialog and open it.
        """
        print("Opening")
        dlg = wx.FileDialog(self.view, "Choose a data file in HDF5 format", '', "", "*.hdf5*")
        try:
            if dlg.ShowModal() == wx.ID_OK:
                self.view.SetStatusText("Opening", number=5)
                filename = dlg.GetFilename()
                print("Opening: ", filename)
                if os.path.splitext(filename)[1] != ".hdf5":
                    print("Need HDF5 file")
                    return
                dirname = dlg.GetDirectory()
                self.eng.config.dirname = dirname
                self.eng.config.hdf_file = os.path.join(dirname, filename)
                self.open_file(self.eng.config.hdf_file)
        finally:
            dlg.Destroy()
        pass

    def on_open_csv(self, e):
        """
        Choose a CSV sequence file in a dialog, then build and open the HDF5 file it describes.
        """
        print("Opening")
        dlg = wx.FileDialog(self.view, "Choose a sequence file in CSV format", '', "", "*.csv*")
        try:
            if dlg.ShowModal() == wx.ID_OK:
                self.view.SetStatusText("Opening", number=5)
                filename = dlg.GetFilename()
                print("Opening: ", filename)
                if os.path.splitext(filename)[1] != ".csv":
                    print("Need CSV file")
                    return
                dirname = dlg.GetDirectory()
                path = os.path.join(dirname, filename)
                self.open_csv(path)
        finally:
            dlg.Destroy()
        pass

    def on_plate_viewer(self, e=None):
        from unidec.modules.plotting.plateplot import PlateFrame

        print("Opening Plate Viewer Window")
        pt = PlateFrame(None)
        pt.load_eng(self.eng)
        # wt.draw()
        pass

    def open_csv(self, path):
        outpath = self.eng.csv_reader(path)
        if outpath is not None:
            self.open_file(self.eng.outpath)

    def open_file(self, path=None):
        """
        Open an HDF5 file, load its settings, and plot its spectra.

        :param path: Path of the HDF5 file. Default is None, which uses self.eng.config.hdf_file.
        :return: None
        """
        tstart = time.perf_counter()
        self.view.clear_plots()
        if path is None:
            path = self.eng.config.hdf_file
        print("Opening:", path)
        self.eng.open(path)
        # print("1: %.2gs" % (time.perf_counter() - tstart))
        self.import_config()
        # print("2: %.2gs" % (time.perf_counter() - tstart))
        self.view.ypanel.list.populate(self.eng.data)
        # print("3: %.2gs" % (time.perf_counter() - tstart))
        # self.on_auto_peak_width(set=False)
        if not ud.isempty(self.eng.data.data2):
            self.eng.get_auto_peak_width(set_it=False)
        # print("4: %.2gs" % (time.perf_counter() - tstart))
        self.makeplot1()
        self.makeplot2_mud()
        print("Load Time: %.2gs" % (time.perf_counter() - tstart))
        self.view.SetStatusText("File: " + self.eng.config.hdf_file, number=1)

        self.write_to_recent(self.eng.config.hdf_file)
        self.view.menu.update_recent()
        self.track_hdf5(self.eng.config.hdf_file)

    def makeplot9(self, e=None):
        """
        Plot the charge distributions of the spectra in self.view.plot9, offset vertically by config.separation.
        """
        spectra = self.eng.data.get_spectra()

        if self.eng.config.datanorm == 0:
            sep = self.eng.config.separation * self.eng.data.get_max_data2()
        else:
            sep = self.eng.config.separation

        if len(spectra) > self.eng.config.crossover:
            mult = int(len(spectra) / self.eng.config.numtot)
        else:
            mult = 1
        for i, s in enumerate(spectra[::mult]):
            if not ud.isempty(s.zdata):
                if i == 0:
                    self.view.plot9.plotrefreshtop(s.zdata[:, 0], s.zdata[:, 1], title="Total Charge Spectrum",
                                                   xlabel="Charge",
                                                   ylabel="Intensity", label=s.name, config=self.eng.config,
                                                   color=s.color,
                                                   test_kda=False,
                                                   nopaint=True)
                else:
                    self.view.plot9.plotadd(s.zdata[:, 0], s.zdata[:, 1] - i * sep,
                                            colval=s.color, newlabel=s.name)
        self.view.plot9.repaint()

    def makeplot6(self, e=None, show="height"):
        """
        Plots bar chart of peak heights or areas.
        :param e: unused event
        :param show: What parameter to plot
            "height" will plot p.height for p in self.eng.pks.peaks
            "integral" will plot p.integral
        :return: None
        """
        if self.eng.pks.plen > 0:
            num = 0
            ints = []
            cols = []
            labs = []

            spectra = self.eng.data.get_spectra()
            if len(spectra) > self.eng.config.crossover:
                mult = int(len(spectra) / self.eng.config.numtot)
            else:
                mult = 1

            all_spectra = self.eng.data.spectra
            for i in range(0, len(all_spectra), mult):
                s = all_spectra[i]
                if s.ignore == 0:
                    num += 1
                    ints.append(0.0000000001)
                    cols.append([1, 1, 1, 1])
                    labs.append(s.index)

                    for p in self.eng.pks.peaks:
                        if p.ignore == 0:
                            num += 1
                            if i < len(p.extracts):
                                ints.append(p.extracts[i])
                            else:
                                ints.append(0)
                            cols.append(p.color)
                            labs.append(p.label)

            num += 1
            ints.append(0.0000000001)
            cols.append([1, 1, 1, 1])
            labs.append("")
            self.view.plot6.barplottop(list(range(0, num)), ints, labs, cols, "Species", "Intensity",
                                       "Peak Intensities", repaint=False)
            num = 0
            for i in range(0, len(all_spectra), mult):
                s = all_spectra[i]
                if s.ignore == 0:
                    num += 1
                    for p in self.eng.pks.peaks:
                        if p.ignore == 0 and i < len(p.extracts):
                            e = p.extracts[i]
                            num += 1
                            self.view.plot6.plotadddot(num - 1, e, p.color, p.marker)
            self.view.plot6.repaint()

    def makeplot8(self):
        """
        Plot the extracted intensities as a 2D grid of peaks vs. variable 1 in self.view.plot8.
        """
        try:
            self.view.plot8.clear_plot()
            if self.eng.pks.plen > 0:
                ignore = self.eng.data.get_bool()
                ignore2 = self.eng.pks.get_bool()
                zdat = self.eng.data.exgrid[ignore2, :]
                zdat = zdat[:, ignore]
                xvals = []
                for p in self.eng.pks.peaks:
                    if p.ignore == 0:
                        xvals.append(p.label)
                self.view.plot8._axes = [0.12, 0.12, 0.75, 0.8]
                var1 = np.array(self.eng.data.var1)[ignore]
                try:
                    var1 = var1.astype(float)
                    ylabel = self.eng.data.v1name
                except:
                    var1 = np.arange(0, len(self.eng.data.var1))[ignore]
                    ylabel = "Index"

                self.view.plot8.contourplot(xvals=np.arange(0, len(xvals)), yvals=var1,
                                            zgrid=zdat, normflag=0,
                                            normrange=[0, np.amax(zdat)], config=self.eng.config,
                                            xlab="Peaks", ylab=ylabel, discrete=1,
                                            ticloc=np.arange(0, len(xvals)),
                                            ticlab=xvals)
        except Exception as e:
            print(e)

    def peak_plots(self, e=None):
        """
        Called when peaks are picked or changed
        """
        self.makeplot2_mud()
        self.plot_sums()
        self.makeplot6()
        self.makeplot7()
        self.makeplot8()

    def on_replot(self, e=None, plotsums=True):
        """
        Save the current settings and redraw the plots.

        :param e: unused event
        :param plotsums: Whether to add the summed mass spectrum and peak markers to plot2
        :return: None
        """
        self.view.SetStatusText("Replotting", number=5)
        self.export_config()
        self.makeplot1()
        self.makeplot2_mud()
        if plotsums:
            self.plot_sums()
        self.makeplot6()
        self.makeplot7()
        self.makeplot8()
        pass

    def on_delete(self, e=None):
        """
        Redraw the peak plots after peaks are removed from the peak panel.
        """
        # self.eng.pick_peaks()
        self.makeplot2_mud()
        self.makeplot6()
        self.makeplot7()
        self.makeplot8()
        self.plot_sums()
        pass

    def on_left_click(self, xpos, ypos):
        """
        Handle a left click on the spectrum plot.
        Gets a m/z peak near the click, stores it, and waits for another click.
        When two clicks has been performed, it tries to calculate the mass from their m/z value.
        Manual Test - Passed
        :param xpos: x position fed from event
        :param ypos: y position fed from event
        :return: None
        """
        if xpos is not None and ypos is not None:
            # print "x=%.2f y=%.2f" % (xpos, ypos)
            # Determine the limits for local max determination
            xlimits = self.view.plot1.subplot1.get_xlim()
            limdiff = abs(xlimits[1] - xlimits[0])
            window = limdiff * 0.01

            # Find the local max near the clicked position
            newxpos = ud.localmaxpos(self.eng.data.data2, xpos - window, xpos + window)
            if newxpos > 0:
                # If a suitable local max was found, use it.
                xpos = newxpos

            newcolor = "k"
            if self.view.plot1.x1 is None or xpos == self.view.plot1.x1:
                # Store the first value
                self.view.plot1.x1 = xpos
            else:
                # Store the second value
                self.view.plot1.x2 = xpos
                # Switch them if mixed up
                if self.view.plot1.x2 < self.view.plot1.x1:
                    self.view.plot1.x1, self.view.plot1.x2 = self.view.plot1.x2, self.view.plot1.x1
                print("m/z values:", self.view.plot1.x1, self.view.plot1.x2)
                # Solve for the mass and charges
                mass, z1, z2 = ud.solve_for_mass(self.view.plot1.x1, self.view.plot1.x2,
                                                 adductmass=self.eng.config.adductmass)
                outstring = "Mass=%.2f z=%d, %d" % (mass, z1, z2)
                print(outstring)

                if np.all(np.abs(np.array(self.view.plot1.mlist) - mass) > 0):
                    self.view.plot1.mlist.append(mass)

                    newcolor = 'ybgrcmk'[len(self.view.plot1.mlist) % 6]
                    self.view.plot1.colors.append(newcolor)

                    try:
                        self.view.plot1.subplot1.legend_.remove()
                    except AttributeError:
                        pass
                    # Add new things
                    maxy = np.amax(self.eng.data.data2[:, 1])
                    self.view.plot1.addtext(str(mass), np.amax(self.eng.data.data2[:, 0]) * 0.97,
                                            maxy - 0.05 * len(self.view.plot1.mlist) * maxy, vlines=False,
                                            color=newcolor)
                else:
                    index = ud.nearestunsorted(np.array(self.view.plot1.mlist), mass)
                    newcolor = self.view.plot1.colors[index]

                # Add the charge state assignments to the plot
                pad = 0.05 * np.amax(self.eng.data.data2[:, 1])
                y1 = ud.interp_val(self.eng.data.data2, self.view.plot1.x1) + pad
                y2 = ud.interp_val(self.eng.data.data2, self.view.plot1.x2) + pad
                self.view.plot1.addtext(str(int(z1)), self.view.plot1.x1, y1, color=newcolor)
                self.view.plot1.addtext(str(int(z2)), self.view.plot1.x2, y2, color=newcolor)
                # Remove the legend

                # Reset and write out values
                self.view.SetStatusText(outstring, number=5)
                self.view.plot1.x1, self.view.plot1.x2 = None, None
        pass

    def on_import_mzml(self, e):
        """
        Convert mzML or Thermo Raw files to HDF5 files by combining scans in time steps, then open the last one.

        Asks for the time step in minutes unless every file is DIA-PTCR data.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose ramp data files mzml or Thermo Raw format",
                                                       file_type="All Files|*.*| Thermo RAW files (*.RAW)|*.RAW|mzML files (*.mzML)|*.mzML")
        if paths:
            timestep = 1.0
            if not all(self.eng.should_import_dia_ptcr(path) for path in paths):
                dlg = miscwindows.SingleInputDialog(self.view)
                dlg.initialize_interface("Timestep", "Enter ramp timestep to compress in minutes:", defaultvalue=str(1.0))
                if dlg.ShowModal() == wx.ID_CANCEL:
                    return
                timestep = dlg.value
            print("Paths:", paths)
            self.eng.import_mzml(paths, timestep=timestep)

            if self.eng.outpath:
                print("Opening Just Created File:", self.eng.outpath)
                self.open_file(self.eng.outpath)

    def on_import_mzml_scans(self, e):
        """
        Convert mzML or Thermo Raw files to HDF5 files by combining a fixed number of scans, then open the last one.

        Asks for the number of scans in each step unless every file is DIA-PTCR data.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose ramp data files mzml or Thermo Raw format",
                                                       file_type="All Files|*.*| Thermo RAW files (*.RAW)|*.RAW|mzML files (*.mzML)|*.mzML")
        if paths:
            scanstep = 1
            if not all(self.eng.should_import_dia_ptcr(path) for path in paths):
                dlg = miscwindows.SingleInputDialog(self.view)
                dlg.initialize_interface("Scan Step", "Enter number of scans to compress:", defaultvalue=str(1.0))
                if dlg.ShowModal() == wx.ID_CANCEL:
                    return
                scanstep = dlg.value
            self.eng.import_mzml(paths, scanstep=scanstep)

            if self.eng.outpath:
                print("Opening Just Created File:", self.eng.outpath)
                self.open_file(self.eng.outpath)

    def on_import_multiple_times(self, e):
        """
        Extract the same time window from several mzML or Thermo Raw files into one HDF5 file, then open it.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose ramp data files mzml or Thermo Raw format",
                                                       file_type="All Files|*.*| Thermo RAW files (*.RAW)|*.RAW|mzML files (*.mzML)|*.mzML")
        if paths is not None:
            dlg = miscwindows.SingleInputDialog(self.view)
            dlg.initialize_interface("Time point", "Enter start time point:", defaultvalue=str(0.0))
            if dlg.ShowModal() == wx.ID_CANCEL:
                return
            starttp = dlg.value
            dlg = miscwindows.SingleInputDialog(self.view)
            dlg.initialize_interface("Time point", "Enter end time point:", defaultvalue=str(1.0))
            if dlg.ShowModal() == wx.ID_CANCEL:
                return
            endtp = dlg.value

            dlg = miscwindows.SingleInputDialog(self.view)
            dlg.initialize_interface("Name", "Enter name of final file (.hdf5 not required):", defaultvalue="")
            if dlg.ShowModal() == wx.ID_CANCEL:
                return
            name = dlg.value
            # Dummy checks
            if float(endtp) < float(starttp) or float(endtp) < 0 or float(starttp) < 0:
                print("Bad values inputted")
            else:
                timestep = float(endtp) - float(starttp)
                self.eng.import_mzml(paths, timestep=timestep, name=name, starttp=float(starttp),
                                     endtp=float(endtp))

            if self.eng.outpath:
                print("Opening Just Created File:", self.eng.outpath)
                self.open_file(self.eng.outpath)

    def on_import_multiple_scans(self, e):
        paths = FileDialogs.open_multiple_files_dialog(message="Choose ramp data files mzml or Thermo Raw format",
                                                       file_type="All Files|*.*| Thermo RAW files (*.RAW)|*.RAW|mzML files (*.mzML)|*.mzML")
        if paths is not None:
            dlg = miscwindows.SingleInputDialog(self.view)
            dlg.initialize_interface("Scan Start", "Enter starting scan desired:", defaultvalue=str(1))
            if dlg.ShowModal() == wx.ID_CANCEL:
                return
            startscan = dlg.value
            dlg = miscwindows.SingleInputDialog(self.view)
            dlg.initialize_interface("Scan End", "Enter ending scan desired:", defaultvalue=str(1))
            if dlg.ShowModal() == wx.ID_CANCEL:
                return
            endscan = dlg.value
            dlg = miscwindows.SingleInputDialog(self.view)
            dlg.initialize_interface("Name", "Enter name of final file (.hdf5 not required):", defaultvalue="")
            if dlg.ShowModal() == wx.ID_CANCEL:
                return
            name = dlg.value
            # + 1 including the endscan
            self.eng.import_mzml(paths, startscan=int(startscan), endscan=(int(endscan) + 1), name=name)

            if self.eng.outpath:
                print("Opening Just Created File:", self.eng.outpath)
                self.open_file(self.eng.outpath)

    def on_wizard(self, e=None):
        from unidec.metaunidec.meta_import_wizard.meta_import_wizard import ImportWizard

        print("Launching Waters Converter Wizard")
        app = wx.App(False)
        frame = ImportWizard(None)
        frame.Show()
        app.MainLoop()

    def on_new_file(self, e=None):
        """
        Choose a name in a dialog and create an empty HDF5 file.
        """
        path = FileDialogs.save_file_dialog(message="Name New HDF5 Save File", file_types="*.hdf5",
                                            default_file="default.hdf5")
        if path is not None:
            self.new_file(path)

    def new_file(self, path):
        """Create an empty HDF5 project using the current GUI settings."""
        self.view.controls.export_gui_to_config()
        self.view.clear_plots()
        self.eng.data.new_file(path)
        self.eng.config.write_hdf5(path)
        self.open_file(path)

    def on_paste_spectrum(self, e=None):
        """
        Add a spectrum from two columns of text, m/z and intensity, on the clipboard.

        Asks for a new HDF5 file first if none is open.
        """
        if self.eng.data.filename is None:
            self.on_new_file()
            if self.eng.data.filename is None:
                return

        try:
            wx.TheClipboard.Open()
            do = wx.TextDataObject()
            wx.TheClipboard.GetData(do)
            wx.TheClipboard.Close()
            text = do.GetText()
            text = text.splitlines()
            data = []
            for t in text:
                line = t.split()
                if len(line) == 2:
                    try:
                        mz = float(line[0])
                        i = float(line[1])
                        data.append([mz, i])
                    except (ValueError, TypeError):
                        pass
            data = np.array(data)
            if len(data) > 0:
                self.eng.data.add_data(data)
                self.view.ypanel.list.populate(self.eng.data)
                self.makeplot1()
            else:
                print("Paste failed, got: ", data)
        except Exception as e:
            print(e)
            wx.MessageBox("Unable to open the clipboard", "Error")

    def add_files(self, paths):
        """
        Add data files as new spectra in the open HDF5 file.

        :param paths: List of file paths
        :return: None
        """
        self.view.clear_plots()
        for p in paths:
            dirname = os.path.dirname(p)
            filename = os.path.basename(p)
            self.eng.data.add_file(filename, dirname)
        self.view.ypanel.list.populate(self.eng.data)
        self.makeplot1()

    def on_add_file(self, e=None):
        """
        Choose data files in a dialog and add them as new spectra.

        Asks for a new HDF5 file first if none is open.
        """
        if self.eng.data.filename is None:
            self.on_new_file()
            if self.eng.data.filename is None:
                return

        paths = FileDialogs.open_multiple_files_dialog(message="Choose data files in txt or mzml format")
        if paths is not None:
            print("Opening: ", paths)
            self.add_files(paths)

    def on_additional_parameters(self, e=None):
        """
        Open additional data parameter window, which has some of the experimental and obscure variables.
        Window directly modifies self.eng.config.
        Saves config to file after window is closed.
        :param e: unused event
        :return: None
        """
        dlg = miscwindows.AdditionalParameters(self.view)
        dlg.initialize_interface(self.eng.config)
        dlg.ShowModal()
        self.export_config(self.eng.config.confname)

    def on_data_collector(self, e=None):
        """
        Spawns separate DataCollector window.
        :param e: unused event
        :return: None
        """
        from unidec import DataCollector as datacollector

        dc = datacollector.DataCollector(None, "Data Collector", config=self.eng.config, pks=self.eng.pks,
                                         directory=self.eng.config.dirname, hdf_file=self.eng.config.hdf_file)

    def on_exp_fit(self, e=None):
        self.on_fit(fit="exp")

    def on_lin_fit(self, e=None):
        self.on_fit(fit="lin")

    def on_sig_fit(self, e=None):
        self.on_fit(fit="sig")

    def on_fit(self, fit="sig"):
        self.eng.fit_data(fit)
        self.makeplot7(fitgrid=self.eng.data.fitgrid)

    def on_ultra_meta(self, e=None):
        """
        Open the Ultra Meta Data Collector window, which compares results across HDF5 files.
        """
        from unidec.metaunidec import ultrameta

        dc = ultrameta.DataCollector(None, "Ultra Meta Data Collector", config=self.eng.config,
                                     directory=self.eng.config.dirname)

    def on_batch_config(self, e=None):
        """
        Apply the current settings to several HDF5 files.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose HDF5 files to apply current config to",
                                                       file_type="*.hdf5")
        if paths is not None:
            self.view.SetStatusText("Applying Batch Configs...", number=5)
            self.eng.batch_set_config(paths)
            self.view.SetStatusText("Batch Configs Applied", number=5)

    def on_batch_run(self, e=None):
        """
        Apply the current settings to several HDF5 files and deconvolve them.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose HDF5 files to batch process.",
                                                       file_type="*.hdf5")
        if paths is not None:
            self.view.SetStatusText("Batch Setting Config...", number=5)
            self.eng.batch_set_config(paths)
            self.view.SetStatusText("Batch Running...", number=5)
            failed = self.eng.batch_run_unidec(paths)
            status = f"Batch Run Failed ({failed} of {len(paths)} files)" if failed else "Batch Run Done"
            self.view.SetStatusText(status, number=5)

    def on_batch_extract(self, e=None):
        """
        Pick peaks and extract their intensities for several HDF5 files with the settings stored in each file.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose HDF5 files to batch extract.",
                                                       file_type="*.hdf5")
        if paths is not None:
            self.view.SetStatusText("Batch Extracting...", number=5)
            self.eng.batch_extract(paths)
            self.view.SetStatusText("Batch Extract Done", number=5)

    def on_batch_cre(self, e=None):
        """
        Apply the current settings to several HDF5 files, deconvolve them, and extract peak intensities.
        """
        paths = FileDialogs.open_multiple_files_dialog(message="Choose HDF5 files to apply current config to",
                                                       file_type="*.hdf5")
        if paths is not None:
            self.view.SetStatusText("Batch Setting Config...", number=5)
            self.eng.batch_set_config(paths)
            self.view.SetStatusText("Batch Running and Extracting...", number=5)
            failed = self.eng.batch_run_unidec(paths)
            status = (f"Batch Run and Extract Failed ({failed} of {len(paths)} files)"
                      if failed else "Batch Extract Done")
            self.view.SetStatusText(status, number=5)

    def on_getting_started(self, e=None):
        helpDlg = HelpDlg(1)
        helpDlg.Show()

    def on_import_window(self, e=None):
        helpDlg = HelpDlg(2)
        helpDlg.Show()

    def on_plot_window(self, e=None):
        helpDlg = HelpDlg(3)
        helpDlg.Show()

    def on_peak_window(self, e=None):
        helpDlg = HelpDlg(4)
        helpDlg.Show()

    def on_data_processing(self, e=None):
        helpDlg = HelpDlg(5)
        helpDlg.Show()

    def on_unidec_parameters(self, e=None):
        helpDlg = HelpDlg(6)
        helpDlg.Show()

    def on_additional_filters(self, e=None):
        helpDlg = HelpDlg(7)
        helpDlg.Show()

    def on_peak_selection(self, e=None):
        helpDlg = HelpDlg(8)
        helpDlg.Show()

    def on_additional_plotting(self, e=None):
        helpDlg = HelpDlg(9)
        helpDlg.Show()

    def on_auto_import_help(self, e=None):
        helpDlg = HelpDlg(10)
        helpDlg.Show()

    def on_presets_help(self, e=None):
        helpDlg = HelpDlg(11)
        helpDlg.Show()

    def on_batch_help(self, e=None):
        helpDlg = HelpDlg(12)
        helpDlg.Show()

    def on_peak_width_tool_help(self, e=None):
        helpDlg = HelpDlg(13)
        helpDlg.Show()

    def on_oligomer_help(self, e=None):
        helpDlg = HelpDlg(14)
        helpDlg.Show()

    def on_auto_match_help(self, e=None):
        helpDlg = HelpDlg(15)
        helpDlg.Show()

    def on_animate_help(self, e=None):
        helpDlg = HelpDlg(16)
        helpDlg.Show()

    def on_autocorr_help(self, e=None):
        helpDlg = HelpDlg(17)
        helpDlg.Show()

    def on_fft_help(self, e=None):
        helpDlg = HelpDlg(18)
        helpDlg.Show()

    def on_baseline_help(self, e=None):
        helpDlg = HelpDlg(19)
        helpDlg.Show()

    def on_autoformat(self, e=None):
        self.on_match()
        self.eng.pks.auto_format()
        self.on_delete()
        self.view.peakpanel.add_data(self.eng.pks)

    def on_hdf5_to_imzml(self, e=None):
        outfile = os.path.splitext(self.eng.config.hdf_file)[0] + "_unidec.imzml"
        print("Writing HDF5 file", self.eng.config.hdf_file)
        print("to imzML file: ", outfile)
        self.eng.write_to_imzML(outfile)

    def on_imzml_to_hdf5(self, e=None):
        print("Opening")
        dlg = wx.FileDialog(self.view, "Choose a data file in imzML format", '', "", "*.imzml*")
        try:
            if dlg.ShowModal() == wx.ID_OK:
                filename = dlg.GetFilename()
                print("Opening: ", filename)
                if os.path.splitext(filename)[1].lower() != ".imzml":
                    print("Need imzml file")
                    return
                dirname = dlg.GetDirectory()
                infile = os.path.join(dirname, filename)
                outfile = os.path.splitext(infile)[0]
                outfile = outfile + ".hdf5"
                self.eng.imzml_to_hdf5(infile, outfile)
                try:
                    self.open_file(outfile)
                except Exception as e:
                    print("Error opening file:", e)
        finally:
            dlg.Destroy()

    def make_image_plot(self, e=None):
        peak_index = e.id
        print("Making Image for peak #", peak_index)
        # imdat = self.eng.generate_image(peak_index)
        self.view.plot8.clear_plot()
        zdat = self.eng.data.exgrid[peak_index]
        self.view.plot8._axes = [0.12, 0.12, 0.75, 0.8]
        var1 = np.array(self.eng.data.var1)
        var2 = np.array(self.eng.data.var2)
        dat = np.transpose([var1, var2, zdat])
        self.view.plot8.contourplot(dat=dat, normflag=1, config=self.eng.config,
                                    xlab="x", ylab="y", discrete=1, )

    def on_imaging_viewer(self, e=None):
        from unidec.metaunidec import image_plotter

        print("Launching Imaging Viewer")
        dlg = image_plotter.ImagingWindow(self.view)
        dlg.init(self.eng.data, self.eng.config)


# Critical
# TODO: Thorough testing
# TODO: Better tuning and control of autobaseline

# Serious work
# TODO: Weighted average of charge states to calculate mass error
# TODO: Error as FWHM of peak
# TODO: Average charge state as extraction parameter

# Next
# TODO: Make Launcher Fancier
# TODO: Add DTIMS and TWIMS to Launcher
# TODO: Documentation

# Not critical
# TODO: Better MUD with data collector
# TODO: Light grey background for some list ctrls in MetaUniDec
# TODO: A notice that pops up when trying to open RAW files without multiplierz or MSFileReader


if __name__ == '__main__':
    multiprocessing.freeze_support()
    app = UniDecApp()
    app.start()
