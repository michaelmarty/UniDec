import os
from copy import deepcopy
import numpy as np
import wx
from unidec.MetaUniDec import MetaUniDecBase
import multiprocessing
from unidec.modules.gui_elements.ChromWindow import ChromWindow
from unidec.modules.gui_elements.parameter_controls import save_parameter_controls
from unidec.modules.isolated_packages import FileDialogs
from unidec.modules.ChromEng import ChromEngine, chrom_file_exts
from unidec.modules import dia_ptcr


class ChromApp(MetaUniDecBase):
    dev_startup_name = "UniChrom"

    def __init__(self, *args, **kwargs):
        """
        Initialize ChromApp
        :param args:
        :param kwargs:
        :return: ChromeApp object
        """
        MetaUniDecBase.__init__(self, *args, **kwargs)
        self.init(*args, **kwargs)

    def init(self, *args, **kwargs):
        self.eng = ChromEngine()
        self.view = ChromWindow(self, "UniChrom", self.eng.config)
        self.import_config()

        self.outputfile = None
        self.scans = None
        self.export_fname = None
        self.chrommode = True
        self.recent_files = self.read_recent()
        self.cleanup_recent_file(self.recent_files)
        self.view.menu.update_recent()

        if self.infile is not None:
            self.open_file(self.infile)
            # self.on_dataprep_button(0)
            # self.on_auto(0)

    def on_pick_peaks(self, e=None):
        super().on_pick_peaks(e)
        if self.eng.config.calc_unichrom_scores:
            self.view.SetStatusText("UniScore: " + str(round(self.eng.pks.uniscore * 100, 2)), number=3)

    def on_open(self, e=None):
        """
        Open dialog for file opening
        :param e: unused space for event
        :return: None
        """
        dlg = wx.FileDialog(self.view, "Choose an MS data file", '', "", "*.*")
        if dlg.ShowModal() == wx.ID_OK:
            self.open_file(dlg.GetPath())
        dlg.Destroy()

    def on_open_dir(self, e=None):
        dirname = FileDialogs.open_single_dir_dialog("Choose a raw file", '')
        print("Opening Directory: ", dirname)
        if dirname is not None:
            if os.path.splitext(dirname)[1] in chrom_file_exts:
                self.open_file(dirname)

    def open_file(self, path, skip_eng=False, batch=False, refresh=False):
        self.view.clear_all_plots()
        self.view.ypanel.list.clear_list()
        if os.path.isfile(path) or os.path.isdir(path):
            self.view.SetStatusText("Opening", number=0)
            self.top_path = path
            if not skip_eng:
                if not batch:
                    self.view.controls.export_gui_to_config()
                    self.get_from_gui()
                load_hdf5 = self.eng.open_chrom(path, refresh=refresh, carry_config=not batch)
            else:
                load_hdf5 = True
            self.view.SetStatusText(str(self.eng.filename), number=0)
            self.load_to_gui()
            self.makeplotc()
            if self.eng.dia_ptcr is not None:
                self.update_hdf5(export=False)
            elif load_hdf5 and not batch:
                self.update_hdf5()
            self.write_to_recent(self.eng.config.hdf_file)
            self.view.menu.update_recent()
            self.track_hdf5(self.eng.config.hdf_file)
        else:
            print("Could not find file:", path)

    def on_open_file(self, filename, directory, time_range=None, refresh=False):
        path = os.path.join(directory, filename)
        self.open_file(path, refresh=refresh)
        if refresh and time_range is None:
            self.select_all()
        if refresh and time_range is not None:
            self.on_selection(time_range[0], time_range[1])

    def quick_auto(self, e=None):
        # self.on_unidec_run()
        pass

    def update_hdf5(self, export=True):
        self.view.clear_plots()
        self.eng.reset_vars(export)
        self.view.ypanel.list.populate(self.eng.data)
        self.import_config()
        self.on_replot()
        try:
            self.on_auto_peak_width(set=False)
        except:
            pass

    def on_open_hdf5(self, e=None):
        """
        Open dialog for file opening
        :param e: unused space for event
        :return: None
        """
        dlg = wx.FileDialog(self.view, "Choose an MS data file", '', "", "*.hdf5*")
        if dlg.ShowModal() == wx.ID_OK:
            self.open_hdf5_file(dlg.GetPath())
        dlg.Destroy()

    def open_hdf5_file(self, path):
        result, newpath = self.eng.open_hdf5_file(path)
        if result:
            self.open_file(newpath, skip_eng=True)

    def on_batch_chrom1(self, e=None):
        paths = FileDialogs.open_multiple_files_dialog(message="Choose files to batch process.", file_type="*.*")
        print("Batch Run:", paths)
        self.batch_run(paths)

    def on_batch_chrom_dirs(self, e=None):
        paths = FileDialogs.open_multiple_dir_dialog(message="Choose Waters files to batch process.",
                                                     default=None)
        print("Batch Run Directories:", paths)
        self.batch_run(paths)

    def batch_run(self, paths):
        self.get_from_gui()
        from_dia = self.eng.dia_ptcr is not None
        if not from_dia:
            timestarts, timeends = self.eng.get_times()
        if paths is not None:
            for p in paths:
                name = os.path.splitext(p)[0]
                is_dia = self.eng.should_import_dia_ptcr(p)
                if from_dia and not is_dia:
                    print("Time selections are required to batch process:", p)
                    continue
                outpath = dia_ptcr.project_path(p) if is_dia else name + ".hdf5"
                self.eng.config.write_hdf5(outpath)
                try:
                    self.open_file(p, batch=True)
                    if is_dia:
                        self.on_scanpart()
                    else:
                        self.on_list_add(timestarts, timeends)
                    self.on_auto()
                except Exception as e:
                    print("Error with file:", p)
                    print(e)

    def get_from_gui(self):
        save_parameter_controls((self.eng.config, self.view.window_controls))

    def load_to_gui(self):
        is_dia = self.eng.dia_ptcr is not None
        for control in (self.view.manual_add_button, self.view.cpeaksbutton, self.view.timepartbutton,
                        self.view.swbutton, self.view.ctlcpeaks_param1, self.view.ctlmin, self.view.ctlscan,
                        self.view.ctlswwin, self.view.ctlswoffset, self.view.ctltmin, self.view.ctltmax):
            control.Enable(not is_dia)
        self.view.scanpartbutton.SetLabel("Group by Isolation Setpoint" if is_dia else "Partition in Scan Steps of:")
        self.view.panel.Layout()
        for control in self.view.window_controls:
            # Keep the scan window entered in the current view when a project loads.
            if control is not self.view.ctlscan:
                control.load(self.eng.config)

    def plot_single_mz(self, e=None):
        if self.eng.procdata is not None:
            data = self.eng.procdata
        else:
            data = self.eng.mzdata
        self.makeplot4(plot=self.view.plotm, data=data)

    # def plot_single_mass(self):
    #     self.makeplot2(plot=self.view.plot2s, data=self.eng.massdat)

    # def plot_single_pks(self):
    #     if self.eng.procdata is not None:
    #         data = self.eng.procdata
    #     else:
    #         data = self.eng.mzdata
    #     self.makeplot2(plot=self.view.plot2s, data=self.eng.massdat, pks=self.eng.unidec_eng.pks)
    #     self.makeplot4(plot=self.view.plotm, data=data, pks=self.eng.unidec_eng.pks)

    def on_selection_event(self, event):
        self.on_selection(event.smin, event.smax)

    def on_selection(self, min, max, plot=True):
        self.view.SetStatusText("Averaging Scans...", number=1)
        self.view.SetStatusText("Please wait...", number=2)
        if self.eng.get_data_from_times(min, max) is None:
            self.view.plotm.clear_plot()
            self.view.SetStatusText("Select one window or choose a spectrum from the list", number=1)
            self.view.SetStatusText("", number=2)
            return None
        self.view.SetStatusText(f"{self.eng.axis_label}  {self.eng.scans[2]:.2f} to {self.eng.scans[3]:.2f}", number=1)
        self.view.SetStatusText("Scans: " + str(self.eng.scans[0]) + " to " + str(self.eng.scans[1]), number=2)
        if plot:
            try:
                self.plot_single_mz()
            except (TypeError, IndexError):
                print("Error Plotting Scans")
        return self.eng.mzdata

    def select_all(self, e=None):
        self.on_selection(0, 100000000000000)

    # Manual-selection UniDec workflow retained for reference after removing its controls.
    # def export_selection(self, e=None):
    #     self.export_config()
    #     self.export_fname = os.path.splitext(self.eng.filename)[0] + "_selection.txt"
    #     self.eng.unidec_eng.pass_data_in(self.eng.mzdata, dirname=self.eng.config.udir, fname=self.export_fname)
    #     self.eng.config.config_export(self.eng.unidec_eng.config.confname)
    #     self.eng.unidec_eng.config.config_import(self.eng.unidec_eng.config.confname)

    # def on_unidec_run(self, e=None):
    #     self.export_selection()
    #     self.eng.unidec_eng.process_data()
    #     self.eng.unidec_eng.run_unidec(efficiency=True)
    #     self.eng.procdata = self.eng.unidec_eng.data.data2
    #     self.eng.massdat = self.eng.unidec_eng.data.massdat
    #     self.plot_single_mz()
    #     self.plot_single_mass()

    # def on_pick_peaks_individual(self, e=None):
    #     self.export_config()
    #     self.eng.config.config_export(self.eng.unidec_eng.config.confname)
    #     self.eng.unidec_eng.config.config_import(self.eng.unidec_eng.config.confname)
    #     self.eng.unidec_eng.pick_peaks()
    #     print(self.eng.unidec_eng.pks.masses)
    #     self.plot_single_pks()
    #     self.view.singlepeakpanel.add_data(self.eng.unidec_eng.pks)

    def on_open_ud(self, index):
        from unidec import GUniDec

        spectrum = self.eng.data.spectra[index]
        filename = (os.path.splitext(self.eng.filename or "unichrom")[0]
                    + "_spectrum_" + str(index + 1) + ".txt")
        path = os.path.join(self.eng.config.udir, filename)
        os.makedirs(self.eng.config.udir, exist_ok=True)
        np.savetxt(path, spectrum.rawdata)

        unidec_config = deepcopy(self.eng.config)
        unidec_config.imflag = 0
        unidec_config.cdmsflag = 0
        unidec_config.filetype = 0
        unidec_config.rawflag %= 2
        unidec_config.udir = os.path.splitext(path)[0] + "_unidecfiles"
        os.makedirs(unidec_config.udir, exist_ok=True)
        unidec_config.outfname = os.path.join(unidec_config.udir, "")
        unidec_config.default_file_names(s="")
        unidec_config.config_export(unidec_config.confname)

        print("Launching UniDec:", path)
        app = GUniDec.UniDecApp(path=path)
        app.start()
        return app

    def make_selection(self, index=0):
        print("Selection Index is now:", index)
        if self.eng.dia_ptcr is not None:
            spectrum = self.eng.data.spectra[index]
            self.eng.mzdata = spectrum.rawdata
            self.eng.procdata = None
            self.view.SetStatusText(f"{self.eng.axis_label}  {spectrum.var1:.2f}", number=1)
            self.view.SetStatusText(f"Scans averaged  {len(spectrum.attrs['scan_numbers'])}", number=2)
            self.plot_single_mz()
            return
        sstart = self.eng.data.spectra[index].attrs["scanstart"]
        send = self.eng.data.spectra[index].attrs["scanend"]
        tstart = self.eng.data.spectra[index].attrs["timestart"]
        tend = self.eng.data.spectra[index].attrs["timeend"]
        print(sstart, send, tstart, tend)
        self.on_selection(tstart, tend)

    def peak_plots(self, e=None):
        self.makeplot2_mud()
        self.makeplot7()
        self.plot_sums()

    def on_clear_spectra(self, e=None):
        self.eng.data.clear()
        self.update_hdf5()

    def on_manual_add(self, e=None):
        self.eng.add_manual_selection()
        self.update_hdf5()

    def on_list_add(self, starts, ends):
        self.get_from_gui()
        print(starts)
        print(ends)
        self.eng.add_list_times(starts, ends)
        self.update_hdf5()
        pass

    def on_timepart(self, e=None):
        self.get_from_gui()
        self.eng.add_regular_times()
        self.update_hdf5()

    def on_chrom_peaks(self, e=None):
        self.get_from_gui()
        self.eng.add_chrom_peaks()
        self.update_hdf5()

    def on_sliding_window(self, e=None):
        self.get_from_gui()
        self.eng.add_sliding_window()
        self.update_hdf5()

    def on_scanpart(self, e=None):
        self.get_from_gui()
        self.eng.add_regular_scans()
        self.update_hdf5()

    def on_delete(self, e=None):
        self.makeplot2_mud()
        self.makeplot7()
        self.plot_sums()

    # def on_single_delete(self, e=None):
    #     self.plot_single_pks()

    # def on_single_charge_states(self, e=None):
    #     self.on_charge_states(self, plot=self.view.plotm, peakpanel=self.view.singlepeakpanel,
    #                           data=self.eng.unidec_eng.data.data2)

    # def on_single_differences(self, e=None):
    #     self.on_differences(self, plot=self.view.plot2s,
    #                         massdat=self.eng.unidec_eng.data.massdat, pks=self.eng.unidec_eng.pks)

    # def on_single_label_masses(self, e=None):
    #     self.on_label_masses(self, peakpanel=self.view.singlepeakpanel, pks=self.eng.unidec_eng.pks,
    #                          plot=self.view.plot2s, dataobj=self.eng.unidec_eng.data)

    def on_replot(self, e=None, plotsums=True):
        self.export_config()
        self.makeplot1()
        self.makeplot2_mud()
        self.plot_chrom_shading()

    def on_chromatogram_type(self, e=None):
        self.eng.config.chromatogram_type = self.view.ctlchromatogram.GetSelection()
        if self.eng.ticdat is not None:
            self.plot_chrom_shading()

    def makeplotc(self, e=None):
        chromatogram, title = self.eng.get_selected_chromatogram()
        self.view.plotc.plotrefreshtop(chromatogram[:, 0], chromatogram[:, 1], title=title,
                                       xlabel=self.eng.axis_label, ylabel="Intensity", zoom="fixed_span")

    def plot_chrom_shading(self, e=None):
        print("Chrom Shading Plot")
        self.makeplotc()
        chromatogram, _ = self.eng.get_selected_chromatogram()
        min = np.amin(chromatogram[:, 1])
        max = np.amax(chromatogram[:, 1])
        for s in self.eng.data.spectra:
            if s.ignore == 0:
                if self.eng.dia_ptcr is not None:
                    tstart, tend = s.var1 - s.var2 / 2, s.var1 + s.var2 / 2
                else:
                    tstart, tend = s.attrs["timestart"], s.attrs["timeend"]
                # print(tstart, tend)
                self.view.plotc.add_rect(tstart, min, tend - tstart, max - min, facecolor=s.color, nopaint=True,
                                         edgecolor=s.color)
        self.view.plotc.repaint()


if __name__ == "__main__":
    multiprocessing.freeze_support()
    app = ChromApp()
    app.start()
