"""UniDecCD application for charge detection mass spectrometry (CD-MS)."""

import time
import os
import wx
import numpy as np
from unidec import engine

from unidec.GUniDec import UniDecApp
import unidec.tools as ud
from unidec.modules import CDEng
from unidec.modules.gui_elements import CDWindow
import multiprocessing
from unidec.modules import peakwidthtools
from unidec.modules.unidec_presbase import UniDecPres
from unidec.modules import CDCal
from unidec.modules.isolated_packages import FileDialogs


class UniDecCDApp(UniDecApp):
    """
    Main UniDecCD GUI Application.
    Presenter contains UniDecCD engine at self.eng and main GUI window at self.view
    """

    dev_startup_name = "UniDecCD"

    def __init__(self, *args, **kwargs):
        """
        Initialize the application. All arguments are passed to self.init.
        """
        UniDecPres.__init__(self, *args, **kwargs)
        self.init(*args, **kwargs)
        self.comparedata = None

    def init(self, *args, **kwargs):
        """
        Create the engine and the main window and load the default settings.

        :param args: Not used
        :param kwargs: "path" opens a file at startup
        :return: None
        """
        self.eng = CDEng.UniDecCD()
        self.view = CDWindow.CDMainwindow(self, "UCD: UniDec for Charge Detection-Mass Spectrometry", self.eng.config)


        self.eng.config.recentfile = self.eng.config.recentfileCD
        self.recent_files = self.read_recent()
        self.cleanup_recent_file(self.recent_files)
        self.view.menu.update_recent()

        self.on_load_default(0)
        self.eng.config.cdms_defaults()
        self.import_config()

        if "path" in kwargs:
            newdir, fname = os.path.split(kwargs["path"])
            self.on_open_file(fname, newdir)
            # self.on_dataprep_button(0)
            # self.on_auto(0)

        if self.infile is not None:
            newdir, fname = os.path.split(self.infile)
            self.on_open_file(fname, newdir)
            # self.on_dataprep_button(0)
            # self.on_auto(0)

    def on_open_file(self, filename, directory, path=None, refresh=False, skipengine=False):
        """
        Opens a file. Run self.eng.open_file.
        :param filename: File name
        :param directory: Directory containing file
        :param path: Full path to file
        :param refresh: Refresh the data ranges from the file. Default False.
        :param skipengine: If True, updates the window from data already loaded in the engine instead of opening the file
        :return: None
        """
        if skipengine:
            self.view.peakpanel.clear_list()
            self.view.clear_all_plots()
            self.top_path = self.eng.path
            self.import_config()
            if len(self.eng.harray):
                self.makeplot1()
                self.makeplot2()
                self.makeplot3()
                self.makeplot4()
        else:
            self.on_open_cdms_file(filename, directory, path=path, refresh=refresh)

    def on_open_cdms_file(self, filename, directory, path=None, refresh=False):
        """
        Open a CD-MS file with self.eng.open_file and prepare the data unless in batch mode.

        :param filename: File name
        :param directory: Directory containing file
        :param path: Full path to the file. Default is None. If given, it replaces filename and directory.
        :param refresh: If True, rereads the source file instead of using cached data
        :return: None
        """
        self.export_config()

        # Clear other plots and panels
        self.view.peakpanel.clear_list()
        self.view.clear_all_plots()

        if path is None:
            path = os.path.join(directory, filename)
        print("Opening", path)
        self.top_path = path
        self.eng.open_file(path, refresh=refresh)

        # Set Status Bar Text Values
        self.view.SetStatusText("File: " + path, number=1)
        self.view.SetStatusText("Data Length: " + str(len(self.eng.farray)), number=2)
        # self.view.SetStatusText("R\u00B2 ", number=3)
        # Update view with data limits
        if self.eng.config.batchflag != 1:
            lower, upper = self.eng.config.minmz, self.eng.config.maxmz
            self.view.controls.ctlminmz.SetValue("" if lower is None else str(lower))
            self.view.controls.ctlmaxmz.SetValue("" if upper is None else str(upper))

        # Load Config to GUI
        self.import_config()

        self.view.SetStatusText("Ready", number=5)

        self.write_to_recent()
        self.view.menu.update_recent()

        if not self.eng.config.batchflag:
            self.on_dataprep_button()

    def on_refresh(self, e=None):
        if self.top_path is not None:
            self.on_open_file(None, None, path=self.top_path, refresh=True)

    def on_stori(self, e=None, dirname=None):
        convert = getattr(self.eng, "convert_stori", None)
        if not callable(convert):
            self.warn("STORI folder conversion is unavailable in this installation.")
            return
        if dirname is None:
            dirname = FileDialogs.open_single_dir_dialog("Choose a Folder of STORI CSV Files", '')
        if dirname is None:
            return
        self.export_config(self.eng.config.confname)
        print("Converting: ", dirname)
        newfile = convert(dirname)
        print("Created file: ", newfile)
        self.on_open_file(None, None, path=newfile)

    def on_dataprep_button(self, e=None):
        out = self.dataprep()
        if self.eng.config.batchflag:
            # CD processing uses 1 for success; the batch runner uses 0.
            return 0 if out == 1 else 1

    def dataprep(self):
        self.view.SetStatusText("", number=3)
        self.view.clear_all_plots()
        self.export_config(self.eng.config.confname)
        out = self.eng.process_data()
        if len(self.eng.harray) > 0:
            self.makeplot1()
            self.makeplot2()
            self.makeplot3()
            self.makeplot4()
            self.view.SetStatusText("Data Length: " + str(len(self.eng.farray)), number=2)
        return out

    def makeplot1(self, e=None):
        if not ud.isempty(self.eng.harray):
            self.view.plot1.contourplot(xvals=self.eng.mz, yvals=self.eng.ztab, zgrid=np.transpose(self.eng.harray),
                                        config=self.eng.config)
        else:
            print("ERROR: Histogram Array is empty")

    def make_mzmass_plot_continuous(self, e=None):
        self.make_mzmass_plot(discrete=False)

    def make_mzmass_plot(self, e=None, discrete=True):
        self.export_config(self.eng.config.confname)
        print("Creating m/z vs. Mass plot.")
        tstart = time.perf_counter()
        # Make mz vs mass plot
        self.eng.transform_mzmass()
        if not ud.isempty(self.eng.data.mzmassgrid):
            self.view.plot5.contourplot(xvals=self.eng.mz, yvals=self.eng.data.massdat[:, 0],
                                        zgrid=np.transpose(self.eng.data.mzmassgrid),
                                        config=self.eng.config, ylab="Mass (Da)", discrete=discrete)
        else:
            print("ERROR: mzmassgrid Array is empty")
        tend = time.perf_counter()
        print("m/z vs. Mass Plot Time: %.2gs" % (tend - tstart))

    def plotkernel(self, e=None):
        self.export_config()
        self.eng.make_kernel()
        if not ud.isempty(self.eng.kernel):
            kernel = np.transpose(self.eng.kernel)
            kernel = np.roll(kernel, (kernel.shape[0] // 2, kernel.shape[1] // 2), axis=(0, 1))
            self.view.plot1.contourplot(xvals=self.eng.mz, yvals=self.eng.ztab, zgrid=kernel,
                                        config=self.eng.config)
        else:
            print("ERROR: Kernel Array is empty")

    def plotnoise(self, e=None):
        print("Plotting Noise")
        x = self.eng.mz
        y = np.ones_like(x) * self.eng.noise
        y = self.eng.simp_convert(y)

        self.view.plot1.subplot1.plot(x, y, color="r")
        self.view.plot1.repaint()

    def makeplot3(self, e=None):
        self.view.plot3.plotrefreshtop(self.eng.data.zdat[:, 0], self.eng.data.zdat[:, 1], config=self.eng.config,
                                       xlabel="Charge")
        pass

    def plot_native_z(self, e=None):
        self.makeplot5()
        self.view.plot5.plot_native_z(0, "b", self.eng.data.massdat[:, 0], width=1, alpha=0.5)

    def plot_native_mz(self, e=None):
        self.view.plot1.plot_native_z(0, "b", self.eng.data.data2[:, 0], width=1, alpha=0.5, mode="mz")

    def on_unidec_button(self, e=None):
        self.view.SetStatusText("", number=3)
        self.view.SetStatusText("Deconvolving", number=5)
        # self.view.clear_all_plots()
        self.export_config(self.eng.config.confname)

        self.eng.run_deconvolution()

        self.makeplot1()
        self.makeplot2()
        self.makeplot3()
        self.makeplot4()
        self.view.SetStatusText("Finished", number=5)
        pass

    def on_pick_peaks(self, e=None):
        self.pick_peaks()

    def pick_peaks(self, e=None):
        """
        Pick peaks and perform initial plots on them.
        :param e: unused space for event
        :return: None
        """
        print("Peak Picking")
        self.view.SetStatusText("Detecting Peaks", number=5)
        tstart = time.perf_counter()
        self.export_config(self.eng.config.confname)
        self.eng.pick_peaks(calc_dscore=False)
        self.view.SetStatusText("Plotting Peaks", number=5)
        if self.eng.config.batchflag == 0:
            self.view.peakpanel.add_data(self.eng.pks)
            self.makeplot2(1)
            self.makeplot6(1)
            self.makeplot4(1)
        self.view.SetStatusText("Peak Pick Done", number=5)
        try:
            self.on_score()
        except Exception as error:
            self.view.SetStatusText("Scoring unavailable: " + str(error), number=3)
            print("CD peak scoring failed:", error)
        pass

    def on_replot(self, e=None):
        self.export_config()
        self.makeplot1()
        self.makeplot2()
        self.makeplot3()
        self.makeplot4()
        self.makeplot6()
        pass

    def on_peak_width_tool(self, e=None):
        """
        Open peak width tool window. After it has returned, update the GUI to reflect the new peak widths.
        :param e: unused event
        :return: None
        """
        self.export_config()
        if not ud.isempty(self.eng.data.data2):
            self.export_config(None)
            dlg = peakwidthtools.PeakTools2d(self.view)
            dlg.initialize_interface(self.eng.data.mzgrid, self.eng.data.data2, self.eng.config, width_field="zsig")
            dlg.ShowModal()
            self.import_config(None)
        else:
            print("Need to process data first")
        pass

    def on_compare(self, e=None):
        """
        Open dialog for file opening
        :param e: unused space for event
        :return: None
        """
        dlg = wx.FileDialog(self.view, "Choose a data file in x y list, mzML, or Thermo Raw format", '', "", "*.*")
        if dlg.ShowModal() == wx.ID_OK:
            self.view.SetStatusText("Opening", number=5)
            filename = dlg.GetFilename()
            print("Opening: ", filename)
            if os.path.splitext(filename)[1] == ".zip":
                print("Can't open zip, try Load State.")
                dlg.Destroy()
                return
            dirname = dlg.GetDirectory()
        else:
            dlg.Destroy()
            return
        dlg.Destroy()

        udeng = engine.UniDec(ignore_args=True)
        udeng.open_file(filename, dirname)
        udeng.unidec_imports()
        self.comparedata = udeng.data.massdat

        self.on_compare2()

    def on_compare2(self, e=None):
        if not ud.isempty(self.comparedata):
            norm = np.amax(self.eng.data.massdat[:, 1]) / np.amax(self.comparedata[:, 1])

            self.view.plot2.plotadd(self.comparedata[:, 0], self.comparedata[:, 1] * norm, colval="g", nopaint=False)
        else:
            self.on_compare()

    def on_compare_proc(self, e=None):
        self.comparedata = self.eng.unprocessed
        self.on_compare2()

    def on_calibrate(self, e=None):
        dlg = CDCal.CDCalDialog(self.view)
        dlg.initialize_interface(self.eng.config)

    def on_smash(self):
        """
        Triggered by right click on plot1.
        Smashes the zoomed region to 0. Used to eliminate unwanted peaks.
        :return: None
        """
        if wx.GetKeyState(wx.WXK_CONTROL):
            print("Smashing!")
            self.export_config(None)
            limits = self.view.plot1.subplot1.get_xlim()
            self.eng.config.smashrange = limits

            self.on_dataprep_button()

            self.view.SetStatusText("R\u00B2 ", number=3)
            message = "Smashing peaks from " + str(limits[0]) + " to " + str(limits[1]) + "\nClick Full to undo"
            self.warn(message)
            pass

    # CD reports use the view's flat plot list.
    on_gen_html_report = UniDecPres.on_gen_html_report


if __name__ == "__main__":
    multiprocessing.freeze_support()
    app = UniDecCDApp()
    app.start()
