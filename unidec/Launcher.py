"""Launcher window that opens each UniDec application."""

import warnings
import os
import sys

warnings.simplefilter(action="ignore", category=FutureWarning)
# psims warns about optional Blosc support for mzMLb writing, which UniDec does not use.
warnings.filterwarnings("ignore", message="hdf5plugin is missing", category=UserWarning)

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import wx
import wx.html
import multiprocessing
import threading
from contextlib import contextmanager
import locale

# Import each app in its button method, not here, so the window opens without loading them all.
import unidec
from unidec._version import __version__
from unidec.modules import isodec_paths  # Every app opened from here uses the same IsoDec.
from unidec.modules.gui_elements.help_menu import append_help_menu

_text_locale = locale.setlocale(locale.LC_CTYPE)
locale.setlocale(locale.LC_ALL, 'C')
if sys.platform != "win32":
    # The C locale would make Python read text files as ASCII, which fails on UTF-8 spectra.
    locale.setlocale(locale.LC_CTYPE, _text_locale)


class UniDecLauncher(object):
    """Show the window that opens each UniDec application."""

    def __init__(self, *args, **kwargs):
        self.wx_app = wx.App(redirect=False)
        self.init(*args, **kwargs)

    def init(self, *args, **kwargs):
        self.view = Lview(self)
        self.view.Bind(wx.EVT_CLOSE, self.on_close)

        if "--meta" in sys.argv[1:] or "-m" in sys.argv[1:]:
            print("Launching Meta")
            self.view.button4()
            return

        if "--chrom" in sys.argv[1:] or "-c" in sys.argv[1:]:
            print("Launching UniChrom")
            self.view.button8()
            return

        if "--unidec" in sys.argv[1:] or "-u" in sys.argv[1:]:
            print("Launching UniDec")
            self.view.button1()
            return

        if "--im" in sys.argv[1:] or "-i" in sys.argv[1:]:
            print("Launching UniDec IM")
            self.view.button5()
            return

        if "--ucd" in sys.argv[1:] or "-d" in sys.argv[1:]:
            print("Launching UniDecCD")
            self.view.button9()
            return

        if len(sys.argv) > 1:
            self.view.button8()

    def start(self):
        """Run the event loop until the window closes."""
        self.wx_app.SetTopWindow(self.view)
        self.wx_app.SetAppName("GUniDec")
        self.wx_app.SetVendorName("Michael Marty - University of Arizona")
        self.wx_app.MainLoop()

    def on_close(self, e=None):
        cancel_event = getattr(self.view, "test_cancel_event", None)
        if cancel_event is not None:
            cancel_event.set()
        self.wx_app.ExitMainLoop()
        self.view.Destroy()
        sys.exit()


class Lview(wx.Frame):
    def __init__(self, parent):
        self.presenter = parent
        wx.Frame.__init__(self, None, title="UniDec Launcher Version " + __version__)

        self.test_thread = None
        self.test_cancel_event = None
        self.test_dialog = None
        self.test_timer = None
        self.test_completed = 0
        self.test_message = "Starting GUI smoke tests"

        menu_bar = wx.MenuBar()
        file_menu = wx.Menu()
        self.run_tests_item = file_menu.Append(wx.ID_ANY, "Run Tests")
        file_menu.AppendSeparator()
        about_item = file_menu.Append(wx.ID_ABOUT, "About")
        exit_item = file_menu.Append(wx.ID_EXIT, "Exit")
        menu_bar.Append(file_menu, "File")
        append_help_menu(self, menu_bar)
        self.SetMenuBar(menu_bar)
        self.Bind(wx.EVT_MENU, self.on_run_tests, self.run_tests_item)
        self.Bind(wx.EVT_MENU, self.on_about, about_item)
        self.Bind(wx.EVT_MENU, self.on_exit, exit_item)

        bin_dir = os.path.join(os.path.dirname(os.path.abspath(unidec.__file__)), "bin")
        iconfile = os.path.join(bin_dir, "logo.ico")
        try:
            if os.path.isfile(iconfile):
                favicon = wx.Icon(iconfile, wx.BITMAP_TYPE_ANY)
                wx.Frame.SetIcon(self, favicon)
                self.icon_path = iconfile
            else:
                self.icon_path = None
        except Exception as e:
            print(e)
            self.icon_path = None

        sizer = wx.GridBagSizer(wx.HORIZONTAL)
        panel = wx.Panel(self)
        button1 = wx.Button(panel, -1, "UniDec\n\nDeconvolve mass spectra")
        button2 = wx.Button(panel, -1, "Data Collector\n\nVisualize multiple spectra\nExtract Trends and Kd's")
        button3 = wx.Button(panel, -1, "Import Wizard\n\nBatch convert Waters Raw to Txt")
        button4 = wx.Button(panel, -1, "MetaUniDec\n\nBatch process and visualize MS spectra")
        button5 = wx.Button(panel, -1, "UniDec IM\n\nDeconvolve ion mobility-mass spectra")
        button6 = wx.Button(panel, -1, "HDF5 Import Wizard\n\nImport Data into HDF5 for MetaUniDec")
        button7 = wx.Button(panel, -1, "UltraMeta Data Collector\n\nVisualize Multiple HDF5 Data Sets\nFit Trends")
        button8 = wx.Button(panel, -1,
                            "UniChrom\n\nCoupled Deconvolution of Chromatograms\nUniDec for LC/MS Data")
        button9 = wx.Button(panel, -1, "UniDecCD\n\nDeconvolution of Charge Detection MS\nUniDec for CD-MS Data")
        button10 = wx.Button(panel, -1, "UniDec Processing Pipeline\n\nBatch Processing Workflow")
        button11 = wx.Button(panel, -1,
                             "UniChromCD\n\nDeconvolution of CD-MS Chromatograms")
        button12 = wx.Button(panel, -1, "IsoDec\n\nDeconvolution of Isotope Patterns")
        html = wx.html.HtmlWindow(panel, -1, size=(390, 310))
        self.imagepath = os.path.join(bin_dir, "UniDecLogoMR.png")
        # print(self.imagepath)
        html.SetPage(
            "<html><body>"
            # "<h1>UniDec</h1>"
            "<img src=\"" + self.imagepath + "\" alt=\"PNG Icon\" height=\"250\" width=\"363\">"
                                             "<p>Please Cite: Marty et al. Anal. Chem. 2015. "
                                             "DOI: 10.1021/acs.analchem.5b00140.</p>"
                                             "</body></html>"
        )

        sizer.Add(button1, (0, 0), flag=wx.EXPAND)
        sizer.Add(button2, (1, 0), flag=wx.EXPAND)
        sizer.Add(button3, (2, 0), flag=wx.EXPAND)
        sizer.Add(button4, (0, 1), flag=wx.EXPAND)
        sizer.Add(button6, (2, 1), flag=wx.EXPAND)
        sizer.Add(button7, (1, 1), flag=wx.EXPAND)
        sizer.Add(button9, (3, 0), flag=wx.EXPAND)

        sizer.Add(button10, (4, 0), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(button11, (4, 1), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(button8, (3, 1), flag=wx.EXPAND)
        sizer.Add(button12, (5, 0), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(button5, (5, 1), span=(1, 1), flag=wx.EXPAND)
        sizer.Add(html, (0, 2), span=(6, 2))

        self.Bind(wx.EVT_BUTTON, self.button1, button1)
        self.Bind(wx.EVT_BUTTON, self.button2, button2)
        self.Bind(wx.EVT_BUTTON, self.button3, button3)
        self.Bind(wx.EVT_BUTTON, self.button4, button4)
        self.Bind(wx.EVT_BUTTON, self.button5, button5)
        self.Bind(wx.EVT_BUTTON, self.button6, button6)
        self.Bind(wx.EVT_BUTTON, self.button7, button7)
        self.Bind(wx.EVT_BUTTON, self.button8, button8)
        self.Bind(wx.EVT_BUTTON, self.button9, button9)
        self.Bind(wx.EVT_BUTTON, self.button10, button10)
        self.Bind(wx.EVT_BUTTON, self.button11, button11)
        self.Bind(wx.EVT_BUTTON, self.button12, button12)

        panel.SetSizer(sizer)
        sizer.Fit(self)

        self.Centre()
        self.Show(True)

    @contextmanager
    def loading_app(self):
        """Show a busy cursor while an app's code loads, then discard clicks made during the wait."""
        def discard(event):
            pass

        try:
            with wx.BusyCursor():
                yield
        finally:
            self.Bind(wx.EVT_BUTTON, discard)  # Runs instead of the handler of each button.
            try:
                wx.SafeYield()
            finally:
                self.Unbind(wx.EVT_BUTTON, handler=discard)

    def on_about(self, e=None):
        wx.MessageBox(
            "UniDec Launcher\nVersion " + __version__,
            "About UniDec",
            wx.OK | wx.ICON_INFORMATION,
            self,
        )

    def on_exit(self, e=None):
        self.presenter.on_close()

    def on_run_tests(self, e=None):
        if self.test_thread is not None and self.test_thread.is_alive():
            return

        from unidec import gui_self_test

        self.run_tests_item.Enable(False)
        self.test_cancel_event = threading.Event()
        self.test_completed = 0
        self.test_message = "Starting GUI smoke tests"
        self.test_dialog = wx.ProgressDialog(
            "UniDec GUI Tests",
            self.test_message,
            maximum=len(gui_self_test.WORKERS),
            parent=self,
            style=wx.PD_CAN_ABORT | wx.PD_ELAPSED_TIME | wx.PD_REMAINING_TIME,
        )
        self.test_timer = wx.Timer(self)
        self.Bind(wx.EVT_TIMER, self._on_test_timer, self.test_timer)
        self.test_timer.Start(250)

        def progress(completed, result):
            wx.CallAfter(self._set_test_progress, completed, result)

        def run():
            try:
                report = gui_self_test.run_controller(
                    callback=progress,
                    cancel_event=self.test_cancel_event,
                )
                wx.CallAfter(self._finish_tests, report, None)
            except Exception as error:
                wx.CallAfter(self._finish_tests, None, str(error))

        self.test_thread = threading.Thread(target=run, name="UniDec GUI self-test", daemon=True)
        self.test_thread.start()

    def _set_test_progress(self, completed, result):
        self.test_completed = completed
        self.test_message = result["label"] + ": " + result["status"]

    def _on_test_timer(self, e=None):
        if self.test_dialog is None:
            return
        keep_going, _ = self.test_dialog.Update(self.test_completed, self.test_message)
        if not keep_going and self.test_cancel_event is not None:
            self.test_cancel_event.set()
            self.test_message = "Cancelling current test"

    def _finish_tests(self, report, error):
        if self.test_timer is not None:
            self.test_timer.Stop()
            self.test_timer.Destroy()
            self.test_timer = None
        if self.test_dialog is not None:
            self.test_dialog.Destroy()
            self.test_dialog = None
        self.run_tests_item.Enable(True)
        self.test_thread = None

        if error:
            message = "Unable to run GUI tests:\n" + error
            style = wx.OK | wx.ICON_ERROR
        else:
            summary = report["summary"]
            message = (
                f"Passed: {summary['pass']}\n"
                f"Skipped: {summary['skip']}\n"
                f"Failed: {summary['failure']}\n"
                f"Timed out: {summary['timeout']}\n"
                f"Cancelled: {summary['cancelled']}\n\n"
                f"Report: {report['report_path']}"
            )
            style = wx.OK | (wx.ICON_INFORMATION if report["success"] else wx.ICON_ERROR)
        wx.MessageBox(message, "UniDec GUI Tests", style, self)

    def button1(self, e=None):
        print("Launching UniDec")
        with self.loading_app():
            from unidec.GUniDec import UniDecApp
        app = UniDecApp()
        app.start()

    def button2(self, e=None):
        print("Launching Data Collector")
        with self.loading_app():
            from unidec.DataCollector import DataCollector
        app = wx.App(False)
        frame = DataCollector(None, "Collect Data")
        app.MainLoop()

    def button3(self, e=None):
        print("Launching Waters Converter Wizard")
        with self.loading_app():
            from unidec.ImportWizard import ImportWizard
            from unidec.modules.unidecstructure import UniDecConfig
        config = UniDecConfig()
        config.initialize_system_paths()
        print("UniDec Directory: " + config.UniDecDir)
        app = wx.App(False)
        frame = ImportWizard(None, config.UniDecDir)
        frame.Show()
        app.MainLoop()

    def button4(self, e=None):
        print("Launching MetaUniDec")
        with self.loading_app():
            from unidec.MetaUniDec import UniDecApp
        app = UniDecApp()
        app.start()

    def button5(self, e=None):
        print("Launching UniDec IM")
        with self.loading_app():
            from unidec.UniDecIM import UniDecIMApp
        app = UniDecIMApp()
        app.start()

    def button6(self, e=None):
        print("Launching HDF5 Import Wizard")
        with self.loading_app():
            from unidec.metaunidec.meta_import_wizard.meta_import_wizard import ImportWizard
        app = wx.App(False)
        frame = ImportWizard(None)
        frame.Show()
        app.MainLoop()

    def button7(self, e=None):
        print("Launching UltraMeta Data Collector")
        with self.loading_app():
            from unidec.metaunidec.ultrameta import DataCollector
        app = wx.App(False)
        frame = DataCollector(None, "UltraMeta Data Collector")
        app.MainLoop()

    def button8(self, e=None):
        print("Launching UniChrom")
        with self.loading_app():
            from unidec.UniChrom import ChromApp
        app = ChromApp()
        app.start()

    def button9(self, e=None):
        print("Launching UniDecCD")
        with self.loading_app():
            from unidec.UniDecCD import UniDecCDApp
        app = UniDecCDApp()
        app.start()

    def button10(self, e=None):
        print("Launching UPP")
        with self.loading_app():
            from unidec.UPP import UPPApp
        app = UPPApp()

    def button11(self, e=None):
        print("Launching UniChromCD")
        with self.loading_app():
            from unidec.UniChromCD import UniChromCDApp
        app = UniChromCDApp()
        app.start()

    def button12(self, e=None):
        print("Launching IsoDec")
        with self.loading_app():
            from unidec.IsoDecGUI import IsoDecPres
        app = IsoDecPres()
        app.start()

def run_launcher(*args, **kwargs):
    multiprocessing.freeze_support()
    if "--gui-self-test" in sys.argv or "--gui-self-test-worker" in sys.argv:
        from unidec import gui_self_test
        return gui_self_test.main(sys.argv[1:])
    app = UniDecLauncher(sys.argv[1:])
    app.start()


if __name__ == '__main__':
    raise SystemExit(run_launcher())
