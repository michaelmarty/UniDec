"""Exercise the conventional MS presenter with controlled GUI and engine boundaries."""

import importlib.util
import os
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch, sentinel

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("wx"), "wxPython is not installed")
class TestGUniDec(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec import GUniDec

        cls.gui = GUniDec

    def setUp(self):
        self.app = self.gui.UniDecApp.__new__(self.gui.UniDecApp)
        self.app.view = self.view = Mock()
        self.app.eng = self.eng = create_autospec(self.gui.unidec.UniDec, instance=True)
        self.eng.config = self.config = Mock(confname="conf.dat", dirname="samples", filetype=0, batchflag=0)
        self.eng.data = SimpleNamespace(
            data2=np.array([[10., 1.], [11., 2.], [12., 3.]]),
            rawdata=np.array([[10., 7.], [12., 8.]]),
            massdat=np.array([[100., 1.], [110., 2.], [120., 3.]]),
        )
        self.set_peaks()

    def set_peaks(self, *peaks):
        self.eng.pks = Mock(peaks=list(peaks), plen=len(peaks), changed=0, uniscore=0.8765)

    def stub_handlers(self, *names):
        handlers = Mock()
        for name in names:
            setattr(self.app, name, getattr(handlers, name))
        return handlers

    def test_startup_opens_explicit_and_command_line_spectra(self):
        app_type = self.gui.UniDecApp
        base = self.gui.UniDecPres
        overrides = {
            "__init__": lambda presenter, *args, **kwargs: setattr(presenter, "infile", "cli/input.txt"),
            "read_recent": Mock(return_value=["old.txt"]),
            "cleanup_recent_file": Mock(),
            "on_load_default": Mock(),
        }
        with (
            patch.multiple(base, **overrides),
            patch.object(self.gui.unidec, "UniDec", return_value=self.eng) as engine,
            patch.object(self.gui.mainwindow, "Mainwindow", return_value=self.view) as window,
            patch.object(app_type, "on_open_file", side_effect=[None, OSError("missing")]) as open_file,
            patch.dict(os.environ, {"UNIDEC_GUI_BRIDGE_FILE": ""}),
        ):
            app = app_type(ignore_args=True, path="gui/sample.txt")
        engine.assert_called_once_with(ignore_args=True)
        window.assert_called_once_with(app, "UniDec", self.config)
        self.assertEqual(open_file.call_args_list, [call("sample.txt", "gui"), call("input.txt", "cli")])
        self.assertEqual(app.recent_files, ["old.txt"])
        overrides["cleanup_recent_file"].assert_called_once_with(["old.txt"])
        overrides["on_load_default"].assert_called_once_with(0)
        self.view.menu.update_recent.assert_called_once_with()
        self.assertIsNone(app.agent_bridge)

    def test_startup_bridge_precedence_and_destruction(self):
        from unidec import gui_agent_bridge

        app = self.app
        app.infile = "cli/input.txt"
        handlers = self.stub_handlers("read_recent", "cleanup_recent_file", "on_load_default", "on_open_file")
        event = Mock()
        for kwargs, descriptor in (({}, "env.json"), ({"agent_bridge_file": "arg.json"}, "arg.json")):
            with (
                self.subTest(descriptor=descriptor),
                patch.dict(os.environ, {"UNIDEC_GUI_BRIDGE_FILE": "env.json"}),
                patch.object(self.gui.unidec, "UniDec", return_value=self.eng),
                patch.object(self.gui.mainwindow, "Mainwindow", return_value=self.view),
                patch.object(gui_agent_bridge, "GuiAgentBridgeServer") as server,
            ):
                app.init(**kwargs)
                server.assert_called_once_with(app, descriptor)
                server.return_value.start.assert_called_once_with()
                self.view.Bind.assert_called_with(self.gui.wx.EVT_WINDOW_DESTROY, app._on_agent_bridge_window_destroy)
                self.assertEqual(app.agent_revision, 0)
                event.GetEventObject.return_value = sentinel.child
                app._on_agent_bridge_window_destroy(event)
                server.return_value.stop.assert_not_called()
                event.GetEventObject.return_value = self.view
                app._on_agent_bridge_window_destroy(event)
                self.assertIsNone(app.agent_bridge)
                app._on_agent_bridge_window_destroy(event)
                server.return_value.stop.assert_called_once_with()
        handlers.on_open_file.assert_has_calls([call("input.txt", "cli")] * 2)
        self.assertEqual(event.Skip.call_count, 6)


    def test_import_export_config_for_text_hdf5_and_live_config(self):
        for path, filetype in (("conf.dat", 0), ("states.hdf5", 1), (None, 0)):
            with self.subTest(path=path):
                self.config.reset_mock()
                self.config.filetype = filetype
                self.config.imflag = 1
                self.app.import_config(path)
                self.assertEqual(self.config.imflag, 0)
                self.view.import_config_to_gui.assert_called_with()
                if path == "conf.dat":
                    self.assertEqual(self.config.mock_calls, [call.config_import(path)])
                elif path == "states.hdf5":
                    self.assertEqual(self.config.mock_calls, [call.read_hdf5(path), call.write_hdf5()])
                else:
                    self.assertEqual(self.config.mock_calls, [])

                self.config.reset_mock()
                self.config.imflag = 1
                self.app.export_config(path)
                self.assertEqual(self.config.imflag, 0)
                self.view.export_gui_to_config.assert_called_with()
                expected = {
                    "conf.dat": [call.config_export(path)],
                    "states.hdf5": [call.write_hdf5(path)],
                    None: [],
                }
                self.assertEqual(self.config.mock_calls, expected[path])
        self.assertEqual(self.eng.update_history.call_count, 6)

    def test_open_file_updates_spectrum_limits_according_to_batch_mode(self):
        handlers = self.stub_handlers("export_config", "import_config", "makeplot1", "write_to_recent")
        for batchflag, skipengine in ((0, False), (1, False), (2, True)):
            with self.subTest(batchflag=batchflag):
                handlers.reset_mock()
                self.eng.open_file.reset_mock()
                self.view.reset_mock()
                self.config.batchflag = batchflag
                if skipengine:
                    self.app.on_open_file("data/spectrum.txt", skipengine=True)
                    handlers.export_config.assert_not_called()
                    self.eng.open_file.assert_not_called()
                else:
                    self.app.on_open_file("spectrum.txt", "data", refresh=True, clean=True)
                    handlers.export_config.assert_called_once_with()
                    self.eng.open_file.assert_called_once_with("spectrum.txt", "data", refresh=True, clean=True)
                    self.assertEqual(self.app.top_path, os.path.join("data", "spectrum.txt"))
                if batchflag != 1:
                    self.view.controls.ctlminmz.SetValue.assert_called_once_with("10.0")
                    self.view.controls.ctlmaxmz.SetValue.assert_called_once_with("12.0")
                else:
                    self.view.controls.ctlminmz.SetValue.assert_not_called()
                    self.view.controls.ctlmaxmz.SetValue.assert_not_called()
                self.assertEqual(handlers.makeplot1.call_args_list, [call(imfit=False)] if batchflag == 0 else [])
                handlers.import_config.assert_called_once_with()
                handlers.write_to_recent.assert_called_once_with()
                self.view.menu.update_recent.assert_called_once_with()
                self.view.SetStatusText.assert_has_calls([call("File: spectrum.txt", number=1),
                                                        call("Data Length: 3", number=2), call("Ready", number=5)],
                                                       any_order=True)

    def test_kernel_dialog_destroys_cancelled_rejected_and_accepted_dialogs(self):
        wx = self.gui.wx
        for result, path, expected in ((wx.ID_CANCEL, None, None), (wx.ID_OK, "state.zip", None),
                                       (wx.ID_OK, "kernel.txt", "kernel.txt")):
            with self.subTest(result=result, path=path), patch.object(wx, "FileDialog") as create:
                dialog = create.return_value
                dialog.ShowModal.return_value = result
                dialog.GetPath.return_value = path
                self.assertEqual(self.app.on_open_kernel(), expected)
                self.assertEqual(dialog.GetPath.call_count, int(result == wx.ID_OK))
                dialog.Destroy.assert_called_once_with()

    def test_save_state_dialog_defaults_and_cancellation(self):
        for original, path, default in (("sample.raw", None, "sample.zip"), ("", "chosen.zip", "unidec_state.zip")):
            with self.subTest(original=original):
                self.config.original_file = original
                with patch.object(self.gui.FileDialogs, "save_file_dialog", return_value=path) as dialog:
                    self.app.on_save_state()
                self.assertEqual(dialog.call_args.kwargs["default_file"], os.path.join("samples", default))
                self.assertEqual(self.eng.save_state.call_args_list, [call(path)] if path else [])
        self.app.on_save_state(filenew="direct.zip")
        self.eng.save_state.assert_called_with("direct.zip")
        self.view.SetStatusText.assert_has_calls([call("Saving", number=5), call("Saved", number=5)])

    def test_load_state_restores_only_available_results(self):
        handlers = self.stub_handlers("on_reset", "on_open_file", "after_unidec_run", "on_pick_peaks")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "state.zip"
            self.config.errorfile = Path(directory) / "errors.txt"
            self.config.peaksfile = Path(directory) / "peaks.txt"
            self.config.matchfile = Path(directory) / "matches.csv"
            self.config.procflag = 0
            with patch.object(self.gui.FileDialogs, "open_file_dialog", side_effect=[None, str(path)]):
                self.app.on_load_state()
                self.eng.load_state.assert_not_called()
                self.app.on_load_state()
            self.eng.load_state.assert_called_once_with(str(path))
            handlers.on_open_file.assert_called_once_with(path.name, directory, skipengine=True)
            handlers.after_unidec_run.assert_not_called()
            handlers.on_pick_peaks.assert_not_called()
            self.view.plot1.plotrefreshtop.assert_not_called()

            self.config.procflag = 1
            self.config.errorfile.touch()
            self.config.peaksfile.touch()
            self.config.matchfile.write_text("a,100\nb,200\n", encoding="utf-8")
            self.app.on_load_state(sentinel.event, filenew=str(path))
        np.testing.assert_array_equal(self.config.matchlist, [["a", "b"], ["100", "200"]])
        np.testing.assert_array_equal(self.view.plot1.plotrefreshtop.call_args.args[0], [10, 11, 12])
        handlers.after_unidec_run.assert_called_once_with()
        handlers.on_pick_peaks.assert_called_once_with(sentinel.event)
        self.view.SetStatusText.assert_called_with("Ready", number=5)

    def test_raw_open_cancels_or_routes_converted_path(self):
        handlers = self.stub_handlers("export_config", "on_open_file")
        self.eng.raw_process.side_effect = [(None, "output"), ("converted.txt", "output")]
        with patch.object(self.gui.FileDialogs, "open_single_dir_dialog", side_effect=[None, "input.raw"]):
            self.app.on_raw_open()
            self.eng.raw_process.assert_not_called()
            self.app.on_raw_open()
            handlers.on_open_file.assert_not_called()
        self.app.on_raw_open(dirname="other.raw")
        self.eng.raw_process.assert_has_calls(
            [call(os.path.abspath(path), True, binsize=None) for path in ("input.raw", "other.raw")]
        )
        handlers.on_open_file.assert_called_once_with("converted.txt", "output")
        handlers.export_config.assert_has_calls([call("conf.dat")] * 3)

    def test_agent_dispatch_queues_replies_and_workflow_stages(self):
        handlers = self.stub_handlers("on_dataprep_button", "on_unidec_button", "on_pick_peaks", "on_auto")
        self.app.agent_revision = 3
        complete = Mock()
        stages = ("process", "deconvolve", "pick_peaks", "all")
        with patch.object(self.gui.wx, "CallAfter") as queue:
            for stage in stages:
                self.app.dispatch_agent_command(stage, complete)
                queued = queue.call_args.args[0]
                complete.assert_not_called()
                queued()
                complete.assert_called_once_with({"ok": True, "stage": stage, "revision": 3})
                complete.reset_mock()
            self.app.dispatch_agent_request("run", {"stage": "all"})
            queue.call_args.args[0]()
        self.assertEqual(handlers.mock_calls, [
            call.on_dataprep_button(), call.on_unidec_button(), call.on_pick_peaks(), call.on_auto(), call.on_auto()
        ])

    def test_agent_dispatch_reports_validation_and_workflow_failures(self):
        handlers = self.stub_handlers("_get_agent_parameters", "_set_agent_parameters", "_run_agent_stage")
        handlers._get_agent_parameters.side_effect = ValueError("unknown parameter")
        handlers._set_agent_parameters.side_effect = ValueError("invalid value")
        handlers._run_agent_stage.side_effect = RuntimeError("could not process")
        cases = (
            ("run", {"stage": "wrong"}, "invalid_stage", "Unsupported GUI run stage: wrong"),
            ("get_parameters", {"names": ["wrong"]}, "invalid_parameters", "unknown parameter"),
            ("set_parameters", {"values": {"wrong": 1}}, "invalid_parameters", "invalid value"),
            ("run", {"stage": "process"}, "gui_command_failed", "could not process"),
            ("wrong", {}, "invalid_action", "Unsupported GUI action: wrong"),
        )
        with patch.object(self.gui.wx, "CallAfter", side_effect=lambda function: function()):
            for action, request, code, message in cases:
                with self.subTest(action=action, code=code):
                    complete = Mock()
                    self.app.dispatch_agent_request(action, request, complete)
                    complete.assert_called_once_with({"ok": False, "error": {"code": code, "message": message}})
        handlers._get_agent_parameters.assert_called_once_with(["wrong"])
        handlers._set_agent_parameters.assert_called_once_with({"wrong": 1})
        handlers._run_agent_stage.assert_called_once_with("process")

    def test_agent_parameters_read_controls_and_commit_validated_updates(self):
        from unidec.modules.unidecstructure import UniDecConfig

        config = self.eng.config = UniDecConfig()
        config.numit = 10
        self.app.agent_revision = 0
        self.view.controls.config = config
        complete = Mock()

        def export_controls():
            self.assertIsNot(self.view.controls.config, config)
            self.view.controls.config.numit = 20

        self.view.export_gui_to_config.side_effect = export_controls
        with patch.object(self.gui.wx, "CallAfter", side_effect=lambda function: function()):
            self.app.dispatch_agent_request("get_parameters", {"names": ["numit"]}, complete)
            reply = complete.call_args.args[0]
            self.assertEqual(reply["values"], {"numit": 20})
            self.assertIn("schema", reply)
            self.assertEqual(config.numit, 10)
            self.app.dispatch_agent_request("set_parameters", {"values": {"numit": 30}}, complete)
        self.assertEqual(complete.call_args.args[0], {"ok": True, "revision": 1, "values": {"numit": 30}})
        self.assertIs(self.view.controls.config, config)
        self.assertEqual(config.numit, 30)
        self.view.import_config_to_gui.assert_called_once_with()

        self.view.export_gui_to_config.side_effect = RuntimeError("control unavailable")
        with self.assertRaisesRegex(RuntimeError, "control unavailable"):
            self.app._visible_agent_config()
        self.assertIs(self.view.controls.config, config)

    def test_auto_workflow_and_loading_existing_results_in_order(self):
        handlers = self.stub_handlers("on_dataprep_button", "on_unidec_button", "on_pick_peaks", "after_unidec_run")
        handlers.attach_mock(self.eng.unidec_imports, "unidec_imports")
        self.app.on_auto(sentinel.event)
        self.app.on_load_everything()
        self.assertEqual(handlers.mock_calls, [
            call.on_dataprep_button(sentinel.event), call.on_unidec_button(sentinel.event),
            call.on_pick_peaks(sentinel.event), call.unidec_imports(everything=False),
            call.after_unidec_run(), call.on_pick_peaks(),
        ])

    def test_data_prep_refreshes_processed_spectrum(self):
        handlers = self.stub_handlers("export_config", "import_config", "makeplot1")
        self.eng.process_data.return_value = None
        self.app.on_dataprep_button()
        handlers.export_config.assert_called_once_with("conf.dat")
        self.eng.process_data.assert_called_once_with()
        self.eng.get_auto_peak_width.assert_called_once_with(set_it=False)
        handlers.import_config.assert_called_once_with()
        self.view.clear_all_plots.assert_called_once_with()
        handlers.makeplot1.assert_called_once_with(imfit=False, intthresh=True)
        self.view.SetStatusText.assert_called_with("Data Prep Done", number=5)

    def test_deconvolution_normalizes_raw_modes_and_displays_success_or_failure(self):
        handlers = self.stub_handlers("on_dataprep_button", "export_config", "after_unidec_run", "warn")
        handlers.on_dataprep_button.return_value = None
        self.config.rawflag, self.config.procflag, self.config.runtime = 2, 0, 0.5
        self.eng.run_unidec.return_value = 0
        self.eng.check_isomode.return_value = False
        self.app.on_unidec_button()
        self.assertEqual(self.config.rawflag, 0)
        self.assertEqual(handlers.mock_calls, [call.on_dataprep_button(), call.export_config("conf.dat"),
                                              call.after_unidec_run()])
        self.view.SetStatusText.assert_has_calls([call("UniDec Done 0.5s", number=5), call("", number=4)])

        handlers.reset_mock()
        self.config.rawflag, self.config.procflag = 3, 1
        self.eng.run_unidec.return_value = 4
        self.eng.check_isomode.return_value = True
        self.app.on_unidec_button()
        self.assertEqual(self.config.rawflag, 1)
        self.assertEqual(handlers.mock_calls, [call.export_config("conf.dat"), call.warn("Error 4")])
        self.view.SetStatusText.assert_has_calls([call("Error 4", number=5), call("Warning: Isotope Mode On!", number=4)])

    def test_post_deconvolution_plots_on_platform_specific_routes(self):
        handlers = self.stub_handlers("makeplot1", "makeplot2", "makeplot3", "makeplot5")
        self.config.error = 0.91
        for system in ("Linux", "Windows"):
            with self.subTest(system=system), patch.object(self.gui._thread, "start_new_thread") as thread:
                handlers.reset_mock()
                self.view.system = system
                self.app.after_unidec_run()
                if system == "Linux":
                    self.assertEqual(handlers.mock_calls, [call.makeplot1(1), call.makeplot2(1),
                                                          call.makeplot3(1), call.makeplot5(1)])
                    thread.assert_not_called()
                else:
                    self.assertEqual(handlers.mock_calls, [call.makeplot1(1), call.makeplot2(1)])
                    self.assertEqual(thread.call_args_list, [call(self.app.makeplot3, (1,)),
                                                             call(self.app.makeplot5, (1,))])
                self.view.SetStatusText.assert_called_with("R²: 0.91", number=3)
        self.assertEqual(self.view.plot4.clear_plot.call_count, 2)
        self.assertEqual(self.view.plot6.clear_plot.call_count, 2)
        self.assertEqual(self.view.peakpanel.clear_list.call_count, 2)

    def test_peak_picking_and_convolution_refresh_the_expected_plots(self):
        handlers = self.stub_handlers("export_config", "makeplot2", "makeplot4", "makeplot6", "on_score")
        self.config.batchflag = 0
        self.app.on_pick_peaks()
        self.eng.pick_peaks.assert_called_once_with(calc_dscore=False)
        self.view.peakpanel.add_data.assert_called_once_with(self.eng.pks)
        self.assertEqual(handlers.mock_calls, [call.export_config("conf.dat"), call.makeplot2(), call.makeplot6(),
                                              call.makeplot4(), call.on_score()])
        handlers.reset_mock()
        self.config.batchflag = 1
        self.app.on_pick_peaks()
        self.assertEqual(handlers.mock_calls, [call.export_config("conf.dat"), call.on_score()])
        handlers.reset_mock()
        self.app.on_plot_peaks()
        self.eng.convolve_peaks.assert_called_once_with()
        self.assertEqual(handlers.mock_calls, [call.export_config(None), call.makeplot4(), call.export_config("conf.dat")])
        self.view.SetStatusText.assert_called_with("Peak Plot Done", number=5)

    def test_failed_native_convolution_does_not_plot_old_peaks(self):
        handlers = self.stub_handlers("export_config", "makeplot4")
        self.eng.convolve_peaks.return_value = None
        self.app.on_plot_peaks()
        handlers.makeplot4.assert_not_called()
        self.view.plot4.clear_plot.assert_called_once_with()
        self.view.SetStatusText.assert_called_with("Peak convolution failed", number=5)

    def test_replot_and_peak_changes_use_the_correct_plots(self):
        self.app.makeplot1(intthresh=True, imfit=False)
        self.eng.makeplot1.assert_called_once_with(plot=self.view.plot1, intthresh=True, imfit=False)
        self.app.makeplot6(show="integral")
        self.eng.makeplot6.assert_called_once_with(plot=self.view.plot6, show="integral")
        handlers = self.stub_handlers("export_config", "makeplot1", "makeplot2", "makeplot3", "makeplot4",
                                      "makeplot5", "makeplot6")
        self.app.on_replot()
        self.assertEqual(handlers.mock_calls, [call.export_config("conf.dat"), call.makeplot1(), call.makeplot2(),
                                              call.makeplot3(), call.makeplot4(), call.makeplot5(), call.makeplot6()])
        handlers.reset_mock()
        self.app.on_autoformat()
        self.eng.pks.auto_format.assert_called_once_with()
        self.assertEqual(handlers.mock_calls, [call.makeplot2(1), call.makeplot4(1), call.makeplot6(1)])
        self.view.peakpanel.add_data.assert_called_once_with(self.eng.pks)

    def test_composite_sums_selected_sticks_and_handles_missing_reconstruction(self):
        selected = SimpleNamespace(ignore=0, stickdat=np.array([2, 3, 0]))
        ignored = SimpleNamespace(ignore=1, stickdat=np.array([9, 9, 9]))
        self.set_peaks(selected, ignored)
        with TemporaryDirectory() as directory:
            path = Path(directory) / "composite_spectrum.dat"
            self.config.output_file.return_value = path
            self.app.on_plot_composite()
            np.testing.assert_array_equal(np.loadtxt(path), [[10, 2], [11, 3], [12, 0]])
            np.testing.assert_array_equal(self.eng.pks.composite, [2, 3, 0])
            self.view.plot4.repaint.assert_called_once_with()
            selected.stickdat = np.array([])
            with patch("builtins.print") as message:
                self.app.on_plot_composite()
            message.assert_called_once_with("Need to hit Plot Peaks button first")
            self.assertEqual(self.view.plot4.repaint.call_count, 1)

    def test_offsets_and_charge_distribution_plot_engine_data(self):
        offsets, grid = np.array([-1, 0, 1]), np.arange(9).reshape(3, 3)
        self.eng.mass_grid_to_f_grid.return_value = offsets, grid
        self.app.on_plot_offsets()
        kwargs = self.view.plot5.contourplot.call_args.kwargs
        np.testing.assert_array_equal(kwargs["xvals"], [100, 110, 120])
        self.assertIs(kwargs["yvals"], offsets)
        self.assertIs(kwargs["zgrid"], grid)

        visible = SimpleNamespace(ignore=0, mass=2, height=5, color="r", marker="o")
        hidden = SimpleNamespace(ignore=1)
        self.eng.get_charge_peaks.return_value = np.array([[2, 5], [3, 6]])
        handlers = self.stub_handlers("export_config", "makeplot4", "makeplot6")
        self.app.on_charge_plot()
        self.view.plot2.plotadddot.assert_not_called()
        self.set_peaks(visible, hidden)
        self.app.on_charge_plot()
        self.view.plot2.plotadddot.assert_called_once_with(2, 5, "r", "o")
        self.view.peakpanel.add_data.assert_called_with(self.eng.pks, collab1="Charge")
        self.assertEqual(handlers.mock_calls[-3:], [call.export_config(None), call.makeplot4(0), call.makeplot6(0)])

    def test_integrate_writes_areas_and_tolerates_bar_chart_failure(self):
        self.set_peaks(SimpleNamespace(mass=100, integral=2, integralrange=[99, 101], color="r"),
                       SimpleNamespace(mass=120, integral=3, integralrange=[]))
        handlers = self.stub_handlers("export_config", "makeplot2", "makeplot6", "plot_integral")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "peak_areas.dat"
            self.config.output_file.return_value = path
            self.app.on_integrate(plot=False)
            np.testing.assert_array_equal(np.loadtxt(path), [[100, 2], [120, 3]])
            handlers.plot_integral.assert_not_called()
            self.app.on_integrate(filled=False)
            handlers.plot_integral.assert_called_once_with([99, 101], color="r", filled=False)
            handlers.makeplot6.assert_called_once_with(1, show="integral")
            handlers.makeplot6.side_effect = RuntimeError("chart not available")
            with patch("builtins.print") as message:
                self.app.on_integrate()
            self.assertEqual(message.call_args.args[0], "Didn't update bar chart")
        self.assertEqual(self.eng.autointegrate.call_count, 3)
        self.assertEqual(self.eng.normalize_peaks.call_count, 3)
        self.view.peakpanel.add_data.assert_called_with(self.eng.pks, show="integral")

    def test_color_plot_maps_integration_range_to_significant_charges(self):
        self.eng.data.ztab = [2, 3]
        self.config.peakplotthresh = 0.1
        self.config.adductmass = 1
        self.set_peaks(SimpleNamespace(integralrange=[19, 21], color="r", mztab=np.array([[11, 10], [8, 0.1]])),
                       SimpleNamespace(integralrange=[]))
        handlers = self.stub_handlers("on_integrate", "makeplot2", "plot_integral")
        for filled, method in ((False, self.view.plot4.plotadd), (True, self.view.plot4.filledplot)):
            with self.subTest(filled=filled):
                self.app.on_color_plot1d(filled=filled)
                handlers.plot_integral.assert_called_with([19, 21], color="r", filled=filled)
                method.assert_called_once()
                x, y, color = method.call_args.args
                np.testing.assert_array_equal(x, [11])
                np.testing.assert_array_equal(y, [2])
                self.assertEqual(color, "r")
        handlers.on_integrate.assert_has_calls([call(plot=False)] * 2)

    def test_smash_requires_control_and_preserves_points_at_zoom_edges(self):
        self.view.plot1.subplot1.get_xlim.return_value = (10, 12)
        self.config.infname = "input.dat"
        handlers = self.stub_handlers("export_config", "warn", "on_dataprep_button")
        with (
            patch.object(self.gui.wx, "GetKeyState", side_effect=[False, True, True]),
            patch.object(self.gui.ud, "dataexport") as export,
        ):
            self.app.on_smash()
            export.assert_not_called()
            self.config.intthresh = 0
            self.app.on_smash()
            self.view.plot1.plotadd.assert_not_called()
            self.config.intthresh = 0.25
            self.app.on_smash()
            self.assertEqual(export.call_count, 2)
            data, path = export.call_args.args
            self.assertEqual(path, "input.dat")
            np.testing.assert_array_equal(data[:, 1], [1, 0, 3])
        np.testing.assert_array_equal(self.view.plot1.plotadd.call_args.args[1], [0.25] * 3)
        self.view.plot1.add_legend.assert_called_once_with()
        handlers.warn.assert_called_with("Smashing peaks from 10 to 12\nReprocess data to undo")

        self.config.smashrange = [[10, 12]]
        self.app.on_full()
        self.view.controls.ctlminmz.SetValue.assert_called_once_with("10.0")
        self.view.controls.ctlmaxmz.SetValue.assert_called_once_with("12.0")
        self.assertEqual(self.config.smashrange, [])
        handlers.on_dataprep_button.assert_called_once_with()

    def test_waters_batch_handles_platform_cancellation_and_path_variants(self):
        self.config.system = "Linux"
        folders = [r"Local Disk (C:)\one.raw", r"Prefix C:\two.raw", " " * 15 + "three.raw"]
        with patch.object(self.gui.FileDialogs, "open_multiple_dir_dialog", side_effect=[None, folders]) as dialog:
            self.app.on_batch_raw()
            dialog.assert_not_called()
            self.config.system = "Windows"
            self.app.on_batch_raw()
            self.eng.raw_process.assert_not_called()
            self.app.on_batch_raw()
            self.app.on_batch_raw(dirs=[r"D:\four.raw"], clip=False)
        self.assertEqual(self.eng.raw_process.call_args_list, [
            call(r"C:\one.raw", False), call(r"C:\two.raw", False), call(r"C:\three.raw", False),
            call(r"D:\four.raw", False),
        ])

    def test_mass_tools_persists_complete_matches_and_discards_size_mismatch(self):
        from unidec.modules import masstools

        self.set_peaks(sentinel.peak)
        handlers = self.stub_handlers("export_config", "makeplot6")
        with TemporaryDirectory() as directory, patch.object(masstools, "MassSelection") as window:
            dialog = window.return_value
            self.config.matchfile = Path(directory) / "matches.csv"
            self.config.matchlist = [["sample"], ["100"], ["101"], ["1"]]
            dialog.ShowModal.return_value = self.gui.wx.ID_OK
            self.app.on_mass_tools()
            dialog.init_dialog.assert_called_once_with(self.config, self.eng.pks, massdat=self.eng.data.massdat)
            self.assertEqual(self.config.matchfile.read_text().splitlines(), ["sample,100,101,1"])
            self.view.peakpanel.add_data.assert_called_once_with(self.eng.pks)
            handlers.makeplot6.assert_called_once_with(1)

            self.config.matchlist = [["a", "b"], ["100", "200"], ["101", "201"], ["1", "1"]]
            self.app.on_mass_tools()
            self.assertEqual(self.config.matchlist, [])
            self.assertEqual(self.config.matchfile.read_text().splitlines(), ["sample,100,101,1"])

            self.config.matchlist = [["sample"], ["100"], ["101"], ["1"]]
            dialog.ShowModal.return_value = self.gui.wx.ID_CANCEL
            self.app.on_mass_tools()
            self.assertEqual(self.view.peakpanel.add_data.call_count, 1)

    def test_mass_tools_can_match_without_showing_and_refresh_simulated_peaks(self):
        from unidec.modules import masstools

        self.config.matchlist = []
        self.config.adductmass = 1.0
        self.eng.data.mzgrid = sentinel.mzgrid
        self.eng.pks.changed = 1
        handlers = self.stub_handlers("export_config", "makeplot2", "makeplot4", "makeplot6", "on_plot_peaks")
        with (
            patch.object(masstools, "MassSelection") as window,
            patch.object(self.gui.ud, "make_peaks_mztab", return_value=sentinel.mztab) as find,
            patch.object(self.gui.ud, "make_peaks_mztab_spectrum") as reconstruct,
        ):
            self.app.on_mass_tools(show=False)
        dialog = window.return_value
        dialog.ShowModal.assert_not_called()
        dialog.on_match_all.assert_called_once_with(0)
        dialog.on_close.assert_called_once_with(0)
        find.assert_called_once_with(sentinel.mzgrid, self.eng.pks, 1.0)
        reconstruct.assert_called_once_with(sentinel.mzgrid, self.eng.pks, self.eng.data.data2, sentinel.mztab)
        self.assertEqual(self.eng.pks.changed, 0)
        self.assertEqual(handlers.mock_calls, [call.makeplot2(), call.makeplot6(), call.makeplot4(),
                                              call.on_plot_peaks(0), call.export_config("conf.dat")])
        self.view.SetStatusText.assert_called_with("Match Done", number=5)

    def test_parameter_dialogs_receive_current_config_and_save_additional_settings(self):
        from unidec.modules import miscwindows

        handlers = self.stub_handlers("export_config")
        with (
            patch.object(miscwindows, "AdditionalParameters") as additional,
            patch.object(miscwindows, "FileNameDialog") as names,
        ):
            self.app.on_additional_parameters()
            self.app.on_file_name()
        for create in (additional, names):
            create.assert_called_once_with(self.view)
            create.return_value.initialize_interface.assert_called_once_with(self.config)
            create.return_value.ShowModal.assert_called_once_with()
        handlers.export_config.assert_called_once_with("conf.dat")

    def test_selecting_unidec_executable_updates_path_and_destroys_dialog(self):
        wx = self.gui.wx
        self.config.UniDecDir = "old"
        with patch.object(wx, "FileDialog") as create:
            dialog = create.return_value
            dialog.ShowModal.side_effect = [wx.ID_CANCEL, wx.ID_OK]
            dialog.GetFilename.return_value = "new.exe"
            dialog.GetDirectory.return_value = "new"
            self.app.on_unidec_path()
            dialog.GetFilename.assert_not_called()
            self.assertEqual(self.config.UniDecDir, "old")
            self.app.on_unidec_path()
        self.assertEqual(self.config.UniDecName, "new.exe")
        self.assertEqual(self.config.UniDecDir, "new")
        self.assertEqual(self.config.UniDecPath, os.path.join("new", "new.exe"))
        self.assertEqual(dialog.Destroy.call_count, 2)

    def test_calibration_applies_polynomial_or_default_and_preserves_data_after_invalid_input(self):
        from unidec.modules import miscwindows

        original = self.eng.data.rawdata.copy()
        for value, expected in (
            ("2 1", 2 * original[:, 0] + 1),
            ("None", self.gui.ud.cal_data(original.copy())[:, 0]),
            ("invalid", original[:, 0]),
        ):
            with self.subTest(value=value), patch.object(miscwindows, "SingleInputDialog") as create:
                self.eng.data.rawdata = original.copy()
                create.return_value.value = value
                self.app.on_calibrate()
                create.assert_called_once_with(self.view)
                create.return_value.ShowModal.assert_called_once_with()
                np.testing.assert_allclose(self.eng.data.rawdata[:, 0], expected)
                np.testing.assert_array_equal(self.eng.data.rawdata[:, 1], original[:, 1])

    def test_tool_windows_receive_live_data_and_settings(self):
        from unidec import DataCollector, ImportWizard
        from unidec.modules import Extract2D, GridDecon, MassDefects, fft_window

        data = self.eng.data
        for module, constructor, handler, args, kwargs in (
            (DataCollector, "DataCollector", self.app.on_data_collector, (None, "Data Collector"),
             dict(config=self.config, pks=self.eng.pks, directory=self.config.dirname)),
            (ImportWizard, "ImportWizard", self.app.on_import_wizard, (self.view,), dict(dir=self.config.UniDecDir)),
            (MassDefects, "MassDefectWindow", self.app.on_kendrick, (self.view, [data.massdat]),
             dict(config=self.config, pks=self.eng.pks, value=self.config.molig, directory=self.config.udir)),
            (Extract2D, "Extract2DPlot", self.app.on_2d_grid, (self.view, [data.massdat]),
             dict(config=self.config, params=self.config.gridparams)),
            (GridDecon, "GridDeconWindow", self.app.on_grid_decon, (self.view, data.data2), dict(config=self.config)),
            (fft_window, "FFTWindow", self.app.on_fft_window, (self.view, data.rawdata, self.config), {}),
        ):
            with self.subTest(window=constructor), patch.object(module, constructor) as create:
                handler(sentinel.event)
                create.assert_called_once_with(*args, **kwargs)
                if module is ImportWizard:
                    create.return_value.Show.assert_called_once_with()
                if module is Extract2D:
                    self.assertIs(self.config.gridparams, create.return_value.params)

    def test_native_charge_dialog_receives_mass_axis_and_unique_charges(self):
        from unidec.modules import nativez

        self.eng.data.mzgrid = np.array([[10, 2, 1], [10, 3, 3], [11, 2, 4]])
        self.eng.data.massgrid = sentinel.massgrid
        with patch.object(nativez, "NativeZ") as create:
            self.app.on_nativez_tools()
        create.assert_called_once_with(self.view)
        dialog = create.return_value
        mass, charges, grid, config, peaks = dialog.initialize_interface.call_args.args
        np.testing.assert_array_equal(mass, [100, 110, 120])
        np.testing.assert_array_equal(charges, [2, 3])
        self.assertEqual((grid, config, peaks), (sentinel.massgrid, self.config, self.eng.pks))
        dialog.ShowModal.assert_called_once_with()

    def test_mass_processing_and_center_of_mass_follow_config_and_plot_limits(self):
        handlers = self.stub_handlers("export_config", "makeplot2")
        self.app.on_mass_process()
        handlers.export_config.assert_called_once_with(None)
        self.eng.process_mass_data.assert_called_once_with()
        handlers.makeplot2.assert_called_once_with(0)

        self.eng.data.massdat = np.empty((0, 2))
        self.app.on_center_of_mass()
        self.eng.center_of_mass.assert_not_called()
        self.eng.data.massdat = np.array([[100, 1], [110, 3]])
        self.eng.center_of_mass.return_value = (107, 2)
        self.view.plot2.subplot1.get_xlim.return_value = (0.1, 0.11)
        self.view.plot2.kdnorm = 1000
        self.app.on_center_of_mass()
        np.testing.assert_array_equal(self.eng.center_of_mass.call_args.kwargs["limits"], [100, 110])
        self.view.plot2.addtext.assert_called_once_with("107", 107, 0.99 * 3)
        self.view.plot2.repaint.assert_called_once_with()

    def test_zero_charge_reopens_mass_spectrum_with_updated_bounds(self):
        handlers = self.stub_handlers("export_config", "import_config", "on_open_file")
        self.config.massdatfile = "mass.txt"
        self.app.on_zerocharge_mass()
        self.config.default_zero_charge.assert_called_once_with()
        self.assertEqual((self.config.minmz, self.config.maxmz), (100, 120))
        self.assertEqual(handlers.mock_calls, [call.export_config(), call.import_config(None),
                                              call.on_open_file("mass.txt", os.getcwd())])

    def test_mass_fit_scales_plot_and_exports_normalized_peak_areas(self):
        peaks = [SimpleNamespace(), SimpleNamespace()]
        self.set_peaks(*peaks)
        self.eng.fit_all_masses.return_value = np.array([2, 4, 6]), np.array([[100, 1, 2], [120, 1, 3]])
        handlers = self.stub_handlers("makeplot2")
        self.app.on_fit_masses(sentinel.event)
        fit = self.view.plot2.plotadd.call_args.args
        np.testing.assert_array_equal(fit[0], [100, 110, 120])
        np.testing.assert_array_equal(fit[1], [1, 2, 3])
        self.assertEqual(fit[2:], ("green", "Minimization"))
        self.assertEqual([peak.area for peak in peaks], ["0.40", "0.60"])
        self.eng.export_params.assert_has_calls([call(sentinel.event), call("PostFit")])
        handlers.makeplot2.assert_called_once_with(1)
        self.view.peakpanel.add_data.assert_called_once_with(self.eng.pks)

    def test_batch_modes_preserve_workflow_order_and_reset_batch_flag(self):
        handlers = self.stub_handlers("on_open_file", "on_dataprep_button", "on_unidec_button",
                                      "on_pick_peaks", "on_export_params")
        active_flags = []
        handlers.on_open_file.side_effect = lambda *args: active_flags.append(self.config.batchflag)
        handlers.on_dataprep_button.return_value = None
        handlers.on_unidec_button.return_value = 0
        with patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", side_effect=[None, ["data/b.txt"]]):
            self.app.on_batch()
            self.view.clear_all_plots.assert_not_called()
            self.assertEqual(self.config.batchflag, 0)
            self.app.on_batch(sentinel.event, batchfiles=["data/a.txt"])
            self.assertEqual(self.config.batchflag, 0)
            self.app.on_batch2(sentinel.event)
            self.assertEqual(self.config.batchflag, 0)
        self.assertEqual(active_flags, [1, 2])
        self.assertEqual(handlers.mock_calls, [
            action for name in ("a.txt", "b.txt") for action in (
                call.on_open_file(name, "data"), call.on_dataprep_button(sentinel.event),
                call.on_unidec_button(sentinel.event), call.on_pick_peaks(sentinel.event),
                call.on_export_params(sentinel.event),
            )
        ])

    def test_batch_continues_after_prep_and_native_failures_and_prints_unexpected_traceback(self):
        handlers = self.stub_handlers(
            "on_open_file", "export_config", "import_config", "makeplot1", "after_unidec_run",
            "on_pick_peaks", "on_export_params", "warn",
        )
        paths = ["unreadable.txt", "prep-error.txt", "native-error.txt", "unexpected.txt", "good.txt"]
        self.config.rawflag, self.config.procflag, self.config.runtime = 0, 1, .5
        handlers.on_open_file.side_effect = [OSError("unreadable"), None, None, None, None]
        self.eng.process_data.side_effect = [1, None, RuntimeError("unexpected bug"), None]
        self.eng.run_unidec.side_effect = [7, 0]

        with redirect_stdout(StringIO()) as output, redirect_stderr(StringIO()) as errors:
            self.app.on_batch(batchfiles=paths)

        for path in paths[:-1]:
            self.assertIn(f"Failed: {path}", output.getvalue())
        self.assertIn("UniDec exited with code 7", output.getvalue())
        self.assertIn("1 succeeded, 4 failed", output.getvalue())
        self.assertIn("Traceback (most recent call last)", errors.getvalue())
        self.assertIn("RuntimeError: unexpected bug", errors.getvalue())
        handlers.on_pick_peaks.assert_called_once_with(None)
        handlers.on_export_params.assert_called_once_with(None)
        handlers.warn.assert_not_called()
        self.assertEqual(self.config.batchflag, 0)

    def test_speedy_batch_requires_preprocessed_data_before_calling_native_binary(self):
        handlers = self.stub_handlers("export_config")
        with TemporaryDirectory() as directory:
            path = str(Path(directory) / "sample.txt")
            output = Path(directory) / "sample_unidecfiles"
            with (
                patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", side_effect=[None, [path], [path]]),
                patch.object(self.gui.run_binary, "unidec_call") as run,
            ):
                self.assertIsNone(self.app.on_super_batch())
                self.assertIs(self.app.on_super_batch(), False)
                run.assert_not_called()
                output.mkdir()
                self.assertIsNone(self.app.on_super_batch())
            self.assertEqual(self.config.outfname, str(output / "sample"))
        self.config.default_file_names.assert_called_once_with()
        handlers.export_config.assert_called_once_with("conf.dat")
        run.assert_called_once_with(self.config)

    def test_pdf_report_passes_available_plots_and_displays_write_result(self):
        from unidec.modules.isolated_packages import pdf_writer

        peak = SimpleNamespace(mass=100, height=2, textmarker="o", label="peak", color="r")
        self.set_peaks(peak)
        self.view.plot1 = SimpleNamespace(flag=True, figure=sentinel.spectrum, subplot1=sentinel.spectrum_axes)
        self.view.plot2 = SimpleNamespace(flag=True, figure=sentinel.mass)
        heatmap = SimpleNamespace(flag=True, figure=sentinel.heatmap)
        self.view.plots = [self.view.plot1, self.view.plot2, SimpleNamespace(flag=False), heatmap]
        self.config.output_file.return_value = "report.pdf"
        with patch.object(pdf_writer, "write_pdf_report", side_effect=[None, OSError("access denied")]) as write:
            self.app.on_pdf_report(sentinel.event)
            self.view.SetStatusText.assert_called_with("PDF Report Finished", number=5)
            self.view.plot1.flag = False
            self.view.plot2.flag = False
            self.app.on_pdf_report(sentinel.event)
            self.view.SetStatusText.assert_called_with("PDF Report Failed", number=5)
        self.assertEqual(self.config.output_file.call_args_list, [call("report.pdf")] * 2)
        self.assertEqual(write.call_args_list, [
            call("report.pdf", self.config, [peak], [sentinel.spectrum, sentinel.heatmap],
                 mass_figure=sentinel.mass, spectrum_axes=sentinel.spectrum_axes),
            call("report.pdf", self.config, [peak], [sentinel.heatmap], mass_figure=None, spectrum_axes=None),
        ])
        self.view.on_save_figure_pdf.assert_not_called()

    def test_pdf_peak_markers_match_plot4_and_leave_spectrum_unchanged(self):
        from matplotlib.figure import Figure
        from unidec.modules.isolated_packages.pdf_writer import _spectrum_markers

        axes = Figure().subplots()
        trace, = axes.plot([100, 102], [0.8, 0.2])
        limits = axes.get_xlim(), axes.get_ylim()
        active = SimpleNamespace(ignore=0, marker="v", color="tab:blue",
                                 mztab=[[100, 4], [102, 1]], mztab2=[[100, 0.8], [102, 0.2]])
        ignored = SimpleNamespace(ignore=1)
        missing_assignments = SimpleNamespace(ignore=0, mztab=[], mztab2=[])
        with self.assertRaisesRegex(OSError, "write failed"):
            with _spectrum_markers(axes, [active, ignored, missing_assignments], 0.5):
                spectrum, marker = axes.lines
                self.assertIs(spectrum, trace)
                np.testing.assert_array_equal(marker.get_xdata(), [100])
                np.testing.assert_array_equal(marker.get_ydata(), [0.8])
                self.assertEqual((marker.get_marker(), marker.get_color()), ("v", "tab:blue"))
                raise OSError("write failed")
        self.assertEqual(list(axes.lines), [trace])
        self.assertEqual((axes.get_xlim(), axes.get_ylim()), limits)

    def test_charge_labels_skip_ignored_or_incomplete_peaks_and_use_adduct_sign(self):
        self.config.startz, self.config.endz = 8, 9
        visible = SimpleNamespace(ignore=0, mass=90, mztab=[[10.25, 1], [11.25, 3]],
                                  mztab2=[[10.25, 4], [11.25, 5]], color="r")
        self.set_peaks(visible, SimpleNamespace(ignore=1),
                       SimpleNamespace(ignore=0, mztab=[], mztab2=visible.mztab2),
                       SimpleNamespace(ignore=0, mztab=visible.mztab, mztab2=[]))
        for adduct, sign in ((1.0, "+"), (-1.0, "-")):
            with self.subTest(adduct=adduct):
                self.config.adductmass = adduct
                self.view.plot4.reset_mock()
                self.app.on_label_max_charge_states(None)
                self.view.plot4.addtext.assert_called_once_with(sign + "9", 11.25, 5 + 0.075 * 3,
                                                                vlines=False, color="r")
                self.view.plot4.addtext.reset_mock()
                self.app.on_label_avg_charge_states(None)
                self.assertEqual(visible.avgcharge, 8.75)
                self.view.plot4.addtext.assert_called_once_with(sign + "8.75", (90 + adduct * 8.75) / 8.75,
                                                                3.07, vlines=True, color="r")
                self.view.peakpanel.add_data.assert_called_with(self.eng.pks, show="avgcharge")

    def test_isotope_distribution_scales_visible_peak_and_can_be_removed(self):
        from unidec.modules import isotopetools

        self.set_peaks(SimpleNamespace(ignore=0, mass=100, height=6, color="r"), SimpleNamespace(ignore=1))
        distribution = np.array([[100., 0.25], [101., 0.5]])
        with patch.object(isotopetools, "calc_averagine_isotope_dist", return_value=distribution) as calculate:
            self.app.on_plot_isotope_distribution()
        calculate.assert_called_once_with(100)
        plotted = self.view.plot2.plotadd.call_args
        np.testing.assert_array_equal(plotted.args[0], [100, 101])
        np.testing.assert_array_equal(plotted.args[1], [3, 6])
        self.assertEqual(plotted.kwargs, {"colval": "r"})
        handlers = self.stub_handlers("makeplot1")
        self.app.on_remove_isodists()
        self.eng.remove_isodists.assert_called_once_with()
        handlers.makeplot1.assert_called_once_with()

    def test_score_panel_filters_refreshes_and_labels_peaks(self):
        from unidec.modules.isolated_packages import score_window

        self.set_peaks(SimpleNamespace(mass=100, height=2, dscore=0.746))
        handlers = self.stub_handlers("on_filter_peaks", "makeplot2", "makeplot4", "makeplot6")
        with patch.object(score_window, "ScoreFrame") as frame:
            self.app.on_score2(sentinel.event)
        self.assertEqual(handlers.mock_calls, [call.on_filter_peaks(sentinel.event), call.makeplot2(),
                                              call.makeplot4(), call.makeplot6()])
        self.eng.dscore.assert_called_once_with()
        frame.assert_called_once_with(self.view)
        frame.return_value.populate.assert_called_once_with(self.eng.pks)
        self.view.peakpanel.add_data.assert_called_once_with(self.eng.pks, show="dscore")
        self.view.SetStatusText.assert_called_with("UniScore: 87.65", number=3)
        self.app.on_score_label()
        self.view.plot2.addtext.assert_called_once_with("75", 100, 2 + 0.08 * 3, vlines=False)

    def test_config_history_and_report_export_routes(self):
        history = Mock()
        history.attach_mock(self.view.export_gui_to_config, "export")
        history.attach_mock(self.eng.undo, "undo")
        history.attach_mock(self.eng.redo, "redo")
        history.attach_mock(self.view.import_config_to_gui, "import_config")
        self.app.on_undo()
        self.app.on_redo()
        self.assertEqual(history.mock_calls, [call.export(), call.undo(), call.import_config(),
                                             call.export(), call.redo(), call.import_config()])

        self.app.on_write_hdf5()
        self.eng.write_hdf5.assert_called_once_with()
        self.app.on_gen_html_report()
        self.eng.gen_html_report.assert_called_once_with(plots=[
            [self.view.plot4, self.view.plot2], [self.view.plot3, self.view.plot6], [self.view.plot5, self.view.plot1],
        ])
        self.assertIsNone(self.app.on_left_click(10, 2))
