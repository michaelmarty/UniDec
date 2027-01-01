"""Exercise UniChrom project actions at the file, engine, and window boundaries."""

import os
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch

import numpy as np


@unittest.skipUnless(find_spec("wx"), "wxPython is not installed")
class TestUniChromPresenter(unittest.TestCase):
    def setUp(self):
        from unidec import UniChrom

        self.module = UniChrom
        self.app = UniChrom.ChromApp.__new__(UniChrom.ChromApp)
        self.app.eng = self.eng = create_autospec(UniChrom.ChromEngine, instance=True, config=Mock(), data=Mock(), pks=Mock())
        self.app.view = self.view = Mock()
        self.eng.config.hdf_file = "project.hdf5"
        self.eng.dia_ptcr = None
        self.eng.filename = "sample.raw"
        self.app.infile = None
        printer = patch("builtins.print")
        self.output = printer.start()
        self.addCleanup(printer.stop)

    def stub(self, *names):
        handlers = Mock()
        for name in names:
            setattr(self.app, name, getattr(handlers, name))
        return handlers

    def test_startup_loads_requested_path_and_initializes_recents(self):
        handlers = self.stub("import_config", "read_recent", "cleanup_recent_file", "open_file")
        handlers.read_recent.return_value = ["project.hdf5"]
        with (
            patch.object(self.module.MetaUniDecBase, "__init__") as base,
            patch.object(self.module, "ChromEngine", return_value=self.eng),
            patch.object(self.module, "ChromWindow", return_value=self.view) as window,
        ):
            self.app.__init__(ignore_args=True)
            base.assert_called_once_with(self.app, ignore_args=True)
            window.assert_called_once_with(self.app, "UniChrom", self.eng.config)
            handlers.open_file.assert_not_called()
            self.assertIsNone(self.app.outputfile)
            self.assertIsNone(self.app.scans)
            self.assertIsNone(self.app.export_fname)
            self.assertTrue(self.app.chrommode)
            self.app.infile = "sample.raw"
            self.app.init()
        handlers.cleanup_recent_file.assert_called_with(["project.hdf5"])
        self.view.menu.update_recent.assert_called_with()
        handlers.open_file.assert_called_once_with("sample.raw")

    def test_file_and_project_dialogs_accept_or_cancel(self):
        handlers = self.stub("open_file", "open_hdf5_file")
        for method, destination, pattern in (
            (self.app.on_open, handlers.open_file, "*.*"),
            (self.app.on_open_hdf5, handlers.open_hdf5_file, "*.hdf5*"),
        ):
            dialog = Mock()
            dialog.GetPath.return_value = "selected.hdf5"
            dialog.ShowModal.side_effect = [self.module.wx.ID_CANCEL, self.module.wx.ID_OK]
            with patch.object(self.module.wx, "FileDialog", return_value=dialog) as factory:
                method()
                destination.assert_not_called()
                method()
            factory.assert_called_with(self.view, "Choose an MS data file", "", "", pattern)
            destination.assert_called_once_with("selected.hdf5")
            self.assertEqual(dialog.Destroy.call_count, 2)
        handlers.open_file.reset_mock()
        with patch.object(self.module.FileDialogs, "open_single_dir_dialog",
                          side_effect=[None, "other.txt", "sample.raw"]):
            for _ in range(3):
                self.app.on_open_dir()
        handlers.open_file.assert_called_once_with("sample.raw")

    def test_open_project_routes_raw_batch_dia_and_already_loaded_inputs(self):
        handlers = self.stub("get_from_gui", "load_to_gui", "makeplotc", "update_hdf5", "write_to_recent")
        with TemporaryDirectory() as directory:
            raw = Path(directory, "sample.raw")
            raw.mkdir()
            project = Path(directory, "project.hdf5")
            project.touch()
            self.app.open_file(str(raw / "missing"))
            self.eng.open_chrom.assert_not_called()
            handlers.write_to_recent.assert_not_called()

            self.eng.open_chrom.return_value = True
            self.app.open_file(str(raw), refresh=True)
            self.eng.open_chrom.assert_called_once_with(str(raw), refresh=True, carry_config=True)
            self.view.controls.export_gui_to_config.assert_called_once_with()
            handlers.get_from_gui.assert_called_once_with()
            handlers.update_hdf5.assert_called_once_with()
            self.assertEqual(self.app.top_path, str(raw))

            handlers.update_hdf5.reset_mock()
            self.eng.open_chrom.return_value = False
            self.app.open_file(str(raw))
            self.app.open_file(str(raw), batch=True)
            self.eng.open_chrom.assert_called_with(str(raw), refresh=False, carry_config=False)
            handlers.update_hdf5.assert_not_called()

            self.eng.dia_ptcr = Mock()
            self.app.open_file(str(raw), batch=True)
            handlers.update_hdf5.assert_called_once_with(export=False)
            self.eng.dia_ptcr = None

            self.eng.open_chrom.reset_mock()
            handlers.update_hdf5.reset_mock()
            self.eng.open_hdf5_file.side_effect = [(False, None), (True, str(project))]
            self.app.open_hdf5_file(str(project))
            handlers.update_hdf5.assert_not_called()
            self.app.open_hdf5_file(str(project))
            self.eng.open_chrom.assert_not_called()
            handlers.update_hdf5.assert_called_once_with()
            handlers.write_to_recent.assert_called_with("project.hdf5")
            self.view.SetStatusText.assert_called_with("sample.raw", number=0)

    def test_refresh_restores_full_or_specific_selection(self):
        handlers = self.stub("open_file", "select_all", "on_selection")
        path = os.path.join("samples", "test.raw")
        self.app.on_open_file("test.raw", "samples", time_range=(2, 4))
        handlers.open_file.assert_called_once_with(path, refresh=False)
        handlers.on_selection.assert_not_called()
        handlers.select_all.assert_not_called()
        self.app.on_open_file("test.raw", "samples", refresh=True)
        handlers.select_all.assert_called_once_with()
        self.app.on_open_file("test.raw", "samples", time_range=(2, 4), refresh=True)
        handlers.open_file.assert_called_with(path, refresh=True)
        handlers.on_selection.assert_called_once_with(2, 4)

    def test_batch_uses_saved_ranges_or_dia_scan_groups_and_continues_after_error(self):
        handlers = self.stub("get_from_gui", "open_file", "on_list_add", "on_scanpart", "on_auto")
        self.eng.get_times.return_value = ([1, 3], [2, 4])
        self.eng.should_import_dia_ptcr.side_effect = lambda path: path.endswith(".tsv")
        with patch.object(self.module.dia_ptcr, "project_path", return_value="dia.hdf5"):
            self.app.batch_run(None)
            self.eng.config.write_hdf5.assert_not_called()
            handlers.open_file.side_effect = [ValueError("invalid source"), None, None]
            self.app.batch_run(["bad.raw", "next.raw", "dia.tsv"])
            self.assertEqual(self.eng.config.write_hdf5.call_args_list,
                             [call("bad.hdf5"), call("next.hdf5"), call("dia.hdf5")])
            handlers.on_list_add.assert_called_once_with([1, 3], [2, 4])
            handlers.on_scanpart.assert_called_once_with()
            self.assertEqual(handlers.on_auto.call_count, 2)
            self.output.assert_any_call("Error with file:", "bad.raw")

            self.eng.dia_ptcr = Mock()
            self.eng.get_times.reset_mock()
            handlers.open_file.reset_mock(side_effect=True)
            self.app.batch_run(["skip.raw", "dia.tsv"])
            self.eng.get_times.assert_not_called()
            handlers.open_file.assert_called_once_with("dia.tsv", batch=True)
            self.output.assert_any_call("Time selections are required to batch process:", "skip.raw")

    def test_batch_dialogs_forward_paths_and_cancellation(self):
        handlers = self.stub("batch_run")
        with (
            patch.object(self.module.FileDialogs, "open_multiple_files_dialog", return_value=["sample.raw"]),
            patch.object(self.module.FileDialogs, "open_multiple_dir_dialog", return_value=None),
        ):
            self.app.on_batch_chrom1()
            self.app.on_batch_chrom_dirs()
        self.assertEqual(handlers.batch_run.call_args_list, [call(["sample.raw"]), call(None)])

    def test_config_transfer_preserves_scan_window_and_switches_dia_controls(self):
        controls = [Mock(), self.view.ctlscan, Mock()]
        self.view.window_controls = controls
        with patch.object(self.module, "save_parameter_controls") as save:
            self.app.get_from_gui()
        save.assert_called_once_with((self.eng.config, controls))
        for dia, label in ((None, "Partition in Scan Steps of:"), (Mock(), "Group by Isolation Setpoint")):
            self.eng.dia_ptcr = dia
            self.app.load_to_gui()
            self.view.manual_add_button.Enable.assert_called_with(dia is None)
            self.view.ctltmax.Enable.assert_called_with(dia is None)
            self.view.scanpartbutton.SetLabel.assert_called_with(label)
        self.view.ctlscan.load.assert_not_called()
        self.assertEqual(controls[0].load.call_args_list, [call(self.eng.config)] * 2)

    def test_selection_plots_average_or_clears_stale_plot(self):
        self.eng.axis_label = "Time"
        self.eng.scans = [10, 20, 1.25, 2.5]
        self.eng.mzdata = np.array([[100., 2.]])
        self.eng.procdata = np.array([[100., 1.]])
        self.eng.get_data_from_times.side_effect = [None, self.eng.mzdata, self.eng.mzdata, self.eng.mzdata]
        handlers = self.stub("makeplot4")

        self.assertIsNone(self.app.on_selection(1, 2))
        self.view.plotm.clear_plot.assert_called_once_with()
        self.view.SetStatusText.assert_any_call("Select one window or choose a spectrum from the list", number=1)
        self.app.on_selection_event(SimpleNamespace(smin=1.25, smax=2.5))
        self.eng.get_data_from_times.assert_called_with(1.25, 2.5)
        self.view.SetStatusText.assert_any_call("Time  1.25 to 2.50", number=1)
        self.view.SetStatusText.assert_any_call("Scans: 10 to 20", number=2)
        self.assertIs(handlers.makeplot4.call_args.kwargs["data"], self.eng.procdata)

        handlers.makeplot4.reset_mock()
        self.assertIs(self.app.on_selection(1, 2, plot=False), self.eng.mzdata)
        handlers.makeplot4.assert_not_called()
        self.eng.procdata = None
        handlers.makeplot4.side_effect = IndexError("empty plot")
        self.app.select_all()
        self.eng.get_data_from_times.assert_called_with(0, 100000000000000)
        self.assertIs(handlers.makeplot4.call_args.kwargs["data"], self.eng.mzdata)
        self.output.assert_any_call("Error Plotting Scans")

    def test_list_selection_uses_saved_dia_spectrum_or_chromatogram_times(self):
        raw = np.array([[100., 2.]])
        self.eng.data.spectra = [SimpleNamespace(
            rawdata=raw, var1=420.,
            attrs=dict(scan_numbers=[2, 4], scanstart=2, scanend=4, timestart=1.5, timeend=3.),
        )]
        self.eng.axis_label = "Isolation Setpoint"
        handlers = self.stub("plot_single_mz", "on_selection")
        self.eng.dia_ptcr = Mock()
        self.app.make_selection()
        self.assertIs(self.eng.mzdata, raw)
        self.assertIsNone(self.eng.procdata)
        self.view.SetStatusText.assert_any_call("Isolation Setpoint  420.00", number=1)
        self.view.SetStatusText.assert_any_call("Scans averaged  2", number=2)
        handlers.plot_single_mz.assert_called_once_with()
        handlers.on_selection.assert_not_called()
        self.eng.dia_ptcr = None
        self.app.make_selection(0)
        handlers.on_selection.assert_called_once_with(1.5, 3.)

    def test_open_unidec_exports_spectrum_and_independent_1d_config(self):
        from unidec import GUniDec
        from unidec.modules.unidecstructure import UniDecConfig

        raw = np.array([[100., 2.], [101., 4.]])
        self.eng.data.spectra = [SimpleNamespace(rawdata=raw)]
        self.eng.config = config = UniDecConfig()
        config.initialize()
        config.imflag, config.cdmsflag, config.filetype, config.rawflag = 1, 1, 1, 3
        with TemporaryDirectory() as directory:
            config.udir = str(Path(directory, "project_files"))
            with patch.object(GUniDec, "UniDecApp") as launcher:
                for filename, stem in (("sample.raw", "sample"), (None, "unichrom")):
                    self.eng.filename = filename
                    app = self.app.on_open_ud(0)
                    path = Path(config.udir, stem + "_spectrum_1.txt")
                    launcher.assert_called_with(path=str(path))
                    self.assertIs(app, launcher.return_value)
                    app.start.assert_called_with()
                    np.testing.assert_array_equal(np.loadtxt(path), raw)
                    exported = UniDecConfig()
                    exported.initialize()
                    exported.config_import(str(path.parent / (path.stem + "_unidecfiles") / "conf.dat"))
                    self.assertEqual((exported.imflag, exported.cdmsflag, exported.filetype, exported.rawflag),
                                     (0, 0, 0, 1))
        self.assertEqual((config.imflag, config.cdmsflag, config.filetype, config.rawflag), (1, 1, 1, 3))

    def test_actions_edit_spectra_and_refresh_project(self):
        handlers = self.stub("get_from_gui", "update_hdf5")
        for action, operation, args, saves in (
            (self.app.on_clear_spectra, self.eng.data.clear, (), False),
            (self.app.on_manual_add, self.eng.add_manual_selection, (), False),
            (self.app.on_list_add, self.eng.add_list_times, ([1], [2]), True),
            (self.app.on_timepart, self.eng.add_regular_times, (), True),
            (self.app.on_chrom_peaks, self.eng.add_chrom_peaks, (), True),
            (self.app.on_sliding_window, self.eng.add_sliding_window, (), True),
            (self.app.on_scanpart, self.eng.add_regular_scans, (), True),
        ):
            with self.subTest(action=action.__name__):
                handlers.reset_mock()
                action(*args)
                operation.assert_called_once_with(*args)
                handlers.update_hdf5.assert_called_once_with()
                self.assertEqual(handlers.get_from_gui.call_count, int(saves))

    def test_update_hdf5_repopulates_list_even_when_peak_width_unavailable(self):
        handlers = self.stub("import_config", "on_replot", "on_auto_peak_width")
        handlers.on_auto_peak_width.side_effect = [None, ValueError("no peak")]
        self.app.update_hdf5()
        self.app.update_hdf5(export=False)
        self.assertEqual(self.eng.reset_vars.call_args_list, [call(True), call(False)])
        self.assertEqual(self.view.ypanel.list.populate.call_args_list, [call(self.eng.data)] * 2)
        self.assertEqual(handlers.import_config.call_count, 2)
        self.assertEqual(handlers.on_replot.call_count, 2)
        self.assertEqual(handlers.on_auto_peak_width.call_args_list, [call(set=False)] * 2)

    def test_peak_and_replot_actions_update_expected_plots_and_score(self):
        handlers = self.stub("makeplot2_mud", "makeplot7", "plot_sums", "export_config",
                             "makeplot1", "plot_chrom_shading")
        with patch.object(self.module.MetaUniDecBase, "on_pick_peaks") as pick:
            self.eng.config.calc_unichrom_scores = False
            self.app.on_pick_peaks()
            self.view.SetStatusText.assert_not_called()
            self.eng.config.calc_unichrom_scores = True
            self.eng.pks.uniscore = 0.87654
            self.app.on_pick_peaks()
        self.assertEqual(pick.call_args_list, [call(None), call(None)])
        self.view.SetStatusText.assert_called_once_with("UniScore: 87.65", number=3)
        self.app.peak_plots()
        self.app.on_delete()
        self.assertEqual(handlers.method_calls, [call.makeplot2_mud(), call.makeplot7(), call.plot_sums()] * 2)
        handlers.reset_mock()
        self.app.on_replot()
        self.assertEqual(handlers.method_calls,
                         [call.export_config(), call.makeplot1(), call.makeplot2_mud(), call.plot_chrom_shading()])
        self.assertIsNone(self.app.quick_auto())

    def test_chromatogram_switch_shades_active_time_or_dia_ranges(self):
        chrom = np.array([[1., 3.], [2., 9.]])
        self.eng.get_selected_chromatogram.return_value = (chrom, "BPC")
        self.eng.axis_label = "Time"
        self.eng.data.spectra = [
            SimpleNamespace(ignore=1),
            SimpleNamespace(ignore=0, color="blue", attrs=dict(timestart=1.25, timeend=1.75), var1=420., var2=8.),
        ]
        self.view.ctlchromatogram.GetSelection.return_value = 1
        self.eng.ticdat = None
        self.app.on_chromatogram_type()
        self.assertEqual(self.eng.config.chromatogram_type, 1)
        self.view.plotc.plotrefreshtop.assert_not_called()
        self.eng.ticdat = chrom
        self.app.on_chromatogram_type()
        args, kwargs = self.view.plotc.plotrefreshtop.call_args
        np.testing.assert_array_equal(args[0], chrom[:, 0])
        np.testing.assert_array_equal(args[1], chrom[:, 1])
        self.assertEqual(kwargs, dict(title="BPC", xlabel="Time", ylabel="Intensity", zoom="fixed_span"))
        self.eng.dia_ptcr = Mock()
        self.app.plot_chrom_shading()
        self.assertEqual(self.view.plotc.add_rect.call_args_list, [
            call(1.25, 3., .5, 6., facecolor="blue", edgecolor="blue", nopaint=True),
            call(416., 3., 8., 6., facecolor="blue", edgecolor="blue", nopaint=True),
        ])
        self.assertEqual(self.view.plotc.repaint.call_count, 2)
