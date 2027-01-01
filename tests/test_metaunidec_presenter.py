"""Test MetaUniDec presenter behavior at the engine and wx window boundaries."""

import importlib.util
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch, sentinel

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("wx"), "wxPython is not installed")
class TestMetaUniDecPresenter(unittest.TestCase):
    def test_canceled_number_dialogs_return_before_import_or_plotting(self):
        gui = self.gui
        for method, count in (("on_import_mzml", 1), ("on_import_mzml_scans", 1),
                              ("on_import_multiple_times", 3), ("on_import_multiple_scans", 3),
                              ("on_animate_2d", 1)):
            for canceled in range(count):
                with self.subTest(method=method, canceled=canceled):
                    app = self.app
                    app.eng.outpath = None
                    app.eng.should_import_dia_ptcr.return_value = False
                    app.eng.import_mzml.reset_mock()
                    app.eng.sum_masses.reset_mock()
                    dialogs = [Mock(value="1", ShowModal=Mock(return_value=gui.wx.ID_OK))
                               for _ in range(canceled)]
                    dialogs.append(Mock(value=None, ShowModal=Mock(return_value=gui.wx.ID_CANCEL)))
                    with patch.object(gui.FileDialogs, "open_multiple_files_dialog", return_value=["one.mzML"]), \
                            patch.object(gui.miscwindows, "SingleInputDialog", side_effect=dialogs), \
                            patch("builtins.print") as output:
                        getattr(app, method)(None)
                    app.eng.import_mzml.assert_not_called()
                    app.eng.sum_masses.assert_not_called()
                    output.assert_not_called()

    @classmethod
    def setUpClass(cls):
        from unidec import MetaUniDec

        cls.gui = MetaUniDec

    def setUp(self):
        self.app = self.gui.UniDecApp.__new__(self.gui.UniDecApp)
        self.app.view = self.view = Mock()
        from unidec.metaunidec.mudeng import MetaUniDec

        self.app.eng = self.eng = create_autospec(MetaUniDec, instance=True)
        self.eng.config = self.config = Mock(
            datanorm=0, separation=2., crossover=10, numtot=1,
            exchoice=0, exnorm=1, meta_fast=False, hdf_file="sample.hdf5", dirname="samples",
        )
        self.eng.data = self.data = Mock(v1name="Time", v2name="Dose", filename="sample.hdf5")
        self.xy = np.array([[100., 4.], [110., 8.]])
        self.mass = np.array([[1000., 5.], [1100., 10.]])
        self.data.spectra = [
            SimpleNamespace(name=f"spectrum {i}", index=i, color=color, ignore=0,
                            data2=self.xy.copy(), rawdata=self.xy.copy(), massdat=self.mass.copy(),
                            zdata=np.array([[3., 2.], [4., 6.]]), ztab=np.array([3, 4]),
                            massgrid=np.array([1., 2., 3., 4.]), mzgrid=np.array([1., 2., 3., 4.]))
            for i, color in enumerate(("red", "blue", "green"))
        ]
        self.data.get_spectra.return_value = self.data.spectra
        self.data.get_bool.return_value = np.array([True, False, True])
        self.data.get_max_data2.return_value = 8.
        self.data.data2 = self.xy
        self.data.massdat = self.mass
        self.data.mzdat = self.xy
        self.data.var1 = ["1", "2", "3"]
        self.data.var2 = ["4", "5", "6"]
        self.data.mzgrid = np.array([self.xy, self.xy * 2, self.xy * 3])
        self.data.massgrid = np.array([self.mass, self.mass * 2, self.mass * 3])
        self.data.exgrid = np.array([[2., 4., 8.], [1., 3., 5.]])
        self.eng.pks = Mock(plen=2, uniscore=0.8765, peaks=[
            SimpleNamespace(ignore=0, height=5., mass=1000., color="red", marker="o", label="A", extracts=[2.]),
            SimpleNamespace(ignore=1, height=4., mass=1100., color="blue", marker="s", label="B", extracts=[1., 3.]),
        ])
        self.eng.pks.get_bool.return_value = np.array([True, False])
        self.view.extractlabels = ["Intensity"]

    def stub_handlers(self, *names):
        handlers = Mock()
        for name in names:
            setattr(self.app, name, getattr(handlers, name))
        return handlers

    def test_startup_loads_recent_projects_and_optional_input(self):
        from unidec.metaunidec import mudeng, mudview

        app_type = self.gui.UniDecApp
        with (
            patch.object(self.gui.UniDecPres, "__init__", lambda app, infile: setattr(app, "infile", infile)),
            patch.object(mudeng, "MetaUniDec", return_value=self.eng),
            patch.object(mudview, "Mainwindow", return_value=self.view) as window,
            patch.object(app_type, "read_recent", return_value=["old.hdf5"]),
            patch.object(app_type, "cleanup_recent_file") as cleanup,
            patch.object(app_type, "open_file") as open_file,
        ):
            for infile in (None, "start.hdf5"):
                with self.subTest(infile=infile):
                    app = app_type(infile)
                    window.assert_called_with(app, "MetaUniDec", self.config)
                    cleanup.assert_called_with(["old.hdf5"])
                    self.assertFalse(app.chrommode)
                    self.assertEqual(app.recent_files, ["old.hdf5"])
            open_file.assert_called_once_with("start.hdf5")
            self.assertEqual(self.view.menu.update_recent.call_count, 2)


    def test_processed_spectra_use_intensity_scaled_offsets_and_subsampling(self):
        self.app.makeplot1()
        plot = self.view.plot1
        np.testing.assert_array_equal(plot.plotrefreshtop.call_args.args[1], [4, 8])
        np.testing.assert_array_equal(plot.plotadd.call_args_list[0].args[1], [-12, -8])
        self.view.SetStatusText.assert_called_with("Data Length: 2", number=2)

        self.config.datanorm = 1
        self.config.crossover = 2
        plot.reset_mock()
        self.app.makeplot1()
        plot.plotadd.assert_not_called()
        self.view.SetStatusText.assert_any_call("Displaying subset of data", number=2)

        self.config.crossover = "invalid"
        self.data.data2 = None
        plot.reset_mock()
        self.app.makeplot1()
        np.testing.assert_array_equal(plot.plotadd.call_args_list[0].args[1], [2, 6])
        plot.repaint.assert_called_once_with()

    def test_mass_stack_skips_empty_spectra_and_refreshes_uninitialized_plot(self):
        charge = self.stub_handlers("makeplot9")
        self.app.chrommode = False
        plot = self.view.plot2
        plot.flag = True
        self.data.spectra[1].massdat = np.empty((0, 2))
        self.app.makeplot2_mud()
        self.assertEqual(plot.plotrefreshtop.call_args.kwargs["label"], "spectrum 0")
        np.testing.assert_array_equal(plot.plotadd.call_args.args[1], [-27, -22])
        charge.makeplot9.assert_called_once_with()

        self.app.chrommode = True
        self.config.datanorm = 1
        plot.flag = False
        plot.reset_mock()
        self.app.makeplot2_mud()
        self.assertEqual(plot.plotrefreshtop.call_args.kwargs["label"], "spectrum 2")
        plot.plotadd.assert_not_called()
        charge.makeplot9.assert_called_once_with()

        self.app.chrommode = False
        self.config.crossover = 2
        charge.makeplot9.side_effect = RuntimeError("missing charge grid")
        plot.reset_mock()
        self.app.makeplot2_mud()
        plot.plotrefreshtop.assert_called_once()
        plot.repaint.assert_called_once_with()
        self.view.SetStatusText.assert_any_call("Displaying subset of data", number=2)

    def test_charge_stack_offsets_spectra_and_skips_empty_charges(self):
        plot = self.view.plot9
        self.data.spectra[1].zdata = []
        self.app.makeplot9()
        self.assertEqual(plot.plotrefreshtop.call_args.kwargs["label"], "spectrum 0")
        np.testing.assert_array_equal(plot.plotadd.call_args.args[1], [-30, -26])

        self.config.datanorm = 1
        self.config.crossover = 2
        plot.reset_mock()
        self.app.makeplot9()
        plot.plotadd.assert_not_called()
        plot.repaint.assert_called_once_with()

    def test_sum_and_composite_plot_peak_scaling_and_empty_mass_data(self):
        self.stub_handlers("export_config")
        plot = self.view.plot2
        self.app.on_plot_composite()
        self.assertEqual(plot.plotrefreshtop.call_args.kwargs["label"], "Sum")
        self.data.import_grids_and_peaks.assert_called_once_with()
        self.app.plot_sums()
        self.assertEqual(self.eng.pks.norm, 2.)
        np.testing.assert_array_equal(plot.plotadd.call_args.args[1], [21, 26])
        plot.plotadddot.assert_called_once_with(1000., 26., "red", "o")

        self.config.datanorm = 1
        self.eng.pks.plen = 0
        self.eng.pks.peaks = []
        plot.reset_mock()
        self.app.plot_sums()
        self.assertEqual(self.eng.pks.norm, 1)
        np.testing.assert_array_equal(plot.plotadd.call_args.args[1], [7, 12])
        plot.plotadddot.assert_not_called()

        self.data.massdat = []
        plot.reset_mock()
        self.app.on_plot_composite()
        self.app.plot_sums()
        self.assertEqual(plot.mock_calls, [])

    def test_contour_plots_use_active_spectra(self):
        handlers = self.stub_handlers("export_config")
        self.app.make2dplots()
        handlers.export_config.assert_called_once_with()
        self.data.import_grids_and_peaks.assert_called_once_with()
        for plot, grid in ((self.view.plot3, self.data.mzgrid), (self.view.plot5, self.data.massgrid)):
            kwargs = plot.contourplot.call_args.kwargs
            np.testing.assert_array_equal(kwargs["yvals"], ["1", "3"])
            np.testing.assert_array_equal(kwargs["zgrid"], grid[[0, 2], :, 1].T)
        self.view.plot3.repaint.assert_called_once_with()
        self.view.SetStatusText.assert_called_with("2D Plots Complete", number=5)

        self.data.mzgrid = self.data.massgrid = []
        for plot, draw in ((self.view.plot3, self.app.makeplot3), (self.view.plot5, self.app.makeplot5)):
            plot.reset_mock()
            draw()
            self.assertEqual(plot.mock_calls, [call.clear_plot()])

    def test_extract_curves_use_fit_values_and_preserve_original_dots(self):
        plot = self.view.plot7
        plot.flag = False
        self.app.makeplot7()
        args = plot.plotrefreshtop.call_args.args
        np.testing.assert_array_equal(args[0], [1., 3.])
        np.testing.assert_array_equal(args[1], [2., 8.])
        plot.subplot1.set_ylim.assert_called_once_with([0, 1])

        self.data.var1 = ["first", "second", "third"]
        self.config.exnorm = 0
        plot.flag = True
        plot.reset_mock()
        self.app.makeplot7(fitgrid=self.data.exgrid * 2)
        np.testing.assert_array_equal(plot.plotadd.call_args.args[0], [0, 2])
        np.testing.assert_array_equal(plot.plotadd.call_args.args[1], [4, 16])
        np.testing.assert_array_equal(plot.plotadddot.call_args.args[1], [2, 8])
        plot.subplot1.set_ylim.assert_not_called()

        with patch("builtins.print") as echo:
            self.app.makeplot7(fitgrid=np.empty((0, 3)))
            self.assertIsInstance(echo.call_args.args[0], IndexError)
        self.data.exgrid = []
        plot.reset_mock()
        self.app.makeplot7()
        self.assertEqual(plot.mock_calls, [call.clear_plot()])

    def test_extract_bars_skip_ignored_items_and_fill_missing_values(self):
        self.data.spectra[1].ignore = 1
        plot = self.view.plot6
        self.app.makeplot6()
        indexes, heights, labels = plot.barplottop.call_args.args[:3]
        self.assertEqual(indexes, list(range(5)))
        self.assertEqual(labels, [0, "A", 2, "A", ""])
        self.assertEqual(heights, [1e-10, 2., 1e-10, 0., 1e-10])
        plot.plotadddot.assert_called_once_with(1, 2., "red", "o")

        self.config.crossover = 2
        self.app.makeplot6()
        self.assertEqual(plot.barplottop.call_args.args[2], [0, "A", ""])
        self.eng.pks.plen = 0
        plot.reset_mock()
        self.app.makeplot6()
        self.assertEqual(plot.mock_calls, [])

    def test_extract_bars_use_original_scan_indices_after_subsampling(self):
        self.data.spectra += [
            SimpleNamespace(index=index, ignore=0) for index in range(3, 6)
        ]
        self.data.spectra[0].ignore = 1
        self.config.crossover = 4
        self.config.numtot = 3
        self.eng.pks.peaks[0].extracts = [11., 22., 33., 44., 55., 66.]
        self.app.makeplot6()

        plot = self.view.plot6
        _, heights, labels = plot.barplottop.call_args.args[:3]
        self.assertEqual(labels, [2, "A", 4, "A", ""])
        self.assertEqual(heights, [1e-10, 33., 1e-10, 55., 1e-10])
        self.assertEqual(plot.plotadddot.call_args_list, [call(1, 33., "red", "o"), call(3, 55., "red", "o")])

    def test_extract_heatmap_uses_active_peaks_and_numeric_or_index_axis(self):
        plot = self.view.plot8
        self.app.makeplot8()
        kwargs = plot.contourplot.call_args.kwargs
        self.assertEqual(kwargs["ylab"], "Time")
        self.assertEqual(kwargs["ticlab"], ["A"])
        np.testing.assert_array_equal(kwargs["zgrid"], [[2, 8]])
        np.testing.assert_array_equal(kwargs["yvals"], [1., 3.])

        self.data.var1 = ["first", "second", "third"]
        self.app.makeplot8()
        kwargs = plot.contourplot.call_args.kwargs
        self.assertEqual(kwargs["ylab"], "Index")
        np.testing.assert_array_equal(kwargs["yvals"], [0, 2])

        self.data.exgrid = np.empty((0, 3))
        with patch("builtins.print") as echo:
            self.app.makeplot8()
            self.assertIsInstance(echo.call_args.args[0], IndexError)
        self.eng.pks.plen = 0
        plot.reset_mock()
        self.app.makeplot8()
        self.assertEqual(plot.mock_calls, [call.clear_plot()])

    def test_peak_replots_and_deletion_dispatch_expected_plots(self):
        handlers = self.stub_handlers("export_config", "makeplot1", "makeplot2_mud", "plot_sums",
                                      "makeplot6", "makeplot7", "makeplot8")
        peak_plots = [call.makeplot6(), call.makeplot7(), call.makeplot8()]
        self.app.peak_plots()
        self.assertEqual(handlers.mock_calls, [call.makeplot2_mud(), call.plot_sums()] + peak_plots)
        for plotsums in (False, True):
            handlers.reset_mock()
            self.app.on_replot(plotsums=plotsums)
            expected = [call.export_config(), call.makeplot1(), call.makeplot2_mud()]
            if plotsums:
                expected.append(call.plot_sums())
            self.assertEqual(handlers.mock_calls, expected + peak_plots)
        handlers.reset_mock()
        self.app.on_delete()
        self.assertEqual(handlers.mock_calls, [call.makeplot2_mud()] + peak_plots + [call.plot_sums()])

    def test_spectrum_selection_color_and_removal_update_the_view(self):
        handlers = self.stub_handlers("on_replot", "on_dataprep_button")
        spectra = self.data.spectra
        self.app.on_ignore([1])
        self.assertEqual([s.ignore for s in spectra], [0, 1, 0])
        self.app.on_isolate([2])
        self.assertEqual([s.ignore for s in spectra], [1, 1, 0])
        self.assertIs(self.data.data2, spectra[2].data2)
        handlers.on_replot.assert_called_with(plotsums=False)
        self.app.on_isolate([])
        self.assertEqual([s.ignore for s in spectra], [1, 1, 1])
        self.app.on_repopulate()
        self.assertEqual([s.ignore for s in spectra], [0, 0, 0])
        self.app.on_color_change(0, "black")
        self.assertEqual(spectra[0].color, "black")
        self.app.recolor_spectra()
        self.view.ypanel.list.recolor.assert_called_once_with()
        self.app.on_full()
        self.view.controls.ctlminmz.SetValue.assert_called_once_with("100.0")
        self.view.controls.ctlmaxmz.SetValue.assert_called_once_with("110.0")
        handlers.on_dataprep_button.assert_called_once_with()
        self.app.on_delete_spectrum()
        self.data.remove_data.assert_not_called()
        self.app.on_delete_spectrum([0])
        self.data.remove_data.assert_called_once_with([0])
        self.data.import_vars.assert_called_once_with()
        self.view.ypanel.list.populate.assert_called_once_with(self.data)
        handlers.on_replot.assert_called_with(plotsums=False)

    def test_native_status_blocks_downstream_work_on_failure(self):
        handlers = self.stub_handlers("export_config", "check_badness", "makeplot1", "makeplot2_mud",
                                      "on_dataprep_button", "on_pick_peaks")
        for result in (None, 0, 7):
            with self.subTest(result=result):
                handlers.reset_mock()
                self.eng.run_unidec.return_value = result
                if result == 7:
                    self.assertEqual(self.app.on_auto(), 7)
                    handlers.makeplot1.assert_not_called()
                    handlers.makeplot2_mud.assert_not_called()
                    handlers.on_pick_peaks.assert_not_called()
                    self.view.SetStatusText.assert_called_with("UniDec failed (exit code 7)", number=5)
                else:
                    self.assertIsNone(self.app.on_auto())
                    handlers.makeplot1.assert_called_once_with()
                    handlers.makeplot2_mud.assert_called_once_with()
                    handlers.on_pick_peaks.assert_called_once_with()
                    self.assertGreaterEqual(self.config.runtime, 0.)

    def test_preparation_and_peak_actions_update_status_and_plots(self):
        handlers = self.stub_handlers("export_config", "check_badness", "on_auto_peak_width", "makeplot1",
                                      "peak_plots", "on_filter_peaks", "on_charge_states")
        self.app.on_dataprep_button()
        self.eng.process_data.assert_called_once_with()
        handlers.on_auto_peak_width.assert_called_once_with(set=False)
        handlers.makeplot1.assert_called_once_with()
        self.view.SetStatusText.assert_called_with("Data Prep Complete", number=5)

        self.app.on_pick_peaks()
        self.app.on_pick_scanpeaks()
        self.eng.pick_peaks.assert_called_once_with()
        self.eng.pick_scanpeaks.assert_called_once_with()
        self.assertEqual(self.view.peakpanel.add_data.call_args_list, [call(self.eng.pks, show="dscore")] * 2)
        self.assertTrue(self.view.peakpanel.meta)
        self.app.on_filter_peaks_MUD(sentinel.event)
        handlers.on_filter_peaks.assert_called_once_with(sentinel.event)
        self.view.SetStatusText.assert_called_with("UniScore: 87.65", number=3)
        self.assertEqual(handlers.peak_plots.call_count, 3)

        self.app.on_eic_integrate()
        self.eng.peaks_eic_integrate.assert_called_once_with()
        self.view.peakpanel.add_data.assert_called_with(self.eng.pks, show="area", show2="apexvar1")
        self.app.on_charge_states_mud()
        handlers.on_charge_states.assert_called_once_with(plot=self.view.plot1)
        self.app.on_export_params(sentinel.event)
        self.eng.export_params.assert_called_once_with(sentinel.event)

    def test_variable_names_and_metadata_follow_the_spectrum_list(self):
        handlers = self.stub_handlers("on_replot", "import_config")
        dialogs = [Mock(value=value) for value in ("Rt", "Energy", "time", "dose", "Time", "Dose")]
        self.view.ypanel.list.get_list.return_value = [["first", "1.25", "4.5"], ["second", "2.5", "8"]]
        self.view.ypanel.list.GetItemData.side_effect = [0, 2]
        with patch.object(self.gui.miscwindows, "SingleInputDialog", side_effect=dialogs):
            self.app.rename_var1()
            self.app.rename_var2()
            self.assertEqual(self.view.ypanel.list.rename_column.call_args_list, [call(1, "Rt"), call(2, "Energy")])
            self.app.import_vars()
            self.assertEqual((self.data.v1name, self.data.v2name), ("time", "dose"))
            self.data.import_vars.assert_called_once_with(get_vnames=False)
            handlers.import_config.assert_called_once_with()
            self.view.ypanel.list.populate.assert_called_once_with(self.data)
            self.app.export_vars_dialog()
        self.assertEqual((self.data.v1name, self.data.v2name), ("Time", "Dose"))
        # The second visible row is the third spectrum, as when the one between them is hidden.
        self.assertEqual(self.data.var1, ["1.25", "2", "2.5"])
        self.assertEqual(self.data.var2, ["4.5", "5", "8"])
        self.assertEqual((self.data.spectra[2].var1, self.data.spectra[2].var2), ("2.5", "8"))
        self.data.export_vars.assert_called_once_with()

    def test_mass_matching_writes_only_matches_aligned_to_current_peaks(self):
        from unidec.modules import masstools

        handlers = self.stub_handlers("export_config", "makeplot6", "makeplot8")
        matches = [[1000., 1100.], [1000., 1099.], [0., 1.], ["A", "B"]]
        self.config.matchfile = "matches.csv"
        with (
            patch.object(masstools, "MassSelection") as window,
            patch.object(self.gui.np, "savetxt") as save,
        ):
            dialog = window.return_value
            self.config.matchlist = matches
            dialog.ShowModal.return_value = self.gui.wx.ID_CANCEL
            self.app.on_mass_tools()
            save.assert_not_called()
            handlers.makeplot6.assert_not_called()

            self.app.on_mass_tools(show=False)
            dialog.on_match_all.assert_called_once_with(0)
            dialog.on_close.assert_called_once_with(0)
            self.assertEqual(save.call_args.args[0], "matches.csv")
            np.testing.assert_array_equal(save.call_args.args[1], np.transpose(matches))
            self.assertEqual(save.call_args.kwargs, {"fmt": "%s", "delimiter": ","})
            handlers.makeplot8.assert_called_once_with()

            dialog.ShowModal.return_value = self.gui.wx.ID_OK
            handlers.makeplot6.side_effect = ValueError("plot unavailable")
            self.app.on_mass_tools()
            self.view.SetStatusText.assert_called_with("Match Done", number=5)

            save.reset_mock()
            self.eng.pks.plen = 1
            self.app.on_mass_tools()
            self.assertEqual(self.config.matchlist, [])
            self.app.on_mass_tools()
            save.assert_not_called()
        self.assertEqual(handlers.export_config.call_count, 5)

    def test_autocorrelation_and_fft_route_the_selected_data(self):
        from unidec.metaunidec import metafft
        from unidec.modules import AutocorrWindow, fft_window

        handlers = self.stub_handlers("on_autocorr_window")
        with (
            patch.object(AutocorrWindow, "AutocorrWindow") as auto,
            patch.object(fft_window, "FFTWindow") as fft,
            patch.object(metafft, "FFTWindow") as meta,
        ):
            self.app.on_autocorr2(1)
            self.assertIs(auto.return_value.initalize_dialog.call_args.args[1], self.data.spectra[1].massdat)
            auto.return_value.ShowModal.assert_called_once_with()
            self.app.on_fft_window2(2)
            self.assertIs(fft.call_args.args[1], self.data.spectra[2].data2)
            self.data.get_spectra.side_effect = RuntimeError("selection unavailable")
            self.app.on_fft_window2(1)
            self.assertIs(fft.call_args.args[1], self.data.spectra[1].data2)
            self.app.on_fft_window(None)
            self.assertIs(meta.call_args.args[1][0], self.data.spectra[0].rawdata)
            self.assertIs(meta.call_args.args[2], self.data.var1)

        self.app.on_autocorr_window_mud()
        self.data.import_grids_and_peaks.assert_not_called()
        self.data.massdat = []
        self.app.on_autocorr_window_mud()
        self.data.import_grids_and_peaks.assert_called_once_with()
        self.assertEqual(handlers.on_autocorr_window.call_count, 2)

    def test_analysis_windows_receive_grid_parameters_and_project_context(self):
        from unidec.modules import Extract2D, MassDefects
        from unidec.modules.plotting import plateplot, plot_waterfall

        self.config.outfname = "results/sample"
        self.config.udir = "results"
        self.config.molig = 44.
        self.config.gridparams = sentinel.previous_params
        with (
            patch.object(Extract2D, "Extract2DPlot") as extract,
            patch.object(MassDefects, "MassDefectWindow") as kendrick,
            patch.object(plateplot, "PlateFrame") as plate,
            patch.object(plot_waterfall, "WaterfallFrame") as waterfall,
        ):
            self.app.make_waterfall_plots()
            waterfall.return_value.make_plot.assert_called_once_with(self.data)
            self.app.on_plate_viewer()
            plate.return_value.load_eng.assert_called_once_with(self.eng)
            self.app.on_kendrick(None)
            self.assertIs(kendrick.call_args.args[1], self.data.massgrid)
            self.assertEqual(kendrick.call_args.kwargs, {"yvals": self.data.var1, "directory": "results", "value": 44.})
            self.app.on_2d_grid(None)
            self.assertIs(extract.call_args.args[1], self.data.massgrid)
            self.assertEqual(extract.call_args.kwargs["directory"], "results")
            self.assertIs(extract.call_args.kwargs["params"], sentinel.previous_params)
            self.assertIs(self.config.gridparams, extract.return_value.params)
        self.assertEqual(self.data.import_grids_and_peaks.call_count, 2)

    def test_animation_resolves_fast_outputs_only_when_required(self):
        from unidec.modules.plotting import PlotAnimations

        handlers = self.stub_handlers("warn")
        with patch.object(PlotAnimations, "AnimationWindow") as window:
            self.app.on_animate_mass(None)
            self.assertEqual(window.call_args.kwargs, {"yvals": self.data.var1, "pksmode": "mass"})
            self.app.on_animate_annotated_mass()
            self.assertIs(window.call_args.kwargs["pks"], self.eng.pks)
            self.assertEqual(self.eng.sum_masses.call_count, 2)
            self.app.on_animate_mz(None)
            self.assertIs(window.call_args.args[1][0], self.data.spectra[0].data2)
            self.app.on_animate_annotated_mz()
            self.eng.ensure_full_outputs.assert_not_called()
            self.eng.peaks_heights.assert_called_once_with()

            self.config.meta_fast = True
            self.eng.ensure_full_outputs.return_value = 1
            window.reset_mock()
            self.eng.peaks_heights.reset_mock()
            self.app.on_animate_annotated_mz()
            self.app.on_animate_2d_mz()
            window.assert_not_called()
            self.eng.peaks_heights.assert_not_called()
            self.assertEqual(handlers.warn.call_count, 2)

            self.eng.ensure_full_outputs.return_value = 0
            self.app.on_animate_annotated_mz()
            self.view.SetStatusText.assert_called_with("Charge-resolved outputs ready", number=5)
            self.assertIs(window.call_args.kwargs["pks"], self.eng.pks)

    def test_animation_grid_preserves_axis_order_and_backing_data(self):
        from unidec.modules.plotting import PlotAnimations

        with (
            patch.object(PlotAnimations, "AnimationWindow") as window,
            patch.object(self.gui.miscwindows, "SingleInputDialog") as dialog,
        ):
            dialog.return_value.value = None
            self.app.on_animate_2d_mass()
            data = window.call_args.args[1]
            np.testing.assert_array_equal(data[0], [
                [1000, 3, .25], [1000, 4, .5], [1100, 3, .75], [1100, 4, 1.],
            ])
            self.assertEqual(window.call_args.kwargs["pksmode"], "mass")
            self.assertEqual(window.call_args.kwargs["mode"], "2D")

            dialog.return_value.value = "1"
            self.app.on_animate_2d_mz()
            np.testing.assert_array_equal(window.call_args.args[1][0, :, 0], [100, 100, 110, 110])
            dialog.return_value.value = "2"
            self.data.spectra[1].mzgrid[:] = 0
            self.app.on_animate_2d_mz()
            np.testing.assert_allclose(window.call_args.args[1][0], [[105, 3, .5], [105, 4, .75]])
            np.testing.assert_array_equal(window.call_args.args[1][1, :, 2], [0, 0])
            np.testing.assert_array_equal(self.data.spectra[0].mzgrid, [1, 2, 3, 4])
            np.testing.assert_array_equal(self.data.spectra[0].massgrid, [1, 2, 3, 4])
            self.assertEqual(window.call_args.kwargs["pksmode"], "mz")

    def test_switching_files_or_exiting_compacts_only_the_closed_file(self):
        with (
            TemporaryDirectory() as directory,
            patch.object(self.gui, "needs_repacking", return_value=True) as needed,
            patch.object(self.gui, "repack_hdf5", return_value=5e6) as repack,
            patch("builtins.print") as output,
        ):
            first, second = (os.path.join(directory, name) for name in ("first.hdf5", "second.hdf5"))
            for path in (first, second):
                Path(path).touch()
            self.app.opened_hdf5 = None
            for path in (first, first):  # Opening the same file again must not compact it.
                self.app.track_hdf5(path)
            repack.assert_not_called()

            self.app.track_hdf5(second)
            repack.assert_called_once_with(first)
            output.assert_called_once_with(f"Removed 5.0 MB of unused space from {first}")

            needed.return_value = False
            self.app.track_hdf5(first)
            self.assertEqual(repack.call_count, 1)

            needed.return_value = True
            repack.side_effect = OSError("locked")
            with patch.object(self.gui.UniDecPres, "start") as start:
                start.side_effect = lambda: self.assertEqual(repack.call_count, 1)  # Not before the window closes.
                self.app.start()
            start.assert_called_once_with()
            repack.assert_called_with(first)
            output.assert_called_with(f"Could not compact {first}. locked")
            self.assertIsNone(self.app.opened_hdf5)

            self.app.opened_hdf5 = os.path.join(directory, "deleted.hdf5")
            self.app.track_hdf5(None)
            self.assertEqual(repack.call_count, 2)

    def test_repack_directory_reports_repacked_compact_and_failed_files(self):
        with (
            TemporaryDirectory() as directory,
            patch.object(self.gui.FileDialogs, "open_dir_dialog", side_effect=[None, directory]),
            patch.object(self.gui, "repack_hdf5") as repack,
            patch("builtins.print") as output,
        ):
            root = Path(directory)
            (root / "nested").mkdir()
            results = {str(root / "big.hdf5"): 2e6, str(root / "compact.hdf5"): 0,
                       str(root / "nested" / "open.hdf5"): OSError("locked")}
            for name in (*results, root / "unrelated.txt"):
                Path(name).touch()
            repack.side_effect = lambda path: self.raise_or_return(results[path])
            self.app.recursive_repack_hdf5()
            repack.assert_not_called()

            self.app.recursive_repack_hdf5()
            self.assertCountEqual([call.args[0] for call in repack.call_args_list], results)
            summary = "Repacked: 1. Already compact: 1. Failed: 1."
            self.view.SetStatusText.assert_called_with(summary, number=5)
            self.assertEqual(output.call_args.args, (summary,))
            failed = root / "nested" / "open.hdf5"
            output.assert_any_call(f"Could not compact {failed}. locked")

    @staticmethod
    def raise_or_return(result):
        if isinstance(result, Exception):
            raise result
        return result

    def test_history_services_export_and_restore_config(self):
        handlers = self.stub_handlers("import_config", "export_config")
        handlers.attach_mock(self.eng.undo, "undo")
        handlers.attach_mock(self.eng.redo, "redo")
        self.app.on_undo()
        self.app.on_redo()
        self.assertEqual(handlers.mock_calls, [
            call.export_config(), call.undo(), call.import_config(),
            call.export_config(), call.redo(), call.import_config(),
        ])

    def test_open_dialog_closes_after_cancel_rejection_and_dispatch(self):
        handlers = self.stub_handlers("open_file", "open_csv")
        for method, extension, dispatch in (
            (self.app.on_open, ".hdf5", handlers.open_file), (self.app.on_open_csv, ".csv", handlers.open_csv),
        ):
            with self.subTest(extension=extension), patch.object(self.gui.wx, "FileDialog") as dialog:
                picker = dialog.return_value
                picker.GetDirectory.return_value = "samples"
                for result, filename in (
                    (self.gui.wx.ID_CANCEL, "cancelled" + extension),
                    (self.gui.wx.ID_OK, "invalid.txt"),
                    (self.gui.wx.ID_OK, "chosen" + extension),
                ):
                    picker.reset_mock()
                    picker.ShowModal.return_value = result
                    picker.GetFilename.return_value = filename
                    method(None)
                    picker.Destroy.assert_called_once_with()
                dispatch.assert_called_once_with(os.path.join("samples", "chosen" + extension))

    def test_open_and_create_projects_preserve_config_and_recent_paths(self):
        handlers = self.stub_handlers("import_config", "makeplot1", "makeplot2_mud", "write_to_recent")
        self.app.open_file()
        self.eng.open.assert_called_once_with("sample.hdf5")
        self.eng.get_auto_peak_width.assert_called_once_with(set_it=False)
        handlers.write_to_recent.assert_called_once_with("sample.hdf5")
        self.view.ypanel.list.populate.assert_called_once_with(self.data)

        self.data.data2 = []
        self.eng.get_auto_peak_width.reset_mock()
        order = Mock()
        order.attach_mock(self.view.controls.export_gui_to_config, "settings")
        order.attach_mock(self.data.new_file, "create")
        order.attach_mock(self.config.write_hdf5, "write")
        order.attach_mock(self.eng.open, "open")
        with patch.object(self.gui.FileDialogs, "save_file_dialog", side_effect=[None, "project.hdf5"]):
            self.app.on_new_file()
            self.assertEqual(order.mock_calls, [])
            self.app.on_new_file()
        self.assertEqual(order.mock_calls, [
            call.settings(), call.create("project.hdf5"), call.write("project.hdf5"), call.open("project.hdf5"),
        ])
        self.eng.get_auto_peak_width.assert_not_called()
        self.assertEqual(handlers.import_config.call_count, 2)

    def test_csv_opens_only_a_created_project(self):
        handlers = self.stub_handlers("open_file")
        self.eng.csv_reader.side_effect = [None, "generated.hdf5"]
        self.eng.outpath = "generated.hdf5"
        self.app.open_csv("invalid.csv")
        handlers.open_file.assert_not_called()
        self.app.open_csv("sequence.csv")
        handlers.open_file.assert_called_once_with("generated.hdf5")

    def test_paste_uses_numeric_pairs_and_handles_empty_or_unavailable_clipboard(self):
        handlers = self.stub_handlers("makeplot1", "on_new_file")
        with (
            patch.object(self.gui.wx, "TheClipboard") as clipboard,
            patch.object(self.gui.wx, "TextDataObject") as text,
            patch.object(self.gui.wx, "MessageBox") as message,
        ):
            self.data.filename = None
            self.app.on_paste_spectrum()
            clipboard.Open.assert_not_called()
            handlers.on_new_file.assert_called_once_with()

            def create():
                self.data.filename = "pasted.hdf5"

            handlers.on_new_file.side_effect = create
            text.return_value.GetText.return_value = "mz intensity\n100 2\ninvalid\n110 3\n120 4 extra"
            self.app.on_paste_spectrum()
            np.testing.assert_array_equal(self.data.add_data.call_args.args[0], [[100, 2], [110, 3]])
            clipboard.Close.assert_called_once_with()
            self.view.ypanel.list.populate.assert_called_once_with(self.data)
            handlers.makeplot1.assert_called_once_with()
            self.data.add_data.reset_mock()
            text.return_value.GetText.return_value = "header only"
            self.app.on_paste_spectrum()
            self.data.add_data.assert_not_called()
            clipboard.Open.side_effect = RuntimeError("unavailable")
            self.app.on_paste_spectrum()
            message.assert_called_once_with("Unable to open the clipboard", "Error")

    def test_add_files_requires_project_and_routes_basename_and_directory(self):
        handlers = self.stub_handlers("makeplot1", "on_new_file")
        files = [os.path.join("samples", "a.txt"), "b.mzML"]
        with patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", side_effect=[None, files]) as select:
            self.data.filename = None
            self.app.on_add_file()
            select.assert_not_called()
            handlers.on_new_file.assert_called_once_with()

            def create():
                self.data.filename = "added.hdf5"

            handlers.on_new_file.side_effect = create
            self.app.on_add_file()
            self.data.add_file.assert_not_called()
            self.app.on_add_file()
        self.assertEqual(self.data.add_file.call_args_list, [call("a.txt", "samples"), call("b.mzML", "")])
        self.view.ypanel.list.populate.assert_called_once_with(self.data)
        handlers.makeplot1.assert_called_once_with()

    def test_ramp_import_prompts_for_steps_only_when_format_requires_it(self):
        handlers = self.stub_handlers("open_file")
        paths = ["ramp1.mzML", "ramp2.RAW"]
        for invoke, key, default in (
            (self.app.on_import_mzml, "timestep", 1.0), (self.app.on_import_mzml_scans, "scanstep", 1),
        ):
            with (
                self.subTest(key=key),
                patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", side_effect=[[], paths, paths]),
                patch.object(self.gui.miscwindows, "SingleInputDialog") as dialog,
            ):
                self.eng.import_mzml.reset_mock()
                handlers.open_file.reset_mock()
                invoke(None)
                self.eng.import_mzml.assert_not_called()
                self.eng.outpath = None
                self.eng.should_import_dia_ptcr.return_value = True
                invoke(None)
                dialog.assert_not_called()
                handlers.open_file.assert_not_called()
                self.eng.import_mzml.assert_called_once_with(paths, **{key: default})

                self.eng.outpath = "ramp.hdf5"
                self.eng.should_import_dia_ptcr.side_effect = [True, False]
                dialog.return_value.value = "3"
                invoke(None)
                self.eng.import_mzml.assert_called_with(paths, **{key: "3"})
                handlers.open_file.assert_called_once_with("ramp.hdf5")
                self.eng.should_import_dia_ptcr.side_effect = None

    def test_time_range_import_validates_bounds_before_importing(self):
        handlers = self.stub_handlers("open_file")
        paths = ["ramp.mzML"]
        self.eng.outpath = None
        with patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", return_value=None):
            self.app.on_import_multiple_times(None)
        self.eng.import_mzml.assert_not_called()

        with patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", return_value=paths):
            for start, end in (("2", "1"), ("-2", "-1"), ("-1", "2"), ("1.5", "3")):
                with (
                    self.subTest(start=start, end=end),
                    patch.object(self.gui.miscwindows, "SingleInputDialog",
                                 side_effect=[Mock(value=value) for value in (start, end, "range")]),
                ):
                    if start == "1.5":
                        self.eng.outpath = "range.hdf5"
                    self.app.on_import_multiple_times(None)
                    if start != "1.5":
                        self.eng.import_mzml.assert_not_called()
                        handlers.open_file.assert_not_called()
        self.eng.import_mzml.assert_called_once_with(paths, timestep=1.5, name="range", starttp=1.5, endtp=3.)
        handlers.open_file.assert_called_once_with("range.hdf5")

    def test_scan_range_import_includes_the_final_scan(self):
        handlers = self.stub_handlers("open_file")
        paths = ["ramp.RAW"]
        with patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", side_effect=[None, paths, paths]):
            self.app.on_import_multiple_scans(None)
            self.eng.import_mzml.assert_not_called()
            for outpath in (None, "scans.hdf5"):
                with patch.object(self.gui.miscwindows, "SingleInputDialog",
                                  side_effect=[Mock(value=value) for value in ("3", "5", "scans")]):
                    self.eng.outpath = outpath
                    self.app.on_import_multiple_scans(None)
        self.assertEqual(self.eng.import_mzml.call_args_list,
                         [call(paths, startscan=3, endscan=6, name="scans")] * 2)
        handlers.open_file.assert_called_once_with("scans.hdf5")

    def test_imaging_conversion_uses_project_path_and_closes_dialog(self):
        handlers = self.stub_handlers("open_file")
        self.app.on_hdf5_to_imzml()
        self.eng.write_to_imzML.assert_called_once_with("sample_unidec.imzml")
        with patch.object(self.gui.wx, "FileDialog") as dialog:
            picker = dialog.return_value
            picker.GetDirectory.return_value = "samples"
            for result, name in (
                (self.gui.wx.ID_CANCEL, "unused.imzML"),
                (self.gui.wx.ID_OK, "bad.txt"),
                (self.gui.wx.ID_OK, "image.imzML"),
                (self.gui.wx.ID_OK, "second.imzML"),
            ):
                picker.reset_mock()
                picker.ShowModal.return_value = result
                picker.GetFilename.return_value = name
                if name == "second.imzML":
                    handlers.open_file.side_effect = OSError("cannot open")
                self.app.on_imzml_to_hdf5()
                picker.Destroy.assert_called_once_with()
        self.assertEqual(self.eng.imzml_to_hdf5.call_args_list, [
            call(os.path.join("samples", name + ".imzML"), os.path.join("samples", name + ".hdf5"))
            for name in ("image", "second")
        ])
        self.assertEqual(handlers.open_file.call_args_list, [
            call(os.path.join("samples", name + ".hdf5")) for name in ("image", "second")
        ])

    def test_imaging_viewer_and_peak_contour_receive_spatial_data(self):
        from unidec.metaunidec import image_plotter

        self.app.make_image_plot(SimpleNamespace(id=1))
        kwargs = self.view.plot8.contourplot.call_args.kwargs
        np.testing.assert_array_equal(kwargs["dat"].astype(float), [[1, 4, 1], [2, 5, 3], [3, 6, 5]])
        self.assertEqual((kwargs["xlab"], kwargs["ylab"]), ("x", "y"))
        with patch.object(image_plotter, "ImagingWindow") as viewer:
            self.app.on_imaging_viewer()
        viewer.assert_called_once_with(self.view)
        viewer.return_value.init.assert_called_once_with(self.data, self.config)

    def test_left_click_assigns_charges_and_reuses_existing_mass_color(self):
        plot = self.view.plot1
        plot.subplot1.get_xlim.return_value = (90, 120)
        plot.x1 = plot.x2 = None
        plot.mlist = []
        plot.colors = []
        plot.subplot1.legend_ = None
        with (
            patch.object(self.gui.ud, "localmaxpos", side_effect=[110., 110., 100., 0., 0., 0., 0.]),
            patch.object(self.gui.ud, "solve_for_mass", side_effect=[(1000., 10, 9), (1000., 10, 9), (2000., 20, 18)]) as solve,
        ):
            self.app.on_left_click(None, 2)
            self.app.on_left_click(100, None)
            self.app.on_left_click(110.1, 2)
            self.app.on_left_click(110.1, 2)
            self.assertEqual(plot.x1, 110.)
            solve.assert_not_called()
            self.app.on_left_click(100.1, 2)
            solve.assert_called_once_with(100., 110., adductmass=self.config.adductmass)
            self.assertEqual(plot.mlist, [1000.])
            self.assertEqual((plot.x1, plot.x2), (None, None))
            self.view.SetStatusText.assert_called_with("Mass=1000.00 z=10, 9", number=5)

            plot.addtext.reset_mock()
            self.app.on_left_click(100., 2)
            self.app.on_left_click(110., 2)
            self.assertEqual(plot.mlist, [1000.])
            self.assertEqual([label.args[0] for label in plot.addtext.call_args_list], ["10", "9"])
            self.assertEqual(plot.addtext.call_args.kwargs["color"], plot.colors[0])

            plot.subplot1.legend_ = Mock()
            self.app.on_left_click(100., 2)
            self.app.on_left_click(110., 2)
            plot.subplot1.legend_.remove.assert_called_once_with()
            self.assertEqual(plot.mlist, [1000., 2000.])

    def test_left_click_uses_configured_negative_adduct(self):
        self.config.adductmass = -2.0
        self.data.data2 = np.array([[98., 4.], [118., 8.]])
        plot = self.view.plot1
        plot.subplot1.get_xlim.return_value = (90, 130)
        plot.x1 = plot.x2 = None
        plot.mlist, plot.colors = [], []
        self.app.on_left_click(98., 4.)
        self.app.on_left_click(118., 8.)
        np.testing.assert_allclose(plot.mlist, [600.])
        self.view.SetStatusText.assert_called_with("Mass=600.00 z=6, 5", number=5)

    def test_batch_commands_dispatch_only_when_projects_are_selected(self):
        paths = ["first.hdf5", "second.hdf5"]
        self.eng.batch_run_unidec.return_value = 0
        commands = Mock()
        commands.attach_mock(self.eng.batch_set_config, "configure")
        commands.attach_mock(self.eng.batch_run_unidec, "run")
        commands.attach_mock(self.eng.batch_extract, "extract")
        for method, expected, status in (
            (self.app.on_batch_config, [call.configure(paths)], "Batch Configs Applied"),
            (self.app.on_batch_run, [call.configure(paths), call.run(paths)], "Batch Run Done"),
            (self.app.on_batch_extract, [call.extract(paths)], "Batch Extract Done"),
            (self.app.on_batch_cre, [call.configure(paths), call.run(paths)], "Batch Extract Done"),
        ):
            with (
                self.subTest(method=method.__name__),
                patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", side_effect=[None, paths]),
            ):
                commands.reset_mock()
                method()
                self.assertEqual(commands.mock_calls, [])
                method()
                self.assertEqual(commands.mock_calls, expected)
                self.view.SetStatusText.assert_called_with(status, number=5)

    def test_native_batch_status_reports_failed_projects(self):
        paths = ["first.hdf5", "failed.hdf5"]
        self.eng.batch_run_unidec.return_value = 1
        with patch.object(self.gui.FileDialogs, "open_multiple_files_dialog", return_value=paths):
            self.app.on_batch_run()
            self.view.SetStatusText.assert_called_with("Batch Run Failed (1 of 2 files)", number=5)
            self.app.on_batch_cre()
            self.view.SetStatusText.assert_called_with("Batch Run and Extract Failed (1 of 2 files)", number=5)

    def test_fits_and_autoformat_refresh_the_expected_peak_views(self):
        handlers = self.stub_handlers("makeplot7", "on_match", "on_delete")
        for method, fit in (
            (self.app.on_exp_fit, "exp"), (self.app.on_lin_fit, "lin"), (self.app.on_sig_fit, "sig"),
        ):
            with self.subTest(fit=fit):
                method()
                self.eng.fit_data.assert_called_with(fit)
                handlers.makeplot7.assert_called_with(fitgrid=self.data.fitgrid)
        self.app.on_autoformat()
        handlers.on_match.assert_called_once_with()
        self.eng.pks.auto_format.assert_called_once_with()
        handlers.on_delete.assert_called_once_with()
        self.view.peakpanel.add_data.assert_called_once_with(self.eng.pks)

    def test_additional_parameters_and_collectors_receive_active_project(self):
        from unidec import DataCollector
        from unidec.metaunidec import ultrameta

        handlers = self.stub_handlers("export_config")
        with (
            patch.object(self.gui.miscwindows, "AdditionalParameters") as params,
            patch.object(DataCollector, "DataCollector") as collector,
            patch.object(ultrameta, "DataCollector") as ultra,
        ):
            self.app.on_additional_parameters()
            params.return_value.initialize_interface.assert_called_once_with(self.config)
            params.return_value.ShowModal.assert_called_once_with()
            handlers.export_config.assert_called_once_with(self.config.confname)
            self.app.on_data_collector()
            collector.assert_called_once_with(None, "Data Collector", config=self.config, pks=self.eng.pks,
                                              directory="samples", hdf_file="sample.hdf5")
            self.app.on_ultra_meta()
            ultra.assert_called_once_with(None, "Ultra Meta Data Collector", config=self.config, directory="samples")

    def test_waters_converter_wizard_shows_and_runs_its_frame(self):
        from unidec.metaunidec.meta_import_wizard import meta_import_wizard

        with (
            patch.object(self.gui.wx, "App") as app,
            patch.object(meta_import_wizard, "ImportWizard") as wizard,
        ):
            self.app.on_wizard()
        app.assert_called_once_with(False)
        wizard.assert_called_once_with(None)
        wizard.return_value.Show.assert_called_once_with()
        app.return_value.MainLoop.assert_called_once_with()

    def test_help_handlers_open_their_documented_topic(self):
        names = (
            "on_getting_started", "on_import_window", "on_plot_window", "on_peak_window", "on_data_processing",
            "on_unidec_parameters", "on_additional_filters", "on_peak_selection", "on_additional_plotting",
            "on_auto_import_help", "on_presets_help", "on_batch_help", "on_peak_width_tool_help",
            "on_oligomer_help", "on_auto_match_help", "on_animate_help", "on_autocorr_help", "on_fft_help",
            "on_baseline_help",
        )
        for topic, name in enumerate(names, start=1):
            with self.subTest(topic=name), patch.object(self.gui, "HelpDlg") as dialog:
                getattr(self.app, name)()
                dialog.assert_called_once_with(topic)
                dialog.return_value.Show.assert_called_once_with()
