"""Test UniChromCD presenter actions at the engine and wx window boundaries."""

import importlib.util
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch, sentinel

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("wx"), "wxPython is not installed")
class TestUniChromCDPresenter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec import UniChromCD
        from unidec.modules.unidec_data import ChromatogramContainer

        cls.gui = UniChromCD
        cls.container_type = ChromatogramContainer

    def setUp(self):
        self.app = self.gui.UniChromCDApp.__new__(self.gui.UniChromCDApp)
        self.app.eng = self.eng = create_autospec(self.gui.HTEng.UniChromCDEng, instance=True,
                                                  data=Mock(), pks=Mock())
        self.app.view = self.view = Mock()
        self.app.showht = self.app.showccs = False
        self.app.infile = None
        self.eng.config = self.config = SimpleNamespace(
            confname="sample_conf.dat", cdchrom="sample_chroms.txt", datanorm=0,
            chromatogram_type=0, chromatogram_norm=1, separation=0.25,
            HTxaxis="Time", showlegends=True, demultiplexmode="HT",
            startz=2, endz=8, massbins=10, adductmass=1.0, massdatnorm=2.,
            cmap="viridis", integrateub="15", integratelb="-5", peakwindow=20,
            recentfileCD="recent-cd.txt", cdms_defaults=Mock(),
        )
        self.eng.cc = self.container_type()
        self.eng.farray = np.ones((3, 4))
        self.eng.fulltime = np.array([1., 2., 4.])
        self.eng.fullscans = np.array([10, 20, 30])
        self.eng.decontime = np.array([0.1, 0.25])
        self.eng.deconscans = np.array([2, 5])
        self.eng.fulltic = np.array([8., 4., 2.])
        self.raw = np.column_stack((self.eng.fulltime, self.eng.fulltic))
        self.ht = np.column_stack((self.eng.decontime, [6., 3.]))
        self.ccs = np.array([[100., 4.], [110., 2.]])
        self.mz = (100., 120.)
        self.z = (3., 5.)
        self.mass = (1000., 1200.)
        self.swoop = (110., 4., 2., 1.)
        self.eng.mstack = self.eng.mstack_ht = self.eng.ccsstack_ht = None
        self.eng.fullhstack = self.eng.fullhstack_ht = None
        self.eng.get_tic.return_value = self.raw
        self.eng.get_bpc.return_value = self.raw
        self.eng.get_eic.return_value = self.raw
        self.eng.get_swoop_eic.return_value = self.raw
        self.eng.get_mass_eic.return_value = self.raw
        self.eng.get_ccs_eic.return_value = self.ccs
        self.eng.eic_ht.return_value = (self.ht, self.raw)
        self.eng.convert_trace_to_ccs.return_value = (self.ccs, 4.2, 110.4)
        self.eng.mass_tic, self.eng.mass_tic_ht = self.raw, self.ht
        self.app.export_config = Mock()
        self.app.import_config = Mock()
        output = patch("builtins.print")
        self.output = output.start()
        self.addCleanup(output.stop)

    def stub_handlers(self, *names):
        handlers = Mock()
        for name in names:
            setattr(self.app, name, getattr(handlers, name))
        return handlers

    def test_startup_loads_cd_defaults_and_requested_paths(self):
        handlers = self.stub_handlers("read_recent", "cleanup_recent_file", "on_load_default", "on_open_file")
        handlers.read_recent.return_value = ["old.npz"]
        paths = [os.path.join("samples", name) for name in ("from-path.npz", "from-argv.npz")]
        with (
            patch.object(self.gui.HTEng, "UniChromCDEng", return_value=self.eng),
            patch.object(self.gui.ChromCDWindow, "CDMainwindow", return_value=self.view) as window,
        ):
            self.app.init(ignore_args=True)
            handlers.on_open_file.assert_not_called()
            self.app.infile = paths[1]
            self.app.init(path=paths[0])
            self.assertEqual(handlers.on_open_file.call_args_list, [
                call("from-path.npz", "samples"), call("from-argv.npz", "samples"),
            ])
        window.assert_called_with(self.app, "UniChrom for CD-MS Data", self.config)
        handlers.cleanup_recent_file.assert_called_with(["old.npz"])
        self.view.menu.update_recent.assert_called_with()
        handlers.on_load_default.assert_called_with(0)
        self.config.cdms_defaults.assert_called_with()
        self.app.import_config.assert_called_with()
        self.assertEqual(self.config.recentfile, "recent-cd.txt")
        self.assertFalse(self.app.showht)
        self.assertFalse(self.app.showccs)

    def test_open_and_dataprep_clear_previous_traces_before_refreshing(self):
        handlers = self.stub_handlers("on_open_cdms_file", "load_chroms", "dataprep", "make_tic_plot")
        self.eng.cc.add_chromatogram(self.raw, label="old")
        handlers.on_open_cdms_file.side_effect = lambda *a, **kw: self.assertEqual(self.eng.cc.chromatograms, [])
        self.app.on_open_file("new.npz", "samples", path="explicit.npz", refresh=True)
        self.assertEqual(handlers.mock_calls, [
            call.on_open_cdms_file("new.npz", "samples", path="explicit.npz", refresh=True),
            call.load_chroms(self.config.cdchrom),
        ])
        handlers.reset_mock()
        self.eng.cc.add_chromatogram(self.raw, label="new")
        handlers.dataprep.side_effect = lambda: self.assertEqual(self.eng.cc.chromatograms, [])
        self.app.on_dataprep_button()
        self.assertEqual(handlers.mock_calls, [call.dataprep(), call.make_tic_plot()])

    def test_replot_and_ignore_actions_refresh_the_selected_list(self):
        handlers = self.stub_handlers("makeplot6", "plot_chromatograms")
        self.app.on_replot()
        self.assertEqual(handlers.mock_calls, [call.makeplot6(), call.plot_chromatograms()])
        self.assertEqual(self.app.export_config.call_count, 2)
        replacement = self.container_type()
        self.view.chrompanel.list.get_data.return_value = replacement
        self.app.on_ignore_repopulate()
        self.assertIs(self.eng.cc, replacement)
        self.assertEqual(handlers.plot_chromatograms.call_count, 2)

    def test_switching_summary_type_replaces_tic_or_bpc_and_keeps_eics(self):
        handlers = self.stub_handlers("plot_chromatograms")
        extracted = self.eng.cc.add_chromatogram(self.raw, label="Extraction")
        self.eng.cc.add_chromatogram(self.raw, label="TIC")
        self.view.controls.ctlchromatogram.GetSelection.return_value = 1
        for farray in (None, np.empty((0, 4))):
            self.eng.farray = farray
            self.app.on_chromatogram_type()
        handlers.plot_chromatograms.assert_not_called()
        self.eng.farray = np.ones((3, 4))
        for selection, label, getter in ((1, "BPC", self.eng.get_bpc), (0, "TIC", self.eng.get_tic)):
            with self.subTest(label=label):
                self.view.controls.ctlchromatogram.GetSelection.return_value = selection
                self.app.on_chromatogram_type()
                getter.assert_called_once_with(normalize=0)
                self.assertEqual([c.label for c in self.eng.cc.chromatograms], ["Extraction", label])
                self.assertIs(self.eng.cc.chromatograms[0], extracted)
                handlers.plot_chromatograms.assert_called_with(save=False)

    def test_spectrum_and_full_stack_deconvolution_report_progress(self):
        handlers = self.stub_handlers("plot_chromatograms", "refresh_eics")
        self.app.on_unidec_button()
        self.app.showht = True
        self.app.on_unidec_button()
        self.assertEqual(self.eng.run_deconvolution.call_args_list, [call(), call(process_data=True)])
        self.assertEqual(handlers.plot_chromatograms.call_count, 2)
        self.view.SetStatusText.reset_mock()
        self.app.on_unidec_stack_button()
        self.app.export_config.assert_called_with(self.config.confname)
        self.eng.decon_full_stack.assert_called_once_with()
        handlers.refresh_eics.assert_called_once_with()
        self.assertEqual(self.view.SetStatusText.call_args_list, [
            call("Deconvolving", number=5), call("Finished", number=5),
        ])

    def test_demultiplexed_stack_refreshes_only_after_both_steps_succeed(self):
        handlers = self.stub_handlers("run_all_ht", "refresh_eics")
        self.app.on_unidec_demult_stack_button()
        handlers.run_all_ht.assert_called_once_with()
        self.eng.decon_full_stack.assert_not_called()
        self.view.SetStatusText.assert_called_with("Demultiplexing failed", number=5)
        self.eng.fullhstack_ht = sentinel.demultiplexed_stack
        self.eng.decon_full_stack.return_value = None
        self.app.on_unidec_demult_stack_button()
        self.eng.decon_full_stack.assert_called_once_with(
            hstack=sentinel.demultiplexed_stack, chromaxis=self.eng.decontime,
        )
        self.view.SetStatusText.assert_called_with("Deconvolution failed", number=5)
        handlers.refresh_eics.assert_not_called()
        self.assertFalse(self.app.showht)
        self.eng.decon_full_stack.return_value = sentinel.deconvolved_stack
        self.app.on_unidec_demult_stack_button()
        self.assertIs(self.eng.fullhstack_ht, sentinel.deconvolved_stack)
        self.assertTrue(self.app.showht)
        handlers.refresh_eics.assert_called_once_with()
        self.view.SetStatusText.assert_called_with("Finished", number=5)

    def test_peak_picking_uses_configured_bounds_or_peak_window(self):
        handlers = self.stub_handlers("pick_peaks", "add_mass_eic", "plot_chromatograms")
        self.eng.pks.peaks = [SimpleNamespace(mass=1000, color="blue")]
        self.app.on_pick_peaks()
        handlers.add_mass_eic.assert_not_called()
        self.eng.mstack = sentinel.mass_stack
        self.app.on_pick_peaks()
        self.config.integrateub = self.config.integratelb = ""
        self.app.on_pick_peaks()
        self.assertEqual(handlers.add_mass_eic.call_args_list, [
            call([995., 1015.], color="blue", plot=False, label="Mass EIC: 1000"),
            call([980., 1020.], color="blue", plot=False, label="Mass EIC: 1000"),
        ])
        self.assertEqual(handlers.pick_peaks.call_count, 3)

    def test_mass_eic_rounds_bounds_and_attaches_available_traces(self):
        handlers = self.stub_handlers("run_all_mass_transform", "plot_chromatograms")
        self.app.add_mass_eic([1003, 1197], plot=False)
        handlers.run_all_mass_transform.assert_called_once_with()
        handlers.plot_chromatograms.assert_not_called()
        raw = self.eng.cc.chromatograms[0]
        self.assertEqual(raw.label, "Mass: 1000.0-1200.0 z: 2-8")
        np.testing.assert_array_equal(raw.massrange, self.mass)
        np.testing.assert_array_equal(raw.zrange, [2, 8])
        self.assertIsNone(raw.decondat)
        self.assertIsNone(raw.ccsdat)
        self.eng.mstack = sentinel.raw_stack
        self.eng.mstack_ht = sentinel.ht_stack
        self.eng.ccsstack_ht = sentinel.ccs_stack
        self.eng.get_mass_eic.side_effect = [self.raw, self.ht]
        self.app.add_mass_eic([1003, 1197], [3.1, 4.8], color="blue", label="Target", ccs=True)
        trace = self.eng.cc.chromatograms[-1]
        self.assertTrue(trace.massmode)
        self.assertEqual((trace.label, trace.color), ("Target", "blue"))
        np.testing.assert_array_equal(trace.zrange, self.z)
        self.assertIs(trace.decondat, self.ht)
        self.assertIs(trace.ccsdat, self.ccs)
        self.assertEqual(self.eng.get_mass_eic.call_args.kwargs, {"ht": True})
        handlers.plot_chromatograms.assert_called_once_with()

    def test_add_eic_uses_swoop_only_when_both_centers_are_valid(self):
        handlers = self.stub_handlers("plot_chromatograms")
        for selection in (None, (-1, 4), (110, -1)):
            self.app.add_eic(self.mz, self.z, sarray=selection, label="Rectangular", plot=False)
        self.assertEqual(self.eng.get_eic.call_args_list, [call(self.mz, self.z, normalize=0)] * 3)
        self.eng.get_swoop_eic.assert_not_called()
        handlers.plot_chromatograms.assert_not_called()
        self.app.add_eic(None, None, sarray=self.swoop)
        self.eng.get_swoop_eic.assert_called_once_with(self.swoop, normalize=0)
        self.assertEqual(self.eng.cc.chromatograms[-1].sarray, self.swoop)
        handlers.plot_chromatograms.assert_called_once_with()

    def test_mz_and_swoop_selections_route_by_mode_and_control_key(self):
        handlers = self.stub_handlers("add_eic", "run_eic_ht")
        self.view.plot1.subplot1.get_xlim.return_value = self.mz
        self.view.plot1.subplot1.get_ylim.return_value = self.z
        event = SimpleNamespace(sarray=self.swoop)
        with (
            patch.object(self.gui.wx, "GetKeyState", return_value=True) as ctrl,
            patch.object(self.gui, "get_color_from_index", return_value="purple"),
        ):
            self.app.on_select_mzz_region()
            self.app.on_select_swoop(event)
            self.assertEqual(handlers.mock_calls, [])
            self.view.plot1.reset_zoom.assert_not_called()
            ctrl.return_value = False
            for showht, showccs, handler in (
                (False, False, handlers.add_eic),
                (True, False, handlers.run_eic_ht),
                (False, True, handlers.run_eic_ht),
            ):
                with self.subTest(showht=showht, showccs=showccs):
                    handler.reset_mock()
                    self.app.showht, self.app.showccs = showht, showccs
                    self.app.on_select_mzz_region()
                    self.app.on_select_swoop(event)
                    self.assertEqual(handler.call_args_list, [
                        call(self.mz, self.z, color="purple"),
                        call(None, None, color="purple", sarray=self.swoop),
                    ])
        self.assertEqual(self.eng.sarray, self.swoop)
        self.assertEqual(self.view.plot1.reset_zoom.call_count, 3)

    def test_mass_plot_selections_restore_daltons_and_optional_ccs(self):
        handlers = self.stub_handlers("add_mass_eic")
        for callback, plot, extra in (
            (self.app.on_select_massz_range, self.view.plot5, (self.z,)),
            (self.app.on_select_mass_range, self.view.plot2, ()),
        ):
            plot.kdnorm = 1000
            plot.get_limits.return_value = ((1., 1.2), self.z)
            with (
                patch.object(self.gui.wx, "GetKeyState", return_value=True) as ctrl,
                patch.object(self.gui, "get_color_from_index", return_value="blue"),
            ):
                handlers.reset_mock()
                callback()
                handlers.add_mass_eic.assert_not_called()
                plot.reset_zoom.assert_not_called()
                ctrl.return_value = False
                for stack, options in ((None, {}), (sentinel.ccs_stack, {"ccs": True})):
                    self.eng.ccsstack_ht = stack
                    callback()
                    args, kwargs = handlers.add_mass_eic.call_args
                    np.testing.assert_array_equal(args[0], self.mass)
                    self.assertEqual(args[1:], extra)
                    self.assertEqual(kwargs, {"color": "blue", "plot": True, **options})


    def test_eic_demultiplex_rebuilds_mass_stack_once_and_skips_summaries(self):
        handlers = self.stub_handlers("plot_chromatograms")
        summary = self.eng.cc.add_chromatogram(self.raw, label="TIC")
        rectangular = self.eng.cc.add_chromatogram(self.raw, mzrange=self.mz, zrange=self.z)
        self.app.showccs = True
        self.app.on_run_eic_ht()
        self.eng.run_all_ht.assert_not_called()
        self.assertIsNone(summary.decondat)
        self.assertIs(rectangular.decondat, self.ht)
        mass = self.eng.cc.add_chromatogram(self.raw, massrange=self.mass, zrange=self.z)
        self.eng.get_mass_eic.side_effect = [self.raw, self.ht]
        self.app.on_run_eic_ht()
        self.eng.run_all_ht.assert_called_once_with()
        self.eng.transform_stacks.assert_called_once_with()
        self.assertEqual(self.eng.get_mass_eic.call_args_list, [
            call(self.mass, self.z), call(self.mass, self.z, ht=True),
        ])
        self.assertIs(mass.decondat, self.ht)
        self.assertTrue(self.app.showht)
        self.assertFalse(self.app.showccs)
        self.assertEqual(handlers.plot_chromatograms.call_count, 2)

    def test_trace_ccs_converts_existing_ht_or_derives_missing_ht(self):
        handlers = self.stub_handlers("plot_chromatograms")
        summary = self.eng.cc.add_chromatogram(self.raw, label="BPC")
        existing = self.eng.cc.add_chromatogram(self.raw, decondat=self.ht, mzrange=self.mz, zrange=self.z)
        missing = self.eng.cc.add_chromatogram(self.raw, sarray=self.swoop)
        self.app.on_run_eic_ccs()
        self.assertIsNone(summary.ccsdat)
        self.eng.eic_ht.assert_called_once_with(missing.mzrange, missing.zrange, normalize=0, sarray=self.swoop)
        self.assertEqual(self.eng.convert_trace_to_ccs.call_count, 2)
        for chrom in (existing, missing):
            self.assertIs(chrom.ccsdat, self.ccs)
            self.assertIs(chrom.decondat, self.ht)
            self.assertEqual(chrom.label, "Avg. m/z: 110 z: 4")
        self.assertTrue(self.app.showccs)
        handlers.plot_chromatograms.assert_called_once_with()

    def test_ccs_extraction_preserves_mass_traces_and_user_labels(self):
        self.stub_handlers("plot_chromatograms")
        mass = self.eng.cc.add_chromatogram(self.raw, massrange=self.mass, zrange=self.z, label="Mass target")
        mz = self.eng.cc.add_chromatogram(self.raw, mzrange=self.mz, zrange=self.z, label="m/z target")
        self.app.on_run_eic_ccs()
        self.eng.ccs_transform_stacks.assert_called_once_with()
        self.eng.get_ccs_eic.assert_called_once_with(self.mass, self.z, normalize=0)
        self.eng.eic_ht.assert_called_once_with(self.mz, self.z, normalize=0, sarray=mz.sarray)
        self.assertIs(mass.chromdat, self.raw)
        self.assertIs(mass.ccsdat, self.ccs)
        self.assertEqual([mass.label, mz.label], ["Mass target", "m/z target"])

    def test_run_single_eic_ht_retains_signal_when_ccs_conversion_fails(self):
        handlers = self.stub_handlers("plot_chromatograms")
        self.app.run_eic_ht(self.mz, self.z)
        self.eng.convert_trace_to_ccs.assert_not_called()
        chrom = self.eng.cc.chromatograms[-1]
        self.assertIs(chrom.decondat, self.ht)
        self.assertIsNone(chrom.ccsdat)
        self.app.showccs = True
        self.app.run_eic_ht(self.mz, self.z, color="green")
        self.assertEqual(self.eng.cc.chromatograms[-1].label, "Avg. m/z: 110 z: 4")
        self.assertIs(self.eng.cc.chromatograms[-1].ccsdat, self.ccs)
        self.eng.convert_trace_to_ccs.side_effect = ValueError("uncalibrated")
        self.app.run_eic_ht(None, None, sarray=self.swoop)
        chrom = self.eng.cc.chromatograms[-1]
        self.assertIs(chrom.decondat, self.ht)
        self.assertIsNone(chrom.ccsdat)
        self.assertEqual(chrom.sarray, self.swoop)
        self.output.assert_called_with("Failed to convert to CCS")
        self.assertTrue(self.app.showht)
        self.assertEqual(handlers.plot_chromatograms.call_count, 3)

    def test_demultiplexes_tic_and_bpc_from_the_correct_sources(self):
        handlers = self.stub_handlers("plot_chromatograms")
        self.eng.tic_ht.return_value = self.ht
        self.eng.run_all_ht.return_value = self.ht, self.eng.fulltic
        self.eng.fullhstack_ht = sentinel.ht_stack
        for selection, label in ((0, "TIC"), (1, "BPC")):
            with self.subTest(label=label):
                self.config.chromatogram_type = selection
                self.eng.get_bpc.side_effect = [self.raw, self.ht] if selection else None
                self.app.showccs = True
                self.app.on_run_tic_ht()
                trace = self.eng.cc.chromatograms[-1]
                self.assertEqual((trace.label, trace.color), (label, "black"))
                np.testing.assert_array_equal(trace.chromdat, self.raw)
                self.assertIs(trace.decondat, self.ht)
                handlers.plot_chromatograms.assert_called_with(save=False)
                self.assertTrue(self.app.showht)
                self.assertFalse(self.app.showccs)
                self.eng.get_bpc.side_effect = [self.raw, self.ht] if selection else None
                self.app.on_run_all_ht()
                trace = self.eng.cc.chromatograms[-1]
                self.assertEqual((trace.label, trace.color), ("DM_" + label, "gold"))
                np.testing.assert_array_equal(trace.chromdat, self.raw)
                self.assertIs(trace.decondat, self.ht)
                handlers.plot_chromatograms.assert_called_with()
        self.eng.tic_ht.assert_called_once_with(normalize=0)
        self.assertEqual(self.eng.run_all_ht.call_count, 3)
        self.assertEqual(self.eng.get_bpc.call_args_list, [
            call(normalize=0),
            call(sentinel.ht_stack, chromaxis=self.eng.decontime, normalize=0),
        ] * 2)

    def test_mass_transform_adds_raw_and_optional_demultiplexed_mass_tic(self):
        handlers = self.stub_handlers("plot_chromatograms")
        for stack, expected in ((None, None), (sentinel.mass_stack_ht, self.ht)):
            self.eng.mstack_ht = stack
            self.app.run_all_mass_transform()
            self.assertEqual(len(self.eng.cc.chromatograms), 1)
            trace = self.eng.cc.chromatograms[0]
            self.assertEqual(trace.label, "Mass_TIC")
            self.assertTrue(trace.massmode)
            self.assertIs(trace.chromdat, self.raw)
            self.assertIs(trace.decondat, expected)
        self.assertEqual(self.eng.transform_stacks.call_count, 2)
        self.assertEqual(handlers.plot_chromatograms.call_count, 2)

    def test_full_ccs_transform_updates_only_summary_chromatograms(self):
        handlers = self.stub_handlers("plot_chromatograms")
        summary = self.eng.cc.add_chromatogram(self.raw, label="Mass_TIC")
        extraction = self.eng.cc.add_chromatogram(self.raw, label="Target")
        self.eng.ccs_transform_stacks.return_value = self.ccs
        self.app.on_run_ccs()
        self.assertTrue(self.app.showccs)
        self.assertIs(summary.ccsdat, self.ccs)
        self.assertIsNone(extraction.ccsdat)
        self.app.export_config.assert_called_once_with(self.config.confname)
        handlers.plot_chromatograms.assert_called_once_with()

    def test_time_selections_dispatch_and_draw_zero_based_overlays(self):
        handlers = self.stub_handlers("plot_chromatograms", "run_all_ht")
        self.eng.harray = np.array([[2, 4], [1, 3]])
        limits = (0.1, 0.6)
        for plot in (self.view.plottic, self.view.plotdecontic):
            plot.subplot1.get_xlim.return_value = limits
            plot.subplot1.get_ylim.return_value = (-2., 9.)
        with patch.object(self.gui.wx, "GetKeyState", return_value=True) as ctrl:
            self.app.on_select_time_range()
            self.app.on_select_time_range_decon()
            self.app.showht = True
            self.app.on_select_time_range_decon()
            self.assertEqual(handlers.run_all_ht.call_count, 2)
            self.eng.fullhstack_ht = sentinel.ht_stack
            self.app.on_select_time_range_decon()
            self.eng.select_ht_range.assert_not_called()
            self.eng.select_raw_range.assert_not_called()
            ctrl.return_value = False
            self.app.on_select_time_range()
            self.app.on_select_time_range_decon()
        self.eng.select_raw_range.assert_called_once_with(range=limits)
        self.eng.select_ht_range.assert_called_once_with(range=limits)
        for plot in (self.view.plottic, self.view.plotdecontic):
            plot.reset_zoom.assert_called_once_with()
            plot.add_rect.assert_called_once_with(
                0.1, 0., 0.5, 9., edgecolor="red", facecolor="red", nopaint=False,
            )
        self.assertEqual(self.view.SetStatusText.call_args_list, [
            call("Raw # Ions: 10", number=2), call("HT # Ions: 10", number=2),
        ])

    def test_load_chroms_round_trips_raw_and_mass_extractions(self):
        handlers = self.stub_handlers("plot_chromatograms")
        self.eng.cc.add_chromatogram(self.raw, mzrange=self.mz, zrange=self.z, label="Target")
        self.eng.cc.add_chromatogram(self.raw, massrange=self.mass, zrange=self.z, label="Mass target")
        with TemporaryDirectory() as directory:
            self.config.cdchrom = os.path.join(directory, "chroms.txt")
            self.app.save_chroms()
            self.eng.cc.clear()

            def build_mass_stack():
                self.eng.mstack = sentinel.raw_stack

            self.eng.transform_stacks.side_effect = build_mass_stack
            self.app.load_chroms(fname=self.config.cdchrom)
        self.eng.transform_stacks.assert_called_once_with()
        self.assertEqual([c.label for c in self.eng.cc.chromatograms], ["Target", "Mass target"])
        raw, mass = self.eng.cc.chromatograms
        self.assertEqual((raw.color, mass.color), ("#000000", "#000000"))
        self.assertEqual(raw.mzrange, list(self.mz))
        self.assertTrue(mass.massmode)
        np.testing.assert_array_equal(mass.massrange, self.mass)
        handlers.plot_chromatograms.assert_called_once_with()

    def test_load_chroms_handles_legacy_rows_and_skips_summary_or_invalid_rows(self):
        handlers = self.stub_handlers("add_mass_eic", "add_eic", "plot_chromatograms")
        self.eng.mstack = sentinel.mass_stack
        self.app.load_chroms()
        self.app.load_chroms(fname="missing-chromatogram-for-test.txt")
        self.app.load_chroms(array=np.array([]))
        handlers.plot_chromatograms.assert_not_called()
        legacy = np.array(["Mass: 1000-1200 z: 3-5", "blue", "0", "-1", "-1", "3", "5", "8", "False"])
        self.app.load_chroms(array=legacy)
        handlers.add_mass_eic.assert_called_once_with(
            list(self.mass), list(self.z), color="blue", label=legacy[0], plot=False,
        )
        self.eng.transform_stacks.assert_not_called()

        def row(label, mz=(-1, -1), swoop=(-1, -1, -1, -1), mass=(-1, -1), massmode=False):
            return [label, "green", 0, *mz, *self.z, 8, False, *swoop, *mass, massmode]

        rows = np.array([
            row("TIC"), row("BPC"), row("HT generated"),
            row("Mass: invalid"), row("Mass: 1000"), row("Missing mass range", massmode=True),
            row("Malformed mass range", mass=("bad", 1200), massmode=True),
            row("Incomplete swoop", swoop=(110, -1, 2, 1)),
            row("Swoop", swoop=self.swoop),
        ])
        self.app.load_chroms(array=rows)
        handlers.add_eic.assert_called_once_with(
            [-1., -1.], list(self.z), color="green", label="Swoop", sarray=list(self.swoop), plot=False,
        )
        self.assertEqual(handlers.add_mass_eic.call_count, 1)
        self.assertEqual(handlers.plot_chromatograms.call_count, 2)
        self.output.assert_any_call("Skipping chromatogram with no saved extraction range:", "Mass: invalid")
        self.output.assert_any_call("Skipping chromatogram with no saved extraction range:", "Malformed mass range")

    def test_saved_mz_eics_restore_automatic_and_user_labels(self):
        self.stub_handlers("plot_chromatograms")
        self.app.showccs = True
        self.app.run_eic_ht(self.mz, self.z)
        self.app.add_eic((120., 140.), self.z, label="Target")
        with TemporaryDirectory() as directory:
            self.config.cdchrom = os.path.join(directory, "chroms.txt")
            self.app.save_chroms()
            self.eng.cc.clear()
            self.app.load_chroms(fname=self.config.cdchrom)

        automatic, custom = self.eng.cc.chromatograms
        self.assertEqual(automatic.label, "Avg. m/z: 110 z: 4")
        self.assertEqual(custom.label, "Target")
        self.eng.convert_trace_to_ccs.return_value = (self.ccs, 5., 115.)
        self.app.on_run_eic_ccs()
        self.assertEqual(automatic.label, "Avg. m/z: 115 z: 5")
        self.assertEqual(automatic.auto_label, automatic.label)
        self.assertEqual(custom.label, "Target")

    def test_load_dialog_is_destroyed_on_cancel_success_and_read_failure(self):
        handlers = self.stub_handlers("load_chroms")
        dialog = Mock()
        dialog.GetPath.return_value = "chroms.txt"
        with patch.object(self.gui.wx, "FileDialog", return_value=dialog) as file_dialog:
            dialog.ShowModal.return_value = self.gui.wx.ID_CANCEL
            self.app.on_load_chroms()
            handlers.load_chroms.assert_not_called()
            dialog.ShowModal.return_value = self.gui.wx.ID_OK
            self.app.on_load_chroms()
            handlers.load_chroms.assert_called_once_with(fname="chroms.txt")
            handlers.load_chroms.side_effect = ValueError("bad file")
            with self.assertRaisesRegex(ValueError, "bad file"):
                self.app.on_load_chroms()
        file_dialog.assert_called_with(self.view, "Choose a file")
        self.assertEqual(dialog.Destroy.call_count, 3)

    def test_refresh_eics_preserves_summaries_and_rebuilds_extractions_by_mode(self):
        handlers = self.stub_handlers("plot_chromatograms", "add_mass_eic", "add_eic", "run_eic_ht")
        self.app.refresh_eics()
        self.eng.transform_stacks.assert_not_called()
        for mode in ("raw", "HT", "CCS"):
            with self.subTest(mode=mode):
                self.eng.cc.clear()
                self.eng.cc.add_chromatogram(self.raw, label="TIC")
                self.eng.cc.add_chromatogram(self.raw, decondat=self.ht, label="DM_TIC")
                self.eng.cc.add_chromatogram(self.raw, massrange=self.mass, zrange=self.z, label="Mass target")
                self.eng.cc.add_chromatogram(
                    self.raw, zrange=self.z, mzrange=self.mz, sarray=self.swoop, label="Target",
                )
                self.config.chromatogram_type = int(mode != "raw")
                self.app.showht, self.app.showccs = mode == "HT", mode == "CCS"
                handlers.reset_mock()
                self.app.refresh_eics()
                labels = ["TIC" if mode == "raw" else "BPC", "DM_TIC"]
                self.assertEqual([c.label for c in self.eng.cc.chromatograms], labels)
                self.assertIs(self.eng.cc.chromatograms[-1].decondat, self.ht)
                handlers.add_mass_eic.assert_called_once_with(
                    self.mass, self.z, color="#000000", label="Mass target", plot=False,
                )
                expected = handlers.add_eic if mode == "raw" else handlers.run_eic_ht
                expected.assert_called_once_with(self.mz, self.z, color="#000000", sarray=self.swoop, label="Target")
                handlers.plot_chromatograms.assert_called_once_with()
        self.assertEqual(self.eng.transform_stacks.call_count, 3)
        self.eng.ccs_transform_stacks.assert_called_once_with()
        self.eng.get_tic.assert_called_once_with(normalize=0)
        self.assertEqual(self.eng.get_bpc.call_args_list, [call(normalize=0)] * 2)

    def test_refresh_keeps_mz_labels_automatic_or_user_defined_through_ccs(self):
        self.stub_handlers("plot_chromatograms")
        for mode in ("raw", "HT", "CCS"):
            with self.subTest(mode=mode):
                self.eng.cc.clear()
                self.app.showccs = True
                self.eng.convert_trace_to_ccs.return_value = (self.ccs, 4., 110.)
                self.app.run_eic_ht(self.mz, self.z)
                custom = self.eng.cc.add_chromatogram(self.raw, mzrange=(120., 140.), zrange=self.z)
                custom.label = "Target"
                self.app.showht, self.app.showccs = mode == "HT", mode == "CCS"
                self.eng.convert_trace_to_ccs.return_value = (self.ccs, 5., 115.)

                self.app.refresh_eics()

                automatic, custom = self.eng.cc.chromatograms
                expected = "Avg. m/z: 115 z: 5" if mode == "CCS" else "m/z: 100-120 z: 3-5"
                self.assertEqual(automatic.label, expected)
                self.assertEqual(automatic.auto_label, expected)
                self.assertEqual(custom.label, "Target")
                self.eng.convert_trace_to_ccs.return_value = (self.ccs, 3., 105.)
                self.app.on_run_eic_ccs()
                self.assertEqual(automatic.label, "Avg. m/z: 105 z: 3")
                self.assertEqual(automatic.auto_label, automatic.label)
                self.assertEqual(custom.label, "Target")


    def test_plot_chromatograms_layers_raw_ht_and_ccs_without_mutating_signal(self):
        handlers = self.stub_handlers("makeplot1", "save_chroms", "plot_mass_for_eic")
        empty = self.eng.cc.add_chromatogram(self.raw, label="empty")
        empty.chromdat = np.empty((0, 2))
        ignored = self.eng.cc.add_chromatogram(self.raw, label="ignored")
        ignored.ignore = 1
        first = self.eng.cc.add_chromatogram(
            self.raw, self.ht, self.ccs, label="first", mzrange=self.mz, zrange=self.z, color="red",
        )
        second = self.eng.cc.add_chromatogram(self.raw, self.ht, self.ccs, label="second", sarray=self.swoop)
        invalid = self.eng.cc.add_chromatogram(self.raw, label="invalid")
        self.config.showlegends = False
        for mz, z, swoop in (
            ((-1, 120), self.z, (-1, 4)),
            (self.mz, (-1, 5), (110, -1)),
            ((100, -1), self.z, None),
            (self.mz, (3, -1), None),
        ):
            invalid.mzrange, invalid.zrange, invalid.sarray = mz, z, swoop
            self.eng.cc.chromatograms = [empty, ignored, invalid]
            self.view.plottic.flag = self.view.plotdecontic.flag = False
            self.app.plot_chromatograms(save=False)
        self.view.plot1.add_rect.assert_not_called()
        self.view.plot1.draw_mz_curve.assert_not_called()
        self.view.plotdecontic.repaint.assert_not_called()
        self.view.plottic.add_legend.assert_not_called()
        handlers.save_chroms.assert_not_called()
        self.eng.cc.chromatograms = [ignored, first, second]

        def start_trace(plot):
            plot.flag = True

        for plot in (self.view.plottic, self.view.plotdecontic):
            plot.plotrefreshtop.side_effect = lambda *args, plot=plot, **kwargs: start_trace(plot)

        for axis, showccs in (("Time", False), ("Scans", False), ("Time", True), ("Scans", True)):
            with self.subTest(axis=axis, showccs=showccs):
                self.config.HTxaxis = axis
                self.config.showlegends = axis == "Time"
                self.app.showccs = showccs
                for plot in (self.view.plottic, self.view.plotdecontic):
                    plot.reset_mock()
                    plot.flag = False
                self.view.plot1.reset_mock()
                self.app.plot_chromatograms()
                self.view.chrompanel.list.populate.assert_called_with(self.eng.cc)
                self.view.SetStatusText.assert_called_with("# Ions: 3", number=2)
                self.view.plot1.add_rect.assert_called_once_with(
                    100., 3., 20., 2., edgecolor="red", facecolor="red", nopaint=True,
                )
                self.view.plot1.draw_mz_curve.assert_called_once_with(
                    self.swoop, color=second.color, repaint=False, adduct_mass=1.,
                )
                for plot, trace, expected_y, label in (
                    (self.view.plottic, self.raw, [1., 0.5, 0.25], "Time"),
                    (self.view.plotdecontic, self.ccs if showccs else self.ht,
                     [4., 2.] if showccs else [1., 0.5], "CCS (\u212B\u00B2)" if showccs else "Time"),
                ):
                    args, options = plot.plotrefreshtop.call_args
                    np.testing.assert_array_equal(args[0], np.arange(len(trace)) if axis == "Scans" else trace[:, 0])
                    np.testing.assert_array_equal(args[1], expected_y)
                    self.assertEqual(options["xlabel"], "Scan Number" if axis == "Scans" else label)
                    add_args, add_options = plot.plotadd.call_args
                    np.testing.assert_array_equal(add_args[1], np.array(expected_y) - 0.25)
                    self.assertEqual(add_options["newlabel"], "second")
                    self.assertEqual(plot.add_legend.call_count, int(self.config.showlegends))
                    plot.repaint.assert_called_once_with(resetzoom=True)
        np.testing.assert_array_equal(self.raw[:, 1], [8., 4., 2.])
        np.testing.assert_array_equal(self.ht[:, 1], [6., 3.])
        np.testing.assert_array_equal(self.ccs[:, 1], [4., 2.])
        self.assertEqual(handlers.save_chroms.call_count, 4)
        self.assertEqual(handlers.plot_mass_for_eic.call_count, 8)

    def test_mass_display_routes_all_extraction_modes_and_keeps_engine_data(self):
        handlers = self.stub_handlers("makeplot2", "makeplot3", "makeplot4")
        original = np.array([[1000., 6.], [1200., 12.]])
        extracted = SimpleNamespace(massdat=original, zdat=self.ht, data2=self.raw)
        for getter in (self.eng.extract_swoop_subdata, self.eng.extract_mass_subdata, self.eng.extract_subdata):
            getter.return_value = extracted
        summary = self.eng.cc.add_chromatogram(self.raw, label="BPC")
        swoop = self.eng.cc.add_chromatogram(self.raw, sarray=self.swoop)
        mass = self.eng.cc.add_chromatogram(self.raw, massrange=self.mass, zrange=self.z, label="Mass")
        rectangular = self.eng.cc.add_chromatogram(self.raw, mzrange=self.mz, zrange=self.z)
        self.eng.cc.add_chromatogram(self.raw, label="missing mass", massmode=True).massrange = None
        self.eng.cc.add_chromatogram(self.raw, label="unset mass", massmode=True)
        rectangular.sarray = None
        for plot in (self.view.plot2, self.view.plot3, self.view.plot4):
            plot.flag = False
            plot.plotrefreshtop.side_effect = lambda *args, plot=plot, **kwargs: setattr(plot, "flag", True)
        self.app.plot_mass_for_eic()
        self.eng.extract_swoop_subdata.assert_called_once_with(self.swoop)
        self.eng.extract_mass_subdata.assert_called_once_with(self.mass, self.z)
        self.assertEqual(self.eng.extract_subdata.call_count, 3)
        self.eng.extract_subdata.assert_any_call(self.mz, self.z)
        self.assertIsNone(summary.dataobj)
        for chrom in (swoop, mass, rectangular):
            self.assertIs(chrom.dataobj, extracted)
            np.testing.assert_array_equal(chrom.massdat[:, 1], [3., 6.])
        np.testing.assert_array_equal(original[:, 1], [6., 12.])
        for plot, label in ((self.view.plot2, "Mass (Da)"), (self.view.plot3, "Charge"), (self.view.plot4, "Time")):
            self.assertEqual(plot.plotrefreshtop.call_args.kwargs["xlabel"], label)
            self.assertEqual(plot.plotadd.call_count, 4)
            plot.repaint.assert_called_once_with()
        self.assertEqual(handlers.mock_calls, [call.makeplot2(), call.makeplot3(), call.makeplot4()])

    def prepare_plot_stacks(self):
        self.stack = np.arange(18.).reshape(3, 2, 3)
        self.ht_stack = np.arange(-3., 9.).reshape(2, 2, 3)
        self.mass_stack = np.arange(6.).reshape(3, 2)
        self.mass_ht_stack = np.arange(-2., 2.).reshape(2, 2)
        self.eng.fullhstack = self.stack
        self.eng.fullhstack_ht = self.ht_stack
        self.eng.mstack = self.mass_stack
        self.eng.mstack_ht = self.mass_ht_stack
        self.eng.zaxis = np.array([2.5, 3., 4.])
        self.eng.mzaxis = np.array([99.5, 100., 101., 102.])
        self.eng.ztab = self.eng.zaxis[1:]
        self.eng.massaxis = np.array([1000., 1200.])
        self.eng.data.massgrid = np.arange(4.)

    def test_contours_project_the_requested_axes_in_time_and_scan_modes(self):
        self.prepare_plot_stacks()
        clipped = np.maximum(self.ht_stack, 0)
        for callback, y, raw, ht, label, xaxis in (
            (self.app.make_charge_time_2dplot, self.eng.zaxis[1:],
             self.stack.sum(axis=2), clipped.sum(axis=2), "Charge", "Time"),
            (self.app.make_mz_time_2dplot, self.eng.mzaxis[1:],
             self.stack.sum(axis=1), clipped.sum(axis=1), "m/z (Th)", "Scans"),
            (self.app.make_mass_time_2dplot, self.eng.massaxis,
             self.mass_stack, np.maximum(self.mass_ht_stack, 0), "Mass (Da)", "Time"),
        ):
            with self.subTest(face=label):
                self.config.HTxaxis = xaxis
                callback()
                for plot, expected, time_axis, scans in (
                    (self.view.plot7, raw, self.eng.fulltime, self.eng.fullscans),
                    (self.view.plot8, ht, self.eng.decontime, self.eng.deconscans),
                ):
                    options = plot.contourplot.call_args.kwargs
                    np.testing.assert_array_equal(options["zgrid"], expected)
                    np.testing.assert_array_equal(options["yvals"], y)
                    np.testing.assert_array_equal(options["xvals"], scans if xaxis == "Scans" else time_axis)
                    self.assertEqual(options["ylab"], label)
                    self.assertEqual(options["xlab"], "Scan Number" if xaxis == "Scans" else "Time")
                    self.assertTrue(options["discrete"])
        self.assertEqual(self.app.export_config.call_args_list, [call(self.config.confname)] * 3)

    def test_contours_build_missing_stacks_and_skip_unavailable_views(self):
        self.prepare_plot_stacks()
        self.eng.fullhstack = self.eng.mstack = self.eng.fullhstack_ht = None
        handlers = self.stub_handlers("run_all_mass_transform")

        def build_histogram():
            self.eng.fullhstack = self.stack

        def build_mass():
            self.eng.mstack = self.mass_stack

        self.eng.process_data_scans.side_effect = build_histogram
        handlers.run_all_mass_transform.side_effect = build_mass
        self.app.make_2d_plot(face=3)
        self.eng.process_data_scans.assert_called_once_with()
        handlers.run_all_mass_transform.assert_called_once_with()
        self.view.plot8.contourplot.assert_not_called()
        self.eng.fullhstack_ht = self.ht_stack
        self.eng.mstack_ht = None
        self.app.make_2d_plot(face=3)
        self.view.plot8.contourplot.assert_not_called()
        self.app.make_2d_plot(face=99)
        self.assertEqual(self.view.plot7.contourplot.call_count, 2)

    def test_cube_plots_project_mass_and_mz_with_raw_and_ht_axes(self):
        self.prepare_plot_stacks()
        for mass, callback, xaxis in (
            (False, self.app.make_cube_plot, "Time"),
            (True, self.app.make_mass_cube_plot, "Scans"),
        ):
            self.config.HTxaxis = xaxis
            callback()
            for plot, stack, massgrid, axis in (
                (self.view.plot9, self.stack, self.mass_stack,
                 self.eng.fullscans if mass else self.eng.fulltime),
                (self.view.plot10, self.ht_stack, np.maximum(self.mass_ht_stack, 0),
                 self.eng.deconscans if mass else self.eng.decontime),
            ):
                args, kwargs = plot.cubeplot.call_args
                np.testing.assert_array_equal(args[0], self.eng.massaxis if mass else self.eng.mzaxis[1:])
                np.testing.assert_array_equal(args[1], self.eng.ztab)
                np.testing.assert_array_equal(args[2], axis)
                np.testing.assert_array_equal(
                    args[3], self.eng.data.massgrid.reshape(2, 2) if mass else stack.sum(axis=0).T,
                )
                np.testing.assert_array_equal(args[4], massgrid.T if mass else stack.sum(axis=1).T)
                np.testing.assert_array_equal(args[5], np.maximum(stack, 0).sum(axis=2).T)
                self.assertEqual(kwargs["xlab"], "Mass (Da)" if mass else "m/z (Th)")
                self.assertEqual(kwargs["zlab"], "Scan Number" if mass else "Time")

    def test_cube_plot_handles_missing_inputs_and_individual_plot_failures(self):
        self.prepare_plot_stacks()
        self.eng.fullhstack = self.eng.fullhstack_ht = self.eng.mstack = self.eng.mstack_ht = None
        handlers = self.stub_handlers("run_all_mass_transform")

        def build_histogram():
            self.eng.fullhstack = self.stack

        def build_mass():
            self.eng.mstack = self.mass_stack

        self.eng.process_data_scans.side_effect = build_histogram
        handlers.run_all_mass_transform.side_effect = build_mass
        self.app.make_cube_plot(mass=True)
        self.eng.process_data_scans.assert_called_once_with()
        handlers.run_all_mass_transform.assert_called_once_with()
        self.view.plot9.cubeplot.assert_called_once()
        self.view.plot10.cubeplot.assert_not_called()
        self.eng.fullhstack_ht = self.ht_stack
        self.app.make_cube_plot(mass=True)
        self.view.plot10.cubeplot.assert_not_called()
        raw_failure = ValueError("raw rendering failed")
        self.view.plot9.cubeplot.side_effect = raw_failure
        self.app.make_cube_plot()
        self.output.assert_any_call("Failed Raw cube", raw_failure)
        self.view.plot10.cubeplot.assert_not_called()
        ht_failure = ValueError("HT rendering failed")
        self.view.plot9.cubeplot.side_effect = None
        self.view.plot10.cubeplot.side_effect = ht_failure
        self.app.make_cube_plot()
        self.output.assert_any_call("Failed HT cube:", ht_failure)

    def test_cycle_index_and_kernel_plot_preserve_kernel_and_handle_zero_signal(self):
        self.eng.cycleindex = 12
        self.app.on_auto_set_ct()
        self.eng.get_cycle_time.assert_called_once_with()
        self.assertEqual(self.config.HTcycleindex, 12)
        self.app.import_config.assert_called_once_with()
        self.eng.padindex = self.eng.shiftindex = 1
        self.eng.htkernel = np.array([1., 2.])
        self.eng.fulltime = np.array([1., 2., 3., 4.])
        self.view.plottic.flag = False
        self.app.on_plot_kernel()
        self.eng.setup_demultiplex.assert_called_once_with()
        args, kwargs = self.view.plottic.plotrefreshtop.call_args
        np.testing.assert_array_equal(args[0], [1., 2.])
        np.testing.assert_array_equal(args[1], [4., 8.])
        np.testing.assert_array_equal(self.eng.htkernel, [1., 2.])
        self.assertEqual(kwargs["xlabel"], "Time")
        self.view.plottic.add_legend.assert_called_once_with()
        self.config.HTxaxis = "Scans"
        self.config.showlegends = False
        self.app.showht = self.view.plottic.flag = True
        self.eng.htkernel = np.zeros(2)
        with np.errstate(divide="raise", invalid="raise"):
            self.app.on_plot_kernel()
        args, kwargs = self.view.plottic.plotadd.call_args
        np.testing.assert_array_equal(args[0], [10, 20])
        np.testing.assert_array_equal(args[1], [0., 0.])
        self.assertEqual(kwargs["newlabel"], "HT Kernel")
        self.assertEqual(self.eng.setup_demultiplex.call_count, 1)
        self.assertEqual(self.view.plottic.add_legend.call_count, 1)

    def test_autocorrelation_uses_scan_numbers_without_overwriting_retention_times(self):
        self.eng.cc.add_chromatogram(self.raw, label="TIC")
        dialog = Mock()
        with patch.object(self.gui.AutocorrWindow, "AutocorrWindow", return_value=dialog) as window:
            self.app.on_autocorr2(0)
        window.assert_called_once_with(self.view)
        args, kwargs = dialog.initalize_dialog.call_args
        self.assertIs(args[0], self.config)
        self.assertEqual(kwargs, {"window": 10})
        np.testing.assert_array_equal(args[1][:, 0], [0., 1., 2.])
        np.testing.assert_array_equal(args[1][:, 1], self.raw[:, 1])
        np.testing.assert_array_equal(self.raw[:, 0], self.eng.fulltime)
        dialog.ShowModal.assert_called_once_with()

    def test_export_writes_visible_traces_and_available_additional_axes(self):
        self.eng.htkernel = np.array([2., 5.])
        self.eng.cc.add_chromatogram(self.raw, self.ht, self.ccs, label="Target/A: B")
        self.eng.cc.add_chromatogram(self.raw, label="Raw")
        self.eng.cc.add_chromatogram(self.raw, label="Hidden").ignore = 1
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            self.config.output_file = folder.joinpath
            self.config.outfname = os.fspath(folder / "sample")
            self.app.on_export_arrays()
            expected = {
                "htkernel.txt": self.eng.htkernel, "TargetA__B_chrom.txt": self.raw,
                "TargetA__B_decon.txt": self.ht, "TargetA__B_ccs.txt": self.ccs, "Raw_chrom.txt": self.raw,
            }
            self.assertEqual({path.name for path in folder.iterdir()}, set(expected))
            for name, array in expected.items():
                np.testing.assert_array_equal(np.loadtxt(folder / name), array)
        self.app.export_config.assert_called_once_with(self.config.confname)

    def test_eic_demultiplex_transforms_full_stack_once_for_mass_eics(self):
        from unidec.UniChromCD import UniChromCDApp

        tic = SimpleNamespace(label="TIC", massmode=False)
        mass_eic = SimpleNamespace(
            label="Mass: 145000-152000", massmode=True,
            massrange=[145000, 152000], zrange=[20, 55], chromdat=None, decondat=None,
        )
        mz_eic = SimpleNamespace(
            label="m/z: 3000-4000", massmode=False, mzrange=[3000, 4000], zrange=[20, 55],
            sarray=[-1, -1, -1, -1], chromdat=None, decondat=None,
        )
        raw_mass = np.array([[0.0, 1.0]])
        demultiplexed_mass = np.array([[0.0, 2.0]])
        raw_mz = np.array([[0.0, 3.0]])
        demultiplexed_mz = np.array([[0.0, 4.0]])

        app = UniChromCDApp.__new__(UniChromCDApp)
        app.eng = SimpleNamespace(
            config=SimpleNamespace(confname="conf.dat", datanorm=0),
            cc=SimpleNamespace(chromatograms=[tic, mass_eic, mz_eic]),
            run_all_ht=Mock(), transform_stacks=Mock(),
            get_mass_eic=Mock(side_effect=[raw_mass, demultiplexed_mass]),
            eic_ht=Mock(return_value=(demultiplexed_mz, raw_mz)),
        )
        app.export_config = Mock()
        app.plot_chromatograms = Mock()

        app.on_run_eic_ht()

        app.eng.run_all_ht.assert_called_once_with()
        app.eng.transform_stacks.assert_called_once_with()
        self.assertEqual(app.eng.get_mass_eic.call_args_list, [
            call(mass_eic.massrange, mass_eic.zrange),
            call(mass_eic.massrange, mass_eic.zrange, ht=True),
        ])
        app.eng.eic_ht.assert_called_once_with(
            mz_eic.mzrange, mz_eic.zrange, normalize=0, sarray=mz_eic.sarray
        )
        self.assertIs(mass_eic.chromdat, raw_mass)
        self.assertIs(mass_eic.decondat, demultiplexed_mass)
        self.assertIs(mz_eic.chromdat, raw_mz)
        self.assertIs(mz_eic.decondat, demultiplexed_mz)
