"""Test shared presenter behavior with wxPython and without a live event loop."""

import importlib.util
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("wx"), "wxPython is not installed")
class TestUniDecPres(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules import unidec_presbase

        cls.module = unidec_presbase
        cls.wx = unidec_presbase.wx

    def setUp(self):
        self.presenter = self.module.UniDecPres.__new__(self.module.UniDecPres)
        self.view = self.presenter.view = Mock()
        from unidec.engine import UniDec

        self.eng = self.presenter.eng = create_autospec(UniDec, instance=True, config=Mock(), data=Mock())
        self.config = self.eng.config
        self.config.filetype = 0
        self.config.massbins = 1
        self.config.imflag = 0
        self.config.cdmsflag = 0
        self.data = self.eng.data
        self.data.filename = None
        self.data.data2 = np.array([[20., 10.], [51., 50.], [60., 30.]])
        self.data.massdat = np.array([[100., 80.], [200., 100.]])
        self.data.data3 = np.array([[20., 2., 10.], [51., 4., 50.]])
        self.peaks = self.eng.pks = self.module.peakstructure.Peaks()
        self.peaks.add_peaks(self.data.massdat, massbins=1)
        self.view.peakpanel.selection2 = [100.]

    def test_constructor_reads_cli_paths_and_ignores_unrelated_options(self):
        for arguments, ignore, expected, invalid in (
            (["-f", "ignored.txt"], True, None, False),
            (["-i", "--file", "named.txt"], False, "named.txt", False),
            (["-f", "short.txt"], False, "short.txt", False),
            (["positional.txt"], False, "positional.txt", False),
            ([], False, None, False),
            (["--unknown"], False, None, True),
        ):
            with (
                self.subTest(arguments=arguments, ignore=ignore),
                patch.object(sys, "argv", ["unidec", *arguments]),
                patch.object(self.wx, "App") as app,
                patch("builtins.print") as output,
            ):
                presenter = self.module.UniDecPres(ignore_args=ignore)

                app.assert_called_once_with(redirect=False)
                self.assertIs(presenter.wx_app, app.return_value)
                self.assertEqual(presenter.infile, expected)
                self.assertIsNone(presenter.timer)
                self.assertEqual(presenter.recent_files, [])
                if invalid:
                    output.assert_any_call("Known options: -u, -i, -m, -c, -f, -d")

    def test_start_and_quit_manage_the_event_loop(self):
        app = self.presenter.wx_app = Mock()
        events = Mock()
        events.attach_mock(app, "app")
        events.attach_mock(self.view, "view")

        with patch("unidec.modules.unidec_presbase.run_dev_startup") as startup:
            events.attach_mock(startup, "startup")
            self.presenter.start()
        self.assertTrue(self.presenter.quit_application())

        self.assertEqual(events.mock_calls, [
            call.app.SetTopWindow(self.view), call.app.SetAppName("GUniDec"),
            call.app.SetVendorName("Michael Marty - University of Arizona"),
            call.view.Show(), call.startup(self.presenter), call.app.MainLoop(), call.app.ExitMainLoop(),
        ])

    def test_import_config_routes_files_and_synchronizes_project(self):
        for path, filetype, filename, reads, writes in (
            ("project.hdf5", 1, "active.hdf5", [call.config.read_hdf5("project.hdf5")], [call.config.write_hdf5()]),
            ("input.dat", 0, "sample.txt", [call.config.config_import("input.dat")], []),
            (None, 1, None, [], []),
        ):
            with self.subTest(path=path, filename=filename):
                self.config.filetype, self.data.filename = filetype, filename
                events = Mock()
                events.attach_mock(self.config, "config")
                events.attach_mock(self.view, "view")
                events.attach_mock(self.eng.update_history, "history")

                self.presenter.import_config(path)

                self.assertEqual(events.mock_calls, [
                    *reads, call.view.import_config_to_gui(), *writes, call.history(),
                ])

    def test_export_config_routes_files_and_synchronizes_project(self):
        for path, filetype, filename, writes in (
            ("output.hdf5", 1, "active.hdf5", [call.config.write_hdf5("output.hdf5")]),
            ("output.dat", 0, None, [call.config.config_export("output.dat")]),
            (None, 1, "active.hdf5", [call.config.write_hdf5()]),
            (None, 1, None, []),
            (None, 0, "sample.txt", []),
        ):
            with self.subTest(path=path, filename=filename):
                self.config.filetype, self.data.filename = filetype, filename
                events = Mock()
                events.attach_mock(self.config, "config")
                events.attach_mock(self.view, "view")
                events.attach_mock(self.eng.update_history, "history")

                self.presenter.export_config(path)

                self.assertEqual(events.mock_calls, [call.view.export_gui_to_config(), *writes, call.history()])

    def test_config_dialogs_respect_cancel_and_selected_path(self):
        dialogs = self.module.FileDialogs
        with (
            patch.object(dialogs, "open_file_dialog", side_effect=[None, "input.dat"]),
            patch.object(dialogs, "save_file_dialog", side_effect=[None, "output.dat"]),
        ):
            self.presenter.on_load_conf_file()
            self.presenter.save_config_to_dat()
            self.eng.update_history.assert_not_called()

            self.presenter.on_load_conf_file()
            self.presenter.save_config_to_dat()

        self.config.config_import.assert_called_once_with("input.dat")
        self.view.import_config_to_gui.assert_called_once_with()
        self.view.export_gui_to_config.assert_called_once_with()
        self.config.config_export.assert_called_once_with("output.dat")
        self.assertEqual(self.eng.update_history.call_count, 2)

    def test_save_default_exports_current_settings(self):
        self.config.defaultconfig = "defaults.dat"
        self.presenter.on_save_default()
        self.view.export_gui_to_config.assert_called_once_with()
        self.config.config_export.assert_called_once_with("defaults.dat")

    def test_load_default_restores_spectrum_bounds_and_preserves_reset_on_failure(self):
        with TemporaryDirectory() as tmp:
            default = Path(tmp) / "defaults.dat"
            default.touch()
            self.config.defaultconfig = str(default)
            for path, imflag, raw, raw3, error in (
                (None, 0, self.data.data2, [], None),
                (str(default), 1, self.data.data2, self.data.data3, None),
                (str(default), 1, [], [], None),
                (str(default), 1, self.data.data2, [], None),
                (str(default), 0, [], [], ValueError("invalid config")),
                (str(default.with_name("missing.dat")), 0, [], [], None),
            ):
                with self.subTest(path=path, im=imflag, has_data=len(raw) > 0, error=error):
                    self.eng.reset_mock()
                    self.view.reset_mock()
                    self.config.config_import.side_effect = error
                    self.config.imflag = imflag
                    self.data.rawdata, self.data.rawdata3 = raw, raw3
                    self.presenter.on_load_default(defaultconfig=path)

                    self.eng.reset_config.assert_called_once_with()
                    self.assertEqual(self.view.SetStatusText.call_args_list, [
                        call("Reset", number=5), call("Loaded Default", number=5),
                    ])
                    controls = self.view.controls
                    if path is None or Path(path).is_file():
                        self.config.config_import.assert_called_once_with(str(default))
                    else:
                        self.config.config_import.assert_not_called()
                    if len(raw):
                        controls.ctlminmz.SetValue.assert_called_once_with("20.0")
                        controls.ctlmaxmz.SetValue.assert_called_once_with("60.0")
                    else:
                        controls.ctlminmz.SetValue.assert_not_called()
                    if len(raw3):
                        controls.ctlmindt.SetValue.assert_called_once_with("2.0")
                        controls.ctlmaxdt.SetValue.assert_called_once_with("4.0")
                    else:
                        controls.ctlmindt.SetValue.assert_not_called()

    def test_bad_settings_show_warning_and_still_check_isotope_mode(self):
        with patch.object(self.wx, "MessageDialog") as dialog:
            self.config.check_badness.side_effect = [(0, ""), (1, "Invalid bounds")]
            self.assertEqual(self.presenter.check_badness(), 0)
            dialog.assert_not_called()
            self.assertEqual(self.presenter.check_badness(), 1)
            dialog.assert_called_once_with(self.view, "Invalid bounds", "Warning!", self.wx.OK | self.wx.ICON_WARNING)
            self.assertEqual(dialog.return_value.mock_calls, [call.ShowModal(), call.Destroy()])
        self.assertEqual(self.eng.check_isomode.call_count, 2)

    def test_plot_layout_can_be_kept_or_switched_even_when_replot_fails(self):
        self.view.tabbed = 1
        self.presenter.on_replot = Mock(side_effect=[None, RuntimeError("plot unavailable")])
        with patch("builtins.print") as output:
            self.presenter.on_flip_tabbed(0)
            self.presenter.on_flip_tabbed()
        self.assertEqual(self.view.set_plot_layout.call_args_list, [call(1), call(0)])
        self.assertEqual(self.presenter.on_replot.call_args_list, [call(0), call(None)])
        output.assert_any_call("Single Plot Window Mode")

    def test_spectrum_zoom_updates_bounds_and_respects_control(self):
        self.view.plot1.subplot1.get_xlim.return_value = (20., 60.)
        self.presenter.on_dataprep_button = Mock(side_effect=[None, ValueError("missing input")])
        with patch.object(self.wx, "GetKeyState", return_value=True) as key, patch("builtins.print") as output:
            self.presenter.on_get_mzlimits()
            self.view.plot1.subplot1.get_xlim.assert_not_called()
            key.return_value = False
            self.presenter.on_get_mzlimits()
            self.presenter.on_get_mzlimits()
            failure = RuntimeError("missing axes")
            self.view.plot1.subplot1.get_xlim.side_effect = failure
            self.presenter.on_get_mzlimits()
        self.assertEqual(self.view.controls.ctlminmz.SetValue.call_args_list, [call("20.0")] * 2)
        self.assertEqual(self.view.controls.ctlmaxmz.SetValue.call_args_list, [call("60.0")] * 2)
        self.assertEqual(self.presenter.on_dataprep_button.call_count, 2)
        output.assert_any_call(failure)

    def test_plot_dispatch_uses_view_defaults_and_preserves_overrides(self):
        for number in (2, 3, 4, 5):
            with self.subTest(plot=number):
                name = f"makeplot{number}"
                handler = getattr(self.presenter, name)
                engine_plot = getattr(self.eng, name)
                view_plot = getattr(self.view, f"plot{number}")
                explicit_plot = object()
                handler()
                if number in (2, 4):
                    default_data = self.data.massdat if number == 2 else self.data.data2
                    self.assertIs(engine_plot.call_args.args[1], default_data)
                    engine_plot.assert_called_once_with(view_plot, default_data, self.peaks)
                    explicit_data, explicit_peaks = object(), object()
                    handler(plot=explicit_plot, data=explicit_data, pks=explicit_peaks)
                    engine_plot.assert_called_with(explicit_plot, explicit_data, explicit_peaks)
                else:
                    engine_plot.assert_called_once_with(view_plot)
                    handler(plot=explicit_plot)
                    engine_plot.assert_called_with(explicit_plot)

    def test_dscore_filter_accepts_percent_and_falls_back_to_default(self):
        with patch.object(self.module.miscwindows, "SingleInputDialog") as factory:
            dialog = factory.return_value
            for value, cutoff in (("75", 0.75), ("invalid", 0.4)):
                dialog.value = value
                self.presenter.on_filter_peaks()
                self.eng.filter_peaks.assert_called_with(minscore=cutoff)
                self.view.peakpanel.add_data.assert_called_with(self.peaks, show="dscore")
            factory.assert_called_with(self.view)
            self.assertEqual(dialog.ShowModal.call_count, 2)

    def test_integral_overlay_draws_curve_with_optional_fill_and_repaint(self):
        points = np.array([[91., 20.], [100., 80.], [109., 10.]])
        self.eng.integrate.return_value = (900., points)
        self.view.plot2.get_linewidth.return_value = 2
        self.presenter.plot_integral([90., 110.], color="red", repaint=True)
        self.eng.integrate.assert_called_once_with(limits=[90., 110.])
        plot = self.view.plot2
        for drawing in (plot.filledplot, plot.plotadd):
            drawing.assert_called_once()
            x, y, color = drawing.call_args.args
            np.testing.assert_array_equal(x, points[:, 0])
            np.testing.assert_array_equal(y, points[:, 1])
            self.assertEqual(color, "red")
        self.assertEqual(plot.plotadd.call_args.kwargs, {"linewidth": 3.5})
        plot.repaint.assert_called_once_with()

        other = Mock()
        other.get_linewidth.side_effect = RuntimeError("no line")
        self.presenter.plot_integral([90., 110.], plot=other, filled=False)
        other.filledplot.assert_not_called()
        other.repaint.assert_not_called()
        self.assertEqual(other.plotadd.call_args.kwargs, {"linewidth": 1.75})

    def test_peak_colors_use_selected_intervals_and_charge_threshold(self):
        peak = self.peaks.peaks[0]
        peak.intervalFWHM = [96., 104.]
        peak.color = "green"
        peak.mztab = np.array([[51., 50.], [34.3, 5.]])
        self.data.ztab = [2, 3]
        self.config.adductmass = 1
        self.config.peakplotthresh = 0.2
        self.presenter.plot_integral = Mock()
        self.view.plot4.get_linewidth.return_value = 2

        self.presenter.on_color_peaks()

        self.presenter.plot_integral.assert_called_once()
        np.testing.assert_array_equal(self.presenter.plot_integral.call_args.args[0], [92., 108.])
        self.assertEqual(self.presenter.plot_integral.call_args.kwargs, {
            "color": "green", "filled": True, "plot": self.view.plot2, "repaint": False,
        })
        for drawing in (self.view.plot4.filledplot, self.view.plot4.plotadd):
            drawing.assert_called_once()
            x, y, color = drawing.call_args.args
            np.testing.assert_array_equal(x, [51.])
            np.testing.assert_array_equal(y, [50.])
            self.assertEqual(color, "green")
        self.assertEqual(self.view.plot4.plotadd.call_args.kwargs, {"linewidth": 3.5})
        self.view.plot2.repaint.assert_called_once_with()
        self.view.plot4.repaint.assert_called_once_with()

        plot4 = Mock()
        plot4.get_linewidth.side_effect = RuntimeError("no linewidth")
        self.peaks.peaks[1].intervalFWHM = []
        self.presenter.on_color_peaks(mass=[100., 200.], plot2=Mock(), plot4=plot4, pks=self.peaks, filled=False)
        plot4.filledplot.assert_not_called()
        plot4.plotadd.assert_called_once()
        self.assertEqual(plot4.plotadd.call_args.kwargs, {"linewidth": 1.75})

    def test_color_peaks_accepts_external_selection_without_a_charge_plot(self):
        self.view = self.presenter.view = SimpleNamespace(plot2=Mock())
        self.peaks.peaks[0].intervalFWHM = [96., 104.]
        self.presenter.plot_integral = Mock()

        self.presenter.on_color_peaks(peakpanel=SimpleNamespace(selection2=[100.]))

        self.presenter.plot_integral.assert_called_once()
        self.assertIs(self.presenter.plot_integral.call_args.kwargs["plot"], self.view.plot2)
        self.view.plot2.repaint.assert_called_once_with()

    def test_charge_labels_respect_polarity_selection_and_mz_bounds(self):
        self.config.startz, self.config.endz = 1, 3
        self.config.adductmass = 1
        self.config.minmz, self.config.maxmz = 45., 60.
        self.presenter.on_charge_states()
        self.view.plot4.textremove.assert_called_once_with()
        self.view.plot4.addtext.assert_called_once_with("+2", 51., 49.5)

        other = Mock()
        self.config.adductmass = -1
        self.config.minmz, self.config.maxmz = None, None
        self.presenter.on_charge_states(
            plot=other, peakpanel=SimpleNamespace(selection2=[120.]), data=np.array([[119., 100.]])
        )
        self.assertEqual(other.addtext.call_args_list, [
            call("-1", 119., 99.), call("-2", 59., 99.), call("-3", 39., 99.),
        ])

        other.reset_mock()
        self.config.minmz, self.config.maxmz = 0., 1.
        self.presenter.on_charge_states(plot=other, mass=120.)
        other.textremove.assert_called_once_with()
        other.addtext.assert_not_called()

    def test_difference_labels_include_zero_reference_and_formatted_difference(self):
        self.peaks.peaks[0].diff = 0
        self.peaks.peaks[1].diff = 100
        self.presenter.on_differences()
        expected = [call("0", 100., 99., nopaint=True), call("100", 200., 94., nopaint=True)]
        self.assertEqual(self.view.plot2.addtext.call_args_list, expected)
        self.view.plot2.repaint.assert_called_once_with()

        other = Mock()
        self.presenter.on_differences(pks=self.peaks, plot=other, massdat=self.data.massdat)
        self.assertEqual(other.addtext.call_args_list, expected)
        self.assertEqual(self.view.plot2.addtext.call_args_list, expected)

    def test_mass_integral_and_name_labels_for_selected_and_stacked_spectra(self):
        from unidec.metaunidec.mudstruct import MetaDataSet

        self.peaks.peaks[0].label = "first"
        self.peaks.peaks[1].label = "second"
        self.peaks.peaks[0].integral = 12.346
        self.presenter.on_integrate = Mock()

        plot = self.view.plot2
        self.presenter.on_label_masses()
        plot.addtext.assert_called_once_with("100", 100., 86., vlines=False, nopaint=True)
        plot.repaint.assert_called_once_with()
        plot.reset_mock()
        self.presenter.on_label_integral()
        self.presenter.on_integrate.assert_called_once_with()
        plot.addtext.assert_called_once_with("12.35", 100., 86., vlines=False)
        plot.reset_mock()
        self.presenter.on_label_names()
        plot.addtext.assert_called_once_with("first", 100., 86., vlines=False)

        dataset = MetaDataSet(self.eng)
        dataset.massdat = self.data.massdat
        dataset.len = 2
        self.config.separation = 10
        stacked = Mock()
        options = dict(peakpanel=SimpleNamespace(selection2=[200.]), pks=self.peaks, plot=stacked, dataobj=dataset)
        self.presenter.on_label_masses(**options)
        stacked.addtext.assert_called_once_with("200", 200., 109., vlines=False, nopaint=True)
        options["peakpanel"].selection2 = []
        stacked.reset_mock()
        self.presenter.on_integrate.side_effect = ValueError("missing integrals")
        self.presenter.on_label_integral(**options)
        self.assertEqual(stacked.addtext.call_args_list, [
            call("80.0", 100., 89., vlines=False), call("100.0", 200., 109., vlines=False),
        ])
        stacked.reset_mock()
        self.presenter.on_label_names(**options)
        self.assertEqual(stacked.addtext.call_args_list, [
            call("first", 100., 89., vlines=False), call("second", 200., 109., vlines=False),
        ])

    def test_peak_width_tools_require_processed_data_and_route_im_input(self):
        processed = self.data.data2
        self.data.data2 = []
        with (
            patch.object(self.module.peakwidthtools, "PeakTools1d") as tool1d,
            patch.object(self.module.peakwidthtools, "PeakTools2d") as tool2d,
        ):
            self.presenter.on_auto_peak_width()
            self.presenter.on_peak_width_tool()
            self.eng.get_auto_peak_width.assert_not_called()
            self.view.import_config_to_gui.assert_not_called()
            tool1d.assert_not_called()
            tool2d.assert_not_called()

            self.data.data2 = processed
            self.presenter.on_auto_peak_width(set=False)
            self.eng.get_auto_peak_width.assert_called_once_with(set_it=False)
            self.presenter.on_peak_width_tool()
            self.config.imflag = 1
            self.presenter.on_peak_width_tool()

        tool1d.assert_called_once_with(self.view)
        tool1d.return_value.initialize_interface.assert_called_once_with(self.config, processed)
        tool1d.return_value.ShowModal.assert_called_once_with()
        tool2d.assert_called_once_with(self.view)
        tool2d.return_value.initialize_interface.assert_called_once_with(self.data.data3, processed, self.config)
        tool2d.return_value.ShowModal.assert_called_once_with()
        self.assertEqual(self.view.import_config_to_gui.call_count, 3)

    def test_manual_and_smash_dialogs_receive_mode_specific_data(self):
        windows = self.module.ManualSelectionWindow
        with (
            patch.object(windows, "ManualSelection") as manual,
            patch.object(windows, "SmashSelection") as smash,
        ):
            for imflag, cdmsflag in ((0, 0), (1, 0), (0, 1)):
                with self.subTest(imflag=imflag, cdmsflag=cdmsflag):
                    self.config.imflag, self.config.cdmsflag = imflag, cdmsflag
                    manual.reset_mock()
                    smash.reset_mock()
                    self.presenter.on_manual()
                    self.presenter.on_smash_window()
                    for factory, input_data in (
                        (manual, self.data.data3 if imflag else self.data.data2),
                        (smash, self.data.data3 if imflag or cdmsflag else self.data.data2),
                    ):
                        factory.assert_called_once_with(self.view)
                        factory.return_value.initiate_dialog.assert_called_once_with(self.config, input_data)
                        factory.return_value.ShowModal.assert_called_once_with()

    def test_analysis_windows_receive_current_data_and_matching_runs_hidden(self):
        from unidec.modules import AutocorrWindow

        self.presenter.on_mass_tools = Mock()
        self.presenter.on_match()
        self.presenter.on_mass_tools.assert_called_once_with(0, show=False)

        with patch.object(AutocorrWindow, "AutocorrWindow") as autocorr:
            self.presenter.on_autocorr_window()
            autocorr.assert_called_once_with(self.view)
            autocorr.return_value.initalize_dialog.assert_called_once_with(self.config, self.data.massdat)
            autocorr.return_value.ShowModal.assert_called_once_with()

        with patch.object(self.module.biopolymer_calculator, "BiopolymerFrame") as biopolymer:
            self.presenter.on_biopolymer()
            biopolymer.assert_called_once_with(self.view)
            biopolymer.return_value.Show.assert_called_once_with()

        with patch.object(self.module.SubDiv, "SubDivFrame") as subdiv:
            self.presenter.sub_div_window()
            subdiv.assert_called_once_with(self.view, self.data.massdat, self.peaks, self.config)

    def test_theoretical_mass_places_formatted_label_and_updates_charges(self):
        self.presenter.on_charge_states = Mock()
        with patch.object(self.module.miscwindows, "SingleInputDialog") as factory:
            for value, bins, label, mass in (
                ("123.6", 1, "124", 123.6),
                ("123.6", 0.1, "123.6", 123.6),
                ("invalid", 1, "0", 0),
            ):
                with self.subTest(value=value, bins=bins):
                    factory.return_value.value = value
                    self.config.massbins = bins
                    self.presenter.plot_theo_mass()
                    self.view.plot2.addtext.assert_called_with(label, mass, 96., vlines=True)
                    self.presenter.on_charge_states.assert_called_with(mass=mass)

    def test_linear_regression_displays_fit_coefficients(self):
        self.eng.linear_regression_peaks.return_value = ([2.5, -3.], 0.96)
        self.presenter.warn = Mock()
        self.presenter.on_linreg()
        self.presenter.warn.assert_called_once_with(
            "Slope: 2.5\nIntercept: -3.0\nR-Squared: 0.96", caption="Linear Regression Results",
        )

    def test_clipboard_writes_analysis_rows_only_when_available(self):
        self.eng.oxidation_analysis.return_value = ["sample", 2.5]
        with (
            patch.object(self.wx, "TextDataObject") as text,
            patch.object(self.wx, "TheClipboard") as clipboard,
        ):
            for available in (True, False):
                with self.subTest(available=available):
                    clipboard.reset_mock()
                    clipboard.Open.return_value = available
                    self.presenter.fpop()
                    text.return_value.SetText.assert_called_with("sample\n2.5\n")
                    self.presenter.copy_to_clipboard("results")
                    text.return_value.SetText.assert_called_with("results")
                    cycle = [call.Open()]
                    if available:
                        cycle.extend([call.SetData(text.return_value), call.Close()])
                    self.assertEqual(clipboard.mock_calls, cycle * 2)

    def test_subtract_and_divide_uses_per_spectrum_peaks_and_reports_average(self):
        self.config.molig = 10
        self.peaks.peaks[1].ignore = 1
        self.data.spectra = [
            SimpleNamespace(massdat=np.array([[120., 90.]])),
            SimpleNamespace(massdat=np.array([[140., 80.]])),
        ]
        self.presenter.copy_to_clipboard = Mock()
        self.presenter.warn = Mock()
        with (
            patch.object(self.module.miscwindows, "DoubleInputDialog") as factory,
            patch.object(self.module.ud, "peakdetect", side_effect=lambda massdat, config: massdat) as detect,
            patch.object(self.module.ud, "subtract_and_divide", side_effect=[2., 4.]) as calculate,
        ):
            dialog = factory.return_value
            dialog.value, dialog.value2 = "100", "10"
            self.presenter.sub_div()

        dialog.initialize_interface.assert_called_once_with(
            "Subtract and Divide", "Subtract:", "100.0", "Divide:", "10",
        )
        self.assertEqual(detect.call_count, 2)
        self.assertEqual(len(calculate.call_args_list), 2)
        for expected_mass, invocation in zip([120., 140.], calculate.call_args_list):
            peaks, sub, div = invocation.args
            self.assertEqual([peak.mass for peak in peaks.peaks], [expected_mass])
            self.assertEqual((sub, div), (100., 10.))
        self.presenter.copy_to_clipboard.assert_called_once_with("2.0\n4.0\n\n3.0")
        self.presenter.warn.assert_called_once_with(
            "Average Masses:\n\n2.0\n4.0\n\nOverall Average: 3.0", caption="Subtract and Divide Results",
        )

    def test_subtract_and_divide_rejects_bad_numbers_and_supports_single_spectrum(self):
        self.config.molig = 10
        self.peaks.peaks.clear()
        self.data.spectra = None
        self.presenter.copy_to_clipboard = Mock()
        self.presenter.warn = Mock()
        with (
            patch.object(self.module.miscwindows, "DoubleInputDialog") as factory,
            patch.object(self.module.ud, "subtract_and_divide", return_value=4.) as calculate,
        ):
            dialog = factory.return_value
            dialog.value, dialog.value2 = "invalid", "10"
            self.assertEqual(self.presenter.sub_div(), 0)
            dialog.initialize_interface.assert_called_once_with(
                "Subtract and Divide", "Subtract:", "44088", "Divide:", "10",
            )
            calculate.assert_not_called()
            self.presenter.copy_to_clipboard.assert_not_called()
            dialog.value = "100"
            self.presenter.sub_div()

        calculate.assert_called_once_with(self.peaks, 100., 10.)
        self.presenter.copy_to_clipboard.assert_called_once_with("4.0")
        self.presenter.warn.assert_called_once_with("Average Mass: 4.0", caption="Subtract and Divide Results")

    def test_recent_file_is_created_and_writes_preserve_most_recent_order(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            recent = directory / "recent.txt"
            self.config.UniDecDir = tmp
            self.config.recentfile = str(directory / "old-location.txt")
            self.assertEqual(self.presenter.read_recent(), [])
            self.assertEqual(Path(self.config.recentfile), recent)
            self.assertEqual(recent.read_text(), "")

            first = directory / "first.txt"
            second = directory / "second.txt"
            first.touch()
            second.touch()
            self.config.dirname, self.config.filename = tmp, first.name
            self.presenter.write_to_recent()
            self.presenter.write_to_recent(str(second))
            self.presenter.write_to_recent(str(first))
            self.assertEqual(list(self.presenter.recent_files), [str(first), str(second)])
            self.assertEqual(recent.read_text().splitlines(), [str(second), str(first)])

            self.presenter.on_open_file = Mock()
            self.presenter.open_most_recent()
            self.presenter.on_open_file.assert_called_once_with(first.name, tmp, refresh=True)
            first.unlink()
            second.unlink()
            self.assertEqual(self.presenter.read_recent(), [])
            with patch("builtins.print") as output:
                self.presenter.open_most_recent()
            self.presenter.on_open_file.assert_called_once()
            output.assert_called_once_with("No Recent Files")
            self.presenter.cleanup_recent_file([])
            self.assertEqual(recent.read_text(), "")

    def test_writing_unicode_recent_path_migrates_legacy_locale_entries(self):
        from unidec.modules import unidec_presbase

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            legacy = root / "caf\u00e9.txt"
            current = root / "\u03b1\u03b2.txt"
            legacy.touch()
            current.touch()
            recent = root / "recent.txt"
            self.config.recentfile = str(recent)
            recent.write_bytes((str(legacy) + "\n").encode("cp1252"))

            def open_with_legacy_locale(*args, encoding=None, **kwargs):
                if encoding is None or encoding == "locale":
                    encoding = "cp1252"
                return open(*args, encoding=encoding, **kwargs)

            with patch.object(unidec_presbase, "open", side_effect=open_with_legacy_locale, create=True):
                self.assertEqual(list(self.presenter.read_recent()), [str(legacy)])
                self.presenter.write_to_recent(str(current))
                self.assertEqual(list(self.presenter.read_recent()), [str(current), str(legacy)])
            self.assertEqual(recent.read_text(encoding="utf-8").splitlines(), [str(legacy), str(current)])

            new_recent = root / "new-recent.txt"
            self.config.recentfile = str(new_recent)
            self.presenter.write_to_recent(str(current))
            self.assertEqual(new_recent.read_text(encoding="utf-8").splitlines(), [str(current)])

    def test_recent_file_skips_unreadable_and_missing_paths_and_keeps_latest_ten(self):
        from os.path import isfile

        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            recent = directory / "recent.txt"
            spectra = [directory / f"spectrum{i}.txt" for i in range(12)]
            for spectrum in spectra:
                spectrum.touch()
            recent.write_text("\n".join(str(path) for path in [*spectra, directory / "missing.txt", "unreadable"]))
            self.config.recentfile = str(recent)

            def check_file(path):
                if path == "unreadable":
                    raise OSError("path unavailable")
                return isfile(path)

            with patch.object(self.module.os.path, "isfile", side_effect=check_file):
                self.assertEqual(
                    list(self.presenter.read_recent()), [str(path) for path in reversed(spectra[-10:])],
                )

    def test_refresh_timers_bind_restart_processing_and_limit_the_time_window(self):
        self.presenter.top_path = str(Path("spectra") / "sample.RAW")
        self.presenter.on_open_file = Mock()
        self.presenter.on_dataprep_button = Mock()
        self.presenter.on_unidec_button = Mock()
        events = Mock()
        events.attach_mock(self.presenter.on_open_file, "open")
        events.attach_mock(self.presenter.on_dataprep_button, "process")
        events.attach_mock(self.presenter.on_unidec_button, "run")

        with (
            patch.object(self.wx, "Timer") as timer,
            patch("UniDecImporter.ImporterFactory.ImporterFactory.create_importer") as create_importer,
        ):
            importer = create_importer.return_value
            importer.get_max_time.side_effect = [0.5, 5.0]
            self.presenter.create_timer()
            self.view.Bind.assert_called_once_with(self.wx.EVT_TIMER, self.presenter.on_timer)
            self.presenter.on_timer()
            self.presenter.create_timer2()
            self.view.Bind.assert_called_with(self.wx.EVT_TIMER, self.presenter.on_timer2)
            self.presenter.on_timer2()
            self.presenter.on_timer2()
            self.presenter.auto_refresh_stop()

        self.assertEqual(timer.call_args_list, [call(self.view)] * 2)
        self.assertEqual(timer.return_value.mock_calls, [call.Start(10000), call.Start(10000), call.Stop()])
        self.assertEqual(create_importer.call_args_list, [call(self.presenter.top_path)] * 2)
        self.assertEqual(importer.mock_calls, [call.get_max_time(), call.close()] * 2)
        self.assertEqual(events.mock_calls, [
            call.open("sample.RAW", "spectra", refresh=True), call.process(), call.run(),
            call.open("sample.RAW", "spectra", time_range=[0, 0.5], refresh=True), call.process(), call.run(),
            call.open("sample.RAW", "spectra", time_range=[4., 5.], refresh=True), call.process(), call.run(),
        ])

    def test_failed_refresh_closes_importer_without_opening_spectrum(self):
        self.presenter.top_path = "sample.RAW"
        self.presenter.on_open_file = Mock()
        self.presenter.quick_auto = Mock()
        with patch("UniDecImporter.ImporterFactory.ImporterFactory.create_importer") as create_importer:
            importer = create_importer.return_value
            importer.get_max_time.side_effect = OSError("missing timestamps")
            with self.assertRaisesRegex(OSError, "missing timestamps"):
                self.presenter.on_timer2()
        importer.close.assert_called_once_with()
        self.presenter.on_open_file.assert_not_called()
        self.presenter.quick_auto.assert_not_called()

    def test_example_dispatch_falls_back_to_position_and_respects_control(self):
        self.presenter.on_load_everything = Mock()
        event = object()
        with patch.object(self.wx, "GetKeyState", side_effect=[False, True]):
            self.presenter.on_ex(event)
            self.view.menu.on_example_data.assert_called_once_with(event)
            self.view.menu.load_example_data.assert_not_called()
            self.presenter.on_load_everything.assert_not_called()

            self.view.menu.on_example_data.side_effect = ValueError("event unavailable")
            self.presenter.on_ex(event, pos=3)
            self.view.menu.load_example_data.assert_called_once_with(3)
            self.presenter.on_load_everything.assert_called_once_with()

    def test_toggle_plot_labels_only_on_initialized_zoom_tools(self):
        zoom = Mock()
        self.view.plots = [None, SimpleNamespace(zoom=None), SimpleNamespace(zoom=zoom)]
        self.presenter.on_toggle_lflag()
        zoom.switch_label.assert_called_once_with()
