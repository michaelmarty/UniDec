from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from lxml import html
import numpy as np

from unidec.metaunidec.mudstruct import MetaDataSet
from unidec.modules import peakstructure
from unidec.modules.unidec_enginebase import UniDecEngine


class EngineBaseTestCase(unittest.TestCase):
    def setUp(self):
        self.engine = UniDecEngine(silent=True)
        self.output = StringIO()
        capture = redirect_stdout(self.output)
        capture.__enter__()
        self.addCleanup(capture.__exit__, None, None, None)


class TestEngineBaseConfig(EngineBaseTestCase):
    def test_explicit_config_path_round_trip_updates_history(self):
        engine = self.engine
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory, "settings.dat"))
            engine.config.masslb = 1234
            engine.export_config(path)
            export_count = engine.config_count
            self.assertEqual(engine.config_history[-1].masslb, 1234)

            engine.config.masslb = 2345
            engine.update_history()
            engine.load_config(path)
            self.assertEqual(engine.config.masslb, 1234)
            self.assertEqual(engine.config_count, export_count + 2)
            engine.undo()
            self.assertEqual(engine.config.masslb, 2345)

            engine.load_config(None)
            self.assertEqual(engine.config.masslb, 2345)
            self.assertIn("No file provided", self.output.getvalue())

    def test_default_config_round_trip_uses_configured_path(self):
        engine = self.engine
        with tempfile.TemporaryDirectory() as directory:
            engine.config.defaultconfig = str(Path(directory, "defaults.dat"))
            engine.config.masslb = 3210
            engine.save_default()
            engine.config.masslb = 4321
            engine.load_default()
            self.assertEqual(engine.config.masslb, 3210)

    def test_hdf5_round_trip_records_saved_and_loaded_settings(self):
        engine = self.engine
        with tempfile.TemporaryDirectory() as directory:
            engine.config.hdf_file = str(Path(directory, "settings.hdf5"))
            engine.config.masslb = 1200
            engine.write_hdf5()
            self.assertEqual(engine.config_history[-1].masslb, 1200)

            engine.config.masslb = 3400
            engine.update_history()
            engine.read_hdf5()
            self.assertEqual(engine.config.masslb, 1200)
            self.assertEqual(engine.config_history[-1].masslb, 1200)
        engine.undo()
        self.assertEqual(engine.config.masslb, 3400)

    def test_history_recovers_from_reset_cursor_and_missing_snapshot(self):
        engine = self.engine
        for cursor in (0, len(engine.config_history) + 1):
            with self.subTest(cursor=cursor):
                engine.config.masslb = 1234 + cursor
                engine.config_count = cursor
                engine.update_history()
                self.assertEqual(engine.config_count, 1)
                self.assertEqual(len(engine.config_history), 1)
                self.assertEqual(engine.config_history[0].masslb, 1234 + cursor)
                with patch.object(type(engine.config), "check_new", return_value=False):
                    engine.update_history()
                self.assertEqual(engine.config_count, 1)

    def test_history_restore_skips_extension_setting_that_cannot_be_copied(self):
        class MissingExtensionSetting:
            def __deepcopy__(self, memo):
                raise KeyError("extension setting unavailable")

        engine = self.engine
        engine.config.masslb = 1234
        engine.clear_history()
        engine.config.masslb = 2345
        engine.update_history()
        for snapshot in engine.config_history:
            snapshot.extension_setting = MissingExtensionSetting()

        for restore, expected in ((engine.undo, 1234), (engine.redo, 2345)):
            with self.subTest(restore=restore.__name__):
                self.output.truncate(0)
                self.output.seek(0)
                restore()
                self.assertEqual(engine.config.masslb, expected)
                self.assertFalse(hasattr(engine.config, "extension_setting"))
                self.assertIn("extension setting unavailable", self.output.getvalue())

    def test_config_badness_reports_warning_and_isotope_status(self):
        engine = self.engine
        engine.config.minmz = 200
        engine.config.maxmz = 100
        engine.config.isotopemode = 1
        self.assertTrue(engine.check_badness())
        self.assertIn("m/z", self.output.getvalue())
        self.assertIn("Isotope mode is on", self.output.getvalue())

    def test_polarity_defaults_positive_and_preserves_unknown_adduct_sign(self):
        config = self.engine.config
        config.adductmass = -1.5
        self.engine.auto_polarity(None)
        self.assertEqual(config.polarity, "Positive")
        self.assertEqual(config.adductmass, 1.5)

        for polarity in ("Negative", "Unknown"):
            with self.subTest(polarity=polarity):
                self.engine.auto_polarity(SimpleNamespace(polarity=polarity))
                self.assertEqual(config.polarity, polarity)
                self.assertEqual(config.adductmass, -1.5)


class TestEngineBaseMeasurements(EngineBaseTestCase):
    def test_auto_peak_width_stores_estimate_and_optionally_applies_it(self):
        engine = self.engine
        engine.data.data2 = np.array([[100.0, 1.0], [101.0, 5.0], [102.0, 1.0]])
        engine.config.mzsig = 2
        engine.config.psfun = 0
        with patch("unidec.modules.unidec_enginebase.ud.auto_peak_width", return_value=(0.75, 1, 101)) as fit:
            for apply in (False, True):
                with self.subTest(apply=apply):
                    engine.get_auto_peak_width(set_it=apply)
                    self.assertIs(fit.call_args.args[0], engine.data.data2)
                    self.assertEqual((engine.config.automzsig, engine.config.autopsfun), (0.75, 1))
                    self.assertEqual((engine.config.mzsig, engine.config.psfun), (0.75, 1) if apply else (2, 0))

    def test_auto_peak_width_fit_failure_preserves_previous_settings(self):
        engine = self.engine
        engine.data.data2 = np.array([[100.0, 1.0]])
        engine.config.automzsig = 0.5
        engine.config.autopsfun = 2
        engine.config.mzsig = 2
        engine.config.psfun = 0
        with patch("unidec.modules.unidec_enginebase.ud.auto_peak_width", side_effect=ValueError("fit failed")):
            engine.get_auto_peak_width()
        self.assertEqual((engine.config.automzsig, engine.config.autopsfun), (0.5, 2))
        self.assertEqual((engine.config.mzsig, engine.config.psfun), (2, 0))
        self.assertIn("Failed Automatic Peak Width: fit failed", self.output.getvalue())

    def test_oxidation_extracts_and_normalizes_integer_peak_heights(self):
        engine = self.engine
        engine.data.massdat = np.array([[99, 0], [100, 8], [116, 4], [132, 2], [148, 1], [149, 0]])
        engine.pks.add_peaks(np.array([[100, 8], [116, 4], [132, 2], [148, 1]]))
        engine.config.integratelb = engine.config.integrateub = 0
        np.testing.assert_allclose(engine.oxidation_analysis(), [1, 0.5, 0.25, 0.125, 11 / 15])

    def test_polydispersity_prints_mass_average_divided_by_number_average(self):
        self.engine.data.massdat = np.array([[100, 1], [300, 1]])
        self.engine.polydispersity_index()
        self.assertAlmostEqual(float(self.output.getvalue()), 1.25)


class TestEngineBaseMatching(EngineBaseTestCase):
    def test_load_oligomer_list_and_replace_peaks_from_csv(self):
        engine = self.engine
        engine.pks.add_peaks(np.array([[999, 1]]))
        with tempfile.TemporaryDirectory() as directory:
            oligomers = Path(directory, "oligomers.dat")
            oligomers.write_text("0 100 1 3 Heavy Subunit\n", encoding="utf-8")
            engine.config.ofile = str(oligomers)
            engine.load_ofile()
            np.testing.assert_array_equal(engine.config.oligomerlist, [["0", "100", "1", "3", "Heavy Subunit"]])
            engine.load_ofile(Path(directory, "missing.dat"))
            self.assertIn("Ofile Not Found", self.output.getvalue())
            self.assertEqual(engine.config.oligomerlist.shape, (1, 5))

            peaks = Path(directory, "peaks.csv")
            peaks.write_text("101,0.6,8\n202,1,9\n", encoding="utf-8")
            engine.load_peaks(peaks)
        np.testing.assert_allclose([[p.mass, p.height] for p in engine.pks.peaks], [[101, 0.6], [202, 1]])

    def test_match_builds_candidates_and_finds_alternatives_within_tolerance(self):
        engine = self.engine
        engine.config.oligomerlist = np.array([
            ["0", "100", "0", "3", "Subunit"], ["0", "150", "0", "1", "Partner"],
        ])
        engine.pks.add_peaks(np.array([[101, 3], [224, 2]]))
        engine.match(tolerance=55, minsites=1, maxsites=2)
        np.testing.assert_array_equal(np.sort(engine.olg.oligomasslist), [100, 150, 200, 250])
        self.assertEqual(engine.pks.peaks[0].match, 100)
        self.assertEqual(engine.pks.peaks[0].matcherror, 1)
        self.assertEqual(engine.pks.peaks[0].label.strip(), "1[Subunit]")
        np.testing.assert_array_equal(engine.matchindexes[0], [1, 0])
        engine.get_alts(tolerance=27)
        np.testing.assert_array_equal(engine.altmasses[0], [100])
        np.testing.assert_array_equal(engine.altmasses[1], [250, 200])
        np.testing.assert_array_equal(engine.altindexes[1], [[1, 1], [2, 0]])
        np.testing.assert_array_equal(engine.matchcounts, [1, 2])

    def test_glyco_match_filters_precomputed_incompatible_candidates(self):
        engine = self.engine
        engine.config.oligomerlist = np.array([
            ["0", "100", "0", "1", "SA"], ["0", "130", "0", "1", "Hex"], ["0", "170", "0", "1", "GlcNAc"],
        ])
        engine.pks.add_peaks(np.array([[100, 1]]))
        engine.make_oligomers(oligomerlist=engine.config.oligomerlist)
        engine.match()
        self.assertEqual(engine.pks.peaks[0].match, 100)
        engine.match(glyco=True)
        self.assertNotIn(100, engine.olg.oligomasslist)
        self.assertEqual(engine.pks.peaks[0].match, 130)


class TestEngineBasePlots(EngineBaseTestCase):
    def setUp(self):
        super().setUp()
        engine = self.engine
        engine.data.massdat = np.array([[100, 0.5], [110, 1], [120, 0.25]])
        engine.data.data2 = np.array([[50, 0.5], [55, 1], [60, 0.25]])
        engine.pks.add_peaks(np.array([[110, 1], [120, 0.25]]))
        engine.pks.peaks[0].label = "Active"
        engine.pks.peaks[0].integral = 4
        engine.pks.peaks[1].ignore = 1

    def test_mass_plot_uses_stored_data_and_labels_only_active_peaks(self):
        plot = self.engine.makeplot2()
        spectrum, active = plot.subplot1.lines
        np.testing.assert_array_equal(spectrum.get_xdata(), [100, 110, 120])
        np.testing.assert_array_equal(active.get_xdata(), [110])
        self.assertIn("Plot 2:", self.output.getvalue())

        peaks = peakstructure.Peaks()
        self.assertIs(self.engine.makeplot2(plot=plot, pks=peaks, config=self.engine.config, silent=True), plot)
        self.assertEqual(len(plot.subplot1.lines), 1)

    def test_small_mass_data_does_not_create_a_spectrum(self):
        plot = self.engine.makeplot2(data=np.array([[100, 1]]))
        self.assertFalse(plot.flag)
        self.assertIn("Data Too Small", self.output.getvalue())

    def test_bar_chart_shows_active_peak_height_integral_or_zero(self):
        plot = self.engine.makeplot6()
        for display, height in (("height", 1), ("integral", 4), ("unknown", 0)):
            with self.subTest(display=display):
                self.assertIs(self.engine.makeplot6(plot=plot, show=display, config=self.engine.config), plot)
                bar, = plot.subplot1.patches
                self.assertEqual(bar.get_height(), height)
                self.assertEqual(plot.subplot1.get_xticklabels()[0].get_text(), "Active")
        empty_plot = self.engine.makeplot6(pks=peakstructure.Peaks())
        self.assertFalse(empty_plot.flag)

    def test_charge_grids_use_stored_defaults_and_accept_explicit_data(self):
        engine = self.engine
        engine.config.publicationmode = 0
        engine.data.mzgrid = np.array([[50, 2, 1], [50, 3, 2], [55, 2, 4], [55, 3, 3]])
        engine.data.ztab = np.array([2, 3])
        engine.data.massgrid = np.array([[1, 2], [2, 4], [3, 2]]).ravel()
        mz_plot = engine.makeplot3()
        self.assertTrue(mz_plot.flag)
        np.testing.assert_array_equal(mz_plot.data, engine.data.mzgrid)
        new_grid = engine.data.mzgrid.copy()
        new_grid[:, 0] += 10
        self.assertIs(engine.makeplot3(mz_plot, new_grid, engine.config), mz_plot)
        np.testing.assert_array_equal(mz_plot.data, new_grid)

        mass_plot = engine.makeplot5()
        self.assertTrue(mass_plot.flag)
        self.assertEqual(mass_plot.subplot1.get_title(), "Mass vs. Charge")
        np.testing.assert_array_equal(np.unique(mass_plot.data[:, 0]), [100, 110, 120])
        self.assertIs(engine.makeplot5(
            mass_plot, engine.data.massdat + [10, 0], engine.data.ztab + 1, engine.data.massgrid, engine.config
        ), mass_plot)
        np.testing.assert_array_equal(np.unique(mass_plot.data[:, 0]), [110, 120, 130])
        np.testing.assert_array_equal(np.unique(mass_plot.data[:, 1]), [3, 4])

    def test_batch_mode_skips_plotting(self):
        self.engine.config.batchflag = 1
        for plot in (self.engine.makeplot2(), self.engine.makeplot3(), self.engine.makeplot5(), self.engine.makeplot6()):
            self.assertFalse(plot.flag)
        self.assertIsNone(self.engine.makeplot4())

    def test_isolated_spectrum_filters_mz_markers_and_scales_isotope_sticks(self):
        engine = self.engine
        engine.config.isotopemode = 1
        engine.config.separation = 0.5
        engine.config.peakplotthresh = 0.5
        active, ignored = engine.pks.peaks
        active.mztab = [[50, 1], [55, 5]]
        active.mztab2 = [[50, 0.5], [55, 1]]
        active.stickdat = [0, 4, 2]
        ignored.stickdat = [0, 8, 0]
        plot = engine.makeplot4()
        spectrum, markers, isolated = plot.subplot1.lines
        np.testing.assert_array_equal(spectrum.get_xdata(), [50, 55, 60])
        np.testing.assert_array_equal(markers.get_xdata(), [55])
        np.testing.assert_array_equal(isolated.get_ydata(), [-0.5, 0, -0.25])
        self.assertIn("Plot 4:", self.output.getvalue())

        engine.config.peakplotthresh = 1
        self.assertIs(engine.makeplot4(plot, engine.data.data2, engine.pks, engine.config, silent=True), plot)
        self.assertEqual(len(plot.subplot1.lines), 1)

    def test_isotope_plot_falls_back_for_uneven_stick_arrays(self):
        engine = self.engine
        engine.config.isotopemode = 1
        engine.config.separation = 0.5
        engine.pks.peaks[0].stickdat = [0, 4, 2]
        plot = engine.makeplot4(silent=True)
        self.assertEqual(len(plot.subplot1.lines), 2)
        np.testing.assert_array_equal(plot.subplot1.lines[-1].get_ydata(), [-0.5, 3.5, 1.5])

    def test_makeplot3_and_makeplot5_align_charge_rows_with_the_horizontal_axis(self):
        self.engine.config.discreteplot = 1
        data = self.engine.data
        data.ztab = np.array([2, 3])
        data.mzgrid = np.array([[100, 2, 1], [100, 3, 4], [101, 2, 2], [101, 3, 8]])
        data.massdat = np.array([[300, 6], [301, 12]])
        data.massgrid = np.array([2, 4, 3, 9])

        for plot, expected, limits in ((self.engine.makeplot3(), [[1, 2], [4, 8]], [100, 101]),
                                       (self.engine.makeplot5(), [[2, 3], [4, 9]], [300, 301])):
            np.testing.assert_array_equal(plot.subplot1.images[0].get_array(), expected)
            np.testing.assert_allclose(plot.subplot1.get_xlim(), limits)
            np.testing.assert_allclose(plot.subplot1.get_ylim(), [2, 3])

    def test_makeplot2_and_makeplot6_only_render_included_peaks(self):
        self.engine.pks = peakstructure.Peaks()
        self.engine.data.massdat = np.array([[99., 0.], [100., 8.], [101., 4.], [102., 0.]])
        self.engine.pks.add_peaks([[100., 8.], [101., 4.]])
        self.engine.pks.default_params()
        self.engine.pks.peaks[0].integral = 26
        self.engine.pks.peaks[1].ignore = 1

        spectrum = self.engine.makeplot2(silent=True)
        self.assertEqual(len(spectrum.subplot1.lines), 2)
        np.testing.assert_array_equal(spectrum.subplot1.lines[1].get_xdata(), [100])
        np.testing.assert_array_equal(spectrum.subplot1.lines[1].get_ydata(), [8])
        bars = self.engine.makeplot6(show="integral")
        self.assertEqual([bar.get_height() for bar in bars.subplot1.patches], [26])

    def test_makeplot4_uses_charge_threshold_and_offsets_convolved_species(self):
        self.engine.data.data2 = np.array([[100., 1.], [101., 1.], [102., 1.]])
        self.engine.pks = peakstructure.Peaks()
        self.engine.pks.add_peaks([[100., 4.], [102., 1.]])
        self.engine.pks.default_params()
        self.engine.config.separation = 0.5
        self.engine.config.peakplotthresh = 0.5
        first, second = self.engine.pks.peaks
        first.mztab = np.array([[100, 4, 0], [102, 1, 2]])
        first.mztab2 = np.array([[100, 0.8, 0], [102, 0.2, 2]])
        first.stickdat = np.array([4, 0, 1])
        second.ignore = 1

        plot = self.engine.makeplot4(silent=True)

        data, dots, convolved = plot.subplot1.lines
        np.testing.assert_array_equal(data.get_ydata(), [1, 1, 1])
        np.testing.assert_array_equal(dots.get_xdata(), [100])
        np.testing.assert_array_equal(dots.get_ydata(), [0.8])
        np.testing.assert_array_equal(convolved.get_ydata(), [3.5, -0.5, 0.5])


class TestEngineBaseHtmlReport(EngineBaseTestCase):
    def test_default_report_writes_indexed_path_peak_table_and_pngs(self):
        engine = self.engine
        engine.config.filename = "Sample spectrum"
        engine.data.massdat = np.array([[100, 0.5], [110, 1]])
        engine.data.data2 = np.array([[50, 0.5], [55, 1]])
        engine.pks.add_peaks(np.array([[110, 1]]))
        with tempfile.TemporaryDirectory() as directory, patch(
            "unidec.modules.unidec_enginebase.webbrowser.open_new_tab"
        ) as open_tab:
            engine.config.reportfile = str(Path(directory, "report.html"))
            filename = engine.gen_html_report(
                findex=3, del_columns=["Height"], results_string="Report summary", interactive=True, allpng=True
            )
            self.assertEqual(filename, str(Path(directory, "report_3.html")))
            open_tab.assert_called_once_with(filename)
            report = html.fromstring(Path(filename).read_text(encoding="utf-8"))
        self.assertIn("Sample spectrum", report.text_content())
        self.assertIn("Report summary", report.text_content())
        self.assertIn("UniDec Parameters", report.text_content())
        columns = report.xpath('//table[@class="dataframe"]/thead/tr/th/text()')
        self.assertIn("Mass", columns)
        self.assertNotIn("Height", columns)
        sources = report.xpath('//div[@class="grid-container"]//img/@src')
        self.assertEqual(len(sources), 2)
        self.assertTrue(all(src.startswith("data:image/png;base64,") for src in sources))
        self.assertIn("Interactive HTML reports are disabled", self.output.getvalue())

    def test_report_drops_empty_plot_row_and_allows_flat_even_length_input(self):
        engine = self.engine
        engine.data.massdat = np.array([[100, 0.5], [110, 1]])
        plot = engine.makeplot2(silent=True)
        engine.data = MetaDataSet(engine)
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory, "report.html"))
            engine.gen_html_report(outfile=path, plots=[None, None, plot, None], open_in_browser=False)
            report = html.fromstring(Path(path).read_text(encoding="utf-8"))
        row, = report.xpath('//div[@class="grid-container"]/div[@class="row"]')
        self.assertEqual(len(row.xpath('.//svg')), 1)
        self.assertEqual(len(row.xpath('.//p')), 1)
        self.assertFalse(report.xpath('//table[@class="dataframe"]'))
