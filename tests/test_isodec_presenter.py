"""Exercise IsoDec presenter routing, validation, and plotting contracts."""

from importlib.util import find_spec
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestIsoDecPresenter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec import IsoDecGUI
        from unidec.modules.unidecstructure import UniDecConfig

        cls.module = IsoDecGUI
        cls.config_type = UniDecConfig

    def setUp(self):
        self.pres = self.module.IsoDecPres.__new__(self.module.IsoDecPres)
        self.config = self.config_type()
        self.idconfig = self.config.idconfig
        self.data = np.array([[500., 3.], [501., 1.], [502., 2.]])
        self.pres.eng = create_autospec(self.module.UniDec, instance=True, config=self.config, data=SimpleNamespace(
            rawdata=self.data, data2=self.data, massdat=self.data), pks=self.module.Peaks())
        self.pres.isodeceng = create_autospec(self.module.IsoDecRuntime, instance=True,
                                            config=self.idconfig, pks=SimpleNamespace(masses=[], peaks=[]),
                                            reader=None, analyte_type=None)
        self.pres.view = Mock()
        self.pres.view.controls.ctlsequence.GetValue.return_value = ""
        self.pres.view.controls.ctlfragmentppm.GetValue.return_value = "5"
        self.pres.view.controls.ctlavgpeakmasses.GetValue.return_value = False
        self.pres.view.plot1.subplot1 = SimpleNamespace(lines=[], texts=[], collections=[], patches=[])
        self.pres.sequence_path = None
        self.pres.match_source_ready = False
        self.pres.export_config = Mock()
        self.pres.import_config = Mock()
        self.pres.write_to_recent = Mock()
        message = patch.object(self.module.wx, "MessageBox")
        self.message = message.start()
        self.addCleanup(message.stop)

    def test_initialization_reads_recents_and_opens_a_command_line_file(self):
        with tempfile.NamedTemporaryFile(suffix=".txt") as sample:
            for infile, opened in ((None, []), ("absent-spectrum.txt", []), (sample.name, [call(sample.name)])):
                def initialize(presenter, *args, **kwargs):
                    presenter.infile = infile

                with self.subTest(infile=infile), \
                        patch.object(self.module.UniDecPres, "__init__", autospec=True, side_effect=initialize), \
                        patch.object(self.module, "IsoDecRuntime"), patch.object(self.module, "UniDec"), \
                        patch.object(self.module, "IsoDecView"), \
                        patch.object(self.module.IsoDecPres, "read_recent", return_value=["recent"]), \
                        patch.object(self.module.IsoDecPres, "on_open_file") as launch:
                    self.assertEqual(self.module.IsoDecPres().recent_files, ["recent"])
                    self.assertEqual(launch.call_args_list, opened)

    def test_open_file_reuses_reader_and_restores_sequence_per_file(self):
        self.assertFalse(self.pres.match_source_ready)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.config.udir = str(root)
            (root / "seq.fasta").write_text(">sample\nABC\n\nDEF\n", encoding="utf-8")

            def open_file(*args, **kwargs):
                self.pres.isodeceng.reader = object()
                self.config.polarity = "Negative"

            self.pres.eng.open_file.side_effect = open_file
            self.pres.on_open_file(str(root / "sample.txt"), refresh=True)
            self.pres.eng.open_file.assert_called_once_with(
                "sample.txt", directory, refresh=True, isodeceng=self.pres.isodeceng, simple_output=True)
            self.assertLess(self.idconfig.adductmass, 0)
            self.pres.view.controls.ctlsequence.SetValue.assert_called_with("ABCDEF")
            self.pres.view.plot1.centroid_plot.assert_called_once()
            self.pres.eng.open_file.side_effect = None
            self.config.polarity = "Positive"
            self.config.batchflag = 1
            self.pres.on_open_file("next.txt", directory)
            self.assertLess(self.idconfig.adductmass, 0)
            self.pres.match_isodec_adduct_polarity()
            self.assertGreater(self.idconfig.adductmass, 0)
            self.config.polarity = "unknown"
            self.pres.match_isodec_adduct_polarity()
            self.assertGreater(self.idconfig.adductmass, 0)
            self.config.udir = ""
            self.pres.on_open_file("imported.txt", directory, skipengine=True)
            self.assertEqual(self.pres.eng.open_file.call_count, 2)
            self.pres.view.controls.ctlsequence.SetValue.assert_called_with("")
            self.pres.view.SetStatusText.assert_called_with("Ready", number=5)

    def test_raw_conversion_cancel_failure_and_success(self):
        self.pres.on_open_file = Mock()
        with patch.object(self.module.FileDialogs, "open_single_dir_dialog", side_effect=[None, ""]):
            self.pres.on_raw_open()
            self.pres.on_raw_open()
        self.pres.eng.raw_process.assert_not_called()
        self.pres.eng.raw_process.side_effect = [(None, "conversion"), ("out.txt", "conversion")]
        self.pres.on_raw_open(dirname="input.raw")
        self.pres.on_open_file.assert_not_called()
        self.pres.on_raw_open(dirname="input.raw")
        self.pres.eng.raw_process.assert_called_with(str(Path("input.raw").absolute()), True, binsize=None)
        self.pres.on_open_file.assert_called_once_with("out.txt", "conversion")

    def test_preparation_dispatches_profile_vendor_and_centroid_data(self):
        self.pres.fix_parameters = Mock()
        self.pres.isodeceng.reader = Mock()
        self.pres.isodeceng.reader.grab_all_centroid_dat.return_value = self.data
        filtered = self.data[:2]
        with patch.object(self.module, "get_all_centroids", return_value=filtered) as centroid, \
                patch.object(self.module.ud, "datacompsub", return_value=filtered) as subtract:
            for path, centroided, background in [
                ("profile.txt", False, 0), ("profile.raw", False, 0), ("profile.raw", False, 4),
                ("centroid.txt", True, 0), ("centroid.txt", True, 4),
            ]:
                with self.subTest(path=path, centroided=centroided, background=background):
                    self.pres.top_path = path
                    self.config.centroided = centroided
                    self.idconfig.background_subtraction = background
                    self.pres.on_dataprep_button()
                    expected = filtered if path == "profile.txt" or background else self.data
                    self.assertIs(self.pres.eng.data.data2, expected)
                    self.pres.eng.process_data.assert_called_with(centroid=True)
            with patch.object(self.module.os.path, "isdir", return_value=True):
                self.pres.top_path = "directory.raw"
                self.config.centroided = False
                self.pres.on_dataprep_button()
            self.assertEqual(centroid.call_count, 2)
            self.assertIs(centroid.call_args.args[0], self.data)
            self.assertEqual(subtract.call_count, 2)
        self.pres.on_dataprep_button = Mock()
        self.pres.on_full()
        self.pres.view.controls.ctlminmz.SetValue.assert_called_once_with("500.0")
        self.pres.view.controls.ctlmaxmz.SetValue.assert_called_once_with("502.0")
        self.pres.on_dataprep_button.assert_called_once()

    def test_deconvolution_and_peak_translation(self):
        self.pres.fix_parameters = Mock()
        self.pres.isodeceng.pks_to_mass.return_value = self.data
        self.pres.on_unidec_button()
        self.assertFalse(self.pres.match_source_ready)
        self.pres.translate_pks()
        self.pres.view.SetStatusText.assert_called_with("No Peaks Found", number=5)
        collection = self.pres.isodeceng.pks
        collection.peaks = [object()]
        collection.masses = [
            SimpleNamespace(monoiso=1200., clusters=[SimpleNamespace(sequence_match=None)]),
            SimpleNamespace(monoiso=1100., clusters=[
                SimpleNamespace(sequence_match="b3"), SimpleNamespace(sequence_match=["b3", "", "y4"])]),
        ]

        def merge(peaks, source, config):
            peaks.peaks = [SimpleNamespace(label=""), SimpleNamespace(label="")]

        self.pres.export_results = Mock()
        with patch.object(self.module.Peaks, "merge_isodec_pks", autospec=True, side_effect=merge):
            self.pres.on_unidec_button()
        self.assertTrue(self.pres.match_source_ready)
        self.assertIs(self.pres.eng.data.massdat, self.data)
        self.assertEqual([p.label for p in self.pres.eng.pks.peaks], ["b3, y4", ""])
        self.pres.export_results.assert_called_once()

    def test_sequence_io_and_fragment_validation(self):
        self.pres.on_match_sequence()
        self.assertIn("Run IsoDec", self.message.call_args.args[0])
        self.pres.match_source_ready = True
        self.pres.on_match_sequence()
        self.assertIn("Enter a sequence", self.message.call_args.args[0])
        controls = self.pres.view.controls
        controls.ctlsequence.GetValue.return_value = ">protein\nPEP\n\nTIDE\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "seq.fasta"
            self.pres.sequence_path = path
            with patch.object(Path, "write_text", side_effect=PermissionError("blocked")):
                self.pres._save_sequence()
            self.assertEqual(self.message.call_args.args[1], "Unable to save seq.fasta")
            for tolerance in ["nan", "-1", "bad"]:
                controls.ctlfragmentppm.GetValue.return_value = tolerance
                self.pres.on_match_sequence()
                self.assertEqual(self.message.call_args.args[1], "Sequence Matching")
            controls.ctlfragmentppm.GetValue.return_value = "5"
            self.pres.translate_pks = Mock()
            fragments = SimpleNamespace(sequence_coverage=0.5)
            with patch.object(self.module, "match_fragments", return_value=fragments) as match:
                self.pres.on_match_sequence()
            self.assertEqual(match.call_args.args[1], "PEPTIDE")
            self.pres.view.show_fragment_matches.assert_called_once_with("PEPTIDE", fragments)
            self.assertEqual(path.read_text(encoding="utf-8"), ">IsoDec sequence\nPEPTIDE\n")
            with patch.object(Path, "read_text", side_effect=UnicodeError("invalid")):
                self.pres._load_sequence()
            self.assertEqual(self.message.call_args.args[1], "Unable to load seq.fasta")
            self.pres.view.controls.ctlsequence.SetValue.assert_called_with("")
            controls.ctlsequence.GetValue.return_value = ""
            self.pres._save_sequence()
            self.assertEqual(path.read_text(encoding="utf-8"), ">IsoDec sequence\n\n")
            path.unlink()
            self.pres._save_sequence()
            self.assertFalse(path.exists())

    def test_brute_force_reuses_clean_plots_and_validates_input(self):
        controls = self.pres.view.controls
        self.pres.on_brute_force_match()
        self.assertIn("Enter a sequence", self.message.call_args.args[0])
        controls.ctlsequence.GetValue.return_value = "PEPTIDE"
        controls.ctlavgpeakmasses.GetValue.return_value = True
        self.pres.on_brute_force_match()
        self.assertIn("monoisotopic", self.message.call_args.args[0])
        controls.ctlavgpeakmasses.GetValue.return_value = False
        raw = self.pres.eng.data.data2
        for tolerance, data in [("inf", raw), ("-1", raw), ("5", np.empty(0)),
                                ("5", np.empty((2, 3))), ("5", np.empty((0, 2)))]:
            controls.ctlfragmentppm.GetValue.return_value = tolerance
            self.pres.eng.data.data2 = data
            self.pres.on_brute_force_match()
            self.pres.view.SetStatusText.assert_called_with("Brute Force Match failed", number=5)
        controls.ctlfragmentppm.GetValue.return_value = "7"
        self.pres.eng.data.data2 = raw
        result = SimpleNamespace(peaks=[object()], sequence_coverage=0.25)
        self.pres.isodeceng.brute_force_pep_match.return_value = result
        self.pres.translate_pks = Mock()
        viewplot = self.pres.view.plot1
        viewplot.data = raw
        viewplot.flag = True
        self.pres.makeplot1()
        viewplot.centroid_plot.reset_mock()
        with patch.object(self.module, "check_spacings", return_value=np.inf), \
                patch.object(self.module, "summarize_assigned_fragments") as summarize:
            self.pres.on_brute_force_match()
            summarize.assert_called_once_with(result, "PEPTIDE")
        self.assertTrue(self.pres.match_source_ready)
        viewplot.centroid_plot.assert_not_called()
        self.assertEqual(self.pres.isodeceng.brute_force_pep_match.call_args.kwargs["config"].matchtol, 7)
        self.assertNotEqual(self.idconfig.matchtol, 7)

        result.peaks.clear()
        filtered = raw[:2]
        with patch.object(self.module, "check_spacings", return_value=0), \
                patch.object(self.module, "get_all_centroids", return_value=filtered):
            viewplot.subplot1.patches.append(object())
            self.pres.on_brute_force_match()
            self.assertIs(self.pres.isodeceng.brute_force_pep_match.call_args.args[1], filtered)
            viewplot.centroid_plot.assert_called_once()
        self.assertFalse(self.pres.match_source_ready)
        self.assertEqual(self.pres.eng.data.massdat.shape, (0, 2))
        self.pres.view.plot2.clear_plot.assert_called_once()

    def test_peak_plotting_annotations_and_isotope_state(self):
        old = SimpleNamespace(monoiso=99.)
        target = SimpleNamespace(monoiso=110., mzs=[500., 501.], zs=[2, 3], mzints=[1., 2.])
        active = SimpleNamespace(ignore=False, mass=110., height=2., color="red", marker="o",
                                 mztab=[[500., 1.]], stickdat=np.array([[500., 1.]]))
        omitted = SimpleNamespace(ignore=True, mass=120., height=4.)
        unassigned = SimpleNamespace(ignore=False, mass=130., height=3., color="blue", marker="s",
                                     mztab=[], stickdat=[])
        self.pres.eng.pks = SimpleNamespace(peaks=[active, omitted, unassigned], norm=2.)
        self.pres.isodeceng.pks.masses = [old, target]
        self.pres.translate_pks = Mock()
        plot1, plot2 = self.pres.view.plot1, self.pres.view.plot2
        line = Mock()
        line.get_gid.return_value = "other"
        plot1.subplot1.lines.append(line)
        plot1.add_centroid.side_effect = lambda *args, **kwargs: plot1.subplot1.lines.append(Mock())
        self.pres.on_replot()
        plot2.plotadddot.assert_any_call(110., 4., "red", "o")
        plot1.plotadddot.assert_called_once_with(500., 1., "red", "o")
        self.pres.on_delete()
        plot1.add_centroid.assert_not_called()
        line.get_gid.return_value = "isodec_isotope"
        self.pres.on_delete()
        np.testing.assert_array_equal(plot1.add_centroid.call_args.args[0], [[500., -1.]])
        np.testing.assert_array_equal(active.stickdat, [[500., 1.]])
        plot1.subplot1.lines[-1].set_gid.assert_called_once_with("isodec_isotope")
        self.idconfig.avgpeakmasses = 1
        self.pres.update_peak_panel()
        self.pres.view.peakpanel.add_data.assert_called_with(self.pres.eng.pks, show="mass", collab1="Avg Mass")

        self.pres.view.peakpanel.selection2 = [110.]
        self.idconfig.adductmass = 1.
        self.pres.on_charge_states()
        plot1.addtext.assert_any_call("+2", 500., 1.18, nopaint=True)
        self.idconfig.adductmass = -1.
        self.pres.on_charge_states(plot=plot1, peakpanel=self.pres.view.peakpanel, data=self.data)
        plot1.addtext.assert_any_call("-3", 501., 2.18, nopaint=True)
        self.pres.on_charge_states(mass=1000.)
        self.pres.on_label_integral()
        plot2.addtext.assert_called_once_with("2.0", 110., 2.18, vlines=False, nopaint=True)
        self.pres.view.peakpanel.selection2 = []
        self.pres.on_label_integral(peakpanel=self.pres.view.peakpanel, pks=self.pres.eng.pks,
                                    plot=plot2, dataobj=self.pres.eng.data)
        self.assertEqual(plot2.addtext.call_count, 4)
        self.pres.isodeceng.remove_assigned_peaks.return_value = (self.data[:1], [])
        self.pres.on_remove_assigned_peaks()
        np.testing.assert_array_equal(self.pres.eng.data.data2, self.data[:1])

    def test_batch_export_and_automatic_matching(self):
        wx = self.module.wx
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory) / "spectra.mzML")
            out = Path(directory) / "spectra_unidecfiles"
            self.config.udir = str(out)
            dialog = Mock()
            dialog.ShowModal.side_effect = [wx.ID_CANCEL, wx.ID_OK]
            dialog.GetPath.return_value = path
            self.idconfig.write_msalign = 0
            self.idconfig.write_tsv = 0
            with patch.object(wx, "FileDialog", return_value=dialog):
                self.pres.on_batch()
                self.pres.on_batch()
            self.pres.isodeceng.process_file.assert_called_once_with(path)
            self.assertTrue(out.is_dir())
            self.assertEqual(dialog.Destroy.call_count, 2)
            self.pres.export_results()
            self.pres.isodeceng.export_peaks.assert_not_called()
            self.idconfig.write_msalign = 1
            self.idconfig.write_tsv = 1
            self.pres.view.controls.ctlsequence.GetValue.return_value = "PEPTIDE"
            self.pres.batch_process(path)
            self.pres.export_results()
            prefix = str(out / "results")
            self.assertEqual(self.pres.isodeceng.export_peaks.call_args_list, [
                call("msalign", filename=prefix, reader=None), call("tsv", prefix + ".tsv"),
                call("msalign", filename=prefix, reader=None, max_precursors=1),
                call("tsv", filename=prefix + ".tsv"),
            ])
        stages = Mock()
        for name in ("on_dataprep_button", "on_unidec_button", "on_pick_peaks",
                     "on_plot_peaks", "on_plot_dists", "on_match_sequence"):
            setattr(self.pres, name, getattr(stages, name))
        self.pres.on_run_all()
        stages.on_match_sequence.assert_not_called()
        self.pres.match_source_ready = True
        stages.reset_mock()
        self.pres.on_run_all()
        self.assertEqual([entry[0] for entry in stages.mock_calls], [
            "on_dataprep_button", "on_unidec_button", "on_pick_peaks",
            "on_plot_peaks", "on_plot_dists", "on_match_sequence"])
        self.pres.view.controls.ctlsequence.GetValue.return_value = ""
        self.pres.on_run_all()
        self.assertEqual(stages.on_match_sequence.call_count, 1)

    def test_parameter_reset_and_warnings(self):
        self.pres.on_init_config()
        self.idconfig = self.config.idconfig
        for settings, iso, expected, expected_iso, status in [
            (dict(minmz=None, maxmz=None, reductionpercent=-1, subbuff=-1, massbins=0),
             dict(css_thresh=-1, matchtol=0, maxshift=-1, knockdown_rounds=0, datathreshold=-1,
                  peakwindow=2, peakthresh=-1),
             dict(minmz=None, maxmz=None, reductionpercent=0, subbuff=0, massbins=1),
             dict(css_thresh=0, matchtol=5, maxshift=0, knockdown_rounds=1, datathreshold=0,
                  peakwindow=3, peakthresh=1e-7), "Problems"),
            (dict(minmz=-5, maxmz=-10, reductionpercent=120),
             dict(css_thresh=2, maxshift=10, knockdown_rounds=25, datathreshold=2),
             dict(minmz=None, maxmz=None, reductionpercent=80),
             dict(css_thresh=0.99, maxshift=3, knockdown_rounds=5, datathreshold=0.05), "Problems"),
            (dict(minmz="bad", maxmz="bad"), dict(css_thresh=0.1, matchtol=1500, maxshift=7,
                 knockdown_rounds=15, adductmass=2., datathreshold=0.6, mzwindowlb=-7., mzwindowub=7.),
             {}, {}, "Warnings"),
            (dict(minmz=100., maxmz=900.), dict(css_thresh=0.8, matchtol=4, maxshift=2, knockdown_rounds=5,
                 datathreshold=0.2, adductmass=1.007276, mzwindowlb=-2., mzwindowub=2.),
             {}, {}, ""),
        ]:
            with self.subTest(status=status, iso=iso):
                vars(self.config).update(settings)
                vars(self.idconfig).update(iso)
                self.pres.fix_parameters()
                self.assertEqual({key: getattr(self.config, key) for key in expected}, expected)
                self.assertEqual({key: getattr(self.idconfig, key) for key in expected_iso}, expected_iso)
                self.assertTrue(self.pres.view.SetStatusText.call_args.args[0].startswith(status))

    def test_isodec_adduct_mass_stays_independent(self):
        from types import SimpleNamespace

        from unidec.IsoDecGUI import IsoDecPres
        from unidec.modules.unidecstructure import UniDecConfig

        config = UniDecConfig()
        config.adductmass = 1.007276467
        config.idconfig.adductmass = 22.989
        pres = IsoDecPres.__new__(IsoDecPres)
        pres.eng = SimpleNamespace(config=config)
        pres.isodeceng = SimpleNamespace(config=None)

        pres.translate_config()
        self.assertIs(pres.isodeceng.config, config.idconfig)
        self.assertEqual((config.adductmass, config.idconfig.adductmass), (1.007276467, 22.989))

        config.polarity = "Negative"
        pres.match_isodec_adduct_polarity()
        self.assertEqual((config.adductmass, config.idconfig.adductmass), (1.007276467, -22.989))
        config.polarity = "Positive"
        pres.match_isodec_adduct_polarity()
        self.assertEqual(config.idconfig.adductmass, 22.989)

    def test_brute_force_uses_prepared_centroids(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from types import SimpleNamespace
        from unittest.mock import Mock, patch

        import numpy as np
        from unidec.IsoDecGUI import IsoDecPres
        from isodec.config import IsoDecConfig

        value = lambda item: SimpleNamespace(GetValue=lambda: item)
        spectrum = np.array([[300.0, 2.0], [300.5, 5.0], [301.0, 3.0]])
        controls = SimpleNamespace(
            ctlavgpeakmasses=value(False), ctlfragmentppm=value("5"),
            ctlfragmentation=value("ETD"),
        )
        view = SimpleNamespace(
            controls=controls, export_gui_to_config=Mock(), SetStatusText=Mock(),
            peakpanel=SimpleNamespace(clear_list=Mock()), clear_all_plots=Mock(),
            plot1=SimpleNamespace(flag=True, data=spectrum, subplot1=SimpleNamespace(
                lines=[object()], texts=[], collections=[], patches=[])),
            plot2=SimpleNamespace(clear_plot=Mock()), clear_fragment_plot=Mock(),
        )
        collection = SimpleNamespace(peaks=[])
        matcher = Mock(return_value=collection)
        pres = IsoDecPres.__new__(IsoDecPres)
        pres.view = view
        pres.eng = SimpleNamespace(
            data=SimpleNamespace(data2=spectrum, rawdata=spectrum + [100, 0]),
        )
        pres.isodeceng = SimpleNamespace(config=IsoDecConfig(), brute_force_pep_match=matcher)
        pres._spectrum_plot_artists = (1, 0, 0, 0)
        pres._sequence_text = Mock(return_value="PEPTIDE")
        pres._save_sequence = Mock()
        pres.translate_config = Mock()
        pres.makeplot1 = Mock()

        output = StringIO()
        with patch("unidec.IsoDecGUI.match_fragments"), redirect_stdout(output):
            pres.on_brute_force_match()

        self.assertIs(matcher.call_args.args[1], spectrum)
        self.assertTrue(matcher.call_args.kwargs["centroided"])
        self.assertIn("Brute Force Match Done. Time:", output.getvalue())
        pres.makeplot1.assert_not_called()
        view.clear_all_plots.assert_not_called()

        mz = np.arange(300.0, 302.0, 0.001)
        intensity = sum(np.exp(-((mz - center) / 0.01) ** 2)
                        for center in (300.3, 300.9, 301.5))
        dense_data = np.column_stack((mz, intensity))
        pres.eng.data.data2 = dense_data
        with patch("unidec.IsoDecGUI.match_fragments"):
            pres.on_brute_force_match()

        self.assertLess(len(matcher.call_args.args[1]), len(dense_data))
        self.assertTrue(matcher.call_args.kwargs["centroided"])
        pres.makeplot1.assert_called_once()

        pres.eng.data.data2 = spectrum
        view.plot1.subplot1.lines.append(object())
        with patch("unidec.IsoDecGUI.match_fragments"):
            pres.on_brute_force_match()
        self.assertEqual(pres.makeplot1.call_count, 2)

    def test_sequence_panel_matches_current_peaks(self):
        import os
        import subprocess

        package_directory = Path(__file__).resolve().parents[1]
        script = """
import os
import sys
from types import SimpleNamespace
import tempfile
from pathlib import Path
from unittest.mock import patch

sys.argv = ['isodec']
import isogen
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from unidec.IsoDecGUI import IsoDecPres
import wx
import isodec
from isodec.match import MatchedCollection
from isodec.isotope import calc_isotope_dist_dual
from isodec.fragment_view import plot_fragment_matches
from unidec.modules.peakstructure import Peaks

local_isodec = Path.cwd().parent / 'IsoDec' / 'isodec'
if (local_isodec / '__init__.py').is_file():
    assert Path(isodec.__file__).resolve().parent == local_isodec.resolve()

table = pd.DataFrame(index=range(1, 8), columns=['c_match', "z'_match"])
table.loc[4] = [1.0, 1.0]
ax = Figure().subplots()
plot_fragment_matches(ax, 'PEPTIDEK', SimpleNamespace(
    fragment_matches=table, sequence_coverage=1 / 7, fragment_match_percent=100),
    residues_per_line=4)
assert tuple(ax.lines[0].get_xdata()) == (3.3, 4)
assert tuple(ax.lines[2].get_xdata()) == (0, 0.7)

recent_path = os.path.join(tempfile.gettempdir(), 'isodec-recent-test.txt')
with patch.object(IsoDecPres, 'read_recent', return_value=[recent_path]):
    app = IsoDecPres()
try:
    view = app.view
    view.SetSize((984, 728))
    view.Show()
    app.wx_app.Yield()
    assert view.fragment_panel.IsShown()
    assert view.plot2.GetPosition().x + view.plot2.GetSize().width <= view.plotpanel.GetClientSize().width
    assert all(plot.canvas.GetSize() == plot.GetSize() for plot in (view.plot1, view.plot2))
    assert view.fragment_canvas.GetSize() == view.fragment_panel.GetSize()
    assert view.plotpanel.GetVirtualSize().height == view.plotpanel.GetClientSize().height
    assert view.controls.foldpanels.GetFoldPanel(6).IsExpanded()
    assert view.peakpanel.list_ctrl.GetSize().height >= view.peakpanel.GetClientSize().height - 4
    assert view.sizerplot.GetSize().height == view.plotpanel.GetVirtualSize().height
    if view.GetClientSize().width >= 1300:
        assert view.peakpanel.GetSize().width < 300
        assert view.plotpanel.GetSize().width >= 800
    for plot in (view.plot1, view.plot2):
        plot.centroid_plot(np.array([[500, 1.2e8], [600, 2.4e8], [700, 1.1e8]]),
                           xlabel='Mass', ylabel='Intensity')
        plot.canvas.draw()
        assert plot.subplot1.yaxis.get_tightbbox(plot.canvas.get_renderer()).x0 >= 0
        plot.clear_plot()
    recent_item = view.menu.menuOpenRecent.GetMenuItems()[0]
    assert recent_item.GetItemLabelText() == os.path.basename(recent_path)
    with patch.object(app, 'on_open_file') as open_recent:
        view.ProcessEvent(wx.CommandEvent(wx.EVT_MENU.typeId, recent_item.GetId()))
    open_recent.assert_called_once_with(os.path.basename(recent_path), os.path.dirname(recent_path))
    examples = [Path(path) for _, path, _ in view.menu.masterd2]
    ca_etd = next(path for path in examples if path.name == 'ca_etd.dat')
    assert (ca_etd.with_suffix('').with_name('ca_etd_unidecfiles') / 'seq.fasta').is_file()
    with patch.object(app, 'on_open_file') as open_example:
        view.menu.load_example_data(examples.index(ca_etd))
    open_example.assert_called_once_with(ca_etd.name, str(ca_etd.parent))
    item_id, _, item = view.menu.masterd2[examples.index(ca_etd)]
    with patch.object(app, 'on_open_file') as open_example:
        assert view.ProcessEvent(wx.CommandEvent(wx.EVT_MENU.typeId, item.GetId()))
        view.menu.on_example_data(item_id)
        assert open_example.call_count == 2
    with patch('builtins.print') as output:
        view.menu.on_example_data(None)
    assert output.call_count == 2
    controls = view.controls
    assert controls.ctlfragmentation.GetValue() == 'ETD'
    assert controls.ctlfragmentppm.GetValue() == '5'
    assert controls.ctlmultiplemonoisotopics.GetValue()
    with patch('wx.MessageBox') as message:
        app.on_match_sequence()
    assert 'Run IsoDec' in message.call_args.args[0]
    with tempfile.TemporaryDirectory() as directory:
        flags, files = view.save_all_figures('pdf', header=os.path.join(directory, 'empty'))
        assert (flags, files) == ([], [])

    mass = isogen.calc_pep_fragments('PEPTIDE', fragmentation_type='HCD')['b2']
    app.isodeceng.pks = MatchedCollection().add_peaks([SimpleNamespace(monoiso=mass)])
    app.match_source_ready = True
    controls.ctlsequence.SetValue('PEPTIDE')
    controls.ctlfragmentation.SetValue('HCD')
    controls.ctlfragmentppm.SetValue('5')
    app.on_match_sequence()
    assert app.isodeceng.pks.peaks[0].sequence_match == 'b2'
    assert view.fragment_panel.IsShown()
    assert len(view.fragment_ax.lines) == 2
    assert 'Fragments Matched' in view.fragment_ax.get_title(loc='left')
    assert '16.7%' in view.GetStatusBar().GetStatusText(5)
    peak = app.isodeceng.pks.peaks[0]
    peak.monoiso = mass + 10
    peak.monoisos = [mass + 10, mass]
    controls.ctlmultiplemonoisotopics.SetValue(False)
    app.on_match_sequence()
    assert peak.sequence_match is None
    assert peak.monoisos == [mass + 10, mass]
    controls.ctlmultiplemonoisotopics.SetValue(True)
    app.on_match_sequence()
    assert peak.sequence_match == 'b2'
    controls.ctlavgpeakmasses.SetValue(True)
    with patch('unidec.IsoDecGUI.match_fragments', wraps=isodec.match_fragments) as matcher:
        app.on_match_sequence()
    assert matcher.call_args.kwargs['monoisotopic'] is False
    assert matcher.call_args.kwargs['match_multiple_monoisotopics'] is True
    controls.ctlavgpeakmasses.SetValue(False)
    app.on_match_sequence()
    with tempfile.TemporaryDirectory() as directory:
        flags, files = view.save_all_figures('pdf', header=directory + '/sequence')
        assert flags == [3]
        assert files[0][1].endswith('sequence_Figure3.pdf')
        assert os.path.isfile(files[0][1])

    controls.ctlfragmentppm.SetValue('-1')
    with patch('wx.MessageBox') as message:
        app.on_match_sequence()
    assert 'non-negative' in message.call_args.args[0]
    assert len(view.fragment_ax.lines) == 2

    with patch.object(app, 'on_dataprep_button'), patch.object(app, 'on_unidec_button'), patch.object(
        app, 'on_pick_peaks'
    ), patch.object(app, 'on_plot_peaks'), patch.object(app, 'on_plot_dists'), patch.object(
        app, 'on_match_sequence'
    ) as match_step:
        app.on_run_all()
        assert match_step.call_count == 1
        controls.ctlsequence.SetValue('')
        app.on_run_all()
        assert match_step.call_count == 1
    controls.ctlsequence.SetValue('PEPTIDE')

    with tempfile.TemporaryDirectory() as directory:
        old_dir, new_dir, empty_dir = (Path(directory) / name for name in ('old', 'new', 'empty'))
        for folder in (old_dir, new_dir, empty_dir):
            folder.mkdir()
        app.sequence_path = old_dir / 'seq.fasta'
        controls.ctlsequence.SetValue('S[Acetylation]HHS')
        (new_dir / 'seq.fasta').write_text('>previous sequence\\nS[Acetylation]\\nHHS\\n', encoding='utf-8')

        def open_into(folder):
            with patch.object(app, 'export_config'), patch.object(
                app.eng, 'open_file', side_effect=lambda *args, **kwargs: setattr(
                    app.eng.config, 'udir', str(folder))
            ), patch.object(app, 'makeplot1'), patch.object(app, 'import_config'), patch.object(
                app, 'write_to_recent'
            ), patch.object(view.menu, 'update_recent'):
                app.on_open_file('sample.txt', directory=directory)
                assert app.eng.open_file.call_args.kwargs['simple_output'] is True

        open_into(new_dir)
        assert (old_dir / 'seq.fasta').read_text(encoding='utf-8') == '>IsoDec sequence\\nS[Acetylation]HHS\\n'
        assert controls.ctlsequence.GetValue() == 'S[Acetylation]HHS'
        open_into(empty_dir)
        assert controls.ctlsequence.GetValue() == ''

        class StopProcess(Exception):
            pass

        controls.ctlsequence.SetValue('PEPTIDE')
        with patch.object(view, 'export_gui_to_config'), patch.object(
            app, 'fix_parameters'
        ), patch.object(app, 'translate_config'), patch.object(
            app, 'export_config'
        ), patch.object(view.peakpanel, 'clear_list') as clear_peaks, patch.object(
            app.isodeceng, 'batch_process_spectrum', side_effect=StopProcess
        ):
            try:
                app.on_unidec_button()
            except StopProcess:
                pass
        clear_peaks.assert_called_once()
        assert (empty_dir / 'seq.fasta').read_text(encoding='utf-8') == '>IsoDec sequence\\nPEPTIDE\\n'

    view.clear_all_plots()
    assert not view.fragment_ax.lines

    assert controls.bruteforcebutton.GetLabel() == 'Brute Force Match'
    controls.ctlfragmentation.SetValue('HCD')
    controls.ctlfragmentppm.SetValue('5')
    controls.ctlsequence.SetValue('PEPTIDE')
    controls.ctlcentroided.SetValue(True)
    batch = isogen.calc_pep_fragment_isodists('PEPTIDE', fragmentation_type='HCD')
    index = batch.labels.index('b6')
    values = batch.intensities[index]
    positions = np.flatnonzero(values > values.max() * 0.01)
    spectrum = np.column_stack((batch.masses[index] / 2 + positions * 1.0033 / 2 + 1.007276467,
                                values[positions] * 100))
    app.eng.data.rawdata = spectrum
    app.eng.data.data2 = spectrum
    app.sequence_path = None
    controls.ctlminmz.SetValue(str(spectrum[0, 0] - 1))
    controls.ctlmaxmz.SetValue(str(spectrum[-1, 0] + 1))
    with patch('wx.MessageBox') as brute_message, patch.object(app, 'makeplot1'), patch.object(
        app, 'makeplot2'
    ):
        app.on_brute_force_match()
    assert brute_message.call_args is None
    assert any(peak.sequence_match == 'b6' and peak.z == 2 for peak in app.isodeceng.pks)
    assert app.isodeceng.pks.masses
    assert np.isclose(app.isodeceng.pks.fragment_matches.loc[6, 'b_match'], batch.masses[index])
    assert view.fragment_panel.IsShown()
    assert view.fragment_has_matches
    assert len(view.fragment_ax.lines) == 2
    assert view.fragment_ax.get_title(loc='left').startswith('Sequence Coverage:')
    assert 'Fragments Matched' not in view.fragment_ax.get_title(loc='left')
    assert view.peakpanel.list_ctrl.GetItemCount() == len(app.eng.pks.peaks)
    assert any('b6' in view.peakpanel.list_ctrl.GetItem(i, 4).GetText()
               for i in range(view.peakpanel.list_ctrl.GetItemCount()))
    assert 'Brute Force Match:' in view.GetStatusBar().GetStatusText(5)
    app.on_match_sequence()
    assert any('b6' in view.peakpanel.list_ctrl.GetItem(i, 4).GetText()
               for i in range(view.peakpanel.list_ctrl.GetItemCount()))
    controls.ctlavgpeakmasses.SetValue(True)
    with patch('wx.MessageBox') as message:
        app.on_brute_force_match()
    assert 'Turn off Average Mass' in message.call_args.args[0]

    peaks = Peaks()
    peaks.add_peaks(np.array([[600.12341, 10], [600.12349, 8]]))
    peaks.default_params()
    for index, peak in enumerate(peaks.peaks):
        peak.mztab = np.array([[500 + index, 10]])
        peak.stickdat = np.array([[500 + index, 5]])
        peak.avgmass = 601.12341 + index
    app.eng.pks = peaks
    app.eng.data.data2 = np.array([[500, 10], [501, 8]])
    app.eng.data.massdat = np.array([[600, 10], [601, 8]])
    view.peakpanel.add_data(peaks, collab1='Avg Mass')
    assert view.peakpanel.list_ctrl.GetItem(0, 1).GetText() == '601.123'
    assert view.peakpanel._item_mass(0) == peaks.peaks[0].mass
    view.peakpanel.add_data(peaks, show='zs')
    assert view.peakpanel.list_ctrl.GetColumnWidth(1) == 80
    assert view.peakpanel.list_ctrl.GetColumnWidth(3) == 40
    assert view.peakpanel.list_ctrl.GetColumnWidth(4) == 55
    assert [view.peakpanel.list_ctrl.GetItem(i, 1).GetText() for i in range(2)] == [
        '600.123', '600.123']
    app.plot_mass_peaks()
    app.plot_mz_peaks()
    app.on_plot_dists()
    assert sum(line.get_gid() == 'isodec_isotope' for line in view.plot1.subplot1.lines) == 2
    view.peakpanel.list_ctrl.Select(0)
    view.peakpanel.on_popup_two()
    assert [peak.ignore for peak in peaks.peaks] == [0, 1]
    isotopes = [line for line in view.plot1.subplot1.lines if line.get_gid() == 'isodec_isotope']
    assert len(isotopes) == 1
    assert 500 in isotopes[0].get_xdata()
    view.peakpanel.on_popup_three()
    assert sum(line.get_gid() == 'isodec_isotope' for line in view.plot1.subplot1.lines) == 2
    app.plot_mz_peaks()
    view.peakpanel.list_ctrl.Select(0)
    view.peakpanel.on_popup_two()
    assert not any(line.get_gid() == 'isodec_isotope' for line in view.plot1.subplot1.lines)

    with tempfile.TemporaryDirectory() as directory:
        app.eng.config.udir = directory
        app.eng.config.idconfig.write_msalign = 1
        app.eng.config.idconfig.write_tsv = 1
        with patch.object(app.isodeceng, 'export_peaks') as export:
            app.export_results()
        assert [call.kwargs['filename'] for call in export.call_args_list] == [
            str(Path(directory) / 'results'), str(Path(directory) / 'results.tsv')]

        spectrum_path = Path(directory) / 'sample.dat'
        spectrum_path.write_text('500 1\\n501 2\\n', encoding='utf-8')
        current_directory = os.getcwd()
        with patch.object(app.isodeceng, 'process_file'), patch.object(
            view, 'export_gui_to_config'
        ), patch.object(app.isodeceng, 'export_peaks') as export:
            app.batch_process(str(spectrum_path))
        output = Path(directory) / 'sample_unidecfiles'
        assert (output / 'seq.fasta').is_file()
        assert [call.kwargs.get('filename', call.args[1] if len(call.args) > 1 else None)
                for call in export.call_args_list] == [
                    str(output / 'results'), str(output / 'results.tsv')]
        assert os.getcwd() == current_directory
finally:
    app.view.Destroy()
    app.wx_app.Yield()
    app.wx_app.Destroy()
"""
        environment = os.environ.copy()
        environment["PYTHONPATH"] = os.pathsep.join(
            (str(package_directory), environment.get("PYTHONPATH", ""))
        )
        result = subprocess.run(
            [sys.executable, "-c", script], cwd=package_directory, env=environment,
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
