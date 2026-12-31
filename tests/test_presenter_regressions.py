"""Regression tests for presenter handlers without constructing wx windows."""

import importlib.util
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import (
    configure_synthetic_cd_events, configure_synthetic_triangle, require_native,
    synthetic_cd_events, synthetic_triangle, write_synthetic_mzml,
)


@unittest.skipUnless(importlib.util.find_spec("wx"), "wxPython is not installed")
class TestPresenterRegressions(unittest.TestCase):
    def test_canceled_raw_folder_preserves_current_file_and_directory(self):
        from unidec import GUniDec, IsoDecGUI
        for module, presenter_type in ((GUniDec, GUniDec.UniDecApp),
                                       (IsoDecGUI, IsoDecGUI.IsoDecPres)):
            for canceled in (None, ""):
                with self.subTest(presenter=presenter_type.__name__, canceled=canceled):
                    presenter = presenter_type.__new__(presenter_type)
                    config = SimpleNamespace(dirname="current", filename="current.txt", confname="current.conf")
                    presenter.eng = Mock(config=config)
                    presenter.view = Mock()
                    presenter.export_config = Mock()
                    presenter.on_open_file = Mock()
                    with patch.object(module.FileDialogs, "open_single_dir_dialog", return_value=canceled):
                        presenter.on_raw_open()
                    self.assertEqual((config.dirname, config.filename), ("current", "current.txt"))
                    presenter.eng.raw_process.assert_not_called()
                    presenter.on_open_file.assert_not_called()

    def test_coloring_peaks_uses_the_supplied_peak_collection(self):
        from unidec.modules.unidec_presbase import UniDecPres
        presenter = UniDecPres.__new__(UniDecPres)
        presenter.eng = Mock(pks=SimpleNamespace(peaks=[]), data=SimpleNamespace(ztab=[]))
        presenter.view = Mock()
        presenter.plot_integral = Mock()
        peak = SimpleNamespace(mass=100, intervalFWHM=[98, 103], color="red")
        presenter.on_color_peaks(mass=[100], pks=SimpleNamespace(peaks=[peak]))
        args, kwargs = presenter.plot_integral.call_args
        np.testing.assert_array_equal(args[0], [96, 106])
        self.assertEqual(kwargs["color"], "red")

    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.GUniDec import UniDecApp
        from unidec.IsoDecGUI import IsoDecPres
        from unidec.modules.CDEng import UniDecCD
        from unidec.modules.HTEng import UniChromCDEng
        from unidec.modules.unidec_presbase import UniDecPres
        from unidec.UniChromCD import UniChromCDApp
        from unidec.UniDecCD import UniDecCDApp

        cls.wx = wx
        cls.unidec_presenter = UniDecApp
        cls.paste_presenters = (UniDecPres,)
        cls.open_presenters = (UniDecPres,)
        cls.report_presenters = (UniDecPres, UniDecCDApp)
        cls.cd_workflows = ((UniDecCDApp, UniDecCD), (UniChromCDApp, UniChromCDEng))

    def test_open_dispatches_filename_and_directory(self):
        for presenter_type in self.open_presenters:
            with self.subTest(presenter=presenter_type.__name__):
                presenter = presenter_type.__new__(presenter_type)
                presenter.view = Mock()
                presenter.on_open_file = Mock()
                with patch.object(self.wx, "FileDialog") as file_dialog:
                    dialog = file_dialog.return_value
                    dialog.ShowModal.return_value = self.wx.ID_OK
                    dialog.GetFilename.return_value = "sample with spaces.mzML"
                    dialog.GetDirectory.return_value = "data directory"

                    presenter.on_open()

                self.assertIs(file_dialog.call_args.args[0], presenter.view)
                presenter.view.SetStatusText.assert_called_once_with("Opening", number=5)
                presenter.on_open_file.assert_called_once_with("sample with spaces.mzML", "data directory")
                dialog.Destroy.assert_called_once_with()

    def test_real_batch_continues_after_unreadable_middle_file(self):
        from unidec.engine import UniDec

        with TemporaryDirectory() as directory:
            root = Path(directory)
            presenter = self.unidec_presenter.__new__(self.unidec_presenter)
            presenter.eng = UniDec(ignore_args=True, silent=True)
            presenter.eng.config.recentfile = str(root / "recent.txt")
            presenter.view = Mock(system="Linux")  # Plot synchronously.
            require_native(Path(presenter.eng.config.UniDecPath).is_file(), "Requires native UniDec")
            first, bad, last = [root / name for name in ("first.txt", "unreadable.txt", "last.txt")]
            np.savetxt(first, synthetic_triangle(980))
            bad.write_text("not a spectrum\n", encoding="utf-8")
            np.savetxt(last, synthetic_triangle(1000))
            configure_synthetic_triangle(presenter.eng)
            presenter.eng.config.minmz, presenter.eng.config.maxmz = 476, 525

            with redirect_stdout(StringIO()) as output:
                presenter.on_batch(batchfiles=[str(first), str(bad), str(last)])

            self.assertEqual(presenter.eng.config.batchflag, 0)
            self.assertIn(f"Failed: {bad}", output.getvalue())
            self.assertIn("2 succeeded, 1 failed", output.getvalue())
            for path, mass in ((first, 980), (last, 1000)):
                peakfile = root / (path.stem + "_unidecfiles") / "peakparam.dat"
                self.assertTrue(peakfile.is_file(), f"Missing batch export for {path.name}")
                exported = np.loadtxt(peakfile, skiprows=1, ndmin=2)
                np.testing.assert_allclose(exported[:, [0, 2, 4, 5]], [[mass, 2, 1, 6]], rtol=0, atol=0.002)
            self.assertFalse((root / "unreadable_unidecfiles" / "peakparam.dat").exists())

    def test_mass_tools_ok_cancel_and_automatic_export_mixed_oligomers(self):
        from unidec.engine import UniDec
        from unidec.MetaUniDec import UniDecApp as MetaPresenter
        from unidec.metaunidec.mudeng import MetaUniDec
        from unidec.modules import masstools

        dialog_class = masstools.MassSelection
        for presenter_type, engine_type in ((self.unidec_presenter, UniDec), (MetaPresenter, MetaUniDec)):
            for response in (self.wx.ID_OK, self.wx.ID_CANCEL, None):
                with self.subTest(presenter=presenter_type.__module__, response=response), TemporaryDirectory() as tmp:
                    presenter = presenter_type.__new__(presenter_type)
                    presenter.eng = engine_type(ignore_args=True) if engine_type is UniDec else engine_type()
                    presenter.view = Mock()
                    config = presenter.eng.config
                    config.confname = str(Path(tmp, "conf.dat"))
                    config.hdf_file = str(Path(tmp, "project.hdf5"))
                    config.ofile = str(Path(tmp, "oligomers.dat"))
                    config.matchfile = str(Path(tmp, "matches.csv"))
                    if response == self.wx.ID_CANCEL:
                        Path(config.matchfile).write_text("previous match\n", encoding="utf-8")
                    # 610 Da would be possible if either oligomer could fall below its minimum.
                    presenter.eng.pks.add_peaks([[610.25, 1], [810.25, 2], [1110.25, 3]])
                    original_labels = [peak.label for peak in presenter.eng.pks.peaks]

                    # Exercise the real matching and save handlers with dialog controls in memory.
                    dialog = Mock(config=config, pks=presenter.eng.pks, _original_matches=None)
                    dialog.oligomerlistbox.get_list.return_value = [[10, 100, 1, 3, "A"], [0, 200, 3, 4, "B"]]
                    dialog.masslistbox.get_list.return_value = []
                    dialog.ctlmatcherror.GetValue.return_value = "1"
                    dialog.read_tolerance.side_effect = lambda: dialog_class.read_tolerance(dialog)
                    dialog.on_match.side_effect = lambda **kwargs: dialog_class.on_match(dialog, **kwargs)
                    dialog.on_match_all.side_effect = lambda event: dialog_class.on_match_all(dialog, event)
                    dialog.on_close.side_effect = lambda event: dialog_class.on_close(dialog, event)
                    dialog.matchlistbox.populate.side_effect = lambda *cols: setattr(
                        dialog.matchlistbox.get_list, "return_value", np.transpose(cols))

                    def show_modal():
                        dialog.on_match_all(None)
                        if response == self.wx.ID_OK:
                            dialog.on_close(None)
                        else:
                            dialog_class.on_close_cancel(dialog, None)
                        dialog.EndModal.assert_called_once_with(response)
                        return response

                    dialog.ShowModal.side_effect = show_modal
                    with patch.object(masstools, "MassSelection", return_value=dialog):
                        presenter.on_mass_tools(show=response is not None)

                    matches = Path(config.matchfile)
                    if response == self.wx.ID_CANCEL:
                        self.assertEqual(matches.read_text(encoding="utf-8"), "previous match\n")
                        self.assertEqual(config.matchlist, [])
                        self.assertEqual([peak.label for peak in presenter.eng.pks.peaks], original_labels)
                    else:
                        self.assertTrue(matches.is_file())
                        rows = np.loadtxt(matches, dtype=str, delimiter=",", ndmin=2)
                        np.testing.assert_allclose(rows[:, :3].astype(float),
                                                   [[610.25, 710, -99.75], [810.25, 810, 0.25], [1110.25, 1110, 0.25]],
                                                   atol=1e-6, rtol=0)
                        np.testing.assert_array_equal(np.char.strip(rows[:, 3]), ["", "2[A] 3[B]", "3[A] 4[B]"])

    def test_cd_state_restores_native_results_without_reopening_edited_source(self):
        presenter_type, engine_type = self.cd_workflows[0]
        with TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "cd_sample.npz"
            state = root / "cd_sample_saved.zip"
            np.savez(source, data=synthetic_cd_events())
            presenter = presenter_type.__new__(presenter_type)
            presenter.eng = engine_type()
            presenter.view = Mock(system="Linux")
            presenter.eng.config.recentfile = str(root / "recent.txt")
            require_native(Path(presenter.eng.config.UniDecPath).is_file(), "Requires native UniDec")
            presenter.view.export_gui_to_config.side_effect = lambda: configure_synthetic_cd_events(presenter.eng)
            presenter.on_open_file(source.name, directory)
            presenter.on_unidec_button()
            presenter.on_pick_peaks()
            presenter.on_export_params()
            output = Path(presenter.eng.config.output_file("peakparam.dat"))
            peaks = np.loadtxt(output, skiprows=1, ndmin=2)
            np.testing.assert_allclose(peaks[:, [0, 2, 4, 5]], [[1000, 2, 9, 54]], atol=1e-5, rtol=0)
            presenter.on_save_state(filenew=str(state))
            presenter.eng.importer.close()

            np.savez(source, data=synthetic_cd_events(mass=980))
            presenter.eng = engine_type()
            presenter.eng.config.recentfile = str(root / "recent.txt")
            presenter.view.export_gui_to_config.side_effect = None
            presenter.on_load_state(filenew=str(state))

            self.assertEqual(len(presenter.eng.darray), 30)
            self.assertEqual(presenter.eng.pks.masses.tolist(), [1000])
            self.assertEqual(presenter.eng.config.original_file, source.name)
            presenter.eng.autointegrate()
            self.assertAlmostEqual(presenter.eng.pks.peaks[0].integral, 54, delta=1e-5)
            self.assertAlmostEqual(presenter.eng.data.massdat[:, 1].sum(), 30, delta=1e-5)
            with np.load(source, allow_pickle=False) as edited:
                np.testing.assert_array_equal(edited["data"], synthetic_cd_events(mass=980))
            presenter.eng.importer.close()

    def test_real_cd_batch_continues_after_unreadable_middle_file(self):
        presenter_type, engine_type = self.cd_workflows[0]
        with TemporaryDirectory() as directory:
            root = Path(directory)
            presenter = presenter_type.__new__(presenter_type)
            presenter.eng = engine_type()
            presenter.eng.config.recentfile = str(root / "recent.txt")
            presenter.view = Mock(system="Linux")
            presenter.view.export_gui_to_config.side_effect = lambda: configure_synthetic_cd_events(presenter.eng)
            require_native(Path(presenter.eng.config.UniDecPath).is_file(), "Requires native UniDec")
            first, bad, last = [root / name for name in ("first.npz", "unreadable.npz", "last.npz")]
            np.savez(first, data=synthetic_cd_events(mass=980))
            bad.write_bytes(b"PK\x03\x04")  # Interrupted write left only a ZIP header.
            np.savez(last, data=synthetic_cd_events())

            with redirect_stdout(StringIO()) as output:
                presenter.on_batch(batchfiles=[str(first), str(bad), str(last)])

            self.assertEqual(presenter.eng.config.batchflag, 0)
            self.assertIn(f"Failed: {bad}", output.getvalue())
            for path, mass in ((first, 980), (last, 1000)):
                exported = np.loadtxt(root / (path.stem + "_unidecfiles") / "peakparam.dat", skiprows=1, ndmin=2)
                np.testing.assert_allclose(exported[:, [0, 2, 4, 5]], [[mass, 2, 9, 54]], rtol=0, atol=1e-5)
            self.assertFalse((root / "unreadable_unidecfiles" / "peakparam.dat").exists())
            presenter.eng.importer.close()

    def test_real_cd_batch_rejects_empty_histogram_between_good_files(self):
        presenter_type, engine_type = self.cd_workflows[0]
        with TemporaryDirectory() as directory:
            root = Path(directory)
            presenter = presenter_type.__new__(presenter_type)
            presenter.eng = engine_type()
            self.addCleanup(lambda: presenter.eng.importer.close())
            presenter.eng.config.recentfile = str(root / "recent.txt")
            presenter.view = Mock(system="Linux")
            presenter.view.export_gui_to_config.side_effect = lambda: configure_synthetic_cd_events(presenter.eng)
            require_native(Path(presenter.eng.config.UniDecPath).is_file(), "Requires native UniDec")
            first, bad, last = [root / name for name in ("first.npz", "outside.npz", "last.npz")]
            np.savez(first, data=synthetic_cd_events(mass=980))
            outside = synthetic_cd_events()
            outside[:, 0] = 2000
            np.savez(bad, data=outside)
            np.savez(last, data=synthetic_cd_events())

            with (
                patch.object(presenter.eng, "process_data", wraps=presenter.eng.process_data) as process,
                patch.object(presenter.eng, "run_deconvolution", wraps=presenter.eng.run_deconvolution) as deconvolve,
                redirect_stdout(StringIO()) as output,
            ):
                presenter.on_batch(batchfiles=[str(first), str(bad), str(last)])

            self.assertIn(f"Failed: {bad}: data preparation returned code 1", output.getvalue())
            self.assertIn("Batch results: 2 succeeded, 1 failed", output.getvalue())
            self.assertEqual(presenter.eng.config.batchflag, 0)
            self.assertGreaterEqual(process.call_count, 3)
            self.assertEqual(deconvolve.call_count, 2)
            for path, mass in ((first, 980), (last, 1000)):
                exported = np.loadtxt(root / (path.stem + "_unidecfiles") / "peakparam.dat", skiprows=1, ndmin=2)
                np.testing.assert_allclose(exported[:, [0, 2, 4, 5]], [[mass, 2, 9, 54]], rtol=0, atol=1e-5)
            self.assertFalse((root / "outside_unidecfiles" / "peakparam.dat").exists())

    def test_collection_actions_reopen_the_surviving_spectra_and_their_values(self):
        from unidec.MetaUniDec import UniDecApp as MetaPresenter
        from unidec.metaunidec.mudeng import MetaUniDec
        from unidec.modules.ChromEng import ChromEngine
        from unidec.UniChrom import ChromApp

        labels = ["first", "middle", "last"]
        spectra = [np.array([[100, n], [101, 2 * n]], dtype=float) for n in (1, 2, 3)]
        for presenter_type, engine_type in ((MetaPresenter, MetaUniDec), (ChromApp, ChromEngine)):
            with self.subTest(presenter=presenter_type.__name__), TemporaryDirectory() as tmp:
                root = Path(tmp)
                project = str(root / "collection.hdf5")
                presenter = presenter_type.__new__(presenter_type)
                presenter.eng = engine_type()
                presenter.eng.config.recentfile = str(root / "recent.txt")
                presenter.view = Mock(window_controls=[])
                presenter.eng.config.datanorm = 0
                dataset = presenter.eng.data
                dataset.new_file(project)
                for time, (label, raw) in enumerate(zip(labels, spectra), start=1):
                    attrs = {"timestart": time - 0.5, "timeend": time + 0.5, "retention_time": time}
                    dataset.add_data(raw, name=label, attrs=attrs, export=False)
                dataset.export_hdf5()
                presenter.eng.config.write_hdf5(project)

                if engine_type is ChromEngine:
                    write_synthetic_mzml(root / "collection.mzML", spectra)
                    open_project = presenter.open_hdf5_file
                else:
                    open_project = presenter.open_file
                open_project(project)
                loaded = presenter.eng.data
                self.assertEqual([s.name for s in loaded.spectra], labels)
                presenter.on_ignore([1])
                self.assertEqual([s.name for s in loaded.get_spectra()], ["first", "last"])
                presenter.on_isolate([2])
                self.assertEqual([s.name for s in loaded.get_spectra()], ["last"])
                np.testing.assert_allclose(loaded.data2, spectra[2], atol=1e-6, rtol=0)
                presenter.on_delete_spectrum([1])
                presenter.make_top(0)
                np.testing.assert_allclose(loaded.data2, spectra[0], atol=1e-6, rtol=0)

                if engine_type is ChromEngine:
                    presenter.eng.chromdat.close()
                open_project(project)
                self.assertEqual([s.name for s in presenter.eng.data.spectra], ["first", "last"])
                for saved, expected in zip(presenter.eng.data.spectra, (spectra[0], spectra[2])):
                    np.testing.assert_allclose(saved.rawdata, expected, atol=1e-6, rtol=0)
                if engine_type is ChromEngine:
                    np.testing.assert_allclose(presenter.eng.ticdat, [[1, 3], [2, 6], [3, 9]], atol=1e-6, rtol=0)
                    presenter.eng.chromdat.close()
                    from unidec.GUniDec import mainwindow

                    def create_view(_app, _title, config):
                        config.recentfile = str(root / "opened_spectra.txt")
                        config.defaultconfig = str(root / "disabled_default.dat")
                        Path(config.recentfile).touch()
                        return Mock(system="Linux")

                    with patch.object(self.wx, "App"), patch("sys.argv", ["unichrom"]), \
                            patch.object(mainwindow, "Mainwindow", side_effect=create_view):
                        opened = presenter.on_open_ud(1)
                    self.assertEqual(opened.eng.config.original_file, "collection_spectrum_2.txt")
                    exported = Path(presenter.eng.config.udir, opened.eng.config.original_file)
                    np.testing.assert_allclose(np.loadtxt(exported), spectra[2], atol=1e-6, rtol=0)
                    np.testing.assert_allclose(opened.eng.data.rawdata, spectra[2], atol=1e-6, rtol=0)

    def test_open_cancel_skips_file_dispatch(self):
        for presenter_type in self.open_presenters:
            with self.subTest(presenter=presenter_type.__name__):
                presenter = presenter_type.__new__(presenter_type)
                presenter.view = Mock()
                presenter.on_open_file = Mock()
                with patch.object(self.wx, "FileDialog") as file_dialog:
                    dialog = file_dialog.return_value
                    dialog.ShowModal.return_value = self.wx.ID_CANCEL

                    presenter.on_open()

                dialog.GetFilename.assert_not_called()
                presenter.view.SetStatusText.assert_not_called()
                presenter.on_open_file.assert_not_called()
                dialog.Destroy.assert_called_once_with()

    def test_cd_open_carries_gui_settings_and_reopen_restores_saved_config(self):
        for presenter_type, engine_type in self.cd_workflows:
            with self.subTest(presenter=presenter_type.__name__), TemporaryDirectory() as tmp:
                path = Path(tmp) / "sample.npz"
                np.savez_compressed(path, data=np.array([
                    [5000.0, 1000.0, 1.0, 10.0, 2.0],
                    [5001.0, 1100.0, 2.0, 11.0, 2.0],
                    [5002.0, 1200.0, 3.0, 12.0, 2.0],
                ]))
                presenter = presenter_type.__new__(presenter_type)
                presenter.eng = engine_type()
                presenter.view = Mock()
                presenter.write_to_recent = Mock()
                presenter.on_dataprep_button = Mock()
                config = presenter.eng.config

                def export_controls():
                    config.CDslope = presenter.view.slope
                    config.minmz, config.maxmz = 100.0, 200.0

                presenter.view.export_gui_to_config.side_effect = export_controls
                presenter.view.slope = 12.5
                presenter.on_open_file(path.name, tmp)
                self.assertEqual(config.CDslope, 12.5)
                self.assertEqual((config.minmz, config.maxmz), (5000.0, 5002.0))

                conf_path = Path(config.confname)
                saved_config = conf_path.read_bytes()
                presenter.view.slope = 25.0
                presenter.view.import_config_to_gui.reset_mock()
                presenter.on_open_file(path.name, tmp)
                self.assertEqual(config.CDslope, 12.5)
                self.assertEqual(conf_path.read_bytes(), saved_config)
                presenter.view.import_config_to_gui.assert_called_once_with()

    def test_open_routes_zip_users_to_load_state(self):
        for presenter_type in self.open_presenters:
            with self.subTest(presenter=presenter_type.__name__):
                presenter = presenter_type.__new__(presenter_type)
                presenter.view = Mock()
                presenter.on_open_file = Mock()
                with patch.object(self.wx, "FileDialog") as file_dialog, patch("builtins.print") as output:
                    dialog = file_dialog.return_value
                    dialog.ShowModal.return_value = self.wx.ID_OK
                    dialog.GetFilename.return_value = "saved state.zip"

                    presenter.on_open()

                presenter.on_open_file.assert_not_called()
                output.assert_any_call("Can't open zip, try Load State.")

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_unichrom_open_carries_gui_settings_and_reopen_restores_project(self, create_importer):
        from unidec.UniChrom import ChromApp
        from unidec.modules.ChromEng import ChromEngine
        from unidec.modules.unidecstructure import UniDecConfig

        importer = create_importer.return_value
        importer.get_tic.return_value = [[0.0, 10.0], [1.0, 20.0]]
        importer.get_bpc.return_value = [[0.0, 4.0], [1.0, 7.0]]
        importer.scans = [1, 2]

        presenter = ChromApp.__new__(ChromApp)
        presenter.eng = ChromEngine()
        presenter.view = Mock()
        presenter.view.window_controls = [Mock()]
        presenter.makeplotc = Mock()
        presenter.update_hdf5 = Mock()
        presenter.write_to_recent = Mock()
        config = presenter.eng.config
        chromatogram_control = presenter.view.window_controls[0]

        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "sample.mzML"
            source.touch()
            project = source.with_suffix(".hdf5")
            presenter.view.controls.export_gui_to_config.side_effect = lambda: setattr(config, "chromsig", 2.5)
            chromatogram_control.save.side_effect = lambda config: setattr(config, "chromatogram_type", 1)

            presenter.open_file(str(source))

            self.assertEqual((config.chromsig, config.chromatogram_type), (2.5, 1))
            saved = UniDecConfig()
            saved.read_hdf5(str(project), project=True)
            self.assertEqual((saved.chromsig, saved.chromatogram_type), (2.5, 1))

            presenter.view.controls.export_gui_to_config.side_effect = lambda: setattr(config, "chromsig", 5.0)
            chromatogram_control.save.side_effect = lambda config: setattr(config, "chromatogram_type", 0)

            presenter.open_file(str(source))

            self.assertEqual((config.chromsig, config.chromatogram_type), (2.5, 1))
            chromatogram_control.load.assert_called_with(config)
            presenter.update_hdf5.assert_called_once_with()

    def test_paste_imports_numeric_rows_and_preserves_raw_basename(self):
        self.check_paste_import(
            "sample.RAW\nm/z intensity\n100.5\t25\ninvalid 3\n200 2.5e1\n300 24 extra\n",
            "sample.txt",
            from_package_dir=True,
        )

    def test_paste_saves_timestamped_file_in_existing_output_directory(self):
        self.check_paste_import(
            "100.5 25\n200 25",
            "PastedSpectrum_2026_Dec_13_10_20_30.txt",
            from_package_dir=False,
            existing_directory=True,
        )

    def check_paste_import(self, clipboard_text, filename, *, from_package_dir, existing_directory=False):
        for presenter_type in self.paste_presenters:
            with self.subTest(presenter=presenter_type.__name__), TemporaryDirectory() as tmp:
                root = Path(tmp)
                package_dir = root / "unidec"
                cwd = package_dir if from_package_dir else root / "data" / "runs"
                directory = root / "UniDecPastedSpectra"
                if existing_directory:
                    directory.mkdir()
                presenter = presenter_type.__new__(presenter_type)
                presenter.eng = SimpleNamespace(config=SimpleNamespace(UniDecDir=str(package_dir)))
                presenter.on_open_file = Mock()
                with patch.object(self.wx, "TheClipboard") as clipboard, \
                        patch.object(self.wx, "TextDataObject") as text_object, \
                        patch.object(self.wx, "MessageBox") as message, \
                        patch("os.getcwd", return_value=str(cwd)), \
                        patch("time.strftime", return_value="2026_Dec_13_10_20_30"):
                    text_object.return_value.GetText.return_value = clipboard_text

                    presenter.on_paste_spectrum()

                clipboard.Open.assert_called_once_with()
                clipboard.GetData.assert_called_once_with(text_object.return_value)
                clipboard.Close.assert_called_once_with()
                message.assert_not_called()
                presenter.on_open_file.assert_called_once_with(filename, str(directory), refresh=True)
                np.testing.assert_array_equal(
                    np.loadtxt(directory / filename), [[100.5, 25], [200, 25]]
                )

    def test_paste_with_no_numeric_rows_skips_writing_and_opening(self):
        for presenter_type in self.paste_presenters:
            with self.subTest(presenter=presenter_type.__name__):
                presenter = presenter_type.__new__(presenter_type)
                presenter.on_open_file = Mock()
                with patch.object(self.wx, "TheClipboard") as clipboard, \
                        patch.object(self.wx, "TextDataObject") as text_object, \
                        patch.object(self.wx, "MessageBox") as message, \
                        patch("numpy.savetxt") as save:
                    text_object.return_value.GetText.return_value = "m/z intensity\n100 missing\n"

                    presenter.on_paste_spectrum()

                clipboard.Close.assert_called_once_with()
                save.assert_not_called()
                presenter.on_open_file.assert_not_called()
                message.assert_not_called()

    def test_paste_reports_clipboard_error(self):
        for presenter_type in self.paste_presenters:
            with self.subTest(presenter=presenter_type.__name__):
                presenter = presenter_type.__new__(presenter_type)
                presenter.on_open_file = Mock()
                with patch.object(self.wx, "TheClipboard") as clipboard, \
                        patch.object(self.wx, "MessageBox") as message:
                    clipboard.Open.side_effect = RuntimeError("clipboard unavailable")

                    presenter.on_paste_spectrum()

                presenter.on_open_file.assert_not_called()
                message.assert_called_once_with("Unable to open the clipboard", "Error")

    def test_base_and_cd_reports_use_the_view_plot_list(self):
        for presenter_type in self.report_presenters:
            with self.subTest(presenter=presenter_type.__name__):
                presenter = presenter_type.__new__(presenter_type)
                presenter.view = SimpleNamespace(plots=[object(), object()])
                presenter.eng = Mock()

                presenter.on_gen_html_report()

                presenter.eng.gen_html_report.assert_called_once_with(plots=presenter.view.plots)
