"""Regression tests for presenter handlers without constructing wx windows."""

import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("wx"), "wxPython is not installed")
class TestPresenterRegressions(unittest.TestCase):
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
        cls.paste_presenters = (UniDecApp, IsoDecPres)
        cls.open_presenters = (*cls.paste_presenters, UniDecCDApp)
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

    def test_unidec_report_preserves_its_grouped_plot_layout(self):
        presenter = self.unidec_presenter.__new__(self.unidec_presenter)
        view = SimpleNamespace(plot1=object(), plot2=object(), plot3=object(),
                               plot4=object(), plot5=object(), plot6=object())
        presenter.view = view
        presenter.eng = Mock()

        presenter.on_gen_html_report()

        presenter.eng.gen_html_report.assert_called_once_with(
            plots=[[view.plot4, view.plot2], [view.plot3, view.plot6], [view.plot5, view.plot1]]
        )
