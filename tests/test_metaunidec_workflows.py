import atexit
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import h5py
import numpy as np
import wx

from unidec.MetaUniDec import UniDecApp
from unidec.metaunidec.mudeng import MetaUniDec, metaunidec_call
from unidec.modules.unidec_presbase import UniDecPres
from unidec.modules.unidecstructure import UniDecConfig

from tests._test_support import copy_workflow_spectra, has_gui_display


UNIDEC_ROOT = Path(__file__).resolve().parents[1]


class TestMetaUniDecConfigPersistence(unittest.TestCase):
    def test_output_settings_migrate_and_round_trip(self):
        config = MetaUniDec().config
        self.assertEqual((config.rawflag, config.meta_fast), (0, 1))
        config.initialize()
        self.assertEqual((config.rawflag, config.meta_fast), (0, 0))
        with tempfile.TemporaryDirectory() as directory:
            text = Path(directory, "conf.dat")
            project = Path(directory, "meta.hdf5")
            for rawflag, fast in ((0, None), (1, None), (2, None), (3, None), (3, 0), (0, 1)):
                with self.subTest(rawflag=rawflag, meta_fast=fast):
                    expected = (rawflag % 2, rawflag // 2 if fast is None else fast)
                    text.write_text(f"rawflag {rawflag}\n" + (f"meta_fast {fast}\n" if fast is not None else ""),
                                    encoding="utf-8")
                    with h5py.File(project, "w") as hdf:
                        attrs = hdf.create_group("config").attrs
                        attrs.update(metamode=-1, rawflag=rawflag)
                        if fast is not None:
                            attrs["meta_fast"] = fast

                    config.config_import(str(text))
                    self.assertEqual((config.rawflag, config.meta_fast), expected)
                    config.config_export(text)
                    saved = dict(line.split(maxsplit=1) for line in text.read_text().splitlines()
                                 if line.startswith(("rawflag ", "meta_fast ")))
                    self.assertEqual(saved, dict(rawflag=str(expected[0]), meta_fast=str(expected[1])))
                    config.read_hdf5(project)
                    self.assertEqual((config.rawflag, config.meta_fast), expected)
                    config.write_hdf5(project)
                    with h5py.File(project, "r") as hdf:
                        attrs = hdf["config"].attrs
                        self.assertEqual((attrs["rawflag"], attrs["meta_fast"]), expected)
                        self.assertIsInstance(attrs["meta_fast"], np.integer)

            # Other workflows keep rawflag as saved and preserve the inactive meta_fast.
            conventional = UniDecConfig()
            conventional.config_import(str(text))
            self.assertEqual((conventional.rawflag, conventional.meta_fast), (0, 1))
            conventional.write_hdf5(project)
            with h5py.File(project, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["meta_fast"], 1)

    def test_fast_run_removes_grids_and_regeneration_preserves_settings(self):
        engine = MetaUniDec()
        config = engine.config
        if not Path(config.UniDecPath).is_file():
            self.skipTest("Native UniDec executable is unavailable")
        with tempfile.TemporaryDirectory() as directory:
            project = str(Path(directory, "meta.hdf5"))
            engine.setup_filenames(project)
            config.startz, config.endz = 2, 4
            config.masslb, config.massub, config.massbins = 400, 1200, 1
            config.minmz, config.maxmz, config.mzbins = 200, 400, 1
            config.mzsig, config.numit = 2, 5
            config.nativezlb, config.nativezub = -100, 100
            config.rawflag = 1
            mz = np.arange(200., 401.)
            engine.data.add_data(np.column_stack((mz, np.exp(-((mz - 301) / 2)**2))), export=False)
            engine.data.export_hdf5(project)

            grid_keys = {"mz_grid", "mass_grid", "charge_data"}
            for fast in (0, 1):
                config.meta_fast = fast
                config.write_hdf5(project)
                self.assertEqual(metaunidec_call(config), 0)
                with h5py.File(project, "r") as hdf:
                    scan = hdf["ms_dataset/0"]
                    self.assertGreater(scan["mass_data"].size, 0)
                    self.assertEqual(grid_keys.intersection(scan), set() if fast else grid_keys)

            self.assertEqual(engine.ensure_full_outputs(), 0)
            self.assertEqual((config.rawflag, config.meta_fast), (1, 1))
            with h5py.File(project, "r") as hdf:
                self.assertTrue(grid_keys.issubset(hdf["ms_dataset/0"]))
                attrs = hdf["config"].attrs
                self.assertEqual((attrs["rawflag"], attrs["meta_fast"]), (1, 1))

    def test_projects_get_distinct_standard_sidecars(self):
        with tempfile.TemporaryDirectory(prefix="metaunidec-sidecars-") as directory:
            first = Path(directory, "first.hdf5")
            second = Path(directory, "second.hdf5")
            first.touch()
            second.touch()

            engine = MetaUniDec()
            engine.setup_filenames(str(first))
            self.assertEqual(Path(engine.config.udir), Path(directory, "first_unidecfiles"))
            self.assertEqual(Path(engine.config.confname), Path(engine.config.udir, "conf.dat"))

            engine.setup_filenames(str(second))
            self.assertEqual(Path(engine.config.udir), Path(directory, "second_unidecfiles"))
            self.assertNotEqual(Path(directory, "first_unidecfiles"), Path(engine.config.udir))

    def test_legacy_project_outputs_are_discovered_without_redirecting_writes(self):
        with tempfile.TemporaryDirectory(prefix="metaunidec-legacy-outputs-") as directory:
            root = Path(directory)
            project = root / "sample.hdf5"
            project.touch()
            legacy_directory = root / "UniDec_Figures_and_Files"
            legacy_directory.mkdir()
            legacy_output = legacy_directory / "sample_peaks.txt"
            legacy_output.write_text("legacy", encoding="utf-8")

            engine = MetaUniDec()
            engine.setup_filenames(str(project))

            self.assertEqual(Path(engine.find_output_file("peaks.txt")), legacy_output)
            self.assertEqual(Path(engine.config.output_file("peaks.txt")),
                             root / "sample_unidecfiles" / "peaks.txt")

            current_output = Path(engine.config.output_file("peaks.txt"))
            current_output.write_text("current", encoding="utf-8")
            self.assertEqual(Path(engine.find_output_file("peaks.txt")), current_output)
            self.assertIsNone(engine.find_output_file("missing.txt"))

    def test_implicit_config_writes_require_an_active_dataset(self):
        presenter = UniDecPres.__new__(UniDecPres)
        presenter.view = Mock()
        presenter.eng = SimpleNamespace(
            config=SimpleNamespace(filetype=1, write_hdf5=Mock()),
            data=SimpleNamespace(filename=None),
            update_history=Mock(),
        )

        presenter.import_config()
        presenter.export_config()
        presenter.eng.config.write_hdf5.assert_not_called()

        presenter.export_config("chosen.hdf5")
        presenter.eng.config.write_hdf5.assert_called_once_with("chosen.hdf5")

        presenter.eng.data.filename = "active.hdf5"
        presenter.import_config()
        presenter.export_config()
        self.assertEqual(presenter.eng.config.write_hdf5.call_count, 3)


@unittest.skipUnless(has_gui_display(), "wxPython requires a graphical display")
class TestMetaUniDecWorkflows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tempdir = tempfile.TemporaryDirectory(prefix="metaunidec-workflow-")
        with patch.object(UniDecPres, "on_load_default", lambda self, *args, **kwargs: None):
            cls.app = UniDecApp(ignore_args=True)

        cls.spectra = [str(path) for path in copy_workflow_spectra(cls.tempdir.name)]

    @classmethod
    def tearDownClass(cls):
        atexit.unregister(cls.app.repack_hdf5)
        cls.app.view.Destroy()
        cls.app.wx_app.Yield()
        cls.app.wx_app.Destroy()
        cls.tempdir.cleanup()

    def test_create_process_deconvolve_and_pick(self):
        hdf5_path = Path(self.tempdir.name, "workflow.hdf5")
        self.app.new_file(str(hdf5_path))
        self.app.add_files(self.spectra)

        config = self.app.eng.config
        config.startz = 5
        config.endz = 50
        config.masslb = 10000
        config.massub = 250000
        config.mzbins = 1
        self.app.import_config()

        self.app.on_dataprep_button(0)
        self.app.on_unidec_button(0)
        self.app.on_pick_peaks(0)
        self.app.on_replot(0)

        self.assertTrue(hdf5_path.is_file())
        self.assertEqual(len(self.app.eng.data.spectra), 2)
        self.assertGreater(len(self.app.eng.data.massdat), 0)
        self.assertGreater(len(self.app.eng.pks.peaks), 0)
        self.assertTrue(np.isfinite(self.app.eng.data.massdat).all())
        self.app.on_ignore([0])
        self.app.on_isolate([1])
        self.app.on_repopulate()
        self.assertEqual(len(self.app.eng.data.spectra), 2)

    def test_new_project_carries_gui_settings_and_reopen_restores_saved_values(self):
        first = Path(self.tempdir.name, "first-settings.hdf5")
        second = Path(self.tempdir.name, "second-settings.hdf5")
        mass_lower_bound = self.app.view.controls.ctlmasslb
        config = self.app.eng.config

        with patch.object(self.app, "write_to_recent"):
            mass_lower_bound.SetValue("12000")
            self.app.new_file(str(first))
            self.assertEqual(config.masslb, 12000)

            mass_lower_bound.SetValue("24000")
            self.app.new_file(str(second))
            self.assertEqual(config.masslb, 24000)
            with h5py.File(first, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["masslb"], 12000)
            with h5py.File(second, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["masslb"], 24000)

            mass_lower_bound.SetValue("36000")
            self.app.open_file(str(first))
            self.assertEqual(config.masslb, 12000)
            self.assertEqual(float(mass_lower_bound.GetValue()), 12000)

    def test_output_controls_are_independent(self):
        controls = self.app.view.controls
        config = self.app.eng.config
        rawflag, meta_fast = config.rawflag, config.meta_fast
        try:
            config.rawflag, config.meta_fast = 1, 0
            controls.import_config_to_gui()
            self.assertEqual(controls.ctlrawflag.GetSelection(), 1)
            self.assertEqual(controls.ctlmetafast.GetSelection(), 0)

            controls.ctlmetafast.SetSelection(1)
            controls.export_gui_to_config()
            self.assertEqual((config.rawflag, config.meta_fast), (1, 1))
            controls.ctlrawflag.SetSelection(0)
            controls.export_gui_to_config()
            self.assertEqual((config.rawflag, config.meta_fast), (0, 1))
        finally:
            config.rawflag, config.meta_fast = rawflag, meta_fast
            controls.import_config_to_gui()

    def test_suppression_controls_round_trip_to_hdf5(self):
        controls = self.app.view.controls
        config = self.app.eng.config
        config.suppression_topn = 3
        config.suppression_topx = 0.2
        config.suppression_satellite = 1
        config.suppression_harmonic = 0
        config.suppression_startit = 6
        controls.import_config_to_gui()
        self.assertEqual(controls.ctlsuppressiontopn.GetValue(), "3")
        self.assertEqual(controls.ctlsuppressiontopx.GetValue(), "0.2")
        self.assertEqual(controls.ctlsuppressionsatellite.GetValue(), "1")
        self.assertFalse(controls.ctlsuppressionharmonic.GetValue())
        self.assertEqual(controls.ctlsuppressionstartit.GetValue(), "6")

        controls.ctlsuppressiontopn.SetValue("4")
        controls.ctlsuppressiontopx.SetValue("0.15")
        controls.ctlsuppressionsatellite.SetValue("2")
        controls.ctlsuppressionharmonic.SetValue(True)
        controls.ctlsuppressionstartit.SetValue("7")
        controls.export_gui_to_config()

        self.assertEqual(config.suppression_topn, 4)
        self.assertEqual(config.suppression_topx, 0.15)
        self.assertEqual(config.suppression_satellite, 2)
        self.assertEqual(config.suppression_harmonic, 1)
        self.assertEqual(config.suppression_startit, 7)

        hdf5_path = Path(self.tempdir.name, "suppression-config.hdf5")
        config.write_hdf5(str(hdf5_path))
        with h5py.File(hdf5_path, "r") as hdf:
            attrs = hdf["config"].attrs
            self.assertEqual(attrs["suppression_topn"], 4)
            self.assertEqual(attrs["suppression_topx"], 0.15)
            self.assertEqual(attrs["suppression_satellite"], 2)
            self.assertEqual(attrs["suppression_harmonic"], 1)
            self.assertEqual(attrs["suppression_startit"], 7)

        config.suppression_topn = 0
        config.suppression_topx = 0
        config.suppression_satellite = 0
        config.suppression_harmonic = 0
        config.suppression_startit = 3
        controls.import_config_to_gui()

    def test_c_hdf5_loader_reads_suppression_settings(self):
        source = Path(UNIDEC_ROOT, "unidec", "src", "h5io.c").read_text(encoding="utf-8")
        for setting in (
            "suppression_topn",
            "suppression_topx",
            "suppression_percent",
            "suppression_startit",
            "suppression_harmonic",
            "suppression_satellite",
        ):
            self.assertIn(f'config.{setting} =', source)
            self.assertIn(f'"{setting}"', source)
