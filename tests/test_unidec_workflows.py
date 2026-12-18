import os
import platform
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import wx

from unidec.GUniDec import UniDecApp
from unidec.UniDecIM import UniDecIMApp
from unidec.modules.unidec_presbase import UniDecPres
from UniDecImporter.ImporterFactory import VendorReaderUnavailableError

from tests._test_support import copy_unidec_example, find_importer_test_data, has_gui_display, importer_fixture


WINDOWS_X64 = platform.system() == "Windows" and platform.machine().lower() in {
    "amd64", "x86_64", "x64"
}


@unittest.skipUnless(has_gui_display(), "wxPython requires a graphical display")
class TestUniDecWorkflows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tempdir = tempfile.TemporaryDirectory(prefix="unidec-workflow-")
        with patch.object(UniDecPres, "on_load_default", lambda self, *args, **kwargs: None):
            cls.app = UniDecApp(ignore_args=True)

    @classmethod
    def tearDownClass(cls):
        cls.app.view.Destroy()
        cls.app.wx_app.Yield()
        cls.app.wx_app.Destroy()
        cls.tempdir.cleanup()

    def setUp(self):
        self.app.on_reset(0)
        self.assertEqual(self.app.eng.config.imflag, 0)
        self.assertFalse(hasattr(self.app.view, "plot1im"))

    def test_engine_paths_exist(self):
        config = self.app.eng.config
        self.assertTrue(os.path.isfile(config.UniDecPath))
        self.assertTrue(os.path.isfile(config.cdcreaderpath))

    @unittest.skipUnless(WINDOWS_X64, "pythonnet vendor bridge is used on Windows x86-64")
    def test_pythonnet_provides_clr_bridge(self):
        import clr

        self.assertTrue(
            callable(getattr(clr, "AddReference", None)),
            "The imported 'clr' module is not pythonnet's CLR bridge. Uninstall the "
            "unrelated PyPI 'clr' package and install 'pythonnet'.",
        )

    def test_example_menu_excludes_imms_data(self):
        paths = [entry[1] for entry in self.app.view.menu.masterd2]
        self.assertFalse(any(os.path.basename(path) == "aqpz.dat" for path in paths))

    def test_suppression_cut_percent_is_not_exposed_in_gui(self):
        self.assertFalse(hasattr(self.app.view.controls, "ctlsuppressionpercent"))
        self.app.eng.config.suppression_percent = 0.25
        self.app.import_config()
        self.app.export_config()
        self.assertEqual(self.app.eng.config.suppression_percent, 0.25)

    def test_unidecnet_checkbox_round_trips_and_deconvolves(self):
        if not self.app.eng.config.net_available():
            self.skipTest("netflag 1 weights are not beside the UniDec binary")
        controls = self.app.view.controls
        config = self.app.eng.config
        config.netflag = 1
        self.app.import_config()
        self.assertTrue(controls.ctlnetflag.GetValue())
        controls.ctlnetflag.SetValue(False)
        self.app.export_config()
        self.assertEqual(config.netflag, 0)

        spectrum = copy_unidec_example(self.tempdir.name, "ADH.txt")
        self.app.on_open_file(spectrum.name, str(spectrum.parent), clean=True)
        settings = copy_unidec_example(self.tempdir.name, "ADH_unidecfiles", "ADH_conf.dat")
        config.config_import(str(settings))
        config.linflag = 0
        self.app.import_config()
        controls.ctlnetflag.SetValue(True)
        self.app.on_dataprep_button(0)
        self.app.on_unidec_button(0)
        self.app.on_pick_peaks(0)
        self.assertEqual(config.netflag, 1)
        self.assertGreater(len(self.app.eng.data.massdat), 0)
        self.assertTrue(np.isfinite(self.app.eng.data.massdat).all())
        dominant_peak = max(self.app.eng.pks.peaks, key=lambda peak: peak.height)
        self.assertAlmostEqual(dominant_peak.mass, 148000, delta=250)

    def test_ms_process_deconvolve_pick_and_restore_state(self):
        spectrum = copy_unidec_example(self.tempdir.name, "ADH.txt")
        self.app.on_open_file(spectrum.name, str(spectrum.parent), clean=True)

        config = self.app.eng.config
        settings = copy_unidec_example(self.tempdir.name, "ADH_unidecfiles", "ADH_conf.dat")
        config.config_import(str(settings))
        self.app.import_config()

        self.app.on_dataprep_button(0)
        self.app.on_unidec_button(0)
        self.app.on_pick_peaks(0)
        self.app.on_replot(0)

        self.assertGreater(len(self.app.eng.data.data2), 0)
        self.assertGreater(len(self.app.eng.data.massdat), 0)
        self.assertGreater(len(self.app.eng.pks.peaks), 0)
        self.assertTrue(np.isfinite(self.app.eng.data.massdat).all())

        dominant_peak = max(self.app.eng.pks.peaks, key=lambda peak: peak.height)
        self.assertAlmostEqual(dominant_peak.mass, 148000, delta=250)
        self.assertGreater(self.app.eng.config.error, 0.95)
        self.assertEqual(len(self.app.eng.pks.peaks), 3)

        expected_config = {
            "startz": config.startz,
            "endz": config.endz,
            "masslb": config.masslb,
            "massub": config.massub,
            "mzbins": config.mzbins,
        }
        expected_data2 = self.app.eng.data.data2.copy()
        expected_massdat = self.app.eng.data.massdat.copy()
        expected_peak_masses = np.array([peak.mass for peak in self.app.eng.pks.peaks])

        state_path = os.path.join(self.tempdir.name, "adh_state.zip")
        self.app.on_save_state(0, state_path)
        self.assertTrue(os.path.isfile(state_path))

        config.startz = 1
        config.endz = 2
        self.app.eng.data.data2 = np.array([])
        self.app.eng.data.massdat = np.array([])
        self.app.eng.pks.peaks = []
        self.app.on_load_state(0, state_path)

        for name, value in expected_config.items():
            self.assertEqual(getattr(self.app.eng.config, name), value)
        np.testing.assert_allclose(self.app.eng.data.data2, expected_data2, rtol=1e-6, atol=1e-6)
        np.testing.assert_allclose(self.app.eng.data.massdat, expected_massdat, rtol=1e-6, atol=1e-6)
        np.testing.assert_allclose(
            [peak.mass for peak in self.app.eng.pks.peaks], expected_peak_masses, rtol=0, atol=1e-6)

    def test_importer_file_types_open_in_gui(self):
        fixtures = (
            ("txt", ("SingleScan", "test_txt.txt")),
            ("dat", ("SingleScan", "test_dat.dat")),
            ("csv", ("SingleScan", "test_csv.csv")),
            ("npz", ("CDMS", "test_npz_cdms.npz")),
            ("dmt", ("CDMS", "test_dmt_cdms.dmt")),
            ("mzml", ("test_mzml.mzML",)),
            ("mzml-gz", ("test_mzmlgz.mzML.gz",)),
            ("mzxml", ("test_mzxml.mzXML",)),
        )
        paths = [(name, importer_fixture(self, *parts)) for name, parts in fixtures]

        for name, source in paths:
            with self.subTest(format=name):
                self.app.on_reset(0)
                self.app.eng.outfile = str(Path(self.tempdir.name, f"open-{name}"))
                try:
                    self.app.on_open_file(str(source), clean=True, silent=True)
                finally:
                    self.app.eng.outfile = None

                data = self.app.eng.data.rawdata
                self.assertEqual(data.ndim, 2)
                self.assertEqual(data.shape[1], 2)
                self.assertGreater(len(data), 0)
                self.assertTrue(np.isfinite(data).all())

    @unittest.skipUnless(WINDOWS_X64, "vendor readers require Windows x86-64")
    def test_thermo_raw_opens_in_gui_when_runtime_is_available(self):
        self._open_vendor_fixture("test_thermo.RAW")

    @unittest.skipUnless(WINDOWS_X64, "vendor readers require Windows x86-64")
    def test_waters_raw_opens_in_gui_when_runtime_is_available(self):
        self._open_vendor_fixture("test_waters.raw")

    @unittest.skipUnless(WINDOWS_X64, "vendor readers require Windows x86-64")
    def test_agilent_data_opens_in_gui_when_runtime_is_available(self):
        self._open_vendor_fixture("test_agilent.d")

    def _open_vendor_fixture(self, name):
        source = importer_fixture(self, name, required=False)
        self.app.on_reset(0)
        self.app.eng.outfile = str(Path(self.tempdir.name, f"open-{name}"))
        try:
            try:
                self.app.on_open_file(str(source), clean=True, silent=True)
            except VendorReaderUnavailableError as error:
                self.skipTest(str(error))
        finally:
            self.app.eng.outfile = None

        data = self.app.eng.data.rawdata
        self.assertEqual(data.ndim, 2)
        self.assertEqual(data.shape[1], 2)
        self.assertGreater(len(data), 0)
        self.assertTrue(np.isfinite(data).all())


@unittest.skipUnless(has_gui_display(), "wxPython requires a graphical display")
class TestUniDecIMWorkflows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tempdir = tempfile.TemporaryDirectory(prefix="unidec-im-workflow-")
        with patch.object(UniDecPres, "on_load_default", lambda self, *args, **kwargs: None):
            cls.app = UniDecIMApp(ignore_args=True)

    @classmethod
    def tearDownClass(cls):
        cls.app.view.Destroy()
        cls.app.wx_app.Yield()
        cls.app.wx_app.Destroy()
        cls.tempdir.cleanup()

    def setUp(self):
        self.app.on_reset(0)
        self.assertEqual(self.app.eng.config.imflag, 1)
        self.assertTrue(hasattr(self.app.view, "plot1im"))

    def test_example_menu_uses_only_imms_data(self):
        paths = [entry[1] for entry in self.app.view.menu.masterd2]
        self.assertEqual(paths, [os.path.join(self.app.eng.config.exampledatadir, "IMMS", "aqpz.dat")])

    def test_regularization_controls_round_trip(self):
        config = self.app.eng.config
        config.beta = 5
        config.psig = 2
        config.suppression_topn = 3
        config.suppression_topx = 0.2
        config.suppression_satellite = 1
        config.suppression_harmonic = 1
        config.suppression_startit = 6
        self.app.import_config()

        controls = self.app.view.controls
        self.assertEqual(controls.ctlbeta.GetValue(), "5")
        self.assertEqual(controls.ctlpsig.GetValue(), "2")
        self.assertEqual(controls.ctlsuppressiontopn.GetValue(), "3")
        self.assertEqual(controls.ctlsuppressiontopx.GetValue(), "0.2")
        self.assertEqual(controls.ctlsuppressionsatellite.GetValue(), "1")
        self.assertTrue(controls.ctlsuppressionharmonic.GetValue())
        self.assertEqual(controls.ctlsuppressionstartit.GetValue(), "6")

        controls.ctlbeta.SetValue("7")
        controls.ctlpsig.SetValue("3")
        controls.ctlsuppressiontopn.SetValue("4")
        controls.ctlsuppressiontopx.SetValue("0.15")
        controls.ctlsuppressionsatellite.SetValue("2")
        controls.ctlsuppressionharmonic.SetValue(False)
        controls.ctlsuppressionstartit.SetValue("7")
        self.app.export_config()

        self.assertEqual(config.beta, 7)
        self.assertEqual(config.psig, 3)
        self.assertEqual(config.suppression_topn, 4)
        self.assertEqual(config.suppression_topx, 0.15)
        self.assertEqual(config.suppression_satellite, 2)
        self.assertEqual(config.suppression_harmonic, 0)
        self.assertEqual(config.suppression_startit, 7)

    def test_imms_process_deconvolve_and_pick(self):
        importer_data = find_importer_test_data()
        if importer_data is None:
            if os.environ.get("UNIDEC_REQUIRE_IMPORTER_TEST_DATA") == "1":
                self.fail("UNIDEC_IMPORTER_TEST_DATA does not contain the required importer fixtures")
            self.skipTest("Set UNIDEC_IMPORTER_TEST_DATA to a UniDecImporter TestData checkout")

        source = importer_data / "IMMS" / "test_watersimms_txt.txt"
        if not source.is_file():
            if os.environ.get("UNIDEC_REQUIRE_IMPORTER_TEST_DATA") == "1":
                self.fail(f"Required UniDecImporter IM-MS fixture is missing: {source}")
            self.skipTest(f"UniDecImporter IM-MS fixture is missing: {source}")
        self.assertGreater(source.stat().st_size, 0, "IM fixture is empty")

        spectrum = os.path.join(self.tempdir.name, source.name)
        shutil.copy2(source, spectrum)

        self.app.on_open_file(os.path.basename(spectrum), os.path.dirname(spectrum), clean=True)
        config = self.app.eng.config
        config.startz = 10
        config.endz = 18
        config.mzbins = 4
        config.beta = 1
        config.psig = 1
        config.suppression_topn = 3
        config.suppression_startit = 3
        self.app.import_config()

        self.app.on_dataprep_button(0)
        self.app.on_unidec_button(0)
        self.app.on_pick_peaks(0)

        self.assertGreater(len(self.app.eng.data.data3), 0)
        self.assertGreater(len(self.app.eng.data.massdat), 0)
        self.assertGreater(len(self.app.eng.data.ccsdata), 0)
        self.assertGreater(self.app.eng.data.massccs.size, 0)
        self.assertGreater(len(self.app.eng.pks.peaks), 0)
        self.assertTrue(np.isfinite(self.app.eng.config.error))
        with np.load(Path(config.udir, "rawdata.npz"), allow_pickle=False) as cache:
            self.assertEqual(str(cache["mode"]), "imms")
            self.assertEqual(str(cache["original_file"]), source.name)
            self.assertEqual(cache["data"].shape[1], 3)

    def test_importer_imms_text_opens_in_gui(self):
        fixtures = (
            ("txt", ("IMMS", "test_watersimms_txt.txt")),
        )
        paths = [(name, importer_fixture(self, *parts)) for name, parts in fixtures]

        for name, source in paths:
            with self.subTest(format=name):
                self.app.on_reset(0)
                self.app.eng.config.batchflag = 1
                self.app.eng.outfile = str(Path(self.tempdir.name, f"open-imms-{name}"))
                try:
                    self.app.on_open_file(str(source), clean=True, silent=True)
                finally:
                    self.app.eng.outfile = None

                data = self.app.eng.data.rawdata3
                self.assertEqual(data.ndim, 2)
                self.assertEqual(data.shape[1], 3)
                self.assertGreater(len(data), 0)
                self.assertTrue(np.isfinite(data).all())
