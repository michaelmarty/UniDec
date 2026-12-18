from contextlib import redirect_stdout
from io import StringIO
import tempfile
import unittest
import os
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np

from unidec.engine import UniDec
from unidec.modules.IMEng import UniDecIM
from unidec.modules import unidecstructure
from unidec.modules.unidecstructure import DataContainer, UniDecConfig


class TestUniDecSystemPaths(unittest.TestCase):
    def test_executable_search_order_and_platform_defaults(self):
        package_dir = str(Path(unidecstructure.__file__).resolve().parents[1])
        platforms = (
            ("Windows", "unidec.exe", "h5repack.exe", 'start "" ', os.path.dirname(package_dir)),
            ("Darwin", "unidecmac", "h5repack", "open ", "/Applications/GUniDecMac.app/Contents/MacOS"),
            ("Linux", "unideclinux", "h5repack", "gnome-open ", os.path.dirname(package_dir)),
        )
        for system, executable, repacker, open_command, last_dir in platforms:
            directories = (os.path.join(package_dir, "bin"), package_dir, last_dir)
            candidates = [os.path.join(directory, executable) for directory in directories]
            for index, directory in enumerate((*directories, "")):
                with self.subTest(system=system, directory=directory):
                    config = UniDecConfig()
                    config.system = system
                    existing = candidates[index:]  # Later executables must not win.
                    output = StringIO()
                    with patch.dict(os.environ, {"MASSLYNX_RAW_DLL": "configured.dll"}):
                        with patch.object(os.path, "isfile", side_effect=existing.__contains__) as isfile:
                            with redirect_stdout(output):
                                config.initialize_system_paths()

                    self.assertEqual([call.args[0] for call in isfile.call_args_list], candidates[:index + 1])
                    self.assertEqual(config.UniDecDir, directory)
                    self.assertEqual(config.defaultUnidecDir, directory)
                    self.assertEqual(config.UniDecName, executable)
                    self.assertEqual(config.defaultUnidecName, executable)
                    self.assertEqual(config.UniDecPath, os.path.join(directory, executable))
                    self.assertEqual(config.h5repackfile, os.path.join(directory, repacker))
                    self.assertEqual(config.opencommand, open_command)
                    self.assertEqual(config.presetdirCD, os.path.join(directory, "Presets", "CDMS"))
                    fallback = f"Assuming {executable} is in system path.\n{package_dir}\n" if not directory else ""
                    self.assertEqual(output.getvalue(), f"{fallback}\nUniDec Path: {config.UniDecPath}\n")

    def test_windows_dll_discovery_and_existing_override(self):
        package_dir = str(Path(unidecstructure.__file__).resolve().parents[1])
        directory = os.path.join(package_dir, "bin")
        for system, selected_dir, dll_exists, override, expected in (
            ("Windows", directory, True, None, os.path.join(directory, "MassLynxRaw.dll")),
            ("Windows", "", True, None, "MassLynxRaw.dll"),
            ("Windows", directory, False, None, None),
            ("Windows", directory, True, "", ""),
            ("Linux", directory, True, None, None),
        ):
            with self.subTest(system=system, directory=selected_dir, dll_exists=dll_exists, override=override):
                config = UniDecConfig()
                config.system = system
                dll = os.path.join(selected_dir, "MassLynxRaw.dll")
                existing = {dll} if dll_exists else set()
                if selected_dir:
                    executable = "unidec.exe" if system == "Windows" else "unideclinux"
                    existing.add(os.path.join(selected_dir, executable))
                with patch.dict(os.environ):
                    os.environ.pop("MASSLYNX_RAW_DLL", None)
                    if override is not None:
                        os.environ["MASSLYNX_RAW_DLL"] = override
                    with patch.object(os.path, "isfile", side_effect=existing.__contains__), redirect_stdout(StringIO()):
                        config.initialize_system_paths()
                    self.assertEqual(os.environ.get("MASSLYNX_RAW_DLL"), expected)


class TestUniDecFileValidation(unittest.TestCase):
    def test_empty_and_malformed_spectra_are_rejected(self):
        with tempfile.TemporaryDirectory(prefix="unidec-invalid-") as directory:
            for name, contents in (("empty.txt", ""), ("malformed.txt", "not numeric\n")):
                with self.subTest(name=name):
                    path = Path(directory, name)
                    path.write_text(contents, encoding="utf-8")
                    engine = UniDec(silent=True)

                    with self.assertRaisesRegex(ValueError, "at least two columns"):
                        engine.open_file(path.name, directory, clean=True, silent=True)

                    self.assertEqual(engine.data.rawdata.size, 0)


class TestUniDecSpectrumInput(unittest.TestCase):
    def test_array_input_replaces_source_and_stale_processed_data(self):
        original = np.array([[500, 1], [501, 9], [502, 1]])
        replacement = np.array([[600, 2], [602, 8], [604, 3]])
        with tempfile.TemporaryDirectory(prefix="unidec-array-input-") as directory:
            input_dir = Path(directory, "spectra")
            engine = UniDec(ignore_args=True, silent=True)
            engine.pass_data_in(original, n=7, dirname=str(input_dir), silent=True)
            self.assertEqual(Path(engine.config.filename), input_dir / "test_7.txt")
            np.savetxt(engine.config.infname, original)

            engine.pass_data_in(replacement, dirname=str(input_dir), fname="test_7.txt", silent=False)

            np.testing.assert_array_equal(np.loadtxt(input_dir / "test_7.txt"), replacement)
            np.testing.assert_array_equal(engine.data.rawdata, replacement)
            np.testing.assert_array_equal(engine.data.data2, replacement)
            self.assertEqual((engine.config.minmz, engine.config.maxmz), (600.0, 604.0))
            self.assertEqual(engine.config.procflag, 0)
            with np.load(Path(engine.config.udir, "rawdata.npz"), allow_pickle=False) as cache:
                np.testing.assert_array_equal(cache["data"], replacement)

    def test_array_input_uses_test_spectra_directory_by_default(self):
        spectrum = np.array([[400, 1], [401, 3], [402, 1]])
        with tempfile.TemporaryDirectory(prefix="unidec-default-input-") as directory:
            engine = UniDec(ignore_args=True, silent=True)
            engine.config.UniDecDir = str(Path(directory, "unidec", "bin"))

            engine.pass_data_in(spectrum, silent=True)

            self.assertEqual(Path(engine.config.filename), Path(directory, "TestSpectra", "test_1.txt"))
            np.testing.assert_array_equal(engine.data.rawdata, spectrum)


class TestUniDecMassDefectExport(unittest.TestCase):
    def test_oligomer_fallback_exports_the_projection_and_grid(self):
        engine = UniDec(ignore_args=True, silent=True)
        engine.data.massdat = np.array([[10, 1], [14, 2], [18, 3], [22, 4]])
        engine.config.kendrickmass = 0
        engine.config.molig = 8
        with tempfile.TemporaryDirectory(prefix="unidec-mass-defects-") as directory:
            engine.config.outfname = os.path.join(directory, "")

            mass, defect, intensity = engine.kendrick_continuous(centermode=1, nbins=2)

            self.assertEqual(engine.config.kendrickmass, 8)
            np.testing.assert_array_equal(mass, [[8, 8], [16, 16]])
            np.testing.assert_array_equal(defect, [[2, 6], [2, 6]])
            np.testing.assert_array_equal(intensity, [[0.25, 0.5], [0.75, 1]])
            np.testing.assert_array_equal(
                np.loadtxt(Path(directory, "1D_Mass_Defects.txt")), [[2, 1], [6, 1.5]],
            )
            np.testing.assert_array_equal(np.loadtxt(Path(directory, "2D_Mass_Defects.txt")), [
                [8, 2, 0.25], [8, 6, 0.5], [16, 2, 0.75], [16, 6, 1],
            ])

            explicit_mass, _, _ = engine.kendrick_continuous(ref_mass=4, centermode=1, nbins=1)
            self.assertEqual(engine.config.kendrickmass, 4)
            np.testing.assert_array_equal(explicit_mass[:, 0], [8, 12, 16, 20])

    def test_missing_repeat_mass_returns_no_grid_or_exports(self):
        engine = UniDec(ignore_args=True, silent=True)
        engine.config.molig = 0
        with tempfile.TemporaryDirectory(prefix="unidec-no-mass-defects-") as directory:
            engine.config.outfname = os.path.join(directory, "")

            self.assertEqual(engine.kendrick_continuous(ref_mass=0), (None, None, None))
            self.assertEqual(list(Path(directory).iterdir()), [])


class TestUniDecConfigSerialization(unittest.TestCase):
    def test_snapshot_drives_iteration_lookup_and_string_rendering(self):
        config = UniDecConfig()
        config.psfunz = 2
        config.minmz = 123.5
        config.linflag = 0
        config.integratelb = None
        config.idconfig.peakwindow = 42.0
        before = config.get_dict()

        values = config.get_dict()
        self.assertEqual((values["psfunz"], values["minmz"], values["linflag"]), (2, 123.5, 0))
        self.assertIsNone(values["integratelb"])
        self.assertIsNone(values["maxmz"])
        # Inactive workflow settings and IsoDec settings stay in the snapshot.
        for key in ("tcal4", "CDslope", "HTcycletime", "time_window", "meta_fast", "chromsig",
                    "iso_peak_window", "iso_analyte_type", "version", "input", "original_file"):
            self.assertIn(key, values)
        self.assertEqual(values["iso_peak_window"], 42.0)
        for key in ("numz", "zpsfn", "aggressive", "accvol", "to", "metamode", "inputversion",
                    "speedyflag", "psthresh", "confname", "ofile", "hdf_file", "batch_size",
                    "iso_batch_size", "iso_verbose"):
            self.assertNotIn(key, values)

        values["psfunz"] = 1
        values["iso_peak_window"] = 1.0
        self.assertEqual((config.psfunz, config.idconfig.peakwindow), (2, 42.0))
        self.assertEqual(set(config), set(before))
        self.assertEqual(config["psfunz"], (2, int))
        self.assertEqual(config["integratelb"], (None, float))
        self.assertEqual(config["iso_analyte_type"], ("Peptide", str))
        with self.assertRaises(KeyError):
            config["numz"]

        text = str(config)
        self.assertIn("psfunz: 2\n", text)
        self.assertIn("integratelb: unset\n", text)
        self.assertIn("iso_peak_window: 42.0\n", text)
        self.assertEqual(config.get_dict(), before)
        self.assertEqual(config.linflag, 0)

    def test_blank_gui_numbers_save_their_defaults(self):
        config = UniDec(ignore_args=True, silent=True).config
        # GUI number boxes store "" when empty, including before the GUI is populated.
        config.mzbins = ""
        config.massbins = ""
        config.adductmass = ""
        config.idconfig.adductmass = ""
        config.minmz = ""

        snapshot = config.get_dict()
        self.assertEqual((snapshot["mzbins"], snapshot["massbins"]), (0.0, 10.0))
        self.assertEqual((snapshot["adductmass"], snapshot["iso_adduct_mass"]), (1.007276467, 1.007276467))
        self.assertIsNone(snapshot["minmz"])
        self.assertEqual(config.mzbins, "")

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "blank_conf.dat"
            config.config_export(str(path))
            saved = dict(line.split(None, 1) for line in path.read_text().splitlines())
        self.assertEqual(float(saved["mzbins"]), 0.0)
        self.assertNotIn("minmz", saved)

    def test_html_report_renders_snapshot_without_mutating_config(self):
        engine = UniDec(ignore_args=True, silent=True)
        config = engine.config
        config.linflag = 0
        config.psfunz = 2
        config.minmz, config.maxmz = None, 456.25
        config.integratelb = config.integrateub = None
        config.tcal3 = -1.0
        before = config.get_dict()

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "report.html")
            engine.gen_html_report(outfile=str(path), plots=[], open_in_browser=False)
            report = path.read_text(encoding="utf-8")

        for row in ("<td>psfunz</td><td>2</td>", "<td>minmz</td><td>unset</td>",
                    "<td>maxmz</td><td>456.25</td>", "<td>linflag</td><td>0</td>",
                    "<td>tcal3</td><td>-1.0</td>", "<td>integratelb</td><td>unset</td>",
                    "<td>integrateub</td><td>unset</td>", "<td>iso_peak_window</td><td>80.0</td>",
                    "<td>CDslope</td>"):
            self.assertIn(row, report)
        self.assertNotIn("<td>zpsfn</td>", report)
        self.assertEqual(config.get_dict(), before)

    def test_legacy_peak_shape_inflation_is_ignored(self):
        with tempfile.TemporaryDirectory() as directory:
            text_path = Path(directory, "conf.dat")
            text_path.write_text("mzsig 2.5\npeakshapeinflate 3\n", encoding="utf-8")
            hdf_path = Path(directory, "config.hdf5")
            with h5py.File(hdf_path, "w") as hdf:
                hdf.create_group("config").attrs.update(mzsig=2.5, peakshapeinflate=3)

            config = UniDecConfig()
            config.config_import(str(text_path))
            self.assertEqual(config.mzsig, 2.5)
            self.assertFalse(hasattr(config, "inflate"))
            config.config_export(str(text_path))
            self.assertNotIn("peakshapeinflate", text_path.read_text(encoding="utf-8"))

            config = UniDecConfig()
            config.read_hdf5(str(hdf_path))
            self.assertEqual(config.mzsig, 2.5)
            self.assertFalse(hasattr(config, "inflate"))
            config.write_hdf5(str(hdf_path))
            with h5py.File(hdf_path, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["peakshapeinflate"], 3)

            new_hdf_path = Path(directory, "new_config.hdf5")
            config.write_hdf5(str(new_hdf_path))
            with h5py.File(new_hdf_path, "r") as hdf:
                self.assertNotIn("peakshapeinflate", hdf["config"].attrs)

    conventional_text_scalar_keys = {
        "version", "imflag", "cdmsflag", "input", "output", "original_file",
        "numit", "endz", "startz", "zzsig", "psig", "beta",
        "suppression_topn", "suppression_topx", "suppression_percent",
        "suppression_startit", "suppression_harmonic", "suppression_satellite",
        "mzsig", "psfun", "psfunz", "discreteplot", "smashflag", "massub",
        "masslb", "msig", "molig", "massbins", "mtabsig", "isomode", "minmz",
        "maxmz", "subbuff", "subtype", "smooth", "mzbins", "peakwindow",
        "peakthresh", "normthresh", "peakplotthresh", "plotsep", "intthresh",
        "reductionpercent", "aggressiveflag", "rawflag", "rescale_newblur",
        "adductmass", "nativezub", "nativezlb", "poolflag", "detectoreffva",
        "noiseflag", "linflag", "cmap", "peakcmap",
        "spectracmap", "publicationmode", "isotopemode", "peaknorm", "datanorm",
        "baselineflag", "orbimode", "integratelb", "integrateub", "filterwidth",
        "zerolog", "doubledec", "centroided", "verbose", "variablepw", "minratio",
        "manualfileflag", "mfileflag", "meta_fast",
    }
    # HDF5 derives the input and output paths from the project location.
    conventional_hdf5_scalar_keys = conventional_text_scalar_keys - {"input", "output"}
    retired_keys = {
        "numz", "aggressive", "accvol", "to", "csig", "metamode", "inputversion", "zpsfn",
        "lbnativeccs", "ubnativeccs", "chrom_time_window", "HToutlb", "HToutub", "HTcylctime",
        "speedyflag", "psthresh", "confname", "ofile", "hdf_file", "separation",
    }
    values = {
        "startz": 7,
        "endz": 42,
        "mzbins": 0.25,
        "masslb": 1234.5,
        "massub": 98765.5,
        "rawflag": 1,
        "aggressiveflag": 2,
        "separation": 0.125,
        "rescale_newblur": 0,
        "suppression_topn": 4,
        "suppression_topx": 0.35,
        "suppression_harmonic": 1,
        "cmap": "viridis",
        "smooth": 1.5,
        "subbuff": 3.0,
        "subtype": 1,
        "intthresh": 0.02,
        "datanorm": 0,
        "mzsig": 1.2,
        "psfun": 2,
        "psfunz": 1,
        "minratio": 0.2,
        "zzsig": 2.2,
        "psig": 3.3,
        "beta": 5.5,
        "pusher": 1.25,
        "mindt": 1.0,
        "maxdt": 8.0,
        "twaveflag": 2,
        "temp": 30.0,
        "pressure": 3.0,
        "dtsig": 2.5,
        "chromatogram_type": 1,
        "zerolog": -9.5,
    }
    # Formerly split between the formats. Both formats now carry every setting.
    workflow_values = {
        "exchoice": 4,
        "exchoicez": 2,
        "exthresh": 0.4,
        "exnorm": 3,
        "exnormz": 4,
        "exwindow": 12.5,
        "UClineardecon": 0,
        "UCtype": 1,
        "unichromzeropad": 3,
        "CDslope": 0.42,
        "CDzbins": 2,
        "CDres": 1.5,
        "CDScanStart": 3,
        "CDScanEnd": 30,
        "CDiitflag": True,
        "HTksmooth": 4.0,
        "HTcycleindex": 17,
        "demultiplexmode": "MRS",
    }

    im_values = {
        "zout": 1,
        "pusher": 1.25,
        "mindt": 0.5,
        "maxdt": 9.5,
        "ccsub": 2500.0,
        "ccslb": 100.0,
        "dtsig": 2.5,
        "ccssig": 1.5,
        "ccsbins": 2.0,
        "subbufdt": 1.5,
        "smoothdt": 2.5,
        "nativeccsub": 150.0,
        "nativeccslb": -150.0,
        "twaveflag": 2,
        "temp": 30.0,
        "pressure": 3.0,
        "volt": 150.0,
        "gasmass": 28.0,
        "tnaught": 0.5,
        "driftlength": 1.2,
        "tcal1": 2.1,
        "tcal2": 3.2,
        "tcal3": 4.3,
        "tcal4": 5.4,
        "edc": 0.7,
    }
    im_serialized_keys = {
        "zout", "pusher", "mindt", "maxdt", "ccsub", "ccslb", "dtsig", "ccssig",
        "ccsbins", "subbufdt", "smoothdt", "nativeccsub", "nativeccslb", "twaveflag",
        "temp", "pressure", "volt", "gasmass", "tnaught", "driftlength", "tcal1",
        "tcal2", "tcal3", "tcal4", "edc",
    }
    cd_ht_text_values = {
        "CDslope": 0.42,
        "CDzbins": 2,
        "CDres": 1.5,
        "CDScanStart": 3,
        "CDScanEnd": 30,
        "CDiitflag": True,
        "CDprethresh": 0.2,
        "HTksmooth": 4.0,
        "CDScanCompress": 5,
        "chromatogram_type": 1,
        "chromatogram_norm": 1,
        "HTmaxscans": 50,
        "HToutputlb": 2.2,
        "HToutputub": 9.9,
        "HTtimepad": 1.1,
        "HTanalysistime": 37.0,
        "HTxaxis": "Scan",
        "HTcycleindex": 17,
        "HTcycletime": 3.0,
        "HTtimeshift": 6.0,
        "htbit": "5S13",
        "FTstart": 1.0,
        "FTend": 9.0,
        "FTflatten": True,
        "FTapodize": 0,
        "demultiplexmode": "MRS",
        "FTsmooth": 3.0,
        "HTmaskn": 99,
        "HTwin": 7,
    }
    ht_text_keys = (
        "HTksmooth", "CDScanCompress", "chromatogram_type",
        "chromatogram_norm", "HTmaxscans", "HToutputlb", "HToutputub", "HTtimepad",
        "HTanalysistime", "HTxaxis", "HTcycleindex", "HTcycletime", "HTtimeshift",
        "htbit", "FTstart", "FTend", "FTflatten", "FTapodize", "demultiplexmode",
        "FTsmooth", "HTmaskn", "HTwin",
    )
    cd_ht_text_keys = {
        "CDslope", "CDzbins", "CDres", "CDScanStart", "CDScanEnd", "CDiitflag",
        "CDprethresh", *ht_text_keys,
    }
    hdf5_mode_values = {
        "exwindow": 12.5,
        "exchoice": 4,
        "exchoicez": 2,
        "exthresh": 0.4,
        "exnorm": 3,
        "exnormz": 4,
        "UClineardecon": 0,
        "UCtype": 1,
        "unichromzeropad": 3,
        "calc_unichrom_scores": True,
        "time_window": 2.5,
        "chrom_peak_width": 0.8,
        "chromatogram_type": 1,
        "chromatogram_norm": 1,
        "sw_time_window": 3.0,
        "sw_scan_offset": 5,
        "time_start": 4.0,
        "time_end": 14.0,
        "scan_window": 6.0,
    }
    hdf5_mode_keys = {
        "exwindow", "exchoice", "exchoicez", "exthresh", "exnorm", "exnormz",
        "UClineardecon", "UCtype", "unichromzeropad", "calc_unichrom_scores",
        "time_window", "chrom_peak_width", "chromatogram_type",
        "chromatogram_norm", "sw_time_window", "sw_scan_offset", "time_start",
        "time_end", "scan_window",
    }

    def test_newblur_rescaling_defaults_on(self):
        self.assertEqual(UniDecConfig().rescale_newblur, 1)

    def test_conventional_text_and_hdf5_scalar_key_inventories(self):
        """Literal expected sets protect the reviewed inventory from serializer omissions."""
        with tempfile.TemporaryDirectory(prefix="unidec-key-inventory-") as directory:
            root = Path(directory)
            source = UniDecConfig()
            source.outfname = str(root / "source")
            source.default_file_names()
            source.original_file = "sample.raw"
            source.minmz = 100.0
            source.maxmz = 1000.0
            source.integratelb = 10000.0
            source.integrateub = 20000.0

            text_path = root / "config.dat"
            source.config_export(str(text_path))
            text_keys = {
                line.split(maxsplit=1)[0]
                for line in text_path.read_text(encoding="utf-8").splitlines()
                if line.strip()
            }
            self.assertEqual(self.conventional_text_scalar_keys - text_keys, set())
            self.assertEqual(text_keys & self.retired_keys, set())

            hdf_path = root / "config.hdf5"
            source.write_hdf5(str(hdf_path))
            with h5py.File(hdf_path, "r") as hdf:
                hdf5_keys = set(hdf["config"].attrs)
            self.assertEqual(self.conventional_hdf5_scalar_keys - hdf5_keys, set())
            self.assertEqual(hdf5_keys & (self.retired_keys | {"input", "output"}), set())
            # Apart from the two native paths, both formats carry the same scalar keys.
            self.assertEqual(text_keys - {"input", "output"}, hdf5_keys)

    def test_snapshot_values_match_written_formats(self):
        with tempfile.TemporaryDirectory(prefix="unidec-registry-") as directory:
            root = Path(directory)
            source = UniDecConfig()
            for name, value in (self.values | self.workflow_values).items():
                setattr(source, name, value)
            source.original_file = "sample.raw"
            source.minmz = None
            source.integrateub = None
            source.idconfig.adductmass = 22.5

            snapshot = source.get_dict()
            text_path = root / "config.dat"
            source.config_export(str(text_path))
            production_text = {
                line.split(maxsplit=1)[0]: line.split(maxsplit=1)[1]
                for line in text_path.read_text(encoding="utf-8").splitlines()
                if line.strip()
            }
            hdf5_path = root / "config.hdf5"
            source.write_hdf5(str(hdf5_path))
            with h5py.File(hdf5_path, "r") as hdf:
                production_hdf5 = dict(hdf["config"].attrs)

            for key, value in snapshot.items():
                with self.subTest(key=key):
                    if value is None:
                        self.assertNotIn(key, production_text)
                        self.assertNotIn(key, production_hdf5)
                        continue
                    if key not in ("input", "output"):
                        expected = int(value) if isinstance(value, bool) else value
                        self.assertEqual(production_text[key], str(expected))
                        self.assertIn(key, production_hdf5)
                        if isinstance(value, float):
                            self.assertAlmostEqual(production_hdf5[key], value, places=12)
                        else:
                            self.assertEqual(production_hdf5[key], value)
            self.assertEqual((production_text["adductmass"], production_text["iso_adduct_mass"]),
                             ("1.007276467", "22.5"))
            self.assertEqual(source.get_dict(), snapshot)

    def test_mode_specific_text_inventories_round_trip(self):
        with tempfile.TemporaryDirectory(prefix="unidec-mode-text-") as directory:
            path = Path(directory, "config.dat")
            source = UniDecConfig()
            source.imflag = 1
            expected = self.im_values | self.cd_ht_text_values | self.hdf5_mode_values
            for name, value in expected.items():
                setattr(source, name, value)

            source.config_export(str(path))
            keys = {
                line.split(maxsplit=1)[0]
                for line in path.read_text(encoding="utf-8").splitlines()
                if line.strip()
            }
            # Inactive CD, HT, and UniChrom settings are saved with the IM settings.
            all_keys = self.im_serialized_keys | self.cd_ht_text_keys | self.hdf5_mode_keys
            self.assertEqual(all_keys - keys, set())
            self.assertTrue({"smoothz", "subbufz", "zsig", "cdzsig", "CDcalmode", "chromsig"} <= keys)
            self.assertEqual(keys & self.retired_keys, set())

            restored = UniDecConfig()
            restored.config_import(str(path))
            for name, value in expected.items():
                self.assertEqual(getattr(restored, name), value, name)
            for name in ("zout", "CDzbins", "CDScanStart", "CDScanEnd", "CDScanCompress",
                         "HTmaxscans", "HTcycleindex", "FTapodize", "HTmaskn", "HTwin"):
                self.assertIsInstance(getattr(restored, name), int, name)
            for name in ("CDiitflag", "FTflatten"):
                self.assertIsInstance(getattr(restored, name), bool, name)

    def test_ht_legacy_tokens_and_hdf5_storage_types(self):
        with tempfile.TemporaryDirectory(prefix="unidec-ht-legacy-") as directory:
            root = Path(directory)
            path = root / "conf.dat"
            path.write_text(
                "demultiplexmode PP\nhtbit 5S4\nHTtimepad 1\nHTtimepad 2.5\n"
                "HTtimepad_extra 80\nHTcylctime 3.25\nHTksmooth invalid\n"
                "HTcycleindex invalid\nFTflatten False\nFTapodize 2\n", encoding="utf-8")
            config = UniDecConfig()
            config.HTksmooth, config.HTcycleindex = 1.5, 12
            output = StringIO()
            with redirect_stdout(output):
                config.config_import(str(path))
            self.assertEqual(config.demultiplexmode, "PP")
            self.assertEqual(config.htbit, "5S4")
            self.assertEqual(config.HTtimepad, 2.5)
            self.assertEqual(config.HTcycletime, 3.25)
            # Malformed values are reported and skipped.
            self.assertEqual((config.HTksmooth, config.HTcycleindex), (1.5, 12))
            self.assertIn("HTksmooth", output.getvalue())
            self.assertIn("HTcycleindex", output.getvalue())
            self.assertIs(config.FTflatten, False)
            self.assertEqual(config.FTapodize, 1)
            self.assertIn("FTapodize", output.getvalue())
            config.batchflag = 2
            path.write_text("HTtimepad 4\n", encoding="utf-8")
            config.config_import(str(path))
            self.assertEqual(config.HTtimepad, 2.5)

            config.batchflag = 0
            config.chromatogram_type = np.int16(1)
            hdf_path = root / "config.hdf5"
            config.write_hdf5(hdf_path)
            with h5py.File(hdf_path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertTrue(np.issubdtype(type(attrs["chromatogram_type"]), np.integer))
                self.assertTrue(np.issubdtype(type(attrs["HTcycletime"]), np.floating))
                self.assertEqual(set(self.ht_text_keys) - set(attrs), set())
            restored = UniDecConfig()
            restored.read_hdf5(hdf_path)
            self.assertEqual((restored.chromatogram_type, restored.HTtimepad), (1, 2.5))
            self.assertEqual((restored.demultiplexmode, restored.htbit), ("PP", "5S4"))

    def test_mode_specific_hdf5_inventories_round_trip(self):
        with tempfile.TemporaryDirectory(prefix="unidec-mode-hdf5-") as directory:
            path = Path(directory, "config.hdf5")
            source = UniDecConfig()
            source.imflag = 1
            expected = self.im_values | self.hdf5_mode_values
            for name, value in expected.items():
                setattr(source, name, value)
            source.write_hdf5(str(path))

            expected_keys = self.im_serialized_keys | self.hdf5_mode_keys | self.cd_ht_text_keys
            with h5py.File(path, "a") as hdf:
                attrs = hdf["config"].attrs
                self.assertEqual(expected_keys - set(attrs), set())
                self.assertEqual(set(attrs) & self.retired_keys, set())
                attrs["ubnativeccs"] = 999.0
                attrs["lbnativeccs"] = -999.0
                attrs["future_mode_setting"] = 123

            # Canonical attributes win over legacy aliases.
            restored = UniDecConfig()
            restored.read_hdf5(str(path))
            for name, value in expected.items():
                self.assertEqual(getattr(restored, name), value, name)
            self.assertFalse(hasattr(restored, "future_mode_setting"))
            self.assertNotIn("future_mode_setting", restored.get_dict())

            with h5py.File(path, "a") as hdf:
                del hdf["config"].attrs["nativeccsub"]
                del hdf["config"].attrs["nativeccslb"]
            legacy = UniDecConfig()
            legacy.read_hdf5(str(path))
            self.assertEqual(legacy.nativeccsub, 999.0)
            self.assertEqual(legacy.nativeccslb, -999.0)
            legacy.write_hdf5(str(path))
            with h5py.File(path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertEqual((attrs["nativeccsub"], attrs["nativeccslb"]), (999., -999.))
                self.assertFalse({"ubnativeccs", "lbnativeccs"} & set(attrs))
                self.assertEqual(attrs["future_mode_setting"], 123)

    def test_legacy_im_keys_are_scoped_and_canonical_text_ccs_wins(self):
        with tempfile.TemporaryDirectory() as directory:
            text = Path(directory, "legacy.dat")
            text.write_text("csig 4\nsmoothdt 5\nsubbufdt 6\nccssig -3\nimflag 1\n"
                            "ubnativeccs 150\nnativeccsub 999\n"
                            "nativeccslb -999\nlbnativeccs -150\n", encoding="utf-8")
            im = UniDecConfig()
            im.config_import(str(text))
            self.assertEqual((im.ccssig, im.smoothdt,
                              im.subbufdt), (-3, 5, 6))
            self.assertEqual((im.zsig, im.smoothz, im.subbufz), (0, 0, 0))
            # Canonical names win over legacy aliases regardless of order.
            self.assertEqual((im.nativeccsub, im.nativeccslb), (999, -999))

            path = Path(directory, "legacy.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(imflag=1, csig=4., smoothdt=5., subbufdt=6.)
            im.read_hdf5(str(path))
            self.assertEqual((im.ccssig, im.smoothdt,
                              im.subbufdt), (4, 5, 6))
            im.write_hdf5(str(path))
            with h5py.File(path, "r") as hdf:
                self.assertNotIn("csig", hdf["config"].attrs)
                self.assertEqual(hdf["config"].attrs["ccssig"], 4.)
                self.assertEqual((hdf["config"].attrs["smoothdt"], hdf["config"].attrs["subbufdt"]), (5., 6.))
            im.default_decon_params()
            self.assertEqual((im.ccssig, im.smoothdt,
                              im.subbufdt), (0, 0, 0))

    def test_legacy_charge_axis_keys_in_text_and_hdf5(self):
        with tempfile.TemporaryDirectory() as directory:
            for file_format in ("text", "hdf5"):
                with self.subTest(file_format=file_format):
                    path = Path(directory, "legacy.dat" if file_format == "text" else "legacy.hdf5")
                    if file_format == "text":
                        path.write_text("smoothz 0\nsmoothdt 5.5\nsubbufdt 6.5\ncdmsflag 1\n",
                                        encoding="utf-8")
                        load, save = UniDecConfig.config_import, UniDecConfig.config_export
                    else:
                        with h5py.File(path, "w") as hdf:
                            hdf.create_group("config").attrs.update(
                                smoothz=0., smoothdt=5.5, subbufdt=6.5, cdmsflag=2)
                        load, save = UniDecConfig.read_hdf5, UniDecConfig.write_hdf5

                    cd = UniDecConfig()
                    load(cd, str(path))
                    # An explicit charge-axis value wins even when zero.
                    self.assertEqual((cd.smoothz, cd.subbufz), (0, 6.5))
                    self.assertEqual((cd.smoothdt, cd.subbufdt), (5.5, 6.5))
                    cd.smoothz = 2.5
                    cd.subbufdt = 1.5
                    save(cd, str(path))

                    if file_format == "text":
                        keys = {line.split()[0] for line in path.read_text(encoding="utf-8").splitlines()
                                if line.strip()}
                    else:
                        with h5py.File(path, "r") as hdf:
                            keys = set(hdf["config"].attrs)
                    self.assertTrue({"smoothz", "subbufz", "smoothdt", "subbufdt"} <= keys)

                    restored = UniDecConfig()
                    load(restored, str(path))
                    self.assertEqual((restored.smoothz, restored.subbufz), (2.5, 6.5))
                    self.assertEqual((restored.smoothdt, restored.subbufdt), (5.5, 1.5))
                    restored.cdmsflag = 0
                    restored.imflag = 1
                    save(restored, str(path))
                    load(restored, str(path))
                    self.assertEqual((restored.smoothz, restored.subbufz,
                                      restored.smoothdt, restored.subbufdt), (2.5, 6.5, 5.5, 1.5))
                    restored.default_decon_params()
                    self.assertEqual((restored.smoothz, restored.subbufz), (0, 0))

    def test_cd_scalar_aliases_and_uccd_width_in_text_and_hdf5(self):
        with tempfile.TemporaryDirectory() as directory:
            for file_format in ("text", "hdf5"):
                with self.subTest(file_format=file_format):
                    legacy = dict(csig=5., zzsig=-0.5, subtype=0, dtsig=2.5)
                    canonical = dict(zsig=0., cdzsig=0., CDcalmode=1, chromsig=0.)
                    path = Path(directory, "conf.dat" if file_format == "text" else "conf.hdf5")
                    if file_format == "text":
                        def write(values):
                            path.write_text("".join(f"{key} {value}\n" for key, value in values.items()),
                                            encoding="utf-8")
                        load, save = UniDecConfig.config_import, UniDecConfig.config_export
                    else:
                        def write(values):
                            with h5py.File(path, "w") as hdf:
                                hdf.create_group("config").attrs.update(values)
                        load, save = UniDecConfig.read_hdf5, UniDecConfig.write_hdf5

                    config = UniDecConfig()
                    config.agent_mode = "uccd"
                    config.chromsig = 3.0
                    write({**legacy, "cdmsflag": 1})
                    ordinary_cd = UniDecConfig()
                    load(ordinary_cd, str(path))
                    self.assertEqual((ordinary_cd.dtsig, ordinary_cd.chromsig), (2.5, 0.0))
                    load(config, str(path))
                    # Old CD files fill each missing CD value from its legacy key.
                    self.assertEqual((config.zsig, config.cdzsig, config.CDcalmode, config.chromsig),
                                     (5., -0.5, 0, 0.0))
                    self.assertEqual((config.zzsig, config.subtype, config.dtsig), (-0.5, 0, 2.5))

                    write({**canonical, **legacy, "subtype": 2})
                    load(config, str(path))
                    self.assertEqual((config.zsig, config.cdzsig, config.CDcalmode, config.chromsig),
                                     (0., 0., 1, 0.))
                    self.assertEqual((config.zzsig, config.subtype, config.dtsig), (-0.5, 2, 2.5))
                    save(config, str(path))
                    if file_format == "text":
                        keys = {line.split()[0] for line in path.read_text(encoding="utf-8").splitlines()
                                if line.strip()}
                    else:
                        with h5py.File(path, "r") as hdf:
                            keys = set(hdf["config"].attrs)
                    self.assertTrue((canonical.keys() | {"zzsig", "subtype", "dtsig"}) <= keys)
                    self.assertNotIn("csig", keys)

                    # An invalid fallback is reported and skipped without blocking other settings.
                    write({"subtype": 3, "cdmsflag": 1, "numit": 77})
                    output = StringIO()
                    with redirect_stdout(output):
                        load(config, str(path))
                    self.assertIn("Skipping subtype=", output.getvalue())
                    self.assertEqual((config.CDcalmode, config.subtype, config.numit), (1, 3, 77))

                    fresh = UniDecConfig()
                    fresh.agent_mode = "uccd"
                    write({"cdmsflag": 1})
                    load(fresh, str(path))
                    self.assertEqual((fresh.chromsig, fresh.CDcalmode), (0., 0))
                    config.default_decon_params()
                    self.assertEqual((config.zsig, config.cdzsig, config.chromsig, config.CDcalmode),
                                     (0, 1, 0., 0))

    def test_unclassified_axis_keys_round_trip_until_cd_context_is_known(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "unclassified.dat")
            path.write_text("smoothdt 5.5\nsubbufdt 6.5\nsubtype 0\n", encoding="utf-8")
            generic = UniDecConfig()
            generic.config_import(str(path))
            self.assertEqual((generic.smoothz, generic.subbufz), (0, 0))
            self.assertEqual((generic.smoothdt, generic.subbufdt), (5.5, 6.5))
            saved = Path(directory, "saved.dat")
            generic.config_export(str(saved))
            self.assertIn("smoothdt 5.5", saved.read_text(encoding="utf-8"))
            self.assertIn("subbufdt 6.5", saved.read_text(encoding="utf-8"))

            from unidec.modules.CDEng import UniDecCD

            # The CD fallback applies only when the charge-axis key is missing.
            engine = UniDecCD()
            engine.load_config(str(path))
            cd = engine.config
            self.assertEqual((cd.smoothz, cd.subbufz), (5.5, 6.5))
            self.assertEqual((cd.smoothdt, cd.subbufdt), (5.5, 6.5))

            engine = UniDecCD()
            engine.load_config(str(saved))
            self.assertEqual((engine.config.smoothz, engine.config.subbufz), (0, 0))
            self.assertEqual((engine.config.smoothdt, engine.config.subbufdt), (5.5, 6.5))

    def test_text_workflow_settings_keep_duplicate_precedence_and_batch_scope(self):
        with tempfile.TemporaryDirectory(prefix="unidec-text-workflow-") as directory:
            path = Path(directory, "config.dat")
            path.write_text(
                "ubnativeccs 60\nnativeccsub 90\nubnativeccs 0\n"
                "zzsig -0.25\nsubtype 1.0\ncsig 4\n"
                "smoothz 0\nsmoothdt 5\nchromsig 0\ndtsig 2\n"
                "meta_fast 0\nrawflag 3\ncdmsflag 2\n",
                encoding="utf-8",
            )
            for batchflag in (0, 1, 2):
                with self.subTest(batchflag=batchflag):
                    config = UniDecConfig()
                    config.batchflag = batchflag
                    config.rawflag, config.meta_fast = 1, 1
                    config.zzsig, config.subtype = 3, 2
                    config.smoothz, config.chromsig = 8, 9
                    config.nativeccsub = 70

                    output = StringIO()
                    with redirect_stdout(output):
                        config.config_import(str(path))

                    self.assertEqual(config.cdmsflag, 0 if batchflag == 1 else 2)
                    self.assertEqual(output.getvalue(), "")
                    if batchflag == 0:
                        self.assertEqual((config.zzsig, config.subtype), (-0.25, 1))
                        self.assertEqual((config.zsig, config.cdzsig, config.CDcalmode), (4, -0.25, 1))
                        self.assertEqual((config.smoothz, config.chromsig, config.nativeccsub), (0, 0, 90))
                        self.assertEqual((config.rawflag, config.meta_fast), (3, 0))
                    else:
                        self.assertEqual((config.zzsig, config.subtype), (3, 2))
                        self.assertEqual((config.smoothz, config.chromsig, config.nativeccsub), (8, 9, 70))
                        self.assertEqual((config.rawflag, config.meta_fast), (1, 1))

            # The last occurrence of one spelling wins.
            path.write_text("ubnativeccs 60\nubnativeccs 40\n", encoding="utf-8")
            config = UniDecConfig()
            config.config_import(str(path))
            self.assertEqual(config.nativeccsub, 40)

    def test_meta_legacy_raw_flags_and_linflag_in_text_and_hdf5(self):
        cases = (({"rawflag": 0}, (0, 0)), ({"rawflag": 1}, (1, 0)), ({"rawflag": 2}, (0, 1)),
                 ({"rawflag": 3}, (1, 1)), ({"rawflag": 3, "meta_fast": 0}, (1, 0)),
                 ({"meta_fast": 0, "rawflag": 2}, (0, 0)))
        with tempfile.TemporaryDirectory(prefix="unidec-meta-legacy-") as directory:
            for file_format in ("text", "hdf5"):
                for values, expected in cases:
                    with self.subTest(file_format=file_format, values=values):
                        values = {**values, "linflag": 0}
                        if file_format == "text":
                            path = Path(directory, "conf.dat")
                            path.write_text("".join(f"{k} {v}\n" for k, v in values.items()),
                                            encoding="utf-8")
                            load, save = UniDecConfig.config_import, UniDecConfig.config_export
                        else:
                            path = Path(directory, "conf.hdf5")
                            with h5py.File(path, "w") as hdf:
                                hdf.create_group("config").attrs.update(values)
                            load, save = UniDecConfig.read_hdf5, UniDecConfig.write_hdf5
                        config = UniDecConfig()
                        config.agent_mode = "metaunidec"
                        load(config, str(path))
                        self.assertEqual((config.rawflag, config.meta_fast, config.linflag),
                                         (*expected, 2))
                        save(config, str(path))
                        restored = UniDecConfig()
                        load(restored, str(path))
                        self.assertEqual((restored.rawflag, restored.meta_fast, restored.linflag),
                                         (*expected, 2))

            # Other workflows keep their rawflag and linflag meanings.
            Path(directory, "conf.dat").write_text("rawflag 3\nlinflag 0\n", encoding="utf-8")
            config = UniDecConfig()
            config.config_import(str(Path(directory, "conf.dat")))
            self.assertEqual((config.rawflag, config.meta_fast, config.linflag), (3, 0, 0))

    def test_dtsig_only_files_reset_chromsig_and_widths_load_independently(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "legacy.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(dtsig=2.5, metamode=-1, UCtype=0, UClineardecon=1)
            for agent_mode in (None, "unichrom", "uccd"):
                with self.subTest(agent_mode=agent_mode):
                    config = UniDecConfig()
                    config.agent_mode = agent_mode
                    config.chromsig = 3.0
                    config.read_hdf5(str(path))
                    # Old chromatographic projects reopen with chromatographic deconvolution off.
                    self.assertEqual((config.chromsig, config.dtsig), (0.0, 2.5))

            config.chromsig = 1.5
            config.write_hdf5(str(path))
            with h5py.File(path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertEqual((attrs["chromsig"], attrs["dtsig"]), (1.5, 2.5))
                self.assertNotIn("metamode", attrs)

            text = Path(directory, "widths.dat")
            config.config_export(str(text))
            for agent_mode in (None, "unichrom"):
                restored = UniDecConfig()
                restored.agent_mode = agent_mode
                restored.config_import(str(text))
                self.assertEqual((restored.chromsig, restored.dtsig), (1.5, 2.5))
                restored.read_hdf5(str(path))
                self.assertEqual((restored.chromsig, restored.dtsig), (1.5, 2.5))

    def test_managed_output_names_support_short_and_legacy_modes(self):
        with tempfile.TemporaryDirectory(prefix="unidec-names-") as directory:
            config = UniDecConfig()
            config.outfname = str(Path(directory, "sample"))
            config.default_file_names()
            self.assertEqual(config.output_file("mass.txt"), str(Path(directory, "sample_mass.txt")))

            config.outfname = os.path.join(directory, "")
            config.default_file_names(s="")
            self.assertEqual(config.output_file("mass.txt"), str(Path(directory, "mass.txt")))

    def test_text_config_uses_relative_managed_paths_and_preserves_provenance(self):
        with tempfile.TemporaryDirectory(prefix="unidec-relative-config-") as directory:
            run = Path(directory, "sample_unidecfiles")
            run.mkdir()
            source = UniDecConfig()
            source.udir = str(run)
            source.outfname = os.path.join(str(run), "")
            source.default_file_names(s="")
            source.original_file = "sample with spaces.raw"
            source.config_export(source.confname)

            text = Path(source.confname).read_text(encoding="utf-8")
            self.assertIn("input input.dat\n", text)
            self.assertIn("output ./\n", text)
            self.assertIn("original_file sample with spaces.raw\n", text)

            restored = UniDecConfig()
            restored.config_import(source.confname)
            self.assertEqual(restored.original_file, "sample with spaces.raw")

            restored.original_file = "destination.raw"
            restored.config_import(source.confname)
            self.assertEqual(restored.original_file, "destination.raw")

    def test_config_paths_recognize_absolute_paths_from_supported_platforms(self):
        with tempfile.TemporaryDirectory(prefix="unidec-platform-paths-") as directory:
            config_dir = os.path.abspath(directory)
            absolute_paths = (
                r"C:\data\sample.dat",
                r"\\server\share\sample.dat",
                "/var/data/sample.dat",
            )
            for path in absolute_paths:
                with self.subTest(path=path):
                    self.assertEqual(UniDecConfig._resolve_config_path(path, config_dir), path)
                    self.assertEqual(UniDecConfig._path_for_config(path, config_dir), path)

            self.assertEqual(
                UniDecConfig._resolve_config_path("sidecars/sample.dat", config_dir),
                os.path.normpath(os.path.join(config_dir, "sidecars/sample.dat")),
            )

    def test_variable_peak_width_text_sidecar_path_round_trip(self):
        with tempfile.TemporaryDirectory(prefix="unidec-fwhm-config-") as directory:
            path = Path(directory, "config.dat")
            widths = Path(directory, "fwhm.dat")
            np.savetxt(widths, [0.2, 0.3])
            source = UniDecConfig()
            source.variablepw = 1
            source.fwhmfile = str(widths)
            source.config_export(str(path))

            text = path.read_text(encoding="utf-8")
            self.assertIn("variablepw 1\n", text)
            self.assertIn("fwhmfile fwhm.dat\n", text)
            restored = UniDecConfig()
            restored.config_import(str(path))
            self.assertEqual(restored.variablepw, 1)
            self.assertEqual(Path(restored.fwhmfile), widths)

            # A missing enabled sidecar skips its switch and keeps the prior value.
            widths.unlink()
            missing = UniDecConfig()
            output = StringIO()
            with redirect_stdout(output):
                missing.config_import(str(path))
            self.assertEqual(missing.variablepw, 0)
            self.assertIn("fwhmfile", output.getvalue())

            source.variablepw = 0
            source.config_export(str(path))
            text = path.read_text(encoding="utf-8")
            self.assertIn("variablepw 0\n", text)
            self.assertNotIn("fwhmfile", text)

    def test_data_hdf5_round_trips_fwhm_dataset(self):
        with tempfile.TemporaryDirectory(prefix="unidec-fwhm-hdf-") as directory:
            path = Path(directory, "data.hdf5")
            source = DataContainer()
            source.data2 = np.array([[100.0, 1.0], [101.0, 0.5]])
            source.fwhmlist = np.array([0.2, 0.3])
            source.write_hdf5(str(path))

            with h5py.File(path, "r") as hdf:
                np.testing.assert_array_equal(hdf["ms_data/fwhm"], source.fwhmlist)

            restored = DataContainer()
            restored.read_hdf5(str(path))
            np.testing.assert_array_equal(restored.fwhmlist, source.fwhmlist)

    def test_hdf5_preserves_doubledec_smash_and_source_provenance(self):
        with tempfile.TemporaryDirectory(prefix="unidec-hdf-sidecars-") as directory:
            root = Path(directory)
            path = root / "config.hdf5"
            kernel_path = root / "kernel.txt"
            kernel = np.array([[-1.0, 0.25], [0.0, 1.0], [1.0, 0.25]])
            smashlist = np.array([[100.0, 110.0], [200.0, 205.0]])
            np.savetxt(kernel_path, kernel)

            source = UniDecConfig()
            source.outfname = str(root / "source")
            source.default_file_names()
            source.doubledec = True
            source.kernel = str(kernel_path)
            source.smashflag = 1
            source.smashlist = smashlist
            source.original_file = "sample.raw"
            source.write_hdf5(str(path))

            with h5py.File(path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertTrue(bool(attrs["doubledec"]))
                self.assertEqual(attrs["smashflag"], 1)
                self.assertEqual(attrs["original_file"], "sample.raw")
                np.testing.assert_array_equal(hdf["config/doubledec_kernel"], kernel)
                np.testing.assert_array_equal(hdf["config/smashlist"], smashlist)

            restored = UniDecConfig()
            restored.outfname = str(root / "restored")
            restored.default_file_names()
            restored.read_hdf5(str(path))
            self.assertTrue(restored.doubledec)
            self.assertEqual(restored.smashflag, 1)
            self.assertEqual(restored.original_file, "sample.raw")
            np.testing.assert_array_equal(restored.kerneldata, kernel)
            np.testing.assert_array_equal(restored.smashlist, smashlist)

            materialized = Path(restored.materialize_doubledec_kernel())
            self.assertEqual(materialized, root / "restored_doubledec_kernel.txt")
            np.testing.assert_array_equal(np.loadtxt(materialized), kernel)

            source.doubledec = False
            source.kernel = ""
            source.kerneldata = np.array([])
            source.smashflag = 0
            source.smashlist = np.array([])
            source.write_hdf5(str(path))
            with h5py.File(path, "r") as hdf:
                self.assertNotIn("doubledec_kernel", hdf["config"])
                self.assertNotIn("smashlist", hdf["config"])
                self.assertFalse(bool(hdf["config"].attrs["doubledec"]))
                self.assertEqual(hdf["config"].attrs["smashflag"], 0)

    def test_text_config_uses_exact_parameter_keys(self):
        with tempfile.TemporaryDirectory(prefix="unidec-exact-config-") as directory:
            path = Path(directory, "config.dat")
            path.write_text(
                "numit_extra 1\n"
                "startz_suffix 20\n"
                "aggressive_mode 2\n"
                "peakthresh 0.25\n",
                encoding="utf-8",
            )

            restored = UniDecConfig()
            restored.config_import(str(path))

            self.assertEqual(restored.numit, 100)
            self.assertEqual(restored.startz, 1)
            self.assertEqual(restored.aggressiveflag, 0)
            self.assertEqual(restored.peakthresh, 0.25)

    def test_text_charge_range_prefers_endz_and_accepts_legacy_numz(self):
        with tempfile.TemporaryDirectory(prefix="unidec-charge-config-") as directory:
            path = Path(directory, "config.dat")
            path.write_text("startz 5\nnumz 100\nendz 12\n", encoding="utf-8")
            restored = UniDecConfig()
            restored.config_import(str(path))
            self.assertEqual(restored.startz, 5)
            self.assertEqual(restored.endz, 12)
            self.assertFalse(hasattr(restored, "numz"))

            path.write_text("startz 5\nnumz 8\n", encoding="utf-8")
            legacy = UniDecConfig()
            legacy.config_import(str(path))
            self.assertEqual(legacy.endz, 12)
            legacy.config_export(str(path))
            text = path.read_text(encoding="utf-8")
            self.assertIn("endz 12\n", text)
            self.assertNotIn("numz", text)

            hdf_path = Path(directory, "config.hdf5")
            with h5py.File(hdf_path, "w") as hdf:
                hdf.create_group("config").attrs.update(startz=5, numz=8)
            legacy.write_hdf5(str(hdf_path))
            with h5py.File(hdf_path, "r") as hdf:
                self.assertNotIn("numz", hdf["config"].attrs)

    def test_text_scalar_import_preserves_legacy_conversions_and_batch_scope(self):
        with tempfile.TemporaryDirectory(prefix="unidec-text-scalar-") as directory:
            path = Path(directory, "conf.dat")
            path.write_text(
                "imflag 1\ncdmsflag 1\nminmz 325.25\nmaxmz 1500\n"
                "mindt 1.5\nmaxdt 9.0\n"
                "baselineflag 1.0\nsubbuff -12.5\n"
                "doubledec 1\nzpsfn 2\nnumit 75\nendz 20\n",
                encoding="utf-8",
            )

            for batchflag in (0, 1, 2):
                with self.subTest(batchflag=batchflag):
                    config = UniDecConfig()
                    config.batchflag = batchflag
                    config.baselineflag = 0
                    config.subtype = 1
                    output = StringIO()
                    with redirect_stdout(output):
                        config.config_import(str(path))

                    if batchflag == 1:
                        self.assertEqual((config.imflag, config.cdmsflag, config.minmz, config.maxmz),
                                         (0, 0, None, None))
                        self.assertEqual((config.mindt, config.maxdt), (None, None))
                    else:
                        self.assertEqual((config.imflag, config.cdmsflag, config.minmz, config.maxmz),
                                         (1, 1, 325.25, 1500.0))
                        self.assertEqual((config.mindt, config.maxdt), (1.5, 9.0))
                    # An enabled switch without its kernel file is reported and skipped.
                    self.assertIs(config.doubledec, False)
                    if batchflag == 0:
                        self.assertEqual(output.getvalue(), "Skipping kernel='': no file named\n")
                        self.assertEqual((config.baselineflag, config.subbuff, config.subtype),
                                         (1.0, 12.5, 2))
                        self.assertEqual((config.psfunz, config.numit, config.endz), (2, 75, 20))
                        # An explicit subtype wins over the negative-subbuff legacy encoding.
                        explicit = Path(directory, "explicit.dat")
                        explicit.write_text("subtype 0\nsubbuff -12.5\n", encoding="utf-8")
                        config.config_import(str(explicit))
                        self.assertEqual((config.subbuff, config.subtype), (12.5, 0))
                    else:
                        self.assertEqual((config.baselineflag, config.subbuff, config.subtype),
                                         (0, 0, 1))
                        self.assertEqual((config.psfunz, config.numit, config.endz), (0, 100, 50))

    def test_text_config_restores_explicit_relative_sidecar_paths(self):
        with tempfile.TemporaryDirectory(prefix="unidec-sidecar-config-") as directory:
            root = Path(directory)
            sidecars = root / "sidecars"
            sidecars.mkdir()
            masses = sidecars / "custom_masses.dat"
            assignments = sidecars / "custom_manual.dat"
            kernel = sidecars / "custom_kernel.dat"
            np.savetxt(masses, [100.0, 200.0])
            np.savetxt(assignments, [[100.0, 5.0, 1.0]])
            np.savetxt(kernel, [[-1.0, 0.5], [0.0, 1.0], [1.0, 0.5]])
            path = root / "config.dat"
            path.write_text(
                "mfile sidecars/custom_masses.dat\n"
                "manualfile sidecars/custom_manual.dat\n"
                "kernel sidecars/custom_kernel.dat\n",
                encoding="utf-8",
            )

            restored = UniDecConfig()
            restored.config_import(str(path))
            self.assertEqual(Path(restored.mfile), masses)
            self.assertEqual(Path(restored.manualfile), assignments)
            self.assertEqual(Path(restored.kernel), kernel)
            np.testing.assert_array_equal(restored.masslist, [100.0, 200.0])
            np.testing.assert_array_equal(restored.manuallist, [[100.0, 5.0, 1.0]])

    def test_text_config_sidecar_shapes_and_missing_defaults_by_batch(self):
        cases = ((0, 0, 0, 3, 2), (0, 0, 1, 3, 4), (0, 1, 0, 5, 4), (2, 1, 0, 5, 4), (1, 0, 0, 3, 2))
        for batchflag, imflag, cdmsflag, manual_columns, smash_columns in cases:
            with self.subTest(batchflag=batchflag, imflag=imflag, cdmsflag=cdmsflag):
                with tempfile.TemporaryDirectory(prefix="unidec-sidecar-shapes-") as directory:
                    root = Path(directory)
                    path = root / "config.dat"
                    # A saved config names enabled mass lists and derives managed sidecar paths.
                    path.write_text(f"version 1\nimflag {imflag}\ncdmsflag {cdmsflag}\n"
                                    "mfileflag 1\nmanualfileflag 1\nsmashflag 0\n"
                                    "mfile mfile.dat\nmanualfile manualfile.dat\n", encoding="utf-8")

                    config = UniDecConfig()
                    config.batchflag = batchflag
                    manual = np.arange(manual_columns, dtype=float).reshape(1, manual_columns)
                    smash = np.arange(smash_columns, dtype=float).reshape(1, smash_columns)
                    sidecars = {
                        "mfile": ("masslist", "100\n", [100.0]),
                        "ofile": ("oligomerlist", "0 100 1 4 My oligomer\n", [["0", "100", "1", "4", "My oligomer"]]),
                        "manualfile": ("manuallist", " ".join(map(str, manual[0])) + "\n", manual),
                        "smashfile": ("smashlist", " ".join(map(str, smash[0])) + "\n", smash),
                    }
                    previous = np.array([-1.0])
                    for field, (attribute, contents, _) in sidecars.items():
                        sidecar = root / f"{field}.dat"
                        sidecar.write_text(contents, encoding="utf-8")
                        setattr(config, field, str(sidecar))
                        setattr(config, attribute, previous)

                    config.config_import(str(path))
                    for field, (attribute, _, expected) in sidecars.items():
                        # Batch imports keep every list from the active settings.
                        if batchflag:
                            self.assertIs(getattr(config, attribute), previous)
                        else:
                            np.testing.assert_array_equal(getattr(config, attribute), expected)
                        (root / f"{field}.dat").unlink()

                    output = StringIO()
                    with redirect_stdout(output):
                        config.config_import(str(path))
                    for field, (attribute, _, expected) in sidecars.items():
                        value = getattr(config, attribute)
                        if batchflag:
                            self.assertIs(value, previous)
                        elif field in ("mfile", "manualfile"):
                            # A missing enabled sidecar keeps its prior list and switch.
                            np.testing.assert_array_equal(value, expected)
                            self.assertIn(field, output.getvalue())
                        else:
                            # A missing managed sidecar means the saved list was cleared.
                            self.assertEqual(value.shape, (0,))
                            self.assertEqual(value.dtype, np.dtype(float))
                    if not batchflag:
                        self.assertEqual((config.mfileflag, config.manualfileflag), (1, 1))


    def test_new_run_uses_short_names_and_versioned_npz_cache(self):
        with tempfile.TemporaryDirectory(prefix="unidec-short-run-") as directory:
            spectrum = Path(directory, "sample.txt")
            np.savetxt(spectrum, [[500.0, 1.0], [501.0, 2.0], [502.0, 1.0]])

            engine = UniDec(ignore_args=True, silent=True)
            engine.open_file(spectrum.name, directory, silent=True)
            output = Path(directory, "sample_unidecfiles")

            self.assertEqual(Path(engine.config.confname), output / "conf.dat")
            self.assertEqual(Path(engine.config.infname), output / "input.dat")
            self.assertFalse((output / "sample_conf.dat").exists())
            with np.load(output / "rawdata.npz", allow_pickle=False) as cache:
                np.testing.assert_allclose(cache["data"], engine.data.rawdata)
                self.assertEqual(int(cache["unidec_rawdata_version"]), 1)
                self.assertEqual(str(cache["mode"]), "ms")
                self.assertEqual(str(cache["original_file"]), spectrum.name)

            restored = UniDec(ignore_args=True, silent=True)
            restored.open_file("rawdata.npz", str(output), silent=True)
            self.assertEqual(restored.config.original_file, spectrum.name)
            np.testing.assert_allclose(restored.data.rawdata, engine.data.rawdata)

            (output / "rawdata.npz").write_bytes(b"truncated")
            repaired = UniDec(ignore_args=True, silent=True)
            repaired.open_file(spectrum.name, directory, silent=True)
            with np.load(output / "rawdata.npz", allow_pickle=False) as cache:
                np.testing.assert_allclose(cache["data"], engine.data.rawdata)

    def test_mismatched_raw_cache_is_regenerated_from_active_source(self):
        with tempfile.TemporaryDirectory(prefix="unidec-cache-mismatch-") as directory:
            spectrum = Path(directory, "sample.txt")
            source_data = np.array([[500.0, 1.0], [501.0, 2.0], [502.0, 1.0]])
            np.savetxt(spectrum, source_data)

            engine = UniDec(ignore_args=True, silent=True)
            engine.open_file(spectrum.name, directory, silent=True)
            cache_path = Path(directory, "sample_unidecfiles", "rawdata.npz")

            for mode, original_file in (("imms", spectrum.name), ("ms", "other.raw")):
                with self.subTest(mode=mode, original_file=original_file):
                    np.savez_compressed(
                        cache_path,
                        data=np.array([[900.0, 9.0], [901.0, 8.0]]),
                        unidec_rawdata_version=np.array(1),
                        mode=np.array(mode),
                        original_file=np.array(original_file),
                    )
                    restored = UniDec(ignore_args=True, silent=True)
                    restored.open_file(spectrum.name, directory, silent=True)
                    with np.load(cache_path, allow_pickle=False) as cache:
                        self.assertEqual(str(cache["mode"]), "ms")
                        self.assertEqual(str(cache["original_file"]), spectrum.name)
                        np.testing.assert_allclose(cache["data"], source_data)

    def test_imms_managed_cache_round_trip_preserves_mode_and_provenance(self):
        with tempfile.TemporaryDirectory(prefix="unidec-imms-cache-") as directory:
            cache_path = Path(directory, "rawdata.npz")
            sparse_data = np.array([
                [100.0, 1.0, 1.0],
                [100.0, 2.0, 2.0],
                [101.0, 1.0, 3.0],
                [101.0, 2.0, 4.0],
            ])
            np.savez_compressed(
                cache_path,
                data=sparse_data,
                unidec_rawdata_version=np.array(1),
                mode=np.array("imms"),
                original_file=np.array("sample.raw"),
            )

            engine = UniDecIM(ignore_args=True, silent=True)
            engine.open_file(cache_path.name, directory, silent=True)

            self.assertEqual(engine.config.original_file, "sample.raw")
            np.testing.assert_allclose(engine.data.rawdata3, sparse_data)

    # Literal expected types, independent of the registry.
    round_trip_values = {
        "startz": (7, int), "endz": (42, int), "mzbins": (0.25, float), "massbins": (2.0, float),
        "rawflag": (1, int), "aggressiveflag": (2, int), "separation": (0.125, float),
        "detectoreffva": (3.5, float), "cmap": ("viridis", str), "doubledec": (False, bool),
        "minmz": (None, None), "maxmz": (1500.5, float), "integratelb": (-1.0, float),
        "integrateub": (None, None), "mindt": (None, None), "maxdt": (8.0, float),
        "time_start": (2.0, float), "time_end": (None, None), "time_window": (2.5, float),
        "tcal3": (-1.0, float), "tcal4": (0.0, float), "tnaught": (0.5, float),
        "nativeccslb": (-150.0, float), "HToutputlb": (2.2, float), "HTcycletime": (3.0, float),
        "CDiitflag": (True, bool), "calc_unichrom_scores": (True, bool), "htbit": ("5S4", str),
        "meta_fast": (1, int), "centroided": (2, int), "verbose": (1, int), "chromsig": (1.5, float),
        "dtsig": (2.5, float), "zzsig": (2.0, float), "cdzsig": (-0.5, float), "subtype": (1, int),
        "CDcalmode": (0, int), "smoothz": (3.0, float), "smoothdt": (4.0, float),
    }
    isodec_round_trip_values = {
        "peakwindow": (42.0, float), "adductmass": (22.5, float), "minusoneaszero": (0, int),
        "write_msalign": (1, int), "analyte_type": ("Protein", str), "avgpeakmasses": (1, int),
    }

    def assert_round_trip_values(self, config):
        for owner, expected in ((config, self.round_trip_values),
                                (config.idconfig, self.isodec_round_trip_values)):
            for name, (value, dtype) in expected.items():
                actual = getattr(owner, name)
                self.assertEqual(actual, value, name)
                if dtype is not None:
                    self.assertIs(type(actual), dtype, name)

    def test_text_and_hdf5_round_trip_in_both_orders(self):
        with tempfile.TemporaryDirectory(prefix="unidec-config-") as directory:
            for order in (("dat", "hdf5"), ("hdf5", "dat")):
                with self.subTest(order=order):
                    source = UniDecConfig()
                    source.outfname = str(Path(directory, "source"))
                    source.default_file_names()
                    for name, (value, _) in self.round_trip_values.items():
                        setattr(source, name, value)
                    for name, (value, _) in self.isodec_round_trip_values.items():
                        setattr(source.idconfig, name, value)
                    self.assert_round_trip_values(source)

                    config = source
                    for extension in order:
                        path = Path(directory, f"config.{extension}")
                        if extension == "dat":
                            config.config_export(str(path))
                        else:
                            config.write_hdf5(str(path))
                        config = UniDecConfig()
                        config.outfname = str(Path(directory, "restored"))
                        config.default_file_names()
                        config.minmz = 10.0
                        if extension == "dat":
                            config.config_import(str(path))
                        else:
                            config.read_hdf5(str(path))
                        self.assert_round_trip_values(config)
                        self.assertEqual(config.adductmass, 1.007276467)

    def test_hdf5_names_types_datasets_and_missing_optional_fallbacks(self):
        with tempfile.TemporaryDirectory(prefix="unidec-hdf-contract-") as directory:
            path = Path(directory, "config.hdf5")
            source = UniDecConfig()
            source.startz = 7
            source.dtsig = 2.5
            source.zerolog = -9.5
            source.aggressiveflag = 2
            source.separation = 0.125
            source.variablepw = 1
            source.minratio = 0.2
            source.masslist = np.array([100.0, 200.0])
            source.manuallist = np.array([[100.0, 5.0, 1.0]])
            source.oligomerlist = [["0", "1", "2", "sample"]]
            source.ofile = str(Path(directory, "oligomers.dat"))
            source.write_hdf5(str(path))

            with h5py.File(path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertEqual(attrs["startz"], 7)
                self.assertEqual(attrs["dtsig"], 2.5)
                self.assertEqual(attrs["zerolog"], -9.5)
                self.assertEqual(attrs["aggressiveflag"], 2)
                self.assertNotIn("aggressive", attrs)
                self.assertEqual(attrs["plotsep"], 0.125)
                self.assertEqual(attrs["variablepw"], 1)
                self.assertEqual(attrs["minratio"], 0.2)
                self.assertTrue(np.issubdtype(type(attrs["startz"]), np.integer))
                np.testing.assert_array_equal(hdf["config/masslist"], [100.0, 200.0])
                self.assertEqual(hdf["config/manuallist"].shape, (1, 3))
                oligomers = hdf["config/oligomerlist"]
                self.assertEqual(oligomers.dtype.kind, "S")
                np.testing.assert_array_equal(oligomers[:], [[b"0", b"1", b"2", b"sample"]])
            restored = UniDecConfig()
            restored.read_hdf5(str(path))
            np.testing.assert_array_equal(restored.oligomerlist, source.oligomerlist)
            # HDF5 projects keep oligomers in the dataset, not in a text sidecar.
            self.assertFalse(Path(source.ofile).exists())

            legacy = Path(directory, "legacy.hdf5")
            with h5py.File(legacy, "w") as hdf:
                attrs = hdf.create_group("config").attrs
                attrs["startz"] = 9
                attrs["aggressive"] = 1
                attrs["separation"] = 0.5
                attrs["zpsfn"] = 2
            restored = UniDecConfig()
            default_dtsig = restored.dtsig
            default_suppression = restored.suppression_topn
            default_rescale_newblur = restored.rescale_newblur
            restored.read_hdf5(str(legacy))
            self.assertEqual(restored.startz, 9)
            self.assertEqual(restored.aggressiveflag, 1)
            self.assertEqual(restored.separation, 0.5)
            self.assertEqual(restored.psfunz, 2)
            self.assertEqual(restored.dtsig, default_dtsig)
            self.assertEqual(restored.suppression_topn, default_suppression)
            self.assertEqual(restored.rescale_newblur, default_rescale_newblur)

            mixed = Path(directory, "mixed-aliases.hdf5")
            with h5py.File(mixed, "w") as hdf:
                attrs = hdf.create_group("config").attrs
                attrs["aggressive"] = 2
                attrs["aggressiveflag"] = 1
                attrs["plotsep"] = 0.25
                attrs["separation"] = 0.5
                attrs["psfunz"] = 1
                attrs["zpsfn"] = 2
            restored.read_hdf5(str(mixed))
            self.assertEqual(restored.aggressiveflag, 1)
            self.assertEqual(restored.separation, 0.25)
            self.assertEqual(restored.psfunz, 1)
            restored.write_hdf5(str(mixed))
            with h5py.File(mixed, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertEqual((attrs["psfunz"], attrs["aggressiveflag"]), (1, 1))
                self.assertFalse({"zpsfn", "aggressive", "separation"} & set(attrs))

    def test_malformed_canonical_value_is_skipped_even_with_valid_alias(self):
        with tempfile.TemporaryDirectory(prefix="unidec-malformed-canonical-") as directory:
            path = Path(directory, "config.hdf5")
            with h5py.File(path, "w") as hdf:
                attrs = hdf.create_group("config").attrs
                attrs["psfunz"] = np.array([], dtype=int)
                attrs["zpsfn"] = np.array([2], dtype=int)
                attrs["startz"] = np.array([], dtype=int)
                attrs["numit"] = 75

            restored = UniDecConfig()
            restored.startz, restored.psfunz = 7, 1
            output = StringIO()
            with redirect_stdout(output):
                restored.read_hdf5(str(path))
            self.assertEqual((restored.psfunz, restored.startz, restored.numit), (1, 7, 75))
            self.assertIn("psfunz", output.getvalue())
            self.assertIn("startz", output.getvalue())

            text = Path(directory, "conf.dat")
            for lines in ("psfunz bad\nzpsfn 2\n", "zpsfn 2\npsfunz bad\n"):
                with self.subTest(lines=lines):
                    text.write_text(lines + "numit 80\n", encoding="utf-8")
                    output = StringIO()
                    with redirect_stdout(output):
                        restored.config_import(str(text))
                    self.assertEqual((restored.psfunz, restored.numit), (1, 80))
                    self.assertIn("psfunz='bad'", output.getvalue())

    def test_text_import_reads_legacy_peak_shape_and_automatic_bounds(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "conf.dat")
            for settings, expected in (
                ("zpsfn 2", 2),
                ("zpsfn 2\npsfunz 1", 1),
                ("psfunz 1\nzpsfn 2", 1),
            ):
                with self.subTest(settings=settings):
                    path.write_text(f"psfun 0\n{settings}\nminmz -1\nmaxmz 500.25\n",
                                    encoding="ascii")
                    config = UniDecConfig()
                    config.config_import(str(path))
                    self.assertEqual((config.psfun, config.psfunz), (0, expected))
                    self.assertIsNone(config.minmz)
                    self.assertIs(type(config.maxmz), float)
                    self.assertEqual(config.maxmz, 500.25)

    def test_hdf5_invalid_mz_bounds_keep_prior_values(self):
        with tempfile.TemporaryDirectory(prefix="unidec-hdf-mz-bounds-") as directory:
            path = Path(directory, "config.hdf5")
            source = UniDecConfig()
            source.maxmz = 900.0
            with h5py.File(path, "w") as hdf:
                attrs = hdf.create_group("config").attrs
                attrs["minmz"] = "invalid lower bound"
                attrs["maxmz"] = "invalid upper bound"
            with redirect_stdout(StringIO()):
                source.read_hdf5(str(path))
            self.assertEqual((source.minmz, source.maxmz), (None, 900.0))
            source.write_hdf5(str(path))

            with h5py.File(path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertNotIn("minmz", attrs)
                self.assertEqual(attrs["maxmz"], 900.0)
                self.assertTrue(np.issubdtype(type(attrs["maxmz"]), np.floating))

    def test_optional_bounds_round_trip_each_combination(self):
        pairs = (("minmz", "maxmz", 100.0, 900.0), ("mindt", "maxdt", 1.5, 9.0),
                 ("time_start", "time_end", 2.0, 14.0), ("integratelb", "integrateub", -3.0, 4.0))
        with tempfile.TemporaryDirectory(prefix="unidec-optional-bounds-") as directory:
            for lower, upper, low, high in pairs:
                for values in ((low, None), (None, high), (low, high), (None, None)):
                    for extension in ("dat", "hdf5"):
                        with self.subTest(lower=lower, values=values, extension=extension):
                            path = Path(directory, f"bounds.{extension}")
                            source = UniDecConfig()
                            setattr(source, lower, values[0])
                            setattr(source, upper, values[1])
                            restored = UniDecConfig()
                            setattr(restored, lower, low / 2)
                            setattr(restored, upper, high * 2)
                            if extension == "dat":
                                source.config_export(str(path))
                                text = path.read_text(encoding="utf-8")
                                restored.config_import(str(path))
                            else:
                                if path.exists():
                                    path.unlink()
                                with h5py.File(path, "w") as hdf:
                                    hdf.create_group("config").attrs.update({lower: low / 3, upper: high * 3})
                                source.write_hdf5(str(path))
                                with h5py.File(path, "r") as hdf:
                                    keys = set(hdf["config"].attrs)
                                text = "".join(f"{key} \n" for key in keys)
                                restored.read_hdf5(str(path))
                            for name, value in zip((lower, upper), values):
                                self.assertEqual(f"\n{name} " in "\n" + text, value is not None)
                                self.assertEqual(getattr(restored, name), value)

    def test_calibration_coefficients_save_as_floats_and_keep_minus_one(self):
        with tempfile.TemporaryDirectory(prefix="unidec-hdf-optionals-") as directory:
            path = Path(directory, "config.hdf5")
            text_path = Path(directory, "conf.dat")
            source = UniDecConfig()
            source.tcal3 = -1.0
            source.tcal4 = 0.0
            source.massbins = 10
            source.peakwindow = 500
            before = source.get_dict()
            source.write_hdf5(str(path))
            source.config_export(str(text_path))
            lines = text_path.read_text(encoding="utf-8").splitlines()
            self.assertIn("tcal3 -1.0", lines)
            self.assertIn("tcal4 0.0", lines)
            self.assertEqual(source.get_dict(), before)
            with h5py.File(path, "r") as hdf:
                attrs = hdf["config"].attrs
                self.assertEqual((attrs["tcal3"], attrs["tcal4"]), (-1.0, 0.0))
                for key in ("tcal3", "tcal4", "massbins", "peakwindow"):
                    self.assertTrue(np.issubdtype(type(attrs[key]), np.floating), key)

            for load, file in ((UniDecConfig.config_import, text_path), (UniDecConfig.read_hdf5, path)):
                restored = UniDecConfig()
                restored.tcal3 = 5.0
                load(restored, str(file))
                self.assertEqual((restored.tcal3, restored.tcal4), (-1.0, 0.0))

            # Legacy text keeps -1 and fills a missing coefficient with zero.
            text_path.write_text("tcal3 -1\n", encoding="utf-8")
            restored = UniDecConfig()
            restored.config_import(str(text_path))
            self.assertEqual((restored.tcal3, restored.tcal4), (-1.0, 0.0))

    def test_calibration_alias_order_and_reset_scope(self):
        with tempfile.TemporaryDirectory(prefix="unidec-im-calibration-") as directory:
            path = Path(directory, "conf.dat")
            config = UniDecConfig()
            # The canonical value wins regardless of order, including zero.
            for tokens, expected in (("tnaught 2\nto 3\n", 2), ("to 3\ntnaught 2\n", 2),
                                     ("to 3\n", 3), ("to 3\ntnaught 0\n", 0)):
                with self.subTest(tokens=tokens):
                    path.write_text(tokens + "temp 30\ntcal1 0.2\n", encoding="utf-8")
                    config.config_import(str(path))
                    config.nativeccsub = 500
                    config.default_decon_params()
                    self.assertEqual((config.tnaught, config.temp, config.tcal1), (expected, 30, 0.2))
                    self.assertEqual(config.nativeccsub, 20000)
            config.config_export(str(path))
            text = path.read_text(encoding="utf-8")
            self.assertIn("tnaught 0.0\n", text)
            self.assertNotIn("\nto ", text)
            config.initialize()
            self.assertEqual((config.tnaught, config.temp, config.tcal1), (0, 25, 0.3293))

    def test_workflow_scalars_preserve_legacy_types(self):
        with tempfile.TemporaryDirectory(prefix="unidec-workflow-types-") as directory:
            text_path = Path(directory, "conf.dat")
            hdf_path = Path(directory, "config.hdf5")
            text_path.write_text("centroided 2\nverbose -1\nCDiitflag 1\n", encoding="utf-8")
            config = UniDecConfig()
            config.config_import(str(text_path))
            self.assertEqual((config.centroided, config.verbose), (2, -1))
            self.assertEqual(config.CDScanCompress, 0)
            config.CDScanCompress = 3
            config.initialize()
            self.assertIs(config.CDiitflag, True)
            self.assertEqual(config.CDScanCompress, 0)
            config.config_export(str(text_path))
            lines = text_path.read_text(encoding="utf-8").splitlines()
            self.assertIn("centroided 2", lines)
            self.assertIn("verbose -1", lines)
            self.assertIn("CDiitflag 1", lines)

            config.sw_scan_offset = 2.5
            config.write_hdf5(str(hdf_path))
            with h5py.File(hdf_path, "a") as hdf:
                attrs = hdf["config"].attrs
                for key in ("temp", "exwindow", "sw_scan_offset", "time_window", "scan_window"):
                    self.assertIsInstance(attrs[key], np.floating, key)
                for key in ("centroided", "verbose", "UCtype", "UClineardecon"):
                    self.assertIsInstance(attrs[key], np.integer, key)
                self.assertEqual((attrs["centroided"], attrs["verbose"]), (2, -1))
                self.assertEqual(attrs["sw_scan_offset"], 2.5)
                self.assertIsInstance(attrs["calc_unichrom_scores"], np.bool_)
                attrs["calc_unichrom_scores"] = 2
            restored = UniDecConfig()
            with redirect_stdout(StringIO()):
                restored.read_hdf5(str(hdf_path))
            self.assertIs(restored.calc_unichrom_scores, False)
            self.assertEqual((restored.centroided, restored.verbose), (2, -1))
            self.assertEqual(restored.sw_scan_offset, 2.5)

    def test_automatic_integration_bounds_round_trip_and_accept_legacy_pair(self):
        with tempfile.TemporaryDirectory(prefix="unidec-integration-bounds-") as directory:
            root = Path(directory)
            text_path = root / "config.dat"
            source = UniDecConfig()
            source.integratelb = None
            source.integrateub = None
            source.config_export(str(text_path))

            text = text_path.read_text(encoding="utf-8")
            self.assertNotIn("integratelb", text)
            self.assertNotIn("integrateub", text)
            restored = UniDecConfig()
            restored.integratelb = 10.0
            restored.integrateub = 20.0
            restored.config_import(str(text_path))
            self.assertIsNone(restored.integratelb)
            self.assertIsNone(restored.integrateub)

            legacy_path = root / "legacy.dat"
            for lines, expected in (("integratelb -1\nintegrateub -1\n", (None, None)),
                                    ("integratelb auto\nintegrateub auto\n", (None, None)),
                                    ("integratelb -1\nintegrateub 5\n", (-1.0, 5.0)),
                                    ("integratelb 0\nintegrateub 0\n", (0.0, 0.0))):
                with self.subTest(lines=lines):
                    legacy_path.write_text(text + lines, encoding="utf-8")
                    restored.config_import(str(legacy_path))
                    self.assertEqual((restored.integratelb, restored.integrateub), expected)
            self.assertIsNone(restored.resolved_integration_bounds())
            restored.peakwindow = 50
            restored.integratelb, restored.integrateub = None, 5.0
            self.assertEqual(restored.resolved_integration_bounds(), (-50.0, 5.0))

    def test_hdf5_automatic_bounds_remove_stale_values_and_accept_legacy_pair(self):
        with tempfile.TemporaryDirectory(prefix="unidec-integration-hdf5-") as directory:
            path = Path(directory, "config.hdf5")
            source = UniDecConfig()
            source.integratelb = -2.0
            source.integrateub = 3.0
            source.write_hdf5(str(path))
            source.integratelb = None
            source.integrateub = None
            source.write_hdf5(str(path))

            with h5py.File(path, "r+") as hdf:
                attrs = hdf["config"].attrs
                self.assertNotIn("integratelb", attrs)
                self.assertNotIn("integrateub", attrs)
                attrs["integratelb"] = -1.0
                attrs["integrateub"] = -1.0

            restored = UniDecConfig()
            restored.integratelb = 10.0
            restored.integrateub = 20.0
            restored.read_hdf5(str(path))
            self.assertIsNone(restored.integratelb)
            self.assertIsNone(restored.integrateub)

    def test_project_rewrite_keeps_cleared_values_and_follows_moved_file(self):
        with tempfile.TemporaryDirectory(prefix="unidec-project-move-") as directory:
            first, second = Path(directory, "first"), Path(directory, "second")
            first.mkdir()
            second.mkdir()
            path = first / "project.hdf5"
            with h5py.File(path, "w") as hdf:
                hdf.create_dataset("ms_data/raw_data", data=np.ones((3, 2)))
                hdf.create_dataset("notes", data=np.arange(3))
                group = hdf.create_group("config")
                group.attrs["user_note"] = "keep"
                group.create_dataset("user_table", data=np.arange(4))

            config = UniDecConfig()
            config.read_hdf5(str(path), project=True)
            config.minmz, config.maxmz = 500.0, 2500.0
            config.masslist = np.array([1000.0, 2000.0])
            config.mfileflag = 1
            config.write_hdf5(str(path))

            # Clear a bound and a list, and switch workflow on rewrite.
            config.minmz = None
            config.masslist = np.array([])
            config.mfileflag = 0
            config.cdmsflag = 1
            config.write_hdf5(str(path))
            moved = Path(second / "project.hdf5")
            path.rename(moved)

            reopened = UniDecConfig()
            reopened.minmz = 100.0
            reopened.masslist = np.array([5.0])
            reopened.read_hdf5(str(moved), project=True)
            self.assertEqual((reopened.minmz, reopened.maxmz, reopened.cdmsflag), (None, 2500.0, 1))
            self.assertEqual(reopened.masslist.shape, (0,))
            self.assertEqual(Path(reopened.hdf_file), moved)
            self.assertEqual(Path(reopened.udir), second / "project_unidecfiles")
            self.assertTrue(Path(reopened.outfname).is_relative_to(second))
            self.assertNotIn("user_note", reopened.get_dict())
            with h5py.File(moved, "r") as hdf:
                group = hdf["config"]
                self.assertFalse({"minmz", "masslist", "input", "output"} & set(group.keys()) | (
                    {"minmz"} & set(group.attrs)))
                self.assertEqual(group.attrs["user_note"], "keep")
                np.testing.assert_array_equal(group["user_table"], np.arange(4))
                np.testing.assert_array_equal(hdf["notes"], np.arange(3))
                self.assertEqual(hdf["ms_data/raw_data"].shape, (3, 2))
                self.assertEqual(group.attrs["cdmsflag"], 1)

    def write_settings(self, path, values):
        if path.suffix == ".dat":
            path.write_text("".join(f"{key} {value}\n" for key, value in values.items()), encoding="utf-8")
            return UniDecConfig.config_import
        with h5py.File(path, "w") as hdf:
            group = hdf.create_group("config")
            for key, value in values.items():
                if key == "masslist":
                    group.create_dataset(key, data=value)
                elif key != "mfile":
                    group.attrs[key] = value
        return UniDecConfig.read_hdf5

    def populated_im_config(self, directory):
        config = UniDecConfig()
        config.imflag, config.twaveflag, config.tcal1, config.tcal2 = 1, 1, 0.3, 0.5
        config.minmz, config.maxmz = 200.0, 800.0
        config.numit = 50
        config.masslist = np.array([1000.0])
        config.mfileflag = 0
        config.outfname = str(Path(directory, "live"))
        config.default_file_names()
        return config

    def test_mixed_import_applies_valid_settings_and_retains_rejected_ones(self):
        with tempfile.TemporaryDirectory(prefix="unidec-mixed-import-") as directory:
            for extension in ("dat", "hdf5"):
                for project in (False, True):
                    with self.subTest(extension=extension, project=project):
                        path = Path(directory, f"mixed.{extension}")
                        # minmz conflicts with the retained maxmz. Mode 3 needs a positive tcal1.
                        # The enabled mass list is missing.
                        load = self.write_settings(path, {
                            "imflag": 1, "numit": 77, "minmz": 900.0, "twaveflag": 3, "tcal1": -0.4,
                            "mfileflag": 1, "mfile": "missing.dat",
                        })
                        config = self.populated_im_config(directory)
                        output = StringIO()
                        with redirect_stdout(output):
                            load(config, str(path), project=project)
                        self.assertEqual(config.numit, 77)
                        defaults = UniDecConfig()
                        if project:
                            # The workflow default leaves maxmz open, so minmz does not conflict.
                            expected = (900.0, defaults.maxmz, defaults.twaveflag,
                                        defaults.tcal1, 0)
                        else:
                            expected = (200.0, 800.0, 1, 0.3, 0)
                        self.assertEqual((config.minmz, config.maxmz, config.twaveflag, config.tcal1,
                                          config.mfileflag), expected)
                        if project:
                            self.assertEqual(len(config.masslist), 0)
                        else:
                            np.testing.assert_array_equal(config.masslist, [1000.0])
                        log = output.getvalue()
                        self.assertEqual("Skipping minmz=" in log, not project)
                        self.assertIn("Skipping twaveflag=", log)
                        self.assertIn("Skipping tcal1=", log)
                        self.assertIn("mfile" if extension == "dat" else "/config/masslist", log)

    def test_conflicting_supplied_bounds_are_both_skipped(self):
        with tempfile.TemporaryDirectory(prefix="unidec-bound-pair-") as directory:
            for extension in ("dat", "hdf5"):
                with self.subTest(extension=extension):
                    path = Path(directory, f"bounds.{extension}")
                    load = self.write_settings(path, {"minmz": 900.0, "maxmz": 400.0, "numit": 60})
                    config = self.populated_im_config(directory)
                    with redirect_stdout(StringIO()):
                        load(config, str(path))
                    self.assertEqual((config.minmz, config.maxmz, config.numit), (200.0, 800.0, 60))

    def test_unknown_only_and_invalid_only_imports_change_nothing(self):
        with tempfile.TemporaryDirectory(prefix="unidec-no-change-") as directory:
            for extension in ("dat", "hdf5"):
                for values, reported in (({"future_key": 5, "another": 1}, ()),
                                         ({"numit": "many", "minmz": "low", "twaveflag": 9}, (
                                             "numit", "minmz", "twaveflag"))):
                    with self.subTest(extension=extension, values=values):
                        path = Path(directory, f"settings.{extension}")
                        load = self.write_settings(path, values)
                        config = self.populated_im_config(directory)
                        before = config.get_dict()
                        output = StringIO()
                        with redirect_stdout(output):
                            load(config, str(path))
                        self.assertEqual(config.get_dict(), before)
                        np.testing.assert_array_equal(config.masslist, [1000.0])
                        for key in reported:
                            self.assertIn(f"Skipping {key}=", output.getvalue())
                        if not reported:
                            self.assertEqual(output.getvalue(), "")

    def test_unreadable_source_leaves_live_config_intact(self):
        with tempfile.TemporaryDirectory(prefix="unidec-unreadable-") as directory:
            garbled = Path(directory, "garbled.dat")
            garbled.write_bytes(b"numit 75\n\xff\xfe\x00bad\n")
            not_hdf5 = Path(directory, "plain.hdf5")
            not_hdf5.write_text("numit 75\n", encoding="utf-8")
            empty_hdf5 = Path(directory, "empty.hdf5")
            with h5py.File(empty_hdf5, "w"):
                pass
            for load, path, error in (
                    (UniDecConfig.config_import, Path(directory, "missing.dat"), OSError),
                    (UniDecConfig.config_import, garbled, UnicodeDecodeError),
                    (UniDecConfig.read_hdf5, not_hdf5, OSError),
                    (UniDecConfig.read_hdf5, empty_hdf5, ValueError)):
                for project in (False, True):
                    with self.subTest(path=path.name, project=project):
                        config = self.populated_im_config(directory)
                        config.idconfig.peakwindow = 33.0
                        before = config.get_dict()
                        with self.assertRaises(error):
                            load(config, str(path), project=project)
                        self.assertEqual(config.get_dict(), before)
                        np.testing.assert_array_equal(config.masslist, [1000.0])
                        self.assertIs(config.idconfig.config, config)

    def test_isodec_settings_round_trip_while_inactive(self):
        with tempfile.TemporaryDirectory(prefix="unidec-isodec-") as directory:
            for extension in ("dat", "hdf5"):
                with self.subTest(extension=extension):
                    path = Path(directory, f"iso.{extension}")
                    source = UniDecConfig()
                    source.adductmass = 1.007276467
                    source.idconfig.adductmass = 22.989
                    source.idconfig.peakwindow = 55.0
                    source.idconfig.write_msalign = 1
                    if extension == "dat":
                        source.config_export(str(path))
                        restored = UniDecConfig()
                        restored.config_import(str(path))
                    else:
                        source.write_hdf5(str(path))
                        restored = UniDecConfig()
                        restored.read_hdf5(str(path))
                    self.assertEqual((restored.adductmass, restored.idconfig.adductmass),
                                     (1.007276467, 22.989))
                    self.assertEqual((restored.idconfig.peakwindow, restored.idconfig.write_msalign), (55.0, 1))

            legacy = Path(directory, "legacy.dat")
            legacy.write_text("iso_write_msalign true\niso_write_tsv yes\n", encoding="utf-8")
            config = UniDecConfig()
            config.config_import(str(legacy))
            self.assertEqual((config.idconfig.write_msalign, config.idconfig.write_tsv), (1, 1))

    def test_version_is_stamped_and_original_file_restores_only_when_unset(self):
        with tempfile.TemporaryDirectory(prefix="unidec-provenance-") as directory:
            from unidec.modules.unidecstructure import version
            for extension in ("dat", "hdf5"):
                with self.subTest(extension=extension):
                    path = Path(directory, f"prov.{extension}")
                    source = UniDecConfig()
                    source.version = "0.0"
                    source.original_file = "raw/sample.raw"
                    if extension == "dat":
                        source.config_export(str(path))
                        saved = dict(line.split(maxsplit=1) for line in
                                     path.read_text(encoding="utf-8").splitlines() if line.strip())
                        load = UniDecConfig.config_import
                    else:
                        source.write_hdf5(str(path))
                        with h5py.File(path, "r") as hdf:
                            saved = {key: str(value) for key, value in hdf["config"].attrs.items()}
                        load = UniDecConfig.read_hdf5
                    self.assertEqual(saved["version"], str(version))
                    self.assertEqual(saved["original_file"], "raw/sample.raw")
                    fresh = UniDecConfig()
                    load(fresh, str(path))
                    self.assertEqual(fresh.original_file, "raw/sample.raw")
                    active = UniDecConfig()
                    active.original_file = "other.raw"
                    load(active, str(path))
                    self.assertEqual(active.original_file, "other.raw")

    def test_check_badness_repairs_malformed_limits_and_rejects_reversed_range(self):
        config = UniDecConfig()
        config.minmz = "bad"
        config.maxmz = "bad"
        config.masslb = "bad"
        config.massub = "bad"
        badness, warning = config.check_badness()
        self.assertEqual((config.minmz, config.maxmz), (0, 100000))
        self.assertEqual((config.masslb, config.massub), (0, 1000000))
        self.assertEqual(badness, 0)
        self.assertEqual(warning, "")

        config.minmz = 200
        config.maxmz = 100
        badness, warning = config.check_badness()
        self.assertEqual(badness, 1)
        self.assertIn("Max m/z", warning)

        config.minmz = 100
        config.maxmz = 200
        config.integratelb = 2.0
        config.integrateub = 1.0
        badness, warning = config.check_badness()
        self.assertEqual(badness, 1)
        self.assertIn("Integration lower bound", warning)

        config.integratelb = 0.0
        config.integrateub = 0.0
        badness, warning = config.check_badness()
        self.assertEqual((badness, warning), (0, ""))

    def test_check_badness_suppression_limits(self):
        for attribute, parameter in (("suppression_topx", "Z cutoff (Top X%)"),
                                     ("suppression_percent", "Z cutoff percent")):
            config = UniDecConfig()
            config.minmz, config.maxmz = 100, 200
            warning = f"The {parameter} parameter is out of range.\n Set to 0<= x < 1"
            for value in (0, np.nextafter(1.0, 0.0), float("nan"), -0.01, 1.0, float("inf")):
                with self.subTest(attribute=attribute, value=value):
                    setattr(config, attribute, value)
                    expected = (1, warning) if value < 0 or value >= 1 else (0, "")
                    self.assertEqual(config.check_badness(), expected)

    def test_check_badness_keeps_warning_precedence_and_severity(self):
        config = UniDecConfig()
        config.minmz, config.maxmz = 100, 200
        config.mzbins, config.linflag = 0.001, 0
        bin_warning = "Bin size is really small!\nGo ahead, but know that it will be really slow."
        self.assertEqual(config.check_badness(), (0, bin_warning))
        config.maxmz = 100
        self.assertEqual(config.check_badness(), (1, bin_warning))

        checks = (
            ("suppression_topx", 1, "The Z cutoff (Top X%) parameter is out of range.\n Set to 0<= x < 1"),
            ("suppression_startit", config.numit,
             "The Z cutoff start iteration parameter is too large.\n Set to less than total number of iterations"),
            ("suppression_percent", 1, "The Z cutoff percent parameter is out of range.\n Set to 0<= x < 1"),
            ("confname", "x" * 251, "ERROR: PATH LENGTH TOO LONG: Windows sets a 260 character path length.\n"
             "Please shorten your file and folder path lengths."),
            ("integratelb", float("inf"),
             "Integration lower bound must be less than upper bound and both must be finite."),
        )
        for attribute, value, warning in checks:
            with self.subTest(attribute=attribute):
                setattr(config, attribute, value)
                self.assertEqual(config.check_badness(), (1, warning))


if __name__ == "__main__":
    unittest.main()
