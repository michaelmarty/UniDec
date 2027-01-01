from contextlib import ExitStack, redirect_stdout
from copy import copy
from io import StringIO
import ntpath
import os
from pathlib import Path
import posixpath
import runpy
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings

import h5py
from matplotlib import colormaps
import numpy as np

from unidec.modules import unidecstructure
from unidec.modules.unidecstructure import UniDecConfig, read_attr


class TestHDF5ProjectHelpers(unittest.TestCase):
    def test_dataset_replacement_and_project_reads(self):
        from unidec.modules import hdf5_tools as h5

        with TemporaryDirectory() as directory:
            path = Path(directory) / "project.hdf5"
            with h5py.File(path, "w") as project:
                spectra = project.create_group("ms_dataset")
                spectra.attrs["num"] = 2
                h5.replace_dataset(spectra, "mass_axis", [100, 200])
                h5.replace_dataset(spectra, "mass_sum", [1, 2])
                h5.replace_dataset(spectra, "mass_sum", [3, 4])
                self.assertEqual(spectra["mass_sum"].compression, "gzip")
                h5.replace_dataset_strings(spectra, "names", ["old"])
                h5.replace_dataset_strings(spectra, "names", ["alpha", "βeta"])
                np.testing.assert_array_equal(h5.get_dataset(spectra, "names"), [b"alpha", b"eta"])
                for i, time in enumerate((1.5, 2.5)):
                    spectra.create_group(str(i)).attrs["time"] = time
                spectra.create_dataset("scalar", data=5)
                self.assertEqual(h5.get_dataset(spectra, "scalar").size, 0)
                self.assertEqual(h5.get_dataset(spectra, "missing").size, 0)
            np.testing.assert_array_equal(h5.get_mass_data(path), [[100, 3], [200, 4]])
            np.testing.assert_array_equal(h5.get_metadata(path, "time"), [1.5, 2.5])
            self.assertEqual(h5.get_num(path), 2)

    def test_parameter_reader_handles_legacy_arrays_and_missing_configuration(self):
        from unidec.modules import hdf5_tools as h5

        with TemporaryDirectory() as directory:
            path = Path(directory) / "project.hdf5"
            with h5py.File(path, "w"):
                pass
            self.assertIsNone(h5.get_param(path, "massbins"))
            with h5py.File(path, "a") as project:
                config = project.create_group("config")
                config.attrs["massbins"] = [2.5]
                config.attrs["startz"] = 3
            self.assertEqual(h5.get_param(path, "massbins"), 2.5)
            self.assertEqual(h5.get_param(path, "startz"), 3)
            self.assertIsNone(h5.get_param(path, "missing"))


class TestUniDecConfigPersistence(unittest.TestCase):
    def setUp(self):
        resources = ExitStack()
        self.addCleanup(resources.close)
        self.root = Path(resources.enter_context(TemporaryDirectory()))
        self.path = self.root / "sample_conf.dat"
        self.config = UniDecConfig()
        self.config.outfname = str(self.root / "sample")
        self.config.default_file_names()
        self.output = resources.enter_context(redirect_stdout(StringIO()))

    def test_legacy_hdf5_attribute_returns_scalar_or_default(self):
        with h5py.File(self.root / "legacy.hdf5", "w") as hdf:
            group = hdf.create_group("config")
            group.attrs["scalar"] = 4
            group.attrs["vector"] = [7, 9]
            group.attrs["empty"] = np.array([])
            for key, expected in (("scalar", 4), ("vector", 7), ("empty", 0), ("missing", 0)):
                with self.subTest(key=key):
                    self.assertEqual(read_attr(0, key, group), expected)

    def test_parameter_updates_require_a_mapping(self):
        before = self.config.startz
        with self.assertRaisesRegex(ValueError, "must be a mapping"):
            self.config.update_parameters([("startz", before + 1)])
        self.assertEqual(self.config.startz, before)

    def test_export_warns_for_empty_enabled_lists_and_removes_stale_sidecars(self):
        self.config.mfileflag = self.config.manualfileflag = 1
        stale = [Path(self.config.smashfile), Path(self.config.ofile)]
        for path in stale:
            path.touch()
        self.config.config_export(self.path)
        keys = {line.split()[0] for line in self.path.read_text(encoding="utf-8").splitlines()}
        self.assertTrue({"mfileflag", "manualfileflag"} <= keys)
        self.assertTrue({"mfile", "manualfile"}.isdisjoint(keys))
        self.assertIn("Need to specify mass list", self.output.getvalue())
        self.assertIn("Need to specify manual assignments", self.output.getvalue())
        self.assertTrue(all(not path.exists() for path in stale))

    def test_export_rejects_manual_assignments_with_the_wrong_column_count(self):
        for imflag, required in ((0, 3), (1, 5)):
            with self.subTest(imflag=imflag):
                self.config.imflag = imflag
                self.config.manuallist = [[100, 2]]
                with self.assertRaisesRegex(ValueError, f"requires {required} columns"):
                    self.config.config_export(self.path)
                self.assertFalse(Path(self.config.manualfile).exists())
                self.assertFalse(self.path.exists())

    def test_text_import_ignores_comments_and_invalid_legacy_charge_counts(self):
        endz = self.config.endz
        for count in ("0", "invalid"):
            with self.subTest(count=count):
                self.path.write_text(f"\n  # ignored\nstartz 3\nnumz {count}\n", encoding="utf-8")
                self.config.config_import(self.path)
                self.assertEqual((self.config.startz, self.config.endz), (3, endz))
                self.assertIn(f"Skipping numz='{count}'", self.output.getvalue())

    def test_text_project_without_mode_flags_uses_the_workflow_mode(self):
        self.path.write_text("startz 3\n", encoding="utf-8")
        for mode, expected in (("cdms", 1), ("uccd", 2)):
            with self.subTest(mode=mode):
                self.config.agent_mode = mode
                self.config.cdmsflag = 0
                self.config.config_import(self.path, project=True)
                self.assertEqual(self.config.cdmsflag, expected)
                self.assertEqual(self.config.startz, 3)

    def test_text_import_keeps_previous_calibration_and_isodec_values_on_invalid_input(self):
        self.config.imflag = 1
        self.config.twaveflag = 1
        self.config.tcal1 = 1.5
        self.config.idconfig.matchtol = 8
        self.path.write_text("tcal1 0\niso_matchtol invalid\nstartz 3\n", encoding="utf-8")
        self.config.config_import(self.path)
        self.assertEqual(self.config.tcal1, 1.5)
        self.assertEqual(self.config.idconfig.matchtol, 8)
        self.assertEqual(self.config.startz, 3)
        self.assertIn("tcal1 must be nonzero", self.output.getvalue())
        self.assertIn("Skipping iso_matchtol='invalid'", self.output.getvalue())

    def test_text_import_rejects_a_zero_cd_calibration_slope(self):
        self.config.cdmsflag = 1
        self.config.CDslope = 2.5
        self.path.write_text("CDslope 0\nstartz 3\n", encoding="utf-8")
        self.config.config_import(self.path)
        self.assertEqual(self.config.CDslope, 2.5)
        self.assertEqual(self.config.startz, 3)
        self.assertIn("Skipping CDslope=0.0: must be nonzero", self.output.getvalue())

    def test_text_fragment_preserves_lists_when_sidecars_are_disabled(self):
        self.path.write_text("mfileflag 0\nmfile other.dat\nsmashflag 0\n", encoding="utf-8")
        (self.root / "other.dat").write_text("900\n", encoding="utf-8")
        self.config.masslist = np.array([400])
        self.config.smashlist = np.array([[100, 2]])
        self.config.config_import(self.path)
        np.testing.assert_array_equal(self.config.masslist, [400])
        np.testing.assert_array_equal(self.config.smashlist, [[100, 2]])
        self.assertEqual((self.config.mfileflag, self.config.smashflag), (0, 0))
        self.assertNotIn("Skipping", self.output.getvalue())

    def test_text_import_reports_invalid_unflagged_sidecar(self):
        self.path.write_text("ofile missing.dat\nstartz 3\n", encoding="utf-8")
        self.config.oligomerlist = [["0", "100", "1", "2", "previous"]]
        self.config.config_import(self.path)
        self.assertEqual(self.config.oligomerlist, [["0", "100", "1", "2", "previous"]])
        self.assertEqual(self.config.startz, 3)
        self.assertIn("Skipping ofile=", self.output.getvalue())
        self.assertIn("missing.dat", self.output.getvalue())

    def test_smashfile_single_rows_multiple_rows_and_missing_file(self):
        path = self.root / "smash.dat"
        for columns, imflag, cdmsflag in ((2, 0, 0), (4, 1, 0), (4, 0, 1)):
            with self.subTest(imflag=imflag, cdmsflag=cdmsflag):
                self.config.imflag, self.config.cdmsflag = imflag, cdmsflag
                rows = np.arange(columns * 2).reshape(2, columns)
                np.savetxt(path, rows[:1])
                self.config.import_smashfile(path)
                np.testing.assert_array_equal(self.config.smashlist, rows[:1])
                np.savetxt(path, rows)
                self.config.import_smashfile()
                np.testing.assert_array_equal(self.config.smashlist, rows)
        path.unlink()
        self.config.import_smashfile()
        self.assertEqual(self.config.smashlist.size, 0)

    def test_hdf5_noise_ranges_have_two_columns_or_four_with_a_second_axis(self):
        for columns, imflag, cdmsflag in ((2, 0, 0), (4, 1, 0), (4, 0, 1)):
            with self.subTest(imflag=imflag, cdmsflag=cdmsflag):
                rows = np.arange(columns * 2.).reshape(2, columns)
                with h5py.File(self.config.hdf_file, "w") as hdf:
                    group = hdf.create_group("config")
                    group.attrs.update(smashflag=1, imflag=imflag, cdmsflag=cdmsflag)
                    group["smashlist"] = rows
                self.config.imflag, self.config.cdmsflag = imflag, cdmsflag
                self.config.read_hdf5(self.config.hdf_file)
                np.testing.assert_array_equal(self.config.smashlist, rows)

    def test_hdf5_import_rejects_a_dataset_in_place_of_the_config_group(self):
        with h5py.File(self.config.hdf_file, "w") as hdf:
            hdf.create_dataset("config", data=[1])
        before = self.config.get_dict()
        with self.assertRaisesRegex(ValueError, "Invalid /config group"):
            self.config.read_hdf5(project=True)
        self.assertEqual(self.config.get_dict(), before)

    def test_hdf5_import_skips_invalid_provenance_and_oligomers(self):
        with h5py.File(self.config.hdf_file, "w") as hdf:
            group = hdf.create_group("config")
            group.attrs["original_file"] = ["one.raw", "two.raw"]
            group.attrs["startz"] = 3
            group.create_dataset("oligomerlist", data=[[b"0", b"100", b"1"]])
        self.config.oligomerlist = [["0", "100", "1", "2", "previous"]]
        self.config.read_hdf5()
        self.assertEqual(self.config.startz, 3)
        self.assertFalse(self.config.original_file)
        self.assertEqual(self.config.oligomerlist, [["0", "100", "1", "2", "previous"]])
        self.assertIn("Skipping original_file=", self.output.getvalue())
        self.assertIn("expected four or five columns", self.output.getvalue())

    def test_existing_kernel_takes_precedence_over_embedded_data(self):
        path = self.root / "kernel.txt"
        path.write_text("100 1\n", encoding="utf-8")
        self.config.kernel = str(path)
        self.config.kerneldata = np.array([[200, 2]])
        self.assertEqual(self.config.materialize_doubledec_kernel(), str(path))
        self.assertEqual(path.read_text(encoding="utf-8"), "100 1\n")
        self.assertFalse(Path(self.config.output_file("doubledec_kernel.txt")).exists())

    def test_print_config_uses_the_managed_config_path(self):
        self.path.write_text("startz 3\n", encoding="utf-8")
        self.config.print_config()
        self.assertEqual(self.output.getvalue(), "startz 3\n\n")

    def test_serialized_paths_preserve_foreign_roots_on_both_platforms(self):
        for name, path_module, directory, foreign in (
            ("posix", posixpath, "/project", r"C:\data\spectrum.dat"),
            ("nt", ntpath, r"C:\project", "/data/spectrum.dat"),
        ):
            with self.subTest(name=name):
                platform_os = SimpleNamespace(name=name, path=path_module)
                with patch.object(unidecstructure, "os", platform_os):
                    self.assertEqual(self.config._path_for_config(foreign, directory), foreign)
                    local = path_module.join(directory, "spectrum.dat")
                    self.assertEqual(self.config._path_for_config(local, directory), "spectrum.dat")
                    if name == "nt":
                        other_drive = r"D:\data\spectrum.dat"
                        self.assertEqual(self.config._path_for_config(other_drive, directory), other_drive)


class TestUniDecConfigUtilities(unittest.TestCase):
    def test_native_override_selects_executable_and_its_adjacent_weights(self):
        config = UniDecConfig()
        with TemporaryDirectory() as directory:
            root = Path(directory)
            executable = root / {"Windows": "unidec.exe", "Darwin": "unidecmac"}.get(config.system, "unideclinux")
            executable.touch()
            with patch.dict(os.environ, UNIDEC_BIN_DIR=directory), redirect_stdout(StringIO()):
                config.initialize_system_paths()
            self.assertEqual(Path(config.UniDecPath), executable)
            self.assertEqual(config.UniDecName, executable.name)
            self.assertEqual(config.presetdir, os.path.join(config.UniDecDir, "Presets"))
            self.assertFalse(config.net_available())
            (root / "unidecnet.udnet").touch()
            self.assertTrue(config.net_available())

    def test_compare_config_reports_changes_and_missing_settings(self):
        config = UniDecConfig()
        config.masslist = np.array([100, 200])
        other = copy(config)
        other.masslist = np.array([100, 200])
        self.assertFalse(config.check_new(other))
        other.masslist[1] = 201
        self.assertTrue(config.check_new(other))
        del other.masslist
        self.assertTrue(config.check_new(other))

    def test_compare_config_continues_after_uncomparable_values(self):
        class Uncomparable:
            def __init__(self, error):
                self.error = error

            def __eq__(self, other):
                raise self.error

        for error in (RuntimeWarning("comparison warning"), ValueError("comparison error")):
            with self.subTest(error=error):
                config = UniDecConfig()
                config.custom_value = Uncomparable(error)
                config.later_setting = 1
                other = copy(config)
                other.custom_value = Uncomparable(error)
                output = StringIO()
                with redirect_stdout(output), warnings.catch_warnings():
                    warnings.simplefilter("error", RuntimeWarning)
                    self.assertFalse(config.check_new(other))
                    other.later_setting = 2
                    self.assertTrue(config.check_new(other))
                if isinstance(error, RuntimeWarning):
                    self.assertIn(str(error), output.getvalue())

    def test_colors_accept_the_default_and_legacy_serialized_names(self):
        config = UniDecConfig()
        config.peakcmap = "plasma"
        for name, expected in ((None, "plasma"), ("viridis", "viridis"),
                               (b"viridis", "viridis"), ("b'viridis'", "viridis")):
            with self.subTest(name=name):
                colors = config.get_colors(3, name)
                np.testing.assert_allclose(colors, colormaps[expected]([0.0, 0.5, 1.0]))

    def test_get_preset_list_prints_files_and_accepts_a_missing_directory(self):
        config = UniDecConfig()
        with TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "nested").mkdir()
            (root / "first.dat").touch()
            (root / "nested" / "second.dat").touch()
            config.presetdir = str(root)
            output = StringIO()
            with redirect_stdout(output):
                config.get_preset_list()
            self.assertEqual(output.getvalue().splitlines(), ["['first.dat']", "['second.dat']"])
            config.presetdir = str(root / "missing")
            with redirect_stdout(StringIO()) as output:
                config.get_preset_list()
            self.assertEqual(output.getvalue(), "")

    def test_module_diagnostic_prints_the_executable_and_presets(self):
        output = StringIO()
        with patch.dict(os.environ), redirect_stdout(output):
            runpy.run_path(unidecstructure.__file__, run_name="__main__")
        self.assertIn("UniDec Path:", output.getvalue())


if __name__ == "__main__":
    unittest.main()
