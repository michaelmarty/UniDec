import ctypes
import ntpath
import os
from pathlib import Path
import platform
import posixpath
import runpy
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
from unidec import engine as engine_module
from unidec.modules.unidecstructure import UniDecConfig


WRAPPER = Path(__file__).resolve().parents[1] / "unidec" / "modules" / "unidecwrapper.py"


class TestUniDecWrapper(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.native = Mock()
        self.wrapper = self.load_wrapper("Windows", "unideclib.dll")

    def load_wrapper(self, system, filename, run_name=None):
        if filename:
            (self.root / filename).touch()
        override = str(self.root) if filename else ""
        with patch.object(platform, "system", return_value=system), \
                patch.object(sys, "path", sys.path.copy()), \
                patch.dict(os.environ, {"UNIDEC_BIN_DIR": override}), \
                patch.object(ctypes, "CDLL", return_value=self.native) as load:
            namespace = runpy.run_path(str(WRAPPER), run_name=run_name)
        if override:
            load.assert_called_once_with(str(self.root / filename))
        return namespace

    def test_platform_names_and_missing_library_diagnostic(self):
        for system, filename in (("Linux", "libunideclib.so"), ("Darwin", "libunideclib.dylib")):
            self.assertEqual(self.load_wrapper(system, filename)["dllname"], filename)
        with patch.object(os, "scandir", side_effect=lambda directory: iter(())):
            self.assertEqual(self.load_wrapper("Unknown", None)["default_dll_path"], "")
        self.assertIs(self.native.run_unidec_core.restype, ctypes.c_int)
        self.assertIs(self.native.SetupZtab.restype, ctypes.c_void_p)

    def test_searches_duplicate_package_roots_on_both_path_formats(self):
        traverse = self.wrapper["traverse_to_unidec"]
        for path_module, source, expected in (
            (ntpath, r"C:\work\UniDec3\UniDec3\unidec\tools.py", r"C:\work\UniDec3\UniDec3"),
            (posixpath, "/work/UniDec3/UniDec3/unidec/tools.py", "/work/UniDec3/UniDec3"),
        ):
            fake_path = SimpleNamespace(join=path_module.join, dirname=path_module.dirname,
                                        sep=path_module.sep, abspath=Mock(return_value=source))
            fake_os = SimpleNamespace(path=fake_path, pardir="..")
            with self.subTest(source=source), patch.dict(traverse.__globals__, {"os": fake_os}):
                self.assertEqual(traverse(), expected)
                fake_os.path.abspath.return_value = expected.replace("UniDec3", "workspace")
                self.assertTrue(traverse().endswith("workspace"))

    def test_find_dll_descends_and_returns_empty_when_absent(self):
        find = self.wrapper["find_dll"]
        (self.root / "first").mkdir()
        nested = self.root / "second"
        nested.mkdir()
        library = nested / "target.dll"
        library.touch()
        self.assertEqual(find("target.dll", self.root), str(library))
        self.assertEqual(find("missing.dll", self.root), "")
        self.assertEqual(find("missing.dll", None), "")

    def test_searches_guess_package_internal_and_parent_directories(self):
        search = self.wrapper["start_at_iso"]
        package = self.root / "package"
        internal = self.root / "_internal"
        fallback = self.root / "unidec"
        roots = {"UniDec3": package, "_internal": internal, "unidec": fallback}
        name = "target.dll"
        with patch.dict(search.__globals__, {"traverse_to_unidec": lambda key="UniDec3": roots[key]}):
            self.assertEqual(search(name, self.root / "missing"), "")
            self.assertEqual(search(name, self.root), "")
            for candidate in (fallback, internal, package / "unidec" / "IsoDec", package / "other"):
                candidate.mkdir(parents=True)
                library = candidate / name
                library.touch()
                self.assertEqual(search(name), str(library))
                library.unlink()
            library = internal / name
            (package / "README").touch()
            (package / "unidec" / "IsoDec" / "README").touch()
            library.touch()
            self.assertEqual(search(name), str(library))
            self.assertEqual(search(name, internal), str(library))
            library.unlink()
            self.assertEqual(search(name), "")
            (package / "unidec" / "IsoDec" / "README").unlink()
            (package / "unidec" / "IsoDec").rmdir()
            (package / "unidec" / "IsoDec").touch()
            internal.rmdir()
            self.assertEqual(search(name), "")

    def test_config_preserves_defaults_converts_fields_and_maps_z_shape(self):
        def defaults(pointer):
            pointer._obj.maxmz = 400
            pointer._obj.minmz = 10

        self.native.SetDefaultConfig.side_effect = defaults
        convert = self.wrapper["py_to_c_config"]
        config = convert({"infile": ("input.txt", str), "startz": ("2", int), "zpsfun": (1, int),
                          "psfunz": (2, int), "maxmz": (None, float), "minmz": (20, float),
                          "mzsig": ("bad", float), "silent": (1, None)})
        self.assertEqual((config.infile, config.startz, config.zpsfun), (b"input.txt", 2, 2))
        self.assertEqual((config.maxmz, config.minmz, config.mzsig, config.silent), (400, 20, 0, 1))
        self.assertEqual(convert({"zpsfun": (1, int)}).zpsfun, 1)
        with self.assertRaises(TypeError):
            convert({"numit": ("invalid", None)})

    def test_input_maps_spectrum_mass_list_and_optional_widths(self):
        config = self.wrapper["Config"]()
        data = SimpleNamespace(data2=np.array([[100, 3], [200, 4]]), fwhmlist=None)
        settings = SimpleNamespace(masslist=None)
        convert = self.wrapper["py_to_c_input"]
        c_input = convert(data, config, settings)
        np.testing.assert_array_equal(c_input.dataMZ[:2], [100, 200])
        np.testing.assert_array_equal(c_input.dataInt[:2], [3, 4])
        self.assertEqual((config.lengthmz, config.mfilelen), (2, 0))
        self.assertFalse(c_input.testmasses)
        self.assertFalse(c_input.fwhmlist)
        settings.masslist = [1000, 1500]
        config.variablepw = 1
        data.fwhmlist = [0.5, 1.5]
        c_input = convert(data, config, settings)
        self.assertEqual(config.mfilelen, 2)
        np.testing.assert_array_equal(c_input.testmasses[:2], [1000, 1500])
        np.testing.assert_array_equal(c_input.fwhmlist[:2], data.fwhmlist)
        for widths in ([], [[1], [2]], [0.5], [0.5, np.nan], [0.5, 0]):
            with self.subTest(widths=widths), self.assertRaisesRegex(ValueError, "positive FWHM"):
                data.fwhmlist = widths
                convert(data, config, settings)
        config.variablepw = 0
        data.fwhmlist = [0.5]
        self.assertEqual(convert(data, config, settings).fwhmlist[0], 0.5)
        data.data2 = None
        with self.assertRaisesRegex(ValueError, "data2"):
            convert(data, config, settings)

    @staticmethod
    def populate_decon(pointer):
        result = pointer._obj
        result.mlen = 2
        for field, values in (
            ("fitdat", [3, 4]), ("massaxis", [1000, 1500]), ("massaxisval", [5, 6]),
            ("massgrid", [1, 2, 3, 4]), ("blur", [5, 6, 7, 8]),
        ):
            setattr(result, field, (ctypes.c_float * len(values))(*values))
        return 0

    def test_native_run_transfers_outputs_and_stops_on_error(self):
        config = UniDecConfig()
        config.startz = 2
        config.endz = 3
        config.masslist = None
        data = SimpleNamespace(data2=np.array([[100, 3], [200, 4]]), fwhmlist=None)
        engine = SimpleNamespace(config=config, data=data)

        def run_native(c_config, c_input, result, silent):
            self.assertEqual(c_config.lengthmz, 2)
            self.assertEqual(c_input.dataMZ[:2], [100, 200])
            self.assertEqual(silent, 0)
            return self.populate_decon(result)

        self.native.run_unidec_core.side_effect = run_native
        run = self.wrapper["run_unidec_core"]
        run(engine)
        self.native.PostImport.assert_called_once()
        self.native.SetupZtab.assert_called_once()
        np.testing.assert_array_equal(data.fitdat, [3, 4])
        np.testing.assert_array_equal(data.massdat, [[1000, 5], [1500, 6]])
        np.testing.assert_array_equal(data.massgrid, [1, 2, 3, 4])
        np.testing.assert_array_equal(data.mzgrid, [5, 6, 7, 8])
        self.native.run_unidec_core.side_effect = None
        self.native.run_unidec_core.return_value = 7
        with self.assertRaisesRegex(RuntimeError, "error code 7"):
            run(engine)
        np.testing.assert_array_equal(data.massdat, [[1000, 5], [1500, 6]])

    def test_output_handles_absent_input_axis(self):
        result = self.wrapper["Decon"]()
        self.populate_decon(ctypes.byref(result))
        engine = SimpleNamespace(data=SimpleNamespace(data2=None), config=SimpleNamespace(startz=2, endz=3))
        self.wrapper["c_to_py_decon"](result, engine)
        self.assertEqual(engine.data.fitdat.size, 0)
        self.assertEqual(engine.data.mzgrid.size, 0)

    def test_standalone_example_opens_bundled_spectrum(self):
        engine = Mock(config=UniDecConfig(), data=SimpleNamespace(
            data2=np.array([[100, 3], [200, 4]]), fwhmlist=None))
        engine.config.startz = 2
        engine.config.endz = 3
        engine.config.masslist = None
        self.native.run_unidec_core.side_effect = lambda config, inp, out, mode: self.populate_decon(out)
        with patch.object(engine_module, "UniDec", return_value=engine):
            self.load_wrapper("Windows", "unideclib.dll", run_name="__main__")
        engine.open_file.assert_called_once_with(str(self.root / "Example Data" / "ADH.txt"))
        self.assertEqual(engine.config.normthresh, 1)
        self.assertEqual(engine.config.peakthresh, 0.1)
