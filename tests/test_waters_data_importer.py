"""Waters import job routing and metadata I/O without the vendor runtime."""

import io
import os
from contextlib import redirect_stdout
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from unidec.modules.waters_import_wizard import TagTypes as tt, data_importer as importer
from unidec.modules.waters_import_wizard import get_data_wrapper as wrapper
from unidec.modules import waters_import_wizard


class TestWatersConversionWrapper(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.raw = str(self.root / "sample.raw")

    def test_imms_converter_prefers_requested_directory_and_forwards_bounds(self):
        exe = self.root / "CDCReader.exe"
        exe.touch()
        (self.root / "bin").mkdir()
        (self.root / "bin" / exe.name).touch()
        with patch.object(wrapper.run_binary, "exe_call", return_value=0) as call:
            result = wrapper.get_imms_data(100.9, 200.7, 0.5, self.raw, None, 2, 4, 9, directory=self.root)
        self.assertEqual(result, (None,) * 5)
        call.assert_called_once_with([
            str(exe), "-r", self.raw, "-m", str(self.root / "sample_2_ms.txt"),
            "-i", str(self.root / "sample_2_imms.txt"), "--im_bin=0.5", "--fn=2",
            "--ms_smooth_window=0", "--ms_number_smooth=0", "--ms_bin=0.5",
            "--scan_start=4", "--scan_end=9", "--mass_start=100", "--mass_end=200",
        ])

    def test_imms_converter_falls_back_to_bin_and_reports_failure(self):
        exe = self.root / "bin" / "CDCReader.exe"
        exe.parent.mkdir()
        exe.touch()
        output = io.StringIO()
        with patch.object(wrapper.os, "getcwd", return_value=str(self.root)), \
                patch.object(wrapper.run_binary, "exe_call", return_value=3) as call, redirect_stdout(output):
            wrapper.get_imms_data(100, None, 1, self.raw, None, "1", None, None)
        argv, = call.call_args.args
        self.assertEqual(argv[0], str(exe))
        self.assertFalse(any(arg.startswith(("--scan_", "--mass_")) for arg in argv))
        self.assertIn("CONVERSION ERROR", output.getvalue())

    def test_missing_imms_converter_reports_searched_location(self):
        output = io.StringIO()
        with patch.object(wrapper.run_binary, "exe_call") as call, redirect_stdout(output):
            with self.assertRaises(SystemExit):
                wrapper.get_imms_data(None, None, 1, self.raw, None, "1", 0, 0, directory=self.root)
        call.assert_not_called()
        self.assertIn(str(self.root / "bin" / "CDCReader.exe"), output.getvalue())

    def test_ms_converter_selects_scan_or_time_range_and_writes_spectrum(self):
        data = np.array([[100., 1.], [150., 2.], [200., 3.]])
        outfile = self.root / "sample_2_ms.txt"
        cases = [
            ({"scan_start": 2, "scan_end": 4}, {"scan_range": [2, 4]}, "125", "175", data[1:2]),
            ({}, {"scan_range": None}, None, None, data),
            ({"time_start": 0, "time_end": 2}, {"time_range": [0, 2]}, "125", "175", data[1:2]),
            ({"time_start": -1, "time_end": 2}, {"time_range": None}, "invalid", 175, data),
        ]
        for kwargs, ranges, start, end, expected in cases:
            with self.subTest(options=kwargs), patch.object(wrapper, "WDI") as vendor:
                vendor.return_value.get_avg_scan.return_value = data
                wrapper.new_get_data_MS(start, end, 0.5, self.raw, 2, **kwargs)
                vendor.assert_called_once_with(self.raw, function=2)
                vendor.return_value.get_avg_scan.assert_called_once_with(mzbins=0.5, **ranges)
                np.testing.assert_array_equal(np.loadtxt(outfile, ndmin=2), expected)

    def test_missing_waters_sdk_still_allows_importing_the_wrapper(self):
        with patch.dict(sys.modules, {"UniDecImporter.Waters.Waters": None}), redirect_stdout(io.StringIO()):
            unavailable = runpy.run_path(wrapper.__file__)
        with self.assertRaisesRegex(ImportError, "Waters importer"):
            unavailable["new_get_data_MS"](None, None, 1, self.raw, 1)


class TestBundledMassLynxPath(unittest.TestCase):
    def test_configure_uses_only_existing_windows_dll_and_respects_override(self):
        with TemporaryDirectory() as directory, patch.dict(os.environ), (
            patch.object(waters_import_wizard, "platform")
        ) as host:
            os.environ.pop("MASSLYNX_RAW_DLL", None)
            root = Path(directory)
            module_file = root / "modules" / "waters_import_wizard" / "__init__.py"
            dll = root / "bin" / "MassLynxRaw.dll"
            dll.parent.mkdir()
            with patch.object(waters_import_wizard, "__file__", str(module_file)):
                host.system.return_value = "Windows"
                waters_import_wizard.configure_masslynx_raw_dll()
                self.assertNotIn("MASSLYNX_RAW_DLL", os.environ)
                dll.touch()
                host.system.return_value = "Linux"
                waters_import_wizard.configure_masslynx_raw_dll()
                self.assertNotIn("MASSLYNX_RAW_DLL", os.environ)
                host.system.return_value = "Windows"
                waters_import_wizard.configure_masslynx_raw_dll()
                self.assertEqual(os.environ["MASSLYNX_RAW_DLL"], str(dll.resolve()))
                os.environ["MASSLYNX_RAW_DLL"] = "custom.dll"
                waters_import_wizard.configure_masslynx_raw_dll()
                self.assertEqual(os.environ["MASSLYNX_RAW_DLL"], "custom.dll")


class TestWatersDataImporter(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.raw = Path(temp.name) / "sample.raw"
        self.raw.mkdir()
        self.extern = self.raw / "_extern.inf"
        self.header = self.raw / "_HEADER.TXT"
        self.extern.write_text("Start Mass 100\nEnd Mass (Da) 200\nTrap Collision Energy (eV) 12\n"
                               "Transfer Collision Energy 57\nSampling Cone 9\nExtraction Cone 8\n"
                               "EDC Delay Coefficient 1.5\n", encoding="ascii")
        self.header.write_text("Other header\n$$ Sample Description: Drift pressure 3.4 temp 25\n",
                               encoding="ascii")
        vendor = patch.object(importer, "WDI")
        self.vendor = vendor.start()
        self.addCleanup(vendor.stop)
        self.addCleanup(importer.param_file_cache.clear)

    def test_parse_metadata_and_vendor_stat_conversions(self):
        stats = {"Transport RF": "20000", "Collision Energy": "7"}
        self.vendor.return_value.get_stat_name.side_effect = stats.get
        self.vendor.return_value.get_stat_code.side_effect = ["6.25", None]
        self.assertEqual(importer.get_stat_code(self.raw, 76), 6.25)
        self.assertIsNone(importer.get_stat_code(self.raw, 76))
        self.vendor.return_value.get_stat_code.assert_called_with(76)
        self.assertEqual(importer.GetStartEndMass(self.raw), (12, 100, 200))

        with redirect_stdout(io.StringIO()) as debug:
            linear = importer.parse_file(self.raw, collision=19, debug=True)
        self.assertIn("start 100.0", debug.getvalue())
        expected = {tt.START: 100, tt.END: 200, tt.DRIFT_PRESSURE: "3.4", tt.TEMP: "25.0",
                    tt.ATOM: "He", tt.PUSHER: 50, tt.COLLISION_V: "19", tt.DRIFT_V: "57.0",
                    tt.CONE: "9.0", tt.EXTRACT: "8.0", tt.FUNCTION: "1", tt.FILE_NAME: "sample.raw"}
        self.assertEqual({key: linear[key] for key in expected}, expected)

        twave = importer.parse_file(self.raw, "t-wave")
        self.assertEqual((twave[tt.EDC], twave[tt.ATOM], twave[tt.COLLISION_V]), (1.5, "N2", 7))
        for mode in ("ms", "ms times"):
            ms = importer.parse_file(self.raw, mode)
            self.assertEqual((ms[tt.FUNCTION], ms[tt.PUSHER]), ("0", None))
        self.assertIsNone(importer.parse_file(self.raw.with_suffix(".txt")))

    def test_tagged_description_and_missing_metadata(self):
        self.header.write_text("$$ Sample Description: note TEMP=23, Pres=3.6, trap=12, z\n", encoding="ascii")
        self.vendor.return_value.get_stat_name.return_value = None
        tagged = importer.parse_file(self.raw)
        self.assertEqual((tagged[tt.DRIFT_PRESSURE], tagged[tt.TEMP], tagged[tt.COLLISION_V]), (3.6, 23, 12))

        self.header.write_text("$$ Sample Description: p=2.5 t=broken trap\n", encoding="ascii")
        tagged = importer.parse_file(self.raw)
        self.assertEqual((tagged[tt.DRIFT_PRESSURE], tagged[tt.TEMP], tagged[tt.COLLISION_V]), (2.5, None, None))
        self.header.write_text("no description\n", encoding="ascii")
        self.assertIsNone(importer.header_desc(self.raw))
        self.header.unlink()
        self.extern.unlink()
        with redirect_stdout(io.StringIO()) as log:
            empty = importer.parse_file(self.raw, "t-wave")
        self.assertIn("Cannot find param file", log.getvalue())
        self.assertEqual((empty[tt.EDC], empty[tt.PUSHER], empty[tt.COLLISION_V]), (None, None, None))

    def test_metadata_remains_available_without_vendor_import(self):
        with patch.dict(sys.modules, {"UniDecImporter.Waters.Waters": None}), redirect_stdout(io.StringIO()):
            namespace = runpy.run_path(importer.__file__)
        self.assertIsNone(namespace["get_stat_code"](self.raw, 76))
        self.assertIsNone(namespace["get_stat_name"](self.raw, "Transport RF"))
        metadata = namespace["parse_file"](self.raw)
        self.assertEqual((metadata[tt.START], metadata[tt.END]), (100, 200))

    def test_parameter_cache_reloads_changed_files_and_evicts_deleted_files(self):
        self.assertEqual(importer.search_extern(self.raw, "EDC Delay Coefficient"), "1.5")
        with patch("builtins.open", side_effect=AssertionError("cached metadata should not be reopened")):
            self.assertEqual(importer.search_extern(self.raw, "Sampling Cone"), "9.0")
            self.assertIsNone(importer.search_extern(self.raw, "Missing"))

        self.extern.write_text("Start Mass 101\nEnd Mass 245\nTrap Collision Energy 6\n"
                               "Pusher Interval unit 45\nMissing Value\nBroken Value text\n", encoding="ascii")
        self.assertEqual(importer.GetStartEndMass(self.raw), (6, 101, 245))
        self.assertEqual(importer.search_extern(self.raw, "Pusher Interval", split_skip=True), "45.0")
        self.assertIsNone(importer.search_extern(self.raw, "Missing Value"))
        self.assertIsNone(importer.search_extern(self.raw, "Broken Value"))
        self.extern.unlink()
        self.assertIsNone(importer.search_extern(self.raw, "Pusher Interval", split_skip=True))
        self.assertNotIn(str(self.extern), importer.param_file_cache)

    def test_wizard_ms_uses_scan_or_retention_time_ranges(self):
        self.assertEqual(importer.split_and_strip("left;right\r\n", ";"), ["left", "right"])
        with patch.object(importer.get_data_wrapper, "new_get_data_MS") as convert:
            with redirect_stdout(io.StringIO()) as log:
                importer.auto_from_wizard(
                    ["ionMS import wizard,MS,\n",
                     "Filename,Full Path,Function,m/z Start,m/z End,Scan Start,Scan End,m/z Bin Size,Ignored,\n",
                     f"sample.raw,{self.raw},1,100,200,2.0,5,,notes,\n"], None)
            self.assertIn("Ignored notes", log.getvalue())
            convert.assert_called_once_with(100, 200, "1", str(self.raw), "1", 2, 5)
            convert.reset_mock()
            importer.auto_from_wizard(
                ["ionMS import wizard,MS Times,",
                 "Filename,Full Path,Function,Time Start,Time End,Ignored",
                 f"sample.raw,{self.raw},0,0.5,1.5",
                 f"sample.raw,{self.raw},0,broken,None"], None)
            self.assertEqual(convert.call_count, 2)
            for call, limits in zip(convert.call_args_list, [(0.5, 1.5), (0, None)]):
                self.assertEqual(call.args, (None, None, "1", str(self.raw), "0"))
                self.assertEqual(call.kwargs, dict(time_start=limits[0], time_end=limits[1]))

    def test_wizard_imms_writes_mode_specific_config_and_reuses_output_directory(self):
        columns = ("Filename,Full Path,Function,m/z Start,m/z End,Atom,Pusher,Collision Voltage,"
                   "Drift Temperature,Drift Pressure,Drift Voltage,Calibration 1,Calibration 2,EDC,")
        with patch.object(importer.get_data_wrapper, "get_imms_data", return_value=(1, 2, 3, 4, 5)) as convert:
            importer.auto_from_wizard(
                ["ionMS import wizard,Linear,", columns,
                 f"sample.raw,{self.raw},1,100,200,He,12,30,20,2,3,,,,",
                 f"sample.raw,{self.raw},1,100,200,He,12,30,20,2,3,,,,"], "vendor bin")
            convert.assert_called_with(100, 200, "1", str(self.raw), "12", "1", 0, None, directory="vendor bin")
            linear_config = self.raw.with_name("sample_1_imms_unidecfiles") / "conf.dat"
            self.assertEqual(linear_config.read_text().splitlines(),
                             ["twaveflag 0", "mzbins 1", "pusher 12", "gasmass 4", "collision_v 30.0",
                              "temp 20", "pressure 2", "volt 3"])

            importer.auto_from_wizard(
                ["ionMS import wizard,T-wave,", columns,
                 f"sample.raw,{self.raw},2,100,200,N2,None,,None,None,None,1.5,2.5,3.5,",
                 f"sample.raw,{self.raw},3,100,200,N2,None,None,None,None,None,None,None,None,"], "vendor bin")
            for number, config in (
                (2, ["twaveflag 1", "mzbins 1", "gasmass 28", "edc 3.5", "tcal1 1.5", "tcal2 2.5"]),
                (3, ["twaveflag 1", "mzbins 1", "gasmass 28"]),
            ):
                output = self.raw.with_name(f"sample_{number}_imms_unidecfiles") / "conf.dat"
                self.assertEqual(output.read_text().splitlines(), config)

    def test_empty_config_values_are_omitted_and_imms_results_attach_to_job(self):
        job = {tt.TYPE: "linear", tt.FILE_NAME: "sample", tt.FILE_PATH: str(self.raw),
               tt.FUNCTION: "4", tt.PUSHER: None, tt.ATOM: None, tt.COLLISION_V: None, tt.BIN: "1",
               tt.TEMP: None, tt.DRIFT_PRESSURE: None, tt.DRIFT_V: None, "exedir": None}
        with patch.object(importer.get_data_wrapper, "get_imms_data", return_value=(1, 2, 3, 4, 5)):
            importer.run_get_data(job)
        self.assertEqual((job[tt.FILE_NAME], job["1D"], job["2D"]), ("sample_04", (1, 2), (3, 4, 5)))
        config = self.raw.with_name("sample_4_imms_unidecfiles") / "conf.dat"
        self.assertEqual(config.read_text().splitlines(), ["twaveflag 0", "mzbins 1"])
