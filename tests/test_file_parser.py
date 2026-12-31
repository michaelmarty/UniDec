import runpy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, call, patch

import h5py
import numpy as np

from unidec.modules import FileParser, dia_ptcr


class TestFileParser(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.spectrum = np.array([[400., 2.], [401., 3.]])
        importer = patch.object(FileParser.ImporterFactory, "create_importer")
        self.create_importer = importer.start()
        self.addCleanup(importer.stop)
        self.reader = self.create_importer.return_value
        self.reader.get_avg_scan.return_value = self.spectrum
        self.reader.get_max_time.return_value = 2
        self.reader.get_max_scan.return_value = 5
        self.reader.get_times_from_scans.side_effect = lambda limits: (limits[0] / 2, sum(limits) / 4, limits[1] / 2)

    def make_source(self, name, folder=False):
        source = self.directory / name
        if folder:
            source.mkdir()
        else:
            source.touch()
        return source

    def test_extract_ramp_to_text_preserves_voltage_names(self):
        source = self.make_source("sample_RAMP_10_20_10.raw", folder=True)
        result = FileParser.extract(source.name, self.directory, timestep=0.5)
        folder = source.with_suffix("")
        self.assertEqual(Path(result), folder / f"{source.stem}_20.txt")
        for voltage in (10, 20):
            np.testing.assert_array_equal(np.loadtxt(folder / f"{source.stem}_{voltage}.txt"), self.spectrum)
        self.assertEqual(self.reader.get_avg_scan.call_args_list,
                         [call(time_range=(0, 0.5)), call(time_range=(0.5, 1))])

    def test_extract_malformed_ramp_falls_back_to_time_bins(self):
        source = self.make_source("broken_ramp_10.raw")
        self.reader.get_avg_scan.side_effect = (None, self.spectrum)
        result = FileParser.extract(source.name, self.directory)
        self.assertEqual(Path(result), source.with_suffix("") / f"{source.stem}_1.txt")
        np.testing.assert_array_equal(np.loadtxt(result), self.spectrum)
        self.reader.get_max_time.assert_called_once()

    def test_parse_hdf5_replaces_spectra_preserving_config_and_compacts_empty_windows(self):
        source = self.make_source("sample.raw")
        output = self.directory / "project.hdf5"
        with h5py.File(output, "w") as hdf:
            hdf.create_group("ms_dataset/9")
            hdf.create_group("config").attrs["marker"] = 5
        self.reader.get_avg_scan.side_effect = (None, self.spectrum)
        result = FileParser.parse(source, [0, 1], 1, [10, 20], "project", self.directory, output="hdf5")
        self.assertEqual(Path(result), output)
        with h5py.File(output) as hdf:
            dataset = hdf["ms_dataset"]
            self.assertEqual(list(dataset), ["0"])
            self.assertEqual(dict(dataset.attrs), {"num": 1, "v1name": "Collision Voltage", "timestep": 1})
            self.assertEqual(dict(dataset["0"].attrs),
                             {"timestart": 1, "timeend": 2, "timemid": 1.5, "Collision Voltage": 20})
            np.testing.assert_array_equal(dataset["0/raw_data"], self.spectrum)
            self.assertEqual(hdf["config"].attrs["marker"], 5)

    def test_parse_empty_windows_and_missing_source(self):
        source = self.make_source("sample.raw")
        self.reader.get_avg_scan.return_value = np.empty((0, 2))
        self.assertIsNone(FileParser.parse(source, [0], 1, None, "project", self.directory))
        self.assertIsNone(FileParser.parse(self.directory / "missing.raw", [0], 1, None, "project", self.directory))
        result = FileParser.extract(source.name, self.directory, output="hdf5")
        with h5py.File(result) as hdf:
            self.assertEqual(dict(hdf["ms_dataset"].attrs), {"num": 0, "v1name": "timestart", "timestep": 1})
            self.assertEqual(list(hdf["ms_dataset"]), [])
        self.reader.get_avg_scan.return_value = self.spectrum
        result = FileParser.extract(source.name, self.directory, output="hdf5")
        with h5py.File(result) as hdf:
            group = hdf["ms_dataset/0"]
            self.assertEqual(dict(group.attrs), {"timestart": 0, "timeend": 1, "timemid": 0.5})
            np.testing.assert_array_equal(group["raw_data"], self.spectrum)

    def test_rejects_unsupported_output_format(self):
        source = self.make_source("sample.raw")
        with self.assertRaisesRegex(ValueError, "Unsupported spectrum output format"):
            FileParser.parse(source, [0], 1, None, "sample", self.directory, output="csv")
        with self.assertRaisesRegex(ValueError, "Unsupported spectrum output format"):
            FileParser.extract_scans(source.name, self.directory, output="csv")
        self.create_importer.assert_not_called()

    def test_extract_scans_uses_scan_limits_and_writes_text(self):
        self.reader.get_max_scan.return_value = 4
        for filename, expected in (("sample.mzML", [(1, 3), (3, 5)]), ("sample.raw", [(1, 3)])):
            with self.subTest(filename=filename):
                source = self.make_source(filename)
                self.reader.get_avg_scan.reset_mock()
                result = FileParser.extract_scans(source.name, self.directory, scanbins="2.0")
                self.assertEqual(Path(result), source.with_suffix("") / f"sample_{len(expected) - 1}.txt")
                self.assertEqual(self.reader.get_avg_scan.call_args_list, [call(scan_range=t) for t in expected])
                np.testing.assert_array_equal(np.loadtxt(result), self.spectrum)
        self.assertIsNone(FileParser.extract_scans("missing.raw", self.directory))

    def test_extract_scans_replaces_hdf5_and_stores_scan_and_time_bounds(self):
        source = self.make_source("scans.mzML")
        self.reader.get_avg_scan.side_effect = (None, self.spectrum)
        output = source.with_suffix(".hdf5")
        with h5py.File(output, "w") as hdf:
            hdf.create_group("ms_dataset/stale")
        result = FileParser.extract_scans(source.name, self.directory, scanbins=2, output="hdf5")
        self.assertEqual(Path(result), output)
        with h5py.File(output) as hdf:
            dataset = hdf["ms_dataset"]
            self.assertEqual(list(dataset), ["0"])
            self.assertEqual(dict(dataset.attrs), {"num": 1, "v1name": "timemid"})
            self.assertEqual(dict(dataset["0"].attrs),
                             {"scanstart": 3, "scanend": 5, "timestart": 1.5, "timemid": 2, "timeend": 2.5})
            np.testing.assert_array_equal(dataset["0/raw_data"], self.spectrum)
        self.reader.get_avg_scan.side_effect = None
        self.reader.get_avg_scan.return_value = None
        self.assertIsNone(FileParser.extract_scans(source.name, self.directory, scanbins=2))
        output.unlink()
        FileParser.extract_scans(source.name, self.directory, scanbins=2, output="hdf5")
        with h5py.File(output) as hdf:
            self.assertEqual(hdf["ms_dataset"].attrs["num"], 0)

    def test_extract_timepoints_keeps_ramps_aligned_to_source_files(self):
        fake_missing = "missing_ramp_40_60_10.raw"
        first = self.make_source("ordinary.raw")
        broken = self.make_source("broken_ramp.raw")
        ramp = self.make_source("sample_ramp_10_30_10.raw", folder=True)
        files = [fake_missing, first.name, broken.name, ramp.name]
        self.reader.get_avg_scan.side_effect = (None, self.spectrum, self.spectrum, self.spectrum,
                                                self.spectrum, self.spectrum)
        result = FileParser.extract_timepoints(files, [self.directory] * len(files), starttp=1, endtp=3)
        with h5py.File(result) as hdf:
            dataset = hdf["ms_dataset"]
            self.assertEqual(dict(dataset.attrs),
                             {"num": 5, "v1name": "Collision Voltage", "v2name": "Original File", "timestep": 1})
            for index, source in enumerate((first, broken, broken, ramp, ramp)):
                group = dataset[str(index)]
                self.assertEqual(group.attrs["Original File"], source.name)
                np.testing.assert_array_equal(group["raw_data"], self.spectrum)
                if source != ramp:
                    self.assertNotIn("Collision Voltage", group.attrs)
            self.assertEqual(dataset["3"].attrs["Collision Voltage"], 20)
            self.assertEqual(dataset["4"].attrs["Collision Voltage"], 30)

    def test_parse_multiple_accepts_absent_and_short_voltage_tables(self):
        source = self.make_source("ordinary.raw")
        for volts, label in ((None, "timestart"), ([[10]], "Collision Voltage")):
            with self.subTest(volts=volts):
                result = FileParser.parse_multiple([str(source)], 1, self.directory, 0, 2,
                                                   voltsarr=volts, outputname="range")
                with h5py.File(result) as hdf:
                    dataset = hdf["ms_dataset"]
                    self.assertEqual(dataset.attrs["v1name"], label)
                    self.assertEqual(dataset.attrs["num"], 2)
                    self.assertNotIn("Collision Voltage", dataset["1"].attrs)
                    self.assertEqual(dataset["1"].attrs["timemid"], 1.5)

    def test_empty_selections_and_timepoint_exports_without_a_ramp(self):
        self.assertIsNone(FileParser.extract_scans_multiple_files([], []))
        self.assertIsNone(FileParser.extract_timepoints([], []))
        source = self.make_source("ordinary.raw")
        result = FileParser.extract_timepoints([source.name], [self.directory], 0, 1)
        with h5py.File(result) as hdf:
            self.assertEqual(hdf["ms_dataset"].attrs["v1name"], "timestart")
            self.assertEqual(hdf["ms_dataset/0"].attrs["Original File"], source.name)

    def test_extract_multi_file_scans_resolves_end_and_metadata_per_file(self):
        files = ["missing.raw", "empty.raw", "short.raw", "long.raw"]
        for filename in files[1:]:
            self.make_source(filename)
        readers = [Mock() for _ in files[1:]]
        for reader, limit, intensity in zip(readers, (3, 5, 9), (0, 2, 6)):
            reader.get_max_scan.return_value = limit
            reader.get_avg_scan.return_value = np.array([[400., intensity]]) if intensity else None
            reader.get_times_from_scans.return_value = (0.5, 1, 1.5)
        self.create_importer.side_effect = readers
        output = FileParser.extract_scans_multiple_files(
            files, [self.directory] * len(files), startscan="1.0", endscan=-1,
            vars=[["missing"], ["empty"], ["short"], ["long"]], keys={"position": 0})
        for reader, limit in zip(readers, (3, 5, 9)):
            reader.get_avg_scan.assert_called_once_with(scan_range=(1, limit))
        with h5py.File(output) as hdf:
            dataset = hdf["ms_dataset"]
            self.assertEqual(dict(dataset.attrs), {"num": 2, "v1name": "Position", "v2name": "Original File"})
            for index, filename, limit, intensity in zip(range(2), files[2:], (5, 9), (2, 6)):
                group = dataset[str(index)]
                self.assertEqual(dict(group.attrs),
                                 {"Original File": filename, "position": Path(filename).stem,
                                  "scanstart": 1, "scanend": limit, "timestart": 0.5, "timemid": 1, "timeend": 1.5})
                np.testing.assert_array_equal(group["raw_data"], [[400, intensity]])

    def test_extract_multi_file_scans_preserves_existing_project_config(self):
        source = self.make_source("sample.raw")
        output = self.directory / "existing.hdf5"
        with h5py.File(output, "w") as hdf:
            hdf.create_group("config").attrs["marker"] = True
            hdf.create_group("ms_dataset/0").attrs["marker"] = True
            hdf.create_group("ms_dataset/9")
        result = FileParser.extract_scans_multiple_files([source.name], [self.directory],
                                                         endscan=3, existing_path=output, vars=[[]])
        self.assertEqual(result, output)
        with h5py.File(output) as hdf:
            dataset = hdf["ms_dataset"]
            self.assertEqual(dataset.attrs["v1name"], "timemid")
            self.assertTrue(dataset["0"].attrs["marker"])
            self.assertEqual(dataset.attrs["num"], 1)
            self.assertTrue(hdf["config"].attrs["marker"])
        combined = self.directory / "Combined.hdf5"
        with h5py.File(combined, "w") as hdf:
            hdf.create_group("ms_dataset/9")
        FileParser.extract_scans_multiple_files([source.name], [self.directory])
        with h5py.File(combined) as hdf:
            self.assertEqual(list(hdf["ms_dataset"]), ["0"])
        self.reader.get_max_scan.assert_not_called()

    def test_get_files_extracts_only_mzml_and_forwards_options(self):
        self.make_source("sample.mzML")
        self.make_source("sample.txt")
        with patch.object(FileParser, "extract") as extract:
            FileParser.get_files(self.directory, timestep=0.5, output="hdf5")
        extract.assert_called_once_with("sample.mzML", self.directory, timestep=0.5, output="hdf5")

    def test_dia_ptcr_replaces_groups_and_closes_importer_even_on_failure(self):
        source = self.make_source("sample_DIA_PTCR.raw")
        project = dia_ptcr.project_path(source)
        with h5py.File(project, "w") as hdf:
            hdf.create_group("ms_dataset/5")
        with patch.object(dia_ptcr, "DIAPTCRScans") as scans:
            attrs = {dia_ptcr.SETPOINT: 400, dia_ptcr.WIDTH: 5}
            scans.return_value.spectra.return_value = [(self.spectrum, attrs)]
            self.assertEqual(FileParser.extract_dia_ptcr(source), project)
            with h5py.File(project) as hdf:
                dataset = hdf["ms_dataset"]
                self.assertEqual(list(dataset), ["0"])
                self.assertEqual(dataset["0"].attrs["name"], "400")
                np.testing.assert_array_equal(dataset["0/raw_data"], self.spectrum)
            scans.return_value.spectra.side_effect = ValueError("invalid isolation window")
            with self.assertRaisesRegex(ValueError, "invalid isolation window"):
                FileParser.extract_dia_ptcr(source)
        self.assertEqual(self.reader.close.call_count, 2)

    def test_script_example_handles_missing_demo_input(self):
        with patch.object(FileParser.os.path, "isfile", return_value=False), \
                patch.object(FileParser.os.path, "isdir", return_value=False), self.assertRaises(SystemExit):
            runpy.run_path(FileParser.__file__, run_name="__main__")
