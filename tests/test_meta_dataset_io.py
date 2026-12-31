import tempfile
import unittest
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import h5py
import numpy as np

from unidec.metaunidec.mudstruct import MetaDataSet, Spectrum


class TestMetaDataSetIO(unittest.TestCase):
    @staticmethod
    def _engine():
        config = SimpleNamespace(dtype=np.float32, datanorm=0, masslb=0.0, massub=1000.0)
        return SimpleNamespace(config=config)

    def _new_grid_collection(self, path):
        dataset = MetaDataSet(self._engine())
        dataset.new_file(str(path))
        dataset.add_data(np.array([[100.0, 1.0]]), name="first", export=False)
        dataset.add_data(np.array([[101.0, 2.0]]), name="second", export=False)
        return dataset

    @staticmethod
    def _write_grid_results(path, scans, offset=0):
        mass_grid = np.array([[1, 2, 3], [4, 5, 6]])[:scans] + offset
        mz_grid = np.array([[7, 8], [9, 10]])[:scans] + offset
        with h5py.File(path, "a") as hdf:
            group = hdf["ms_dataset"]
            for prefix, axis, grid in (("mass", [200, 210, 220], mass_grid), ("mz", [100, 101], mz_grid)):
                for suffix, values in (("axis", axis), ("sum", grid.sum(axis=0)), ("grid", grid.ravel())):
                    key = f"{prefix}_{suffix}"
                    if key in group:
                        del group[key]
                    group[key] = values
            if "peaks" in hdf:
                del hdf["peaks"]
            peaks = hdf.create_group("peaks")
            peaks["peakdata"] = [[210, 50 + offset]]
            peaks["extracts"] = np.array([[2, 5]])[:, :scans] + offset

    def test_import_grids_and_peaks_reuses_matching_saved_results(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "grids.hdf5")
            dataset = self._new_grid_collection(path)
            self._write_grid_results(path, scans=2)
            dataset.eng.make_grids = Mock()

            dataset.import_grids_and_peaks(refresh=False)

            dataset.eng.make_grids.assert_not_called()
            np.testing.assert_array_equal(dataset.massdat, [[200, 5], [210, 7], [220, 9]])
            np.testing.assert_array_equal(dataset.mzdat, [[100, 16], [101, 18]])
            np.testing.assert_array_equal(dataset.massgrid, [
                [[200, 1], [210, 2], [220, 3]], [[200, 4], [210, 5], [220, 6]],
            ])
            np.testing.assert_array_equal(dataset.mzgrid, [[[100, 7], [101, 8]], [[100, 9], [101, 10]]])
            np.testing.assert_array_equal(dataset.peaks, [[210, 50]])
            np.testing.assert_array_equal(dataset.exgrid, [[2], [5]])
            np.testing.assert_array_equal(dataset.exvals, [210])

    def test_import_grids_and_peaks_refreshes_matching_saved_results(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "grids.hdf5")
            dataset = self._new_grid_collection(path)
            self._write_grid_results(path, scans=2)
            dataset.eng.make_grids = Mock(side_effect=lambda: self._write_grid_results(path, scans=2, offset=10))

            dataset.import_grids_and_peaks()

            dataset.eng.make_grids.assert_called_once_with()
            np.testing.assert_array_equal(dataset.massgrid[:, :, 1], [[11, 12, 13], [14, 15, 16]])
            np.testing.assert_array_equal(dataset.mzgrid[:, :, 1], [[17, 18], [19, 20]])
            np.testing.assert_array_equal(dataset.peaks, [[210, 60]])
            np.testing.assert_array_equal(dataset.exgrid, [[12], [15]])

    def test_import_grids_and_peaks_exports_and_rebuilds_after_scan_count_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "grids.hdf5")
            dataset = self._new_grid_collection(path)
            self._write_grid_results(path, scans=1)

            def rebuild_grids():
                with h5py.File(path, "r") as hdf:
                    group = hdf["ms_dataset"]
                    self.assertEqual(group.attrs["num"], 2)
                    self.assertEqual(group["1"].attrs["name"], "second")
                    np.testing.assert_array_equal(group["1/raw_data"], [[101, 2]])
                self._write_grid_results(path, scans=2, offset=20)

            dataset.eng.make_grids = Mock(side_effect=rebuild_grids)

            dataset.import_grids_and_peaks(refresh=False)

            dataset.eng.make_grids.assert_called_once_with()
            np.testing.assert_array_equal(dataset.massgrid[:, :, 1], [[21, 22, 23], [24, 25, 26]])
            np.testing.assert_array_equal(dataset.mzgrid[:, :, 1], [[27, 28], [29, 30]])
            np.testing.assert_array_equal(dataset.peaks, [[210, 70]])
            np.testing.assert_array_equal(dataset.exgrid, [[22], [25]])

    def test_import_grids_and_peaks_skips_empty_collection(self):
        dataset = MetaDataSet(self._engine())
        dataset.eng.make_grids = Mock()

        dataset.import_grids_and_peaks()

        dataset.eng.make_grids.assert_not_called()
        self.assertIsNone(dataset.filename)

    def test_missing_or_malformed_grid_reloads_even_when_the_other_grid_is_valid(self):
        for prefix, valid_prefix, intensities in (("mass", "mz", [[7, 8], [9, 10]]),
                                                  ("mz", "mass", [[1, 2, 3], [4, 5, 6]])):
            for damage in ("missing", "truncated", "overlong"):
                with self.subTest(grid=prefix, damage=damage), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory, "incomplete-grids.hdf5")
                    dataset = self._new_grid_collection(path)
                    self._write_grid_results(path, scans=2)
                    with h5py.File(path, "a") as hdf:
                        group = hdf["ms_dataset"]
                        key = f"{prefix}_grid"
                        values = group[key][:]
                        del group[key]
                        if damage == "truncated":
                            group[key] = values[:-1]
                        elif damage == "overlong":
                            group[key] = np.append(values, 1)

                    self.assertEqual(dataset.import_grids(), 0)
                    self.assertEqual(np.size(getattr(dataset, f"{prefix}grid")), 0)
                    np.testing.assert_array_equal(getattr(dataset, f"{valid_prefix}grid")[:, :, 1], intensities)
                    dataset.eng.make_grids = Mock(side_effect=lambda: self._write_grid_results(path, scans=2))

                    dataset.import_grids_and_peaks(refresh=False)

                    dataset.eng.make_grids.assert_called_once_with()
                    np.testing.assert_array_equal(dataset.massgrid[:, :, 1], [[1, 2, 3], [4, 5, 6]])
                    np.testing.assert_array_equal(dataset.mzgrid[:, :, 1], [[7, 8], [9, 10]])
                    np.testing.assert_array_equal(dataset.exgrid, [[2], [5]])

    def test_add_data_normalizes_processed_copy_and_exports_collision_metadata(self):
        engine = self._engine()
        engine.config.datanorm = 1
        dataset = MetaDataSet(engine)
        expected_raw = [[100.0, 2.0], [101.0, 8.0]]
        raw = np.array(expected_raw)
        expected_processed = [[100.0, 0.25], [101.0, 1.0]]

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "dataset.hdf5")
            dataset.new_file(str(path))
            dataset.add_data(raw, name="sample_CID_12.5.txt", attrs={"Replicate": 2})
            dataset.add_data(raw, name="sample_SID_25.txt")

            np.testing.assert_array_equal(raw, expected_raw)
            np.testing.assert_array_equal(dataset.var1, [12.5, 25.0])
            self.assertEqual(dataset.len, 2)
            with h5py.File(path, "r") as hdf:
                group = hdf["ms_dataset"]
                self.assertEqual(group.attrs["num"], 2)
                self.assertEqual(group.attrs["v1name"], "Collision Voltage")
                first = group["0"]
                self.assertEqual(first.attrs["name"], "sample_CID_12.5.txt")
                self.assertEqual(first.attrs["Collision Voltage"], 12.5)
                self.assertEqual(first.attrs["Replicate"], 2)
                self.assertEqual(group["1"].attrs["Collision Voltage"], 25.0)
                np.testing.assert_array_equal(first["raw_data"], expected_raw)
                np.testing.assert_array_equal(first["processed_data"], expected_processed)

    def test_add_data_uses_temperature_from_filename_and_preserves_unscaled_data(self):
        dataset = MetaDataSet(self._engine())
        raw = np.array([[100.0, 8.0]])

        dataset.add_data(raw, name="sample_TEMP_37.5.txt", export=False)

        self.assertEqual(dataset.v1name, "Temperature")
        self.assertEqual(dataset.spectra[0].var1, 37.5)
        np.testing.assert_array_equal(dataset.spectra[0].data2, [[100.0, 8.0]])

    def test_add_data_keeps_spectrum_when_filename_metadata_cannot_be_parsed(self):
        for name, v1name in (("sample_CID.txt", "Collision Voltage"), ("sample_TEMP_unknown.txt", "Variable 1")):
            with self.subTest(name=name):
                dataset = MetaDataSet(self._engine())
                raw = np.array([[100.0, 8.0]])

                dataset.add_data(raw, name=name, export=False)

                self.assertEqual(dataset.len, 1)
                self.assertEqual(dataset.v1name, v1name)
                self.assertEqual(dataset.spectra[0].name, name)
                self.assertEqual(dataset.spectra[0].var1, 0)
                np.testing.assert_array_equal(dataset.spectra[0].rawdata, raw)

    def test_add_data_preserves_empty_spectrum_when_normalization_is_enabled(self):
        engine = self._engine()
        engine.config.datanorm = 1
        dataset = MetaDataSet(engine)

        dataset.add_data(np.empty((0, 2)), export=False)

        self.assertEqual(dataset.len, 1)
        self.assertEqual(dataset.spectra[0].rawdata.shape, (0, 2))
        self.assertEqual(dataset.spectra[0].data2.shape, (0, 2))

    def test_create_reopen_remove_reindex_and_variable_metadata(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "dataset.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.new_file(str(path))
            dataset.v1name = "Collision Voltage"
            dataset.v2name = "Replicate"
            dataset.add_data(np.array([[100.0, 1.0], [101.0, 2.0]]), name="first", export=False)
            dataset.add_data(np.array([[200.0, 3.0], [201.0, 4.0]]), name="second", export=False)
            dataset.spectra[0].var1, dataset.spectra[0].var2 = 10.0, 1.0
            dataset.spectra[1].var1, dataset.spectra[1].var2 = 20.0, 2.0
            dataset.export_hdf5()

            with h5py.File(path, "r") as hdf:
                self.assertEqual(hdf["ms_dataset"].attrs["num"], 2)
                self.assertEqual(sorted(hdf["ms_dataset"].keys()), ["0", "1"])
                self.assertEqual(hdf["ms_dataset/0/raw_data"].shape, (2, 2))
                self.assertEqual(hdf["ms_dataset/1"].attrs["name"], "second")

            reopened = MetaDataSet(self._engine())
            reopened.import_hdf5(str(path))
            self.assertEqual([s.name for s in reopened.spectra], ["first", "second"])
            np.testing.assert_array_equal(reopened.var1, [10.0, 20.0])
            np.testing.assert_array_equal(reopened.var2, [1.0, 2.0])
            np.testing.assert_array_equal(reopened.spectra[1].rawdata, [[200.0, 3.0], [201.0, 4.0]])

            reopened.remove_data([0])
            reopened.import_hdf5(str(path))
            self.assertEqual(reopened.len, 1)
            self.assertEqual(len(reopened.spectra), 1)
            self.assertEqual(reopened.spectra[0].index, "0")
            self.assertEqual(reopened.spectra[0].name, "second")
            with h5py.File(path, "r") as hdf:
                self.assertEqual(sorted(hdf["ms_dataset"].keys()), ["0"])
                self.assertEqual(hdf["ms_dataset"].attrs["num"], 1)

    def test_export_vars_saves_edits_without_rewriting_spectral_data(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "metadata.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.new_file(str(path))
            dataset.add_data(np.array([[100.0, 1.0], [101.0, 2.0]]), name="original")
            spectrum = dataset.spectra[0]
            dataset.v1name, dataset.v2name = "Energy", "Batch"
            spectrum.var1, spectrum.var2 = 12.5, "control"
            spectrum.name = "edited"
            spectrum.rawdata[0, 1] = 99
            spectrum.data2[0, 1] = 98

            dataset.export_vars()

            reopened = MetaDataSet(self._engine())
            reopened.import_hdf5(str(path))
            self.assertEqual((reopened.v1name, reopened.v2name), ("Energy", "Batch"))
            self.assertEqual(reopened.spectra[0].name, "edited")
            np.testing.assert_array_equal(reopened.var1, [12.5])
            np.testing.assert_array_equal(reopened.var2, ["control"])
            np.testing.assert_array_equal(reopened.spectra[0].rawdata, [[100, 1], [101, 2]])
            np.testing.assert_array_equal(reopened.spectra[0].data2, [[100, 1], [101, 2]])

    def test_export_vars_leaves_all_saved_metadata_untouched_if_a_spectrum_is_ignored(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "ignored.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.new_file(str(path))
            raw = np.array([[100.0, 1.0]])
            dataset.add_data(raw, name="first", export=False)
            dataset.add_data(raw, name="second", export=False)
            dataset.spectra[0].var1 = 10
            dataset.spectra[1].var1 = 20
            dataset.export_hdf5()
            dataset.spectra[0].var1 = 99
            dataset.spectra[1].ignore = 1
            dataset.v1name = "Edited axis"

            dataset.export_vars()

            reopened = MetaDataSet(self._engine())
            reopened.import_hdf5(str(path))
            self.assertEqual(reopened.v1name, "Variable 1")
            np.testing.assert_array_equal(reopened.var1, [10, 20])

    def test_import_vars_uses_legacy_numeric_text_and_missing_attributes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "legacy-metadata.hdf5")
            with h5py.File(path, "w") as hdf:
                group = hdf.create_group("ms_dataset")
                group.attrs["v1name"] = np.bytes_("Energy")
                for index, attrs in enumerate(({"Energy": "12.5", "Variable 2": "2", "name": "first"},
                                               {"Energy": "None"}, {})):
                    spectrum = group.create_group(str(index))
                    spectrum["raw_data"] = [[100, 1]]
                    spectrum.attrs.update(attrs)

            dataset = MetaDataSet(self._engine())
            dataset.import_hdf5(str(path), speedy=True)

            self.assertEqual((dataset.v1name, dataset.v2name), ("Energy", "Variable 2"))
            self.assertEqual([spectrum.name for spectrum in dataset.spectra], ["first", "", ""])
            np.testing.assert_array_equal(dataset.var1, [12.5, 1, 2])
            np.testing.assert_array_equal(dataset.var2, [2, 0, 0])
            self.assertEqual(dataset.var1.dtype.kind, "f")
            self.assertEqual(dataset.var2.dtype.kind, "f")
            with h5py.File(path, "r") as hdf:
                self.assertNotIn("v2name", hdf["ms_dataset"].attrs)

    def test_import_vars_switches_to_existing_attributes_and_persists_axis_names(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "axes.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.new_file(str(path))
            raw = np.array([[100.0, 1.0]])
            dataset.add_data(raw, name="first", attrs={"Temperature": "37.5", "Batch": "control"})
            dataset.add_data(raw, name="second", attrs={"Temperature": "40", "Batch": "treated"})
            dataset.v1name, dataset.v2name = "Temperature", "Batch"

            dataset.import_vars(get_vnames=False)

            np.testing.assert_array_equal(dataset.var1, [37.5, 40])
            np.testing.assert_array_equal(dataset.var2, ["control", "treated"])
            reopened = MetaDataSet(self._engine())
            reopened.import_hdf5(str(path))
            self.assertEqual((reopened.v1name, reopened.v2name), ("Temperature", "Batch"))
            np.testing.assert_array_equal(reopened.var1, [37.5, 40])
            np.testing.assert_array_equal(reopened.var2, ["control", "treated"])

    def test_fresh_spectrum_keeps_zero_mass_placeholder_without_warning(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "dataset.hdf5")
            engine = self._engine()
            engine.config.datanorm = 1
            dataset = MetaDataSet(engine)
            dataset.new_file(str(path))
            raw = np.array([[100.0, 1.0], [101.0, 2.0]])
            dataset.add_data(raw, name="fresh", export=False)
            dataset.add_data(raw, name="deconvolved", export=False)
            dataset.spectra[1].massdat = np.array([[300.0, 2.0], [310.0, 4.0]])
            dataset.export_hdf5()
            with h5py.File(path, "a") as hdf:
                for name, values in (("processed_data", raw), ("charge_data", [[5.0, 1.0], [6.0, 4.0]])):
                    if name in hdf["ms_dataset/1"]:
                        del hdf["ms_dataset/1"][name]
                    hdf["ms_dataset/1"][name] = values

            reopened = MetaDataSet(engine)
            with warnings.catch_warnings(record=True) as recorded:
                warnings.simplefilter("always", RuntimeWarning)
                reopened.import_hdf5(str(path))

            self.assertEqual([str(w.message) for w in recorded if w.category is RuntimeWarning], [])
            np.testing.assert_array_equal(reopened.spectra[0].massdat, [[0.0, 0.0], [1000.0, 0.0]])
            np.testing.assert_array_equal(reopened.spectra[1].massdat, [[300.0, 0.5], [310.0, 1.0]])
            np.testing.assert_array_equal(reopened.spectra[1].data2, [[100.0, 0.5], [101.0, 1.0]])
            np.testing.assert_array_equal(reopened.spectra[1].zdata, [[5.0, 0.25], [6.0, 1.0]])
            np.testing.assert_array_equal(reopened.spectra[1].ztab, [5, 6])

    def test_missing_optional_spectrum_datasets_load_as_empty(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "minimal.hdf5")
            with h5py.File(path, "w") as hdf:
                group = hdf.create_group("ms_dataset")
                group.attrs["num"] = 1
                spectrum = group.create_group("0")
                spectrum.create_dataset("raw_data", data=np.array([[100.0, 1.0]], dtype=np.float32))
                spectrum.attrs["name"] = "minimal"
                hdf.create_group("config")

            dataset = MetaDataSet(self._engine())
            dataset.import_hdf5(str(path))
            self.assertEqual(dataset.spectra[0].name, "minimal")
            np.testing.assert_array_equal(dataset.spectra[0].data2, [[100.0, 1.0]])
            self.assertEqual(dataset.spectra[0].massdat.size, 0)
            self.assertEqual(dataset.spectra[0].mzgrid.size, 0)
            self.assertEqual(dataset.spectra[0].massgrid.size, 0)

            with h5py.File(path, "r") as hdf:
                self.assertNotIn("v1name", hdf["ms_dataset"].attrs)
                self.assertNotIn("v2name", hdf["ms_dataset"].attrs)

    def test_missing_required_structure_rejects_collection_without_modifying_file(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "invalid.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("unrelated")

            dataset = MetaDataSet(self._engine())
            with self.assertRaisesRegex(ValueError, "missing the ms_dataset group"):
                dataset.import_hdf5(str(path))
            self.assertIsNone(dataset.filename)
            with h5py.File(path, "r") as hdf:
                self.assertEqual(list(hdf.keys()), ["unrelated"])

    def test_invalid_raw_data_rejects_entire_collection_in_full_and_speedy_modes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "invalid-raw-data.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.new_file(str(path))
            dataset.add_data(np.array([[100.0, 1.0]], dtype=np.float32), name="first", export=False)
            dataset.add_data(np.array([[200.0, 2.0]], dtype=np.float32), name="second", export=False)
            dataset.export_hdf5()
            dataset.import_hdf5(str(path))
            original_first = dataset.spectra[0]
            original_rawdata = original_first.rawdata.copy()

            with h5py.File(path, "a") as hdf:
                hdf["ms_dataset/0/raw_data"][:] = [[999.0, 9.0]]
                del hdf["ms_dataset/1/raw_data"]

            for speedy in (False, True):
                with self.subTest(speedy=speedy):
                    with self.assertRaisesRegex(ValueError, "spectrum 1.*raw_data"):
                        dataset.import_hdf5(str(path), speedy=speedy)
                    self.assertIs(dataset.spectra[0], original_first)
                    np.testing.assert_array_equal(dataset.spectra[0].rawdata, original_rawdata)

            with h5py.File(path, "a") as hdf:
                hdf["ms_dataset/1"].create_dataset("raw_data", data=np.ones((2, 3), dtype=np.float32))
            with self.assertRaisesRegex(ValueError, r"raw_data must have shape \(N, 2\)"):
                dataset.import_hdf5(str(path))

    def test_reused_object_tracks_external_membership_growth_and_shrinkage(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "external-edits.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.new_file(str(path))
            dataset.v1name = "Variable 1"
            dataset.add_data(np.array([[100.0, 1.0]]), name="first", export=False)
            dataset.spectra[0].var1 = 10.0
            dataset.export_hdf5()
            dataset.import_hdf5(str(path))

            with h5py.File(path, "a") as hdf:
                group = hdf["ms_dataset"]
                second = group.create_group("1")
                second.create_dataset("raw_data", data=np.array([[200.0, 2.0]], dtype=np.float32))
                second.create_dataset("processed_data", data=np.array([[200.0, 2.0]], dtype=np.float32))
                second.attrs["name"] = "second"
                second.attrs["Variable 1"] = 20.0
                group.attrs["num"] = 2

            dataset.import_hdf5(str(path))
            self.assertEqual(dataset.len, 2)
            self.assertEqual([int(s.index) for s in dataset.spectra], [0, 1])
            self.assertEqual([s.name for s in dataset.spectra], ["first", "second"])
            np.testing.assert_array_equal(dataset.var1, [10.0, 20.0])
            np.testing.assert_array_equal(dataset.spectra[1].rawdata, [[200.0, 2.0]])

            with h5py.File(path, "a") as hdf:
                del hdf["ms_dataset/0"]
                hdf.move("ms_dataset/1", "ms_dataset/0")
                hdf["ms_dataset"].attrs["num"] = 1

            dataset.import_hdf5(str(path))
            self.assertEqual(dataset.len, 1)
            self.assertEqual(len(dataset.spectra), 1)
            self.assertEqual(int(dataset.spectra[0].index), 0)
            self.assertEqual(dataset.spectra[0].name, "second")
            np.testing.assert_array_equal(dataset.var1, [20.0])
            np.testing.assert_array_equal(dataset.spectra[0].rawdata, [[200.0, 2.0]])


    def test_export_without_destination_leaves_collection_in_memory(self):
        dataset = MetaDataSet(self._engine())
        dataset.add_data(np.array([[100.0, 2.0]]), export=False)
        with patch("builtins.print") as output:
            dataset.export_hdf5()
        output.assert_called_once_with("Error: No HDF5 file present. Please create an HDF5 file first")
        self.assertIsNone(dataset.filename)
        self.assertEqual(dataset.len, 1)

    def test_export_can_replace_a_missing_group_and_new_file_resets_it(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "collection.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.add_data(np.array([[100.0, 2.0]]), export=False)
            dataset.export_hdf5(path, delete=True)
            self.assertEqual(dataset.filename, path)
            with h5py.File(path, "r") as hdf:
                np.testing.assert_array_equal(hdf["ms_dataset/0/raw_data"][:], [[100, 2]])
            dataset.new_file(path)
            self.assertEqual(dataset.spectra, [])
            with h5py.File(path, "r") as hdf:
                self.assertEqual(list(hdf["ms_dataset"]), [])

    def test_add_file_accepts_directory_and_basename(self):
        with tempfile.TemporaryDirectory() as directory:
            data_path = Path(directory, "sample_CID_20.txt")
            np.savetxt(data_path, [[100, 2], [101, 3]])
            dataset = MetaDataSet(self._engine())
            dataset.new_file(Path(directory, "collection.hdf5"))
            for arguments in (dict(filename=data_path.name, dirname=directory), dict(path=str(data_path))):
                with self.subTest(arguments=arguments):
                    dataset.add_file(**arguments)
                    spectrum = dataset.spectra[-1]
                    self.assertEqual(spectrum.name, data_path.name)
                    self.assertEqual(spectrum.var1, 20)
                    np.testing.assert_array_equal(spectrum.rawdata, [[100, 2], [101, 3]])

    def test_add_data_without_a_name_keeps_the_spectrum(self):
        dataset = MetaDataSet(self._engine())
        raw = np.array([[100.0, 2.0]])
        with patch("builtins.print") as output:
            dataset.add_data(raw, name=None, export=False)
        self.assertEqual(output.call_args_list[-2].args[0], "Error in parsing collision voltage:")
        self.assertIsNone(dataset.spectra[0].name)
        np.testing.assert_array_equal(dataset.spectra[0].data2, raw)

    def test_spectrum_selection_and_attributes_follow_collection_order(self):
        dataset = MetaDataSet(self._engine())
        self.assertEqual(dataset.get_spectra(), [])
        self.assertEqual(dataset.get_max_data2(), 0)
        np.testing.assert_array_equal(dataset.get_bool(), [])
        np.testing.assert_array_equal(dataset.get_attr("Batch"), [])
        dataset.add_data(np.array([[100.0, 2.0]]), attrs={"Batch": "control"}, export=False)
        dataset.add_data(np.array([[101.0, 5.0]]), export=False)
        dataset.add_data(np.empty((0, 2)), attrs={"Batch": "treated"}, export=False)
        first, ignored, empty = dataset.spectra
        ignored.ignore = 1
        self.assertEqual(dataset.get_spectra(), [first, empty])
        np.testing.assert_array_equal(dataset.get_bool(), [True, False, True])
        np.testing.assert_array_equal(dataset.get_attr("Batch"), ["control", None, "treated"])
        self.assertEqual(dataset.get_max_data2(), 5)
        self.assertEqual(dataset.safemax(empty), 0)

    def test_text_first_axis_survives_numeric_conversion(self):
        dataset = MetaDataSet(self._engine())
        dataset.add_data(np.array([[100.0, 1.0]]), attrs={"Variable 1": "control"}, export=False)
        dataset.update_var_array()
        np.testing.assert_array_equal(dataset.var1, ["control"])
        np.testing.assert_array_equal(dataset.var2, [0.0])

    def test_import_vars_rejects_missing_group_with_owned_and_borrowed_files(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "missing.hdf5")
            dataset = MetaDataSet(self._engine())
            dataset.filename = path
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config")
                with self.assertRaisesRegex(ValueError, "missing the ms_dataset group"):
                    dataset.import_vars(hdfobj=hdf)
                self.assertIn("config", hdf)
            with self.assertRaisesRegex(ValueError, "missing the ms_dataset group"):
                dataset.import_vars()

    def test_spectrum_reads_and_writes_using_explicit_or_remembered_path(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "spectrum.hdf5")
            engine = self._engine()
            spectrum = Spectrum("ms_dataset", 0, engine)
            raw = np.array([[100.0, 2.0], [101.0, 3.0]])
            spectrum.rawdata = raw
            spectrum.write_hdf5(path)
            spectrum.attrs["name"] = "renamed"
            spectrum.write_hdf5(vars_only=True)
            self.assertEqual(spectrum.filename, path)
            restored = Spectrum("ms_dataset", 0, engine)
            restored.read_hdf5(path)
            self.assertEqual(restored.filename, path)
            np.testing.assert_array_equal(restored.rawdata, raw)
            np.testing.assert_array_equal(restored.data2, raw)
            np.testing.assert_array_equal(restored.massdat, [[0, 0], [1000, 0]])
            self.assertEqual(restored.attrs["name"], "renamed")
            spectrum.attrs["name"] = "updated"
            spectrum.write_hdf5(vars_only=True)
            restored.read_hdf5(speedy=True)
            self.assertEqual(restored.attrs["name"], "updated")


if __name__ == "__main__":
    unittest.main()
