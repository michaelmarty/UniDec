from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from unidec.modules.peakstructure import Peaks
from unidec.modules.unidec_data import ChromatogramContainer, DataContainer, OligomerContainer, ofile_reader


class TestDataContainer(unittest.TestCase):
    def test_ms_and_imms_round_trip_returns_arrays_and_replaces_old_datasets(self):
        expected = (
            ("ms_data", "raw_data_ms", "rawdata", [[100, 8], [110, 12]]),
            ("ms_data", "fit_data", "fitdat", [7, 11]),
            ("ms_data", "processed_data", "data2", [[100, 6], [110, 10]]),
            ("ms_data", "fwhm", "fwhmlist", [.5, 1.5]),
            ("ms_data", "mass_data", "massdat", [[300, 5]]),
            ("ms_data", "mz_grid", "mzgrid", [1, 2, 3, 4]),
            ("ms_data", "mass_grid", "massgrid", [1, 2]),
            ("ms_data", "charges", "ztab", [2, 3]),
            ("ms_data", "baseline", "baseline", [2, 2]),
            ("imms_data", "raw_data_imms", "rawdata3", [[100, 3, 8]]),
            ("imms_data", "fit_data_2d", "fitdat2d", [7]),
            ("imms_data", "processed_data_2d", "data3", [[100, 3, 6]]),
            ("imms_data", "mass_ccs_grid", "massccs", [[300, 20, 5]]),
            ("imms_data", "ccs_charge_grid", "ccsz", [[20, 2, 5]]),
            ("imms_data", "ccs_data", "ccsdata", [[20, 5]]),
        )
        original = DataContainer()
        restored = DataContainer()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.hdf5"
            original.write_hdf5(path)
            for _, _, field, values in expected:
                setattr(original, field, np.array(values))
            original.write_hdf5(path)
            restored.read_hdf5(path)
            with h5py.File(path, "r") as stored:
                for group, dataset, field, values in expected:
                    with self.subTest(field=field):
                        self.assertIsInstance(getattr(restored, field), np.ndarray)
                        np.testing.assert_array_equal(stored[group][dataset][:], values)
                        np.testing.assert_array_equal(getattr(restored, field), values)

    def test_legacy_ms_only_file_clears_absent_arrays(self):
        data = DataContainer()
        data.rawdata3 = np.ones((2, 3))
        data.fwhmlist = np.ones(2)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "legacy.hdf5"
            with h5py.File(path, "w") as hdf:
                hdf.create_group("ms_data")["raw_data_ms"] = [[100, 2]]
            data.read_hdf5(path)
        np.testing.assert_array_equal(data.rawdata, [[100, 2]])
        self.assertEqual(data.rawdata3.size, 0)
        self.assertEqual(data.fwhmlist.size, 0)


class TestOligomerContainer(unittest.TestCase):
    def test_loads_named_oligomers_and_filters_isolated_alternatives(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "oligos.txt"
            path.write_text("100 10 0 3 His tag\n  \n100 20 0 1 Other\n", encoding="utf-8")
            rows = ofile_reader(path)
        self.assertEqual(rows[:, 4].tolist(), ["His tag", "Other"])
        container = OligomerContainer()
        container.make_oligomers(True, rows, minsites=1, maxsites=2)
        np.testing.assert_array_equal(container.oligomasslist, [110, 120, 120])
        peaks = Peaks()
        peaks.add_peaks([[110, 1], [120, 2], [125, 3]])
        masses, indexes, counts = container.get_alts(peaks, tolerance=5)
        np.testing.assert_array_equal(masses[1], [120, 120])
        np.testing.assert_array_equal(indexes[1], [[2, 0], [0, 1]])
        np.testing.assert_array_equal(counts, [1, 2, 0])

    def test_glyco_filter_and_empty_isolated_candidates(self):
        rows = [[100, 10, 0, 1, "SA"], [0, 20, 0, 1, "Hex"], [0, 30, 0, 1, "GlcNAc"]]
        container = OligomerContainer()
        container.make_oligomers(oligomerlist=rows)
        container.pair_glyco()
        np.testing.assert_array_equal(container.oligomasslist, [100, 130, 120, 150, 160])
        np.testing.assert_array_equal(container.oligonames[-1], [1, 1, 1])
        container.make_oligomers(True, [[0, 0, 0, 0, "Empty"]], minsites=1, maxsites=2)
        self.assertEqual(container.oligonames.shape, (0, 1))


class TestChromatogramContainer(unittest.TestCase):
    def setUp(self):
        self.container = ChromatogramContainer()
        self.trace = np.array([[1, 3], [2, 4]])

    def test_serializes_default_labels_and_ranges(self):
        chrom = self.container.add_chromatogram(
            self.trace, decondat=self.trace, ccsdat=self.trace, mzrange=[50, 60], zrange=[2, 4],
            color="#111111", index=7)
        self.assertIs(chrom.decondat, self.trace)
        self.assertIs(chrom.ccsdat, self.trace)
        self.assertEqual(chrom.sum, 7)
        self.assertEqual(chrom.label, "m/z: 50-60 z: 2-4")
        self.assertEqual(self.container.to_array().tolist(), [
            ["m/z: 50-60 z: 2-4", "#111111", "7", "50", "60", "2", "4", "7", "False",
             "-1", "-1", "-1", "-1", "-1", "-1", "False", "True"]])

    def test_preserves_mass_and_swoop_modes_and_ignores_short_ranges(self):
        explicit_mass = self.container.add_chromatogram(self.trace, label="mass", massmode=True)
        inferred_mass = self.container.add_chromatogram(self.trace, label="window", massrange=[100, 120])
        swoop = self.container.add_chromatogram(self.trace, sarray=[55, 2, 1, 3], massrange=[100, 120])
        self.assertTrue(explicit_mass.massmode)
        self.assertTrue(inferred_mass.massmode)
        self.assertTrue(swoop.swoopmode)
        self.assertFalse(swoop.massmode)
        self.assertEqual(swoop.label, "Swoop m/z: 55 z: 2")
        for name, window, sarray in (("short", [5], [55, 2]), ("unset", [-1, 5], [-1, 2, 1, 3]),
                                     ("unset charge", [-1, 5], [55, -1, 1, 3])):
            with self.subTest(name=name):
                chrom = self.container.add_chromatogram(
                    self.trace, label=name, mzrange=window, zrange=window, massrange=window, sarray=sarray)
                self.assertEqual(chrom.mzrange, [-1, -1])
                self.assertEqual(chrom.zrange, [-1, -1])
                self.assertEqual(chrom.massrange, [-1, -1])
                self.assertFalse(chrom.swoopmode)
                self.assertEqual(chrom.sarray, [-1] * 4)
        self.assertEqual(self.container.to_array().shape, (6, 17))
        self.container.clear()
        self.assertEqual(self.container.to_array().size, 0)

    def test_replaces_existing_label_and_appends_to_legacy_object_array(self):
        original = self.container.add_chromatogram(self.trace, label="original")
        self.container.chromatograms = np.array([original], dtype=object)
        second = self.container.add_chromatogram(self.trace, label="replacement")
        replacement = self.container.add_chromatogram(self.trace * 2, label=second.label)
        self.assertEqual(list(self.container.chromatograms), [original, replacement])
        self.assertEqual(replacement.sum, 14)
