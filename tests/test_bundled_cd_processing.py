import tempfile
import unittest
from pathlib import Path

import numpy as np

from UniDecImporter.ImporterFactory import ImporterFactory
from unidec.modules.CDEng import UniDecCD

from tests._test_support import copy_unidec_example, require_native


class TestBundledCDProcessing(unittest.TestCase):
    def test_engine_opens_legacy_data_only_npz_cache(self):
        with tempfile.TemporaryDirectory(prefix="unidec-legacy-cd-cache-") as directory:
            path = Path(directory, "sample_rawdata.npz")
            data = np.array([
                [5000.0, 1000.0, 1.0, 10.0, 2.0],
                [5001.0, 1100.0, 2.0, 11.0, 2.0],
                [5002.0, 1200.0, 3.0, 12.0, 2.0],
            ])
            np.savez_compressed(path, data=data)

            engine = UniDecCD()
            try:
                engine.open_file(str(path))
                np.testing.assert_allclose(engine.darray, data)
                self.assertEqual(engine.config.original_file, path.name)
            finally:
                if getattr(engine, "importer", None) is not None:
                    engine.importer.close()

    def test_new_cd_run_uses_standard_names_and_versioned_cache(self):
        with tempfile.TemporaryDirectory(prefix="unidec-bundled-cd-short-") as directory:
            root = Path(directory)
            data_path = copy_unidec_example(root, "CDMS", "BgalGroEL.dmt")
            engine = UniDecCD()
            try:
                engine.open_file(str(data_path), refresh=True)
                output = root / "BgalGroEL_unidecfiles"
                self.assertEqual(Path(engine.config.confname), output / "conf.dat")
                with np.load(output / "rawdata.npz", allow_pickle=False) as cache:
                    self.assertEqual(int(cache["unidec_rawdata_version"]), 1)
                    self.assertEqual(str(cache["mode"]), "cdms")
                    self.assertEqual(str(cache["original_file"]), data_path.name)
            finally:
                if getattr(engine, "importer", None) is not None:
                    engine.importer.close()

    def test_bundled_mixture_has_finite_native_cd_scores(self):
        with tempfile.TemporaryDirectory(prefix="unidec-bundled-cd-score-") as directory:
            root = Path(directory)
            data_path = copy_unidec_example(root, "CDMS", "BgalGroEL.dmt")
            config_dir = root / "BgalGroEL_unidecfiles"
            config_dir.mkdir()
            copy_unidec_example(config_dir, "CDMS", "BgalGroEL_unidecfiles", "BgalGroEL_conf.dat")
            engine = UniDecCD()
            require_native(Path(engine.config.UniDecPath).is_file(),
                           "Packaged UniDec executable is unavailable")
            try:
                engine.open_file(str(data_path), refresh=True)
                raw_mass = ((engine.darray[:, 0] - engine.config.adductmass)
                            * engine.darray[:, 1] / engine.config.CDslope)
                engine.run_deconvolution()
                engine.pick_peaks(calc_dscore=False)
                engine.dscore()
                self.assertGreater(len(engine.pks.peaks), 0)
                masses = np.array([peak.mass for peak in engine.pks.peaks])
                # This example's calibration reads below the 466 kDa Bgal reference.
                for lower, upper in ((420000, 510000), (700000, 900000)):
                    expected = np.median(raw_mass[(raw_mass > lower) & (raw_mass < upper)])
                    picked = masses[(masses > lower) & (masses < upper)]
                    self.assertGreater(len(picked), 0)
                    for mass in picked:
                        self.assertAlmostEqual(mass, expected, delta=expected * .01)
                self.assertEqual(engine.observed.shape, engine.fit2d.shape)
                self.assertGreater(engine.pks.uniscore, 0)
                self.assertLessEqual(engine.pks.uniscore, 1)
                for peak in engine.pks.peaks:
                    self.assertTrue(np.isfinite(peak.dscore))
                    self.assertGreaterEqual(peak.dscore, 0)
                    self.assertLessEqual(peak.dscore, 1)
            finally:
                if getattr(engine, "importer", None) is not None:
                    engine.importer.close()

    def test_dmt_and_saved_npz_contain_identical_events_in_different_orders(self):
        """DMT sorts by m/z while the cached NPZ preserves acquisition order."""
        with tempfile.TemporaryDirectory(prefix="unidec-bundled-cd-readers-") as directory:
            root = Path(directory)
            dmt_dir = root / "dmt"
            npz_dir = root / "npz"
            dmt_dir.mkdir()
            npz_dir.mkdir()
            dmt_path = copy_unidec_example(dmt_dir, "CDMS", "BgalGroEL.dmt")
            npz_path = copy_unidec_example(
                npz_dir, "CDMS", "BgalGroEL_unidecfiles", "BgalGroEL_rawdata.npz"
            )

            dmt_reader = ImporterFactory.create_importer(dmt_path)
            npz_reader = ImporterFactory.create_importer(npz_path)
            try:
                dmt = dmt_reader.get_cdms_data()
                saved = npz_reader.get_cdms_data()
            finally:
                dmt_reader.close()
                npz_reader.close()

            self.assertEqual(dmt.shape, (81227, 5))
            self.assertEqual(saved.shape, (81227, 5))
            self.assertTrue(np.isfinite(dmt).all())
            self.assertTrue(np.isfinite(saved).all())
            self.assertFalse(np.array_equal(dmt, saved))
            dmt_order = np.lexsort(tuple(dmt[:, i] for i in range(4, -1, -1)))
            saved_order = np.lexsort(tuple(saved[:, i] for i in range(4, -1, -1)))
            np.testing.assert_array_equal(dmt[dmt_order], saved[saved_order])
            np.testing.assert_array_equal(dmt[:, 3], np.full(len(dmt), 5.0))
            np.testing.assert_array_equal(dmt[:, 4], np.full(len(dmt), -1.0))

    def test_dmt_configured_processing_matches_reviewed_calibration_and_populations(self):
        """The reviewed slope resolves the expected Bgal and GroEL mass populations."""
        with tempfile.TemporaryDirectory(prefix="unidec-bundled-cd-process-") as directory:
            root = Path(directory)
            dmt_path = copy_unidec_example(root, "CDMS", "BgalGroEL.dmt")
            config_dir = root / "BgalGroEL_unidecfiles"
            config_dir.mkdir()
            copy_unidec_example(
                config_dir, "CDMS", "BgalGroEL_unidecfiles", "BgalGroEL_conf.dat"
            )

            engine = UniDecCD()
            try:
                engine.open_file(str(dmt_path), refresh=True)
                original = engine.darray.copy()
                slope = engine.config.CDslope
                self.assertEqual(slope, 110750.0)
                charge = original[:, 1] / slope
                expected_mask = (
                    (original[:, 0] >= engine.config.minmz)
                    & (original[:, 0] <= engine.config.maxmz)
                    & (charge > engine.config.startz)
                    & (charge < engine.config.endz + 1)
                )

                self.assertEqual(engine.process_data(transform=True), 1)
                engine.pick_peaks(calc_dscore=False)
            finally:
                if getattr(engine, "importer", None) is not None:
                    engine.importer.close()

            self.assertEqual(len(engine.farray), int(np.count_nonzero(expected_mask)))
            np.testing.assert_allclose(engine.farray[:, 0], original[expected_mask, 0])
            np.testing.assert_allclose(engine.zarray, engine.farray[:, 1] / slope)
            self.assertEqual(engine.harray.shape, (len(engine.ztab), len(engine.mz)))
            self.assertEqual(engine.data.data2.shape, (len(engine.mz), 2))
            self.assertEqual(engine.data.massdat.ndim, 2)
            self.assertEqual(engine.data.massdat.shape[1], 2)
            self.assertTrue(np.isfinite(engine.harray).all())
            self.assertTrue(np.isfinite(engine.data.massdat).all())
            detected_masses = np.array([peak.mass for peak in engine.pks.peaks])
            for name, expected_mass in (("Bgal", 466000.0), ("GroEL", 801000.0)):
                with self.subTest(population=name):
                    self.assertTrue(
                        np.any(np.abs(detected_masses - expected_mass) <= expected_mass * 0.02),
                        f"No {name} population detected within 2% of {expected_mass:g} Da",
                    )


if __name__ == "__main__":
    unittest.main()
