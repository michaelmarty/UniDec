import shutil
import tempfile
import unittest
import zipfile
import io
from contextlib import redirect_stdout
from pathlib import Path, PureWindowsPath

import numpy as np

from unidec.engine import UniDec

from tests._test_support import (
    configure_synthetic_triangle, copy_unidec_example, require_native, synthetic_triangle,
)


class TestEngineState(unittest.TestCase):
    def test_two_saved_results_replace_later_analyses_of_edited_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            engine = UniDec(ignore_args=True, silent=True)
            require_native(Path(engine.config.UniDecPath).is_file(), "Requires native UniDec")
            states = []
            for name, mass in (("same_prefix_a", 980), ("same_prefix_b", 1000)):
                source = root / (name + ".txt")
                state = root / (name + "_snapshot.zip")
                for center in (mass, 1020):
                    np.savetxt(source, synthetic_triangle(center))
                    engine.open_file(source.name, directory, refresh=True, silent=True)
                    configure_synthetic_triangle(engine)
                    self.assertIsNone(engine.process_data(silent=True))
                    self.assertEqual(engine.run_unidec(silent=True), 0)
                    engine.pick_peaks()
                    engine.export_params(silent=True)
                    if center == mass:
                        engine.save_state(str(state))
                    else:
                        self.assertEqual(engine.pks.masses.tolist(), [1020])
                states.append((source, state, mass))

            for source, state, mass in reversed(states):
                with self.subTest(state=state.name):
                    restored = UniDec(ignore_args=True, silent=True)
                    self.assertTrue(restored.load_state(str(state)))
                    self.assertEqual(restored.config.original_file, source.name)
                    np.testing.assert_allclose(restored.data.rawdata, synthetic_triangle(mass), atol=1e-6, rtol=0)
                    self.assertEqual(list(restored.pks.masses), [mass])
                    restored.autointegrate()
                    self.assertAlmostEqual(restored.pks.peaks[0].integral, 6, delta=0.002)
                    exported = np.loadtxt(restored.config.output_file("peakparam.dat"), skiprows=1, ndmin=2)
                    np.testing.assert_allclose(exported[:, [0, 2, 4, 5]], [[mass, 2, 1, 6]], atol=0.002, rtol=0)

    def test_native_results_in_space_accented_and_non_code_page_directories(self):
        with tempfile.TemporaryDirectory() as directory:
            engine = UniDec(ignore_args=True, silent=True)
            require_native(Path(engine.config.UniDecPath).is_file(), "Requires native UniDec")
            for name in ("with space", "caf\N{LATIN SMALL LETTER E WITH ACUTE}", "sample_\N{CJK UNIFIED IDEOGRAPH-8D28}"):
                with self.subTest(folder=name):
                    folder = Path(directory, name)
                    folder.mkdir()
                    source = folder / "triangle.txt"
                    np.savetxt(source, synthetic_triangle())
                    engine.open_file(source.name, str(folder), silent=True)
                    configure_synthetic_triangle(engine)
                    self.assertIsNone(engine.process_data(silent=True))
                    self.assertEqual(engine.run_unidec(silent=True), 0, engine.config.last_native_diagnostic)
                    mass_data = np.loadtxt(engine.config.massdatfile)
                    # Negative limits force the grid to start at 950 Da and stop
                    # just below 1050 Da, even though the signal is near 1000 Da.
                    np.testing.assert_allclose(mass_data[:, 0], np.arange(950, 1050, 2), atol=1e-6, rtol=0)
                    self.assertAlmostEqual(mass_data[np.argmax(mass_data[:, 1]), 0], 1000, delta=0.01)
                    self.assertAlmostEqual(np.trapezoid(mass_data[:, 1], mass_data[:, 0]), 6, delta=0.002)

    def test_zip_without_raw_spectrum_reports_broken_state(self):
        with tempfile.TemporaryDirectory(prefix="unidec-broken-state-") as directory:
            state = Path(directory) / "broken.zip"
            with zipfile.ZipFile(state, "w") as archive:
                archive.writestr("conf.dat", "startz 4\n")
            engine = UniDec(ignore_args=True)
            with redirect_stdout(io.StringIO()) as output:
                self.assertFalse(engine.load_state(str(state)))
            self.assertIn("Unable to find _rawdata", output.getvalue())
            self.assertEqual(list(Path(directory).iterdir()), [state])

    def test_restores_raw_only_archive_into_existing_work_directory(self):
        with tempfile.TemporaryDirectory(prefix="unidec-raw-state-") as directory:
            root = Path(directory)
            source = UniDec(ignore_args=True)
            original = np.array([[100., 1.], [101., 3.]])
            source.pass_data_in(original, dirname=directory, fname="sample.txt", silent=True)
            state = root / "snapshot.zip"
            source.save_state(str(state))

            restored = UniDec(ignore_args=True)
            self.assertTrue(restored.load_state(str(state)))
            self.assertEqual(restored.config.procflag, 0)
            np.testing.assert_allclose(restored.data.data2, original)

    def test_states_with_distinct_underscore_suffixes_restore_separately(self):
        from unidec.modules.IMEng import UniDecIM

        for engine_class, mode, suffix, spectrum in (
            (UniDec, "ms", "_rawdata.txt", [[100, 1], [101, 3]]),
            (UniDecIM, "imms", "_imraw.txt", [[100, 1, 5], [100, 2, 6], [101, 1, 7], [101, 2, 8]]),
        ):
            for legacy in (False, True):
                with self.subTest(mode=mode, legacy=legacy), tempfile.TemporaryDirectory() as directory:
                    root = Path(directory)
                    expected = {}
                    restored = engine_class(ignore_args=True, silent=True)
                    for sample in (1, 2):
                        stem = f"sample_{sample}"
                        data = np.asarray(spectrum, dtype=float) * sample
                        expected[stem] = data
                        path = root / f"{stem}.zip"
                        with zipfile.ZipFile(path, "w") as archive:
                            if legacy:
                                raw = io.StringIO()
                                np.savetxt(raw, data)
                                archive.writestr(stem + suffix, raw.getvalue())
                            else:
                                raw = io.BytesIO()
                                np.savez(raw, data=data, mode=mode, original_file=f"{stem}.txt")
                                archive.writestr("rawdata.npz", raw.getvalue())
                        self.assertTrue(restored.load_state(str(path)))
                        self.assertEqual(Path(restored.config.udir).name, f"{stem}_unidecfiles")
                    for stem, data in expected.items():
                        np.testing.assert_array_equal(np.loadtxt(root / f"{stem}.txt"), data)
                    self.assertFalse((root / "sample.txt").exists())

    def test_historical_8_2_1_state_restores_from_original_archive(self):
        fixture = (Path(__file__).parent / "fixtures" / "historical_8_2_1" /
                   "unidec-8.2.1-state.zip")
        low = np.array([[500, 2], [501, 4], [502, 8], [503, 6], [504, 2]], dtype=float)
        with tempfile.TemporaryDirectory(prefix="unidec-historical-state-") as directory:
            state = Path(directory) / fixture.name
            shutil.copy2(fixture, state)
            with zipfile.ZipFile(state) as archive:
                self.assertEqual(set(archive.namelist()), {
                    "legacy_ms_conf.dat", "legacy_ms_input.dat", "legacy_ms_rawdata.txt",
                })
                config = archive.read("legacy_ms_conf.dat").decode("utf-8")
                values = dict(line.split(maxsplit=1) for line in config.splitlines() if line.strip())
                self.assertEqual(values["version"], "8.2.0")
                self.assertFalse(PureWindowsPath(values["input"]).anchor)
                self.assertFalse(PureWindowsPath(values["output"]).anchor)

            restored = UniDec(ignore_args=True, silent=True)
            self.assertTrue(restored.load_state(str(state)))
            self.assertEqual(restored.config.startz, 4)
            self.assertEqual(restored.config.endz, 12)
            self.assertEqual(restored.config.procflag, 1)
            np.testing.assert_allclose(restored.data.rawdata, low, rtol=0, atol=1e-6)
            np.testing.assert_allclose(
                restored.data.data2,
                [[501, 0.5], [502, 1.0], [503, 0.75]],
                rtol=0, atol=1e-6,
            )

    def test_short_name_state_restores_from_npz_cache(self):
        with tempfile.TemporaryDirectory(prefix="unidec-short-state-") as directory:
            root = Path(directory)
            spectrum = root / "sample.txt"
            np.savetxt(spectrum, [[500.0, 1.0], [501.0, 2.0], [502.0, 1.0]])

            source = UniDec(ignore_args=True, silent=True)
            source.open_file(spectrum.name, directory, silent=True)
            source.config.startz = 4
            source.process_data(silent=True)
            expected = source.data.data2.copy()
            state = root / "sample_state.zip"
            source.save_state(str(state))

            spectrum.unlink()
            shutil.rmtree(root / "sample_unidecfiles")

            restored = UniDec(ignore_args=True, silent=True)
            self.assertTrue(restored.load_state(str(state)))
            self.assertEqual(restored.config.startz, 4)
            self.assertEqual(restored.config.procflag, 1)
            self.assertTrue((root / "sample_unidecfiles" / "rawdata.npz").is_file())
            np.testing.assert_allclose(restored.data.data2, expected)

            restored.open_file(spectrum.name, directory, silent=True)
            self.assertEqual(restored.config.procflag, 1)
            np.testing.assert_allclose(restored.data.data2, expected)

    def test_headless_state_restores_processed_data_and_nondefault_config(self):
        """A fresh engine restores values from the ZIP after the staged source tree is removed."""
        with tempfile.TemporaryDirectory(prefix="unidec-engine-state-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "ADHclean.txt")
            config_dir = root / "ADHclean_unidecfiles"
            config_dir.mkdir()
            copy_unidec_example(config_dir, "ADHclean_unidecfiles", "ADHclean_conf.dat")

            source = UniDec(ignore_args=True, silent=True)
            source.open_file(spectrum.name, directory, silent=True)
            source.config.startz = 4
            source.config.endz = 44
            source.config.suppression_topn = 3
            source.process_data(silent=True)
            expected = source.data.data2.copy()
            state = root / "adhclean_state.zip"
            source.save_state(str(state))

            spectrum.unlink()
            shutil.rmtree(config_dir)

            restored = UniDec(ignore_args=True, silent=True)
            self.assertTrue(restored.load_state(str(state)))

            self.assertEqual(restored.config.startz, 4)
            self.assertEqual(restored.config.endz, 44)
            self.assertEqual(restored.config.suppression_topn, 3)
            self.assertEqual(restored.config.procflag, 1)
            np.testing.assert_allclose(restored.data.data2, expected, rtol=1e-6, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
