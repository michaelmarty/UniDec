import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from unidec.engine import UniDec
from unidec.modules.DoubleDec import DoubleDec, cconv2, make_kernel
from tests._test_support import copy_unidec_example, require_native


class TestDoubleDecReconstruction(unittest.TestCase):
    @staticmethod
    def _problem():
        """Two separated impulses blurred by a normalized asymmetric kernel."""
        offsets = np.arange(64, dtype=float)
        axis = 1000.0 + offsets
        kernel_table = np.column_stack((
            axis,
            np.exp(-0.5 * ((offsets - 9) / 2) ** 2)
            + 0.25 * np.exp(-0.5 * ((offsets - 13) / 1.5) ** 2),
        ))
        kernel = make_kernel(kernel_table.copy())
        source = np.zeros(64)
        source[18] = 1.0
        source[39] = 0.6
        observed = cconv2(source, kernel)
        observed /= np.max(observed)
        return axis, kernel_table, kernel, source, observed

    def _assert_reconstruction_contract(self, reconstruction, kernel, source, observed):
        reconstruction = np.asarray(reconstruction, dtype=float)
        reconstruction /= np.max(reconstruction)
        for expected_index in np.flatnonzero(source):
            window = slice(expected_index - 2, expected_index + 3)
            recovered_index = expected_index - 2 + np.argmax(reconstruction[window])
            self.assertLessEqual(abs(recovered_index - expected_index), 1)

        expected_indexes = np.flatnonzero(source)
        expected_ratio = source[expected_indexes[1]] / source[expected_indexes[0]]
        recovered_ratio = reconstruction[expected_indexes[1]] / reconstruction[expected_indexes[0]]
        self.assertAlmostEqual(recovered_ratio, expected_ratio, delta=0.01)

        forward = cconv2(reconstruction, kernel)
        forward /= np.max(forward)
        forward_rmse = np.sqrt(np.mean((forward - observed) ** 2))
        self.assertLess(forward_rmse, 0.03)
        return reconstruction

    def test_python_reconstructs_asymmetric_two_peak_problem(self):
        _, _, kernel, source, observed = self._problem()

        reconstruction = DoubleDec().dd_core(observed.copy(), kernel.copy())

        self._assert_reconstruction_contract(reconstruction, kernel, source, observed)

    def test_python_keeps_peaks_on_their_true_bins(self):
        length, places, weights = 400, (100, 180, 300), np.array([1, 0.5, 0.8])
        axis = np.arange(length)
        offsets = np.minimum(axis, length - axis) * np.where(axis <= length / 2, 1, -1)
        source = np.zeros(length)
        source[list(places)] = weights
        for width, side in ((0, 0), (0.5, 0), (1, 0), (2, 0), (0.5, 0.4)):
            with self.subTest(width=width, side=side):
                kernel = (offsets == 0).astype(float) if width == 0 else np.exp(-0.5 * (offsets / width) ** 2)
                kernel += side * np.exp(-0.5 * ((offsets - 6 * width) / max(width, 0.5)) ** 2)
                # Direct sum of shifted kernels, independent of the FFT helper.
                data = sum(weight * np.roll(kernel, place) for weight, place in zip(weights, places))
                result = DoubleDec().dd_core(data, kernel)
                areas = []
                for place in places:
                    window = slice(place - 12, place + 13)
                    areas.append(result[window].sum())
                    centroid = np.average(axis[window], weights=result[window])
                    self.assertAlmostEqual(centroid, place, delta=0.05)
                    self.assertEqual(axis[window][result[window].argmax()], place)
                np.testing.assert_allclose(np.array(areas) / areas[0], weights, atol=0.01)

    def test_native_matches_python_for_equal_sampling_kernel(self):
        with tempfile.TemporaryDirectory(prefix="unidec-doubledec-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "BSA.txt")
            config_dir = root / "BSA_unidecfiles"
            config_dir.mkdir()
            reviewed_config = (
                Path(__file__).parent / "fixtures" / "native_regression" / "BSA_conf.dat"
            )
            shutil.copy2(reviewed_config, config_dir / "BSA_conf.dat")

            engine = UniDec(ignore_args=True, silent=True)
            executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", engine.config.UniDecPath))
            require_native(executable.is_file(), f"Packaged UniDec executable is unavailable: {executable}")
            engine.open_file(spectrum.name, directory, silent=True)
            engine.config.UniDecPath = str(executable.resolve())
            engine.process_data(silent=True)
            engine.config.doubledec = False
            self.assertEqual(engine.run_unidec(silent=True), 0)
            baseline = np.asarray(engine.data.massdat).copy()

            offsets = np.arange(len(baseline), dtype=float)
            kernel_table = np.column_stack((
                baseline[:, 0],
                np.exp(-0.5 * ((offsets - 9) / 0.75) ** 2)
                + 0.1 * np.exp(-0.5 * ((offsets - 11) / 0.5) ** 2),
            ))
            kernel = make_kernel(kernel_table.copy())
            python_result = DoubleDec().dd_core(baseline[:, 1] / np.max(baseline[:, 1]), kernel.copy())
            kernel_path = root / "kernel.txt"
            np.savetxt(kernel_path, kernel_table)
            engine.config.doubledec = True
            engine.config.kernel = str(kernel_path)

            self.assertEqual(engine.run_unidec(silent=True), 0)
            native_mass = np.asarray(engine.data.massdat)

        np.testing.assert_array_equal(native_mass[:, 0], baseline[:, 0])
        native_result = native_mass[:, 1] / np.max(native_mass[:, 1])
        np.testing.assert_allclose(
            native_result, python_result, rtol=5e-3, atol=5e-4
        )

    def test_native_mass_axis_stays_within_mass_limits(self):
        with tempfile.TemporaryDirectory(prefix="unidec-doubledec-limits-") as directory:
            root = Path(directory)
            engine = UniDec(ignore_args=True, silent=True)
            executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", engine.config.UniDecPath))
            require_native(executable.is_file(), f"Packaged UniDec executable is unavailable: {executable}")
            mz = np.arange(400.0, 1101.0)
            signal = sum(np.exp(-0.5 * ((mz - 1006 / charge) / 3) ** 2) for charge in (1, 2))
            np.savetxt(root / "input.dat", np.column_stack((mz, signal)))
            offsets = np.arange(-8.0, 9.0)
            np.savetxt(root / "kernel.dat", np.column_stack((1000 + offsets, np.exp(-0.5 * offsets ** 2))))
            axes = []
            for doubledec in (0, 1):
                (root / "conf.dat").write_text(
                    "input input.dat\noutput result\nstartz 1\nendz 3\nadductmass 0\nmzsig 5\n"
                    "masslb 950\nmassub 1009.8\nmassbins 1\npsig 0\nlinflag 2\n"
                    f"poolflag 1\nrawflag 0\nnumit 5\nkernel {root / 'kernel.dat'}\ndoubledec {doubledec}\n",
                    encoding="utf-8",
                )
                result = subprocess.run([str(executable), str(root / "conf.dat")], cwd=root,
                                        capture_output=True, text=True, timeout=30)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                axes.append(np.loadtxt(root / "result_mass.txt")[:, 0])

        full, limited = axes
        self.assertGreater(full.max(), 1010)
        np.testing.assert_array_equal(limited, full[(full >= 950) & (full <= 1009.8)])


if __name__ == "__main__":
    unittest.main()
