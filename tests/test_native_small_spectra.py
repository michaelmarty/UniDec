"""Native results on spectra small enough to work out by hand."""

import contextlib
import io
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from unidec.engine import UniDec
from unidec.modules.unidecstructure import UniDecConfig

from tests._test_support import require_native


class TestNativeSmallSpectra(unittest.TestCase):
    """With no iterations, each allowed m/z and charge starts at intensity / (charges + 2)."""

    @classmethod
    def setUpClass(cls):
        config = UniDecConfig()
        config.initialize_system_paths()
        cls.executable = str(Path(os.environ.get("UNIDEC_TEST_EXECUTABLE") or config.UniDecPath).resolve())
        require_native(Path(cls.executable).is_file(), "Packaged UniDec executable is unavailable")
        cls.mz = np.arange(100., 151., 5.)
        cls.intensity = np.arange(1., 12.)

    def run_native(self, *args, cwd=None):
        result = subprocess.run([self.executable, *map(str, args)], cwd=cwd, capture_output=True, text=True,
                                timeout=60, env={**os.environ, "OMP_NUM_THREADS": "2"})
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def deconvolve(self, files=None, **settings):
        values = dict(input="input.dat", output="result", startz=1, endz=3, adductmass=1, masslb=-90, massub=500,
                      massbins=10, numit=0, mzsig=0, zzsig=0, psig=0, beta=0, msig=1, poolflag=0, rawflag=1,
                      intthresh=0, linflag=2)
        values.update(settings)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            np.savetxt(root / "input.dat", np.column_stack((self.mz, self.intensity)))
            for name, table in (files or {}).items():
                np.savetxt(root / name, table)
            (root / "conf.dat").write_text("".join(f"{name} {value}\n" for name, value in values.items()))
            self.run_native("conf.dat", cwd=directory)
            mass = np.loadtxt(root / "result_mass.txt")
            grid = np.fromfile(root / "result_grid.bin", np.float32).reshape(len(self.mz), 3)
            mass_grid = np.fromfile(root / "result_massgrid.bin", np.float32).reshape(len(mass), 3)
        np.testing.assert_allclose(mass_grid.sum(axis=1), mass[:, 1], atol=1e-5)
        return mass[:, 0], mass_grid, grid

    def test_integration_keeps_the_total_and_mean_mass_of_each_charge(self):
        mass, mass_grid, grid = self.deconvolve()
        np.testing.assert_allclose(grid, np.repeat(self.intensity[:, None] / 5, 3, axis=1), rtol=1e-6)
        np.testing.assert_allclose(mass_grid.sum(axis=0), grid.sum(axis=0), rtol=1e-5)
        cell_mass = (self.mz[:, None] - 1) * np.arange(1, 4)
        np.testing.assert_allclose(mass @ mass_grid, (cell_mass * grid).sum(axis=0), rtol=1e-5)

    def test_interpolation_follows_a_straight_line(self):
        mass, mass_grid, _ = self.deconvolve(poolflag=1)
        for column, charge in enumerate((1, 2, 3)):
            mz = (mass + charge) / charge
            inside = (mz > 105) & (mz < 145)
            self.assertGreater(inside.sum(), 3)
            expected = np.interp(mz[inside], self.mz, self.intensity) / 5
            np.testing.assert_allclose(mass_grid[inside, column], expected, rtol=0, atol=1e-5)

    def test_mass_list_keeps_only_masses_inside_its_window(self):
        _, _, grid = self.deconvolve({"masses.txt": [208., 350.]}, mfile="masses.txt", mfileflag=1, mtabsig=11)
        cell_mass = (self.mz[:, None] - 1) * np.arange(1, 4)
        allowed = (np.abs(cell_mass - 208) < 11) | (np.abs(cell_mass - 350) < 11)
        self.assertEqual(allowed.sum(), 5)
        np.testing.assert_allclose(grid, allowed * self.intensity[:, None] / 5, rtol=1e-6)

    def test_mass_list_without_a_window_keeps_only_the_nearest_points(self):
        _, _, grid = self.deconvolve({"masses.txt": [130.]}, mfile="masses.txt", mfileflag=1, mtabsig=0)
        self.assertAlmostEqual(grid[6, 0], 7 / 5, places=5)  # 131 is nearest to 130
        np.testing.assert_array_equal(np.flatnonzero(grid[:, 0]), [6])

    def test_mass_list_without_a_window_ignores_masses_outside_the_data(self):
        spacing = self.mz[1] - self.mz[0]
        low, high = self.mz[0] - 1, self.mz[-1] - 1  # Charge 1 masses at the two ends
        for mass, expected in ((low - 3 * spacing, []), (high + 200, []), (low - .4 * spacing, [0]),
                               (high + .4 * spacing, [len(self.mz) - 1])):
            with self.subTest(mass=mass):
                # 130 keeps the run from being empty.
                _, _, grid = self.deconvolve({"masses.txt": [130., mass]}, mfile="masses.txt", mfileflag=1,
                                             mtabsig=0, massub=1000)
                np.testing.assert_array_equal(np.flatnonzero(grid[:, 0]), sorted([6] + expected))

    def test_manual_assignment_keeps_or_removes_a_charge_in_its_window(self):
        rows = [[110, 6, 2], [130, 6, -3]]
        _, _, grid = self.deconvolve({"manual.txt": rows}, manualfile="manual.txt", manualfileflag=1)
        expected = np.repeat(self.intensity[:, None] / 5, 3, axis=1)
        expected[1:4, [0, 2]] = 0  # 105-115 is charge 2 only
        expected[5:8, 2] = 0  # 125-135 cannot be charge 3
        np.testing.assert_allclose(grid, expected, rtol=1e-6)

    def test_hdf5_processing_crops_and_removes_only_empty_stretches(self):
        mz = np.arange(100., 112.)
        intensity = np.array([5, 1, 0, 2, 0, 0, 0, 0, 3, 4, 0, 6.])
        # Zeros next to signal stay, so each peak still returns to the baseline.
        kept = np.array([0, 1, 2, 3, 4, 7, 8, 9, 10, 11])
        for lower, upper in ((-1, -1), (101, -1), (-1, 109), (101, 109)):
            with self.subTest(lower=lower, upper=upper), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "spectra.hdf5")
                with h5py.File(path, "w") as hdf:
                    hdf.create_group("config").attrs.update(minmz=np.float32(lower), maxmz=np.float32(upper),
                                                            linflag=np.int32(2), datanorm=np.int32(0))
                    hdf.create_group("ms_dataset").attrs["num"] = np.int32(1)
                    hdf["ms_dataset/0/raw_data"] = np.column_stack((mz, intensity)).astype(np.float32)
                self.run_native(path, "-proc")
                with h5py.File(path, "r") as hdf:
                    processed = hdf["ms_dataset/0/processed_data"][:]
                inside = (mz >= lower) & (mz <= (upper if upper >= 0 else np.inf)) & np.isin(np.arange(12), kept)
                np.testing.assert_array_equal(processed, np.column_stack((mz, intensity))[inside])

    def test_scores_of_overlapping_masses_match_python(self):
        """The valley between these masses is above half height, and some charges are outside the data."""
        mz = np.arange(900., 1300., .5)
        intensity = np.zeros_like(mz)
        for mass, height in ((10000, 1.), (10060, .8)):
            for charge in range(8, 12):
                intensity += height * np.exp(-.5 * ((mz - mass / charge - 1.007276467) / 2.) ** 2)
        with tempfile.TemporaryDirectory() as directory:
            np.savetxt(Path(directory, "pair.txt"), np.column_stack((mz, intensity)))
            engine = UniDec(ignore_args=True, silent=True)
            engine.config.UniDecPath = self.executable
            engine.open_file("pair.txt", directory, silent=True)
            engine.config.UniDecPath = self.executable
            for name, value in dict(startz=1, endz=20, masslb=8000, massub=12000, massbins=5, mzsig=1, mzbins=0,
                                    numit=20, psig=0, beta=0, zzsig=1, msig=0, rawflag=0, poolflag=1, netflag=0,
                                    peakwindow=20, peakthresh=.1, subbuff=0, smooth=0).items():
                setattr(engine.config, name, value)
            engine.process_data(silent=True)
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                self.assertEqual(engine.run_unidec(silent=False), 0)
            native = float(output.getvalue().split("Average Peaks Score (UniScore):")[1].splitlines()[0])
            engine.pick_peaks(calc_dscore=False)
            engine.dscore()
        scores = [peak.fscore for peak in engine.pks.peaks]
        self.assertTrue(any(0 < score < 1 for score in scores), scores)
        self.assertAlmostEqual(native, engine.pks.uniscore, delta=.001)


if __name__ == "__main__":
    unittest.main()
