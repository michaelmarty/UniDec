import contextlib
import ctypes
import hashlib
import io
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import h5py
import numpy as np

from unidec.engine import UniDec
from unidec.modules import IM_functions, MassSpecBuilder
from unidec.modules.IMEng import UniDecIM
from unidec.modules.unidecstructure import UniDecConfig

from tests._test_support import copy_unidec_example, require_engine, require_native


REVIEWED_CONFIGS = Path(__file__).parent / "fixtures" / "native_regression"


def _require_native_executable(engine):
    require_native(
        os.path.isfile(engine.config.UniDecPath),
        f"Packaged native executable is unavailable: {engine.config.UniDecPath}",
    )


def _load_native_library():
    name = {
        "Windows": "unideclib.dll",
        "Darwin": "libunideclib.dylib",
        "Linux": "libunideclib.so",
    }[platform.system()]
    return ctypes.CDLL(str(Path(__file__).resolve().parents[1] / "unidec" / "bin" / name))


def _copy_reviewed_config(destination, name):
    target = Path(destination, name)
    shutil.copy2(REVIEWED_CONFIGS / name, target)
    return target


def _charge_summary(engine, peak):
    """Return the weighted and apex charge at the mass-grid row nearest a picked peak."""
    grid = np.asarray(engine.data.massgrid).reshape(len(engine.data.massdat), len(engine.data.ztab))
    row = grid[np.argmin(np.abs(engine.data.massdat[:, 0] - peak.mass))]
    return np.average(engine.data.ztab, weights=row), engine.data.ztab[np.argmax(row)]


def _ccs_summary(engine, peak):
    """Return the weighted CCS and apex bin for the mass-grid row nearest a peak."""
    row = engine.data.massccs[np.argmin(np.abs(engine.data.massdat[:, 0] - peak.mass))]
    axis = engine.data.ccsdata[:, 0]
    return np.average(axis, weights=row), np.argmax(row)


def _linear_ccs_reference(mass, charge, drift_time, config):
    """Independent Mason-Schamp conversion for the reviewed drift-tube calibration."""
    elementary_charge = 1.60217657e-19
    boltzmann = 1.3806488e-23
    loschmidt = 2.6867774e25
    atomic_mass = 1.6605389e-27
    standard_temperature = 273.15
    temperature = config.temp + standard_temperature
    ccs_constant = (
        np.sqrt(18 * np.pi) / 16
        * elementary_charge / np.sqrt(boltzmann * temperature) / loschmidt
        * config.volt / config.driftlength ** 2
        * 760 / config.pressure
        * temperature / standard_temperature
        * 1e20
    )
    reduced_mass = atomic_mass * mass * config.gasmass / (mass + config.gasmass)
    return charge * (drift_time - config.tnaught) * 0.001 * np.sqrt(1 / reduced_mass) * ccs_constant


def _twave_ccs_reference(mode, mass, charge, drift_time, tcal1, tcal2, gas_mass, edc):
    """Independently evaluate the three documented T-wave calibration equations."""
    corrected_time = drift_time - edc * np.sqrt(mass / charge) / 1000
    if mode == "log":
        reduced_ccs = np.exp(tcal1 * np.log(corrected_time) + tcal2)
    elif mode == "linear":
        reduced_ccs = tcal1 * corrected_time + tcal2
    else:
        reduced_ccs = tcal1 * corrected_time ** tcal2
    reduced_mass = mass * gas_mass / (mass + gas_mass)
    return reduced_ccs * charge * np.sqrt(1 / reduced_mass)


def _slim_ccs_reference(mass, charge, drift_time, coefficients, edc):
    """Independently evaluate the documented SLIM constant-first polynomial."""
    corrected_time = drift_time - edc * np.sqrt(mass / charge) / 1000
    return charge * sum(value * corrected_time ** power for power, value in enumerate(coefficients))


class TestBundledNativeWorkflows(unittest.TestCase):
    @require_engine
    def test_baseline_blur_agrees_across_thread_counts_with_repeated_mz(self):
        # The native file reader rejects duplicates, so exercise the filter directly.
        probe = """
import ctypes
import sys

import numpy as np
from tests.test_bundled_native_workflows import _load_native_library

blur = _load_native_library().blur_baseline
pointer = ctypes.POINTER(ctypes.c_float)
blur.argtypes = [pointer, ctypes.c_int, pointer, ctypes.c_float, ctypes.c_int, ctypes.c_int]
blur.restype = None

i = np.arange(32768)
steps = np.where((i < 3) | (i % 5 == 4), 0, np.where(i % 11 < 5, 0.0625, 0.25))
mz = (1000 + steps.cumsum()).astype(np.float32)
source = (2 + np.sin(i * 0.067) + (i % 101) * 0.004).astype(np.float32)
expected = np.empty_like(source)
stride = 1
for j in range(len(mz)):
    position = max(j, 1)
    step = mz[position] - mz[position - 1]
    if step > 0:
        stride = int(2 / step)
    expected[j] = (source[abs(j - stride)] + source[j]) / np.float32(3)

for _ in range(8):
    actual = source.copy()
    blur(actual.ctypes.data_as(pointer), len(mz), mz.ctypes.data_as(pointer), 1, 0, 1)
    np.testing.assert_array_equal(actual, expected)
sys.stdout.buffer.write(actual.tobytes())
"""
        outputs = []
        for threads in (1, 28):
            result = subprocess.run(
                [sys.executable, "-c", probe],
                cwd=Path(__file__).resolve().parents[1],
                env={**os.environ, "OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE"},
                capture_output=True,
                timeout=30,
            )
            self.assertEqual(result.returncode, 0, f"{threads} threads\n{result.stderr.decode(errors='replace')}")
            outputs.append(result.stdout)
        self.assertEqual(*outputs)

    def test_agilent_tune_mix_matches_independent_mass_charge_and_ccs(self):
        """Measure three held-out ions using a single-field nitrogen calibration."""
        engine = UniDecIM(ignore_args=True, silent=True)
        _require_native_executable(engine)
        fixture = REVIEWED_CONFIGS / "agilent_tune_mix" / "traces.csv"
        traces = np.loadtxt(fixture, delimiter=",")
        adduct_mass = 1.007276466621
        gas_mass = 28.00615
        mz_bin = 0.02
        settings = {
            "input": "input.dat", "output": "result", "imflag": 1, "twaveflag": 0,
            "volt": 0, "press": 0, "pusher": 0, "gasmass": gas_mass,
            # UniDec's Agilent mode absorbs sqrt(gas_mass) into the fitted slope.
            "tnaught": 0.27927767618, "driftlength": 0.02618002118 * np.sqrt(gas_mass),
            # A negative lower bound requests fixed output axes.
            "adductmass": adduct_mass, "masslb": -500, "massub": 2500,
            "startz": 1, "endz": 2, "massbins": 1,
            "ccslb": 150, "ccsub": 350, "ccsbins": 0.5,
            "poolflag": 0, "rawflag": 1, "numit": 0,
            "mzsig": mz_bin, "dtsig": 0.04, "msig": 0, "zzsig": 0, "csig": 0,
        }
        # Lee et al. Table 1 identifies [M+H]+; Stow et al. Table 2 gives CCS.
        for nominal_mz, reference_mz, reference_ccs in (
            (622, 622.0290, 202.96), (922, 922.0098, 243.64), (1222, 1221.9906, 282.20),
        ):
            with self.subTest(mz=nominal_mz), tempfile.TemporaryDirectory(prefix="unidec-tune-mix-") as directory:
                root = Path(directory)
                config = root / "conf.dat"
                config.write_text("".join(f"{key} {value}\n" for key, value in settings.items()), encoding="ascii")

                mz, time, intensity = traces[traces[:, 0] == nominal_mz, 1:].T
                # Place each measured arrival bin on a common, zero-filled m/z grid.
                mz_indices = np.rint(mz / mz_bin).astype(int)
                mz_start = mz_indices.min() - 1
                mz_axis = np.arange(mz_start, mz_indices.max() + 2) * mz_bin
                mz_grid, time_grid = np.meshgrid(mz_axis, time, indexing="ij")
                intensity_grid = np.zeros_like(mz_grid)
                intensity_grid[mz_indices - mz_start, np.arange(len(time))] = intensity
                np.stack((mz_grid, time_grid, intensity_grid), axis=-1).astype(np.float32).tofile(root / "input.dat")
                result = subprocess.run(
                    [str(Path(engine.config.UniDecPath).resolve()), config.name],
                    cwd=root, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"},
                )
                self.assertEqual(result.returncode, 0, result.stderr or result.stdout)

                mass, mass_intensity = np.loadtxt(root / "result_mass.txt", unpack=True)
                ccs, ccs_intensity = np.loadtxt(root / "result_ccs.txt", unpack=True)
                charge_grid = np.fromfile(root / "result_massgrid.bin", dtype=np.float32).reshape(len(mass), 2)
                self.assertGreater(mass_intensity.sum(), 0)
                self.assertGreater(ccs_intensity.sum(), 0)
                self.assertGreater(charge_grid[:, 0].sum(), charge_grid[:, 1].sum())
                # Forward interpolation preserves the mass centroid. Allow
                # the source's m/z offset and half of the input m/z bin.
                mass_tolerance = reference_mz * 25e-6 + mz_bin / 2
                mass_centroid = np.average(mass, weights=mass_intensity)
                self.assertAlmostEqual(mass_centroid, reference_mz - adduct_mass, delta=mass_tolerance)
                # Allow 1% for comparison of single-field and stepped-field measurements.
                ccs_centroid = np.average(ccs, weights=ccs_intensity)
                self.assertAlmostEqual(ccs_centroid, reference_ccs, delta=reference_ccs * 0.01)

    def test_ubiquitin_im_reconstructs_measured_charge_states(self):
        """Recover four charges from a shared measured m/z and arrival-time grid."""
        engine = UniDecIM(ignore_args=True, silent=True)
        _require_native_executable(engine)
        fixture = REVIEWED_CONFIGS / "ubiquitin_im" / "field_3.npz"
        with np.load(fixture) as data:
            mz, time, intensity = data["mz"], data["arrival_time_ms"], data["intensity"]

        reference_mass = 8564.8
        first_charge, last_charge = 5, 13
        adduct_mass = 1.007276466621
        settings = {
            "input": "input.dat", "output": "result", "imflag": 1, "twaveflag": 0,
            "volt": 287.5, "press": 2.0448, "temp": 299.575 - 273.15,
            "gasmass": 4.002602, "pusher": 0, "driftlength": 0.45, "tnaught": 0,
            "startz": first_charge, "endz": last_charge, "adductmass": adduct_mass,
            "masslb": -7000, "massub": 10300, "massbins": 5,
            "ccslb": 500, "ccsub": 3500, "ccsbins": 5,
            "poolflag": 0, "rawflag": 1, "numit": 75, "mzsig": 1.5, "dtsig": 0.12,
            # Couple adjacent charges by mass across the full arrival-time window.
            "msig": 0, "zzsig": 1, "csig": -1, "zout": -1,
        }
        with tempfile.TemporaryDirectory(prefix="unidec-ubiquitin-im-") as directory:
            root = Path(directory)
            config_path = root / "conf.dat"
            config_path.write_text("".join(f"{key} {value}\n" for key, value in settings.items()), encoding="ascii")
            mz_grid, time_grid = np.meshgrid(mz, time, indexing="ij")
            np.stack((mz_grid, time_grid, intensity), axis=-1).astype(np.float32).tofile(root / "input.dat")
            result = subprocess.run(
                [str(Path(engine.config.UniDecPath).resolve()), config_path.name],
                cwd=root, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"},
            )
            self.assertEqual(result.returncode, 0, result.stderr or result.stdout)

            mass, abundance = np.loadtxt(root / "result_mass.txt", unpack=True)
            self.assertGreater(abundance.max(), 0)
            apex_mass = mass[np.argmax(abundance)]
            self.assertAlmostEqual(apex_mass, reference_mass, delta=15)
            n_charges = last_charge - first_charge + 1
            charge_grid = np.fromfile(root / "result_mzgrid.bin", dtype=np.float32).reshape(len(mz), len(time), n_charges)
            for charge in (7, 8, 9, 10):
                with self.subTest(charge=charge):
                    expected_mz = reference_mass / charge + adduct_mass
                    by_charge = charge_grid[np.abs(mz - expected_mz) < 4].sum(axis=(0, 1))
                    self.assertGreater(by_charge[charge - first_charge], by_charge.sum() / 2)

            ccs = np.loadtxt(root / "result_ccs.txt", usecols=0)
            calibration = UniDecConfig()
            calibration.config_import(str(config_path))
            # Independent stepped-field fits from the authors' 295 K worksheets.
            for charge, t0, expected_ccs in (
                (7, 2.45297731, 1328.62), (8, 1.78411126, 1562.19), (10, 0.84428926, 1891.28),
            ):
                with self.subTest(ccs_charge=charge):
                    charge_slice = np.fromfile(root / f"result_zout_{charge}.bin", dtype=np.float32)
                    profile = charge_slice.reshape(len(mass), len(ccs))[np.abs(mass - apex_mass) <= 35].sum(axis=0)
                    self.assertGreater(profile.max(), 0)
                    peak_bins = profile >= profile.max() / 2
                    apparent_ccs = np.average(ccs[peak_bins], weights=profile[peak_bins])
                    # Remove the measured extra-tube delay after the common native run.
                    corrected_ccs = apparent_ccs - _linear_ccs_reference(reference_mass, charge, t0, calibration)
                    self.assertAlmostEqual(corrected_ccs, expected_ccs, delta=0.025 * expected_ccs)

    def test_agilent_vp3_traces_match_published_ccs(self):
        """Convert two measured VP3 traces using Ryan et al. Tables S4 and S6A."""
        engine = UniDecIM(ignore_args=True, silent=True)
        _require_native_executable(engine)
        traces = np.loadtxt(REVIEWED_CONFIGS / "AAV2_empty1_vp3.csv", delimiter=",")
        settings = {
            "input": "input.dat", "output": "result", "imflag": 1, "twaveflag": 0,
            "volt": 0, "press": 0, "temp": 0, "pusher": 0, "gasmass": 28.00615,
            "tnaught": -0.4272, "driftlength": 0.14, "adductmass": 1.007276,
            # Negative masslb requests fixed output axes for forward integration.
            "masslb": -59900, "massub": 60100, "massbins": 10,
            "ccslb": 12000, "ccsub": 15500, "ccsbins": 100,
            "poolflag": 0, "rawflag": 1, "numit": 0,
            "mzsig": 0.1, "dtsig": 0.1, "msig": 0, "zzsig": 0, "csig": 0,
        }
        for charge, expected_ccs in ((45, 13591), (49, 14238)):
            with self.subTest(charge=charge), tempfile.TemporaryDirectory(prefix="unidec-agilent-") as directory:
                root = Path(directory)
                config = {**settings, "startz": charge, "endz": charge}
                config_path = root / "conf.dat"
                config_path.write_text("".join(f"{key} {value}\n" for key, value in config.items()), encoding="ascii")
                trace = traces[traces[:, 0] == charge, 1:]
                self.assertGreater(len(trace), 1)
                # Add zero-intensity neighbors to form the native rectangular input grid.
                left, right = trace.copy(), trace.copy()
                left[:, 0] -= 0.1
                right[:, 0] += 0.1
                left[:, 2] = right[:, 2] = 0
                np.concatenate((left, trace, right)).astype(np.float32).tofile(root / "input.dat")
                result = subprocess.run(
                    [str(Path(engine.config.UniDecPath).resolve()), config_path.name],
                    cwd=root, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"},
                )
                self.assertEqual(result.returncode, 0, result.stderr or result.stdout)

                ccs, intensity = np.loadtxt(root / "result_ccs.txt", unpack=True)
                self.assertTrue(np.isfinite(ccs).all() and np.isfinite(intensity).all())
                self.assertGreater(intensity.sum(), 0)
                centroid = np.average(ccs, weights=intensity)
                # The paper reports averages at a CCS grid spacing of 100 Å².
                self.assertAlmostEqual(centroid, expected_ccs, delta=settings["ccsbins"])

    def test_mobilion_calibrations_match_ccs_baseline(self):
        """Load both saved calibration modes and convert three synthetic arrival times each."""
        engine = UniDecIM(ignore_args=True, silent=True)
        _require_native_executable(engine)
        # Negative masslb requests fixed output axes for forward integration.
        settings = {
            "input": "input.dat", "output": "result", "imflag": 1,
            "gasmass": 28.0134, "pusher": 0,
            "startz": 10, "endz": 10, "adductmass": 1.0,
            "masslb": -49900, "massub": 50100, "massbins": 10,
            "ccslb": 1000, "ccsub": 4000, "ccsbins": 1,
            "poolflag": 0, "rawflag": 1, "numit": 0,
            "mzsig": 0.1, "dtsig": 0.1, "msig": 0, "zzsig": 0, "csig": 0,
        }
        cases = (
            (1, (0.3293, 6.3597, 0.0, 0.0), 1.57, (5, 12, 24), (1842.387939, 2468.689697, 3106.432129)),
            (4, (153.38, 0.58873, -0.00034613, 1.2183e-07), 0.0,
             (275, 400, 525), (2891.046875, 3334.912109, 3670.611572)),
        )
        for mode, coefficients, edc, drift_times, expected_ccs in cases:
            with self.subTest(twaveflag=mode), tempfile.TemporaryDirectory(prefix="unidec-mobilion-") as directory:
                root = Path(directory)
                config = {
                    **settings, "twaveflag": mode, "edc": edc,
                    **dict(zip(("tcal1", "tcal2", "tcal3", "tcal4"), coefficients)),
                }
                config_path = root / "conf.dat"
                config_path.write_text("".join(f"{key} {value}\n" for key, value in config.items()), encoding="ascii")
                # All signal is at 50,000 Da and +10. The neighboring m/z rows have zero intensity.
                np.array([
                    (mz, dt, int(mz == 5001))
                    for mz in (5000, 5001, 5002) for dt in drift_times
                ], dtype=np.float32).tofile(root / "input.dat")
                result = subprocess.run(
                    [str(Path(engine.config.UniDecPath).resolve()), config_path.name],
                    cwd=root, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"},
                )
                self.assertEqual(result.returncode, 0, result.stderr or result.stdout)

                ccs = np.loadtxt(root / "result_ccs.txt")
                self.assertTrue(np.isfinite(ccs).all())
                # Each arrival time contributes intensity to adjacent CCS bins.
                occupied = np.flatnonzero(ccs[:, 1] > 0)
                self.assertGreater(occupied.size, 0)
                peaks = np.split(occupied, np.flatnonzero(np.diff(occupied) > 1) + 1)
                self.assertEqual(len(peaks), len(drift_times))
                centroids = [np.average(ccs[peak, 0], weights=ccs[peak, 1]) for peak in peaks]
                # Allow float32 rounding and text output differences across builds.
                np.testing.assert_allclose(centroids, expected_ccs, rtol=0, atol=0.01)

    @require_engine
    def test_native_twave_and_slim_ccs_calibrations(self):
        """All native calibration modes match their equations and invert on one physical branch."""
        library = _load_native_library()
        float_type = ctypes.c_float
        common_args = [float_type, ctypes.c_int, float_type, float_type, float_type, float_type, float_type]
        for name in ("Log", "Linear", "Power"):
            for prefix in ("calcCCSTwave", "calcDtTwave"):
                function = getattr(library, prefix + name)
                function.argtypes = common_args
                function.restype = float_type
        for suffix, extra_parameters in (("SLIMpoly2", 1), ("SLIMpoly3", 2)):
            args = common_args[:5] + [float_type] * extra_parameters + common_args[5:]
            for prefix in ("calcCCS", "calcDt"):
                function = getattr(library, prefix + suffix)
                function.argtypes = args
                function.restype = float_type

        mass = 50000.0
        charge = 10
        gas_mass = 28.0134
        edc = 1.25
        drift_times = (5.0, 12.0)
        twave_modes = (
            ("log", library.calcCCSTwaveLog, library.calcDtTwaveLog, 0.3293, 6.3597),
            ("linear", library.calcCCSTwaveLinear, library.calcDtTwaveLinear, 50.0, 1000.0),
            ("power", library.calcCCSTwavePower, library.calcDtTwavePower, 100.0, 0.5),
        )
        for mode, forward, inverse, tcal1, tcal2 in twave_modes:
            for drift_time in drift_times:
                with self.subTest(mode=mode, drift_time=drift_time):
                    expected = _twave_ccs_reference(
                        mode, mass, charge, drift_time, tcal1, tcal2, gas_mass, edc
                    )
                    actual = forward(mass, charge, drift_time, tcal1, tcal2, gas_mass, edc)
                    np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=0.05)
                    np.testing.assert_allclose(
                        inverse(mass, charge, actual, tcal1, tcal2, gas_mass, edc),
                        drift_time, rtol=1e-5, atol=0.001,
                    )
                    self.assertEqual(forward(mass, charge, 0.0, tcal1, tcal2, gas_mass, edc), 0)
                    self.assertEqual(inverse(mass, charge, 0.0, tcal1, tcal2, gas_mass, edc), 0)

        slim_modes = (
            ("SLIM poly2", library.calcCCSSLIMpoly2, library.calcDtSLIMpoly2, (100.0, 10.0, 1.0)),
            ("SLIM poly3", library.calcCCSSLIMpoly3, library.calcDtSLIMpoly3, (100.0, 10.0, 1.0, 0.1)),
        )
        for mode, forward, inverse, coefficients in slim_modes:
            for drift_time in drift_times:
                with self.subTest(mode=mode, drift_time=drift_time):
                    expected = _slim_ccs_reference(mass, charge, drift_time, coefficients, edc)
                    args = (mass, charge, drift_time, *coefficients, gas_mass, edc)
                    actual = forward(*args)
                    np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=0.05)
                    np.testing.assert_allclose(
                        inverse(mass, charge, actual, *coefficients, gas_mass, edc),
                        drift_time, rtol=1e-5, atol=0.001,
                    )
                    self.assertEqual(forward(mass, charge, 0.0, *coefficients, gas_mass, edc), 0)
                    self.assertEqual(inverse(mass, charge, 0.0, *coefficients, gas_mass, edc), 0)

    @require_engine
    def test_native_regularization_and_suppression_operations(self):
        """Native regularizers preserve their conservative operation-level contracts."""
        library = _load_native_library()
        float_pointer = ctypes.POINTER(ctypes.c_float)
        int_pointer = ctypes.POINTER(ctypes.c_int)
        char_pointer = ctypes.POINTER(ctypes.c_char)
        library.softargmax.argtypes = [float_pointer, ctypes.c_int, ctypes.c_int, ctypes.c_float]
        library.softargmax.restype = None
        library.point_smoothing.argtypes = [
            float_pointer, float_pointer, float_pointer, char_pointer,
            ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ]
        library.point_smoothing.restype = None
        library.apply_suppressions.argtypes = [
            float_pointer, float_pointer, ctypes.c_int, ctypes.c_int,
            ctypes.c_int, ctypes.c_int, int_pointer, ctypes.c_int,
            ctypes.c_float, ctypes.c_float,
        ]
        library.apply_suppressions.restype = None

        def floats(values):
            return np.ascontiguousarray(values, dtype=np.float32)

        charge_rows = floats([[1, 2, 4], [4, 3, 1]])
        original_sums = charge_rows.sum(axis=1)
        original_fractions = charge_rows.max(axis=1) / original_sums
        library.softargmax(charge_rows.ctypes.data_as(float_pointer), 2, 3, 1.0)
        np.testing.assert_allclose(charge_rows.sum(axis=1), original_sums, rtol=1e-6, atol=1e-7)
        self.assertTrue(np.all(charge_rows.max(axis=1) / charge_rows.sum(axis=1) > original_fractions))
        self.assertTrue(np.isfinite(charge_rows).all())
        self.assertTrue((charge_rows >= 0).all())

        unsmoothed = floats([[4, 0], [0, 4], [4, 0], [0, 4], [4, 0]])
        smoothed = unsmoothed.copy()
        scratch = np.empty_like(smoothed)
        sums = np.empty(smoothed.shape[1], dtype=np.float32)
        mask = np.ones(smoothed.shape, dtype=np.int8)
        library.point_smoothing(
            smoothed.ctypes.data_as(float_pointer), scratch.ctypes.data_as(float_pointer),
            sums.ctypes.data_as(float_pointer), mask.ctypes.data_as(char_pointer), 5, 2, 1,
        )
        self.assertLess(np.abs(np.diff(smoothed, axis=0)).sum(), np.abs(np.diff(unsmoothed, axis=0)).sum())
        self.assertTrue(np.isfinite(smoothed).all())
        self.assertTrue((smoothed >= 0).all())

        ztab = np.arange(2, 9, dtype=np.int32)

        def suppress(values, *, satellite=0, harmonic=0, top_n=0, top_x=0):
            grid = floats([values])
            temporary = np.empty_like(grid)
            library.apply_suppressions(
                grid.ctypes.data_as(float_pointer), temporary.ctypes.data_as(float_pointer),
                1, grid.shape[1], satellite, harmonic, ztab.ctypes.data_as(int_pointer),
                top_n, top_x, 0.0,
            )
            return grid[0]

        np.testing.assert_allclose(
            suppress([5, 5, 2, 1], top_n=1), [5, 5, 0, 0], rtol=1e-6, atol=1e-7
        )
        np.testing.assert_allclose(
            suppress([5, 2, 1.99, 0], top_x=0.4), [5, 2, 0, 0], rtol=1e-6, atol=1e-7
        )
        np.testing.assert_allclose(
            suppress([0, 1, 5, 2, 0, 0, 0], satellite=1), [0, 0, 5, 0, 0, 0, 0],
            rtol=1e-6, atol=1e-7,
        )
        np.testing.assert_allclose(
            suppress([3, 0, 7, 0, 0, 0, 0], harmonic=1), [0, 0, 7, 0, 0, 0, 0],
            rtol=1e-6, atol=1e-7,
        )

    def test_native_regularization_and_suppression_workflow(self):
        """Enabled regularizers reach the executable without moving the BSA mass assignment."""
        with tempfile.TemporaryDirectory(prefix="unidec-native-regularization-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "BSA.txt")
            config_dir = root / "BSA_unidecfiles"
            config_dir.mkdir()
            _copy_reviewed_config(config_dir, "BSA_conf.dat")

            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)

            def run(settings, iterations=100):
                engine.config.numit = iterations
                engine.config.beta = 0
                engine.config.psig = 0
                engine.config.suppression_topn = 0
                engine.config.suppression_topx = 0
                engine.config.suppression_percent = 0
                engine.config.suppression_startit = 3
                engine.config.suppression_harmonic = 0
                engine.config.suppression_satellite = 0
                for name, value in settings.items():
                    setattr(engine.config, name, value)
                self.assertEqual(engine.run_unidec(silent=True), 0)
                mass_data = engine.data.massdat.copy()
                mz_grid = engine.data.mzgrid[:, 2].reshape(len(engine.data.data2), -1).copy()
                self.assertTrue(np.isfinite(mass_data).all())
                self.assertTrue(np.isfinite(mz_grid).all())
                self.assertTrue((mass_data[:, 1] >= 0).all())
                self.assertTrue((mz_grid >= 0).all())
                self.assertAlmostEqual(mass_data[np.argmax(mass_data[:, 1]), 0], 66430, delta=100)
                return mass_data, mz_grid, mass_data[np.argmax(mass_data[:, 1]), 0]

            control = run({})
            beta = run({"beta": 50})
            point_smoothed = run({"psig": 10})
            for result in (beta, point_smoothed):
                self.assertAlmostEqual(result[2], control[2], delta=engine.config.massbins)
                self.assertGreater(np.max(np.abs(result[1] - control[1])), 1e-6)
            self.assertLess(
                np.abs(np.diff(point_smoothed[1], axis=0)).sum(),
                np.abs(np.diff(control[1], axis=0)).sum(),
            )

            suppressed = run({
                "suppression_topn": 1,
                "suppression_topx": 0.4,
                "suppression_satellite": 1,
                "suppression_harmonic": 1,
                "suppression_startit": 0,
            })
            self.assertAlmostEqual(suppressed[2], control[2], delta=engine.config.massbins)
            self.assertGreater(np.max(np.abs(suppressed[1] - control[1])), 1e-6)
            self.assertAlmostEqual(suppressed[1].sum(), control[1].sum(), delta=0.25 * control[1].sum())

            short_control = run({}, iterations=4)
            boundary_inactive = run({"suppression_topn": 1, "suppression_startit": 3}, iterations=4)
            boundary_active = run({"suppression_topn": 1, "suppression_startit": 2}, iterations=4)
            np.testing.assert_array_equal(boundary_inactive[0], short_control[0])
            np.testing.assert_array_equal(boundary_inactive[1], short_control[1])
            self.assertGreater(np.max(np.abs(boundary_active[1] - short_control[1])), 1e-6)
            self.assertAlmostEqual(boundary_active[2], short_control[2], delta=engine.config.massbins)

    def test_aqpz_linear_ccs_formula_and_round_trip(self):
        """The saved aqpz drift-tube calibration defines CCS in square angstroms."""
        config = UniDecConfig()
        config.config_import(str(REVIEWED_CONFIGS / "aqpz_conf.dat"))
        mass = np.array([90000.0, 100000.0, 105000.0])
        charge = np.array([10.0, 13.0, 18.0])
        drift_time = np.array([10.08, 12.5, 14.94])
        expected = _linear_ccs_reference(mass, charge, drift_time, config)

        actual = IM_functions.calc_linear_ccs(mass, charge, drift_time, config)
        round_trip = IM_functions.calc_linear_dt(mass, charge, actual, config)

        np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=0.01)
        np.testing.assert_allclose(round_trip, drift_time, rtol=1e-12, atol=1e-12)

    def test_variable_peak_width_text_and_hdf5_inputs(self):
        with tempfile.TemporaryDirectory(prefix="unidec-variable-pw-") as directory:
            spectrum = copy_unidec_example(Path(directory), "BSA.txt")
            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)
            engine.config.variablepw = 1
            engine.data.fwhmlist = np.full(len(engine.data.data2), 1.0)

            self.assertEqual(engine.run_unidec(silent=True), 0)
            np.testing.assert_array_equal(np.loadtxt(engine.config.fwhmfile), engine.data.fwhmlist)
            self.assertTrue(np.isfinite(engine.data.massdat).all())

            self.assertAlmostEqual(engine.data.massdat[np.argmax(engine.data.massdat[:, 1]), 0],
                                   66430, delta=100)

            np.savetxt(engine.config.fwhmfile, [1.0])
            invalid_text = subprocess.run(
                [engine.config.UniDecPath, engine.config.confname], cwd=Path(engine.config.confname).parent,
                capture_output=True, text=True, timeout=60
            )
            self.assertEqual(invalid_text.returncode, 12)
            self.assertIn("does not match processed data length", invalid_text.stderr)

            hdf_path = Path(directory, "variable-pw.hdf5")
            engine.config.write_hdf5(str(hdf_path))
            with h5py.File(hdf_path, "a") as hdf:
                group = hdf.require_group("ms_data")
                group.create_dataset("processed_data", data=engine.data.data2)
                group.create_dataset("fwhm", data=engine.data.fwhmlist)

            result = subprocess.run(
                [engine.config.UniDecPath, str(hdf_path)], capture_output=True, text=True, timeout=60
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with h5py.File(hdf_path, "r") as hdf:
                mass_data = hdf["ms_data/mass_data"][:]
                self.assertTrue(np.isfinite(mass_data).all())
                self.assertAlmostEqual(mass_data[np.argmax(mass_data[:, 1]), 0], 66430, delta=100)

            with h5py.File(hdf_path, "a") as hdf:
                del hdf["ms_data/fwhm"]
                hdf["ms_data"].create_dataset("fwhm", data=[1.0])
            invalid_hdf5 = subprocess.run(
                [engine.config.UniDecPath, str(hdf_path)], capture_output=True, text=True, timeout=60
            )
            self.assertEqual(invalid_hdf5.returncode, 12)
            self.assertIn("does not match processed data length", invalid_hdf5.stderr)

    def test_native_rejects_invalid_text_and_hdf5_spectra_before_writing_outputs(self):
        engine = UniDec(ignore_args=True, silent=True)
        _require_native_executable(engine)

        text_cases = {
            "empty": ("", "at least two"),
            "singleton": ("1000 1\n", "at least two"),
            "nonfinite-mz": ("nan 1\n1001 2\n", "non-finite"),
            "nonfinite-intensity": ("1000 1\n1001 inf\n", "non-finite"),
            "truncated": ("1000 1\n1001\n", "two numeric fields"),
        }
        with tempfile.TemporaryDirectory(prefix="unidec-native-invalid-") as directory:
            root = Path(directory)
            for name, (contents, message) in text_cases.items():
                with self.subTest(format="text", case=name):
                    case_dir = root / f"text-{name}"
                    case_dir.mkdir()
                    shutil.copy2(REVIEWED_CONFIGS / "BSA_conf.dat", case_dir / "BSA_conf.dat")
                    (case_dir / "BSA_input.dat").write_text(contents, encoding="ascii")

                    result = subprocess.run(
                        [engine.config.UniDecPath, str(case_dir / "BSA_conf.dat")],
                        cwd=case_dir,
                        capture_output=True,
                        text=True,
                        timeout=60,
                    )

                    self.assertEqual(result.returncode, 12, result.stdout + result.stderr)
                    self.assertIn(message, result.stderr)
                    self.assertEqual(
                        {path.name for path in case_dir.iterdir()},
                        {"BSA_conf.dat", "BSA_input.dat"},
                    )

            hdf5_cases = {
                "empty": (np.empty((0, 2)), "at least two"),
                "singleton": (np.array([[1000.0, 1.0]]), "at least two"),
                "nonfinite": (np.array([[1000.0, 1.0], [1001.0, np.nan]]), "non-finite"),
            }
            for name, (data, message) in hdf5_cases.items():
                with self.subTest(format="hdf5", case=name):
                    hdf_path = root / f"{name}.hdf5"
                    config = UniDecConfig()
                    config.config_import(str(REVIEWED_CONFIGS / "BSA_conf.dat"))
                    config.write_hdf5(str(hdf_path))
                    with h5py.File(hdf_path, "a") as hdf:
                        hdf.require_group("ms_data").create_dataset("processed_data", data=data)
                        before = []
                        hdf.visit(before.append)

                    result = subprocess.run(
                        [engine.config.UniDecPath, str(hdf_path)],
                        capture_output=True,
                        text=True,
                        timeout=60,
                    )

                    self.assertEqual(result.returncode, 12, result.stdout + result.stderr)
                    self.assertIn(message, result.stderr)
                    with h5py.File(hdf_path, "r") as hdf:
                        after = []
                        hdf.visit(after.append)
                    self.assertEqual(after, before)

    def test_native_text_config_uses_exact_parameter_keys(self):
        with tempfile.TemporaryDirectory(prefix="unidec-native-config-keys-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "BSA.txt")
            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)

            command = [engine.config.UniDecPath, engine.config.confname, "-nthreads", "1"]
            control = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(control.returncode, 0, control.stdout + control.stderr)
            expected = np.loadtxt(engine.config.massdatfile)

            with open(engine.config.confname, "a", encoding="utf-8") as config_file:
                config_file.write("prefix_startz 20\n")
                config_file.write("endz_suffix 30\n")
                config_file.write("numit_extra 1\n")

            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            actual = np.loadtxt(engine.config.massdatfile)

            np.testing.assert_array_equal(actual, expected)

    def test_native_resolves_relative_config_paths_from_config_directory(self):
        with tempfile.TemporaryDirectory(prefix="unidec-native-relative-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "BSA.txt")
            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)
            config_path = Path(engine.config.confname)
            config_path.write_text(config_path.read_text(encoding="utf-8"), encoding="utf-8", newline="\r\n")

            result = subprocess.run(
                [engine.config.UniDecPath, engine.config.confname],
                cwd=root,
                capture_output=True,
                text=True,
            )

            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertTrue(Path(engine.config.udir, "mass.txt").is_file())

    def test_synthetic_native_mass_and_charge_reconstruction(self):
        """A known 50 kDa charge series reconstructs its independently defined mass and charges."""
        target_mass = 50_000.0
        adduct_mass = 1.007276467
        source_charges = np.arange(8, 13)
        spectrum, _ = MassSpecBuilder.make_mass_spectrum(
            [[target_mass, 8.5, 10.2, 1.0, 1.0]],
            zrange=(source_charges[0], source_charges[-1]),
            mzrange=(4000, 6501),
            mz_bin_size=0.5,
            adductmass=adduct_mass,
            psfun=0,
            noise=0,
            baseline=0,
        )
        source_mz = (target_mass + adduct_mass * source_charges) / source_charges
        source_heights = spectrum[
            [np.argmin(np.abs(spectrum[:, 0] - mz)) for mz in source_mz], 1
        ]
        self.assertFalse(np.allclose(source_heights, source_heights[::-1]))

        with tempfile.TemporaryDirectory(prefix="unidec-native-synthetic-") as directory:
            spectrum_path = Path(directory, "synthetic.txt")
            np.savetxt(spectrum_path, spectrum)

            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum_path.name, directory, silent=True)

            for name, value in {
                "smooth": 0,
                "subbuff": 0,
                "intthresh": 0,
                "reductionpercent": 0,
                "mzbins": 0,
                "linflag": 2,
                "startz": 1,
                "endz": 50,
                "masslb": -45_000,
                "massub": -55_000,
                "massbins": 10,
                "adductmass": adduct_mass,
                "numit": 100,
                "mzsig": 0.85,
                "psfun": 0,
                "zzsig": 1,
                "psig": 0,
                "beta": 0,
                "msig": 0,
                "molig": 0,
                "baselineflag": 0,
                "poolflag": 0,
                "suppression_topn": 0,
                "suppression_topx": 0,
                "suppression_percent": 0,
                "suppression_harmonic": 0,
                "suppression_satellite": 0,
                "peakwindow": 100,
                "peakthresh": 0.1,
            }.items():
                setattr(engine.config, name, value)

            engine.process_data(silent=True)
            self.assertEqual(engine.run_unidec(silent=True), 0)

            expected_mass_axis = np.arange(45_000, 55_000, 10, dtype=float)
            np.testing.assert_array_equal(engine.data.massdat[:, 0], expected_mass_axis)
            self.assertEqual(engine.data.massgrid.size, len(expected_mass_axis) * 50)
            self.assertEqual(engine.data.mzgrid.shape, (len(engine.data.data2) * 50, 3))
            for values in (engine.data.massdat, engine.data.massgrid, engine.data.mzgrid, engine.data.fitdat):
                self.assertTrue(np.isfinite(values).all())
            for intensities in (
                engine.data.massdat[:, 1], engine.data.massgrid,
                engine.data.mzgrid[:, 2], engine.data.fitdat,
            ):
                self.assertTrue((intensities >= 0).all())

            dominant_mass = engine.data.massdat[np.argmax(engine.data.massdat[:, 1]), 0]
            self.assertAlmostEqual(dominant_mass, target_mass, delta=engine.config.massbins)

            charge_grid = engine.data.mzgrid[:, 2].reshape(len(engine.data.data2), 50)
            charge_axis = np.arange(1, 51)
            for mz, charge in zip(source_mz, source_charges):
                row = np.argmin(np.abs(engine.data.data2[:, 0] - mz))
                self.assertEqual(charge_axis[np.argmax(charge_grid[row])], charge)

            observed = engine.data.data2[:, 1] / np.max(engine.data.data2[:, 1])
            fitted = engine.data.fitdat / np.max(engine.data.fitdat)
            self.assertLessEqual(np.sqrt(np.mean((observed - fitted) ** 2)), 0.05)

            engine.pick_peaks(calc_dscore=False)
            self.assertEqual(len(engine.pks.peaks), 1)
            self.assertAlmostEqual(engine.pks.peaks[0].mass, target_mass, delta=engine.config.massbins)

    def test_adh_reviewed_native_results(self):
        """Reviewed 2026-12-21: bundled ADH settings produce three known mass/charge species."""
        with tempfile.TemporaryDirectory(prefix="unidec-native-adh-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "ADH.txt")
            config_dir = root / "ADH_unidecfiles"
            config_dir.mkdir()
            _copy_reviewed_config(config_dir, "ADH_conf.dat")

            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)
            self.assertEqual(engine.run_unidec(silent=True), 0)
            engine.pick_peaks()
            engine.autointegrate()

            self.assertAlmostEqual(engine.config.error, 0.95637, delta=0.005)
            peaks = sorted(engine.pks.peaks, key=lambda peak: peak.mass)
            expected = (
                (78560, 6.13, 560, 18.55, 19, 4.449, 0.436),
                (110920, 2.72, 350, 10.03, 9, 1.553, 0.422),
                (147980, 100, 800, 26.30, 26, 100.0, 0.914),
            )
            self.assertEqual(len(peaks), len(expected))
            for peak, (mass, height, fwhm, mean_charge, apex_charge, integral, dscore) in zip(peaks, expected):
                weighted_charge, charge_apex = _charge_summary(engine, peak)
                self.assertAlmostEqual(peak.mass, mass, delta=20)
                self.assertAlmostEqual(peak.height, height, delta=0.5)
                self.assertAlmostEqual(peak.errorFWHM, fwhm, delta=20)
                self.assertAlmostEqual(weighted_charge, mean_charge, delta=0.1)
                self.assertEqual(charge_apex, apex_charge)
                self.assertAlmostEqual(peak.integral, integral, delta=0.05)
                self.assertAlmostEqual(peak.dscore, dscore, delta=0.01)
            self.assertAlmostEqual(engine.pks.uniscore, 0.87218, delta=0.01)

    def test_adh_smart_modes_conserve_linearization_total_and_recover_tetramer(self):
        from unidec import tools

        for mode in (5, 6):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory(prefix='unidec-smart-adh-') as directory:
                root = Path(directory)
                spectrum = copy_unidec_example(root, 'ADH.txt')
                config_dir = root / 'ADH_unidecfiles'
                config_dir.mkdir()
                _copy_reviewed_config(config_dir, 'ADH_conf.dat')
                engine = UniDec(ignore_args=True, silent=True)
                _require_native_executable(engine)
                engine.open_file(spectrum.name, directory, silent=True)
                engine.config.linflag = mode
                raw = tools.datachop(engine.data.rawdata, engine.config.minmz, engine.config.maxmz)
                binned = tools.linearize(raw, engine.config.mzbins, mode)
                self.assertAlmostEqual(binned[:, 1].sum() / raw[:, 1].sum(), 1, places=12)
                engine.process_data(silent=True)
                self.assertEqual(engine.run_unidec(silent=True), 0)
                mass, intensity = engine.data.massdat.T
                self.assertAlmostEqual(mass[np.argmax(intensity)], 147980,
                                       delta=3 * engine.config.massbins)

    def test_bsa_native_outputs_match_imported_axis_dimensions(self):
        """Reviewed BSA results and native output dimensions remain stable."""
        with tempfile.TemporaryDirectory(prefix="unidec-native-ms-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "BSA.txt")
            config_dir = root / "BSA_unidecfiles"
            config_dir.mkdir()
            _copy_reviewed_config(config_dir, "BSA_conf.dat")

            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)

            self.assertEqual(engine.run_unidec(silent=True), 0)

            zlen = engine.config.endz - engine.config.startz + 1
            mzlen = len(engine.data.data2)
            self.assertEqual(engine.data.massdat.ndim, 2)
            self.assertEqual(engine.data.massdat.shape[1], 2)
            self.assertEqual(engine.data.fitdat.shape, (mzlen,))
            self.assertEqual(engine.data.mzgrid.shape, (mzlen * zlen, 3))
            self.assertTrue(np.isfinite(engine.data.massdat).all())
            self.assertTrue(np.isfinite(engine.data.fitdat).all())
            self.assertTrue(np.isfinite(engine.data.mzgrid).all())
            engine.pick_peaks()
            engine.autointegrate()
            self.assertAlmostEqual(engine.config.error, 0.99728, delta=0.005)
            self.assertEqual(len(engine.pks.peaks), 1)
            peak = engine.pks.peaks[0]
            weighted_charge, charge_apex = _charge_summary(engine, peak)
            self.assertAlmostEqual(peak.mass, 66430, delta=20)
            self.assertAlmostEqual(peak.height, 100, delta=0.5)
            self.assertAlmostEqual(peak.errorFWHM, 30, delta=20)
            self.assertAlmostEqual(weighted_charge, 14.92, delta=0.1)
            self.assertEqual(charge_apex, 15)
            self.assertEqual(peak.integralrange, [peak.mass - 500, peak.mass + 500])
            self.assertAlmostEqual(peak.integral, 100.0, delta=0.01)
            self.assertAlmostEqual(peak.dscore, 0.96988, delta=0.01)
            self.assertAlmostEqual(engine.pks.uniscore, 0.96724, delta=0.01)
            self.assertTrue(
                all(engine.config.masslb <= peak.mass <= engine.config.massub for peak in engine.pks.peaks)
            )

    def test_popc_native_results_agree_across_thread_counts(self):
        with tempfile.TemporaryDirectory(prefix="unidec-popc-threads-") as directory:
            spectrum = copy_unidec_example(Path(directory), "POPC_Nanodiscs.txt")
            engine = UniDec(ignore_args=True, silent=True)
            _require_native_executable(engine)
            # Opening only the spectrum uses the defaults that expose order-dependent pruning.
            engine.open_file(spectrum.name, directory, silent=True)
            config = engine.config
            config.poolflag = 1
            config.rawflag = 1
            config.netflag = 0
            engine.process_data(silent=True)

            paths = [Path(filename) for filename in (
                config.massdatfile, config.fitdatfile, config.mzgridfile, config.massgridfile,
            )]
            outputs = []
            for threads in (1, 28):
                for path in [*paths, Path(config.errorfile)]:
                    path.unlink(missing_ok=True)
                result = subprocess.run(
                    [config.UniDecPath, config.confname, "-nthreads", str(threads)],
                    capture_output=True, text=True, timeout=120,
                    env={**os.environ, "OMP_DYNAMIC": "FALSE"},
                )
                output = result.stdout + result.stderr
                if "OpenMP is unavailable" in output:
                    require_native(False, "Packaged native executable does not support OpenMP")
                self.assertEqual(result.returncode, 0, output)
                self.assertIn(f"Number of Threads: {threads}", output)

                checksums = {}
                for path in paths:
                    data = path.read_bytes()
                    self.assertTrue(data, path.name)
                    checksums[path.name] = hashlib.sha256(data).hexdigest()
                summary = Path(config.errorfile).read_text().splitlines()
                checksums["fit summary"] = [line for line in summary if not line.startswith("time =")]
                outputs.append(checksums)

            for name, expected in outputs[0].items():
                with self.subTest(output=name):
                    self.assertEqual(outputs[1][name], expected)

    def test_popc_raw_grid_uniscore_matches_python(self):
        with tempfile.TemporaryDirectory(prefix="unidec-popc-score-") as directory:
            spectrum = copy_unidec_example(Path(directory), "POPC_Nanodiscs.txt")
            engine = UniDec(ignore_args=True, silent=True)
            engine.open_file(spectrum.name, directory, silent=True)
            config = engine.config
            config.UniDecPath = os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath)
            _require_native_executable(engine)
            config.poolflag = 1
            config.rawflag = 1
            config.netflag = 0
            engine.process_data(silent=True)

            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                status = engine.run_unidec(silent=False)
            self.assertEqual(status, 0, output.getvalue())
            prefix = "Average Peaks Score (UniScore):"
            native_scores = [float(line.split(prefix)[1]) for line in output.getvalue().splitlines()
                             if prefix in line]
            self.assertEqual(len(native_scores), 1, output.getvalue())
            self.assertGreater(len(engine.pick_peaks(calc_dscore=False)), 0)
            engine.dscore()
            self.assertGreater(engine.pks.uniscore, .1)
            self.assertAlmostEqual(native_scores[0], engine.pks.uniscore, delta=.001)

    def test_aqpz_im_native_outputs_match_imported_axis_dimensions(self):
        """The packaged executable must produce a complete, internally consistent IM result set."""
        # Reduce CPU-dependent FFT variation on MKL builds.
        env = mock.patch.dict(os.environ, {"MKL_CBWR": "COMPATIBLE"})
        env.start()
        self.addCleanup(env.stop)
        with tempfile.TemporaryDirectory(prefix="unidec-native-im-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "IMMS", "aqpz.dat")
            config_dir = root / "aqpz_unidecfiles"
            config_dir.mkdir()
            _copy_reviewed_config(config_dir, "aqpz_conf.dat")

            engine = UniDecIM(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)

            self.assertEqual(engine.run_unidec(silent=True), 0)

            mzlen = len(np.unique(engine.data.data3[:, 0]))
            dtlen = len(np.unique(engine.data.data3[:, 1]))
            zlen = engine.config.endz - engine.config.startz + 1
            self.assertEqual(engine.data.massdat.ndim, 2)
            self.assertEqual(engine.data.massdat.shape[1], 2)
            self.assertEqual(engine.data.ccsdata.ndim, 2)
            self.assertEqual(engine.data.ccsdata.shape[1], 2)
            self.assertEqual(
                engine.data.massccs.shape,
                (len(engine.data.massdat), len(engine.data.ccsdata)),
            )
            self.assertEqual(engine.data.ccsz.shape, (zlen, len(engine.data.ccsdata)))
            self.assertEqual(engine.data.mztgrid.shape, (mzlen, dtlen, zlen))
            self.assertEqual(engine.data.mzgrid.shape, (mzlen * zlen, 3))
            for values in (
                engine.data.massdat,
                engine.data.ccsdata,
                engine.data.massccs,
                engine.data.ccsz,
                engine.data.mztgrid,
                engine.data.mzgrid,
            ):
                self.assertTrue(np.isfinite(values).all())

            engine.pick_peaks()
            # The fit score uses an R²-like scale. Require a good fit across FFT backends.
            self.assertGreaterEqual(engine.config.error, 0.86)
            self.assertLessEqual(engine.config.error, 1.0)
            observed = engine.data.data3[:, 2].astype(np.float64)
            observed /= observed.max()
            fitted = engine.data.fitdat2d[:, 2].astype(np.float64)
            expected_fit = 1 - np.sum((fitted - observed) ** 2) / np.sum((observed - observed.mean()) ** 2)
            # The native error file reports six decimal places.
            self.assertAlmostEqual(engine.config.error, expected_fit, delta=1e-6)
            # The middle peak's normalized height varies more across FFT builds.
            expected = (
                (98849.92, 100, 5, 13.47, 13, 5508.26, 5001.27),
                (99619.92, 91.56, 8, 13.37, 13, 5465.03, 4921.27),
                # Direct double-precision summation of each smoothing window gives 56.36.
                (100389.92, 56.36, 5, 13.31, 13, 5440.15, 4921.27),
            )
            peaks = sorted(
                sorted(engine.pks.peaks, key=lambda peak: peak.height, reverse=True)[: len(expected)],
                key=lambda peak: peak.mass,
            )
            self.assertEqual(len(peaks), len(expected))
            ccs_axis = engine.data.ccsdata[:, 0]
            for peak, values in zip(peaks, expected):
                mass, height, height_delta, mean_charge, apex_charge, mean_ccs, apex_ccs = values
                with self.subTest(mass=mass):
                    weighted_charge, charge_apex = _charge_summary(engine, peak)
                    weighted_ccs, ccs_apex_bin = _ccs_summary(engine, peak)
                    self.assertAlmostEqual(peak.mass, mass, delta=20)
                    self.assertAlmostEqual(peak.height, height, delta=height_delta)
                    self.assertAlmostEqual(weighted_charge, mean_charge, delta=0.1)
                    self.assertEqual(charge_apex, apex_charge)
                    # FFT rounding can redistribute intensity across the CCS profile.
                    self.assertAlmostEqual(weighted_ccs, mean_ccs, delta=0.01 * mean_ccs)
                    # Allow adjacent bins even when the exported CCS coordinates are rounded.
                    expected_apex_bin = np.argmin(np.abs(ccs_axis - apex_ccs))
                    self.assertLessEqual(abs(ccs_apex_bin - expected_apex_bin), 1)
            self.assertTrue(
                all(engine.config.masslb <= peak.mass <= engine.config.massub for peak in engine.pks.peaks)
            )

    def test_aqpz_native_integration_preserves_independent_mass_ccs_centroid(self):
        """Forward integration places the native m/z-drift grid on the calibrated CCS grid."""
        with tempfile.TemporaryDirectory(prefix="unidec-native-ccs-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "IMMS", "aqpz.dat")
            config_dir = root / "aqpz_unidecfiles"
            config_dir.mkdir()
            _copy_reviewed_config(config_dir, "aqpz_conf.dat")

            engine = UniDecIM(ignore_args=True, silent=True)
            _require_native_executable(engine)
            engine.open_file(spectrum.name, directory, silent=True)
            engine.process_data(silent=True)
            engine.config.poolflag = 0

            self.assertEqual(engine.run_unidec(silent=True), 0)

            mz_axis = np.unique(engine.data.data3[:, 0])
            drift_axis = np.unique(engine.data.data3[:, 1])
            charge_axis = np.asarray(engine.data.ztab)
            mass = (
                (mz_axis[:, np.newaxis] - engine.config.adductmass)
                * charge_axis[np.newaxis, :]
            )
            ccs = _linear_ccs_reference(
                mass[:, np.newaxis, :],
                charge_axis[np.newaxis, np.newaxis, :],
                drift_axis[np.newaxis, :, np.newaxis],
                engine.config,
            )
            mass_grid = np.broadcast_to(mass[:, np.newaxis, :], engine.data.mztgrid.shape)
            output_mass_axis = engine.data.massdat[:, 0]
            output_ccs_axis = engine.data.ccsdata[:, 0]
            interior = (
                (mass_grid > output_mass_axis[0])
                & (mass_grid < output_mass_axis[-1])
                & (ccs > output_ccs_axis[0])
                & (ccs < output_ccs_axis[-1])
            )
            source_weights = np.where(interior, engine.data.mztgrid, 0)
            expected_total = np.sum(source_weights, dtype=np.float64)
            expected_mass = np.sum(source_weights * mass_grid) / expected_total
            expected_ccs = np.sum(source_weights * ccs) / expected_total

            transformed = np.asarray(engine.data.massccs)
            actual_total = np.sum(transformed, dtype=np.float64)
            actual_mass = np.average(output_mass_axis, weights=np.sum(transformed, axis=1))
            actual_ccs = np.average(output_ccs_axis, weights=np.sum(transformed, axis=0))

            self.assertAlmostEqual(actual_total, expected_total, delta=expected_total * 1e-5)
            self.assertAlmostEqual(
                actual_mass, expected_mass, delta=engine.config.massbins / 2
            )
            self.assertAlmostEqual(
                actual_ccs, expected_ccs, delta=engine.config.ccsbins / 2
            )


if __name__ == "__main__":
    unittest.main()
