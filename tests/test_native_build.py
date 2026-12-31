import ctypes
import math
import os
import platform
import subprocess
import tempfile
import unittest
from pathlib import Path

from unidec.modules.unidecstructure import UniDecConfig

from tests._test_support import require_engine


def _convolve_three_bin_gaussian(values, axis):
    import numpy as np

    # Direct circular convolution for a symmetric, unit-area Gaussian on three bins.
    distance = np.arange(3)
    kernel = np.exp(-0.5 * distance ** 2) + np.exp(-0.5 * (distance - 3) ** 2)
    kernel /= kernel.sum()
    return sum(weight * np.roll(values, offset, axis=axis) for offset, weight in enumerate(kernel))


def _one_gaussian_deconvolution_step(observed, *axes):
    import numpy as np

    def convolve(values):
        for axis in axes:
            values = _convolve_three_bin_gaussian(values, axis)
        return values

    initial_fit = convolve(observed)
    ratio = np.divide(observed, initial_fit, out=np.zeros_like(observed), where=initial_fit > 0)
    estimate = observed * convolve(ratio)
    return estimate, convolve(estimate)


class TestNativeBuild(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        require_engine()

    def test_smart_modes_select_the_matching_native_kernel(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        for mode, expected in ((5, 1), (6, 0)):
            with self.subTest(mode=mode):
                config = Config()
                unideclib.SetDefaultConfig(ctypes.byref(config))
                config.linflag = mode
                unideclib.PostImport(ctypes.byref(config))
                self.assertEqual(config.speedyflag, expected)

    def test_smart_modes_round_trip_native_text_and_hdf5(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        unideclib.LoadConfig.argtypes = [Config, ctypes.c_char_p]
        unideclib.LoadConfig.restype = Config
        unideclib.mh5openfile.argtypes = [ctypes.c_char_p]
        unideclib.mh5openfile.restype = ctypes.c_int64
        unideclib.mh5closefile.argtypes = [ctypes.c_int64]
        unideclib.mh5closefile.restype = ctypes.c_int
        unideclib.mh5LoadConfig.argtypes = [Config, ctypes.c_int64]
        unideclib.mh5LoadConfig.restype = Config
        with tempfile.TemporaryDirectory() as directory:
            for mode in (5, 6):
                source = UniDecConfig()
                source.linflag = mode
                for suffix in ('dat', 'hdf5'):
                    with self.subTest(mode=mode, format=suffix):
                        path = Path(directory, f'config.{suffix}')
                        config = Config()
                        unideclib.SetDefaultConfig(ctypes.byref(config))
                        if suffix == 'dat':
                            source.config_export(str(path))
                            restored = unideclib.LoadConfig(config, os.fsencode(path))
                        else:
                            source.write_hdf5(str(path))
                            handle = unideclib.mh5openfile(os.fsencode(path))
                            self.assertGreaterEqual(handle, 0)
                            try:
                                restored = unideclib.mh5LoadConfig(config, handle)
                            finally:
                                self.assertEqual(unideclib.mh5closefile(handle), 1)
                        self.assertEqual(restored.linflag, mode)
                        self.assertEqual(restored.speedyflag, int(mode == 5))

    def test_smart_constant_spacing_convolution_matches_python_and_gaussian(self):
        from types import SimpleNamespace
        import numpy as np
        from unidec import tools

        config = UniDecConfig()
        config.initialize_system_paths()
        axis = np.arange(100., 165.)
        data = np.column_stack((axis, np.ones(len(axis))))
        peaks = SimpleNamespace(plen=1, peaks=[
            SimpleNamespace(mztab=np.array([[132., 4., 32.]]))])
        python = tools.makeconvspecies(data, peaks,
                                      SimpleNamespace(linflag=5, mzsig=2.35482, mzbins=1., psfun=0))[0]
        # The documented FWHM conversion makes sigma exactly one m/z.
        expected = 4 * np.exp(-.5 * (axis - 132) ** 2)
        np.testing.assert_allclose(python, expected, atol=1e-12)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            np.savetxt(root / 'input.dat', data)
            sticks = np.zeros(len(axis), dtype=np.float32)
            sticks[32] = 4
            sticks.tofile(root / 'result_grid.bin')
            np.savetxt(root / 'result_peaks.dat', [[264, 4]])
            path = root / 'conf.dat'
            path.write_text('input input.dat\noutput result\nstartz 2\nendz 2\n'
                            'adductmass 0\npsfun 0\nmzsig 2.35482\nlinflag 5\n', encoding='ascii')
            result = subprocess.run([config.UniDecPath, str(path), '-conv'], cwd=root,
                                    capture_output=True, text=True, timeout=30,
                                    env={**os.environ, 'OMP_NUM_THREADS': '2'})
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            native = np.fromfile(root / 'result_conv.bin', dtype=np.float32)
            np.testing.assert_allclose(native, expected, rtol=2e-5, atol=1e-7)
            np.testing.assert_allclose(native, python, rtol=2e-5, atol=1e-7)

    def test_platform_executable_loads(self):
        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(config.UniDecPath)
        self.assertTrue(executable.is_file(), f"Missing native executable: {executable}")

        result = subprocess.run(
            [str(executable)],
            capture_output=True,
            text=True,
            timeout=30,
        )

        self.assertEqual(result.returncode, 88)
        self.assertIn("Universal Deconvolution", result.stdout)

    def test_native_1d_run_rejects_zero_charge_and_mass_smoothing(self):
        import h5py
        from unidec.modules.unidecwrapper import Config, Decon, Input, unideclib

        native = Config()
        unideclib.SetDefaultConfig(ctypes.byref(native))
        native.zsig = native.msig = 0
        self.assertEqual(unideclib.run_unidec_core(native, Input(), ctypes.byref(Decon()), 0), 52)

        config = UniDecConfig()
        config.initialize_system_paths()
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            text_path = root / "conf.dat"
            text_path.write_text("zzsig 0\nmsig 0\ninput missing.dat\noutput output\n", encoding="ascii")
            hdf_path = root / "meta.hdf5"
            with h5py.File(hdf_path, "w") as hdf:
                hdf.create_group("config").attrs.update(zzsig=0, msig=0, meta_fast=1)
                hdf.create_group("ms_dataset").attrs["num"] = 2

            for args in ((text_path,), (hdf_path, "-all"), (hdf_path, "-decon")):
                with self.subTest(args=args):
                    result = subprocess.run(
                        [config.UniDecPath, *args], cwd=root, capture_output=True, text=True, timeout=30,
                    )
                    self.assertEqual(result.returncode, 52, result.stdout + result.stderr)
                    self.assertIn("Charge and mass smoothing cannot both be zero", result.stderr)
            self.assertEqual(set(root.iterdir()), {text_path, hdf_path})

    def test_platform_shared_library_loads(self):
        system = platform.system()
        library_name = {
            "Windows": "unideclib.dll",
            "Darwin": "libunideclib.dylib",
            "Linux": "libunideclib.so",
        }.get(system)
        if library_name is None:
            self.skipTest(f"No native library name configured for {system}")

        library = Path(__file__).resolve().parents[1] / "unidec" / "bin" / library_name
        self.assertTrue(library.is_file(), f"Missing native shared library: {library}")
        ctypes.CDLL(str(library))

    def test_native_text_loader_reads_variable_peak_width_settings(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        with tempfile.TemporaryDirectory(prefix="unidec-native-config-") as directory:
            path = Path(directory, "config.dat")
            path.write_text(
                "input input.dat\n"
                "output output\n"
                "variablepw 2\n"
                "minratio 0.25\n"
                "fwhmfile fwhm.dat\n",
                encoding="utf-8",
            )

            config = Config()
            unideclib.SetDefaultConfig(ctypes.byref(config))
            unideclib.LoadConfig.argtypes = [Config, ctypes.c_char_p]
            unideclib.LoadConfig.restype = Config

            restored = unideclib.LoadConfig(config, os.fsencode(path))

            self.assertEqual(restored.variablepw, 2)
            self.assertAlmostEqual(restored.minratio, 0.25)
            self.assertEqual(Path(os.fsdecode(restored.fwhmfile)), path.parent / "fwhm.dat")

    def test_native_text_loader_scopes_im_width_and_reads_canonical_ccs(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "conf.dat")
            unideclib.LoadConfig.argtypes = [Config, ctypes.c_char_p]
            unideclib.LoadConfig.restype = Config
            for imflag, width in ((1, 3.), (0, 1.)):
                with self.subTest(imflag=imflag):
                    path.write_text("ccssig 3\ncsig 5\npsfunz 0\n"
                                    f"imflag {imflag}\ntwaveflag 0\n"
                                    "ubnativeccs 150\nlbnativeccs -150\n"
                                    "nativeccsub 999\nnativeccslb -999\n",
                                    encoding="ascii")
                    config = Config()
                    unideclib.SetDefaultConfig(ctypes.byref(config))
                    restored = unideclib.LoadConfig(config, os.fsencode(path))
                    self.assertAlmostEqual(restored.csig, width / 2.35482, places=6)
                    # Canonical names win over the legacy aliases, as in Python.
                    self.assertEqual((restored.nativeccsub, restored.nativeccslb), (999, -999))

    def test_native_text_loader_reads_peak_shapes_as_exact_keys(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "conf.dat")
            unideclib.LoadConfig.argtypes = [Config, ctypes.c_char_p]
            unideclib.LoadConfig.restype = Config
            for lines in (("psfun 1", "psfunz 2"), ("psfunz 2", "psfun 1")):
                with self.subTest(lines=lines):
                    path.write_text("\n".join((*lines, "psfun_extra 0", "psfunz_extra 0", "normthresh 0", "")),
                                    encoding="ascii")
                    config = Config()
                    unideclib.SetDefaultConfig(ctypes.byref(config))
                    restored = unideclib.LoadConfig(config, os.fsencode(path))
                    self.assertEqual((restored.psfun, restored.zpsfun, restored.normthresh), (1, 2, 0))

    def test_python_native_config_maps_peak_shapes_and_automatic_bounds(self):
        from unidec.modules.unidecwrapper import py_to_c_config

        config = UniDecConfig()
        config.psfun = 1
        config.psfunz = 2
        config.maxmz = 523.5
        native = py_to_c_config(config)
        self.assertEqual((native.psfun, native.zpsfun), (1, 2))
        self.assertEqual((native.minmz, native.maxmz), (-1.0, 523.5))

    def test_native_hdf5_loader_reads_persisted_values_and_legacy_fallbacks(self):
        import h5py
        from unidec.modules.unidecwrapper import Config, unideclib

        open_file = unideclib.mh5openfile
        open_file.argtypes = [ctypes.c_char_p]
        open_file.restype = ctypes.c_int64
        close_file = unideclib.mh5closefile
        close_file.argtypes = [ctypes.c_int64]
        close_file.restype = ctypes.c_int
        load = unideclib.mh5LoadConfig
        load.argtypes = [Config, ctypes.c_int64]
        load.restype = Config
        settings = dict(
            variablepw=2, minratio=0.25, normthresh=0, suppression_topn=2,
            suppression_topx=0.375, suppression_percent=0.125, suppression_startit=7,
            suppression_harmonic=3, suppression_satellite=4,
        )
        legacy = dict(zpsfn=2, ubnativeccs=300, lbnativeccs=-300, csig=5)
        for flags, canonical, expected in (
            ({"imflag": 1}, {"ccssig": 3, "zsig": 7}, (0, 100, -100, 3)),
            ({"cdmsflag": 1}, {"ccssig": 3, "zsig": 7}, (0, 100, -100, 7)),
            ({"imflag": 1}, {}, (2, 300, -300, 5)),
            ({"cdmsflag": 1}, {}, (2, 300, -300, 5)),
        ):
            if canonical:
                canonical.update(psfunz=0, nativeccsub=100, nativeccslb=-100)
            with self.subTest(flags=flags, canonical=canonical), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "config.hdf5")
                with h5py.File(path, "w") as hdf:
                    hdf.create_group("config").attrs.update(settings | legacy | flags | canonical)
                file_id = open_file(os.fsencode(path))
                self.assertGreaterEqual(file_id, 0)
                try:
                    config = Config()
                    unideclib.SetDefaultConfig(ctypes.byref(config))
                    restored = load(config, file_id)
                finally:
                    self.assertEqual(close_file(file_id), 1)
                for name, value in settings.items():
                    self.assertEqual(getattr(restored, name), value, name)
                shape, ccs_upper, ccs_lower, width = expected
                self.assertEqual((restored.zpsfun, restored.nativeccsub, restored.nativeccslb),
                                 (shape, ccs_upper, ccs_lower))
                self.assertAlmostEqual(restored.csig, width / 2.35482 if shape == 0 else width, places=6)

    def test_native_text_loader_scopes_cd_and_uccd_keys(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "conf.dat")
            unideclib.LoadConfig.argtypes = [Config, ctypes.c_char_p]
            unideclib.LoadConfig.restype = Config
            cases = (
                ("zsig 0\ncdzsig -0.5\nchromsig 2.5\nzzsig 1\ncdmsflag 2\n", 0, -0.5, 2.5),
                ("zsig 5\ncdzsig -0.5\ndtsig 2.5\ncdmsflag 2\n", 5, -0.5, 0),
                ("zsig 5\ncdzsig 1\nchromsig 2.5\ncdmsflag 1\n", 5, 1, 0),
                ("zsig 0\ncdzsig -0.5\nchromsig 2.5\nccssig 3\nzzsig 1\nimflag 1\ncdmsflag 2\n", 3, 1, 0),
            )
            for source, width, smoothing, chrom_width in cases:
                with self.subTest(source=source):
                    path.write_text(source, encoding="ascii")
                    config = Config()
                    unideclib.SetDefaultConfig(ctypes.byref(config))
                    restored = unideclib.LoadConfig(config, os.fsencode(path))
                    self.assertAlmostEqual(restored.csig, width / 2.35482, places=6)
                    self.assertEqual(restored.zsig, smoothing)
                    self.assertAlmostEqual(restored.chromsig, chrom_width / 2.35482, places=6)

    def run_meta(self, path, command):
        config = UniDecConfig()
        config.initialize_system_paths()
        result = subprocess.run(
            [config.UniDecPath, str(path), command], capture_output=True, text=True,
            env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_meta_processing_removes_constant_background_at_both_ends(self):
        import h5py
        import numpy as np

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "background.hdf5")
            signal = [0, 0, 3, 0, 0]
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(subbuff=1, datanorm=0)
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 1
                scans.create_dataset("0/raw_data", data=list(zip(range(100, 105), np.array(signal) + 10)))
            self.run_meta(path, "-proc")
            with h5py.File(path, "r") as hdf:
                np.testing.assert_allclose(
                    hdf["ms_dataset/0/processed_data"][:], list(zip(range(100, 105), signal)), atol=2e-6,
                )

    def test_meta_processing_uses_both_sides_of_the_background_window(self):
        import h5py
        import numpy as np

        axis = range(100, 105)
        signal = [10, 5, 9, 8, 12]
        local_minima = [5, 5, 5, 8, 8]
        expected = []
        for i, intensity in enumerate(signal):
            weights = [math.exp(-0.5 * (i - j)**2) if abs(i - j) <= 3 else 0 for j in range(5)]
            baseline = sum(w * y for w, y in zip(weights, local_minima)) / sum(weights)
            expected.append(max(0, intensity - baseline))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "background-window.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(subbuff=1, datanorm=0)
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 1
                scans["0/raw_data"] = list(zip(axis, signal))
            self.run_meta(path, "-proc")
            with h5py.File(path, "r") as hdf:
                np.testing.assert_allclose(hdf["ms_dataset/0/processed_data"][:],
                                           list(zip(axis, expected)), atol=2e-6)

    def test_meta_peak_commands_replace_previous_results_when_no_peaks_pass(self):
        import h5py

        for command, outputs in (
            ("-peaks", {"ms_dataset/0/peakdata": (0, 2)}),
            ("-extract", {"peaks/peakdata": (0, 3), "peaks/extracts": (1, 0)}),
        ):
            with self.subTest(command=command), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "no-peaks.hdf5")
                with h5py.File(path, "w") as hdf:
                    hdf.create_group("config").attrs.update(peakthresh=20, normthresh=0, meta_fast=1)
                    scans = hdf.create_group("ms_dataset")
                    scans.attrs["num"] = 1
                    scans["0/mass_data"] = [[100, 0], [101, 10], [102, 0]]
                    scans["mass_axis"] = [100, 101, 102]
                    scans["mass_sum"] = [0, 10, 0]
                    for name in outputs:
                        hdf[name] = [[101, 10]]
                self.run_meta(path, command)
                with h5py.File(path, "r") as hdf:
                    for name, shape in outputs.items():
                        self.assertEqual(hdf[name].shape, shape, name)

    def test_meta_charge_extraction_includes_the_upper_mass_bin(self):
        import h5py

        for choice, expected in ((0, 3), (1, 29 / 11)):
            with self.subTest(choice=choice), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "charges.hdf5")
                with h5py.File(path, "w") as hdf:
                    hdf.create_group("config").attrs.update(exchoicez=choice, exwindow=1, exnormz=0)
                    scans = hdf.create_group("ms_dataset")
                    scans.attrs["num"] = 1
                    scans["0/mass_data"] = [[100, 0], [101, 4], [102, 7]]
                    scans["0/charge_data"] = [[2, 4], [3, 7]]
                    scans["0/mass_grid"] = [0, 0, 4, 0, 0, 7]
                    scans["0/mz_grid"] = [4, 7]
                    hdf["peaks/peakdata"] = [[101, 4, 0]]
                self.run_meta(path, "-charges")
                with h5py.File(path, "r") as hdf:
                    self.assertAlmostEqual(hdf["peaks/extracts"][0, 0], expected, places=6)

    def test_meta_estimated_area_returns_zero_outside_scan_mass_range(self):
        import h5py
        import numpy as np

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "estimated-area.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(
                    exchoice=5, exwindow=4, exnorm=0, peakwindow=1, peakthresh=1, normthresh=0, meta_fast=1,
                )
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 1
                scans["mass_axis"] = [98, 99, 100, 101, 102, 103, 104, 105, 106]
                scans["mass_sum"] = [0, 10, 0, 0, 0, 0, 0, 10, 0]
                scans["0/mass_data"] = [[100, 8], [101, 4], [102, 2], [103, 4], [104, 8]]
            self.run_meta(path, "-extract")
            with h5py.File(path, "r") as hdf:
                np.testing.assert_array_equal(hdf["peaks/peakdata"][:, 0], [99, 105])
                np.testing.assert_array_equal(hdf["peaks/extracts"][:], [[0, 0]])

    def test_meta_processing_bins_reduces_and_thresholds(self):
        import h5py
        import numpy as np

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "process.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(
                    mzbins=2, reductionpercent=25, intthresh=4, datanorm=0,
                )
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 1
                scans["0/raw_data"] = list(zip(range(100, 107), [1, 1, 2, 4, 6, 8, 5]))
            self.run_meta(path, "-proc")
            with h5py.File(path, "r") as hdf:
                # Pooled means are 1, 3, 7, 5. Reduction drops 1 and the cutoff zeroes 3.
                np.testing.assert_array_equal(hdf["ms_dataset/0/processed_data"][:],
                                              [[102.5, 0], [104.5, 7], [106, 5]])

    def test_meta_extraction_modes_and_normalization(self):
        import h5py
        import numpy as np

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "extract.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(
                    exwindow=3, exthresh=0, peakwindow=1, peakthresh=1,
                    normthresh=0, meta_fast=1, peaknorm=0,
                )
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 2
                intensities = [1, 4, 8, 3, 1]
                for i, (left, right) in enumerate(((1, 2), (3, 1))):
                    scans[f"{i}/mass_data"] = list(zip(
                        range(100, 113), [v * left for v in intensities] + [0, 0, 0] + [v * right for v in intensities],
                    ))
                scans["mass_axis"] = range(100, 113)
                scans["mass_sum"] = [0, 10, 0, 0, 0, 0, 0, 0, 0, 8, 0, 0, 0]
            gaussian_area = 16 * math.sqrt(math.pi / math.log(2)) / 2
            for choice, threshold, expected in (
                (0, 0, [[4, 8], [12, 4]]),
                (1, 0, [[8, 16], [24, 8]]),
                (2, 0, [[16, 32], [48, 16]]),
                (2, 25, [[0, 23], [34.5, 0]]),
                (3, 0, [[1733 / 17, 1869 / 17]] * 2),
                (4, 0, [[102, 110]] * 2),
                (5, 0, [[gaussian_area, 2 * gaussian_area], [3 * gaussian_area, gaussian_area]]),
            ):
                self.assert_meta_extracts(path, expected, exchoice=choice, exnorm=0, exthresh=threshold)
            for norm, expected in (
                (1, [[0.5, 1], [1, 1 / 3]]),
                (2, [[1 / 3, 2 / 3], [0.75, 0.25]]),
                (3, [[1 / 3, 1], [1, 0.5]]),
                (4, [[0.25, 2 / 3], [0.75, 1 / 3]]),
            ):
                self.assert_meta_extracts(path, expected, exchoice=0, exnorm=norm)

    def assert_meta_extracts(self, path, expected, **settings):
        import h5py
        import numpy as np

        with self.subTest(**settings):
            with h5py.File(path, "r+") as hdf:
                hdf["config"].attrs.update(settings)
            self.run_meta(path, "-extract")
            with h5py.File(path, "r") as hdf:
                np.testing.assert_array_equal(hdf["peaks/peakdata"][:], [[101, 10, 0], [109, 8, 0]])
                np.testing.assert_allclose(hdf["peaks/extracts"][:], expected, rtol=2e-6)

    def test_meta_all_and_grid_refresh_reconstruct_known_mass(self):
        import h5py
        import numpy as np

        axis = [100, 101, 102, 103]
        raw = [[1, 4, 2, 1], [2, 8, 4, 2]]
        mass = [[0, 4, 2, 0], [0, 8, 4, 0]]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "all.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(
                    startz=1, endz=1, adductmass=0, mzsig=0, zzsig=0, msig=1, molig=1,
                    masslb=98, massub=106, massbins=1, numit=1, rawflag=1, meta_fast=1,
                    datanorm=0, normthresh=0, peakthresh=3, peakwindow=1, peaknorm=0, exnorm=0,
                )
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 2
                for i, values in enumerate(raw):
                    scans[f"{i}/raw_data"] = list(zip(axis, values))

            for command in ("-all", "-grids"):
                with self.subTest(command=command):
                    self.run_meta(path, command)
                    with h5py.File(path, "r+") as hdf:
                        scans = hdf["ms_dataset"]
                        for i in range(2):
                            np.testing.assert_array_equal(scans[f"{i}/processed_data"][:], list(zip(axis, raw[i])))
                            np.testing.assert_allclose(scans[f"{i}/mass_data"][:], list(zip(axis, mass[i])))
                        for kind, expected in (("mz", raw), ("mass", mass)):
                            np.testing.assert_array_equal(scans[f"{kind}_axis"][:], axis)
                            np.testing.assert_allclose(scans[f"{kind}_grid"][:].reshape(2, 4), expected)
                            np.testing.assert_allclose(scans[f"{kind}_sum"][:], expected[1])
                        np.testing.assert_allclose(hdf["peaks/peakdata"][:], [[101, 8, 0]])
                        np.testing.assert_allclose(hdf["peaks/extracts"][:], [[4], [8]])
                        hdf["config"].attrs["gridsflag"] = 0

            self.run_meta(path, "-peaks")
            with h5py.File(path, "r+") as hdf:
                for i, height in enumerate((4, 8)):
                    np.testing.assert_allclose(hdf[f"ms_dataset/{i}/peakdata"][:], [[101, height]])
                hdf["config"].attrs["peakthresh"] = 20

            self.run_meta(path, "-all")
            with h5py.File(path, "r") as hdf:
                self.assertEqual(hdf["peaks/peakdata"].shape, (0, 3))
                self.assertEqual(hdf["peaks/extracts"].shape, (2, 0))

    def test_hdf5_variable_peak_width_shapes_the_fitted_profile(self):
        import h5py
        import numpy as np

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "width.hdf5")
            with h5py.File(path, "w") as hdf:
                hdf.create_group("config").attrs.update(
                    startz=1, endz=1, adductmass=0, mzsig=1, variablepw=1,
                    zzsig=0, msig=1, molig=1, intthresh=-1, masslb=90, massub=110, massbins=1, numit=1, datanorm=0,
                )
                scans = hdf.create_group("ms_dataset")
                scans.attrs["num"] = 1
                scans["0/processed_data"] = list(zip(range(100, 105), [0, 0, 4, 0, 0]))
                scans["0/fwhm"] = [1, 1, 2.35482, 1, 1]
            self.run_meta(path, "-decon")
            with h5py.File(path, "r") as hdf:
                fit = hdf["ms_dataset/0/fit_data"][:]
                self.assertAlmostEqual(fit[2], 4)
                np.testing.assert_allclose(fit[:2], fit[:2:-1], rtol=2e-6)
                self.assertGreater(fit[1], 0)
                self.assertAlmostEqual(fit[0] / fit[1], math.exp(-1.5), places=6)

    def test_native_core_and_executable_match_zero_axis_and_hybrid_smoothing(self):
        import numpy as np
        from unidec.modules.unidecwrapper import Config, Decon, Input, unideclib

        system = UniDecConfig()
        system.initialize_system_paths()
        mz = (ctypes.c_float * 3)(100, 200, 400)
        intensity = (ctypes.c_float * 3)(4, 8, 16)
        charges = (ctypes.c_int * 2)(1, 2)
        unideclib.LoadConfig.argtypes = [Config, ctypes.c_char_p]
        unideclib.LoadConfig.restype = Config
        unideclib.FreeDecon.argtypes = [Decon]
        unideclib.FreeDecon.restype = None

        # The two charges at m/z 200 share masses with the flanking m/z bins.
        # Each has one missing charge neighbor and one exact match of intensity 4 or 16.
        geometric = 8 / (1 + 4 ** (1 / 3))
        gaussian_squared = math.exp(-1 / 0.34**2)
        arithmetic = 8 * (8 + 4 * gaussian_squared) / (16 + 20 * gaussian_squared)
        for zzsig, msig, middle in ((1, 0, geometric), (-0.34, 0.1, arithmetic)):
            with self.subTest(zzsig=zzsig, msig=msig), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                np.savetxt(root / "input.dat", np.column_stack((mz, intensity)))
                path = root / "conf.dat"
                path.write_text(
                    "input input.dat\noutput result\nstartz 1\nendz 2\nadductmass 0\nmzsig 0\n"
                    f"msig {msig}\nzzsig {zzsig}\npsig 0\nbeta 0\nmasslb 90\nmassub 810\nmassbins 1\n"
                    "linflag 2\nnumit 1\nrawflag 1\npoolflag 1\ndatanorm 0\npeakthresh .1\npeakwindow 1\n",
                    encoding="ascii",
                )
                result = subprocess.run(
                    [system.UniDecPath, str(path), "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=30,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                config = Config()
                unideclib.SetDefaultConfig(ctypes.byref(config))
                config = unideclib.LoadConfig(config, os.fsencode(path))
                config.lengthmz = len(mz)
                config.silent = 1
                decon = Decon()
                self.addCleanup(unideclib.FreeDecon, decon)
                inputs = Input(dataMZ=mz, dataInt=intensity, nztab=charges)
                self.assertEqual(unideclib.run_unidec_core(config, inputs, ctypes.byref(decon), 0), 0)
                expected = [0, 4, middle, 8 - middle, 16, 0]
                np.testing.assert_allclose(np.fromfile(root / "result_grid.bin", dtype=np.float32),
                                           expected, rtol=2e-6)
                np.testing.assert_allclose(decon.blur[:6], expected, rtol=2e-6)
                np.testing.assert_allclose(np.loadtxt(root / "result_mass.txt"),
                                           np.column_stack((decon.massaxis[:decon.mlen],
                                                            decon.massaxisval[:decon.mlen])), atol=1e-5)

    def test_non_speedy_peak_shape_rows_include_both_endpoints(self):
        from unidec.modules.unidecwrapper import Config, Decon, Input, unideclib

        mz = (ctypes.c_float * 6)(98, 100, 101, 102, 103, 105)
        intensity = (ctypes.c_float * 6)(0.1, 0.4, 1, 0.8, 0.3, 0.1)
        charges = (ctypes.c_int * 1)(2)
        config = Config()
        unideclib.SetDefaultConfig(ctypes.byref(config))
        config.lengthmz = len(mz)
        config.startz = config.endz = 2
        config.numz = 1
        config.numit = 1
        config.masslb, config.massub, config.massbins = 190, 220, 1
        config.linflag = 2
        config.mzsig = 2.35482  # Gaussian FWHM for sigma = 1 m/z.
        config.psthresh = 1
        config.psfun = 0
        config.silent = 1
        unideclib.PostImport(ctypes.byref(config))
        self.assertEqual(config.speedyflag, 0)

        decon = Decon()
        free_decon = unideclib.FreeDecon
        free_decon.argtypes = [Decon]
        free_decon.restype = None
        self.addCleanup(free_decon, decon)
        inputs = Input(dataMZ=mz, dataInt=intensity, nztab=charges)
        self.assertEqual(unideclib.run_unidec_core(config, inputs, ctypes.byref(decon), 0), 0)

        # Adjacent interior windows span m/z 100â€“102 and 101â€“103.
        # Each Gaussian row needs three slots, including its right endpoint.
        self.assertEqual(decon.maxlength, 3)
        flank = math.exp(-0.5)
        for row, start in ((2, 1), (3, 2)):
            with self.subTest(row=row):
                self.assertEqual((decon.starttab[row], decon.endtab[row]), (start, start + 2))
                offset = row * decon.maxlength
                for column, expected in enumerate((flank, 1, flank)):
                    self.assertAlmostEqual(decon.mzdist[offset + column], expected, delta=1e-6)

    def test_constant_resolution_modes_preserve_fwhm_in_mz(self):
        from types import SimpleNamespace

        import numpy as np
        from unidec import tools

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        fwhm = 6.0
        bin_size = 0.15
        raw = np.array([[150.0, 1.0], [1200.0, 1.0]])
        centers = np.array([200.0, 1000.0])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "conf.dat")
            for linflag in (1, 4, 6):
                mz = tools.linearize(raw, bin_size, linflag)[:, 0]
                apexes = np.searchsorted(mz, centers)
                sticks = np.zeros_like(mz, dtype=np.float32)
                sticks[apexes] = 1.0
                np.savetxt(Path(directory, "input.dat"), np.column_stack((mz, sticks)))
                sticks.tofile(Path(directory, "result_grid.bin"))
                path.write_text(
                    "input input.dat\noutput result\nstartz 2\nendz 2\nadductmass 0\n"
                    f"psfun 0\nmzsig {fwhm}\nlinflag {linflag}\n",
                    encoding="utf-8",
                )
                peaks = SimpleNamespace(plen=len(apexes), peaks=[
                    SimpleNamespace(mztab=np.array([[mz[index], 1.0, index]]))
                    for index in apexes
                ])
                fallback = tools.makeconvspecies(
                    np.column_stack((mz, np.ones_like(mz))), peaks,
                    SimpleNamespace(linflag=linflag, mzbins=bin_size, mzsig=fwhm, psfun=0),
                )
                # Write both peaks at once with only one charge state. The
                # native output has one row per peak regardless of charge count.
                np.savetxt(Path(directory, "result_peaks.dat"),
                           np.column_stack((2 * mz[apexes], np.ones(len(apexes)))))
                result = subprocess.run(
                    [str(executable), str(path), "-conv"], cwd=directory,
                    capture_output=True, text=True, timeout=30,
                    env=dict(os.environ, OMP_NUM_THREADS="2"),
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                native = np.fromfile(Path(directory, "result_conv.bin"), dtype=np.float32)
                self.assertEqual(native.size, len(apexes) * len(mz))
                native = native.reshape(len(apexes), len(mz))
                for center, apex, native_profile, python_profile in zip(centers, apexes, native, fallback):
                    for backend, profile in (("native", native_profile), ("Python", python_profile)):
                        with self.subTest(linflag=linflag, backend=backend, center=center):
                            self.assertEqual(np.argmax(profile), apex)
                            half_height = profile[apex] / 2
                            above = np.flatnonzero(profile >= half_height)
                            left, right = above[0], above[-1]
                            left_mz = np.interp(half_height, profile[left - 1:left + 1], mz[left - 1:left + 1])
                            right_mz = np.interp(half_height, profile[[right + 1, right]], mz[[right + 1, right]])
                            self.assertAlmostEqual(right_mz - left_mz, fwhm, delta=0.1)

    def test_variable_gaussian_widths_are_fwhm_in_mz(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        mz = np.arange(100.0, 201.0, 0.25)
        with tempfile.TemporaryDirectory() as directory:
            project = Path(directory, "spectrum")
            project.mkdir()
            path = project / "conf.dat"
            widths = np.where(mz < 150, 2.0, 8.0)
            # The broad peak at 150 must reach targets whose own widths are narrow.
            widths[(abs(mz - 150) <= 5) & (mz != 150)] = 0.25
            np.savetxt(project / "fwhm.dat", widths)
            for linflag in (2, 0):
                for variablepw, center, expected in ((1, 125, 2), (1, 150, 8), (1, 175, 8),
                                                     (2, 125, 2), (2, 150, 6), (2, 175, 6)):
                    with self.subTest(linflag=linflag, variablepw=variablepw, center=center):
                        sticks = (mz == center).astype(np.float32)
                        sticks.tofile(project / "result_grid.bin")
                        np.savetxt(project / "input.dat", np.column_stack((mz, sticks)))
                        np.savetxt(project / "result_peaks.dat", [[2 * center, 1.0]])
                        path.write_text(
                            "input input.dat\noutput result\nstartz 2\nendz 2\nadductmass 0\n"
                            "psfun 0\nmzsig 6\nfwhmfile fwhm.dat\npeakshapeinflate 3\n"
                            f"linflag {linflag}\nvariablepw {variablepw}\n",
                            encoding="utf-8",
                        )
                        result = subprocess.run(
                            [str(executable), str(path), "-conv"],
                            cwd=project if linflag == 2 else directory,
                            capture_output=True, text=True, timeout=30,
                            env=dict(os.environ, OMP_NUM_THREADS="2"),
                        )
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                        profile = np.fromfile(project / "result_conv.bin", dtype=np.float32)
                        self.assertEqual(profile.size, mz.size)
                        self.assertAlmostEqual(profile[mz == center].item(), 1)
                        for sign in (-1, 1):
                            half_mz = center + sign * expected / 2
                            self.assertAlmostEqual(profile[mz == half_mz].item(), 0.5, delta=1e-5)

    def test_peak_shape_reflects_both_ends_of_the_spectrum(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        mz = np.arange(100.0, 201.0)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            np.savetxt(root / "fwhm.dat", np.full(mz.size, 6.0))
            for variablepw in (0, 1):
                (root / "conf.dat").write_text(
                    "input input.dat\noutput result\nstartz 2\nendz 2\nadductmass 0\n"
                    f"psfun 0\nmzsig 6\nlinflag 2\nvariablepw {variablepw}\nfwhmfile fwhm.dat\n",
                    encoding="utf-8",
                )
                profiles = []
                for index in (2, mz.size - 3):
                    sticks = np.zeros(mz.size, dtype=np.float32)
                    sticks[index] = 1
                    sticks.tofile(root / "result_grid.bin")
                    np.savetxt(root / "input.dat", np.column_stack((mz, sticks)))
                    np.savetxt(root / "result_peaks.dat", [[2 * mz[index], 1.0]])
                    result = subprocess.run(
                        [str(executable), str(root / "conf.dat"), "-conv"], cwd=root,
                        capture_output=True, text=True, timeout=30,
                    )
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    profiles.append(np.fromfile(root / "result_conv.bin", dtype=np.float32))
                with self.subTest(variablepw=variablepw):
                    self.assertGreater(profiles[0].max(), 1)
                    np.testing.assert_allclose(profiles[1][::-1], profiles[0], rtol=1e-6)

    def test_results_do_not_depend_on_thread_count(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        # Use enough rows for several smoothing blocks.
        mz = np.arange(1000.0, 5000.0)
        signal = sum(np.exp(-0.5 * ((mz - 20000 / charge) / 4) ** 2) for charge in range(5, 16))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            np.savetxt(root / "input.dat", np.column_stack((mz, signal)))
            for linflag in (0, 2):
                outputs = []
                for threads in (1, 3, 8):
                    (root / "conf.dat").write_text(
                        "input input.dat\noutput result\nstartz 1\nendz 25\nadductmass 0\nmzsig 8\n"
                        "masslb 5000\nmassub 50000\nmassbins 10\npsig 2\nbeta 10\nnumit 10\nrawflag 0\n"
                        f"linflag {linflag}\n", encoding="utf-8",
                    )
                    result = subprocess.run(
                        [str(executable), str(root / "conf.dat")], cwd=root,
                        capture_output=True, text=True, timeout=30,
                        env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
                    )
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    outputs.append([(root / f"result_{name}.bin").read_bytes()
                                    for name in ("fitdat", "grid", "massgrid")])
                with self.subTest(linflag=linflag):
                    self.assertGreater(np.frombuffer(outputs[0][1], dtype=np.float32).max(), 0)
                    self.assertEqual(outputs[1], outputs[0])
                    self.assertEqual(outputs[2], outputs[0])

    def test_zero_iterations_write_blank_outputs_when_no_grid_points_survive(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        data = np.array([[198, 0], [199, 1], [200, 0], [201, 0.5], [202, 0]])
        # A single charge with the default charge smoothing has no neighbors
        # at either impulse. The fit and grids should still be writable.
        with tempfile.TemporaryDirectory(prefix="unidec-zero-iterations-") as directory:
            root = Path(directory)
            np.savetxt(root / "input.dat", data)
            path = root / "conf.dat"
            path.write_text(
                "input input.dat\noutput result\nnumit 0\nstartz 2\nendz 2\n"
                "adductmass 0\nlinflag 4\nmzsig 6\npoolflag 0\nrawflag 0\n"
                "masslb 390\nmassub 410\nmassbins 1\n",
                encoding="utf-8",
            )
            result = subprocess.run(
                [str(executable), str(path)], cwd=root, capture_output=True, text=True,
                timeout=30, env=dict(os.environ, OMP_NUM_THREADS="1"),
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for name, size in (("fitdat", len(data)), ("grid", len(data)), ("massgrid", 20)):
                with self.subTest(output=name):
                    values = np.fromfile(root / f"result_{name}.bin", dtype=np.float32)
                    np.testing.assert_array_equal(values, np.zeros(size))
            mass = np.loadtxt(root / "result_mass.txt")
            np.testing.assert_array_equal(mass[:, 0], np.arange(390, 410))
            np.testing.assert_array_equal(mass[:, 1], np.zeros(20))
            stats = dict(line.split(" = ") for line in (root / "result_error.txt").read_text().splitlines())
            self.assertEqual(int(stats["iterations"]), 0)
            self.assertAlmostEqual(float(stats["error"]), np.sum(data[:, 1] ** 2))

    def test_aggressive_baseline_fits_a_short_spectrum(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        intensities = np.array([1, 1, 1, 3, 1, 1, 1])
        with tempfile.TemporaryDirectory(prefix="unidec-aggressive-baseline-") as directory:
            root = Path(directory)
            np.savetxt(root / "input.dat", np.column_stack((np.arange(197, 204), intensities)))
            path = root / "conf.dat"
            path.write_text(
                "input input.dat\noutput result\nnumit 3\nstartz 2\nendz 3\n"
                "adductmass 0\nlinflag 4\nmzsig 1\npoolflag 0\nrawflag 0\n"
                "masslb 390\nmassub 615\nmassbins 1\naggressive 2\n",
                encoding="utf-8",
            )
            result = subprocess.run(
                [str(executable), str(path)], cwd=root, capture_output=True, text=True,
                timeout=30, env=dict(os.environ, OMP_NUM_THREADS="1"),
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            baseline = np.fromfile(root / "result_baseline.bin", dtype=np.float32)
            np.testing.assert_allclose(baseline, np.ones_like(intensities))
            fit = np.fromfile(root / "result_fitdat.bin", dtype=np.float32)
            self.assertTrue(np.isfinite(fit).all())
            stats = dict(line.split(" = ") for line in (root / "result_error.txt").read_text().splitlines())
            self.assertAlmostEqual(float(stats["error"]), np.sum((fit - intensities) ** 2), delta=1e-6)

    def test_native_cd_singleton_axes_and_blank_lines(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        width = 2.0
        sigma = width / 2.35482
        for mz_count, charge_count in ((3, 1), (1, 3), (1, 1)):
            with self.subTest(mz_count=mz_count, charge_count=charge_count), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                points = [
                    f"{400 + mz} {7 + charge} {int(mz == charge == 0)}"
                    for mz in range(mz_count)
                    for charge in range(charge_count)
                ]
                (root / "input.dat").write_text("\n" + "\n\n".join(points) + "\n\n", encoding="utf-8")
                path = root / "conf.dat"
                path.write_text(
                    "input input.dat\noutput result\ncdmsflag 1\nnumit 0\n"
                    "rawflag 1\ndatanorm 0\npsfun 0\npsfunz 0\n"
                    f"mzsig {width}\nzsig {width}\n",
                    encoding="utf-8",
                )
                result = subprocess.run(
                    [str(executable), str(path), "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=15,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                length = max(mz_count, charge_count)
                bins = np.arange(length)
                kernel = np.exp(-0.5 * (bins / sigma) ** 2)
                if length > 1:
                    kernel += np.exp(-0.5 * ((bins - length) / sigma) ** 2)
                fit = np.fromfile(root / "result_fitdat.bin", dtype=np.float32)
                np.testing.assert_allclose(fit, kernel / kernel.sum(), atol=1e-6)
                np.testing.assert_array_equal(
                    np.loadtxt(root / "result_decon.txt", ndmin=1, dtype=np.float32),
                    [1] + [0] * (length - 1),
                )

    def test_native_cd_one_iteration_matches_both_broadened_axes(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        observed = np.array([[1., 4., 0.], [6., 1., 5.], [2., 0., 3.]])
        for charge_width, axes in ((0, (0,)), (2.35482, (0, 1))):
            expected, expected_fit = _one_gaussian_deconvolution_step(observed, *axes)
            with self.subTest(charge_width=charge_width), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                np.savetxt(root / "input.dat", [
                    (400 + mz, 7 + charge, observed[mz, charge])
                    for mz, charge in np.ndindex(observed.shape)
                ], fmt="%g")
                (root / "conf.dat").write_text(
                    "input input.dat\noutput result\ncdmsflag 1\nnumit 1\nrawflag 1\n"
                    f"datanorm 0\npsfun 0\npsfunz 0\nmzsig 2.35482\nzsig {charge_width}\ncdzsig 0\nmsig 0\npsig 0\n",
                    encoding="utf-8",
                )
                result = subprocess.run(
                    [str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=15,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                actual = np.loadtxt(root / "result_decon.txt").reshape(observed.shape)
                fit = np.fromfile(root / "result_fitdat.bin", dtype=np.float32).reshape(observed.shape)
                np.testing.assert_allclose(actual, expected, atol=3e-6)
                np.testing.assert_allclose(fit, expected_fit, atol=3e-6)
                self.assertAlmostEqual(actual.sum(), observed.sum(), places=5)
                if charge_width == 0:
                    np.testing.assert_allclose(actual.sum(axis=0), observed.sum(axis=0), atol=3e-6)

    def test_native_cd_normalizes_fit_and_mz_only_profile_to_input_peak(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        observed = np.array([[1., 0., 0.], [8., 0., 0.], [2., 0., 0.]])
        expected_profile = _convolve_three_bin_gaussian(observed, axis=0)
        expected_fit = _convolve_three_bin_gaussian(expected_profile, axis=1)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            np.savetxt(root / "input.dat", [
                (400 + mz, 7 + charge, observed[mz, charge])
                for mz, charge in np.ndindex(observed.shape)
            ], fmt="%g")
            (root / "conf.dat").write_text(
                "input input.dat\noutput result\ncdmsflag 1\nnumit 0\nrawflag 0\n"
                "datanorm 1\npsfun 0\npsfunz 0\nmzsig 2.35482\nzsig 2.35482\n",
                encoding="utf-8",
            )
            result = subprocess.run(
                [str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                capture_output=True, text=True, timeout=15,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            fit = np.fromfile(root / "result_fitdat.bin", dtype=np.float32).reshape(observed.shape)
            profile = np.loadtxt(root / "result_decon.txt").reshape(observed.shape)
            np.testing.assert_allclose(fit, expected_fit * (observed.max() / expected_fit.max()), atol=3e-6)
            np.testing.assert_allclose(
                profile, expected_profile * (observed.max() / expected_profile.max()), atol=3e-6,
            )

    def test_native_text_and_binary_record_boundaries(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        cd_config = "input input.dat\noutput result\ncdmsflag 1\nnumit 0\n"
        for label, data, status in (
            ("whitespace", b"400 7 1\r\n \t\r\n400 8 2", 0),
            ("extra field", b"400 7 1\n400 8 2 3", 12),
            ("shifted fields", b"400 7\n1 400 8 2", 12),
        ):
            with self.subTest(label=label), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                (root / "conf.dat").write_text(cd_config)
                (root / "input.dat").write_bytes(data)
                result = subprocess.run([str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                                        capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, status, result.stdout + result.stderr)
                if status:
                    self.assertIn("3 numeric fields per row", result.stderr)
                    self.assertFalse(list(root.glob("result*")))

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "conf.dat").write_text("input input.bin\noutput result\nimflag 1\n")
            records = np.array([[400, 7, 1], [400, 8, 2]], dtype="<f4")
            (root / "input.bin").write_bytes(records.tobytes() + b"\0" * 4)
            result = subprocess.run([str(executable), "conf.dat"], cwd=root,
                                    capture_output=True, text=True, timeout=20)
            self.assertEqual(result.returncode, 12, result.stdout + result.stderr)
            self.assertIn("complete records", result.stderr)
            self.assertFalse(list(root.glob("result*")))

    def test_native_single_spectra_report_zero_signal_after_writing_outputs(self):
        import numpy as np
        from unidec.modules.run_binary import UNIDEC_EXIT_NO_SIGNAL

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        cases = (
            ("MS", b"400 0\n401 0\n", "", "mass"),
            ("CD", b"400 7 0\n400 8 0\n", "cdmsflag 1\n", "decon"),
            ("IM", np.array([[400, 7, 0], [400, 8, 0]], dtype="<f4").tobytes(),
             "imflag 1\ntwaveflag 0\ndriftlength 0.18202\n", "mass"),
        )
        for mode, data, flags, output in cases:
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                (root / "input.dat").write_bytes(data)
                (root / "conf.dat").write_text(
                    "input input.dat\noutput result\nnumit 2\nstartz 2\nendz 3\n"
                    "masslb 700\nmassub 1300\nmassbins 10\n" + flags
                )
                result = subprocess.run([str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                                        capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, UNIDEC_EXIT_NO_SIGNAL, result.stdout + result.stderr)
                self.assertIn("all zero", result.stderr)
                zero_fit = np.fromfile(root / "result_fitdat.bin", dtype="<f4")
                np.testing.assert_array_equal(zero_fit, np.zeros(2))
                spectrum = np.loadtxt(root / f"result_{output}.txt", ndmin=2)
                np.testing.assert_array_equal(spectrum[:, -1], np.zeros(len(spectrum)))
                if mode == "IM":
                    self.assertEqual((root / "result_error.txt").read_text().strip(), "error nan")
                    ccs = np.loadtxt(root / "result_ccs.txt", ndmin=2)
                    self.assertEqual(ccs.shape, (1, 2))
                    self.assertEqual(ccs[0, 1], 0)

    def test_native_reports_blocked_output_as_failure(self):
        import numpy as np

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        for mode, output in (("CD", "result_fitdat.bin"), ("conv", "result_conv.bin")):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                config_text = "input input.dat\noutput result\nstartz 2\nendz 3\nnumit 0\n"
                if mode == "CD":
                    config_text += "cdmsflag 1\n"
                    (root / "input.dat").write_text("400 7 0\n400 8 0\n401 7 0\n401 8 0\n")
                    args = ["-nthreads", "1"]
                else:
                    (root / "input.dat").write_text("400 1\n401 2\n402 1\n")
                    (root / "result_peaks.dat").write_text("800 1\n")
                    np.zeros(6, dtype="<f4").tofile(root / "result_grid.bin")
                    args = ["-conv"]
                (root / "conf.dat").write_text(config_text)
                (root / output).mkdir()
                result = subprocess.run([str(executable), "conf.dat", *args], cwd=root,
                                        capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn(output, result.stderr)
                self.assertTrue((root / output).is_dir())
                self.assertNotIn(f"File written to: {output}", result.stdout)

    def test_native_uccd_singleton_planes_conserve_reconvolved_signal(self):
        import numpy as np
        from unidec.modules.CDEng import read_uccd_binary, write_uccd_binary

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        axes = (np.arange(3), np.array([400]), np.array([7]))
        data = np.array([1, 4, 1], dtype=np.float32).reshape(3, 1, 1)
        for chromsig in (0, 2):
            with self.subTest(chromsig=chromsig), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                write_uccd_binary(root / "result_uccd_input.bin", *axes, data)
                path = root / "conf.dat"
                path.write_text(
                    "output result\ncdmsflag 2\nnumit 0\nrawflag 0\ndatanorm 0\n"
                    f"chromsig {chromsig}\nmzsig 2\nzsig 2\n",
                    encoding="utf-8",
                )
                result = subprocess.run(
                    [str(executable), str(path), "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=15,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                output, _ = read_uccd_binary(root / "result_uccd_decon.bin", expected_axes=axes)
                self.assertAlmostEqual(float(output.sum()), float(data.sum()), delta=1e-6)
                if chromsig == 0:
                    np.testing.assert_allclose(output, data, atol=1e-6)
                else:
                    self.assertLess(output[1, 0, 0], data[1, 0, 0])

    def test_native_uccd_one_iteration_matches_direct_convolution(self):
        import numpy as np
        from unidec.modules.CDEng import read_uccd_binary, write_uccd_binary

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        axes = (np.arange(3), np.array([400, 401]), np.array([7, 8]))
        observed = np.array([[[1., 0.], [0., 0.]], [[5., 0.], [0., 4.]], [[2., 0.], [0., 1.]]])
        for width, mode, expected in ((0, "batched 2-D", observed),):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                write_uccd_binary(root / "result_uccd_input.bin", *axes, observed)
                (root / "conf.dat").write_text(
                    "output result\ncdmsflag 2\nnumit 1\nrawflag 1\ndatanorm 0\n"
                    f"psfun 0\nmzsig 0\ncdzsig 0\nzsig 0\nmsig 0\npsig 0\nchromsig {width}\n",
                    encoding="utf-8",
                )
                result = subprocess.run(
                    [str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=15,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn(f"FFT mode: {mode}", result.stdout)
                actual, _ = read_uccd_binary(root / "result_uccd_decon.bin", expected_axes=axes)
                np.testing.assert_allclose(actual, expected, atol=2e-6)
                np.testing.assert_allclose(actual.sum(axis=0), observed.sum(axis=0), atol=2e-6)

    def test_native_uccd_normalizes_profile_without_spreading_charge(self):
        import numpy as np
        from unidec.modules.CDEng import read_uccd_binary, write_uccd_binary

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        axes = (np.arange(3), np.arange(400, 403), np.arange(7, 9))
        # The Python sparse reader and writer use time, charge, m/z order.
        observed = np.zeros((3, 2, 3))
        observed[0, 0, 0] = 8
        observed[2, 1, 2] = 3
        for width in (0, 2.35482):
            with self.subTest(chromsig=width), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                expected = _convolve_three_bin_gaussian(observed, axis=2)
                if width:
                    expected = _convolve_three_bin_gaussian(expected, axis=0)
                expected *= observed.max() / expected.max()
                write_uccd_binary(root / "result_uccd_input.bin", *axes, observed)
                (root / "conf.dat").write_text(
                    "output result\ncdmsflag 2\nnumit 0\nrawflag 0\ndatanorm 1\n"
                    f"psfun 0\nmzsig 2.35482\nzsig 2.35482\nchromsig {width}\n",
                    encoding="utf-8",
                )
                result = subprocess.run(
                    [str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=15,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                actual, _ = read_uccd_binary(root / "result_uccd_decon.bin", expected_axes=axes)
                np.testing.assert_allclose(actual, expected, atol=3e-6)

    def test_native_uccd_one_iteration_matches_all_three_broadened_axes(self):
        import numpy as np
        from unidec.modules.CDEng import read_uccd_binary, write_uccd_binary

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        axes = (np.arange(3), np.arange(400, 405) * 0.5, np.arange(7, 11))
        # Sparse observations on unequal axes, in Python's time, charge, m/z order.
        observed = np.zeros((3, 4, 5))
        observed[0, 0, 0] = 8
        observed[0, 2, 3] = 2
        observed[1, 1, 1] = 5
        observed[2, 3, 4] = 3
        sigmas = (0.85, 0.7, 0.55)

        def wrapped_gaussian(length, spacing, sigma):
            distances = np.arange(length) * spacing
            wrapped = distances - length * spacing
            return np.exp(-0.5 * (distances / sigma) ** 2) + np.exp(-0.5 * (wrapped / sigma) ** 2)

        def convolve(values, kernel, direction=1):
            return sum(kernel[offset] * np.roll(values, tuple(direction * i for i in offset), axis=(0, 1, 2))
                       for offset in np.ndindex(kernel.shape))

        time, charge, mz = (wrapped_gaussian(length, spacing, sigma) for length, spacing, sigma in
                            zip(observed.shape, (1, 1, 0.5), sigmas))
        kernel = time[:, None, None] * charge[None, :, None] * mz[None, None, :]
        kernel /= kernel.sum()
        ratio = observed / convolve(observed, kernel)
        estimate = observed * convolve(ratio, kernel, direction=-1)
        profile_kernel = time[:, None, None] * mz[None, None, :]
        profile = convolve(estimate, profile_kernel / profile_kernel.sum())
        self.assertFalse(np.allclose(estimate, observed))

        for rawflag, expected in ((1, estimate), (0, profile)):
            with self.subTest(rawflag=rawflag), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                write_uccd_binary(root / "result_uccd_input.bin", *axes, observed)
                (root / "conf.dat").write_text(
                    f"output result\ncdmsflag 2\nnumit 1\nrawflag {rawflag}\ndatanorm 0\n"
                    f"psfun 0\npsfunz 0\ncdzsig 0\nmsig 0\npsig 0\nbeta 0\n"
                    f"chromsig {sigmas[0] * 2.35482}\nzsig {sigmas[1] * 2.35482}\nmzsig {sigmas[2] * 2.35482}\n",
                    encoding="utf-8",
                )
                result = subprocess.run(
                    [str(executable), "conf.dat", "-nthreads", "1"], cwd=root,
                    capture_output=True, text=True, timeout=15,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("FFT mode: coupled 3-D", result.stdout)
                actual, _ = read_uccd_binary(root / "result_uccd_decon.bin", expected_axes=axes)
                np.testing.assert_allclose(actual, expected, rtol=3e-6, atol=3e-6)
                self.assertAlmostEqual(float(actual.sum()), float(observed.sum()), delta=1e-5)

    def test_native_uccd_rejects_cube_size_that_wraps_uint64(self):
        import struct

        config = UniDecConfig()
        config.initialize_system_paths()
        executable = Path(os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "result_uccd_input.bin").write_bytes(
                struct.pack("<8sIIIQ", b"UCCDBIN1", 2 ** 20, 2 ** 22, 2 ** 22, 0)
            )
            path = root / "conf.dat"
            path.write_text("output result\ncdmsflag 2\n", encoding="utf-8")
            result = subprocess.run(
                [str(executable), str(path)], cwd=root,
                capture_output=True, text=True, timeout=15,
            )
            self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
            self.assertIn("UCCD cube is too large", result.stderr)
            self.assertFalse((root / "result_uccd_decon.bin").exists())

    def test_in_process_wrapper_rejects_invalid_fwhm_arrays(self):
        import numpy as np
        from types import SimpleNamespace
        from unidec.modules.unidecwrapper import Config, py_to_c_input

        config = Config()
        config.variablepw = 1
        python_config = SimpleNamespace(masslist=[])
        data = SimpleNamespace(data2=np.array([[100.0, 1.0], [101.0, 0.5]]), fwhmlist=[0.2])

        with self.assertRaisesRegex(ValueError, "one finite, positive FWHM value"):
            py_to_c_input(data, config, python_config)

        data.fwhmlist = [0.2, 0.3]
        restored = py_to_c_input(data, config, python_config)
        self.assertAlmostEqual(restored.fwhmlist[1], 0.3)


if __name__ == "__main__":
    unittest.main()
