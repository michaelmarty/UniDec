"""Native HDF5 regression against the original charge-cube FFT formulation.

Set UNIDEC_TEST_EXECUTABLE to test an isolated native build. Otherwise use the
packaged executable, as in test_native_build. All inputs/outputs are temporary.
"""

import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import h5py
import numpy as np

from tests._test_support import require_native


def write_input(path, scans=5, charges=4, wide_mz=False, mz_points=None,
                nonlinear_mz=False, edge_only=False, **settings):
    config = dict(
        metamode=-1, startz=2, endz=charges + 1, numit=-4,
        chromsig=2.5, unichromzeropad=0, mzsig=1.2, psfun=0, rawflag=1, datanorm=0,
        zzsig=0., msig=0., psig=0., beta=0.,
        masslb=-2008., massub=-4040., massbins=1., adductmass=0.,
        nativezlb=-100., nativezub=100., intthresh=0., molig=1.,
        UClineardecon=1, UCtype=0, poolflag=0, psthresh=6.,
        minmz=0., maxmz=2000., mzbins=0., subbuff=0., reductionpercent=0.,
    )
    if charges == 1:
        config["masslb"] = -100.
    config.update(settings)
    mz = (np.linspace(500., 2000., mz_points or 64, dtype=np.float32) if wide_mz else
          np.arange(1000., 1012., dtype=np.float32))
    with h5py.File(path, "w") as hdf:
        attrs = hdf.create_group("config").attrs
        for name, value in config.items():
            attrs[name] = np.int32(value) if isinstance(value, int) else np.float32(value)
        dataset = hdf.create_group("ms_dataset")
        dataset.attrs["num"] = np.int32(scans)
        for scan in range(scans):
            scan_mz = mz
            if nonlinear_mz:
                fraction = np.linspace(0., 1., len(mz) + scan, dtype=np.float32)
                scan_mz = (mz[0] + (mz[-1] - mz[0]) *
                           fraction ** (1.02 + .01 * scan) + .02 * scan)
            if wide_mz:
                signal = .1 + np.exp(-((scan_mz - 900. - 10 * scan) / 100.) ** 2)
                signal += .3 * np.exp(-((scan_mz - 1600.) / 80.) ** 2)
            else:
                signal = .1 + np.exp(-((scan_mz - 1002. - scan) / 1.5) ** 2)
                signal += .3 * np.exp(-((scan_mz - 1009.) / 1.2) ** 2)
            if edge_only and scan > 0:
                signal = np.full_like(scan_mz, 1e-8)
            group = dataset.create_group(str(scan))
            retention_time = np.float32([0., .4, 1.5, 3., 5.][scan] if scan < 5 else scan)
            group.attrs["timemid"] = retention_time
            group.attrs["retention_time"] = retention_time
            group.create_dataset(
                "raw_data", data=np.column_stack((scan_mz, signal)).astype(np.float32))
    return config


def peak(center, axis, width, shape):
    if width == 0:
        return (axis == center).astype(float)
    gaussian = np.exp(-(center - axis) ** 2 / (2 * width ** 2))
    lorentzian = (width / 2) ** 2 / ((center - axis) ** 2 + (width / 2) ** 2)
    if shape == 0:
        return gaussian
    if shape == 1:
        return lorentzian
    return np.where(axis < center,
                    np.exp(-(center - axis) ** 2 / (2 * width ** 2 * .180337)),
                    lorentzian)


def scan_source_indexes(scan_count, padding, zero_padding):
    indexes = np.arange(scan_count + 2 * padding) - padding
    if zero_padding:
        return np.where((indexes >= 0) & (indexes < scan_count), indexes, -1)
    if scan_count == 1:
        return np.zeros_like(indexes)
    indexes %= 2 * scan_count
    return np.where(indexes < scan_count, indexes, 2 * scan_count - indexes - 1)


def cube_reference(initial, mz, config):
    """Keep the old full 3-D forward/sum/broadcast/adjoint operator as oracle."""
    charges = np.arange(config["startz"], config["endz"] + 1)
    mass = ((mz.astype(np.float32)[:, None] - np.float32(config["adductmass"]))
            * charges.astype(np.float32))
    allowed = (mass > abs(config["masslb"])) & (mass < abs(config["massub"]))
    allowed &= initial.sum(axis=0)[:, None] > 0
    # A zero-iteration native run supplies the preprocessed initialization,
    # avoiding a second implementation of the shared cubic HDF5 merger.
    count = allowed.sum(axis=1)
    per_charge = np.divide(initial, count, out=np.zeros_like(initial), where=count > 0)
    cube = per_charge[:, :, None] * allowed
    observed = per_charge * (len(charges) + 2)
    mzsig = config["mzsig"] / (2.35482 if config["psfun"] == 0 else 1)
    chromsig = config["chromsig"] / 2.35482
    padding = int(np.ceil(3 * chromsig))
    padded_scans = len(initial) + 2 * padding
    t = np.arange(padded_scans, dtype=float)
    window = config["psthresh"] * abs(mzsig)
    if window <= 0:
        window = 6 * abs(mzsig)
    mz_end = 2 * mz[-1] - mz[-2]
    km = np.where(mz - mz[0] <= window, peak(mz[0], mz, mzsig, config["psfun"]), 0)
    km += np.where(mz_end - mz < window, peak(mz_end, mz, mzsig, config["psfun"]), 0)
    kt = peak(0, t, chromsig, config["psfun"]) + peak(len(t), t, chromsig, config["psfun"])
    kernel = np.zeros((padded_scans, len(mz), len(charges)))
    kernel[:, :, 0] = kt[:, None] * km
    spectrum = np.fft.fftn(kernel)
    sources = scan_source_indexes(len(initial), padding, config["unichromzeropad"])

    def forward(values):
        extended = np.zeros_like(kernel)
        valid = sources >= 0
        extended[valid] = values[sources[valid]]
        result = np.fft.ifftn(np.fft.fftn(extended) * spectrum).real
        return result[p:c]

    def adjoint(values):
        extended = np.zeros_like(kernel)
        extended[p:c] = values
        padded = np.fft.ifftn(np.fft.fftn(extended) * spectrum.conj()).real
        result = np.zeros_like(values)
        for scan, source in enumerate(sources):
            if source >= 0:
                result[source] += padded[scan]
        return result

    p, c = padding, padding + len(initial)
    sensitivity = adjoint(np.ones_like(cube))
    for iteration in range(abs(config["numit"])):
        if config["psig"] >= 1 and iteration > 0:
            width = int(config["psig"])
            previous = cube.copy()
            for mz_index in range(len(mz)):
                average = previous[:, max(0, mz_index - width):
                                   mz_index + width + 1].sum(axis=1) / (1 + 2 * width)
                cube[:, mz_index] = np.where(allowed[mz_index], average,
                                             previous[:, mz_index])
        if config["zzsig"] == 1:
            # The narrow fixture puts adjacent charges of every mass outside the m/z axis.
            # Only the center weight contributes, with two zerolog terms.
            center_weight = 1 / (1 + 2 * np.exp(-.5))
            with np.errstate(divide="ignore"):
                center_log = np.where(cube > 0, np.log(cube * center_weight), -12.)
            cube = np.exp((center_log - 24.) / 3.) * allowed
        predicted_cube = forward(cube)
        predicted = predicted_cube.sum(axis=2)
        ratio = np.divide(observed, predicted, out=np.zeros_like(observed), where=predicted > 0)
        broadcast = np.broadcast_to(ratio[:, :, None], cube.shape)
        cube *= adjoint(broadcast) * kernel.sum() / sensitivity
        cube = np.maximum(cube, 0) * allowed
    fit_scale = 1.
    if config.get("rescale_newblur") and config["datanorm"] != 1 and config["rawflag"] in (0, 2):
        fit_max = forward(cube).sum(axis=2).max() / kernel.sum()
        if fit_max > 0:
            fit_scale = observed.max() / fit_max
    if config.get("orbimode") == 1:
        cube /= charges
    if config["rawflag"] in (0, 2):
        cube = forward(cube) / kernel.sum()
        cube = np.maximum(cube, 0) * allowed
    if config["datanorm"] == 1 and cube.max() > 0:
        cube *= observed.max() / cube.max()
    cube *= fit_scale
    return cube, mass


class TestUniChromNative(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        executable = os.environ.get("UNIDEC_TEST_EXECUTABLE")
        if not executable:
            from unidec.modules.unidecstructure import UniDecConfig
            config = UniDecConfig()
            config.initialize_system_paths()
            executable = config.UniDecPath
        cls.executable = str(Path(executable).resolve())
        require_native(Path(cls.executable).is_file(),
                       "Build the native executable or set UNIDEC_TEST_EXECUTABLE")

    def run_native(self, path, *args):
        result = subprocess.run([self.executable, str(path), *(args or ("-nthreads", "2"))],
                                capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result.stdout

    @staticmethod
    def write_score_input(path, **settings):
        config = write_input(path, scans=4, charges=3, chromsig=0., masslb=-380.,
                             massub=-1700., mzsig=2., msig=-1., molig=4.,
                             poolflag=1, peakwindow=15., numit=-5, **settings)
        mz = np.arange(200., 401., dtype=np.float32)
        with h5py.File(path, "a") as hdf:
            for i in range(4):
                scan = hdf[f"ms_dataset/{i}"]
                signal = .15 + np.exp(-((mz - 300 - i) / 4) ** 2) + .4 * np.exp(-((mz - 335) / 7) ** 2)
                scan["processed_data"] = np.column_stack((mz, signal))
        return config

    def test_scan_scores_round_trip_with_saved_fit(self):
        for rawflag in (0, 1):
            with self.subTest(rawflag=rawflag), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "scan-scores.hdf5")
                config = self.write_score_input(path, rawflag=rawflag, meta_fast=0)
                self.run_native(path, "-decon", "-nthreads", "2")
                config_path = Path(directory, "conf.dat")
                config_path.write_text("input input.dat\noutput fresh\n" + "".join(
                    f"{name} {value}\n" for name, value in config.items()
                    if name in {"startz", "endz", "numit", "mzsig", "psfun", "rawflag",
                                "zzsig", "msig", "psig", "beta", "masslb", "massub",
                                "massbins", "adductmass", "nativezlb", "nativezub",
                                "intthresh", "molig", "poolflag", "psthresh", "peakwindow"}),
                    encoding="utf-8")
                fresh_scores = []
                with h5py.File(path, "r") as hdf:
                    scans = [hdf[f"ms_dataset/{i}"] for i in range(4)]
                    for scan in scans:
                        fit = scan["fit_data"][:]
                        self.assertEqual(fit.shape, (len(scan["processed_data"]),))
                        self.assertEqual(fit.dtype.kind, "f")
                        self.assertTrue(np.isfinite(fit).all())
                        np.savetxt(Path(directory, "input.dat"), scan["processed_data"][:])
                        output = self.run_native(config_path)
                        prefix = "Average Peaks Score (UniScore):"
                        fresh_scores.append(float(output.split(prefix)[1].splitlines()[0]))
                        fresh_fit = np.fromfile(Path(directory, "fresh_fitdat.bin"), dtype=np.float32)
                        np.testing.assert_allclose(fit, fresh_fit, rtol=1e-6, atol=1e-6)
                    self.assertGreater(max(fresh_scores), 0.)

                self.run_native(path, "-scanpeaks", "-nthreads", "2")
                with h5py.File(path, "r") as hdf:
                    np.testing.assert_allclose(
                        [hdf[f"ms_dataset/{i}"].attrs["uniscore"].item() for i in range(4)],
                        fresh_scores, atol=1e-6, rtol=0)
                with h5py.File(path, "a") as hdf:
                    for i in range(4):
                        del hdf[f"ms_dataset/{i}/fit_data"]
                self.run_native(path, "-scanpeaks", "-nthreads", "2")
                with h5py.File(path, "a") as hdf:
                    scans = [hdf[f"ms_dataset/{i}"] for i in range(4)]
                    fallback_scores = [scan.attrs["uniscore"].item() for scan in scans]
                    self.assertTrue(np.isfinite(fallback_scores).all())
                    self.assertGreater(max(np.abs(np.subtract(fallback_scores, fresh_scores))), 1e-5)
                    scans[0].create_dataset("fit_data", data=np.zeros(len(scans[0]["processed_data"]) + 1))
                    scans[1].create_dataset("fit_data", data=np.zeros((len(scans[1]["processed_data"]), 1)))
                    scans[2].create_dataset("fit_data", data=[b"invalid"] * len(scans[2]["processed_data"]))
                self.run_native(path, "-scanpeaks", "-nthreads", "2")
                with h5py.File(path, "r") as hdf:
                    np.testing.assert_array_equal(
                        [hdf[f"ms_dataset/{i}"].attrs["uniscore"].item() for i in range(4)],
                        fallback_scores)

    def test_fast_meta_runs_also_save_fitted_spectra(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "fast-fit.hdf5")
            self.write_score_input(path, meta_fast=1)
            fits = []
            for threads in ("1", "4"):
                self.run_native(path, "-decon", "-nthreads", threads)
                with h5py.File(path, "r") as hdf:
                    scans = [hdf[f"ms_dataset/{i}"] for i in range(4)]
                    for scan in scans:
                        self.assertNotIn("mz_grid", scan)
                        self.assertEqual(scan["fit_data"].shape, (len(scan["processed_data"]),))
                    fits.append([scan["fit_data"][:] for scan in scans])
            self.assertTrue(any(np.any(fit > 0) for fit in fits[0]))
            for serial, parallel in zip(*fits):
                np.testing.assert_allclose(parallel, serial, rtol=1e-6, atol=1e-6)

    def test_orbimode_scales_coupled_outputs_for_both_solvers(self):
        for linear in (0, 1):
            for rawflag in (0, 1):
                with self.subTest(linear=linear, rawflag=rawflag), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory, "orbi.hdf5")
                    grids = []
                    for orbimode in (0, 1):
                        write_input(path, charges=1, UClineardecon=linear,
                                    nonlinear_mz=not linear, rawflag=rawflag, orbimode=orbimode,
                                    masslb=-1990., massub=-2040.)
                        self.run_native(path)
                        with h5py.File(path, "r") as hdf:
                            data = hdf["ms_dataset"]
                            grids.append({name: data[name][:] for name in
                                          ("mz_axis", "mass_axis", "mz_grid", "mass_grid")})
                    for name in ("mz_axis", "mass_axis"):
                        np.testing.assert_array_equal(grids[0][name], grids[1][name])
                    for name in ("mz_grid", "mass_grid"):
                        self.assertGreater(grids[0][name].max(), 0.)
                        np.testing.assert_allclose(grids[1][name], grids[0][name] / 2,
                                                   rtol=1e-5, atol=1e-6)

    def test_fit_rescaling_preserves_relative_window_intensities(self):
        for linear in (0, 1):
            for rawflag, datanorm in ((0, 0), (1, 0), (0, 1)):
                with self.subTest(linear=linear, rawflag=rawflag, datanorm=datanorm):
                    with tempfile.TemporaryDirectory() as directory:
                        path = Path(directory, "rescale.hdf5")
                        outputs = []
                        for rescale in (0, 1):
                            write_input(path, charges=1, UClineardecon=linear, numit=0,
                                        masslb=-1990., massub=-2040., orbimode=1,
                                        rawflag=rawflag, datanorm=datanorm,
                                        rescale_newblur=rescale)
                            with h5py.File(path, "a") as hdf:
                                for i, amplitude in enumerate((.25, .5, 1., 1.25, 1.75)):
                                    raw = hdf[f"ms_dataset/{i}/raw_data"]
                                    raw[:, 1] = raw[:, 1] * amplitude
                            self.run_native(path)
                            with h5py.File(path, "r") as hdf:
                                data = hdf["ms_dataset"]
                                observed_max = max(data[f"{i}/processed_data"][:, 1].max() for i in range(5))
                                outputs.append({name: data[name][:] for name in
                                                ("mz_grid", "mass_grid", "mz_sum", "mass_sum")})
                        before, after = outputs
                        scale = 1.
                        if rawflag == 0 and datanorm == 0:
                            # The fitted m/z response precedes orbimode's division by charge 2.
                            scale = observed_max / (2 * before["mz_grid"].max())
                            self.assertGreater(abs(scale - 1), .1)
                        for name in before:
                            self.assertGreater(before[name].max(), 0.)
                            np.testing.assert_allclose(after[name], before[name] * scale,
                                                       rtol=1e-5, atol=1e-6)

    def test_doubledec_reconstructs_windows_and_preserves_their_integrals(self):
        from unidec.modules.DoubleDec import DoubleDec, make_kernel

        for linear in (0, 1):
            with self.subTest(linear=linear), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "doubledec.hdf5")
                write_input(path, scans=3, charges=1, UClineardecon=linear,
                            nonlinear_mz=not linear, masslb=-1990., massub=-2040., rawflag=0)
                with h5py.File(path, "a") as hdf:
                    dataset = hdf["ms_dataset"]
                    dataset["1/raw_data"][:, 1] = 0
                    dataset["2/raw_data"][:, 1] *= .4
                self.run_native(path)
                with h5py.File(path, "a") as hdf:
                    data = hdf["ms_dataset"]
                    axis = data["mass_axis"][:]
                    before = data["mass_grid"][:].reshape(3, -1)
                    mz_before = data["mz_grid"][:]
                    weights = np.exp(-.5 * ((np.arange(len(axis)) - 6) / 1.3) ** 2)
                    hdf["config"].attrs["doubledec"] = True
                    # Store only the non-padded kernel and let DoubleDec center it.
                    hdf["config/doubledec_kernel"] = np.column_stack((axis[:17], weights[:17]))
                    weights[17:] = 0

                self.run_native(path)
                with h5py.File(path, "r") as hdf:
                    data = hdf["ms_dataset"]
                    after = data["mass_grid"][:].reshape(before.shape)
                    np.testing.assert_array_equal(data["mass_axis"][:], axis)
                    np.testing.assert_array_equal(data["mz_grid"][:], mz_before)
                    np.testing.assert_array_equal(after[1], 0)
                    integral = np.trapezoid(before, x=axis, axis=1)
                    self.assertGreater(integral[0], integral[2])
                    np.testing.assert_allclose(np.trapezoid(after, x=axis, axis=1),
                                               integral, rtol=1e-6, atol=1e-6)
                    for i in (0, 2):
                        reconstructed = DoubleDec().dd_core(before[i] / before[i].max(),
                                                            make_kernel(weights))
                        reconstructed *= integral[i] / np.trapezoid(reconstructed, x=axis)
                        np.testing.assert_allclose(after[i], reconstructed, rtol=5e-3, atol=5e-4)
                        self.assertGreater(np.max(np.abs(after[i] - before[i])), .01)
                    for i in range(3):
                        np.testing.assert_array_equal(data[f"{i}/mass_data"][:, 1], after[i])
                    aggregate = after.sum(axis=0)
                    aggregate *= after.max() / aggregate.max()
                    np.testing.assert_allclose(data["mass_sum"][:], aggregate, rtol=1e-6, atol=1e-6)

    def test_doubledec_resamples_the_embedded_kernel_to_the_mass_spacing(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "resampled-kernel.hdf5")
            write_input(path, scans=2, charges=1, masslb=-1990., massub=-2040., rawflag=0)
            self.run_native(path)
            with h5py.File(path, "r") as hdf:
                axis = hdf["ms_dataset/mass_axis"][:]
                before = hdf["ms_dataset/mass_grid"][:].reshape(2, -1)
            for spacing in (.5, 2.):
                with self.subTest(spacing=spacing):
                    offsets = np.arange(-8., 8. + spacing, spacing)
                    with h5py.File(path, "a") as hdf:
                        config = hdf["config"]
                        config.attrs["doubledec"] = True
                        if "doubledec_kernel" in config:
                            del config["doubledec_kernel"]
                        config["doubledec_kernel"] = np.column_stack(
                            (100. + offsets, np.exp(-.5 * (offsets / 1.5) ** 2)))
                    self.run_native(path)
                    with h5py.File(path, "r") as hdf:
                        np.testing.assert_array_equal(hdf["ms_dataset/mass_axis"][:], axis)
                        after = hdf["ms_dataset/mass_grid"][:].reshape(2, -1)
                    np.testing.assert_allclose(np.trapezoid(after, x=axis, axis=1),
                                               np.trapezoid(before, x=axis, axis=1), rtol=1e-6)
                    self.assertGreater(np.max(np.abs(after - before)), .01)

    def test_doubledec_with_a_one_point_kernel_returns_the_mass_grid(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "one-point-kernel.hdf5")
            write_input(path, scans=2, charges=1, masslb=-1990., massub=-2040., rawflag=0)
            self.run_native(path)
            with h5py.File(path, "r") as hdf:
                before = hdf["ms_dataset/mass_grid"][:].reshape(2, -1)
            # The longer kernel exercises the zero-padded transform.
            for half_width in (1, before.shape[1]):
                with self.subTest(half_width=half_width):
                    offsets = np.arange(-half_width, half_width + 1.)
                    with h5py.File(path, "a") as hdf:
                        config = hdf["config"]
                        config.attrs["doubledec"] = True
                        if "doubledec_kernel" in config:
                            del config["doubledec_kernel"]
                        config["doubledec_kernel"] = np.column_stack((1000. + offsets, offsets == 0))
                    self.run_native(path)
                    with h5py.File(path, "r") as hdf:
                        after = hdf["ms_dataset/mass_grid"][:].reshape(before.shape)
                    np.testing.assert_allclose(after, before, rtol=1e-4, atol=1e-5 * before.max())

    def test_doubledec_requires_a_valid_embedded_kernel(self):
        for linear in (0, 1):
            for kernel in (None, [[0., 0.], [1., 0.]], [[0., 1.], [0., .5]], [[0.], [1.]]):
                with self.subTest(linear=linear, kernel=kernel), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory, "bad-kernel.hdf5")
                    write_input(path, UClineardecon=linear, doubledec=1)
                    if kernel is not None:
                        with h5py.File(path, "a") as hdf:
                            hdf["config/doubledec_kernel"] = np.asarray(kernel)
                    result = subprocess.run([self.executable, str(path), "-nthreads", "2"],
                                            capture_output=True, text=True, timeout=60)
                    self.assertEqual(result.returncode, 12, result.stdout + result.stderr)
                    self.assertIn("/config/doubledec_kernel", result.stderr)
                    with h5py.File(path, "r") as hdf:
                        self.assertEqual(hdf["config"].attrs["gridsflag"].item(), 0)
                        self.assertNotIn("mass_grid", hdf["ms_dataset"])

    def test_only_canonical_width_enables_coupled_deconvolution(self):
        for markers, chromsig, imflag, coupled in (
            (True, None, 0, False),
            (False, 2.5, 0, True),
            (True, 0.0, 0, False),
            (True, 2.5, 1, False),
        ):
            with (self.subTest(markers=markers, chromsig=chromsig, imflag=imflag),
                  tempfile.TemporaryDirectory() as directory):
                path = Path(directory, "legacy.hdf5")
                write_input(path, dtsig=2.5, imflag=imflag)
                with h5py.File(path, "a") as hdf:
                    if not coupled:
                        hdf["config"].attrs["zzsig"] = 1.
                    if chromsig is None:
                        del hdf["config"].attrs["chromsig"]
                    else:
                        hdf["config"].attrs["chromsig"] = chromsig
                    scan = hdf["ms_dataset/0"].attrs
                    scan.update(scanstart=0, timestart=0.)
                    if markers:
                        scan["scanmid"] = 0.
                output = self.run_native(path)
                self.assertIn("UniChrom Run" if coupled else "MetaUniDec Run", output)
                if coupled:
                    with h5py.File(path, "r") as hdf:
                        stored_width = hdf["ms_dataset/0"].attrs["chromsig"].item()
                        self.assertAlmostEqual(stored_width, 2.5 / 2.35482, places=6)

    def test_grid_refresh_preserves_coupled_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "refresh.hdf5")
            write_input(path)
            # Missing grids are generated by the coupled solver once.
            self.assertIn("iterating", self.run_native(path, "-grids"))
            with h5py.File(path, "r") as hdf:
                before = {name: hdf["ms_dataset/" + name][:]
                          for name in ("mz_grid", "mass_grid", "mz_axis", "mass_axis")}
            output = self.run_native(path, "-grids")
            self.assertNotIn("iterating", output)
            self.assertIn("Grids Already Made", output)
            with h5py.File(path, "r") as hdf:
                self.assertIn("peaks/peakdata", hdf)
                for name, values in before.items():
                    np.testing.assert_array_equal(hdf["ms_dataset/" + name][:], values)

    def test_coupled_grid_refresh_rejects_unavailable_charge_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "charges.hdf5")
            for mode in (6, 7):
                for command in ("-grids", "-all"):
                    write_input(path, exchoice=mode)
                    result = subprocess.run([self.executable, str(path), command],
                                            capture_output=True, text=True, timeout=60)
                    self.assertEqual(result.returncode, 12)
                    self.assertIn("charge-resolved outputs", result.stderr)
                    self.assertNotIn("iterating", result.stdout)

    def test_positive_width_command_contracts(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "commands.hdf5")
            write_input(path, scans=1, charges=1)
            output = self.run_native(path, "-proc")
            self.assertNotIn("iterating", output)
            with h5py.File(path, "r") as hdf:
                self.assertIn("ms_dataset/0/processed_data", hdf)
                self.assertNotIn("ms_dataset/mz_grid", hdf)

            write_input(path, scans=1, charges=1)
            output = self.run_native(path, "-all")
            self.assertEqual(output.count("iterating"), 1)
            with h5py.File(path, "r") as hdf:
                self.assertIn("ms_dataset/mz_grid", hdf)
                self.assertIn("ms_dataset/mass_grid", hdf)
                self.assertIn("peaks/peakdata", hdf)
                self.assertEqual(hdf["peaks/peakdata"][0, 0], 2004)

            for command in ("-extract", "-peaks"):
                self.assertNotIn("iterating", self.run_native(path, command))

            write_input(path, scans=1, charges=1)
            output = self.run_native(path, "-newgrids")
            self.assertEqual(output.count("iterating"), 1)
            with h5py.File(path, "r") as hdf:
                self.assertIn("peaks/peakdata", hdf)
                self.assertEqual(hdf["peaks/peakdata"][0, 0], 2004)

            for command in ("-ultraextract", "-charges", "-scanpeaks"):
                result = subprocess.run([self.executable, str(path), command],
                                        capture_output=True, text=True, timeout=60)
                self.assertEqual(result.returncode, 12)
                self.assertIn("charge-resolved per-scan outputs", result.stderr)
                self.assertNotIn("iterating", result.stdout)

    def test_linear_grid_preserves_fwhm_at_different_mz_spacings(self):
        fwhm = 4.0
        center = 1000.0
        with tempfile.TemporaryDirectory() as directory:
            # The last case has a rounded spacing that can lose the endpoint.
            for half_span, points in ((16, 129), (16, 33), (16.0625, 127)):
                with self.subTest(half_span=half_span, points=points):
                    path = Path(directory, "impulse.hdf5")
                    write_input(path, scans=1, charges=1, mzsig=fwhm, numit=0, rawflag=0)
                    mz = np.linspace(center - half_span, center + half_span, points, dtype=np.float32)
                    # A flat pedestal keeps preprocessing and the output mask
                    # from dropping bins around the impulse.
                    intensity = np.full_like(mz, 0.01)
                    intensity[mz == center] += 1
                    with h5py.File(path, "a") as hdf:
                        del hdf["ms_dataset/0/raw_data"]
                        hdf["ms_dataset/0/raw_data"] = np.column_stack((mz, intensity))

                    self.run_native(path)
                    with h5py.File(path, "r") as hdf:
                        axis = hdf["ms_dataset/mz_axis"][:]
                        profile = hdf["ms_dataset/mz_grid"][:]

                    np.testing.assert_allclose(axis, mz, rtol=0, atol=np.spacing(mz[-1]))
                    self.assertEqual(axis[profile.argmax()], center)
                    profile -= profile[0]
                    half_height = profile.max() / 2
                    above_half = np.flatnonzero(profile >= half_height)
                    first, last = above_half[0], above_half[-1]
                    left = np.interp(half_height, profile[first - 1:first + 1], axis[first - 1:first + 1])
                    right = np.interp(half_height, profile[[last + 1, last]], axis[[last + 1, last]])
                    self.assertAlmostEqual(right - left, fwhm, delta=0.005)

    def test_legacy_peak_shape_inflation_is_ignored(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "legacy.hdf5")
            for mode in (0, 1):
                with self.subTest(mode=mode):
                    settings = dict(UClineardecon=mode, nonlinear_mz=mode == 0,
                                    mzsig=1.2, rawflag=0)
                    write_input(path, **settings)
                    self.run_native(path)
                    with h5py.File(path, "r") as hdf:
                        base = hdf["ms_dataset/mz_grid"][:]

                    write_input(path, peakshapeinflate=2., **settings)
                    self.run_native(path)
                    with h5py.File(path, "r") as hdf:
                        np.testing.assert_allclose(hdf["ms_dataset/mz_grid"][:], base,
                                                   rtol=1e-5, atol=1e-6)

    def test_lorentzian_tails_respect_mz_cutoff(self):
        center = 1000.
        fwhm = 2.
        cases = ((0.5, 2., 4.), (1., 2., 4.), (1., 0., 12.))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "lorentzian.hdf5")
            for spacing, psthresh, window in cases:
                with self.subTest(spacing=spacing, psthresh=psthresh):
                    offsets = np.arange(-16., 16. + spacing, spacing, dtype=np.float32)
                    intensity = np.full_like(offsets, 1e-7)
                    intensity[offsets == 0] += 1
                    raw = np.column_stack((center + offsets, intensity))
                    expected = np.where((offsets > -window) & (offsets <= window),
                                        1 / (1 + (offsets / (fwhm / 2)) ** 2), 0)
                    write_input(path, scans=1, charges=1,
                                mzsig=fwhm, psfun=1, psthresh=psthresh,
                                numit=0, rawflag=0)
                    with h5py.File(path, "a") as hdf:
                        del hdf["ms_dataset/0/raw_data"]
                        hdf["ms_dataset/0/raw_data"] = raw
                    self.run_native(path)
                    with h5py.File(path, "r") as hdf:
                        axis = hdf["ms_dataset/mz_axis"][:]
                        profile = hdf["ms_dataset/mz_grid"][:]
                    np.testing.assert_array_equal(axis, raw[:, 0])
                    profile /= profile[offsets == 0][0]
                    np.testing.assert_allclose(profile, expected, rtol=1e-5, atol=1e-6)

    def test_nonlinear_output_keeps_uniform_mz_spacing(self):
        with tempfile.TemporaryDirectory() as directory:
            outputs = []
            for mode in (1, 0):
                path = Path(directory, f"uniform-{mode}.hdf5")
                write_input(path, charges=1, UClineardecon=mode, numit=0,
                            masslb=-1950., massub=-2250., massbins=.5,
                            fixedmassaxis=1, poolflag=0)
                self.run_native(path)
                with h5py.File(path, "r") as hdf:
                    dataset = hdf["ms_dataset"]
                    np.testing.assert_array_equal(dataset["mz_axis"][:],
                                                  dataset["0/processed_data"][:, 0])
                    outputs.append([dataset[key][:] for key in
                                    ("mz_grid", "mass_axis", "mass_grid")])
            for linear, nonlinear in zip(*outputs):
                np.testing.assert_allclose(linear, nonlinear, rtol=1e-6)

    def test_charge_smoothing_respects_scan_sample_support(self):
        mz = np.arange(960., 1060.25, .25, dtype=np.float32)
        centers = 42000. / np.arange(40, 43)
        signal = .12 + np.exp(-.5 * ((mz[:, None] - centers) / .48)**2).sum(axis=1)
        missing = np.argmin(abs(mz - centers[1]))
        below_threshold = np.argmin(abs(mz - centers[2]))
        isolated = np.argmin(abs(mz - 975.))
        with tempfile.TemporaryDirectory() as directory:
            for mode in (1, 0):
                for rawflag in (0, 1):
                    with self.subTest(mode=mode, rawflag=rawflag):
                        path = Path(directory, f"support-{mode}-{rawflag}.hdf5")
                        write_input(path, scans=3, startz=40, endz=42,
                                    UClineardecon=mode, rawflag=rawflag, numit=-4,
                                    masslb=-38000., massub=-46000., massbins=10.,
                                    minmz=950., maxmz=1070., mzsig=.85, zzsig=1.,
                                    psig=1., intthresh=.1, linflag=2)
                        with h5py.File(path, "a") as hdf:
                            for scan in range(3):
                                intensity = signal.copy()
                                intensity[isolated] = .14 if scan == 1 else 0.
                                if scan == 1:
                                    intensity[missing] = 0.
                                    intensity[below_threshold] = .05
                                group = hdf[f"ms_dataset/{scan}"]
                                del group["raw_data"]
                                group.create_dataset("raw_data", data=np.column_stack(
                                    (mz, intensity)).astype(np.float32))
                        self.run_native(path)
                        with h5py.File(path, "r") as hdf:
                            dataset = hdf["ms_dataset"]
                            for scan in range(3):
                                np.testing.assert_array_equal(
                                    dataset[f"{scan}/processed_data"][:, 0], mz)
                            np.testing.assert_array_equal(dataset["mz_axis"][:], mz)
                            grid = dataset["mz_grid"][:].reshape(3, -1)
                            self.assertTrue(np.all(grid[1, [missing, below_threshold]] == 0))
                            self.assertTrue(np.all(grid[[0, 2]][:, [missing, below_threshold]] > 0))
                            self.assertGreater(grid[1, isolated], 0)
                            np.testing.assert_array_equal(grid[[0, 2], isolated], 0)

    def test_nonlinear_direct_mode_matches_linearized_outputs(self):
        case = dict(scans=4, charges=5, wide_mz=True, mz_points=128,
                    nonlinear_mz=True, mzsig=15., numit=-8, rawflag=0,
                    zzsig=1., msig=1., psig=1., molig=200.,
                    masslb=-100., massub=-12000., massbins=10., poolflag=2)
        with tempfile.TemporaryDirectory() as directory:
            paths = [Path(directory, f"mode-{mode}.hdf5") for mode in (1, 0)]
            baseline_path = Path(directory, "chromsig-zero.hdf5")
            write_input(baseline_path, chromsig=0., **case)
            self.run_native(baseline_path, "-all")
            outputs = []
            for mode, path in zip((1, 0), paths):
                write_input(path, UClineardecon=mode, **case)
                output = self.run_native(path)
                outputs.append(output)
            self.assertIn("processing and linearizing", outputs[0])
            self.assertIn("ragged direct convolution", outputs[1])

            with h5py.File(paths[0], "r") as linear, h5py.File(paths[1], "r") as direct:
                processed = [direct[f"ms_dataset/{scan}/processed_data"][:, 0]
                             for scan in range(case["scans"])]
                self.assertGreater(len({len(axis) for axis in processed}), 1)
                self.assertFalse(np.array_equal(processed[0], processed[-1]))

                def compare_grid(name):
                    linear_axis = linear[f"ms_dataset/{name}_axis"][:]
                    direct_axis = direct[f"ms_dataset/{name}_axis"][:]
                    linear_grid = linear[f"ms_dataset/{name}_grid"][:].reshape(
                        case["scans"], -1)
                    direct_grid = direct[f"ms_dataset/{name}_grid"][:].reshape(
                        case["scans"], -1)
                    direct_grid = np.stack([
                        np.interp(linear_axis, direct_axis, row, left=0, right=0)
                        for row in direct_grid
                    ])
                    similarity = np.dot(linear_grid.ravel(), direct_grid.ravel())
                    similarity /= (np.linalg.norm(linear_grid) * np.linalg.norm(direct_grid))
                    self.assertGreaterEqual(similarity, .98)
                    if name == "mz":
                        self.assertLess(abs(direct_grid.sum() / linear_grid.sum() - 1), .02)
                    return linear_axis, direct_axis

                linear_mz, _ = compare_grid("mz")
                linear_mass, direct_mass = compare_grid("mass")
                with h5py.File(baseline_path, "r") as baseline:
                    baseline_total = baseline["ms_dataset/mz_grid"][:].sum()
                for result in (linear, direct):
                    total = result["ms_dataset/mz_grid"][:].sum()
                    self.assertLess(abs(total / baseline_total - 1), .02)
                linear_peak = linear_mass[np.argmax(linear["ms_dataset/mass_sum"][:])]
                direct_peak = direct_mass[np.argmax(direct["ms_dataset/mass_sum"][:])]
                # The common m/z grid limits apex sampling in mass. The
                # fixture's highest charge is charges + 1 because it starts at 2.
                mass_step = (linear_mz[1] - linear_mz[0]) * (case["charges"] + 1)
                tolerance = max(case["massbins"], mass_step)
                self.assertLessEqual(abs(linear_peak - direct_peak), tolerance)
                self.assertEqual(linear["config"].attrs["gridsflag"], 1)
                self.assertEqual(direct["config"].attrs["gridsflag"], 1)

    def test_uc_linear_decon_default_and_validation(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "dispatch.hdf5")
            write_input(path)
            with h5py.File(path, "a") as hdf:
                del hdf["config"].attrs["UClineardecon"]
                del hdf["config"].attrs["UCtype"]
            self.assertIn("processing and linearizing", self.run_native(path))

            write_input(path, UClineardecon=2)
            result = subprocess.run([self.executable, str(path)], capture_output=True,
                                    text=True, timeout=60)
            self.assertEqual(result.returncode, 2)
            self.assertIn("UClineardecon must be 0 or 1", result.stderr)
            self.assertNotIn("iterating", result.stdout)

            write_input(path, UCtype=2)
            result = subprocess.run([self.executable, str(path)], capture_output=True,
                                    text=True, timeout=60)
            self.assertEqual(result.returncode, 2)
            self.assertIn("UCtype must be 0 (scans) or 1 (time)", result.stderr)

    def test_time_width_forces_nonlinear_mode_and_requires_retention_times(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "time-width.hdf5")
            write_input(path, scans=4, UCtype=1, UClineardecon=1, chromsig=.8)
            output = self.run_native(path)
            self.assertIn("ragged direct convolution (retention-time units)", output)
            self.assertNotIn("processing and linearizing", output)

            write_input(path, scans=4, UCtype=1, chromsig=.8)
            with h5py.File(path, "a") as hdf:
                del hdf["ms_dataset/2"].attrs["retention_time"]
            result = subprocess.run([self.executable, str(path)], capture_output=True,
                                    text=True, timeout=60)
            self.assertEqual(result.returncode, 2)
            self.assertIn("retention times must be finite and strictly increasing", result.stderr)

    def test_nonlinear_direct_preserves_empty_scan_and_singleton_modes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "edge-dimensions.hdf5")
            write_input(path, scans=3, charges=1, UClineardecon=0,
                        mzsig=0., unichromzeropad=1)
            with h5py.File(path, "a") as hdf:
                del hdf["ms_dataset/1/raw_data"]
                hdf["ms_dataset/1"].create_dataset(
                    "raw_data", data=np.empty((0, 2), dtype=np.float32))
            self.assertIn("ragged direct convolution", self.run_native(path))
            with h5py.File(path, "r") as hdf:
                mz_count = len(hdf["ms_dataset/mz_axis"])
                grid = hdf["ms_dataset/mz_grid"][:].reshape(3, mz_count)
                self.assertTrue(np.isfinite(grid).all())
                np.testing.assert_array_equal(grid[1], 0)
                self.assertEqual(hdf["ms_dataset/1"].attrs["length_mz"].item(), 0)

    def test_zero_signal_scans_write_blank_outputs_without_failing(self):
        for linear in (0, 1):
            for blank_scans in ((1,), (0, 1, 2)):
                with self.subTest(linear=linear, blank_scans=blank_scans), tempfile.TemporaryDirectory() as directory:
                    path = Path(directory, "zero.hdf5")
                    # Reconvolution can spread a neighboring scan's signal into a blank scan.
                    write_input(path, scans=3, UClineardecon=linear, rawflag=0, rescale_newblur=1)
                    with h5py.File(path, "a") as hdf:
                        for scan in blank_scans:
                            hdf[f"ms_dataset/{scan}/raw_data"][:, 1] = 0
                    self.run_native(path)
                    with h5py.File(path) as hdf:
                        group = hdf["ms_dataset"]
                        mz_grid = group["mz_grid"][:].reshape(3, -1)
                        for scan in blank_scans:
                            self.assertFalse(mz_grid[scan].any())
                            self.assertFalse(group[f"{scan}/mass_data"][:, 1].any())
                        if len(blank_scans) == 3:
                            self.assertFalse(group["mass_sum"][:].any())
                        else:
                            self.assertTrue(group["mass_sum"][:].any())

    def test_output_failure_leaves_grids_stale_until_successful_retry(self):
        for linear in (0, 1):
            with self.subTest(linear=linear), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "blocked-output.hdf5")
                write_input(path, scans=3, UClineardecon=linear)
                with h5py.File(path, "a") as hdf:
                    hdf["config"].attrs["gridsflag"] = 1
                    group = hdf["ms_dataset"].create_group("mass_sum")
                    group.attrs["marker"] = 123
                    hdf["ms_dataset"].create_dataset("mass_axis", data=np.array([42.0]))
                result = subprocess.run([self.executable, str(path), "-nthreads", "2"],
                                        capture_output=True, text=True, timeout=25)
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("Cannot write HDF5 dataset /ms_dataset/mass_sum", result.stderr)
                with h5py.File(path, "a") as hdf:
                    self.assertEqual(hdf["config"].attrs["gridsflag"], 0)
                    self.assertEqual(hdf["ms_dataset/mass_sum"].attrs["marker"], 123)
                    del hdf["ms_dataset/mass_sum"]
                self.run_native(path, "-grids")
                with h5py.File(path) as hdf:
                    self.assertEqual(hdf["config"].attrs["gridsflag"], 1)
                    self.assertGreater(hdf["ms_dataset/mass_axis"].size, 1)
                    self.assertGreater(hdf["ms_dataset/mass_sum"][:].max(), 0)

    def test_scan_padding_prevents_first_to_last_wrap(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "edge.hdf5")
            write_input(path, edge_only=True, numit=0, rawflag=0)
            output = self.run_native(path)
            self.assertIn("mirrored padding", output)
            with h5py.File(path, "r") as hdf:
                mz_count = len(hdf["ms_dataset/mz_axis"])
                grid = hdf["ms_dataset/mz_grid"][:].reshape(-1, mz_count)
            self.assertLess(grid[-1].max(), grid[0].max() * .01)

    def test_unidec_charge_blur_ignores_legacy_flag_in_both_modes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "blur.hdf5")
            write_input(path, numit=0)
            self.run_native(path)
            with h5py.File(path, "r") as hdf:
                mz = hdf["ms_dataset/mz_axis"][:].astype(float)
                initial = hdf["ms_dataset/mz_grid"][:].reshape(-1, len(mz)).astype(float)

            case = dict(zzsig=1., numit=-1)
            for mode in (0, 1):
                with self.subTest(UClineardecon=mode):
                    grids = []
                    for flag in ({}, {"unichromuccdblur": 1}):
                        config = write_input(path, UClineardecon=mode, **case, **flag)
                        self.run_native(path)
                        with h5py.File(path, "r") as hdf:
                            grids.append(hdf["ms_dataset/mz_grid"][:])
                    np.testing.assert_array_equal(grids[0], grids[1])
                    if mode == 1:
                        expected, _ = cube_reference(initial, mz, config)
                        np.testing.assert_allclose(grids[0].reshape(initial.shape),
                                                   expected.sum(axis=2), rtol=1e-4, atol=2e-6)

    def test_matches_charge_cube_reference(self):
        cases = [dict(psfun=shape, rawflag=rawflag, datanorm=norm)
                 for shape in range(3) for rawflag in range(4) for norm in range(2)]
        cases += [dict(scans=1), dict(scans=1, zzsig=1.),
                  dict(orbimode=1), dict(orbimode=1, rawflag=0),
                  dict(rescale_newblur=1, rawflag=0),
                  dict(rescale_newblur=1, rawflag=2, orbimode=1, charges=7),
                  dict(charges=1), dict(mzsig=0.), dict(psfun=1, psthresh=1.75),
                  dict(scans=4, charges=3), dict(chromsig=.05),
                  dict(unichromzeropad=1),
                  dict(charges=7, rawflag=0),
                  dict(charges=12, rawflag=0,
                       masslb=3000., massub=4050.),
                  dict(psig=1.), dict(psig=3., charges=7),
                  dict(psig=20., scans=1, charges=1)]
        for case in cases:
            with self.subTest(**case), tempfile.TemporaryDirectory() as directory:
                path = Path(directory, "chrom.hdf5")
                config = write_input(path, **case)
                with h5py.File(path, "a") as hdf:
                    hdf["config"].attrs.modify("numit", np.int32(0))
                    hdf["config"].attrs.modify("rawflag", np.int32(1))
                    hdf["config"].attrs["orbimode"] = np.int32(0)
                    # Initialization must precede cube-wide output normalization.
                    hdf["config"].attrs.modify("datanorm", np.int32(0))
                self.run_native(path)
                with h5py.File(path, "r") as hdf:
                    mz = hdf["ms_dataset/mz_axis"][:].astype(float)
                    initial = hdf["ms_dataset/mz_grid"][:].reshape(-1, len(mz)).astype(float)
                # datanorm=1 normalizes each observed scan before iteration.
                if config["datanorm"] == 1:
                    with h5py.File(path, "r") as hdf:
                        maxima = [hdf[f"ms_dataset/{i}/raw_data"][:, 1].max()
                                  for i in range(len(initial))]
                    initial /= np.asarray(maxima)[:, None]
                cube, mass = cube_reference(initial, mz, config)
                write_input(path, **case)
                self.run_native(path)
                with h5py.File(path, "r") as hdf:
                    data = hdf["ms_dataset"]
                    expected_mz = cube.sum(axis=2)
                    actual_mz = data["mz_grid"][:].reshape(expected_mz.shape)
                    np.testing.assert_allclose(actual_mz, expected_mz, rtol=1e-4, atol=2e-6)
                    axis = data["mass_axis"][:]
                    mass_grid = np.zeros((len(initial), len(axis)))
                    position = (mass - axis[0]) / config["massbins"]
                    lower = np.floor(position).astype(int)
                    fraction = position - lower
                    for scan in range(len(initial)):
                        for offset, weight in ((0, 1 - fraction), (1, fraction)):
                            indexes = lower + offset
                            valid = (indexes >= 0) & (indexes < len(axis))
                            np.add.at(mass_grid[scan], indexes[valid], (cube[scan] * weight)[valid])
                    np.testing.assert_allclose(data["mass_grid"][:].reshape(mass_grid.shape),
                                               mass_grid, rtol=1e-4, atol=2e-5)
                    for name, grid in (("mz", expected_mz), ("mass", mass_grid)):
                        total = grid.sum(axis=0)
                        total *= (1. if config["datanorm"] == 1 else grid.max()) / total.max()
                        np.testing.assert_allclose(data[f"{name}_sum"][:], total,
                                                   rtol=1e-4, atol=2e-5)
                    for scan in range(len(initial)):
                        np.testing.assert_array_equal(data[f"{scan}/mass_data"][:, 0], axis)
                        np.testing.assert_allclose(data[f"{scan}/mass_data"][:, 1], mass_grid[scan],
                                                   rtol=1e-4, atol=2e-5)
                        self.assertEqual(data[str(scan)].attrs["length_mz"], len(mz))
                        self.assertEqual(data[str(scan)].attrs["length_mass"], len(axis))
                    self.assertEqual(hdf["config"].attrs["gridsflag"], 1)


if __name__ == "__main__":
    unittest.main()
