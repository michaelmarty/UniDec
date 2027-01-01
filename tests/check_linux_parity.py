"""Compare the packaged Windows engine with a fresh Linux build of the same source.

Run on Windows with WSL from the UniDec folder:

    python -m tests.check_linux_parity

WSL needs the packages that build_native.sh lists. The build runs in a new folder
under the WSL home, which is removed at the end. This check is not part of CI.
"""

import gc
import os
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np

from tests.test_unichrom_native import write_input
from unidec.engine import UniDec
from unidec.metaunidec.mudeng import MetaUniDec
from unidec.modules.CDEng import UniDecCD, read_uccd_binary, write_uccd_binary
from unidec.modules.IMEng import UniDecIM
from unidec.modules.unidecstructure import UniDecConfig

PACKAGE = Path(__file__).resolve().parents[1]
EXAMPLES = PACKAGE / "unidec" / "bin" / "Example Data"
THREADS = "4"


def wsl(*command, **kwargs):
    return subprocess.run(["wsl.exe", "--exec", *command], capture_output=True, text=True, **kwargs)


def checked(result):
    if result.returncode:
        raise RuntimeError((result.stdout + result.stderr)[-2000:])
    return result.stdout.strip()


def wsl_path(path):
    return checked(wsl("wslpath", "-a", Path(path).as_posix()))


# Each case writes its input in the folder and returns the file to run and the arguments of each run.
def example(source, engine=UniDec, **settings):
    def prepare(folder):
        shutil.copy(source, folder)
        saved = source.parent / f"{source.stem}_unidecfiles" / f"{source.stem}_conf.dat"
        run = engine()
        run.open_file(source.name, str(folder))
        run.load_config(str(saved))
        for name, value in settings.items():
            setattr(run.config, name, value)
        run.process_data()
        run.export_config()
        return Path(run.config.confname), [[]]
    return prepare


def charge_detection(folder):
    source = EXAMPLES / "CDMS" / "BgalGroEL.dmt"
    shutil.copy(source, folder)
    run = UniDecCD()
    run.open_file(str(folder / source.name))
    run.load_config(str(source.parent / "BgalGroEL_unidecfiles" / "BgalGroEL_conf.dat"))
    run.process_data()
    run.run_deconvolution()
    return Path(run.config.confname), [[]]


def charge_detection_stack(chromsig):
    def prepare(folder):
        times, mz, charges = np.arange(8) * 0.5, np.arange(4000, 4040), np.arange(20, 30)
        t, z, x = np.meshgrid(times, charges, mz, indexing="ij")
        stack = np.exp(-((x - 4015 - z / 2) / 4) ** 2 - ((z - 24) / 1.5) ** 2 - (t - 1.5) ** 2)
        stack[stack < 1e-4] = 0
        stack[[0, 5]] = 0
        write_uccd_binary(folder / "stack_uccd_input.bin", times, mz, charges, stack * 100)
        (folder / "conf.dat").write_text(
            "output stack\ncdmsflag 2\nnumit 10\nrawflag 0\ndatanorm 0\npsfun 0\n"
            f"mzsig 4\nzsig 1\nchromsig {chromsig}\n", encoding="utf-8")
        return folder / "conf.dat", [[]]
    return prepare


def collection(folder):
    data = np.loadtxt(EXAMPLES / "ADH.txt")
    path = folder / "collection.hdf5"
    run = MetaUniDec()
    run.data.new_file(str(path))
    for index in range(3):
        run.data.add_data(np.column_stack((data[:, 0], np.roll(data[:, 1], 3 * index) * (1 + index))),
                          name=str(index))
    run.open(str(path))
    for name, value in dict(minmz=4500, maxmz=7500, startz=15, endz=40, masslb=100000, massub=200000,
                            massbins=10, mzbins=1, mzsig=3).items():
        setattr(run.config, name, value)
    run.config.write_hdf5(str(path))
    return path, [["-proc"], [], ["-grids"]]


def chromatogram(doubledec=False, **settings):
    def prepare(folder):
        path = folder / "chrom.hdf5"
        write_input(path, scans=12, charges=6, wide_mz=True, mz_points=400,
                    masslb=-900., massub=-14100., numit=-20, rawflag=0, **settings)
        if doubledec:
            mass = np.arange(17.)
            with h5py.File(path, "a") as hdf:
                hdf["config"].attrs["doubledec"] = True
                hdf["config/doubledec_kernel"] = np.column_stack((mass, np.exp(-.5 * ((mass - 6) / 1.3) ** 2)))
        return path, [["-nthreads", THREADS]]
    return prepare


# The tolerance is the largest difference allowed, as a fraction of the largest value.
CASES = {
    "MS": (example(EXAMPLES / "ADH.txt"), 1e-5),
    "MS, Lorentzian peaks": (example(EXAMPLES / "ADH.txt", psfun=1), 1e-5),
    "MS, smaller protein": (example(EXAMPLES / "BSA.txt"), 1e-5),
    "Ion mobility": (example(EXAMPLES / "IMMS" / "aqpz.dat", UniDecIM), 1e-3),
    "Charge detection": (charge_detection, 2e-3),
    "UniChromCD, separate scans": (charge_detection_stack(0), 1e-5),
    "UniChromCD, coupled scans": (charge_detection_stack(2), 1e-5),
    "MetaUniDec collection": (collection, 1e-5),
    "UniChrom": (chromatogram(), 1e-5),
    "UniChrom with DoubleDec": (chromatogram(doubledec=True), 1e-5),
}


def difference(windows, linux):
    """Largest difference in any column, as a fraction of that column's largest value."""
    if windows.shape != linux.shape:
        return np.inf
    if not windows.size:
        return 0.
    if windows.ndim == 1:
        windows, linux = windows[:, None], linux[:, None]
    scale = np.max(np.abs(windows), axis=0)
    change = np.max(np.abs(windows.astype(float) - linux), axis=0)
    result = np.max(change / np.where(scale > 0, scale, 1))
    return result if np.isfinite(result) else np.inf


def read_outputs(folder, names=None):
    """Load numeric outputs; error files hold run times and are left out."""
    values = {}
    for path in folder.rglob("*"):
        name = path.relative_to(folder).as_posix()
        if not path.is_file() or (names is not None and name not in names):
            continue
        if path.suffix == ".hdf5":
            with h5py.File(path, "r") as hdf:
                hdf.visititems(lambda key, item: values.update({key: item[()]})
                               if isinstance(item, h5py.Dataset) and item.dtype.kind == "f" else None)
        elif path.name.endswith("_uccd_decon.bin"):
            values[name] = read_uccd_binary(path)[0].ravel()
        elif path.suffix == ".bin":
            values[name] = np.fromfile(path, np.float32)
        elif path.suffix == ".txt" and not path.name.endswith("error.txt"):
            values[name] = np.loadtxt(path)
    return values


def snapshot(folder):
    return {path.relative_to(folder).as_posix(): path.stat().st_mtime_ns
            for path in folder.rglob("*") if path.is_file()}


def linux_config(path, windows_folder, linux_folder):
    """Point the settings file of the Linux copy to the Linux folder."""
    text = path.read_text(encoding="utf-8").replace(str(windows_folder), linux_folder)
    text = text.replace(windows_folder.as_posix(), linux_folder)
    lines = [line.replace("\\", "/") if linux_folder in line else line for line in text.splitlines()]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def compare(prepare, folder, windows_engine, linux_engine):
    windows = folder / "windows"
    windows.mkdir(parents=True)
    with redirect_stdout(StringIO()):
        target, runs = prepare(windows)
    gc.collect()  # Closes the data files that the readers still hold.
    target = (windows / target).relative_to(windows)
    linux = folder / "linux"
    shutil.copytree(windows, linux)
    linux_folder = wsl_path(linux)
    if target.suffix == ".dat":
        linux_config(linux / target, windows, linux_folder)
    before, linux_before = snapshot(windows), snapshot(linux)
    for arguments in runs:
        checked(subprocess.run([windows_engine, str(windows / target), *arguments], cwd=windows,
                               capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": THREADS}))
        checked(wsl("env", f"OMP_NUM_THREADS={THREADS}", linux_engine,
                    f"{linux_folder}/{target.as_posix()}", *arguments))
    written = {name for name, time in snapshot(windows).items() if before.get(name) != time}
    linux_after = snapshot(linux)
    stale = [name for name in written if linux_after.get(name) == linux_before.get(name)]
    if stale:  # Files copied from the Windows folder must not count as Linux results.
        raise RuntimeError(f"Linux did not write {sorted(stale)}")
    expected, actual = read_outputs(windows, written), read_outputs(linux, written)
    if not expected or expected.keys() != actual.keys():
        raise RuntimeError(f"Different outputs: {sorted(expected.keys() ^ actual.keys()) or 'none written'}")
    return {name: difference(value, actual[name]) for name, value in expected.items()}


def build_linux_engine(folder):
    """Copy the native source into WSL and build it there."""
    script = ('set -e; tar -C "$1" --exclude="cmake-build*" --exclude=Archive --exclude=.idea '
              '-cf - build_native.sh unidec/src | tar -C "$2" -xf -; bash "$2/build_native.sh"')
    checked(wsl("env", "CMAKE_BUILD_PARALLEL_LEVEL=" + THREADS, "bash", "-c", script, "parity",
                wsl_path(PACKAGE), folder))
    return f"{folder}/unidec/bin/unideclinux"


def main():
    with redirect_stdout(StringIO()):
        config = UniDecConfig()
        config.initialize_system_paths()
    build = checked(wsl("bash", "-c", 'mktemp -d "$HOME/unidec-parity.XXXXXX"'))
    failures = 0
    try:
        print("Building the Linux engine in WSL.", flush=True)
        linux_engine = build_linux_engine(build)
        with tempfile.TemporaryDirectory(prefix="unidec-parity-") as directory:
            for index, (label, (prepare, tolerance)) in enumerate(CASES.items()):
                try:
                    results = compare(prepare, Path(directory, str(index)), config.UniDecPath, linux_engine)
                    worst = max(results, key=results.get)
                    passed = results[worst] <= tolerance
                    detail = f"largest difference {results[worst]:.1e} in {worst} (limit {tolerance:.0e})"
                except Exception as error:
                    passed, detail = False, f"{type(error).__name__}: {error}"
                failures += not passed
                print(f"{'ok  ' if passed else 'FAIL'} {label}: {detail}", flush=True)
    finally:
        wsl("rm", "-rf", "--", build)
    print("Windows and Linux agree." if not failures else f"{failures} of {len(CASES)} cases differ.")
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
