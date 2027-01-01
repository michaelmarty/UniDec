from base64 import b64encode
from contextlib import redirect_stdout
import functools
from io import StringIO
import os
import platform
import shutil
import sys
import unittest
from unittest.mock import call
from importlib.resources import as_file, files
from pathlib import Path

import numpy as np

from unidec.modules.unidecstructure import UniDecConfig


NATIVE_WORKFLOW_MODULES = {
    "test_native_build",
    "test_bundled_native_workflows",
    "test_unichrom_native",
    "test_doubledec",
    "test_cd_scoring",
}


def assert_figure_exports(test_case, directory, stems, extensions=("png", "pdf"), *, save=None, event=None):
    """Check export filenames, and file signatures when the renderer is real."""
    signatures = {"png": b"\x89PNG\r\n\x1a\n", "pdf": b"%PDF-"}
    paths = []
    for extension in extensions:
        for stem in stems:
            path = Path(directory, f"{stem}.{extension}")
            paths.append(path)
            if save is not None:
                continue
            with test_case.subTest(figure=path.name):
                with path.open("rb") as stream:
                    test_case.assertEqual(stream.read(len(signatures[extension])), signatures[extension])
    if save is not None:
        test_case.assertEqual(save.call_args_list, [call(event, str(path)) for path in paths])


def require_native(condition, message):
    if condition:
        return
    if os.environ.get("UNIDEC_REQUIRE_NATIVE_WORKFLOWS") == "1":
        raise AssertionError(message)
    raise unittest.SkipTest(message)


def require_engine(test=None):
    """Skip without a built engine. Only Windows checkouts include one. Also a test decorator."""
    if test is not None:
        @functools.wraps(test)
        def guarded(*args, **kwargs):
            require_engine()
            return test(*args, **kwargs)
        return guarded
    if platform.system() != "Windows":
        with redirect_stdout(StringIO()):
            config = UniDecConfig()
            config.initialize_system_paths()
        path = os.environ.get("UNIDEC_TEST_EXECUTABLE", config.UniDecPath)
        require_native(Path(path).is_file(), "Run build_native.sh to build the UniDec engine")


def synthetic_triangle(mass=1000):
    """A unit-height charge-2 peak with 6 Da base half-width and 6 Da area."""
    mz = np.arange(476, 526, dtype=float)
    center = mass / 2 + 1
    return np.column_stack((mz, np.maximum(0, 1 - np.abs(mz - center) / 3)))


def configure_synthetic_triangle(engine):
    engine.config.__dict__.update(
        startz=2, endz=2, adductmass=1, masslb=-950, massub=-1050,
        mzbins=1, massbins=2, mzsig=0.5, psig=0, zzsig=0, msig=1,
        rawflag=1, baselineflag=0, poolflag=2, numit=6, suppression_startit=0,
        peakwindow=10, peakthresh=0.5, peaknorm=0, datanorm=0,
        integratelb=-8, integrateub=8,
    )


def synthetic_cd_events(mass=1000):
    """Scans of 10 and 20 charge-2 ions, including a high-m/z marker."""
    center = mass / 2 + 1
    events = [[center + offset, 20, scan, 1, scan]
              for scan in (1, 2)
              for offset, count in ((-2, 1), (-1, 2), (0, 3), (1, 2), (2, 1), (5, 1))
              for _ in range(scan * count)]
    return np.asarray(events, dtype=float)


def configure_synthetic_cd_events(engine):
    configure_synthetic_triangle(engine)
    engine.config.__dict__.update(
        CDslope=10, CDcalmode=1, CDres=0, zsig=0, cdzsig=0, CDzbins=1,
        startz=1, endz=3, minmz=-486, maxmz=-507, poolflag=0, mzsig=0,
    )


def write_synthetic_mzml(path, spectra):
    """Write an uncompressed MS1 mzML with one-minute spacing between spectra."""
    scans = []
    for index, spectrum in enumerate(spectra):
        arrays = []
        for accession, name, values in zip(("MS:1000514", "MS:1000515"),
                                           ("m/z array", "intensity array"), spectrum.T):
            binary = b64encode(values.astype("<f8").tobytes()).decode("ascii")
            arrays.append(f'<binaryDataArray encodedLength="{len(binary)}">'
                          '<cvParam accession="MS:1000523" name="64-bit float"/>'
                          '<cvParam accession="MS:1000576" name="no compression"/>'
                          f'<cvParam accession="{accession}" name="{name}"/><binary>{binary}</binary>'
                          '</binaryDataArray>')
        scans.append(f'<spectrum index="{index}" id="scan={index + 1}" defaultArrayLength="{len(spectrum)}">'
                     '<cvParam accession="MS:1000511" name="ms level" value="1"/>'
                     '<cvParam accession="MS:1000130" name="positive scan"/>'
                     '<scanList count="1"><scan><cvParam accession="MS:1000016" name="scan start time" '
                     f'value="{index + 1}" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>'
                     f'<binaryDataArrayList count="2">{"".join(arrays)}</binaryDataArrayList></spectrum>')
    path.write_text('<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="test">'
                    f'<spectrumList count="{len(scans)}">{"".join(scans)}</spectrumList></run></mzML>',
                    encoding="utf-8")


def has_gui_display():
    if sys.platform.startswith("win") or sys.platform == "darwin":
        return True
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def copy_unidec_example(destination, *relative_parts):
    resource = files("unidec").joinpath("bin", "Example Data", *relative_parts)
    with as_file(resource) as source:
        if not source.is_file():
            raise FileNotFoundError(f"Packaged UniDec example not found: {source}")
        target = Path(destination, source.name)
        shutil.copy2(source, target)
    return target


def find_importer_test_data():
    """Locate the separately distributed UniDecImporter fixtures."""
    configured = os.environ.get("UNIDEC_IMPORTER_TEST_DATA")
    candidates = []
    if configured:
        candidates.append(Path(configured))

    # Common source layout: UniDecDev and UniDecImporter are sibling checkouts.
    candidates.append(Path(__file__).resolve().parents[4] / "UniDecImporter" / "TestData")

    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    return None


def importer_fixture(test_case, *relative_parts, required=True):
    """Return a real UniDecImporter fixture, rejecting missing Git LFS objects."""
    root = find_importer_test_data()
    path = None if root is None else root.joinpath(*relative_parts)
    available = path is not None and path.exists()
    if available and path.is_file():
        with path.open("rb") as fixture:
            available = not fixture.read(64).startswith(b"version https://git-lfs.github.com/spec/")
    if available:
        return path

    relative = os.path.join(*relative_parts)
    message = f"UniDecImporter fixture is missing or is only a Git LFS pointer: {relative}"
    if required and os.environ.get("UNIDEC_REQUIRE_IMPORTER_TEST_DATA") == "1":
        test_case.fail(message)
    test_case.skipTest(message)


def copy_workflow_spectra(destination):
    """Prefer importer fixtures, falling back to examples in the UniDec wheel."""
    importer_data = find_importer_test_data()
    if importer_data is not None:
        single_scan = importer_data / "SingleScan"
        sources = [single_scan / "test_txt.txt", single_scan / "test_csv.csv"]
        if all(source.is_file() for source in sources):
            targets = []
            for source in sources:
                target = Path(destination, source.name)
                shutil.copy2(source, target)
                targets.append(target)
            return targets

    return [copy_unidec_example(destination, name) for name in ("ADH.txt", "BSA.txt")]
