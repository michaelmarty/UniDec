"""Check real importer data through engines without constructing windows."""

import base64
import gzip
from pathlib import Path
import platform
import shutil
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
import xml.etree.ElementTree as ET
import zlib

import numpy as np
from UniDecImporter.ImporterFactory import VendorReaderUnavailableError

from tests._test_support import importer_fixture


WINDOWS_X64 = platform.system() == "Windows" and platform.machine().lower() in {"amd64", "x86_64", "x64"}
SINGLE_SCAN = [("txt", ("SingleScan", "test_txt.txt")),
               ("dat", ("SingleScan", "test_dat.dat")),
               ("csv", ("SingleScan", "test_csv.csv"))]
OPEN_FORMATS = [("mzml", ("test_mzml.mzML",)), ("mzml-gz", ("test_mzmlgz.mzML.gz",)),
                ("mzxml", ("test_mzxml.mzXML",))]
CD_FORMATS = [("npz", ("CDMS", "test_npz_cdms.npz")), ("dmt", ("CDMS", "test_dmt_cdms.dmt"))]
VENDOR_FORMATS = ([("thermo-raw", ("test_thermo.RAW",)), ("waters-raw", ("test_waters.raw",)),
                   ("agilent-d", ("test_agilent.d",))] if WINDOWS_X64 else [])


def first_xml_spectrum(path):
    """Decode the fixture bytes directly, independently of UniDecImporter."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        for _, element in ET.iterparse(stream, events=("end",)):
            tag = element.tag.rsplit("}", 1)[-1]
            if tag == "spectrum":
                arrays = {}
                for binary in element.iter():
                    if binary.tag.rsplit("}", 1)[-1] != "binaryDataArray":
                        continue
                    names = {node.get("name") for node in binary.iter()}
                    payload = next(node.text for node in binary.iter()
                                   if node.tag.rsplit("}", 1)[-1] == "binary")
                    raw = base64.b64decode(payload)
                    if "zlib compression" in names:
                        raw = zlib.decompress(raw)
                    dtype = "<f8" if "64-bit float" in names else "<f4"
                    key = "mz" if "m/z array" in names else "intensity"
                    arrays[key] = np.frombuffer(raw, dtype=dtype)
                return np.column_stack((arrays["mz"], arrays["intensity"]))
            if tag == "peaks":
                raw = base64.b64decode(element.text)
                if element.get("compressionType") == "zlib":
                    raw = zlib.decompress(raw)
                endian = ">" if element.get("byteOrder", "network") == "network" else "<"
                return np.frombuffer(raw, dtype=endian + "f" + str(int(element.get("precision")) // 8)).reshape(-1, 2)
    raise AssertionError(f"No spectrum in fixture {path.name}")


class TestImporterWorkflows(unittest.TestCase):
    def check_formats(self, mode, specs):
        from unidec.engine import UniDec
        from unidec.modules.CDEng import UniDecCD
        from unidec.modules.ChromEng import ChromEngine

        for label, relative in specs:
            with self.subTest(mode=mode, format=label), TemporaryDirectory() as directory:
                source = importer_fixture(self, *relative)
                path = Path(directory, source.name)
                if source.is_dir():
                    shutil.copytree(source, path)
                else:
                    shutil.copy2(source, path)
                engine = {"cd": UniDecCD, "ms": lambda: UniDec(ignore_args=True, silent=True),
                          "chrom": ChromEngine}[mode]()
                reader = None
                try:
                    try:
                        if mode == "chrom":
                            engine.open_chrom(str(path), refresh=True)
                            reader, data = engine.chromdat, engine.ticdat
                            self.assertTrue(reader.chrom_support)
                        elif mode == "ms":
                            owner = SimpleNamespace(reader=None)
                            engine.open_file(str(path), refresh=True, isodeceng=owner)
                            reader, data = owner.reader, engine.data.rawdata
                        else:
                            engine.open_file(str(path), refresh=True)
                            reader = engine.importer
                            data = engine.farray if mode == "cd" else engine.data.rawdata
                            if mode == "cd":
                                self.assertEqual(engine.darray.shape[1], 5)
                    except VendorReaderUnavailableError as error:
                        if label != "agilent-d":
                            raise
                        self.skipTest(str(error))
                    self.assertEqual(data.ndim, 2)
                    if mode != "cd":
                        self.assertEqual(data.shape[1], 2)
                    self.assertGreater(len(data), 0)
                    self.assertTrue(np.isfinite(data).all())
                    if label in {"txt", "dat", "csv"} and relative[0] == "SingleScan":
                        expected = np.loadtxt(source, delimiter="," if label == "csv" else None,
                                              skiprows=8 if label == "csv" else 0)
                        actual = reader.get_single_scan()
                    elif label in {"mzml", "mzml-gz", "mzxml"}:
                        expected = first_xml_spectrum(source)
                        expected = expected[expected[:, 0] > 10]
                        actual = reader.get_single_scan(1)
                        self.assertEqual(len(reader.scans), 424)
                    else:
                        continue
                    self.assertEqual(len(actual), len(expected))
                    np.testing.assert_allclose(actual[:, 0].take([0, -1]), expected[:, 0].take([0, -1]))
                    self.assertAlmostEqual(actual[:, 1].sum(), expected[:, 1].sum(), delta=1e-5)
                    np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-6)
                finally:
                    if reader is not None:
                        reader.close()

    def test_cd_importer_formats(self):
        specs = SINGLE_SCAN[:2] + [("csv", ("CDMS", "test_csv_cdms.csv"))] + CD_FORMATS + OPEN_FORMATS
        if WINDOWS_X64:
            specs += [("thermo-cd", ("CDMS", "test_raw_cdms.RAW"))]
        self.check_formats("cd", specs)

    def test_ms_importer_formats(self):
        self.check_formats("ms", SINGLE_SCAN + CD_FORMATS + OPEN_FORMATS + VENDOR_FORMATS)

    def test_chrom_importer_formats(self):
        self.check_formats("chrom", OPEN_FORMATS + VENDOR_FORMATS)
