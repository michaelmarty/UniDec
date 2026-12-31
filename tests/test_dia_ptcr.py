import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch

import numpy as np

from unidec.metaunidec.mudeng import MetaUniDec
from unidec.modules import dia_ptcr
from unidec.modules.ChromEng import ChromEngine


class TestDIAPTCR(unittest.TestCase):
    def setUp(self):
        reader = Mock(thermo_support=True, scans=np.arange(10, 15), times=np.arange(5) * 0.1)
        reader.get_ms_order.side_effect = {10: 1, 11: 2, 12: 2, 13: 3, 14: 2}.__getitem__
        reader.get_isolation_mz_width.side_effect = {
            11: (2500, 5), 12: (2000, 5), 13: (2500, 5), 14: (2500, 10),
        }.__getitem__
        reader.msrun.source.GetScanStatsForScanNumber.side_effect = lambda scan: SimpleNamespace(
            TIC=scan * 10, BasePeakIntensity=scan * 2)
        self.reader = reader

    def test_markers_require_raw_basename(self):
        for name in ("sample_DIA_PTCR.raw", "diaptcr.RAW", "sample_DiA-pTcR.Raw"):
            with self.subTest(name=name):
                self.assertTrue(dia_ptcr.is_dia_ptcr(name))
        self.assertFalse(dia_ptcr.is_dia_ptcr("DIA_PTCR/sample.raw"))
        self.assertFalse(dia_ptcr.is_dia_ptcr("DIA_PTCR.mzML"))

    def test_unichrom_and_metaunidec_persist_the_same_ordered_isolation_groups(self):
        def spectrum(scans):
            return np.array([[1000., np.mean(scans)], [1001., 1.]])

        with tempfile.TemporaryDirectory() as directory, \
                patch("unidec.modules.ChromEng.ImporterFactory.create_importer", return_value=self.reader), \
                patch.object(dia_ptcr.DIAPTCRScans, "average", side_effect=spectrum) as average:
            path = Path(directory, "a_DIA_PTCR.raw")
            path.touch()
            chrom = ChromEngine()
            self.assertFalse(chrom.open_chrom(path))
            self.assertEqual(average.call_args_list, [call((12,)), call((11, 13)), call((14,))])
            self.assertEqual(chrom.axis_label, dia_ptcr.SETPOINT)
            np.testing.assert_array_equal(chrom.ticdat, [[2000, 120], [2500, 120], [2500, 140]])
            np.testing.assert_array_equal(chrom.bpcdat, [[2000, 24], [2500, 24], [2500, 28]])
            self.assertIsNone(chrom.get_data_from_times(2000, 2500))
            np.testing.assert_array_equal(chrom.get_data_from_times(1999, 2001), spectrum([12]))
            self.assertTrue(chrom.open_chrom(path))
            self.assertTrue(chrom.open_hdf5_file(chrom.outpath)[0])

            meta_path = Path(directory, "b_DIA-PTCR.raw")
            meta_path.touch()
            meta = MetaUniDec()
            meta.import_mzml([meta_path], scanstep=100)
            self.reader.close.assert_called_once()
            meta.open(meta.outpath)
            for engine in (meta, chrom):
                self.assertEqual(engine.data.v1name, dia_ptcr.SETPOINT)
                np.testing.assert_array_equal(engine.data.var1, [2000, 2500, 2500])
                np.testing.assert_array_equal(engine.data.var2, [5, 5, 10])
                group = engine.data.spectra[1]
                np.testing.assert_array_equal(group.attrs["scan_numbers"], [11, 13])
                np.testing.assert_array_equal(group.rawdata, spectrum([11, 13]))
                self.assertAlmostEqual(group.attrs["timemid"], 0.2)

    def test_missing_or_invalid_isolation_metadata_is_reported(self):
        self.reader.get_isolation_mz_width.side_effect = None
        self.reader.get_isolation_mz_width.return_value = (np.nan, 5)
        with self.assertRaisesRegex(ValueError, "Invalid DIA-PTCR isolation window in scan 11"):
            dia_ptcr.DIAPTCRScans(self.reader)

        self.reader.get_ms_order.side_effect = None
        self.reader.get_ms_order.return_value = 1
        with self.assertRaisesRegex(ValueError, "No DIA-PTCR scans"):
            dia_ptcr.DIAPTCRScans(self.reader)

    def test_rejects_unsupported_reader_or_unreadable_isolation_window(self):
        with self.assertRaisesRegex(ValueError, "requires a Thermo RAW"):
            dia_ptcr.DIAPTCRScans(SimpleNamespace(thermo_support=False))
        self.reader.get_isolation_mz_width.side_effect = OSError("unreadable scan metadata")
        with self.assertRaisesRegex(ValueError, "Cannot read.*scan 11") as error:
            dia_ptcr.DIAPTCRScans(self.reader)
        self.assertIsInstance(error.exception.__cause__, OSError)

    def test_average_uses_only_explicit_scans_and_supports_both_vendor_streams(self):
        class ScanIds(list):
            Add = list.append

            @classmethod
            def __class_getitem__(cls, item):
                return cls

        scans = dia_ptcr.DIAPTCRScans(self.reader)
        self.reader.get_single_scan.return_value = np.array([[100., 5.]])
        np.testing.assert_array_equal(scans.average((12,)), [[100., 5.]])
        self.reader.get_single_scan.assert_called_once_with(12)

        options = SimpleNamespace()
        ppm = object()
        extensions = Mock()
        extensions.DefaultMassOptions.return_value = options
        signal = SimpleNamespace(
            CentroidScan=SimpleNamespace(Masses=[100., 200.], Intensities=[7., 9.]),
            SegmentedScan=SimpleNamespace(Positions=[101., 201.], Intensities=[4., 8.]),
        )
        raw_file_reader = SimpleNamespace(DotNetArrayToNPArray=np.asarray, Extensions=extensions,
                                          ToleranceUnits=SimpleNamespace(ppm=ppm))
        modules = {"UniDecImporter.Thermo.RawFileReader": raw_file_reader, "System": SimpleNamespace(Int32=int),
                   "System.Collections.Generic": SimpleNamespace(List=ScanIds)}
        source = self.reader.msrun.source
        with patch.dict(sys.modules, modules):
            extensions.AverageScans.return_value = signal
            for centroid, expected in ((True, [[100., 7.], [200., 9.]]), (False, [[101., 4.], [201., 8.]])):
                with self.subTest(centroid=centroid):
                    source.GetScanStatsForScanNumber.return_value = SimpleNamespace(IsCentroidScan=centroid)
                    source.GetScanStatsForScanNumber.side_effect = None
                    np.testing.assert_array_equal(scans.average((11, 13)), expected)
                    extensions.AverageScans.assert_called_with(source, [11, 13], options)
                    source.GetScanStatsForScanNumber.assert_called_with(11)
            self.assertEqual(options.Tolerance, 5.)
            self.assertIs(options.ToleranceUnits, ppm)
            extensions.AverageScans.return_value = None
            with self.assertRaisesRegex(ValueError, "could not average"):
                scans.average((11, 13))

    def test_import_override_uses_time_parsing_for_marked_raw_files(self):
        self.reader.get_tic.return_value = [[0., 15.], [0.1, 20.]]
        self.reader.get_bpc.return_value = [[0., 5.], [0.1, 10.]]
        with tempfile.TemporaryDirectory() as directory, \
                patch("unidec.modules.ChromEng.ImporterFactory.create_importer", return_value=self.reader), \
                patch.object(dia_ptcr.DIAPTCRScans, "average", return_value=np.array([[1000., 1.]])), \
                patch("unidec.metaunidec.mudeng.automzml.extract", return_value="time.hdf5") as extract:
            raw = Path(directory, "sample_DIA_PTCR.raw")
            raw.touch()
            chrom = ChromEngine()
            chrom.open_chrom(raw)
            dia_project = chrom.outpath
            self.reader.get_isolation_mz_width.reset_mock()

            chrom.dia_ptcr_enabled = False
            self.assertFalse(chrom.open_chrom(raw))
            time_project = str(raw.with_suffix(".hdf5"))
            self.assertEqual(chrom.outpath, time_project)
            self.assertEqual(chrom.axis_label, "Time (min)")
            np.testing.assert_array_equal(chrom.ticdat, self.reader.get_tic.return_value)
            self.reader.get_isolation_mz_width.assert_not_called()
            self.assertTrue(chrom.open_hdf5_file(dia_project)[0])
            self.assertEqual(chrom.axis_label, dia_ptcr.SETPOINT)
            self.assertFalse(chrom.dia_ptcr_enabled)
            chrom.dia_ptcr_enabled = True
            self.assertTrue(chrom.open_hdf5_file(time_project)[0])
            self.assertEqual(chrom.axis_label, "Time (min)")

            meta = MetaUniDec()
            meta.dia_ptcr_enabled = False
            meta.import_mzml([raw], timestep=0.5)
            extract.assert_called_once_with(raw.name, directory, 0.5, "hdf5")
            self.assertEqual(meta.outpath, "time.hdf5")
