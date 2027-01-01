import unittest
import zlib
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import scipy.fft as fft
from scipy.ndimage import gaussian_filter1d
from scipy.signal import savgol_filter

from unidec.modules.HTEng import HTEng, UniChromCDEng
from unidec.modules.unidecstructure import DataContainer, UniDecConfig

from tests._test_support import configure_synthetic_cd_events, require_native, synthetic_cd_events


class TestHTAcquisitionSettings(unittest.TestCase):
    def test_unichrom_cd_defaults_to_integrating_mass_bins(self):
        self.assertEqual(UniChromCDEng().config.poolflag, 0)

    def setUp(self):
        self.engine = HTEng.__new__(HTEng)
        self.engine.config = UniDecConfig()

    def test_filename_sets_cycle_signed_sequence_and_frequency_range(self):
        config = self.engine.config
        config.HTtimepad = 5
        path = Path("cyc9_bit8", "sample_cyc4_bit-4_frange_12.5_42.75_data.raw")

        self.engine.parse_file_name(path)

        self.assertEqual(config.HTcycletime, 4.0)
        self.assertEqual(config.htbit, -4)
        self.assertEqual(config.htseq, "111011001010000")
        self.assertEqual((config.FTstart, config.FTend), (12.5, 42.75))
        self.assertEqual(config.HTtimepad, 5)

    def test_unknown_bit_falls_back_and_invalid_frequencies_preserve_settings(self):
        config = self.engine.config
        config.FTstart, config.FTend = 5.0, 50.0
        output = StringIO()

        with redirect_stdout(output):
            self.engine.parse_file_name("sample_bit9_frange_bad_invalid_data.raw")

        self.assertEqual((config.htbit, config.htseq), (3, "1110100"))
        self.assertEqual((config.FTstart, config.FTend), (5.0, 50.0))
        self.assertIn("Using 3 bit sequence", output.getvalue())
        self.assertIn("Error setting FTstart", output.getvalue())
        self.assertIn("Error setting FTend", output.getvalue())

    def test_standalone_engine_defaults_and_incomplete_filename_fields(self):
        engine = HTEng()
        self.assertTrue(engine.config.htmode)
        self.assertEqual(engine.config.htseq, "1110100")
        original_end = engine.config.FTend
        with redirect_stdout(StringIO()) as output:
            engine.parse_file_name("sample_cyc_bad_bit-_frange_12")
        self.assertIn("Error setting HT cycle time", output.getvalue())
        self.assertIn("Error setting HT bit", output.getvalue())
        self.assertIn("Incomplete FT frequency range", output.getvalue())
        self.assertEqual(engine.config.HTcycletime, 2)
        self.assertEqual(engine.config.htbit, 3)
        self.assertEqual((engine.config.FTstart, engine.config.FTend), (12, original_end))
        engine.parse_file_name("sample.raw")
        self.assertEqual((engine.config.FTstart, engine.config.FTend), (12, original_end))

    def test_open_file_refreshes_cdms_data_and_reads_filename_parameters(self):
        # Stub the format-specific importer while exercising the UniChromCD
        # entry point and its state changes.
        engine = UniChromCDEng()
        engine.fullhstack = np.ones((2, 2, 2))
        engine.fullmstack_ht = np.ones((2, 2, 2))
        path = Path("sample_cyc4_bit4_data.raw")
        with patch.object(engine, "open_cdms_file") as open_cdms:
            engine.open_file(path, refresh=True)
        open_cdms.assert_called_once_with(path, refresh=True)
        self.assertIsNone(engine.fullhstack)
        self.assertIsNone(engine.fullmstack_ht)
        self.assertEqual(engine.config.htbit, 4)
        self.assertEqual(engine.config.HTcycletime, 4)

    def test_correct_cycle_time_rebuilds_pooling_kernel_from_current_tic(self):
        engine = HTEng()
        engine.config.CDScanCompress = 55
        engine.config.demultiplexmode = "MRS"
        engine.fullscans = np.arange(1, 25)
        engine.fulltime = engine.fullscans / 4
        engine.fulltic = np.zeros(24)
        engine.fulltic[::4] = 1

        engine.correct_cycle_time()

        self.assertEqual(engine.cycleindex, 4)
        self.assertEqual(engine.config.HTcycletime, 1)
        np.testing.assert_array_equal(engine.htkernel, engine.fulltic)
        np.testing.assert_array_equal(engine.decontime, engine.fulltime[:4])

    def test_first_peak_reports_post_apex_crossing_or_zero_without_signal(self):
        self.assertEqual(self.engine.get_first_peak([0., 4., 3., 1.]), 3)
        self.assertEqual(self.engine.get_first_peak(np.zeros(4)), 0)

    def test_cycle_time_from_periodic_tic_and_compressed_scan_width(self):
        tic = np.zeros(24)
        tic[[0, 4, 8, 12]] = 1.0
        self.engine.fulltime = np.arange(1, 25) * 0.25
        self.engine.fulltic = tic
        expected = [4, 0, 0, 0, 3, 0, 0, 0, 2, 0, 0, 0]

        self.engine.config.CDScanCompress = 1
        np.testing.assert_array_equal(self.engine.get_cycle_time(widthguess=2), expected)
        self.assertEqual(self.engine.cycleindex, 4)
        self.assertEqual(self.engine.config.HTcycletime, 1.0)

        self.engine.config.CDScanCompress = 3
        self.engine.fulltic = np.zeros_like(tic)
        # Compression reduces the starting lag from six scans to two.
        autocorrelation = self.engine.get_cycle_time(tic, cycleindexguess=3, widthguess=6)
        np.testing.assert_array_equal(autocorrelation, expected)
        self.assertEqual(self.engine.cycleindex, 4)
        self.assertEqual(self.engine.config.HTcycletime, 1.0)


class TestHTTimeDomain(unittest.TestCase):
    def setUp(self):
        self.engine = UniChromCDEng.__new__(UniChromCDEng)
        self.engine.config = UniDecConfig()
        self.engine.config.HTanalysistime = 12
        self.engine.config.HTmaxscans = -1

    def _assert_axes(self, scans, times):
        np.testing.assert_array_equal(self.engine.scans, scans)
        fullscans = np.arange(1, len(times) + 1)
        np.testing.assert_array_equal(self.engine.fullscans, fullscans)
        np.testing.assert_array_equal(self.engine.deconscans, fullscans)
        np.testing.assert_allclose(self.engine.fulltime, times)
        np.testing.assert_allclose(self.engine.decontime, times)

    def test_prep_time_domain_interpolates_sparse_scans_with_nonuniform_times(self):
        self.engine.farray = np.array([[100, 4, 5, 1, 6], [101, 3, 1, 1, 1],
                                       [102, 2, 3, 1, 2], [103, 1, 3, 1, 2]])

        self.engine.prep_time_domain()

        self._assert_axes([1, 3, 5], [1, 1.5, 2, 4, 6])

    def test_prep_time_domain_uses_compressed_scan_count_when_times_are_missing(self):
        self.engine.config.HTmaxscans = 12
        self.engine.config.CDScanCompress = 2
        self.engine.farray = np.array([[100, 4, 1, 1, -1], [101, 3, 4, 1, -1]])

        self.engine.prep_time_domain()

        self._assert_axes([1, 4], [2, 4, 6, 8, 10, 12])

    def test_prep_time_domain_uses_observed_scan_limit_when_configured_limit_is_too_small(self):
        self.engine.config.HTmaxscans = 2
        self.engine.config.CDScanCompress = 1
        self.engine.farray = np.array([[100, 4, 1, 1, 1], [101, 3, 4, 1, 1]])

        self.engine.prep_time_domain()

        self._assert_axes([1, 4], [3, 6, 9, 12])


class TestHTScanSelection(unittest.TestCase):
    def setUp(self):
        self.engine = UniChromCDEng.__new__(UniChromCDEng)
        self.engine.config = UniDecConfig()

    def test_real_scan_events_conserve_ions_through_native_stack_and_mass_export(self):
        with TemporaryDirectory() as directory:
            source = Path(directory, "two_scans.npz")
            # Charge 3 has one occupied bin (1020 Da), in scans with other ions.
            extra = [[341, 30, 1, 1, 1], [341, 30, 2, 1, 2], [341, 30, 2, 1, 2]]
            np.savez(source, data=np.vstack((synthetic_cd_events(), extra)))
            engine = UniChromCDEng()
            require_native(Path(engine.config.UniDecPath).is_file(), "Requires native UniDec")
            engine.open_file(str(source))
            self.addCleanup(engine.importer.close)
            configure_synthetic_cd_events(engine)
            # Automatic limits include the observed high-m/z edge. All occupied
            # mass bins are interior to the integration grid.
            engine.config.minmz = engine.config.maxmz = None
            self.assertEqual(len(engine.darray), 33)
            self.assertEqual(engine.process_data(), 1)
            self.assertEqual(len(engine.farray), 33)
            engine.process_data_scans()
            np.testing.assert_array_equal(engine.fullhstack.sum(axis=2), [[10, 1], [20, 2]])
            np.testing.assert_array_equal(engine.fullhstack[:, 0, -1], [1, 2])

            engine.decon_full_stack()
            engine.transform_stacks()
            np.testing.assert_allclose(engine.mstack.sum(axis=1), [11, 22], rtol=0, atol=1e-5)
            marker = np.flatnonzero(engine.massaxis == 1020).item()
            np.testing.assert_allclose(engine.fullmstack[:, marker, 1], [1, 2], rtol=0, atol=1e-5)
            apex = np.argmax(engine.mstack, axis=1)
            np.testing.assert_allclose(engine.massaxis[apex], [1000, 1000], rtol=0, atol=1e-6)
            engine.pick_peaks()
            engine.export_params(silent=True)

            self.assertEqual(engine.pks.masses.tolist(), [1000])
            expected_area = 2 * (3 + 6 + 9 + 6 + 3)
            self.assertAlmostEqual(engine.pks.peaks[0].integral, expected_area, delta=1e-5)
            peaks = np.loadtxt(engine.config.output_file("peakparam.dat"), skiprows=1, ndmin=2)
            np.testing.assert_allclose(peaks[:, [0, 2, 4, 5]], [[1000, 2, 9, expected_area]], rtol=0, atol=1e-5)

    def test_histogram_lc_keeps_boundary_ions_and_supports_injection_time_weights(self):
        engine = self.engine
        engine.mzaxis = np.array([100, 101, 102, 103])
        engine.zaxis = np.array([1, 2, 3])
        engine.farray = np.array([[100, 7, 1, 2, 1], [101, 7, 1, 3, 1],
                                  [103, 7, 2, 5, 2], [104, 7, 2, 11, 2]])
        engine.zarray = np.array([1, 2, 3, 3])

        engine.config.CDiitflag = 0
        np.testing.assert_array_equal(engine.histogramLC(), [[1, 0, 0], [0, 1, 1]])
        engine.config.CDiitflag = 1
        np.testing.assert_array_equal(engine.histogramLC(), [[2, 0, 0], [0, 3, 5]])
        x, z = engine.farray[:2, 0], engine.zarray[:2]
        np.testing.assert_array_equal(engine.histogramLC(x, z), [[1, 0, 0], [0, 1, 0]])
        np.testing.assert_array_equal(engine.histogramLC(x, z, w=[10, 20]), [[10, 0, 0], [0, 20, 0]])

    def test_histogram_lc_counts_a_single_ion_and_returns_zeros_for_empty_scans(self):
        self.engine.topharray = np.ones((2, 3))
        self.engine.mzaxis = np.array([99.5, 100.5, 101.5, 102.5])
        self.engine.zaxis = np.array([1.5, 2.5, 3.5])
        np.testing.assert_array_equal(self.engine.histogramLC([], []), np.zeros((2, 3)))
        np.testing.assert_array_equal(self.engine.histogramLC([100], [2]), [[1, 0, 0], [0, 0, 0]])

    def test_prep_hist_builds_configured_axes_for_weighted_scans(self):
        engine = self.engine
        engine.config.CDiitflag = True
        engine.config.adductmass = 1
        engine.data = DataContainer()
        engine.farray = np.array([[100, 7, 1, 2, 1], [101, 7, 1, 3, 1], [105, 7, 2, 8, 2]])
        engine.zarray = np.array([2, 4, 4])

        engine.prep_hist(mzbins=0, zbins=2, mzrange=(100, 103), zrange=(2, 6))

        self.assertEqual(engine.config.mzbins, 1)
        self.assertEqual(engine.config.CDzbins, 2)
        np.testing.assert_array_equal(engine.mzaxis, [99.5, 100.5, 101.5, 102.5])
        np.testing.assert_array_equal(engine.zaxis, [1, 3, 5])
        np.testing.assert_array_equal(engine.mz, [100, 101, 102])
        np.testing.assert_array_equal(engine.ztab, [2, 4])
        np.testing.assert_array_equal(engine.data.ztab, engine.ztab)
        np.testing.assert_array_equal(engine.mass, [[198, 200, 202], [396, 400, 404]])
        np.testing.assert_array_equal(engine.topharray, np.zeros((2, 3)))
        np.testing.assert_array_equal(engine.histogramLC(), [[2, 0, 0], [0, 3, 0]])
        # A sliced scan without matching weights falls back to unweighted counts.
        np.testing.assert_array_equal(
            engine.histogramLC(engine.farray[:2, 0], engine.zarray[:2]), [[1, 0, 0], [0, 1, 0]],
        )

    def test_automatic_scan_histogram_keeps_maximum_mz_and_charge(self):
        engine = self.engine
        engine.data = DataContainer()
        engine.farray = np.array([[100., 0], [103., 0]])
        engine.zarray = np.array([2., 4.])
        engine.prep_hist()
        histogram = engine.histogramLC()
        self.assertEqual(histogram.sum(), 2)
        self.assertEqual(histogram[-1, -1], 1)

    def test_process_data_scans_pads_missing_scans_and_keeps_injection_weights(self):
        engine = self.engine
        config = engine.config
        config.minmz, config.maxmz = -100, -103
        config.startz, config.endz = -2, -5
        config.mzbins = config.CDzbins = 1
        config.smooth = config.smoothz = config.subbuff = config.subbufz = 0
        config.intthresh = config.reductionpercent = 0
        config.datanorm = config.CDiitflag = 1
        engine.data = DataContainer()
        engine.farray = np.array([
            [100, 7, 1, 2, 1], [101, 7, 1, 4, 1],
            [102, 8, 3, 20, 3],
            [100, 7, 4, 6, 4], [101, 7, 4, 8, 4],
        ])
        engine.zarray = np.array([2, 3, 3, 2, 3])

        engine.process_data_scans()

        expected = np.zeros((4, 2, 4))
        expected[0, 0, 0], expected[0, 1, 1] = 2, 4
        expected[2, 1, 2] = 20
        expected[3, 0, 0], expected[3, 1, 1] = 6, 8
        np.testing.assert_array_equal(engine.fulltime, [1, 2, 3, 4])
        np.testing.assert_array_equal(engine.fullhstack, expected)
        np.testing.assert_allclose(engine.topharray, expected.sum(axis=0) / 20)
        self.assertEqual(engine.fullhstack.sum(), 40)
        self.assertEqual(engine.get_tic(normalize=False)[:, 1].sum(), 40)

        # Retain the ion in each now-singleton scan and leave the missing scan empty.
        engine.farray = engine.farray[::2]
        engine.zarray = engine.zarray[::2]
        config.CDiitflag = 0
        engine.process_data_scans()
        tic = engine.get_tic(normalize=False)[:, 1]
        np.testing.assert_array_equal(tic, [1, 0, 1, 1])
        np.testing.assert_array_equal(engine.fullhstack.sum(axis=(1, 2)), tic)

    def test_raw_range_builds_missing_stack_and_includes_both_endpoints(self):
        engine = self.engine
        engine.fullhstack = None
        stack = np.array([[[1, 2], [3, 4]], [[5, 6], [7, 8]], [[9, 10], [11, 12]]])

        def build_stack():
            engine.fulltime = np.array([0.5, 1.0, 2.0])
            engine.fullhstack = stack.copy()

        with patch.object(engine, "process_data_scans", side_effect=build_stack) as process_scans, \
                patch.object(engine, "harray_process") as process_histogram:
            np.testing.assert_array_equal(engine.select_raw_range((0.5, 1.0)), [[6, 8], [10, 12]])
            np.testing.assert_array_equal(engine.select_raw_range(), [[15, 18], [21, 24]])

        process_scans.assert_called_once_with()
        self.assertEqual(process_histogram.call_count, 2)
        np.testing.assert_array_equal(engine.fullhstack, stack)

    def test_demultiplexed_range_sums_real_components_before_clipping(self):
        engine = self.engine
        engine.decontime = np.array([0.5, 1.0, 2.0])
        engine.fullhstack_ht = np.array([
            [[-4 + 8j, 1], [2, -2]],
            [[1, -2 + 9j], [3, 1]],
            [[8, 5], [-2, 4]],
        ])
        original = engine.fullhstack_ht.copy()

        with patch.object(engine, "harray_process") as process_histogram:
            np.testing.assert_array_equal(engine.select_ht_range((0.5, 1.0)), [[0, 0], [5, 0]])
            np.testing.assert_array_equal(engine.select_ht_range(), [[5, 4], [3, 3]])

        self.assertEqual(process_histogram.call_count, 2)
        np.testing.assert_array_equal(engine.fullhstack_ht, original)

    def test_extract_subdata_masks_mz_and_charge_without_changing_source(self):
        engine = self.engine
        engine.config.massbins = 1
        engine.config.masslb = 0
        engine.config.massub = 1000
        engine.config.poolflag = 0
        engine.mz = np.array([100, 101, 102, 103])
        engine.ztab = np.array([1, 2, 3])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = engine.X * engine.Y
        histogram = np.arange(1., 13.).reshape(3, 4)
        engine.harray = histogram.copy()
        engine.data = DataContainer()
        engine.transform()
        original = engine.data.data2.copy()

        selected = engine.extract_subdata((101, 102), (2, 3))
        np.testing.assert_array_equal(selected.data2, [[100, 0], [101, 16], [102, 18], [103, 0]])
        np.testing.assert_array_equal(selected.zdat, [[1, 0], [2, 13], [3, 21]])
        np.testing.assert_array_equal(selected.massdat[selected.massdat[:, 1] > 0],
                                      [[202, 6], [204, 7], [303, 10], [306, 11]])

        empty = engine.extract_subdata((104, 105), (1, 3))
        self.assertIsNot(empty, engine.data)
        self.assertFalse(np.shares_memory(empty.data2, engine.data.data2))
        np.testing.assert_array_equal(empty.data2, original)
        np.testing.assert_array_equal(engine.data.data2, original)
        np.testing.assert_array_equal(engine.harray, histogram)

    def test_extract_mass_subdata_combines_inclusive_masks_without_changing_source(self):
        engine = self.engine
        engine.config.massbins = 1
        engine.config.masslb = 0
        engine.config.massub = 1000
        engine.config.poolflag = 1
        engine.mz = np.array([100, 101, 102])
        engine.ztab = np.array([1, 2])
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = engine.X * engine.Y
        engine.harray = np.array([[1., 2., 3.], [4., 5., 6.]])
        engine.data = DataContainer()
        engine.transform()

        for charges, by_mz, by_charge in ((None, [4, 7, 3], [5, 9]), ((2, 2), [4, 5, 0], [0, 9])):
            with self.subTest(charges=charges):
                selected = engine.extract_mass_subdata((101, 202), zrange=charges)
                np.testing.assert_array_equal(selected.data2, np.column_stack((engine.mz, by_mz)))
                np.testing.assert_array_equal(selected.zdat, np.column_stack((engine.ztab, by_charge)))
                self.assertAlmostEqual(selected.massdat[:, 1].sum(), sum(by_mz))

        np.testing.assert_array_equal(engine.harray, [[1, 2, 3], [4, 5, 6]])
        np.testing.assert_array_equal(engine.data.data2[:, 1], [5, 7, 9])


class TestHTDemultiplexing(unittest.TestCase):
    def test_explicit_cycle_spaces_signed_kernel_bits_by_three_scans(self):
        engine = HTEng()
        engine.fullscans = np.arange(21)
        engine.fulltime = np.arange(21.)
        engine.config.HTtimeshift = -1
        engine.config.HTksmooth = 0
        engine.setup_ht(cycleindex=3)
        np.testing.assert_array_equal(engine.htkernel,
            [1, 0, 0, 1, 0, 0, 1, 0, 0, -1, 0, 0, 1, 0, 0, -1, 0, 0, -1, 0, 0])

    @staticmethod
    def _engine(**config):
        engine = HTEng.__new__(HTEng)
        defaults = dict(
            demultiplexmode="HT", HToutputub=0, HToutputlb=0,
            HTtimepad=0, HTksmooth=0, FTapodize=0, FTflatten=0,
        )
        defaults.update(config)
        engine.config = SimpleNamespace(**defaults)
        engine.dtype = float
        return engine

    def test_ht_delta_kernel_preserves_signal_position_and_scale(self):
        engine = self._engine()
        engine.padindex = 0
        engine.shiftindex = 0
        engine.rollindex = 0
        engine.htkernel = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        engine.fftk = fft.rfft(engine.htkernel).conj()
        data = np.arange(6.0)

        output, returned_data = engine.htdecon(data)

        np.testing.assert_allclose(output, data, atol=1e-12)
        self.assertIs(returned_data, data)

    def test_ht_smoothing_and_normalization_keep_odd_trace_length(self):
        engine = HTEng()
        engine.fullscans = np.arange(21)
        engine.fulltime = np.arange(21.)
        engine.config.HTcycleindex = 3
        engine.config.HTtimeshift = 2
        engine.config.HTksmooth = 1
        engine.setup_ht()
        self.assertEqual(engine.shiftindex, 0)
        self.assertEqual(engine.cycleindex, 3)
        self.assertEqual(len(engine.htkernel), 21)
        kernel = engine.htkernel.copy()
        engine.setup_ht(cycleindex=3)
        np.testing.assert_allclose(engine.htkernel, kernel)
        impulse = np.zeros(21)
        impulse[0] = 1
        expected = savgol_filter(gaussian_filter1d(impulse, 1), 5, 2)
        transformed, processed = engine.htdecon(impulse, gsmooth=1, sgsmooth=5, normalize=True)
        correlation = np.array([
            np.dot(np.roll(expected, -i), engine.htkernel) for i in range(len(expected))
        ])
        np.testing.assert_allclose(processed, expected)
        np.testing.assert_allclose(transformed, correlation / max(correlation), atol=1e-12)

    def test_automatic_ccs_axis_has_one_bin_per_drift_time(self):
        engine = UniChromCDEng()
        engine.dtype = float
        engine.decontime = np.arange(1., 11.)
        engine.massaxis, engine.ztab = np.array([10000.]), np.array([5.])
        engine.config.ccsbins = -1
        stack = np.arange(1., 11.).reshape(10, 1, 1)
        with patch("unidec.modules.HTEng.calc_linear_ccsconst"), \
                patch("unidec.modules.HTEng.calc_linear_ccs", side_effect=lambda m, z, dt, config: 100 * dt):
            result = engine.transform_dt_ccs_array(stack)
        np.testing.assert_allclose(engine.ccsaxis, np.arange(100, 1001, 90))
        self.assertEqual(result.sum(), stack.sum())

    def test_setup_ht_does_not_depend_on_earlier_calls(self):
        def prepare(engine, timepad):
            engine.fullscans = np.arange(1, 101)
            engine.fulltime = np.arange(100.)
            engine.config.htbit = 3
            engine.config.HTcycleindex = 10
            engine.config.HTtimeshift = 2
            engine.config.HTtimepad = timepad
            engine.setup_ht()
            return engine.padindex, engine.shiftindex, engine.rollindex, engine.htdecon(np.eye(100)[60])[0]

        used = HTEng()
        for timepad in (0, 0, 3, 0):
            with self.subTest(timepad=timepad):
                result, fresh = prepare(used, timepad), prepare(HTEng(), timepad)
                self.assertEqual(result[:3], fresh[:3])
                np.testing.assert_allclose(result[3], fresh[3])

    def test_setup_ht_builds_prefix_when_trace_has_fewer_scans_than_sequence_bits(self):
        engine = HTEng()
        engine.fullscans = np.arange(5)
        engine.fulltime = np.arange(5.)
        engine.config.HTtimeshift = -1
        engine.setup_ht()
        np.testing.assert_array_equal(engine.htkernel, [1, 1, 1, -1, 1])
        self.assertEqual(len(engine.decontime), 5)

    def test_setup_ignores_unknown_mode_and_selects_explicit_mode(self):
        engine = HTEng()
        engine.fullscans = np.arange(21)
        engine.fulltime = np.arange(21.)
        engine.config.HTtimeshift = -1
        engine.setup_demultiplex(mode="unknown")
        self.assertEqual(engine.htkernel, [])
        engine.setup_demultiplex(mode="mHT")
        self.assertEqual(engine.dtype, float)
        self.assertEqual(len(engine.htkernel), 21)

    def test_masked_ht_accepts_default_settings_and_precomputed_baseline(self):
        engine = HTEng()
        engine.fullscans = np.arange(14)
        engine.fulltime = np.arange(14.)
        engine.config.HTtimeshift = -1
        engine.config.HTwin = 2
        engine.config.HTmaskn = 1
        data = np.arange(14.)
        with patch("numpy.random.randint", return_value=np.array([1, 2])):
            output, raw = engine.run_demultiplex(data, mode="mHT")
        self.assertIs(raw, data)
        self.assertEqual(len(output), len(data))
        with patch("numpy.random.randint", return_value=0), patch.object(
                engine, "htdecon", return_value=(-np.ones(14), data)) as decon:
            output, raw = engine.masked_demultiplex_ht(data, demult=np.full(14, 8.), mode="custom")
        decon.assert_called_once()
        self.assertIs(raw, data)
        np.testing.assert_array_equal(output, np.full(14, 4.))

    def test_bgal_ht_peak_matches_single_injection_controls(self):
        """Compare the Figure 2 multiplexed TIC with separately acquired runs."""
        fixture = Path(__file__).parent / "fixtures" / "ht_sec" / "bgal_5bit_tic.u8"
        counts = np.fromfile(fixture, dtype=np.uint8).astype(float)
        self.assertEqual(counts.size, 474)
        scan_bin_minutes = 41 / 474
        engine = self._engine(htbit=5, HTtimepad=10, HTtimeshift=10,
                              HTcycleindex=-1, HTksmooth=1)
        engine.fullscans = np.arange(1, counts.size + 1)
        engine.fulltime = engine.fullscans * scan_bin_minutes
        engine.padindex = engine.shiftindex = 0

        engine.setup_demultiplex()
        output, _ = engine.run_demultiplex(counts)

        self.assertEqual(output.shape, counts.shape)
        apex = int(np.argmax(output))
        # The median single-injection apex projects to output index 110.
        # One compressed scan bin covers the measured control apex spread.
        self.assertLessEqual(abs(apex - 110), 1)
        self.assertAlmostEqual(engine.decontime[apex], 9.597744360902256,
                               delta=scan_bin_minutes)

    def test_mrs_pools_matching_cycle_positions(self):
        engine = self._engine()
        engine.fulltime = np.arange(8.0)
        engine.fullscans = np.arange(1, 9)
        engine.setup_mrs(cycleindex=2)
        data = np.arange(1.0, 9.0)

        output, returned_data = engine.mrs_decon(data)

        np.testing.assert_allclose(output, [1 + 3 + 5 + 7, 2 + 4 + 6 + 8])
        np.testing.assert_array_equal(engine.decontime, [0.0, 1.0])
        self.assertIs(returned_data, data)

    def test_mrs_resets_skipped_cycles_and_keeps_last_position_of_odd_segment(self):
        engine = HTEng()
        engine.fulltime = np.arange(15.)
        engine.fullscans = np.arange(1, 16)
        engine.config.HTtimepad = 1
        engine.setup_mrs(cycleindex=5)
        self.assertEqual(engine.ppstartindex, 5)
        engine.config.HTtimepad = -1
        engine.setup_mrs(cycleindex=5)
        self.assertEqual(engine.ppstartindex, 0)
        data = np.arange(1., 16.)
        combined = data.reshape(3, 5).sum(axis=0)
        output, _ = engine.run_demultiplex(data, mode="PP", normalize=True)
        np.testing.assert_allclose(output, combined / max(combined))
        output, _ = engine.run_demultiplex(np.zeros(15), mode="MRS", normalize=True)
        np.testing.assert_array_equal(output, np.zeros(5))

    def test_ft_smoothing_sets_small_and_large_window_fallbacks(self):
        engine = HTEng()
        data = np.arange(16.) ** 2 + (-1.) ** np.arange(16)
        for requested, expected in ((2, 4), (5, 5), (20, 10)):
            with self.subTest(requested=requested):
                engine.config.HTksmooth = requested
                transformed, processed = engine.ftdecon(data, flatten=False, apodize=0)
                direct = savgol_filter(data, expected, 3)
                np.testing.assert_allclose(processed, direct)
                np.testing.assert_allclose(transformed, np.abs(np.fft.rfft(direct)))
                self.assertEqual(engine.config.HTksmooth, expected)

    def test_padded_zero_ft_uses_drift_time_axis_for_real_and_complex_output(self):
        engine = HTEng()
        engine.fulltime = np.arange(4.) / 60
        engine.fullscans = np.arange(1, 5)
        engine.setup_ft(FTstart=0, FTend=1, nzp=4)
        self.assertEqual(len(engine.decontime), 9)
        np.testing.assert_array_equal(engine.deconscans, np.arange(1, 10))
        for complex_output in (False, True):
            with self.subTest(complex_output=complex_output):
                result, _ = engine.ftdecon(np.zeros(4), nzp=4, keepcomplex=complex_output)
                self.assertEqual(np.iscomplexobj(result), complex_output)
                np.testing.assert_array_equal(result, np.zeros(9))

    def test_protein_mix_mrs_peak_matches_ensemble_control(self):
        fixture = Path(__file__).parent / "fixtures" / "mrs" / "protein_mix_two_injections.u8.zlib"
        counts = np.frombuffer(zlib.decompress(fixture.read_bytes()), dtype=np.uint8)
        scans_per_run = 588
        self.assertEqual(counts.size, 2 * scans_per_run)

        engine = self._engine(demultiplexmode="MRS")
        engine.fullscans = np.arange(1, counts.size + 1)
        first_scan_minutes = 0.0022250317
        last_scan_minutes = 5.5025247
        scan_period_minutes = (last_scan_minutes - first_scan_minutes) / (scans_per_run - 1)
        engine.fulltime = first_scan_minutes + (engine.fullscans - 1) * scan_period_minutes

        engine.setup_demultiplex(cycleindex=scans_per_run)
        output, _ = engine.run_demultiplex(counts)

        self.assertEqual(output.shape, (scans_per_run,))
        apex = int(np.argmax(output))
        self.assertEqual(apex, 385)
        self.assertAlmostEqual(output[apex], 94.0, places=9)
        # The RAW endpoints approximate the archived time axis within 0.00017 min.
        self.assertAlmostEqual(engine.decontime[apex], 3.6098639, delta=0.00017)
        # Allow one scan interval from each of the CD-MS and ensemble acquisitions.
        self.assertAlmostEqual(engine.decontime[apex], 3.6001669,
                               delta=scan_period_minutes + 0.00809)

    def test_ft_returns_known_impulse_spectrum_and_zero_trace(self):
        engine = self._engine()
        engine.decontime = np.arange(5.0)
        impulse = np.zeros(8)
        impulse[0] = 2.0
        output, returned_data = engine.ftdecon(impulse)
        np.testing.assert_allclose(output, np.full(5, 2.0))
        np.testing.assert_array_equal(returned_data, impulse)

        zeros, _ = engine.ftdecon(np.zeros(8))
        np.testing.assert_array_equal(zeros, np.zeros(5))

    def test_ft_padding_apodizes_impulse_and_keeps_complex_bin_phase(self):
        engine = self._engine()
        impulse = np.array([0., 2., 0., 0.])
        output, trace = engine.ftdecon(impulse, apodize=0, nzp=2, keepcomplex=True)

        amplitude = 1 - np.cos(10 * np.pi / 7)
        expected = amplitude * np.exp(-2j * np.pi * np.arange(5) / 8)
        self.assertEqual(engine.config.FTapodize, 1)
        np.testing.assert_allclose(output, expected, atol=1e-12)
        np.testing.assert_allclose(trace, [0, amplitude, 0, 0])
        np.testing.assert_array_equal(impulse, [0, 2, 0, 0])

    def test_ft_flatten_removes_linear_trend(self):
        engine = self._engine()
        data = 2 * np.arange(20.) + 3
        output, trace = engine.ftdecon(data, flatten=1, nzp=0)
        np.testing.assert_allclose(trace, 0, atol=1e-10)
        np.testing.assert_allclose(output, 0, atol=1e-10)

    def test_setup_ft_constructs_frequency_derived_time_axis(self):
        engine = self._engine()
        engine.fulltime = np.array([0.0, 1 / 60, 2 / 60, 3 / 60])
        engine.fullscans = np.arange(4)
        engine.setup_ft(FTstart=0.0, FTend=1.0, nzp=0)
        np.testing.assert_allclose(engine.decontime, [0.0, 750.0, 1500.0])
        np.testing.assert_array_equal(engine.deconscans, [0, 1, 2])

    def test_gdh_ft_peak_matches_reviewed_4kv_drift_time(self):
        fixture = Path(__file__).parent / "fixtures" / "ft_im" / "gdh_32plus_counts.u8.zlib"
        counts = np.frombuffer(zlib.decompress(fixture.read_bytes()), dtype=np.uint8)
        self.assertEqual(counts.size, 166)
        step_hz = 3
        start_hz = 5
        engine = self._engine(demultiplexmode="FT", FTstart=start_hz,
                              FTend=start_hz + counts.size * step_hz,
                              HTtimepad=1, FTapodize=1, FTflatten=1)
        engine.fullscans = np.arange(1, counts.size + 1)
        engine.fulltime = engine.fullscans * (15 * 0.016044)

        engine.setup_demultiplex()
        output, _ = engine.run_demultiplex(counts)

        self.assertEqual(output.shape, (129,))
        apex = int(np.argmax(output))
        self.assertEqual(apex, 76)  # Direct Fourier sum of the measured trace.
        # Figure 2's 128.5 nm^2 apex corresponds to 98.23 ms at 4 kV.
        native_bin_ms = 1000 / (counts.size * step_hz)
        self.assertAlmostEqual(engine.decontime[apex], 98.23, delta=native_bin_ms)

    def test_absorption_ft_removes_dominant_tone_phase(self):
        """A cosine at bin 6 has DFT coefficient N*A/2 times exp(i*phase)."""
        n = 32
        sample = np.arange(n)
        for phase in (0.0, np.pi / 3, -np.pi / 2):
            for keepcomplex in (False, True):
                with self.subTest(phase=phase, keepcomplex=keepcomplex):
                    engine = self._engine()
                    data = (3 * np.cos(2 * np.pi * 6 * sample / n + phase)
                            + np.cos(2 * np.pi * 9 * sample / n + np.pi / 6))
                    original = data.copy()
                    expected = np.zeros(n // 2 + 1, dtype=complex)
                    expected[6] = 48.0
                    expected[9] = 16 * np.exp(1j * (np.pi / 6 - phase))

                    output, returned_data = engine.run_demultiplex(
                        data, mode="aFT", chop=False, keepcomplex=keepcomplex
                    )

                    if not keepcomplex:
                        expected = expected.real
                    np.testing.assert_allclose(output, expected, atol=1e-12)
                    np.testing.assert_array_equal(returned_data, original)
                    np.testing.assert_array_equal(data, original)

    def test_absorption_ft_normalization_and_magnitude_have_analytic_amplitudes(self):
        """Phase rotation affects absorption, while magnitude retains both amplitudes."""
        sample = np.arange(32)
        data = (3 * np.cos(2 * np.pi * 6 * sample / 32 + np.pi / 2)
                + np.cos(2 * np.pi * 9 * sample / 32))
        engine = self._engine()
        absorption, _ = engine.ftdecon(data, aFT=True, normalize=True)
        magnitude, _ = engine.ftdecon(data, normalize=True)
        expected_absorption = np.zeros(17)
        expected_absorption[6] = 1.0
        expected_magnitude = expected_absorption.copy()
        expected_magnitude[9] = 1 / 3
        np.testing.assert_allclose(absorption, expected_absorption, atol=1e-12)
        np.testing.assert_allclose(magnitude, expected_magnitude, atol=1e-12)

    def test_masked_ht_matches_direct_circular_correlations(self):
        """Prescribed masks remove known bits; direct dot products supply the oracle."""
        # The 3-bit sequence 1110100 is sampled once every two scans. Each
        # masked bit contributes zero rather than its original +1/-1 weight.
        signed = np.array([1.0, 1.0, 1.0, -1.0, 1.0, -1.0, -1.0])
        data = np.array([2.1, 0.3, 1.7, 4.6, 0.2, 3.9, 1.3, 0.1,
                         5.7, 2.2, 0.8, 1.4, 3.6, 0.4])

        def correlate(mask):
            kernel = np.zeros(14)
            weights = signed.copy()
            weights[list(mask)] = 0
            # These masks preserve the first positive bit, so the kernel
            # origin is unchanged and padding/shift conventions are irrelevant.
            kernel[::2] = weights
            return np.array([sum(data[(i + j) % 14] * kernel[j] for j in range(14))
                             for i in range(14)])

        cases = (
            ("rand", [np.array([1, 3]), np.array([6, 2])], ((1, 3), (6, 2))),
            ("con", [5, 2], ((5, 6), (2, 3))),
            ("alt", [1, 2], ((1, 3), (2, 4))),
        )
        for mode, draws, masks in cases:
            with self.subTest(mode=mode):
                engine = self._engine(htbit=3, HTtimeshift=-1, HTcycleindex=0)
                engine.fulltime = np.arange(14.0)
                engine.fullscans = np.arange(14)
                engine.padindex = engine.shiftindex = 0
                baseline = correlate(())
                # Keep sign decisions away from zero, where FFT roundoff can
                # change a strict-negative classification.
                for mask in masks:
                    self.assertGreater(np.min(np.abs(correlate(mask))), 0.01)
                negative_counts = sum((correlate(mask) < 0).astype(int) for mask in masks)
                expected = baseline / (1 + negative_counts)

                with patch("numpy.random.randint", side_effect=draws) as random_draw:
                    output, returned_data = engine.masked_demultiplex_ht(data, win=2, n=2, mode=mode)

                self.assertEqual(random_draw.call_count, 2)
                np.testing.assert_allclose(output, expected, atol=1e-12)
                np.testing.assert_array_equal(returned_data, data)

    def test_masked_ht_uses_literal_negative_classification(self):
        """Exact zero is neutral, but every representable negative increments the divisor."""
        engine = self._engine(htbit=3, HTtimeshift=-1, HTcycleindex=0)
        engine.fulltime = np.arange(4.0)
        engine.fullscans = np.arange(4)
        tiny_negative = np.nextafter(0.0, -1.0)
        transforms = (
            (np.full(4, 8.0), np.arange(4.0)),
            (np.array([0.0, tiny_negative, 0.0, -1.0]), np.arange(4.0)),
            (np.array([0.0, 0.0, tiny_negative, 1.0]), np.arange(4.0)),
        )

        with patch("numpy.random.randint", return_value=0), \
                patch.object(engine, "setup_ht"), patch.object(
                    engine, "htdecon", side_effect=transforms):
            output, returned_data = engine.masked_demultiplex_ht(
                np.arange(4.0), win=0, n=2, mode="con")

        np.testing.assert_array_equal(output, [8.0, 4.0, 4.0, 4.0])
        np.testing.assert_array_equal(returned_data, np.arange(4.0))

    def test_masked_ht_wraparound_selects_circular_sequence_positions(self):
        """Consecutive and alternating windows wrap on the seven-bit sequence."""
        original = np.array([1, 1, 1, 0, 1, 0, 0])
        cases = (
            ("con", 5, 3, (5, 6, 0)),
            ("alt", 6, 2, (6, 1)),
        )
        for mode, start, win, masked_indexes in cases:
            with self.subTest(mode=mode):
                engine = self._engine(htbit=3, HTtimeshift=-1, HTcycleindex=0)
                engine.fulltime = np.arange(7.0)
                engine.fullscans = np.arange(7)
                sequences = []

                def record_sequence(seq):
                    sequences.append(np.asarray(seq).copy())

                with patch("numpy.random.randint", return_value=start), \
                        patch.object(engine, "setup_ht", side_effect=record_sequence), \
                        patch.object(engine, "htdecon", return_value=(np.ones(7), np.ones(7))):
                    engine.masked_demultiplex_ht(np.ones(7), win=win, n=1, mode=mode)

                expected = original.copy()
                expected[list(masked_indexes)] = -1
                np.testing.assert_array_equal(sequences, [original, expected])

    def test_ht_padding_shift_and_masked_kernel_origin_match_direct_correlation(self):
        """Padding and a masked first bit preserve the explicitly shifted time origin."""
        engine = self._engine(
            htbit=3, HTtimeshift=1.0, HTcycleindex=0, HTtimepad=2.0,
        )
        engine.fulltime = np.arange(14.0)
        engine.fullscans = np.arange(14)
        engine.padindex = engine.shiftindex = 0
        engine.setup_ht(seq=np.array([-1, 1, 1, 0, 1, 0, 0]))
        data = np.array([0.2, 1.1, 0.4, 2.3, 1.7, 0.8, 3.2,
                         0.6, 1.4, 2.8, 0.1, 1.9, 0.7, 2.1])

        output, returned_data = engine.htdecon(data)

        segment = data[1:13]
        direct = np.array([
            sum(segment[(i + j) % len(segment)] * engine.htkernel[j]
                for j in range(len(segment)))
            for i in range(len(segment))
        ])
        expected = np.roll(np.concatenate((np.zeros(2), direct)), -3)
        self.assertEqual(engine.padindex, 2)
        self.assertEqual(engine.shiftindex, 1)
        self.assertEqual(engine.kernelroll, -1)
        self.assertEqual(engine.rollindex, -3)
        np.testing.assert_allclose(output, expected, atol=1e-12)
        self.assertIs(returned_data, data)

    def test_run_demultiplex_chops_time_axis_and_unknown_mode_is_identity(self):
        engine = self._engine(HToutputlb=1.5, HToutputub=4.5)
        engine.decontime = np.arange(6.0)
        engine.deconscans = np.arange(6)
        data = np.arange(6.0)
        output, returned_data = engine.run_demultiplex(data, mode="unknown", chop=True)
        np.testing.assert_array_equal(output, [2.0, 3.0, 4.0])
        np.testing.assert_array_equal(engine.decontime, [2.0, 3.0, 4.0])
        np.testing.assert_array_equal(engine.deconscans, [2, 3, 4])
        self.assertIs(returned_data, data)


if __name__ == "__main__":
    unittest.main()
