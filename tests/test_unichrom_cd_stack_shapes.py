import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch

import numpy as np
from scipy.signal import savgol_filter

from unidec.modules.CDEng import UniDecCD
from unidec.modules.HTEng import UniChromCDEng
from unidec.modules import IM_functions


class TestUniChromCDStackShapes(unittest.TestCase):
    @staticmethod
    def _engine(grid_shape=(3, 4), stack_shape=None):
        engine = UniChromCDEng.__new__(UniChromCDEng)
        engine.config = SimpleNamespace(adductmass=1.007276467)
        engine.ztab = np.arange(grid_shape[0], dtype=float) + 1
        engine.mz = np.arange(grid_shape[1], dtype=float) + 100
        engine.fulltime = np.array([0.0, 1.0])
        engine.fullscans = np.array([1, 2])
        if stack_shape is None:
            stack_shape = (2,) + grid_shape
        engine.fullhstack = np.zeros(stack_shape)
        engine.topharray = np.zeros(grid_shape)
        engine.X, engine.Y = np.meshgrid(engine.mz, engine.ztab, indexing="xy")
        engine.mass = (engine.X - engine.config.adductmass) * engine.Y
        return engine

    def test_rebuilds_transposed_derived_coordinate_grids(self):
        engine = self._engine(grid_shape=(3, 4))
        engine.X = engine.X.T
        engine.Y = engine.Y.T
        engine.mass = engine.mass.T
        engine.process_data_scans = Mock()

        stack = engine._ensure_full_histogram_stack()

        self.assertIs(stack, engine.fullhstack)
        self.assertEqual(engine.mass.shape, (3, 4))
        np.testing.assert_allclose(engine.mass, (engine.X - engine.config.adductmass) * engine.Y)
        engine.process_data_scans.assert_not_called()

    def test_rebuilds_cached_stack_when_spatial_axes_are_transposed(self):
        engine = self._engine(grid_shape=(3, 4), stack_shape=(2, 4, 3))

        def rebuild():
            engine.fullhstack = np.zeros((2, 3, 4))

        engine.process_data_scans = Mock(side_effect=rebuild)

        stack = engine._ensure_full_histogram_stack()

        self.assertEqual(stack.shape, (2, 3, 4))
        engine.process_data_scans.assert_called_once_with()

    def test_rejects_external_stack_with_wrong_spatial_shape(self):
        engine = self._engine(grid_shape=(3, 4))

        with self.assertRaisesRegex(ValueError, "charge/m/z shape must be"):
            engine._validate_histogram_stack(np.zeros((2, 4, 3)), name="Demultiplexed histogram stack")

    def test_rebuild_failure_reports_each_missing_stack_invariant(self):
        for attr, value, diagnostic in (
            ("fullhstack", None, "full histogram stack has not been built"),
            ("fulltime", None, "time or scan axis has not been built"),
            ("mz", None, "m/z or charge axis has not been built"),
            ("fullscans", np.array([1]), "scan/time lengths differ"),
            ("topharray", np.ones((4, 3)), "summed histogram shape"),
        ):
            with self.subTest(attr=attr):
                engine = self._engine()
                setattr(engine, attr, value)
                engine.process_data_scans = Mock()
                with self.assertRaisesRegex(ValueError, diagnostic):
                    engine._ensure_full_histogram_stack()
                engine.process_data_scans.assert_called_once_with()

    def test_stack_validation_requires_dimensions_and_defined_axes(self):
        engine = self._engine()
        with self.assertRaisesRegex(ValueError, "three-dimensional"):
            engine._validate_histogram_stack(np.zeros((2, 3)))
        engine.ztab = None
        with self.assertRaisesRegex(ValueError, "before m/z and charge axes are defined"):
            engine._validate_histogram_stack(engine.fullhstack)
        with self.assertRaisesRegex(ValueError, "before m/z and charge axes are defined"):
            engine._rebuild_histogram_coordinate_grids()

    def test_bpc_rejects_mismatched_axis_and_normalizes_zero_signal(self):
        engine = self._engine()
        with self.assertRaisesRegex(ValueError, "axis must have the same length"):
            engine.get_bpc(chromaxis=[0])
        np.testing.assert_array_equal(engine.get_bpc(), [[0, 0], [1, 0]])

    def test_transform_stacks_rebuilds_stale_cached_stack(self):
        engine = self._engine(grid_shape=(3, 4), stack_shape=(2, 3, 9))
        engine.massaxis = np.arange(5, dtype=float)
        engine.fullhstack_ht = None
        engine.config.poolflag = 0
        engine.config.datanorm = 0

        def rebuild():
            engine.fullhstack = np.zeros((2, 3, 4))

        engine.process_data_scans = Mock(side_effect=rebuild)
        engine.transform_array = Mock(return_value=(np.zeros((2, 5)), np.zeros((2, 5, 3))))

        engine.transform_stacks()

        engine.process_data_scans.assert_called_once_with()
        self.assertIs(engine.transform_array.call_args.args[0], engine.fullhstack)

    def test_tic_rebuilds_processed_stack_when_histogram_filtering_is_enabled(self):
        for intthresh, reductionpercent in ((1, 0), (0, 50)):
            with self.subTest(intthresh=intthresh, reductionpercent=reductionpercent):
                engine = self._engine(grid_shape=(2, 2))
                engine.config.intthresh = intthresh
                engine.config.reductionpercent = reductionpercent
                engine.config.datanorm = 0
                engine.fullhstack = np.array([
                    [[1.0, 0.0], [2.0, 0.0]],
                    [[0.0, 3.0], [0.0, 4.0]],
                ])
                engine.process_data_scans = Mock()

                tic = engine.get_tic(normalize=engine.config.datanorm)

                engine.process_data_scans.assert_called_once_with()
                np.testing.assert_array_equal(tic, [[0.0, 3.0], [1.0, 7.0]])
                np.testing.assert_array_equal(engine.fulltic, [3.0, 7.0])

    def test_bpc_sums_charge_then_selects_base_mz_peak(self):
        engine = self._engine(grid_shape=(2, 3))
        engine.config.datanorm = 0
        engine.fullhstack = np.array([
            [[1.0, 4.0, 2.0], [5.0, 3.0, 1.0]],
            [[2.0, 1.0, 6.0], [3.0, 7.0, 2.0]],
        ])

        bpc = engine.get_bpc(normalize=0)

        np.testing.assert_array_equal(bpc, [[0.0, 7.0], [1.0, 8.0]])

    def test_bpc_uses_requested_axis_and_normalizes_safely(self):
        engine = self._engine(grid_shape=(1, 2))
        stack = np.array([[[0.0, 0.0]], [[2.0, 4.0]]])

        bpc = engine.get_bpc(stack, chromaxis=np.array([10.0, 20.0]), normalize=1)

        np.testing.assert_array_equal(bpc, [[10.0, 0.0], [20.0, 1.0]])

    def test_bpc_uses_magnitude_for_complex_demultiplexed_data(self):
        engine = self._engine(grid_shape=(1, 2))
        stack = np.array([[[3.0 + 4.0j, 2.0 + 0.0j]]])

        bpc = engine.get_bpc(stack, chromaxis=np.array([10.0]), normalize=0)

        np.testing.assert_array_equal(bpc, [[10.0, 5.0]])

    def test_mrs_demultiplexes_full_stack_across_batches(self):
        self._check_full_stack_peak_pooling("MRS")

    def test_pp_demultiplexes_full_stack_across_batches(self):
        self._check_full_stack_peak_pooling("PP")

    def test_batched_peak_pooling_preserves_odd_cycle_and_detects_stale_axis(self):
        engine = self._engine(grid_shape=(1, 2), stack_shape=(5, 1, 2))
        engine.fulltime = np.arange(5.)
        engine.fullscans = np.arange(1, 6)
        engine.fullhstack[:, 0, 0] = np.arange(1, 6)
        engine.topharray = engine.fullhstack.sum(axis=0)
        engine.config.demultiplexmode = "MRS"
        engine.config.intthresh = engine.config.HTtimepad = engine.config.datanorm = 0
        engine.config.HToutputlb = engine.config.HToutputub = 0
        engine.cycleindex = 5
        engine.get_cycle_time = Mock()
        tic, raw = engine.run_all_ht()
        np.testing.assert_allclose(tic[:, 1], np.arange(1, 6))
        np.testing.assert_allclose(raw, np.arange(1, 6))
        engine.decontime = engine.decontime[:4]
        engine.fullhstack_ht = engine.fullhstack_ht[:4]
        with self.assertRaisesRegex(ValueError, "Batched MRS output and demultiplexed time domain"):
            engine._run_all_mrs_batched()

    def test_normalized_histogram_keeps_every_trace_above_the_count_threshold(self):
        self._check_full_stack_peak_pooling("MRS", datanorm=1)

    def test_hadamard_stack_survives_threshold_with_normalized_histogram(self):
        engine = self._engine(grid_shape=(1, 2), stack_shape=(5, 1, 2))
        engine.config.demultiplexmode = "HT"
        engine.config.intthresh = 5
        engine.config.datanorm = 1
        engine.dtype = float
        engine.fulltime = np.arange(5.)
        engine.decontime = engine.fulltime
        engine.fullscans = np.arange(1, 6)
        engine.setup_demultiplex = Mock()
        engine._trim_demultiplexed = lambda stack: stack
        engine.fullhstack[:, 0, 0] = np.arange(1, 6)
        engine.topharray = np.array([[1., 0.]])
        engine.run_demultiplex = Mock(side_effect=lambda trace, **kwargs: (trace, trace))

        engine.run_all_ht()

        engine.run_demultiplex.assert_called_once()
        np.testing.assert_array_equal(engine.fullhstack_ht[:, 0], np.column_stack((np.arange(1, 6), np.zeros(5))))

    def _check_full_stack_peak_pooling(self, mode, datanorm=0):
        engine = self._engine(grid_shape=(5, 7), stack_shape=(9, 5, 7))
        engine.config.demultiplexmode = mode
        engine.config.intthresh = 5
        engine.config.HTtimepad = 1
        engine.config.HToutputlb = engine.config.HToutputub = 0
        engine.config.datanorm = datanorm
        engine.fulltime = np.arange(9) / 60
        engine.fullscans = np.arange(1, 10)
        # Fix the two-scan cycle so the test exercises pooling independently of
        # cycle detection. The real MRS setup still builds the pooling kernel.
        engine.cycleindex = 2
        engine.get_cycle_time = Mock()

        # With two inactive bins mixed into the grid, 33 distinct active traces
        # span the default 32-trace batch and the final one-trace batch.
        active_bins = np.ones((5, 7), dtype=bool)
        active_bins[0, 1] = active_bins[3, 4] = False
        bin_weights = np.zeros((5, 7))
        bin_weights[active_bins] = np.arange(1, 34)
        scan_weights = np.arange(1, 10)
        engine.fullhstack[:] = scan_weights[:, None, None] * bin_weights
        # process_data_scans removes bins at or below the threshold, then may scale the summed histogram to one.
        engine.topharray = engine.fullhstack.sum(axis=0)
        if datanorm:
            engine.topharray /= engine.topharray.max()

        tic, processed_tic = engine.run_all_ht()

        # Pool matching positions after skipping the first cycle and dropping
        # the incomplete final cycle: 3 + 5 + 7 and 4 + 6 + 8.
        np.testing.assert_allclose(
            engine.fullhstack_ht, [15 * bin_weights, 18 * bin_weights], atol=1e-12
        )
        np.testing.assert_array_equal(engine.fullhstack_ht[:, ~active_bins], 0)
        np.testing.assert_array_equal(engine.decontime, [0, 1 / 60])
        np.testing.assert_array_equal(engine.deconscans, [1, 2])
        np.testing.assert_array_equal(tic[:, 0], engine.decontime)
        total_weight = sum(range(1, 34))
        if datanorm:
            np.testing.assert_allclose(tic[:, 1], [15 / 18, 1])
            np.testing.assert_allclose(processed_tic, scan_weights / 9)
        else:
            np.testing.assert_allclose(tic[:, 1], [15 * total_weight, 18 * total_weight])
            np.testing.assert_array_equal(processed_tic, scan_weights * total_weight)

    def test_histogram_filters_use_the_summed_stack(self):
        input_stack = np.array([
            [[1.0, 2.0], [9.0, 1.0]],
            [[2.0, 4.0], [1.0, 7.0]],
        ])
        filtered_stack = np.array([
            [[0.0, 2.0], [9.0, 1.0]],
            [[0.0, 4.0], [1.0, 7.0]],
        ])
        for intthresh, reductionpercent, smoothz, subbufz in ((5, 0, 0, 0), (0, 25, 0, 0), (0, 0, 0.7, 1)):
            with self.subTest(intthresh=intthresh, reductionpercent=reductionpercent, smoothz=smoothz, subbufz=subbufz):
                engine = self._engine(grid_shape=(2, 2))
                engine.config.CDiitflag = True
                engine.config.mzbins = 1
                engine.config.CDzbins = 1
                engine.config.smooth = 0
                engine.config.smoothz = smoothz
                engine.config.smoothdt = 4
                engine.config.intthresh = intthresh
                engine.config.reductionpercent = reductionpercent
                engine.config.subbuff = 0
                engine.config.subbufz = subbufz
                engine.config.subbufdt = 3
                engine.config.datanorm = 0
                engine.scans = np.array([1, 2])
                engine.mzaxis = np.array([0.0, 1.0, 2.0])
                engine.zaxis = np.array([0.0, 1.0, 2.0])
                engine.farray = np.array([
                    [mz + 0.5, 0, scan + 1, input_stack[scan, z, mz]]
                    for scan in range(2) for z in range(2) for mz in range(2)
                ])
                engine.zarray = np.tile([0.5, 0.5, 1.5, 1.5], 2)
                engine.clear_arrays = Mock()
                engine.prep_time_domain = Mock()
                engine.prep_hist = Mock()
                engine.hist_filter_smash = Mock(side_effect=lambda hstack: hstack)

                engine.process_data_scans(transform=False)

                expected_stack = filtered_stack
                if smoothz:
                    legacy = SimpleNamespace(subbuff=0, subbufdt=subbufz)
                    expected_stack = np.array([
                        IM_functions.subtract_complex_2d(IM_functions.smooth_2d(frame, smoothz, 0).T, legacy).T
                        for frame in input_stack
                    ])
                np.testing.assert_array_equal(engine.fullhstack, expected_stack)
                np.testing.assert_array_equal(engine.topharray, np.sum(expected_stack, axis=0))


class TestUniChromCDTraceExtraction(unittest.TestCase):
    def setUp(self):
        engine = UniChromCDEng.__new__(UniChromCDEng)
        engine.config = SimpleNamespace(
            adductmass=1.0, poolflag=0, datanorm=0, intthresh=0,
            demultiplexmode="FT", FTstart=0.0, FTend=1.0, FTsmooth=0,
            FTapodize=0, FTflatten=0, HTtimepad=0, HTksmooth=0,
            HToutputlb=0, HToutputub=0,
            gasmass=4.0, temp=0.0, pressure=760.0, driftlength=1.0,
            volt=1000.0, tnaught=0.0, ccsbins=14.0,
        )
        engine.mz = np.array([51.0, 101.0, 201.0])
        engine.ztab = np.array([1.0, 2.0])
        engine.massaxis = np.array([50.0, 100.0, 200.0, 400.0])
        engine.fullscans = np.arange(1, 5)
        engine.fulltime = np.arange(4) / 60
        engine.X = engine.Y = engine.mass = None
        engine.stackoutdated = False
        engine.clear_arrays()
        # Each frame has charge rows and m/z columns. Masses 100 and 200
        # each appear at two different m/z and charge combinations.
        engine.fullhstack = np.array([
            [[0.0, 1.0, 0.0], [3.0, 2.0, 1.0]],
            [[0.0, 2.0, 1.0], [0.0, 0.0, 1.0]],
            [[0.0, 3.0, 0.0], [1.0, 0.0, 0.0]],
            [[0.0, 4.0, 1.0], [0.0, 0.0, 0.0]],
        ])
        engine.topharray = engine.fullhstack.sum(axis=0)
        self.engine = engine

    def test_mass_eic_sums_charge_states_and_honors_inclusive_bounds(self):
        self.engine.transform_stacks()

        # The two mass-100 traces are [1, 2, 3, 4] and [3, 0, 1, 0].
        for massrange, zrange, expected in (
            ((100, 100), None, [4, 2, 4, 4]),
            ((100, 200), (1, 2), [6, 3, 4, 5]),
            ((100, 100), (2, 2), [3, 0, 1, 0]),
            ((101, 199), None, [0, 0, 0, 0]),
            ((100, 100), (3, 3), [0, 0, 0, 0]),
        ):
            with self.subTest(massrange=massrange, zrange=zrange):
                trace = self.engine.get_mass_eic(massrange, zrange)
                np.testing.assert_array_equal(trace[:, 0], np.arange(4) / 60)
                np.testing.assert_array_equal(trace[:, 1], expected)

    def test_demultiplexed_eics_use_fourier_amplitudes_and_drift_time(self):
        demultiplexed, raw = self.engine.eic_ht((101, 101), (1, 1), normalize=False)

        # The 4-point DFT of [1, 2, 3, 4] has coefficients 10, -2+2j, -2.
        # One-second sampling gives frequencies 0, 1/4, 1/2 Hz. The 1 Hz
        # sweep spans three seconds, giving drift-time bins 0, 750, 1500 ms.
        np.testing.assert_array_equal(raw[:, 0], np.arange(4) / 60)
        np.testing.assert_array_equal(raw[:, 1], [1, 2, 3, 4])
        np.testing.assert_allclose(demultiplexed[:, 0], [0, 750, 1500])
        np.testing.assert_allclose(demultiplexed[:, 1], [10, np.sqrt(8), 2])

        self.engine.run_all_ht()
        self.engine.transform_stacks()
        mass_trace = self.engine.get_mass_eic((100, 100), ht=True)

        # The second mass-100 trace has coefficients 4, 2, 4. The mass
        # EIC sums complex coefficients across charge states.
        np.testing.assert_allclose(mass_trace[:, 0], [0, 750, 1500])
        np.testing.assert_allclose(mass_trace[:, 1], [14, 2j, 2])

    def test_trimmed_stack_keeps_time_and_scan_axes_in_sync(self):
        engine = self.engine
        original = engine.fullhstack.copy()
        engine.run_all_ht()
        full = engine.fullhstack_ht.copy()
        engine.config.HToutputlb = 100
        engine.config.HToutputub = 750
        engine.config.datanorm = 1
        tic, raw = engine.run_all_ht()
        np.testing.assert_array_equal(engine.decontime, [750])
        np.testing.assert_array_equal(engine.deconscans, [2])
        np.testing.assert_allclose(engine.fullhstack_ht, full[1:2])
        np.testing.assert_allclose(tic, [[750, 1]])
        np.testing.assert_allclose(raw, original.sum(axis=(1, 2)) / 7)

        engine.config.HToutputub = 2000
        engine.run_all_ht()
        np.testing.assert_allclose(engine.fullhstack_ht, full[1:])
        np.testing.assert_array_equal(engine.decontime, [750, 1500])
        np.testing.assert_array_equal(engine.deconscans, [2, 3])

        engine.config.HToutputlb = 2000
        tic, _ = engine.run_all_ht()
        self.assertEqual(tic.shape, (0, 2))
        self.assertEqual(engine.fullhstack_ht.shape, (0, 2, 3))
        self.assertEqual(len(engine.deconscans), 0)

    def test_tic_uses_feature_counts_by_default_and_normalizes_demultiplexed_trace(self):
        engine = self.engine
        engine.config.CDiitflag = False
        engine.config.datanorm = 1
        engine.config.HTmaxscans = -1
        engine.config.HTanalysistime = engine.fulltime[-1]
        engine.config.reductionpercent = 0
        scan = np.repeat(np.arange(4), [1, 2, 3, 4])
        engine.farray = np.column_stack((np.full(len(scan), 101), np.ones(len(scan)),
                                         engine.fullscans[scan], np.full(len(scan), 10), engine.fulltime[scan]))
        np.testing.assert_allclose(engine.get_tic()[:, 1], [0.25, 0.5, 0.75, 1])
        np.testing.assert_allclose(engine.get_tic(engine.farray[:3], normalize=False)[:, 1], [1, 2, 0, 0])
        output = engine.tic_ht(normalize=False)
        np.testing.assert_allclose(output[:, 1], [1, np.sqrt(8) / 10, 0.2])
        np.testing.assert_allclose(engine.fulltic, [0.25, 0.5, 0.75, 1])
        engine.config.datanorm = 0
        output = engine.tic_ht(normalize=False)
        np.testing.assert_allclose(output[:, 1], [10, np.sqrt(8), 2])

    def test_tic_and_eic_reject_unaligned_demultiplexed_output(self):
        engine = self.engine
        engine.config.datanorm = 0
        engine.config.reductionpercent = 0
        engine.get_tic = Mock(side_effect=lambda **kwargs: setattr(engine, "fulltic", np.ones(4)))
        engine.run_demultiplex = Mock(return_value=(np.ones(2), np.ones(4)))
        with self.assertRaisesRegex(ValueError, "Length of HT output does not match"):
            engine.tic_ht()
        with self.assertRaisesRegex(ValueError, "Length of HT output does not match"):
            engine.eic_ht((101, 101), (1, 1))

    def test_swoop_eic_demultiplexes_selected_charge_traces_and_falls_back_to_events(self):
        engine = self.engine
        engine.config.CDiitflag = True
        engine.harray = engine.topharray
        scan, charge, mz = np.nonzero(engine.fullhstack)
        engine.farray = np.column_stack((engine.mz[mz], np.zeros(len(scan)), engine.fullscans[scan],
                                         engine.fullhstack[scan, charge, mz]))
        engine.zarray = engine.ztab[charge]
        sarray = (51, 2, 0, 1)
        with self.assertRaisesRegex(ValueError, "Invalid mode for get_eic"):
            engine.get_eic((51, 51), (2, 2), mode="invalid")
        self.assertIsNone(engine.get_swoop_eic(sarray, mode="invalid"))

        output, raw = engine.eic_ht((0, 0), (0, 0), sarray=sarray, normalize=False)
        np.testing.assert_allclose(raw[:, 1], [4, 2, 4, 4])
        np.testing.assert_allclose(output[:, 1], np.abs(np.fft.rfft(raw[:, 1])))
        np.testing.assert_allclose(engine.create_chrom_from_hstack(engine.fullhstack)[:, 1], [1, 4/7, 4/7, 5/7])
        engine.fullhstack = None
        np.testing.assert_allclose(engine.get_swoop_eic(sarray)[:, 1], [1, 0.5, 1, 1])
        np.testing.assert_allclose(engine.get_eic((51, 51), (2, 2))[:, 1], [1, 0, 1/3, 0])

    def test_swoop_and_empty_mass_selection_keep_source_data(self):
        engine = self.engine
        engine._rebuild_histogram_coordinate_grids()
        engine.harray = engine.topharray.copy()
        engine.data = SimpleNamespace(massdat=np.array([[100., 7.]]))
        engine.transform = Mock(side_effect=lambda selected, data: data)

        selected = engine.extract_swoop_subdata((51, 2, 0, 1))
        np.testing.assert_array_equal(engine.transform.call_args.args[0], [[0, 10, 0], [4, 0, 0]])
        self.assertIsNot(selected, engine.data)
        engine.transform.reset_mock()
        engine.extract_swoop_subdata((51, 50, 0, 1))
        empty = engine.extract_mass_subdata((1000, 2000))
        engine.transform.assert_not_called()
        np.testing.assert_array_equal(empty.massdat, engine.data.massdat)
        self.assertIsNot(empty.massdat, engine.data.massdat)

    def test_mass_transform_initializes_missing_mass_axis(self):
        engine = self.engine
        masses = engine.massaxis
        engine.massaxis = None
        with patch.object(engine, "process_data", side_effect=lambda **kwargs: setattr(engine, "massaxis", masses)) as process:
            engine.transform_stacks()
        process.assert_called_once_with(transform=True)
        np.testing.assert_allclose(engine.mass_tic[:, 1], [7, 4, 4, 5])

    def test_mass_stack_normalizes_tics_and_preserves_complex_mass_eics(self):
        engine = self.engine
        engine.config.poolflag = 1
        engine.run_all_ht()
        engine.config.datanorm = 1
        engine.transform_stacks()

        # Mass 100 has separate traces at charges 1 and 2. The raw mass
        # stack shares the TIC normalization, while the charge-resolved
        # stack and demultiplexed mass EIC keep their original scale.
        np.testing.assert_allclose(engine.mass_tic, np.column_stack((engine.fulltime, [1, 4 / 7, 4 / 7, 5 / 7])))
        mass_index = 1
        np.testing.assert_allclose(engine.mstack[:, mass_index], np.array([4, 2, 4, 4]) / 7)
        np.testing.assert_array_equal(engine.fullmstack[:, mass_index], [[1, 3], [2, 0], [3, 1], [4, 0]])
        np.testing.assert_allclose(engine.mass_tic_ht, [[0, 1], [750, 3 / 20], [1500, 2 / 20]])
        np.testing.assert_allclose(engine.get_mass_eic((100, 100), ht=True), [[0, 14], [750, 2j], [1500, 2]])

    def test_ccs_eic_bins_drift_times_and_combines_selection_masks(self):
        self.engine.run_all_ht()
        self.engine.transform_stacks()
        self.engine.ccs_transform_stacks()

        # For this helium calibration, 750 and 1500 ms map near 42 and 85 Å²
        # at charge 1 and near 85 and 170 Å² at charge 2. With 14 Å² bins,
        # these fall at centers 42/84 and 84/168. The zero-ms bin stays at 0.
        ccs_axis = [0, 42, 84, 168]
        for selection, expected in (
            ({}, [20, np.sqrt(8), np.sqrt(2), 6]),
            ({"massrange": (100, 100)}, [14, np.sqrt(8), 0, 4]),
            ({"zrange": (2, 2)}, [8, 0, np.sqrt(26), 6]),
            ({"mzrange": (101, 101)}, [12, np.sqrt(8), 0, 2]),
            ({"massrange": (100, 100), "zrange": (2, 2), "mzrange": (51, 51),
              "normalize": True}, [1, 0, 0.5, 1]),
            ({"massrange": (101, 199)}, [0, 0, 0, 0]),
        ):
            with self.subTest(selection=selection):
                trace = self.engine.get_ccs_eic(**selection)
                np.testing.assert_array_equal(trace[:, 0], ccs_axis)
                np.testing.assert_allclose(trace[:, 1], expected, atol=1e-12)

    def test_ccs_auto_bins_conserve_complex_signal_at_upper_edge(self):
        engine = self.engine
        engine.config.ccsbins = -1
        engine.run_all_ht()
        engine.transform_stacks()
        source = engine.fullmstack_ht.copy()
        complex_ccs = engine.transform_dt_ccs_array(source)
        magnitude_ccs = engine.transform_dt_ccs_array(source, keepcomplex=False)
        np.testing.assert_allclose(complex_ccs.sum(axis=0), source.sum(axis=0), atol=1e-12)
        np.testing.assert_allclose(magnitude_ccs.sum(axis=0), np.abs(source).sum(axis=0), atol=1e-12)
        np.testing.assert_allclose(engine.ccsaxis[0], 0)

        engine.decontime = np.array([0.])
        zero_ccs = engine.transform_dt_ccs_array(source[:1])
        np.testing.assert_allclose(engine.ccsaxis, [0])
        np.testing.assert_allclose(zero_ccs, source[:1])

    def test_ccs_transform_builds_missing_mass_stack_and_skips_short_smoothing(self):
        engine = self.engine
        engine.config.FTsmooth = 10
        tic = engine.ccs_transform_stacks()
        np.testing.assert_allclose(tic[:, 0], [0, 42, 84, 168])
        np.testing.assert_allclose(tic[:, 1], [20, np.sqrt(8), np.sqrt(2), 6])
        self.assertEqual(engine.config.FTsmooth, 4)
        np.testing.assert_allclose(engine.get_ccs_eic()[:, 1], tic[:, 1], atol=1e-12)

    def test_ccs_smoothing_caps_window_and_preserves_unsmoothed_stack(self):
        engine = self.engine
        engine.dtype = complex
        engine.decontime = np.arange(7.) * 750
        engine.fullmstack_ht = np.zeros((7, 4, 2), complex)
        engine.fullmstack_ht[:, 0, 0] = [1, 1, 3j, 6, 3j, 1, 1]
        for window in (5, 10):
            with self.subTest(window=window):
                engine.config.FTsmooth = window
                tic = engine.ccs_transform_stacks()
                expected = np.array([1, 1, 3, 6, 3, 1, 1])
                np.testing.assert_allclose(tic[:, 1], savgol_filter(expected, min(window, 7), 3))
                np.testing.assert_allclose(np.abs(engine.ccsstack_ht[:, 0, 0]), expected)
                self.assertEqual(engine.config.FTsmooth, min(window, 7))

    def test_trace_to_ccs_builds_missing_histogram_before_calibration(self):
        engine = self.engine
        engine._rebuild_histogram_coordinate_grids()
        expected = engine.topharray.copy()
        engine.topharray = None
        engine.process_data_scans = Mock(side_effect=lambda: setattr(engine, "topharray", expected))
        trace = np.array([[0., 1.], [750., 2.]])
        calibrated, charge, mz = engine.convert_trace_to_ccs(trace, (101, 101), (1, 1))
        engine.process_data_scans.assert_called_once_with()
        self.assertEqual((charge, mz), (1, 101))
        np.testing.assert_allclose(calibrated[:, 1], [1, 2])
        self.assertGreater(calibrated[1, 0], 0)

    def test_convert_trace_to_ccs_calibrates_rectangular_selection(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        engine.config.tnaught = 100.0
        trace = np.array([[100.0, 2.0], [850.0, 4.0], [1600.0, 1.0]])
        original = trace.copy()

        ccs, charge, mz = engine.convert_trace_to_ccs(trace, (51, 101), (2, 2))

        # The inclusive bounds select weights 4 and 2 at charge 2.
        self.assertEqual(charge, 2)
        self.assertAlmostEqual(mz, (4 * 51 + 2 * 101) / 6)
        # Mason-Schamp reference for mass 400/3 Da, charge 2, and the fixture's
        # helium calibration at corrected drift times of 0, 750, and 1500 ms.
        np.testing.assert_allclose(ccs[:, 0], [0, 85.2477710771, 170.4955421542])
        np.testing.assert_array_equal(ccs[:, 1], [2, 4, 1])
        np.testing.assert_array_equal(trace, original)

    def test_convert_trace_to_ccs_calibrates_swoop_selection(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        engine.config.tnaught = 100.0
        trace = np.array([[100.0, 2.0], [850.0, 4.0], [1600.0, 1.0]])

        ccs, charge, mz = engine.convert_trace_to_ccs(
            trace, (201, 201), (2, 2), sarray=(51, 2, 0, 1)
        )

        # The mass-100 Swoop selects (m/z 51, z 2) and (m/z 101, z 1)
        # with weights 4 and 10. The weighted charge of 18/14 rounds to 1.
        self.assertEqual(charge, 1)
        self.assertAlmostEqual(mz, (4 * 51 + 10 * 101) / 14)
        np.testing.assert_allclose(ccs[:, 0], [0, 42.9673551171, 85.9347102341])
        np.testing.assert_array_equal(ccs[:, 1], [2, 4, 1])

    def test_convert_trace_to_ccs_normalizes_a_copy(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        trace = np.array([[0.0, 2.0], [750.0, 4.0], [1500.0, 1.0]])
        original = trace.copy()
        raw, _, _ = engine.convert_trace_to_ccs(trace, (51, 101), (2, 2))

        ccs, charge, mz = engine.convert_trace_to_ccs(
            trace, (51, 101), (2, 2), sarray=(-1,), normalize=True
        )

        self.assertEqual(charge, 2)
        self.assertAlmostEqual(mz, (4 * 51 + 2 * 101) / 6)
        np.testing.assert_array_equal(ccs[:, 0], raw[:, 0])
        np.testing.assert_array_equal(ccs[:, 1], [0.5, 1, 0.25])
        np.testing.assert_array_equal(trace, original)

    def test_convert_trace_to_ccs_smooths_intensities(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        intensities = np.zeros(13)
        intensities[6] = 35
        trace = np.column_stack((np.arange(13) * 100.0, intensities))
        raw, _, _ = engine.convert_trace_to_ccs(trace, (51, 101), (2, 2))
        engine.config.FTsmooth = 5

        ccs, _, _ = engine.convert_trace_to_ccs(trace, (51, 101), (2, 2))

        # A five-point cubic Savitzky-Golay filter applies these weights
        # divided by 35 to the impulse. Both edge windows contain only zeros.
        expected = np.zeros(13)
        expected[4:9] = [-3, 12, 17, 12, -3]
        np.testing.assert_allclose(ccs[:, 1], expected, atol=1e-12)
        np.testing.assert_array_equal(ccs[:, 0], raw[:, 0])
        np.testing.assert_array_equal(trace[:, 1], intensities)

    def test_convert_trace_to_ccs_smooths_with_fallback_window(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        engine.config.FTsmooth = 15
        trace = np.column_stack((np.arange(12) * 100.0, np.full(12, 3.0)))

        ccs, _, _ = engine.convert_trace_to_ccs(trace, (51, 101), (2, 2))

        self.assertEqual(engine.config.FTsmooth, 10)
        np.testing.assert_allclose(ccs[:, 1], 3.0)

    def test_convert_trace_to_ccs_reports_undefined_zero_intensity_values(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        trace = np.array([[0.0, 0.0], [750.0, 0.0], [1500.0, 0.0]])

        # A zero-weight histogram bin leaves the centroid undefined. A
        # populated selection still has a valid CCS axis for an all-zero trace.
        with np.errstate(invalid="ignore"):
            empty_ccs, empty_charge, empty_mz = engine.convert_trace_to_ccs(
                trace, (51, 51), (1, 1)
            )
            raw, _, _ = engine.convert_trace_to_ccs(trace, (51, 101), (2, 2))
            normalized, _, _ = engine.convert_trace_to_ccs(
                trace, (51, 101), (2, 2), normalize=True
            )

        self.assertTrue(np.isnan(empty_charge))
        self.assertTrue(np.isnan(empty_mz))
        self.assertTrue(np.isnan(empty_ccs[:, 0]).all())
        np.testing.assert_array_equal(empty_ccs[:, 1], 0)
        self.assertTrue(np.isfinite(raw[:, 0]).all())
        np.testing.assert_array_equal(raw[:, 1], 0)
        np.testing.assert_array_equal(normalized[:, 0], raw[:, 0])
        self.assertTrue(np.isnan(normalized[:, 1]).all())

    def _configure_deconvolution(self):
        engine = self.engine
        engine.data = SimpleNamespace()
        engine.config.masslb = 100
        engine.config.massub = 250
        engine.config.massbins = 50
        engine.config.nativezlb = 0.6
        engine.config.nativezub = 1.5
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        engine.config.massdatfile = Path(directory.name) / "mass.txt"
        engine.decon_external_call_all = Mock(side_effect=lambda stack, chromaxis: 2 * stack.real)
        engine.decon_external_call_sequential = Mock(side_effect=lambda frame: 2 * frame)

    def test_full_stack_deconvolution_filters_and_refreshes_raw_results(self):
        self._configure_deconvolution()
        engine = self.engine
        engine.transform_stacks()
        engine.ccsstack_ht = np.ones((1, 4, 2))
        filtered = np.array([
            [[0, 0, 0], [3, 2, 0]],
            [[0, 0, 0], [0, 0, 0]],
            [[0, 0, 0], [1, 0, 0]],
            [[0, 0, 0], [0, 0, 0]],
        ])

        def deconvolve(stack, chromaxis):
            np.testing.assert_array_equal(stack, filtered)
            np.testing.assert_array_equal(chromaxis, np.arange(4) / 60)
            np.testing.assert_array_equal(engine.data.data2, [[51, 4], [101, 2], [201, 0]])
            return 2 * stack

        engine.decon_external_call_all.side_effect = deconvolve
        result = engine.decon_full_stack()

        engine.decon_external_call_all.assert_called_once()
        engine.decon_external_call_sequential.assert_not_called()
        self.assertIs(engine.fullhstack, result)
        np.testing.assert_array_equal(result, 2 * filtered)
        np.testing.assert_array_equal(engine.harray, [[0, 0, 0], [8, 4, 0]])
        np.testing.assert_array_equal(engine.data.data2, [[51, 8], [101, 4], [201, 0]])
        np.testing.assert_allclose(np.loadtxt(engine.config.massdatfile), engine.data.massdat)
        self.assertIsNone(engine.fullmstack)
        self.assertIsNone(engine.mass_tic)
        self.assertIsNone(engine.ccsstack_ht)

    def test_repeated_full_stack_deconvolution_starts_from_the_measured_data(self):
        self._configure_deconvolution()
        engine = self.engine
        measured = engine.fullhstack.copy()
        inputs = []

        def deconvolve(stack, chromaxis):
            inputs.append(stack.copy())
            return 2 * stack

        engine.decon_external_call_all.side_effect = deconvolve
        limits = engine.config.masslb, engine.config.massub
        first = engine.decon_full_stack()
        second = engine.decon_full_stack()
        np.testing.assert_array_equal(inputs[1], inputs[0])
        np.testing.assert_array_equal(second, first)
        self.assertIs(engine.fullhstack, second)
        indexes, values = engine.measuredhstack
        np.testing.assert_array_equal(indexes, np.flatnonzero(measured))
        np.testing.assert_array_equal(values, measured[measured != 0])

        # Signal removed by narrow mass limits returns when the limits are widened.
        engine.config.masslb, engine.config.massub = 1e6, 2e6
        self.assertIsNone(engine.decon_full_stack())
        engine.config.masslb, engine.config.massub = limits
        np.testing.assert_array_equal(engine.decon_full_stack(), first)

        engine.clear_arrays()
        self.assertIsNone(engine.measuredhstack)

    def test_full_stack_deconvolution_rebuilds_the_stack_after_processing_again(self):
        self._configure_deconvolution()
        engine = self.engine
        first = engine.decon_full_stack()
        with patch.object(UniDecCD, "process_data", return_value=1) as process:
            self.assertEqual(engine.process_data(transform=False), 1)
        process.assert_called_once_with(transform=False)
        self.assertIs(engine.fullhstack, first)  # Kept until the next stack deconvolution

        measured = np.zeros_like(first)
        measured[:, 1, 0] = [6, 0, 2, 0]

        def rebuild():
            engine.clear_arrays()
            engine.fullhstack, engine.stackoutdated = measured.copy(), False

        engine.process_data_scans = Mock(side_effect=rebuild)
        for _ in range(2):
            np.testing.assert_array_equal(engine.decon_full_stack(), 2 * measured)
        engine.process_data_scans.assert_called_once_with()

    def test_full_stack_deconvolution_uses_the_demultiplexed_axis(self):
        self._configure_deconvolution()
        engine = self.engine
        engine.run_all_ht()
        engine.transform_stacks()
        engine.ccs_transform_stacks()
        raw_stack = engine.fullhstack.copy()

        result = engine.decon_full_stack(hstack=engine.fullhstack_ht, chromaxis=engine.decontime)

        engine.decon_external_call_all.assert_called_once()
        native_input = engine.decon_external_call_all.call_args
        filtered = [[[0, 0, 0], [4, 2, 0]], [[0, 0, 0], [2, 2, 0]], [[0, 0, 0], [4, 2, 0]]]
        np.testing.assert_allclose(native_input.args[0], filtered)
        np.testing.assert_allclose(native_input.kwargs["chromaxis"], [0, 750, 1500])
        np.testing.assert_allclose(result, 2 * np.asarray(filtered))
        np.testing.assert_array_equal(engine.fullhstack, raw_stack)
        self.assertIsNone(engine.fullmstack_ht)
        self.assertIsNone(engine.ccsstack_ht)

    def test_sequential_full_stack_deconvolution_skips_empty_frames(self):
        self._configure_deconvolution()
        engine = self.engine
        inputs = []

        def deconvolve(frame):
            inputs.append(frame.copy())
            return 2 * frame

        engine.decon_external_call_sequential.side_effect = deconvolve

        result = engine.decon_full_stack(sequential=True)

        engine.decon_external_call_all.assert_not_called()
        np.testing.assert_array_equal(inputs, [[[0, 0, 0], [3, 2, 0]], [[0, 0, 0], [1, 0, 0]]])
        np.testing.assert_array_equal(result[:, 1, :], [[6, 4, 0], [0, 0, 0], [2, 0, 0], [0, 0, 0]])

    def test_sequential_deconvolution_limits_progress_messages_on_long_stack(self):
        self._configure_deconvolution()
        engine = self.engine
        stack = np.repeat(engine.fullhstack[:1], 40, axis=0)
        with redirect_stdout(io.StringIO()) as output:
            result = engine.decon_full_stack(sequential=True, hstack=stack, chromaxis=np.arange(40))
        self.assertEqual(len(result), 40)
        self.assertEqual(engine.decon_external_call_sequential.call_count, 40)
        self.assertEqual(output.getvalue().count("Deconvolution Progress:"), 20)

    def test_full_stack_deconvolution_validates_shape_and_time_before_native_call(self):
        self._configure_deconvolution()
        engine = self.engine

        with self.assertRaisesRegex(ValueError, "charge/m/z shape must be"):
            engine.decon_full_stack(hstack=engine.fullhstack.transpose(0, 2, 1))
        with self.assertRaisesRegex(ValueError, "axis must have the same length"):
            engine.decon_full_stack(chromaxis=[0, 1])

        engine.decon_external_call_all.assert_not_called()
        self.assertFalse(engine.config.massdatfile.exists())

    def test_full_stack_deconvolution_stops_for_empty_selection_or_native_failure(self):
        self._configure_deconvolution()
        engine = self.engine
        engine.decon_external_call_all.side_effect = None
        engine.decon_external_call_all.return_value = None
        engine.transform_stacks()
        mass_stack = engine.fullmstack

        self.assertIsNone(engine.decon_full_stack(hstack=np.zeros_like(engine.fullhstack)))
        engine.decon_external_call_all.assert_not_called()
        self.assertIsNone(engine.decon_full_stack())
        engine.decon_external_call_all.assert_called_once()
        self.assertIs(engine.fullmstack, mass_stack)
        self.assertFalse(engine.config.massdatfile.exists())

    def test_swoop_and_rectangular_eics_agree_between_events_and_histograms(self):
        engine = self.engine
        engine.config.CDiitflag = True
        engine.harray = engine.topharray
        scan, charge, mz = np.nonzero(engine.fullhstack)
        engine.farray = np.column_stack((
            engine.mz[mz], np.zeros(len(scan)), engine.fullscans[scan],
            engine.fullhstack[scan, charge, mz],
        ))
        engine.zarray = engine.ztab[charge]

        for mode in ("h", "f"):
            with self.subTest(mode=mode):
                # Mass 100 follows m/z 101 at charge 1 and m/z 51 at charge 2.
                narrow = engine.get_swoop_eic((51, 2, 0, 1), mode=mode, normalize=False)
                wide = engine.get_swoop_eic((51, 2, 1, 1), mode=mode, normalize=False)
                exact = engine.get_eic((101, 101), (2, 2), mode=mode, normalize=False)
                np.testing.assert_array_equal(narrow, np.column_stack((np.arange(4) / 60, [4, 2, 4, 4])))
                np.testing.assert_array_equal(wide[:, 1], [6, 2, 4, 4])
                np.testing.assert_array_equal(exact[:, 1], [2, 0, 0, 0])

    def test_smash_filters_each_scan_and_preserves_boundary_ions(self):
        engine = self.engine
        engine._ensure_full_histogram_stack()
        engine.config.smashrange = (51, 201)
        engine.config.smashlist = [(201, 100, 2, 1)]
        for flag, expected in ((0, [4, 2, 1, 1]), (1, [3, 1, 1, 1])):
            with self.subTest(smashflag=flag):
                engine.config.smashflag = flag
                stack = engine.hist_filter_smash(engine.fullhstack.copy())
                np.testing.assert_array_equal(stack[:, :, 1], np.zeros((4, 2)))
                trace = engine.create_chrom_from_hstack(stack, normalize=False)
                np.testing.assert_array_equal(trace[:, 1], expected)


if __name__ == "__main__":
    unittest.main()
