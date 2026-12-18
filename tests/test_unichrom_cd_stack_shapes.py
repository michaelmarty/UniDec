import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call

import numpy as np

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

    def _check_full_stack_peak_pooling(self, mode):
        engine = self._engine(grid_shape=(5, 7), stack_shape=(9, 5, 7))
        engine.config.demultiplexmode = mode
        engine.config.intthresh = 5
        engine.config.HTtimepad = 1
        engine.config.HToutputlb = engine.config.HToutputub = 0
        engine.config.datanorm = 0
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
        engine.fullhstack[2, 0, 1] = 4  # Below threshold.
        engine.fullhstack[3, 3, 4] = 5  # Exactly at threshold.
        engine.topharray = engine.fullhstack.sum(axis=0)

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

    @unittest.skipUnless(importlib.util.find_spec("wx"), "UniChromCDApp requires wxPython")
    def test_eic_demultiplex_transforms_full_stack_once_for_mass_eics(self):
        from unidec.UniChromCD import UniChromCDApp

        tic = SimpleNamespace(label="TIC", massmode=False)
        mass_eic = SimpleNamespace(
            label="Mass: 145000-152000", massmode=True,
            massrange=[145000, 152000], zrange=[20, 55], chromdat=None, decondat=None,
        )
        mz_eic = SimpleNamespace(
            label="m/z: 3000-4000", massmode=False, mzrange=[3000, 4000], zrange=[20, 55],
            sarray=[-1, -1, -1, -1], chromdat=None, decondat=None,
        )
        raw_mass = np.array([[0.0, 1.0]])
        demultiplexed_mass = np.array([[0.0, 2.0]])
        raw_mz = np.array([[0.0, 3.0]])
        demultiplexed_mz = np.array([[0.0, 4.0]])

        app = UniChromCDApp.__new__(UniChromCDApp)
        app.eng = SimpleNamespace(
            config=SimpleNamespace(confname="conf.dat", datanorm=0),
            cc=SimpleNamespace(chromatograms=[tic, mass_eic, mz_eic]),
            run_all_ht=Mock(), transform_stacks=Mock(),
            get_mass_eic=Mock(side_effect=[raw_mass, demultiplexed_mass]),
            eic_ht=Mock(return_value=(demultiplexed_mz, raw_mz)),
        )
        app.export_config = Mock()
        app.plot_chromatograms = Mock()

        app.on_run_eic_ht()

        app.eng.run_all_ht.assert_called_once_with()
        app.eng.transform_stacks.assert_called_once_with()
        self.assertEqual(app.eng.get_mass_eic.call_args_list, [
            call(mass_eic.massrange, mass_eic.zrange),
            call(mass_eic.massrange, mass_eic.zrange, ht=True),
        ])
        app.eng.eic_ht.assert_called_once_with(
            mz_eic.mzrange, mz_eic.zrange, normalize=0, sarray=mz_eic.sarray
        )
        self.assertIs(mass_eic.chromdat, raw_mass)
        self.assertIs(mass_eic.decondat, demultiplexed_mass)
        self.assertIs(mz_eic.chromdat, raw_mz)
        self.assertIs(mz_eic.decondat, demultiplexed_mz)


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
