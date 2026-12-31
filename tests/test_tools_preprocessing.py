import os
import unittest
from contextlib import redirect_stdout
from io import StringIO
from subprocess import CompletedProcess
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from unidec import tools
from unidec.modules import denoiser, preprocessing, run_binary


class TestSpectrumUtilities(unittest.TestCase):
    def test_constant_resolution_axis_uses_successive_fractional_steps(self):
        np.testing.assert_allclose(tools.nonlinear_axis(100, 180, 4), [100, 125, 156.25])

    def test_interpolation_uses_the_irregular_axis_and_fractional_positions(self):
        data = np.array([[100.0, 2.0], [102.0, 6.0], [108.0, 12.0]])
        np.testing.assert_allclose(tools.interp_pos(data[:, 0], [101, 105]), [0.5, 1.5])
        np.testing.assert_allclose(tools.interp_val(data, [101, 105]), [4, 9])
        self.assertEqual(tools.average_bin_size(data), 4.0)

    def test_calibration_updates_only_mz_using_default_or_supplied_coefficients(self):
        raw = np.array([[0.0, 2.0], [1000.0, 6.0]])
        for coefficients, expected in (
            (None, [0.018639757, 1000.8093598982]),
            ([0.5, 10.0], [10.0, 510.0]),
        ):
            with self.subTest(coefficients=coefficients):
                data = raw.copy()
                self.assertIs(tools.cal_data(data, coefficients), data)
                np.testing.assert_allclose(data[:, 0], expected, rtol=1e-12)
                np.testing.assert_array_equal(data[:, 1], raw[:, 1])

    def test_kendrick_projection_sums_repeat_counts_at_each_defect(self):
        # Repeat mass 100: two species at a defect of 0 and one at 50.
        data = np.array([[100., 2.], [150., 4.], [200., 3.]])
        projection, _, nominal, defect, grid = tools.kendrick_analysis(data, 100, nbins=2, transformmode=0)
        np.testing.assert_allclose(projection, [[0, 1.25], [50, 1]])
        np.testing.assert_allclose(grid, [[.5, 1], [.75, 0]])
        np.testing.assert_allclose(nominal[:, 0], [100, 200])
        np.testing.assert_allclose(defect[0], [0, 50])

    def test_limit_data_is_half_open_and_dataremove_zeroes_both_boundaries(self):
        data = np.array([[9.0, 1.0], [10.0, 2.0], [11.0, 3.0], [12.0, 4.0]])
        np.testing.assert_array_equal(tools.limit_data(data, 10, 11), [[10, 2]])
        self.assertIs(tools.dataremove(data, 10, 11), data)
        np.testing.assert_array_equal(data, [[9, 1], [10, 0], [11, 0], [12, 4]])

    def test_smash2d_zeroes_only_the_strict_interior_of_both_windows(self):
        data = np.array([[10, 20, 1], [9, 20, 2], [11, 20, 3], [10, 18, 4], [10, 22, 5]])
        self.assertIs(tools.smash2d(data, 10, 1, 20, 2), data)
        np.testing.assert_array_equal(data, [[10, 20, 0], [9, 20, 2], [11, 20, 3], [10, 18, 4], [10, 22, 5]])

    def test_fake_log_floors_at_the_selected_positive_intensity(self):
        data = np.array([[0, 1, 10], [100, 1000, -1]])
        np.testing.assert_allclose(tools.fake_log(data, percent=25), [[0, 0, 0], [1, 2, 0]])


class TestNativeCall(unittest.TestCase):
    def test_native_execution_reports_diagnostics_and_convolution_arguments(self):
        config = SimpleNamespace(UniDecPath="unidec", confname="conf.dat")
        completed = CompletedProcess([], 12, " progress \n", " failure \n")
        with patch.object(run_binary.subprocess, "run", return_value=completed) as run:
            self.assertEqual(run_binary.exe_call(["converter"], silent=True, return_diagnostics=True),
                             (12, "progress\nfailure"))
            self.assertEqual(run_binary.unidec_call(config, silent=True, conv=True), 12)
        self.assertEqual(run.call_args.args[0], ["unidec", os.path.abspath("conf.dat"), "-conv"])

        empty_failure = CompletedProcess([], 12, "", "")
        with patch.object(run_binary.subprocess, "run", return_value=empty_failure), redirect_stdout(StringIO()) as log:
            self.assertEqual(run_binary.unidec_call(config), 12)
        self.assertEqual(config.last_native_diagnostic, "")
        self.assertEqual(len(log.getvalue().splitlines()), 1)
        self.assertTrue(log.getvalue().startswith("System Call:"))

    def test_relative_config_path_is_made_absolute_before_changing_directory(self):
        config = SimpleNamespace(UniDecPath="unidec", confname=os.path.join("run", "conf.dat"))
        confname = os.path.abspath(config.confname)

        with patch.object(run_binary.subprocess, "run", return_value=CompletedProcess([], 0, "diagnostic", "")) as run:
            result = run_binary.unidec_call(config, silent=True)

        self.assertEqual(result, 0)
        self.assertEqual(config.last_native_diagnostic, "diagnostic")
        run.assert_called_once_with(
            [config.UniDecPath, confname],
            shell=False,
            capture_output=True,
            text=True,
            cwd=os.path.dirname(confname),
        )

    def test_native_failure_console_prefers_stderr_and_retains_both_streams(self):
        config = SimpleNamespace(UniDecPath="unidec", confname="conf.dat")
        progress = "Iteration completed\n" * 500
        error = "Invalid spectrum data"
        result = CompletedProcess([], 12, progress, error)
        with patch.object(run_binary.subprocess, "run", return_value=result):
            for silent in (False, True):
                with self.subTest(silent=silent), redirect_stdout(StringIO()) as console:
                    self.assertEqual(run_binary.unidec_call(config, silent=silent), 12)
                    self.assertEqual(config.last_native_diagnostic, progress + error)
                    if silent:
                        self.assertEqual(console.getvalue(), "")
                    else:
                        self.assertIn(error, console.getvalue())
                        self.assertNotIn("Iteration completed", console.getvalue())


class TestNormalization(unittest.TestCase):
    def test_normalize_preserves_axis_and_mutates_float_input(self):
        data = np.array([[10.0, 2.0], [11.0, 4.0], [12.0, 1.0]])
        result = tools.normalize(data)

        self.assertIs(result, data)
        np.testing.assert_allclose(result[:, 0], [10.0, 11.0, 12.0])
        np.testing.assert_allclose(result[:, 1], [0.5, 1.0, 0.25])

    def test_normalize_leaves_zero_and_singleton_inputs_finite(self):
        cases = (
            np.array([[10.0, 0.0], [11.0, 0.0]]),
            np.array([[10.0, 0.0]]),
        )
        for data in cases:
            with self.subTest(shape=data.shape):
                result = tools.normalize(data)
                np.testing.assert_array_equal(result[:, 1], np.zeros(len(data)))
                self.assertTrue(np.all(np.isfinite(result)))


class TestSmartLinearization(unittest.TestCase):
    def test_hand_computed_cell_overlaps(self):
        cases = (
            # Endpoint cells stop at the measured range; interior cells meet halfway.
            ("uneven", [[0, 2], [1, 6], [3, 4]], [0, 1, 2, 3], [2, 4, 4, 2]),
            ("two points", [[0, 4], [2, 8]], [0, 1, 2], [2, 6, 4]),
            ("duplicates", [[0, 1], [0, 3], [2, 3], [2, 5]], [0, 1, 2], [2, 6, 4]),
            ("fine", [[0, 4], [1, 8]], [0, .25, .5, .75, 1], [1, 2, 3, 4, 2]),
            ("very fine", [[0, 4], [1, 8]], np.arange(101) / 100,
             [.04] + [.08] * 49 + [.12] + [.16] * 49 + [.08]),
            ("coarse", [[0, 2], [1, 4], [2, 6], [3, 8]], [0, 4], [9, 11]),
            ("very coarse", [[0, 2], [1, 4], [2, 6], [3, 8]], [0, 40], [20, 0]),
            ("constant resolution", [[1, 1], [2, 3], [4, 6], [8, 4]], [1, 2, 4, 8], [1, 3, 6, 4]),
            ("singleton", [[2, 7]], [0, 1, 2, 3], [0, 0, 7, 0]),
            ("singleton axis", [[2, 7], [2, 3]], [2], [10]),
            # This prototype deliberately spreads a centroid; no automatic fallback.
            ("centroid", [[0, 0], [1, 8], [2, 0]],
             [0, .25, .5, .75, 1, 1.25, 1.5, 1.75, 2], [0, 0, 1, 2, 2, 2, 1, 0, 0]),
            ("sparse centroids", [[0, 4], [10, 8], [20, 4]], [0, 5, 10, 15, 20], [2, 4, 4, 4, 2]),
            # Nine-unit gap versus one-unit local spacing: facing cells stop at 1.5 and 9.5.
            ("gap", [[0, 2], [1, 4], [10, 6], [11, 8]], list(range(12)),
             [2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 6, 8]),
            ("gap threshold", [[0, 1], [1, 4], [4, 4], [5, 1]],
             [0, 1, 2, 3, 4, 5], [1, 2, 2, 2, 2, 1]),
            ("partial axis", [[0, 4], [2, 8]], [1, 2], [6, 4]),
        )
        for name, raw, axis, expected in cases:
            with self.subTest(name=name):
                data = np.array(raw, dtype=float)
                original = data.copy()
                result = preprocessing.smart_linearize(data, np.array(axis))
                np.testing.assert_allclose(result[:, 1], expected, rtol=1e-12, atol=1e-12)
                np.testing.assert_array_equal(result[:, 0], axis)
                np.testing.assert_array_equal(data, original)

    def test_conserves_total_on_both_existing_bracketing_axes(self):
        data = np.array([[10.2, 2], [10.5, 4], [11.1, 3], [15.3, 5], [15.6, 6]])
        for mode in (0, 1):
            for width in (.003, .1, 1, 20):
                with self.subTest(mode=mode, width=width):
                    axis = preprocessing.linearize(data, width, mode)[:, 0]
                    result = preprocessing.smart_linearize(data, axis)
                    self.assertAlmostEqual(result[:, 1].sum(), 20, places=12)
                    self.assertTrue(np.all(result[:, 1] >= 0))

    def test_empty_inputs_and_invalid_axes(self):
        np.testing.assert_array_equal(
            preprocessing.smart_linearize(np.empty((0, 2)), np.array([1, 2])), [[1, 0], [2, 0]])
        self.assertEqual(preprocessing.smart_linearize(np.array([[1, 2]]), np.array([])).shape, (0, 2))
        for data, axis in (([[2, 1], [1, 2]], [1, 2]), ([[1, 2]], [2, 1]),
                           ([[1, 2]], [1, 1]), ([[1, np.nan]], [1, 2]),
                           ([[1, 2]], [1, np.inf]), ([[1, 2, 3]], [1, 2])):
            with self.subTest(data=data, axis=axis), self.assertRaises(ValueError):
                preprocessing.smart_linearize(np.array(data), np.array(axis))


class TestLinearizationAndDuplicates(unittest.TestCase):
    def test_integration_preserves_fractional_intensity_with_integer_axis(self):
        data = np.array([[1.5, 0.5]])
        result = tools.lintegrate(data, np.arange(4))
        np.testing.assert_allclose(result[:, 1], [0.0, 0.25, 0.25, 0.0])

    def test_integration_includes_axis_endpoints_and_excludes_outside_points(self):
        data = np.array([[-5, 100], [0, 3], [1.5, 4], [3, 5], [8, 200]])
        np.testing.assert_array_equal(tools.lintegrate(data, np.arange(4))[:, 1], [3, 2, 2, 5])
        np.testing.assert_array_equal(tools.lintegrate(data, np.array([0])), [[0, 3]])

    def test_nearest_bin_integration_uses_midpoints_on_an_irregular_axis(self):
        data = np.array([[-2, 20], [1, .5], [2, 1.25], [6, 2], [8, 3], [12, 40]])
        result = tools.lintegrate(data, np.array([0, 3, 9]), fastmode=True)
        np.testing.assert_array_equal(result, [[0, .5], [3, 1.25], [9, 45]])
        self.assertEqual(tools.lintegrate(data, np.array([])).shape, (0, 2))
        result = tools.lintegrate(data, np.array([6]), fastmode=True)
        np.testing.assert_array_equal(result, [[6, 2]])

    def test_nonlinear_binning_with_zero_integer_width_leaves_input_unchanged(self):
        data = np.array([[100.0, 2.0], [101.0, 4.0]])
        for width in (0, .5):
            with self.subTest(width=width):
                self.assertIs(tools.nonlinearize(data, width), data)

    def test_linearize_all_documented_modes(self):
        data = np.array([[1.0, 10.0], [2.0, 20.0], [3.0, 30.0], [4.0, 40.0], [5.0, 50.0]])
        cases = {
            0: data,
            1: np.array([[1.0, 10.0], [2.0, 35.0], [4.0, 92.5], [8.0, 12.5]]),
            3: np.array([[1.0, 10.0], [2.0, 20.0], [3.0, 30.0], [4.0, 40.0]]),
            4: np.array([[1.0, 10.0], [2.0, 20.0], [4.0, 40.0]]),
        }
        for mode, expected in cases.items():
            with self.subTest(mode=mode):
                np.testing.assert_allclose(tools.linearize(data, 1.0, mode), expected)

    def test_integrate_linearization_brackets_and_conserves_input(self):
        for data in (
            [[10.2, 4], [11.1, 7], [13.8, 9]],
            [[10, 4], [11, 7], [14, 9]],
            [[10.2, 4], [10.3, 7], [10.4, 9]],
            [[0, 4], [.25, 7], [2.1, 9]],
            [[.1, 4], [.3, 7], [.8, 9]],
            [[.3, 4], [.3, 7], [.3, 9]],
        ):
            for mode in (0, 1):
                with self.subTest(data=data, mode=mode):
                    result = tools.linearize(np.array(data), 1.0, mode)
                    self.assertLessEqual(result[0, 0], data[0][0])
                    self.assertGreaterEqual(result[-1, 0], data[-1][0])
                    self.assertTrue(np.all(np.diff(result[:, 0]) > 0))
                    self.assertAlmostEqual(result[:, 1].sum(), 20)

    def test_linear_interpolation_reproduces_linear_signal_with_uneven_input(self):
        data = np.array([[0.0, 1.0], [0.7, 2.4], [2.2, 5.4], [4.0, 9.0]])
        result = tools.linearize(data, 1.0, 3)
        np.testing.assert_allclose(result[:, 1], 2.0 * result[:, 0] + 1.0)

    def test_linearize_two_points_interpolates_between_them(self):
        result = tools.linearize(np.array([[10.0, 2.0], [12.0, 6.0]]), 1.0, 3)
        np.testing.assert_allclose(result, [[10, 2], [11, 4]])

    def test_linearize_empty_and_singleton_inputs(self):
        for data in (np.empty((0, 2)), np.array([[10.0, 3.0]])):
            for mode in (0, 1, 3, 4):
                with self.subTest(shape=data.shape, mode=mode):
                    result = tools.linearize(data, 1.0, mode)
                    np.testing.assert_array_equal(result, data)
                    self.assertIsNot(result, data)

    def test_auto_peak_width_defaults_to_gaussian_when_no_peak_is_found(self):
        data = np.array([[100.0, 0.0], [101.0, 0.0], [102.0, 0.0]])
        _, psfun, _ = tools.auto_peak_width(data)
        self.assertEqual(psfun, 0)

    def test_remove_duplicates_sums_every_group_including_last(self):
        data = np.array([[1.0, 2.0], [1.0, 3.0], [2.0, 5.0], [3.0, 7.0], [3.0, 11.0]])
        expected = np.array([[1.0, 5.0], [2.0, 5.0], [3.0, 18.0]])
        np.testing.assert_allclose(tools.removeduplicates(data), expected)


class TestThresholdCropAndPipeline(unittest.TestCase):
    def test_crop_includes_both_boundaries(self):
        data = np.column_stack((np.arange(5.0), np.arange(5.0)))
        np.testing.assert_array_equal(tools.datachop(data, 1.0, 3.0), data[1:4])

    def test_threshold_keeps_value_equal_to_cutoff(self):
        data = np.array([[0.0, 0.9], [1.0, 1.0], [2.0, 1.1]])
        result = tools.intensitythresh(data, 1.0)
        np.testing.assert_allclose(result[:, 1], [0.0, 1.0, 1.1])

    def test_delete_threshold_keeps_only_strictly_higher_rows(self):
        data = np.array([[0, .9], [1, 1], [2, 1.1]])
        result = tools.intensitythresh_del(data, 1)
        np.testing.assert_array_equal(result, [[2, 1.1]])
        np.testing.assert_array_equal(data[:, 1], [.9, 1, 1.1])

    @staticmethod
    def _config(**overrides):
        values = dict(
            minmz=None, maxmz=None, subbuff=0, smooth=0, mzbins=0,
            intthresh=0, subtype=0, detectoreffva=0, linflag=0,
            reductionpercent=0, smashflag=0, smashlist=[], datanorm=0,
        )
        values.update(overrides)
        return SimpleNamespace(**values)

    def test_dataprep_crop_minimum_subtraction_normalization_and_threshold_order(self):
        raw = np.array([[0.0, 100.0], [1.0, 2.0], [2.0, 4.0], [3.0, 6.0], [4.0, 100.0]])
        original = raw.copy()
        config = self._config(minmz=1.0, maxmz=3.0, subbuff=1, subtype=0, datanorm=1, intthresh=0.5)

        result = tools.dataprep(raw, config, silent=True)

        np.testing.assert_array_equal(raw, original)
        np.testing.assert_allclose(result, [[1.0, 0.0], [2.0, 0.5], [3.0, 1.0]])

    def test_dataprep_crops_and_smashes_before_normalizing_without_mutating_input(self):
        raw = np.column_stack((np.arange(100.0, 107.0), [99, 2, 4, 20, 6, 8, 99]))
        original = raw.copy()
        config = self._config(
            minmz=101, maxmz=105, smashflag=1, smashlist=[[103, 1]], datanorm=1,
        )

        with redirect_stdout(StringIO()):
            result = tools.dataprep(raw, config, silent=True)

        np.testing.assert_array_equal(result[:, 0], [101, 102, 103, 104, 105])
        np.testing.assert_allclose(result[:, 1], [0.25, 0.5, 0, 0.75, 1])
        np.testing.assert_array_equal(raw, original)

    def test_dataprep_without_crop_preserves_raw_input(self):
        for normalize, expected in ((0, [2, 4]), (1, [0.5, 1])):
            with self.subTest(normalize=normalize):
                raw = np.array([[1., 2.], [2., 4.]])
                result = tools.dataprep(raw, self._config(datanorm=normalize), silent=True)
                np.testing.assert_array_equal(result[:, 0], [1, 2])
                np.testing.assert_array_equal(result[:, 1], expected)
                np.testing.assert_array_equal(raw, [[1, 2], [2, 4]])

    def test_dataprep_empty_crop_reports_range_and_preserves_two_columns(self):
        raw = np.array([[100.0, 2.0], [101.0, 4.0]])
        with redirect_stdout(StringIO()) as console:
            result = tools.dataprep(raw, self._config(minmz=110, maxmz=120), silent=True)

        self.assertEqual(result.shape, (0, 2))
        self.assertIn("No data fits the range", console.getvalue())

    def test_dataprep_successful_denoise_uses_cropped_data_and_skips_normalization(self):
        raw = np.array([[100.0, 90.0], [101.0, 4.0], [102.0, 8.0]])
        denoised = np.array([[101.0, 3.0], [102.0, 6.0]])
        config = self._config(minmz=101, maxmz=102, denoiseflag=1, datanorm=1, intthresh=7)
        with (
            patch.object(denoiser, "available", return_value=True),
            patch.object(denoiser, "denoise", return_value=denoised) as run,
            redirect_stdout(StringIO()) as console,
        ):
            result = tools.dataprep(raw, config)

        run.assert_called_once()
        np.testing.assert_array_equal(run.call_args.args[0], raw[1:])
        np.testing.assert_array_equal(result, denoised)
        self.assertIn("2 points", console.getvalue())

    def test_dataprep_silent_denoise_returns_results_without_progress(self):
        raw = np.array([[100.0, 2.0], [101.0, 4.0]])
        expected = np.array([[100.0, 3.0], [101.0, 6.0]])
        with (
            patch.object(denoiser, "available", return_value=True),
            patch.object(denoiser, "denoise", return_value=expected),
            redirect_stdout(StringIO()) as console,
        ):
            result = tools.dataprep(raw, self._config(denoiseflag=1), silent=True)
        np.testing.assert_array_equal(result, expected)
        self.assertEqual(console.getvalue(), "")

    def test_dataprep_denoiser_failures_fall_back_to_thresholding(self):
        raw = np.array([[100.0, 2.0], [101.0, 4.0]])
        config = self._config(denoiseflag=1, intthresh=3)
        for available, message in ((False, "is not installed"), (True, "failed")):
            with (
                self.subTest(available=available),
                patch.object(denoiser, "available", return_value=available),
                patch.object(denoiser, "denoise", side_effect=OSError("unavailable")) as run,
                redirect_stdout(StringIO()) as console,
            ):
                result = tools.dataprep(raw, config, silent=True)
                self.assertEqual(run.call_count, int(available))
                self.assertIn(message, console.getvalue())
                np.testing.assert_array_equal(result, [[100, 0], [101, 4]])

    def test_dataprep_nonlinear_binning_keeps_zero_bins_at_peak_edges(self):
        intensity = np.repeat([0, 0, 0, 4, 0, 0, 0], 2)
        raw = np.column_stack((np.arange(100.0, 114.0), intensity))

        result = tools.dataprep(raw, self._config(mzbins=2, linflag=2, datanorm=1), silent=True)

        np.testing.assert_array_equal(result, [[100.5, 0], [104.5, 0], [106.5, 1], [108.5, 0], [112.5, 0]])

    def test_dataprep_keeps_single_nonlinear_bin(self):
        raw = np.array([[100.0, 1.0], [101.0, 3.0]])
        result = tools.dataprep(raw, self._config(mzbins=2, linflag=2), silent=True)
        np.testing.assert_array_equal(result, [[100.5, 2]])

    def test_dataprep_corrects_detector_response_before_smoothing(self):
        mz = np.arange(1000.0, 5000.0, 500.0)
        voltage = 2.0
        response = 1 - np.exp(-1620 * (voltage / mz) ** 1.75)
        raw = np.column_stack((mz, response * [0, 0, 0, 1, 0, 0, 0, 0]))
        original = raw.copy()

        result = tools.dataprep(raw, self._config(detectoreffva=voltage, smooth=1), silent=True)

        np.testing.assert_array_equal(result[:, 0], mz)
        # Unit-sigma Gaussian with reflection at the two ends of the eight bins.
        np.testing.assert_allclose(result[:, 1],
            [0.004565692244646, 0.0539911274207044, 0.241971445656601,
             0.398943469356098, 0.241971445656601, 0.0539911274207044,
             0.00443186162003127, 0.000133830624614742], atol=1e-14)
        np.testing.assert_array_equal(raw, original)

    def test_dataprep_applies_linear_binning_before_percent_reduction(self):
        raw = np.column_stack((np.arange(100.0, 105.0), [1, 2, 3, 4, 5]))
        config = self._config(mzbins=1, linflag=3, reductionpercent=50)

        result = tools.dataprep(raw, config, silent=True)

        np.testing.assert_array_equal(result, [[100, 0], [101, 0], [102, 3], [103, 4]])

    def test_dataprep_linear_background_then_relative_threshold(self):
        raw = np.column_stack((np.arange(100.0, 106.0), [5, 5, 7, 9, 5, 5]))
        config = self._config(subbuff=1, subtype=1, datanorm=1, intthresh=0.75)

        for apply_threshold, expected in ((True, [0, 0, 0, 1, 0, 0]), (False, [0, 0, 0.5, 1, 0, 0])):
            with self.subTest(apply_threshold=apply_threshold), redirect_stdout(StringIO()) as console:
                result = tools.dataprep(raw, config, intthresh=apply_threshold)
                np.testing.assert_array_equal(result[:, 0], raw[:, 0])
                np.testing.assert_array_equal(result[:, 1], expected)
                self.assertEqual("Intensity Threshold Applied" in console.getvalue(), apply_threshold)

    def test_dataprep_baseline_modes_remove_background_and_preserve_peak(self):
        for subtype, buffer in ((0, 1), (1, 5), (2, 5), (3, 0.5), (4, 1), (5, 5)):
            for signal in ("constant", "peak"):
                with self.subTest(subtype=subtype, signal=signal):
                    raw = np.column_stack((np.arange(101.), np.full(101, 5.)))
                    if signal == "peak":
                        raw[50, 1] = 10
                    result = tools.dataprep(raw, self._config(subbuff=buffer, subtype=subtype), silent=True)
                    np.testing.assert_array_equal(result[:, 0], raw[:, 0])
                    self.assertTrue(np.isfinite(result).all())
                    if signal == "constant":
                        np.testing.assert_allclose(result[:, 1], 2.5 if subtype == 3 else 0, atol=1e-12)
                    else:
                        np.testing.assert_allclose(result[[0, -1], 1], 0, atol=1e-10)
                        if subtype == 5:
                            self.assertEqual(np.argmax(result[:, 1]), 50)
                            self.assertGreater(result[50, 1], 0)
                            self.assertLess(result[50, 1], 5)
                        else:
                            self.assertAlmostEqual(result[50, 1], 5, places=10)

    def test_dataprep_warns_and_leaves_data_for_unknown_baseline_mode(self):
        raw = np.array([[100.0, 2.0], [101.0, 4.0]])
        with redirect_stdout(StringIO()) as console:
            result = tools.dataprep(raw, self._config(subbuff=3, subtype=99))
        np.testing.assert_array_equal(result, raw)
        self.assertIn("Background subtraction code unsupported 99 3", console.getvalue())

    def test_dataprep_rejects_every_nonfinite_axis_or_intensity_value(self):
        for column, name in ((0, "m/z"), (1, "intensity")):
            for value in (np.nan, np.inf, -np.inf):
                with self.subTest(column=name, value=value):
                    raw = np.array([[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]])
                    raw[1, column] = value
                    original = raw.copy()

                    with self.assertRaisesRegex(ValueError, f"non-finite values in {name}"):
                        tools.dataprep(raw, self._config(), silent=True)

                    np.testing.assert_equal(raw, original)

    def test_dataprep_rejects_nonfinite_row_outside_crop_and_engine_propagates(self):
        raw = np.array([[1.0, 1.0], [2.0, 2.0], [100.0, np.nan]])
        config = self._config(minmz=1.0, maxmz=3.0)
        with self.assertRaisesRegex(ValueError, "non-finite values in intensity"):
            tools.dataprep(raw, config, silent=True)

        from unidec.engine import UniDec
        engine = UniDec(ignore_args=True, silent=True)
        engine.data.rawdata = raw
        engine.config.minmz = 1.0
        engine.config.maxmz = 3.0
        with (
            patch.object(engine, "export_config"),
            patch.object(engine, "check_badness", return_value=0),
            self.assertRaisesRegex(ValueError, "non-finite values in intensity"),
        ):
            engine.process_data(silent=True)

    def test_detector_correction_matches_documented_efficiency_formula(self):
        data = np.array([[1000.0, 2.0], [2000.0, 4.0], [4000.0, 8.0]])
        original_x = data[:, 0].copy()
        voltage = 2.0
        efficiency = 1.0 - np.exp(-1620.0 * (voltage / original_x) ** 1.75)

        result = tools.detectoreff(data, voltage)

        np.testing.assert_array_equal(result[:, 0], original_x)
        np.testing.assert_allclose(result[:, 1], np.array([2.0, 4.0, 8.0]) / efficiency)

    def test_gaussian_smoothing_spreads_a_unit_spike_by_the_requested_width(self):
        data = np.column_stack((np.arange(9.0), [0, 0, 0, 0, 1, 0, 0, 0, 0]))
        result = tools.gsmooth(data, 1)
        np.testing.assert_allclose(result[:, 1],
            [0.000133830624614742, 0.00443186162003127, 0.0539911274207044,
             0.241971445656601, 0.398943469356098, 0.241971445656601,
             0.0539911274207044, 0.00443186162003127, 0.000133830624614742], atol=1e-14)

    def test_smash_zeros_only_points_strictly_inside_window(self):
        data = np.column_stack((np.arange(5.0), np.ones(5)))
        result = tools.smash(data, midpoint=2.0, window=1.0)
        np.testing.assert_array_equal(result[:, 1], [1.0, 1.0, 0.0, 1.0, 1.0])

    def test_positive_percent_reduction_zeros_values_below_percentile_cutoff(self):
        data = np.column_stack((np.arange(5.0), np.arange(1.0, 6.0)))
        result = tools.remove_noise(data, percent=40)
        np.testing.assert_array_equal(result[:, 1], [0.0, 0.0, 3.0, 4.0, 5.0])

    def test_default_noise_cutoff_is_twice_the_mean(self):
        data = np.column_stack((np.arange(4.0), [0, 0, 1, 7]))
        with redirect_stdout(StringIO()) as console:
            result = tools.remove_noise(data, silent=False)
        np.testing.assert_array_equal(result[:, 1], [0, 0, 0, 7])
        self.assertIn("mean intensity times 2: 4.0", console.getvalue())

    def test_negative_percent_reduction_returns_detected_peaks_in_dataprep(self):
        raw = np.column_stack((np.arange(9.0), [0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 1.0, 0.0]))
        for silent in (False, True):
            with self.subTest(silent=silent), redirect_stdout(StringIO()) as console:
                result = tools.dataprep(raw, self._config(reductionpercent=-1), silent=silent)
                np.testing.assert_array_equal(result, [[1.0, 1.0], [4.0, 2.0], [7.0, 1.0]])
                self.assertEqual(bool(console.getvalue()), not silent)

    def test_dataprep_with_missing_backend_falls_back_to_smoothing(self):
        mz = np.arange(9.)
        data = np.column_stack((mz, [0, 0, 0, 0, 1, 0, 0, 0, 0]))
        config = self._config()
        config.smooth = 2
        # A sigma-2 Gaussian, truncated at four sigma, with reflected boundaries.
        weights = np.exp(-np.arange(-8., 9.) ** 2 / 8)
        weights /= weights.sum()
        half = [weights[8 - i] + weights[17 - i] for i in (4, 3, 2, 1)]
        expected = np.column_stack((mz, half + [weights[8]] + half[::-1]))
        config.denoiseflag = 1
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as directory, patch.dict(os.environ, {"UNIDEC_PREP_DIR": directory}):
            np.testing.assert_array_equal(tools.dataprep(data, config, silent=True), expected)


class TestBackgroundSubtraction(unittest.TestCase):
    def test_complex_background_smooths_local_minima_with_twice_the_buffer(self):
        data = np.column_stack((np.arange(9.), [1, 3, 8, 6, 9, 4, 8, 3, 7]))
        # Local minima [1,1,3,6,6,4,4,3,3], convolved with a reflected sigma-2 Gaussian.
        np.testing.assert_allclose(tools.datacompsub(data, 1)[:, 1],
            [-1.0511137396354693, 0.49606905688268244, 4.786708793053004,
             2.1291600185618287, 4.781213841137275, -0.19260806471539915,
             4.077724316365538, -0.6105696743102613, 3.5834154526607995], atol=1e-12)

    def test_linear_background_uses_different_front_and_back_levels(self):
        data = np.column_stack((np.arange(5.), [1, 4, 8, 6, 9]))
        np.testing.assert_allclose(tools.datasimpsub(data, 1)[:, 1], [0, 2, 5, 2, 4])

    def setUp(self):
        x = np.arange(101.0)
        self.constant = np.column_stack((x, np.full_like(x, 5.0)))
        self.with_peak = self.constant.copy()
        self.with_peak[50, 1] = 10.0

    def test_savgol_symmetric_peak_has_exact_symmetric_residual(self):
        anchors = tools.calc_local_mins(self.with_peak, 5)
        np.testing.assert_allclose(anchors[:, 0], np.arange(2.5, 100.0, 5.0))

        result = tools.savgol_background_subtract(self.with_peak.copy(), 5)
        expected_center = np.array([
            0.2326530612244948,
            0.2837317784256612,
            0.32851311953353246,
            0.0,
            2.0714868804664768,
            2.783673469387759,
            2.0714868804664768,
            0.0,
            0.32851311953353246,
            0.2837317784256612,
            0.2326530612244948,
        ])

        np.testing.assert_allclose(result[:, 1], result[::-1, 1], rtol=0, atol=1e-12)
        np.testing.assert_allclose(result[45:56, 1], expected_center, rtol=1e-9, atol=1e-10)
        np.testing.assert_allclose(result[[0, -1], 1], 0, rtol=0, atol=1e-12)
        self.assertEqual(np.argmax(result[:, 1]), 50)
        self.assertAlmostEqual(np.sum(result[:, 1]), 9.662087463557288, places=9)

    def test_polynomial_refits_when_raised_windows_bias_background(self):
        x = np.arange(201, dtype=float)
        baseline = 5
        for windows in (((40, 50),), ((40, 50), (140, 150))):
            with self.subTest(windows=windows):
                peaks = np.zeros_like(x)
                for first, last in windows:
                    peaks[first:last + 1] = 12
                data = np.column_stack((x, baseline + peaks))
                result = preprocessing.polynomial_background_subtract(data, polynomial_order=1, width=10)
                np.testing.assert_allclose(result[:, 1], peaks, atol=1e-12)

    def test_polynomial_background_for_short_and_flat_spectra(self):
        for data, expected in (
            (np.array([[100., 7.]]), [0]),
            (np.array([[100., 2.], [101., 4.]]), [0, 2]),
            (np.column_stack((np.arange(101.), np.zeros(101))), np.zeros(101)),
        ):
            with self.subTest(rows=len(data)), np.errstate(divide="raise", invalid="raise"):
                result = preprocessing.polynomial_background_subtract(data, cutoff_percent=0)
                np.testing.assert_array_equal(result[:, 1], expected)

    def test_savgol_downgrades_order_and_bounds_window_to_available_points(self):
        singleton = np.array([7.])
        self.assertIs(preprocessing.savgol(singleton), singleton)
        short_line = np.arange(4, dtype=float)
        np.testing.assert_allclose(preprocessing.savgol(short_line, order=4), short_line, atol=1e-12)
        parabola = np.arange(7, dtype=float) ** 2
        for window in (None, 2, 15):
            with self.subTest(window=window):
                np.testing.assert_allclose(preprocessing.savgol(parabola, window), parabola, atol=1e-12)

    def test_savgol_retains_nonzero_endpoints_as_baseline_anchors(self):
        x = np.arange(101, dtype=float)
        baseline = 5 + x * .1
        result = preprocessing.savgol_background_subtract(np.column_stack((x, baseline)), width=5)
        np.testing.assert_allclose(result[[0, -1], 1], 0, atol=.06)
        self.assertLess(np.max(result[:, 1]), .3)
        single = np.array([[100., 7.]])
        np.testing.assert_array_equal(preprocessing.savgol_background_subtract(single, 5), [[100, 0]])

    def test_savgol_refits_without_elevated_minima(self):
        x = np.arange(201, dtype=float)
        raw = np.column_stack((x, 10 + 30 * np.exp(-((x - 60) / 8) ** 2)
                               + 30 * np.exp(-((x - 140) / 8) ** 2)))
        result = preprocessing.savgol_background_subtract(raw, width=5, cutoff_percent=.025)
        np.testing.assert_allclose(result[:, 1], result[::-1, 1], atol=1e-10)
        self.assertTrue(np.all(result[[60, 140], 1] > 10))
        self.assertTrue(np.all(result[[0, 100, 200], 1] < 1))

    def test_local_minima_skip_empty_windows_on_sparse_axis(self):
        data = np.array([[100., 2.], [120., 7.], [121., 9.]])
        np.testing.assert_array_equal(preprocessing.calc_local_mins(data, 5), [[102.5, 2], [117.5, 7], [120.5, 7]])

    def test_gaussian_subtraction_preserves_impulse_and_clips_negative_residual(self):
        x = np.arange(11, dtype=float)
        y = np.ones_like(x)
        y[5] += 3
        result = tools.gaussian_backgroud_subtract(np.column_stack((x, y)), 1)
        expected = np.zeros_like(x)
        expected[5] = 1
        np.testing.assert_allclose(result[:, 1], expected)


class TestPeakDetection(unittest.TestCase):
    def test_ppm_window_uses_mass_distance_and_includes_its_right_bound(self):
        data = np.array([[999., 4.], [1000., 5.], [1001., 6.], [1004., 3.]])
        np.testing.assert_array_equal(tools.peakdetect(data, ppm=1000), [[999, 4], [1001, 6], [1004, 3]])
        np.testing.assert_array_equal(tools.peakdetect(data, ppm=0), data)

    def test_nonlinear_detection_accepts_window_and_threshold_without_config(self):
        data = np.array([[10., 2.], [10.3, 5.], [11.5, 3.], [13., 1.]])
        np.testing.assert_array_equal(tools.peakdetect_nonlinear(data, window=.5, threshold=.3),
                                      [[10.3, 5], [11.5, 3]])

    def test_noise_relative_threshold_handles_zero_and_single_positive_sample(self):
        data = np.array([[100., 0.], [101., 0.]])
        self.assertEqual(tools.peakdetect(data, threshold=2).size, 0)
        data[1, 1] = 1
        self.assertEqual(tools.peakdetect(data, threshold=2).size, 0)


if __name__ == "__main__":
    unittest.main()
