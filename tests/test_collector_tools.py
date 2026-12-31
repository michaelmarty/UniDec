import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from unidec.modules import collector_tools
from unidec.tools import get_z_offset


class TestCollectorTools(unittest.TestCase):
    def test_charge_range_reads_current_and_older_files(self):
        with TemporaryDirectory() as directory:
            path = Path(directory, "conf.dat")
            path.write_text("input a.txt\n\nstartz 3\nendz 7\nnumz 99\n", encoding="utf-8")
            self.assertEqual(collector_tools.read_charge_range(path), (3, 7))
            self.assertEqual(collector_tools.read_charge_range(path, allow_numz=True), (3, 7))
            path.write_text("startz 3\nnumz 4\n", encoding="utf-8")
            self.assertEqual(collector_tools.read_charge_range(path, allow_numz=True), (3, 6))
            with self.assertRaises(KeyError):
                collector_tools.read_charge_range(path)

    def test_charge_selection_uses_one_charge_or_an_inclusive_offset_range(self):
        mass, grid = np.array([10000., 20000.]), np.arange(1., 7.)  # charges 4, 5, and 6
        assert_array_equal(collector_tools.select_charge_intensity(mass, grid, 4, 6, "5"), [2, 5])
        with self.assertRaisesRegex(ValueError, "outside 4–6"):
            collector_tools.select_charge_intensity(mass, grid, 4, 6, "7")
        low, high = float(get_z_offset(mass[0], 4)), float(get_z_offset(mass[0], 5))
        for text in (f"N{low!r}:{high!r}", f"N{high!r}:{low!r}"):
            result = collector_tools.select_charge_intensity(mass, grid, 4, 6, text)
            self.assertEqual(result[0], 3)  # both limits are included
        assert_array_equal(collector_tools.select_charge_intensity(mass, grid, 4, 6, "N-99:99"), [6, 15])

    def test_spectra_are_cropped_before_normalizing_and_scaling(self):
        data = np.array([[1., 100.], [2., 2.], [3., 4.], [4., 50.]])
        result = collector_tools.prepare_spectrum(data.copy(), [2, 3], True, 10)
        assert_array_equal(result, [[2, 5], [3, 10]])
        assert_array_equal(collector_tools.prepare_spectrum(data.copy()), data)
        assert_array_equal(collector_tools.prepare_spectrum(np.zeros((2, 2)), normalize=True), np.zeros((2, 2)))
        self.assertEqual(collector_tools.prepare_spectrum(np.array([]), [2, 3], True, 10).shape, (0, 2))
        self.assertEqual(collector_tools.prepare_spectrum(data.copy(), [8, 9], True, 10).shape, (0, 2))

    def test_joined_targets_are_added_and_rows_normalized(self):
        data = np.array([[0., 9.], [1., 3.], [2., 5.], [3., 8.], [4., 9.]])
        values = collector_tools.extract_targets(data, ["1", "2;3"], 0)
        assert_array_equal(values, [3, 13])
        assert_allclose(collector_tools.normalize_rows(np.array([values, [0, 0]])), [[3 / 16, 13 / 16], [0, 0]])

    def test_summed_and_flattened_spectra_keep_axes_aligned(self):
        grid = np.array([[[10., 1.], [11., 2.]], [[10., 3.], [11., 4.]]])
        assert_array_equal(collector_tools.sum_spectra(grid), [[10, 4], [11, 6]])
        assert_array_equal(collector_tools.spectra_to_triplets(grid, [5, 6]),
                           [[10, 5, 1], [10, 6, 3], [11, 5, 2], [11, 6, 4]])

    def test_charge_grid_is_cropped_normalized_and_compressed(self):
        axis, grid = np.arange(4.), np.array([9., 9., 1., 2., 3., 4., 9., 9.])
        assert_allclose(collector_tools.charge_grid_triplets(axis, grid, 2, 3, [1, 2], True),
                        [[1, 2, .25], [1, 3, .5], [2, 2, .75], [2, 3, 1]])
        compressed = collector_tools.charge_grid_triplets(axis, grid, 2, 3, compress=2)
        assert_allclose(compressed, [[.5, 2, 5], [.5, 3, 5.5], [2.5, 2, 6], [2.5, 3, 6.5]])
        assert_array_equal(grid, [9, 9, 1, 2, 3, 4, 9, 9])

    def test_precursor_weights_use_a_point_or_the_open_window(self):
        spectrum = np.array([[1., 9.], [2., 2.], [3., 4.], [4., 9.]])
        # The window from 1 to 4 holds only the points at 2 and 3, with an area of 3.
        assert_allclose(collector_tools.precursor_weights(spectrum, [2.1, 2.5], [0, 1.5]), [2 / 3, 1])
        assert_array_equal(collector_tools.precursor_weights(spectrum * [1, 0], [2], [0]), [0])
        self.assertEqual(collector_tools.precursor_weights(spectrum, [], []).size, 0)

    def test_axis_value_prefers_the_chosen_name_then_older_names(self):
        attrs = {"Time": "2.5", "var1": 7, "Collision Voltage": 30}
        self.assertEqual(collector_tools.read_axis_value(attrs, "Time", 4), (2.5, "Time"))
        self.assertEqual(collector_tools.read_axis_value(attrs, "Dose", 4), (7, "var1"))
        self.assertEqual(collector_tools.read_axis_value({"Collision Voltage": 30}, "Dose", 4),
                         (30, "Collision Voltage"))
        self.assertEqual(collector_tools.read_axis_value({"var1": "high"}, "Dose", 4), (4, "var1"))
        self.assertEqual(collector_tools.read_axis_value({}, "Dose", 4), (4, None))

    def test_replicates_keep_only_shared_values_in_order(self):
        extracts = [np.array([3., 1., 2.]), np.array([10., 20., 40.])]
        charges = [np.array([6., 4., 5.]), np.array([7., 8., 9.])]
        axis, values, charge = collector_tools.align_replicates([[3, 1, 2], [1, 2, 4]], extracts, charges)
        assert_array_equal(axis, [1, 2])
        assert_array_equal(values, [[1, 2], [10, 20]])
        assert_array_equal(charge, [[4, 5], [7, 8]])

    def test_replicates_with_close_values_are_grouped_without_changing_the_input(self):
        axes = [[0., 10., 20.], [1., 12.5, 21.]]  # the median spacing of 10 gives a limit of 2
        values = [np.arange(3.), np.arange(3.) + 5]
        axis, extracts, _ = collector_tools.align_replicates(axes, values, values)
        assert_array_equal(axis, [.5, 20.5])
        assert_array_equal(extracts, [[0, 2], [5, 7]])
        self.assertEqual(axes, [[0, 10, 20], [1, 12.5, 21]])
        for unrelated in ([[0., 10.], [5., 15.]], [[0.], [5.]]):
            self.assertIsNone(collector_tools.align_replicates(unrelated, values, values))


if __name__ == "__main__":
    unittest.main()
