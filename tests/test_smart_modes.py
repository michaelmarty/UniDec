"""Public smart-binning dispatch and settings contracts."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from unidec import batch, tools
from unidec.modules import preprocessing
from unidec.modules.unidecstructure import UniDecConfig


class TestSmartModes(unittest.TestCase):
    def test_hand_computed_profiles_through_public_linearize(self):
        raw = np.array([[1, 2], [2, 6], [3, 4], [4, 6], [5, 2]], dtype=float)
        # Cells end at 1, 1.5, 2.5, 3.5, 4.5, 5; sum overlaps with bin edges.
        cases = ((5, .5, [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5],
                  [1, 2.5, 3, 2.5, 2, 2.5, 3, 2.5, 1]),
                 (6, 1, [1, 2, 4, 8], [2, 8, 10, 0]))
        for mode, width, axis, counts in cases:
            for linearize in (tools.linearize, preprocessing.linearize):
                with self.subTest(mode=mode, function=linearize.__module__):
                    result = linearize(raw, width, mode)
                    np.testing.assert_allclose(result, np.column_stack((axis, counts)), atol=1e-12)
                    self.assertAlmostEqual(result[:, 1].sum(), 20)

    def test_centroids_use_integration_on_the_same_bracketing_axis(self):
        raw = np.array([[1, 0], [2, 8], [3, 0], [4, 0], [5, 0]], dtype=float)
        # A point at 2 is on a bin center for either axis; it must not spread.
        for mode, axis, counts in ((5, [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5],
                                    [0, 0, 8, 0, 0, 0, 0, 0, 0]),
                                   (6, [1, 2, 4, 8], [0, 8, 0, 0])):
            with self.subTest(mode=mode):
                width = .5 if mode == 5 else 1
                np.testing.assert_allclose(tools.linearize(raw, width, mode),
                                           np.column_stack((axis, counts)), atol=1e-12)
        raw = np.array([[1.2, 0], [2.2, 8], [3.2, 0]])
        for mode, expected in ((5, [[1, 0], [2, 6.4], [3, 1.6], [4, 0]]),
                               (6, [[1, 0], [2, 7.2], [4, .8]])):
            np.testing.assert_allclose(tools.linearize(raw, 1, mode), expected, atol=1e-12)

    def test_short_zero_and_nonpositive_axes(self):
        for raw in (np.empty((0, 2)), np.array([[2., 7.]])):
            for mode in (5, 6):
                np.testing.assert_array_equal(tools.linearize(raw, 1, mode), raw)
        for raw in (np.array([[-2., 2], [-1, 4], [0, 2]]),
                    np.array([[0., 2], [1, 4], [2, 2]]),
                    np.array([[1., 0], [2, 0]])):
            for mode in (5, 6):
                result = tools.linearize(raw, .5, mode)
                self.assertAlmostEqual(result[:, 1].sum(), raw[:, 1].sum())
                self.assertTrue(np.all(np.isfinite(result)))

    def test_legacy_modes_keep_literal_values_and_nonlinear_default(self):
        raw = np.array([[1., 10], [2, 20], [3, 30], [4, 40], [5, 50]])
        expected = {0: [[1, 10], [2, 20], [3, 30], [4, 40], [5, 50]],
                    1: [[1, 10], [2, 35], [4, 92.5], [8, 12.5]],
                    3: [[1, 10], [2, 20], [3, 30], [4, 40]],
                    4: [[1, 10], [2, 20], [4, 40]]}
        for mode, values in expected.items():
            np.testing.assert_array_equal(tools.linearize(raw, 1, mode), values)
        config = UniDecConfig()
        config.minmz = config.maxmz = None
        config.mzbins = 2
        config.datanorm = 0
        np.testing.assert_array_equal(tools.dataprep(raw, config, silent=True),
                                      [[1.5, 15], [3.5, 35], [5, 50]])

    def test_new_modes_round_trip_text_presets_hdf5_and_batch_csv(self):
        self.assertEqual(UniDecConfig().linflag, 2)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            csv = root / 'batch.csv'
            pd.DataFrame({'Config Data Lintype': [5, 6]}).to_csv(csv, index=False)
            for row, mode in zip(pd.read_csv(csv).to_dict('records'), (5, 6)):
                source = UniDecConfig()
                batch.set_param_from_row(SimpleNamespace(config=source), row)
                self.assertEqual(source.linflag, mode)
                for name in ('conf.dat', 'preset.dat'):
                    path = root / name
                    source.config_export(str(path))
                    restored = UniDecConfig()
                    restored.config_import(str(path))
                    self.assertEqual(restored.linflag, mode)
                path = str(root / 'config.hdf5')
                source.write_hdf5(path)
                restored = UniDecConfig()
                restored.read_hdf5(path)
                self.assertEqual(restored.linflag, mode)


if __name__ == '__main__':
    unittest.main()
