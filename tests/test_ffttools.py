import unittest
from contextlib import redirect_stdout
from io import StringIO

import numpy as np

from unidec import tools
from unidec.modules import ffttools


class TestSpectrumFFT(unittest.TestCase):
    def setUp(self):
        x = np.arange(32, dtype=float)
        self.spectrum = np.column_stack((x, np.cos(2 * np.pi * x / 8)))

    def test_fft_and_zero_padded_real_fft_frequency_axes(self):
        transformed, phases = tools.fft(self.spectrum, phases=True)
        np.testing.assert_allclose(transformed[:, 0], np.fft.fftfreq(32))
        np.testing.assert_array_equal(np.flatnonzero(transformed[:, 1] > 0.99), [4, 28])
        np.testing.assert_allclose(phases[[4, 28]], 0, atol=1e-12)
        np.testing.assert_array_equal(tools.fft(self.spectrum), transformed)

        real = tools.rfft(self.spectrum, nmult=2)
        np.testing.assert_allclose(real[:, 0], np.fft.rfftfreq(64))
        self.assertEqual(real[np.argmax(real[:, 1]), 0], 0.125)

    def test_double_fft_preserves_intermediates_and_repeat_spacing(self):
        for kwargs in ({"preprocessed": True}, {"binsize": 1}, {"binsize": 1, "pad": 64}):
            with self.subTest(kwargs=kwargs):
                spacing, selected, first, second = tools.fft_process(self.spectrum, diffrange=[4, 12], **kwargs)
                short_spacing, short_selected = tools.double_fft_diff(self.spectrum, diffrange=[4, 12], **kwargs)
                self.assertEqual(short_spacing, spacing)
                self.assertAlmostEqual(spacing, 8, delta=1)
                np.testing.assert_array_equal(short_selected, selected)
                np.testing.assert_array_equal(selected, second[(second[:, 0] > 4) & (second[:, 0] < 12)])
                self.assertEqual(first.shape, second.shape)
                self.assertEqual(len(first), 65 if "pad" in kwargs else 32)

    def test_windowed_grids_preserve_coordinate_and_intensity_order(self):
        prepared = tools.pad_two_power(tools.linearize(self.spectrum, 1, 3))
        centers = [0, 16]
        for grid, transform, bounds in (
            (tools.win_fft_grid, tools.windowed_fft, [4, 12]),
            (tools.win_fft_grid_single, tools.windowed_fft_single, [5, 11]),
        ):
            for normalize in (True, False):
                with self.subTest(grid=grid.__name__, normalize=normalize):
                    expected = []
                    for center in centers:
                        _, trace = transform(prepared, center, 6, diffrange=bounds, norm=normalize)
                        expected.extend((center, frequency, strength) for frequency, strength in trace)
                    actual = grid(self.spectrum, 1, 16, 6, bounds, norm=normalize)
                    np.testing.assert_allclose(actual, expected)

    def test_pad_to_requested_length_preserves_samples_and_step(self):
        spectrum = np.array([[10.0, 2.0], [10.5, 3.0], [11.0, 5.0]])
        expected = [[10, 2], [10.5, 3], [11, 5], [11.5, 0], [12, 0]]
        np.testing.assert_array_equal(ffttools.pad_data_length(spectrum, 5), expected)
        for length in (2, 3):
            with self.subTest(length=length):
                np.testing.assert_array_equal(ffttools.pad_data_length(spectrum, length), spectrum)

    def test_default_repeat_spacing_ranges(self):
        x = np.arange(6000, dtype=float)
        spectrum = np.column_stack((x, np.cos(2 * np.pi * x / 750)))
        spacing, selected = ffttools.fft_diff(spectrum)
        self.assertAlmostEqual(spacing, 750)
        self.assertTrue(np.all((selected[:, 0] > 1 / 1000) & (selected[:, 0] < 1 / 500)))

        spacing, selected, _, _ = ffttools.fft_process(spectrum, preprocessed=True)
        self.assertAlmostEqual(spacing, 750)
        np.testing.assert_array_equal(selected[:, 0], np.arange(601, 900))

        spacing, selected = ffttools.windowed_fft(spectrum, 3000, 1000, norm=False)
        self.assertEqual(spacing, selected[np.argmax(selected[:, 1]), 0])
        np.testing.assert_allclose(selected[:, 0], np.arange(741, 770))

    def test_win_fft_diff_centers_window_on_smoothed_signal(self):
        x = np.arange(8193, dtype=float)
        center = 4096
        signal = np.exp(-0.5 * ((x - center) / 800) ** 2) * (1 + np.cos(2 * np.pi * (x - center) / 750))
        spectrum = np.column_stack((x, signal))
        original = spectrum.copy()
        output = StringIO()
        with redirect_stdout(output):
            spacing, selected = ffttools.win_fft_diff(spectrum, binsize=1, sigma=900, diffrange=[700, 800], norm=False)

        expected_spacing, expected_trace = ffttools.windowed_fft(
            spectrum[:-1], center, 900, diffrange=[700, 800], norm=False,
        )
        self.assertEqual(spacing, expected_spacing)
        np.testing.assert_allclose(selected, expected_trace)
        np.testing.assert_array_equal(spectrum, original)
        self.assertIn("Difference:", output.getvalue())

    def test_windowed_fft_single_default_range_finds_short_repeat(self):
        spacing, selected = ffttools.windowed_fft_single(self.spectrum, 16, 8)
        frequencies = np.fft.fftfreq(len(self.spectrum))
        self.assertAlmostEqual(spacing, 8)
        np.testing.assert_allclose(selected[:, 0], frequencies[frequencies > 1 / 10])
        self.assertTrue(np.isfinite(selected[:, 1]).all())
