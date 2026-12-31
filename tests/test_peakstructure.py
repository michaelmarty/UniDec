import contextlib
import io
from types import SimpleNamespace
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from unidec.modules.peakstructure import Peak, Peaks, spectrum_peak_points


def make_peaks(*rows, **kwargs):
    peaks = Peaks()
    peaks.add_peaks(rows, **kwargs)
    return peaks


class TestPeakStructure(unittest.TestCase):
    def test_spectrum_peak_points_requires_both_assignment_tables(self):
        peak = Peak()
        for assignments, spectrum in ((None, [[50, 0.9]]), ([[50, 4]], None)):
            with self.subTest(assignments=assignments, spectrum=spectrum):
                peak.mztab, peak.mztab2 = assignments, spectrum
                self.assertIsNone(spectrum_peak_points(peak, 0.5))

    def test_text_exports_preserve_labels_alternates_and_file_metadata(self):
        peaks = make_peaks((100.123456, 50))
        peak = peaks.peaks[0]
        peak.label = "Sample 1"
        peak.altmatches = [100.123456, "unassigned"]
        peak.filename = "spectrum.raw"
        peak.filenumber = 2
        self.assertEqual(str(peak), peak.line_out("Full"))
        self.assertIn("100.123 unassigned ", str(peak))
        self.assertIn("100.123456 unassigned ", peak.line_out(rounding=None))
        self.assertEqual(peaks.copy("Basic"), "Mass\tHeight\tIntegral\n100.123\t50\t0\t\n")
        full = peaks.to_df(type="Full")
        self.assertEqual(full.loc[0, "Label"], "Sample 1")
        self.assertEqual(full.loc[0, "AltMatches"], "100.123 unassigned ")
        self.assertNotIn("Integral", full)
        self.assertNotIn("ErrorMean", full)
        files = peaks.to_df(type="FullFiles", drop_zeros=False)
        self.assertEqual(files.loc[0, "FileName"], "spectrum.raw")
        self.assertEqual(files.loc[0, "FileNumber"], "2")
        self.assertEqual(files.loc[0, "Integral"], "0")
        self.assertEqual(peaks.copy("Short"), "Mass\tHeight\n100.123\t50\t\n")

    def test_merging_peak_metadata_only_overrides_supplied_fields(self):
        existing = make_peaks((1, 2))
        source = make_peaks((3, 4))
        peak = source.peaks[0]
        peak.filename = "original.raw"
        peak.filenumber = 4
        self.assertIs(existing.merge_in_peaks(source), existing)
        self.assertIs(existing.peaks[-1], peak)
        self.assertEqual((peak.filename, peak.filenumber), ("original.raw", 4))
        existing.merge_in_peaks(source, filename="new.raw", filenumber=0)
        self.assertEqual((peak.filename, peak.filenumber), ("new.raw", 0))

    def test_isodec_conversion_sorts_peaks_and_sets_normalized_heights(self):
        isotope_peaks = SimpleNamespace(masses=[
            SimpleNamespace(monoiso=mass, apexintensity=height, mzs=[50, 51], mzints=[9, 3],
                            zs=[2], isodists=[[1, 0.5]], avgmass=mass + 0.3)
            for mass, height in ((104, 100), (100, 50))
        ])
        for mode, divisor in ((None, 1), (0, 1), (1, 100), (2, 1), (3, 98.5)):
            with self.subTest(mode=mode):
                peaks = Peaks()
                config = SimpleNamespace(peaknorm=mode, massbins=0.5) if mode is not None else None
                peaks.merge_isodec_pks(isotope_peaks, config)
                assert_allclose(peaks.masses, [100, 104])
                assert_allclose(peaks.heights, np.array([50, 100]) / divisor)
                self.assertEqual(peaks.massbins, 0 if config is None else 0.5)
                self.assertEqual(peaks.plen, 2)
                self.assertFalse(peaks.convolved)
                self.assertIsNone(peaks.composite)
                first = peaks.peaks[0]
                assert_array_equal(first.mztab, [[50, 9], [51, 3]])
                self.assertEqual(first.stickdat, [[1, 0.5]])
                self.assertEqual(first.zs, [2])
                self.assertEqual(first.avgmass, 100.3)
                self.assertEqual(first.label, "A")

        empty = Peaks()
        empty.merge_isodec_pks(SimpleNamespace(masses=[]), SimpleNamespace(peaknorm=1, massbins=0.5))
        self.assertEqual(empty.plen, 0)
        self.assertEqual(empty.norm, 1)
        assert_array_equal(empty.diffs_consecutive(), [])

    def test_plot_styles_decode_colormaps_cycle_labels_and_apply_dscore(self):
        peaks = make_peaks(*[(i, 2, i / 26) for i in range(27)], scores_included=True)
        peaks.default_params(b"viridis")
        self.assertEqual(peaks.colormap.name, "viridis")
        self.assertEqual(peaks.peaks[26].label, "A2")
        self.assertEqual(peaks.peaks[7].marker, peaks.peaks[0].marker)
        peaks.default_params("b'plasma'")
        self.assertEqual(peaks.colormap.name, "plasma")
        peaks.color_by_score()
        self.assertGreater(peaks.peaks[0].color[0], peaks.peaks[0].color[1])
        self.assertGreater(peaks.peaks[-1].color[1], peaks.peaks[-1].color[0])
        assert_array_equal(peaks.peaks[-1].color, peaks.peakcolors[-1])

    def test_formatting_oligomer_labels_and_using_fallback_for_large_counts(self):
        peaks = make_peaks((100, 5), (110, 6), (120, 7))
        peaks.default_params()
        labels = ["1[drug]1", "unassigned", "4[drug]0"]
        for peak, name in zip(peaks.peaks, labels):
            peak.label = name
        peaks.auto_format()
        self.assertEqual([p.marker for p in peaks.peaks], ["d", "o", "*"])
        assert_allclose([p.color for p in peaks.peaks], [[1, 1, 0], [1, 0, 0], [0.5, 0.5, 1]])
        self.assertEqual(peaks.peaks[-1].textmarker, peaks.textmarkers[-1])

    def test_mass_defects_and_differences_with_ignored_peaks(self):
        peaks = make_peaks((16, 1), (23, 1), (37, 1))
        for mode, numbers, defects in ((0, [2, 2, 4], [-0.4, 0.3, -0.3]), (1, [1, 2, 3], [0.6, 0.3, 0.7])):
            peaks.get_mass_defects(10, mode)
            assert_allclose([p.kendricknum for p in peaks.peaks], numbers)
            assert_allclose([p.kendrickdefect for p in peaks.peaks], defects)
        assert_array_equal(peaks.diffs_from(20), [-4, 3, 17])
        peaks.peaks[1].ignore = 1
        assert_array_equal(peaks.get_bool(), [True, False, True])
        assert_array_equal(peaks.diffs_consecutive(), [0, 0, 21])

    def test_integration_uses_each_peaks_own_fwhm_bounds(self):
        peaks = make_peaks((5, 8), (10, 9), (17, 3))
        for peak, interval in zip(peaks.peaks, ([4.5, 5.5], [9, 11], [])):
            peak.intervalFWHM = interval
        data = np.column_stack((np.arange(22), np.full(22, 2)))
        with contextlib.redirect_stdout(io.StringIO()) as out:
            peaks.integrate(data)
        assert_allclose(peaks.areas, [2, 6, 3])
        self.assertEqual([p.integralrange for p in peaks.peaks], [[4, 6], [8, 12], []])
        self.assertIn("Need to calc FWHM first", out.getvalue())
        peaks.integrate(data, lb=-2, ub=2)
        assert_allclose(peaks.areas, [6, 6, 6])
        with self.assertRaisesRegex(ValueError, "lower bound"):
            peaks.integrate(data, lb=2, ub=2)
        with self.assertRaisesRegex(ValueError, "lower bound"):
            peaks.integrate(data, lb=2, ub=1)
        peaks.integrate(data, lb=0, ub=2)
        assert_allclose(peaks.areas, [2, 2, 2])

    def test_extract_integration_uses_per_peak_axis_and_allows_full_range(self):
        peaks = make_peaks((5, 8), (10, 9))
        first, second = peaks.peaks
        first.extracts = [1, 4, 1]
        second.extracts = [1, 2, 4, 1]
        with contextlib.redirect_stdout(io.StringIO()):
            peaks.extract_integrate(n_stds=None)
        self.assertEqual(first.arearange, [0, 2])
        self.assertEqual(second.arearange, [0, 3])
        self.assertEqual([first.area, second.area], [2.5, 4.5])
        self.assertEqual([first.apexvar1, second.apexvar1], [1, 2])
        second.extracts = [1, 5, 1]
        with contextlib.redirect_stdout(io.StringIO()):
            peaks.extract_integrate(xvalues=np.array([1, 3, 5]), n_stds=0)
            self.assertEqual(second.arearange, [1, 5])
            self.assertEqual(second.area, 6)
            peaks.extract_integrate(xvalues=np.array([1, 3, 5]), n_stds=1)
        self.assertAlmostEqual(second.avgvar1, 3)
        assert_allclose(second.arearange, [3 - np.sqrt(8 / 7), 3 + np.sqrt(8 / 7)])
        self.assertEqual(second.area, 5)
