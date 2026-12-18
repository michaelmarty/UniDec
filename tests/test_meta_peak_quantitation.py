import unittest
from unittest.mock import patch

import numpy as np

from unidec.metaunidec.mudeng import MetaUniDec
from unidec.metaunidec.mudstruct import Spectrum


class TestMetaUniDecPeakQuantitation(unittest.TestCase):
    def setUp(self):
        self.engine = MetaUniDec()
        self.engine.config.massbins = 1.0
        self.engine.config.peaknorm = 0
        self.engine.config.exnorm = 0
        for index, peaks in enumerate((
            [[100.0, 4.0, 0.9], [110.0, 2.0, 0.5]],
            [[100.2, 6.0, 0.9], [112.0, 3.0, 0.8]],
            [],
        )):
            spectrum = Spectrum("ms_dataset", str(index), self.engine)
            spectrum.peaks = np.array(peaks, dtype=float).reshape(-1, 3)
            spectrum.pks.add_peaks(spectrum.peaks, scores_included=True)
            self.engine.data.spectra.append(spectrum)

    def _set_collection_peaks(self):
        combined = self.engine.combine_scanpeaks()
        self.engine.pks.add_peaks(combined, scores_included=True)

    def _assert_extractions(self, expected):
        np.testing.assert_allclose(self.engine.data.exgrid, expected)
        np.testing.assert_allclose([peak.extracts for peak in self.engine.pks.peaks], expected)

    def test_merge_close_peaks_and_keep_peaks_at_window_boundary_distinct(self):
        for mode, expected_heights in (
            (0, [10, 2, 3]),
            (1, [1, 0.2, 0.3]),
            (2, [10 / 15, 2 / 15, 3 / 15]),
        ):
            with self.subTest(peaknorm=mode):
                self.engine.config.peaknorm = mode
                combined = self.engine.combine_scanpeaks()

                np.testing.assert_allclose(combined[:, 0], [100.1, 110, 112])
                np.testing.assert_allclose(combined[:, 1], expected_heights)
                np.testing.assert_allclose(combined[:, 2], [0.9, 0.5, 0.8])
                self.assertEqual(
                    [[peak.index for peak in spectrum.pks.peaks] for spectrum in self.engine.data.spectra],
                    [[0, 1], [0, 2], []],
                )

    def test_scan_extractions_normalize_by_spectrum_or_peak(self):
        self._set_collection_peaks()
        # Include a peak with no assigned intensity to exercise a zero row.
        self.engine.pks.add_peaks([[130, 1, 0.7]], scores_included=True)
        self.engine.data.exgrid = np.zeros((4, 3))
        for mode, expected in (
            (0, [[4, 6, 0], [2, 0, 0], [0, 3, 0], [0, 0, 0]]),
            (1, [[1, 1, 0], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0]]),
            (2, [[2 / 3, 2 / 3, 0], [1 / 3, 0, 0], [0, 1 / 3, 0], [0, 0, 0]]),
            (3, [[2 / 3, 1, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]]),
            (4, [[0.4, 0.6, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]]),
        ):
            with self.subTest(exnorm=mode):
                self.engine.config.exnorm = mode
                self.engine.scanpeaks_extracts()
                self._assert_extractions(expected)

    def test_empty_extraction_grid_requests_native_scan_peaks(self):
        self._set_collection_peaks()
        with (
            patch.object(self.engine, "sum_masses") as sum_masses,
            patch("unidec.metaunidec.mudeng.metaunidec_call", return_value=0) as native_call,
            patch.object(self.engine.data, "import_hdf5") as reload_data,
        ):
            self.engine.scanpeaks_extracts()

        sum_masses.assert_called_once_with()
        native_call.assert_called_once_with(self.engine.config, "-scanpeaks")
        reload_data.assert_called_once_with()
        self._assert_extractions([[4, 6, 0], [2, 0, 0], [0, 3, 0]])

    def test_score_filter_keeps_matching_rows_and_renormalizes(self):
        self._set_collection_peaks()
        self.engine.data.exgrid = np.zeros((3, 3))
        self.engine.scanpeaks_extracts()
        self.engine.config.exnorm = 2

        with (
            patch("unidec.metaunidec.mudeng.ud.peaks_error_FWHM"),
            patch.object(self.engine, "peaks_error_replicates"),
            patch.object(self.engine, "export_params"),
        ):
            self.engine.filter_peaks(minscore=0.5)

        np.testing.assert_allclose(self.engine.pks.masses, [100.1, 112])
        np.testing.assert_allclose(self.engine.pks.heights, [10, 3])
        np.testing.assert_allclose([peak.dscore for peak in self.engine.pks.peaks], [0.9, 0.8])
        self._assert_extractions([[1, 2 / 3, 0], [0, 1 / 3, 0]])

    def test_score_filter_clears_peaks_when_none_exceeds_cutoff(self):
        self._set_collection_peaks()
        with patch.object(self.engine, "export_params") as export_params:
            self.engine.filter_peaks(minscore=1.0)

        self.assertEqual(self.engine.pks.plen, 0)
        export_params.assert_not_called()
