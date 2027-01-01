import unittest
from unittest.mock import call, patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from unidec.modules import isotopetools


class TestIsotopeTools(unittest.TestCase):
    def test_reference_isotope_mass_and_abundance(self):
        self.assertEqual(isotopetools.isotopes[0, 1, 0], 13.0033548)
        self.assertEqual(isotopetools.isotopes[1, 1, 1], 0.015)

    def test_fast_envelope_filters_and_converts_signed_charges(self):
        raw = np.array([[800., 1.], [801., 0.25], [802., 0.1]])
        for charge in (2, -2, 0):
            with self.subTest(charge=charge), patch.object(
                isotopetools.isogen, "isodist", return_value=raw
            ) as distribution:
                result, neutral = isotopetools.fast_calc_averagine_isotope_dist(
                    800, charge, adductmass=1.5, isolen=16, threshold=0.1,
                    averagine_type="RNA", return_neutral=True,
                )
            distribution.assert_called_once_with(800, type="RNA", isolen=16, method="FFT")
            assert_array_equal(neutral, [[800., 1.], [801., 0.25]])
            expected = (raw[:2, 0] + charge * 1.5) / abs(charge) if charge else raw[:2, 0]
            assert_allclose(result[:, 0], expected)
            assert_array_equal(result[:, 1], neutral[:, 1])
            self.assertFalse(np.shares_memory(result, neutral))
        assert_array_equal(raw[:, 0], [800, 801, 802])

    def test_fast_envelope_converts_every_nonzero_charge(self):
        raw = np.array([[1000., 1.], [1001., .5]])
        for charge, expected in ((0, [1000, 1001]), (1, [1001, 1002]), (-1, [999, 1000]), (-2, [499, 499.5])):
            with self.subTest(charge=charge), patch.object(isotopetools.isogen, "isodist", return_value=raw.copy()):
                result = isotopetools.fast_calc_averagine_isotope_dist(1000, charge=charge, adductmass=1)
                assert_allclose(result[:, 0], expected)

    def test_fast_envelope_with_real_isogen_has_isotope_spacing(self):
        result = isotopetools.fast_calc_averagine_isotope_dist(1000, charge=2, isolen=16)
        self.assertGreater(len(result), 1)
        self.assertLess(len(result), 16)
        self.assertAlmostEqual(result[0, 1], 1)
        assert_allclose(np.diff(result[:, 0]), 1.0033 / 2, atol=1e-4)

    def test_averagine_formula_omits_zero_counts(self):
        for mass, formula, counts in (
            (0, "", [0, 0, 0, 0, 0]),
            (10, "H1", [0, 1, 0, 0, 0]),
            (50000, "C2222H3491N611O665S19", [2222, 3491, 611, 665, 19]),
        ):
            with self.subTest(mass=mass):
                actual_formula, mono, actual_counts = isotopetools.makemass(mass)
                self.assertEqual(actual_formula, formula)
                assert_array_equal(actual_counts, counts)
                expected_mono = np.dot(counts, [12., 1.007825, 14.003074, 15.9949146, 31.9720707])
                self.assertAlmostEqual(mono, expected_mono)

    def test_isojim_builds_chnos_and_chnop_formulas(self):
        result = np.array([[800., 1.], [801., 0.2]])
        with patch.object(isotopetools.isogen, "isodist", return_value=result) as distribution:
            counts = [2, 4, 0, 1, 3]
            assert_array_equal(isotopetools.isojim(counts, 2), [1, 0.2])
            assert_array_equal(isotopetools.isojim_rna(counts, 2), [1, 0.2])
        self.assertEqual(distribution.call_args_list, [
            call("C2H4O1S3", type="ATOM", isolen=2, method="FFT"),
            call("C2H4O1P3", type="ATOM", isolen=2, method="FFT"),
        ])
        for calculate in (isotopetools.isojim, isotopetools.isojim_rna):
            result = calculate([1, 0, 0, 0, 0], 8)
            self.assertEqual(result.shape, (8,))
            assert_allclose(result[:2], [1, 0.011 / 0.989], atol=0.001)
            assert_allclose(result[2:], 0, atol=1e-10)

    def test_legacy_envelope_alignment_charge_and_crop(self):
        intensities = np.array([0.4, 1, 0.005, 0.2])
        with patch.object(isotopetools, "isojim", return_value=intensities) as distribution:
            mono = isotopetools.calc_averagine_isotope_dist(1000, mono=True, charge=0, length=4)
            apex = isotopetools.calc_averagine_isotope_dist(1000, adductmass=None, length=4)
            auto = isotopetools.calc_averagine_isotope_dist(1000, charge="Auto", adductmass=0, length=4)
            explicit = isotopetools.calc_averagine_isotope_dist(1000, charge="2", adductmass=1, crop=True, length=4)
            negative = isotopetools.calc_averagine_isotope_dist(1000, charge=-2, adductmass=1, length=4)
            self.assertEqual(isotopetools.get_apex_mono_diff(1000), 1)
        assert_array_equal(distribution.call_args_list[0].args[0], [44, 70, 12, 13, 0])
        self.assertEqual(distribution.call_args_list[0].args[1], 4)
        assert_array_equal(mono[:, 0], [1000, 1001, 1002, 1003])
        assert_array_equal(apex[:, 0], [999, 1000, 1001, 1002])
        assert_array_equal(apex[:, 1], intensities)
        assert_allclose(auto[:, 0], apex[:, 0] / (0.0467 * 1000**0.533))
        assert_allclose(explicit, [[500.5, 0.4], [501, 1], [502, 0.2]])
        assert_allclose(negative[:, 0], [498.5, 499, 499.5, 500])

    def test_apex_offset_prediction_and_python_reference(self):
        self.assertEqual(isotopetools.predict_apex_mono_diff(100), 0)
        self.assertEqual(isotopetools.predict_apex_mono_diff(5000), 3)
        # Exercise the Python body as well as the compiled path for line tracing.
        correct = getattr(isotopetools.correct_avg, "py_func", isotopetools.correct_avg)
        assert_array_equal(correct(np.array([[10., 1.], [11., 3.]]), 15), [[14, 1], [15, 3]])
