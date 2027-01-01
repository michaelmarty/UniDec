import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

from unidec import tools
from unidec.modules import matchtools, peakstructure


def make_peaks(masses, heights=None, integrals=None):
    if heights is None:
        heights = np.ones(len(masses))
    peaks = peakstructure.Peaks()
    peaks.add_peaks(np.column_stack((masses, heights)))
    if integrals is not None:
        for peak, integral in zip(peaks.peaks, integrals):
            peak.integral = integral
    return peaks


class TestOligomerMatching(unittest.TestCase):
    def test_isolated_match_tolerance_and_counts(self):
        oligomers = [[100, 10, 1, 2, "Tag"]]
        masses, indexes = tools.make_all_matches(oligomers)
        np.testing.assert_array_equal(masses, [110, 120])
        np.testing.assert_array_equal(indexes, [[0], [1]])

        peaks = make_peaks([110.5, 121])
        matches, counts = tools.match(peaks, masses, indexes, oligomers, tolerance=1, return_numbers=True)
        np.testing.assert_array_equal(matches[:3].astype(float), [[110.5, 121], [110, 120], [0.5, 1]])
        np.testing.assert_array_equal(matches[3], ["1[Tag] ", ""])
        np.testing.assert_array_equal(counts, [[1], [0]])
        self.assertEqual(
            [(peak.label, peak.match, peak.matcherror) for peak in peaks.peaks],
            [("1[Tag] ", 110, 0.5), ("", 120, 1)],
        )

        unrestricted = tools.match(peaks, masses, indexes, oligomers)
        np.testing.assert_array_equal(unrestricted[3], ["1[Tag] ", "2[Tag] "])

    def test_combined_glyco_matches_keep_masses_and_indexes_aligned(self):
        oligomers = [[100, 10, 0, 1, "SA"], [0, 20, 0, 1, "Hex"], [0, 30, 0, 1, "GlcNAc"]]
        masses, indexes = tools.make_all_matches(oligomers)
        np.testing.assert_array_equal(masses, [100, 130, 120, 150, 110, 140, 130, 160])
        self.assertEqual(tools.get_glyco_indexes(np.array(oligomers)), (0, 1, 2, -1))

        masses, indexes = tools.pair_glyco_matches(masses, indexes, oligomers)
        np.testing.assert_array_equal(masses, [100, 130, 120, 150, 160])
        np.testing.assert_array_equal(indexes, [[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1], [1, 1, 1]])

    def test_combine_and_combine_all_keep_distinct_mass_filters(self):
        oligomers = np.array([[0, 10, -1, 1, "Tag"]])
        self.assertEqual(tools.combine(oligomers), [10])
        masses, indexes = tools.combine_all(oligomers)
        np.testing.assert_array_equal(masses, [-10, 10])
        np.testing.assert_array_equal(indexes, [[0], [2]])

    def test_isolated_matches_skip_nonpositive_masses_and_label_unnamed_oligomer(self):
        oligomers = [[0, 10, -1, 1, ""], [100, 0, 0, 0, "Other"]]
        masses, indexes = matchtools.make_isolated_match(oligomers)
        np.testing.assert_array_equal(masses, [10, 100])
        np.testing.assert_array_equal(indexes, [[2, 0], [1, 0]])
        self.assertEqual(matchtools.index_to_oname(indexes[0], [-1, 0], ["", "Other"]), "1")

    def test_isolated_matches_only_label_the_active_oligomer(self):
        oligomers = [[0, 100, 1, 1, "A"], [0, 1000, 2, 2, "B"]]
        masses, indexes = matchtools.make_isolated_match(oligomers)
        np.testing.assert_array_equal(masses, [100, 2000])
        self.assertEqual(
            [matchtools.index_to_oname(index, [1, 2], ["A", "B"]) for index in indexes],
            ["1[A] ", "2[B] "],
        )

    def test_glycan_filter_handles_absent_sugars_and_reports_fucose(self):
        for name, expected_indexes, expected_masses in (
            ("SA", (0, -1, -1, 1), [100]),
            ("Hex", (-1, 0, -1, 1), [100, 110]),
            ("GlcNAc", (-1, -1, 0, 1), [100, 110]),
        ):
            with self.subTest(sugar=name):
                oligomers = np.array([[100, 10, 0, 1, name], [0, 0, 0, 0, "Fuc"]])
                output = StringIO()
                with redirect_stdout(output):
                    indexes = matchtools.get_glyco_indexes(oligomers, printoutput=True)
                self.assertEqual(indexes, expected_indexes)
                self.assertIn("Fucose Name: Fuc 1", output.getvalue())
                masses, indexes = matchtools.make_all_matches(oligomers)
                masses, indexes = matchtools.pair_glyco_matches(masses, indexes, oligomers)
                np.testing.assert_array_equal(masses, expected_masses)
                np.testing.assert_array_equal(indexes, [[i, 0] for i in range(len(expected_masses))])


class TestModificationParsing(unittest.TestCase):
    def test_fixed_mod_missing_or_invalid_count_defaults_to_one(self):
        for entry in ({"Mass": 5, "Name": "Tag"}, {"Mass": 5, "Name": "Tag", "Number": "bad"}):
            with self.subTest(entry=entry):
                self.assertEqual(matchtools.parse_fmoddf(pd.DataFrame([entry])), (5, "+1[Tag]"))

    def test_fixed_variable_and_global_modifications(self):
        fixed = pd.DataFrame([
            {"Mass": 10.0, "Name": "A", "Number": 2},
            {"Mass": 5.0, "Name": "B"},
        ])
        mass, name = matchtools.parse_fmoddf(fixed)
        self.assertEqual(mass, 25.0)
        self.assertEqual(name, "+2.0[A]+1[B]")

        variable = pd.DataFrame({"Mass": [0.0, 3.0], "Name": ["Unmodified", "Ox"]})
        masses, names = matchtools.parse_vmoddf(variable)
        np.testing.assert_array_equal(masses, [0.0, 3.0])
        np.testing.assert_array_equal(names, ["Unmodified", "Ox"])

        for value, expected in (("7.5", 7.5), (np.nan, 0), ("bad", 0)):
            with self.subTest(value=value):
                self.assertEqual(matchtools.parse_global_fixed_mod({"Global Fixed Mod": value}), expected)

    def test_fixed_modifications_apply_to_selected_sequence(self):
        fixed = pd.DataFrame([{"Mass": 10.0, "Name": "Tag", "Number": 2}])
        row = {
            "Sequence 1": 100.0,
            "Sequence 2": 200.0,
            "Apply Fixed Mods": "Seq1",
            "Correct": "Seq1+Seq2",
        }
        masses, labels = matchtools.calc_pairs(row, fmoddf=fixed)
        np.testing.assert_array_equal(masses, [320.0])
        np.testing.assert_array_equal(labels, ["Correct"])

    def test_sequence_chemistry_uses_average_disulfide_and_pyroglutamate_masses(self):
        """Selected cysteines lose H; N-terminal E/Q lose H2O/NH3 case-insensitively."""
        for sequence, kwargs, expected in (
            ("AC", {"all_cyst_ox": True}, 191.22),
            ("ACC", {"all_cyst_ox": True}, 293.36),
            ("EAAA", {"pyroglu": True}, 342.35),
            ("eaaa", {"pyroglu": True}, 342.35),
            ("QAAA", {"pyroglu": True}, 342.35),
            ("qaaa", {"pyroglu": True}, 342.35),
        ):
            with self.subTest(sequence=sequence):
                self.assertAlmostEqual(matchtools.calc_pep_mass(sequence, **kwargs), expected, delta=0.01)

        masses, labels = matchtools.calc_pairs({
            "Sequence 1": "qac",
            "Disulfides Oxidized": "Seq1",
            "PyroGlu": True,
            "Correct": "Seq1",
        })
        np.testing.assert_allclose(masses, [302.33], atol=0.01, rtol=0)
        np.testing.assert_array_equal(labels, ["Correct"])

    def test_pairing_accepts_spreadsheet_pyroglu_values(self):
        for setting, expected in (("TRUE", 303.33), ("false", 320.36), ("invalid", 320.36),
                                  (None, 320.36), (1, 320.36)):
            with self.subTest(setting=setting):
                row = {"Sequence 1": "QAC", "Correct": "Seq1", "PyroGlu": setting}
                masses, labels = matchtools.calc_pairs(row)
                np.testing.assert_allclose(masses, [expected], atol=0.01, rtol=0)
                np.testing.assert_array_equal(labels, ["Correct"])

    def test_pairing_applies_all_and_none_selectors(self):
        fixed = pd.DataFrame([{"Mass": 5, "Name": "Tag", "Number": 1}])
        for selector, expected in (("All", 196.22), ("None", 192.23)):
            with self.subTest(selector=selector):
                row = {
                    "Sequence 1": "AC", "Correct": "Seq1", "Disulfides Oxidized": selector,
                    "Apply Fixed Mods": selector,
                }
                masses, _ = matchtools.calc_pairs(row, fmoddf=fixed)
                np.testing.assert_allclose(masses, [expected], atol=0.01, rtol=0)

    def test_sequence_ten_selectors_leave_sequence_one_unmodified(self):
        row = {f"Sequence {index}": "AC" for index in range(1, 11)}
        row.update({"Correct": "Seq1", "Also Correct": "Seq10",
                    "Disulfides Oxidized": "Seq10", "Apply Fixed Mods": "Seq10"})
        fixed = pd.DataFrame([{"Mass": 5, "Name": "Tag", "Number": 1}])

        masses, labels = matchtools.calc_pairs(row, fmoddf=fixed)

        np.testing.assert_array_equal(labels, ["Correct", "Also Correct"])
        np.testing.assert_allclose(masses, [192.23, 196.22], atol=0.01, rtol=0)

    def test_pairing_handles_multiplicity_and_missing_numeric_cells(self):
        row = {
            "Sequence 1": 100, "Sequence 2": 50, "Sequence 3": float("nan"), "Sequence 4": None,
            "Correct": "2*Seq1+Seq2", "Correct default count": "x*Seq1",
            "Incorrect missing sequence": "Seq3", "Incorrect empty sequence": "Seq4",
            "Ignore missing mass": float("nan"), "Ignore text mass": "nan", "Ignore numeric text": "25.5",
        }
        masses, labels = matchtools.calc_pairs(row, remove_zeros=False)
        np.testing.assert_array_equal(masses, [250, 100, 0, 0, 0, 0, 25.5])
        candidate_labels = [name for name in row if not name.startswith("Sequence")]
        np.testing.assert_array_equal(labels, candidate_labels)

        masses, labels = matchtools.calc_pairs(row)
        np.testing.assert_array_equal(masses, [250, 100, 25.5])
        np.testing.assert_array_equal(labels, ["Correct", "Correct default count", "Ignore numeric text"])

    def test_pairs_with_a_missing_sequence_are_skipped_with_a_warning(self):
        for missing in (float("nan"), None, "", "  "):
            row = {"Sequence 1": 100, "Sequence 2": missing, "Correct": "Seq1", "Incorrect": "Seq1+Seq2",
                   "Ignore": "2*Seq1+Seq3"}
            for remove_zeros, expected in ((True, [100]), (False, [100, 0, 0])):
                output = StringIO()
                with self.subTest(missing=missing, remove_zeros=remove_zeros), redirect_stdout(output):
                    masses, _ = matchtools.calc_pairs(row, remove_zeros=remove_zeros)
                    np.testing.assert_array_equal(masses, expected)
                self.assertIn("Skipping Incorrect because of missing Sequence 2", output.getvalue())
                self.assertIn("Skipping Ignore because of missing Sequence 3", output.getvalue())

        masses, _ = matchtools.calc_pairs({"Sequence 1": 100, "Sequence 2": 0, "Correct": "Seq1+Seq2"})
        np.testing.assert_array_equal(masses, [100])  # A typed zero is a mass, not a missing sequence

    def test_pairing_ignores_spaces_and_keeps_labels_with_their_masses(self):
        row = {"Sequence 1": 100, "Sequence 2": 50, "Correct": "Seq1 + 2 * Seq2", "Incorrect text": "n/a",
               "Ignore dimer": "Seq2+Seq2"}
        for remove_zeros in (False, True):
            with self.subTest(remove_zeros=remove_zeros), redirect_stdout(StringIO()):
                masses, labels = matchtools.calc_pairs(row, remove_zeros=remove_zeros)
                np.testing.assert_array_equal(masses, [200, 100])
                np.testing.assert_array_equal(labels, ["Correct", "Ignore dimer"])

    def test_pairing_reports_invalid_mass_text(self):
        output = StringIO()
        with redirect_stdout(output):
            masses, _ = matchtools.calc_pairs({"Correct": "invalid"}, remove_zeros=False)
        self.assertEqual(masses.size, 0)
        self.assertIn("Error parsing pairing: invalid Correct", output.getvalue())

    def test_pairing_accepts_custom_candidate_columns(self):
        row = {"Sequence 1": 100, "Candidate A": "Seq1", "Correct": 200}
        masses, labels = matchtools.calc_pairs(row, keywords=["Candidate"])
        np.testing.assert_array_equal(masses, [100])
        np.testing.assert_array_equal(labels, ["Candidate A"])


class TestScientificMatching(unittest.TestCase):
    @staticmethod
    def _match(mass, tolerance=1.0, row=None, favor="Closest"):
        if row is None:
            row = {"Correct": 100.0}
        peaks = make_peaks([mass], [2.0])
        result = matchtools.UPP_check_peaks(row.copy(), peaks, tolerance, favor=favor)
        return result, peaks.peaks[0]

    def test_tolerance_is_strict_at_boundary(self):
        cases = ((100.999, "Correct", 100.0), (101.0, "Unknown", 0), (101.001, "Unknown", 0))
        for mass, label, matched_mass in cases:
            with self.subTest(mass=mass):
                _, peak = self._match(mass)
                self.assertEqual(peak.label, label)
                self.assertEqual(peak.match, matched_mass)

    def test_match_colors_separate_correct_ignored_and_incorrect(self):
        for label, color in (("Correct", [0, 1, 0]), ("Ignore", [0, 0, 1]), ("Incorrect", [1, 0, 0])):
            with self.subTest(label=label):
                _, peak = self._match(100.0, row={label: 100.0})
                np.testing.assert_array_equal(peak.color, color)

    def test_competing_candidates_honor_closest_and_favored_label(self):
        row = {"Correct": 100.0, "Incorrect": 100.5}
        _, closest = self._match(100.4, row=row)
        self.assertEqual(closest.label, "Incorrect")
        self.assertEqual(closest.match, 100.5)

        result, favored = self._match(100.4, row=row, favor="Correct")
        self.assertEqual(favored.label, "Correct")
        self.assertEqual(favored.match, 100.0)
        self.assertEqual(favored.numberalts, 2)
        self.assertEqual(result["Total correct Height"], 2)
        np.testing.assert_array_equal(favored.altmatches, ["Incorrect+"])
        np.testing.assert_allclose(favored.altmatcherrors, [-0.1])

    def test_spreadsheet_favor_incorrect_and_closest_fallback(self):
        row = {"Correct": 100, "Incorrect": 100.5, "Ignore": 100.25, "Favored Match": "Incorrect"}
        result, peak = self._match(100.125, row=row)
        self.assertEqual((peak.label, peak.match, peak.numberalts), ("Incorrect", 100.5, 3))
        self.assertEqual(result["incorrect %"], 100)
        np.testing.assert_array_equal(peak.altmatches, ["Correct+", "Ignore+"])

        row["Favored Match"] = "Absent"
        _, peak = self._match(100.24, row=row)
        self.assertEqual((peak.label, peak.match), ("Ignore", 100.25))

        row["Favored Match"] = "Incorrect"
        _, peak = self._match(100.05, tolerance=0.1, row=row)
        self.assertEqual((peak.label, peak.match, peak.numberalts), ("Correct", 100, 1))
        self.assertEqual(peak.altmatches.size, 0)
        self.assertEqual(peak.altmatcherrors.size, 0)

    def test_blank_variable_modification_label_is_trimmed(self):
        peaks = make_peaks([100])
        vmoddf = pd.DataFrame({"Mass": [0], "Name": [" "]})
        result = matchtools.UPP_check_peaks({"Correct": 100}, peaks, 0.1, vmoddf=vmoddf)
        self.assertEqual(peaks.peaks[0].label, "Correct")
        self.assertEqual(result["correct %"], 100)

    def test_no_candidate_masses_leaves_row_and_peak_untouched(self):
        row = {"Correct": 0}
        peaks = make_peaks([100])
        peak = peaks.peaks[0]
        original = peak.label, peak.match
        self.assertEqual(matchtools.UPP_check_peaks(row, peaks, 1), {"Correct": 0})
        self.assertEqual((peak.label, peak.match), original)

    def test_no_matches_and_empty_peak_collection(self):
        result, peak = self._match(200.0)
        self.assertEqual(peak.label, "Unknown")
        self.assertEqual(result["unmatched %"], 100.0)

        empty = make_peaks([])
        result = matchtools.UPP_check_peaks({"Correct": 100.0}, empty, 1.0)
        self.assertEqual(result["Total Height"], 0)
        self.assertEqual(result["correct %"], 0)
        self.assertEqual(result["incorrect %"], 0)
        self.assertEqual(result["unmatched %"], 0)

    def test_variable_and_global_modifications_shift_match_mass(self):
        variable = pd.DataFrame({"Mass": [0.0, 3.0], "Name": ["", "Ox"]})
        peaks = make_peaks([110.0], [1.0])
        row = {"Correct": 100.0, "Global Fixed Mod": 7.0}
        matchtools.UPP_check_peaks(row, peaks, 0.1, vmoddf=variable)
        self.assertEqual(peaks.peaks[0].match, 110.0)
        self.assertEqual(peaks.peaks[0].label, "Correct+Ox")

    def test_reviewed_upp_sequence_modification_and_quantitation_contract(self):
        row = {
            "Sequence 1": "QAC",
            "Sequence 2": "MCK",
            "Sequence 3": "GAS",
            "Disulfides Oxidized": "Seq1+Seq2",
            "PyroGlu": True,
            "Apply Fixed Mods": "Seq1",
            "Correct": "Seq1+Seq2",
            "Incorrect": "2*Seq1",
            "Ignore": "Seq3",
        }
        fixed = pd.DataFrame([{"Mass": 57.0513, "Name": "Carbamidomethyl", "Number": 1}])
        variable = pd.DataFrame({"Mass": [0.0, 15.9994], "Name": ["", "Ox"]})

        candidate_masses, candidate_labels = matchtools.calc_pairs(row, fmoddf=fixed)
        np.testing.assert_array_equal(candidate_labels, ["Correct", "Incorrect", "Ignore"])
        np.testing.assert_allclose(candidate_masses, [738.8913, 718.7626, 233.22], atol=0.02, rtol=0)

        peak_masses = [738.8913, 734.7620, 233.22, 900.0]
        heights = [6.0, 2.0, 4.0, 2.0]
        integrals = [3.0, 4.0, 5.0, 8.0]
        height_peaks = make_peaks(peak_masses, heights, integrals)
        height_result = matchtools.UPP_check_peaks(
            row.copy(), height_peaks, 0.02, vmoddf=variable, fmoddf=fixed
        )
        self.assertEqual([p.label for p in height_peaks.peaks],
                         ["Correct", "Incorrect+Ox", "Ignore", "Unknown"])
        self.assertAlmostEqual(height_result["Total Height"], 10.0)
        self.assertAlmostEqual(height_result["correct %"], 60.0, delta=0.01)
        self.assertAlmostEqual(height_result["incorrect %"], 20.0, delta=0.01)
        self.assertAlmostEqual(height_result["unmatched %"], 20.0, delta=0.01)
        self.assertAlmostEqual(height_result["correct % Matched Only"], 75.0, delta=0.01)

        integral_peaks = make_peaks(peak_masses, heights, integrals)
        integral_result = matchtools.UPP_check_peaks(
            row.copy(), integral_peaks, 0.02, vmoddf=variable, fmoddf=fixed, integrate=True
        )
        self.assertAlmostEqual(integral_result["Total Height"], 15.0)
        self.assertAlmostEqual(integral_result["correct %"], 20.0, delta=0.01)
        self.assertAlmostEqual(integral_result["incorrect %"], 26.6666667, delta=0.01)
        self.assertAlmostEqual(integral_result["unmatched %"], 53.3333333, delta=0.01)
        self.assertAlmostEqual(integral_result["correct % Matched Only"], 42.8571429, delta=0.01)


class TestBispecificAndDar(unittest.TestCase):
    def test_bispecific_classification_hand_calculation(self):
        row = {
            "BsAb (Correct)": "Seq1",
            "LC1 Mispair (Incorrect)": "Seq2",
            "LC2 Mispair (Incorrect)": "Seq3",
            "bsab (correct) Height": 2.0,
            "lc1 mispair (incorrect) Height": 1.0,
            "lc2 mispair (incorrect) Height": 1.0,
        }
        result = matchtools.calc_bispecific_correct(row)
        self.assertEqual(result["BsAb Pairing Calculated (%)"], 25.0)
        self.assertEqual(result["Light Chain Scrambled (%)"], 25.0)

    def test_bispecific_positive_discriminant_and_zero_total(self):
        row = {"Correct": "Seq1", "Incorrect A": "Seq2", "Incorrect B": "Seq3"}
        for heights in ((0, 0, 0), (5, 2, 2)):
            with self.subTest(heights=heights):
                values = row | dict(zip(("correct Height", "incorrect a Height", "incorrect b Height"), heights))
                result = matchtools.calc_bispecific_correct(values.copy(), *row)
                if sum(heights) == 0:
                    self.assertEqual(result, values)
                else:
                    self.assertAlmostEqual(result["BsAb Pairing Calculated (%)"], 400 / 9)
                    self.assertAlmostEqual(result["Light Chain Scrambled (%)"], 100 / 9)

    def test_dar_uses_height_or_integral_and_returns_minus_one_without_matches(self):
        peaks = make_peaks(
            [100.0, 110.0, 120.0],
            heights=[1.0, 2.0, 1.0],
            integrals=[1.0, 1.0, 2.0],
        )
        self.assertEqual(matchtools.dar_calc(peaks, 100.0, 10.0, 0, 3, 0.1), 1.0)
        self.assertEqual(matchtools.dar_calc(peaks, 100.0, 10.0, 0, 3, 0.1, integrate=True), 1.25)
        self.assertEqual(matchtools.dar_calc(peaks, 1000.0, 10.0, 0, 3, 0.1), -1)
        self.assertEqual(matchtools.dar_calc(make_peaks([]), 100.0, 10.0, 0, 3, 0.1), -1)


class TestGlycanSiteMatching(unittest.TestCase):
    def setUp(self):
        self.sites = ["A", "B"]
        self.glycans = pd.DataFrame({
            "Glycan": ["Empty", "G10", "G12", "Trace"],
            "Monoisotopic mass": [0, 10, 12, 30],
            "A": [25, 75, 0, 5],
            "B": [20, 0, 80, 5],
        })

    def test_candidates_are_empty_when_a_site_has_no_glycans_above_cutoff(self):
        indexes, masses, probabilities, names = matchtools.get_sitematch_list(
            self.glycans, self.sites, probs_cutoff=75,
        )

        self.assertEqual(indexes.shape, (0, 2))
        self.assertTrue(np.issubdtype(indexes.dtype, np.integer))
        self.assertEqual(masses.shape, (0,))
        self.assertEqual(probabilities.shape, (0,))
        self.assertEqual([options.tolist() for options in names], [[], ["G12"]])

    def test_candidates_drop_zero_probability_combinations(self):
        glycans = self.glycans.iloc[[1]].copy()
        with np.errstate(divide="raise", invalid="raise"):
            indexes, masses, probabilities, names = matchtools.get_sitematch_list(
                glycans, self.sites, probs_cutoff=-1,
            )

        self.assertEqual(indexes.shape, (0, 2))
        self.assertEqual(masses.shape, (0,))
        self.assertEqual(probabilities.shape, (0,))
        self.assertEqual([options.tolist() for options in names], [["G10"], ["G10"]])

    def test_candidates_apply_site_cutoffs_and_keep_indexes_aligned_when_sorted(self):
        for sort, order in (("mass", [0, 2, 1, 3]), ("prob", [3, 1, 2, 0]), (None, [0, 1, 2, 3])):
            with self.subTest(sort=sort):
                indexes, masses, probabilities, names = matchtools.get_sitematch_list(
                    self.glycans, self.sites, probs_cutoff=5, sort=sort,
                )

                np.testing.assert_array_equal(indexes, np.array([[0, 0], [0, 1], [1, 0], [1, 1]])[order])
                np.testing.assert_array_equal(masses, np.array([0, 12, 10, 22])[order])
                np.testing.assert_allclose(probabilities, np.array([0.05, 0.20, 0.15, 0.60])[order])
                self.assertEqual([options.tolist() for options in names], [["Empty", "G10"], ["Empty", "G12"]])

    def test_default_sites_count_each_site_twice(self):
        glycans = pd.DataFrame({
            "Glycan": ["G1", "G2", "G3"], "Monoisotopic mass": [10, 20, 30],
            "S1": [50, 0, 0], "S2": [0, 80, 0], "S3": [0, 0, 100],
        })
        indexes, masses, probabilities, names = matchtools.get_sitematch_list(glycans)
        np.testing.assert_array_equal(indexes, [[0, 0, 0, 0, 0, 0]])
        np.testing.assert_array_equal(masses, [120])
        np.testing.assert_allclose(probabilities, [0.16])
        self.assertEqual([site.tolist() for site in names], [["G1"], ["G1"], ["G2"], ["G2"], ["G3"], ["G3"]])

    def test_glycan_table_imports_supported_formats_and_rejects_other_extensions(self):
        with tempfile.TemporaryDirectory() as directory:
            csv_path = Path(directory, "glycans.csv")
            excel_path = csv_path.with_suffix(".xlsx")
            self.glycans.to_csv(csv_path, index=False)
            self.glycans.to_excel(excel_path, index=False)
            for path in (csv_path, excel_path):
                with self.subTest(extension=path.suffix):
                    pd.testing.assert_frame_equal(matchtools.file_to_df(path), self.glycans)
            self.assertIsNone(matchtools.file_to_df(csv_path.with_suffix(".txt")))

    def test_site_match_labels_nearest_candidates_with_strict_tolerance(self):
        fractions = self.glycans.iloc[:3].copy()
        for site in self.sites:
            fractions[site] = fractions[site] / 100
        indexes, masses, probabilities, names = matchtools.get_sitematch_list(
            fractions, self.sites, percent=False,
        )
        np.testing.assert_allclose(probabilities, [0.05, 0.15, 0.20, 0.60])
        peaks = make_peaks([109.5, 112.5, 123])

        result = matchtools.site_match(peaks, masses + 100, indexes, names, self.sites, tolerance=1)

        np.testing.assert_array_equal(result[:3].astype(float), [
            [109.5, 112.5, 123], [110, 112, 122], [-0.5, 0.5, 1],
        ])
        self.assertEqual(result[3].tolist(), ["[A:G10][B:Empty]", "[A:Empty][B:G12]", ""])
        self.assertEqual([peak.label for peak in peaks.peaks], result[3].tolist())
        self.assertEqual([peak.match for peak in peaks.peaks], [110, 112, 122])
        self.assertEqual([peak.matcherror for peak in peaks.peaks], [-0.5, 0.5, 1])

        result = matchtools.site_match(peaks, masses + 100, indexes, names, self.sites)
        self.assertEqual(result[3, -1], "[A:G10][B:G12]")

    def test_excel_reports_alternative_matches_and_peaks_without_candidates(self):
        indexes, masses, probabilities, names = matchtools.get_sitematch_list(
            self.glycans, self.sites, probs_cutoff=5,
        )
        with tempfile.TemporaryDirectory(prefix="unidec-glycan-matches-") as directory:
            path = Path(directory, "glycans.xlsx")
            matchtools.sitematch_to_excel(
                indexes, masses, probabilities, names, [111, 150], 100, self.sites, path,
            )
            sheets = pd.read_excel(path, sheet_name=None, index_col=0)

        self.assertEqual(list(sheets), ["111", "150"])
        matches = sheets["111"]
        np.testing.assert_allclose(matches[["Measured Delta Mass", "Match Mass", "Error", "Probability"]], [
            [11, 10, -1, 0.15], [11, 12, 1, 0.20],
        ])
        np.testing.assert_allclose(matches["Sum Norm Prob"], [3 / 7, 4 / 7])
        np.testing.assert_allclose(matches["Max Norm Prob"], [0.75, 1])
        self.assertEqual(matches[self.sites].to_numpy().tolist(), [["G10", "Empty"], ["Empty", "G12"]])
        self.assertTrue(sheets["150"].empty)
        self.assertEqual(sheets["150"].columns.tolist(), matches.columns.tolist())


if __name__ == "__main__":
    unittest.main()
