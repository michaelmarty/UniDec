import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from unidec.modules import biopolymertools as bio


class TestBiopolymerTools(unittest.TestCase):
    def test_peptide_sequence_whitespace_cysteine_and_pyroglutamate(self):
        cases = (
            ("a \t\nG", {}, 146.15),
            ("a?", {}, 89.09),
            ("Cc", {"all_cyst_ox": True}, 222.28),
            ("E", {"pyroglu": True}, 129.12),
            ("Q", {"pyroglu": True}, 129.12),
            ("A", {"pyroglu": True}, 89.09),
            ("", {"pyroglu": True}, 18.02),
            ("G", {"allow_float": False, "round_to": 4}, 75.0672),
        )
        with patch("builtins.print") as output:
            for sequence, options, expected in cases:
                with self.subTest(sequence=sequence, options=options):
                    self.assertEqual(bio.calc_pep_mass(sequence, **options), expected)
        output.assert_called_once_with("Bad Amino Acid Code:", "?")

    def test_peptide_accepts_precomputed_masses_and_nan(self):
        for value in (123.456, "123.456"):
            self.assertEqual(bio.calc_pep_mass(value, pyroglu=True, all_cyst_ox=True), 123.46)
        for value in (float("nan"), "NaN"):
            self.assertEqual(bio.calc_pep_mass(value), 0.0)
        self.assertTrue(math.isnan(bio.calc_pep_mass("NaN", remove_nan=False)))

    def test_rna_and_dna_terminal_chemistry(self):
        cases = (
            (bio.calc_rna_mass, "aUtc?", 1246.8),
            (bio.calc_dna_mass, "aTuc?", 1210.8),
        )
        for calculate, sequence, bases in cases:
            with self.subTest(sequence=sequence), patch("builtins.print") as output:
                self.assertAlmostEqual(calculate(sequence, threeend="", fiveend=""), bases, places=2)
                self.assertAlmostEqual(calculate(sequence, "OH", "OH"), bases - 61.96, places=2)
                self.assertAlmostEqual(calculate(sequence, "OH", "MP"), bases + 18.02, places=2)
                self.assertAlmostEqual(calculate(sequence, "", "TP"), bases + 160.97, places=2)
                self.assertTrue(output.called)

    def test_fasta_joins_wrapped_sequences_and_repeated_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.fasta"
            path.write_text("preamble\n>first description\nAC\n\nDE\n>empty\n>second\nFG\n>first\nHI\n",
                            encoding="utf-8")
            self.assertEqual(bio.read_fasta(path), {"first": "ACDEHI", "second": "FG"})
