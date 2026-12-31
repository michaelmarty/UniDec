"""Regression tests for UniDec's installed and module entry points."""

from contextlib import redirect_stdout
import io
import os
import tempfile
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import copy_unidec_example, require_engine


class TestCommandLine(unittest.TestCase):
    def test_installed_command_forwards_file_and_output_arguments(self):
        from unidec import __main__ as command

        args = ["unidec", "-f", "input with spaces.txt", "-o", "peaks.txt"]
        with patch.object(sys, "argv", args), patch.object(command, "UniDec") as engine, \
                redirect_stdout(io.StringIO()) as output:
            command.main()
        engine.assert_called_once_with(*args)
        self.assertIn("Running Command Line UniDec", output.getvalue())
        self.assertIn("input with spaces.txt", output.getvalue())

    @require_engine
    def test_headless_adh_deconvolution_finds_known_mass_at_default_binning(self):
        with tempfile.TemporaryDirectory(prefix="unidec-cli-adh-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "ADH.txt")
            # Fail on a GUI import even on machines with wx installed.
            (root / "sitecustomize.py").write_text(
                "import sys\n"
                "class NoWx:\n"
                "    def find_spec(self, fullname, path=None, target=None):\n"
                "        if fullname.split('.')[0] == 'wx':\n"
                "            raise AssertionError('headless CLI imported wx')\n"
                "sys.meta_path.insert(0, NoWx())\n")
            package = Path(__file__).resolve().parents[1]
            env = dict(os.environ, MPLBACKEND="Agg",
                       PYTHONPATH=os.pathsep.join([str(root), str(package)]))
            result = subprocess.run([sys.executable, "-m", "unidec", "-f", str(spectrum)],
                                    cwd=root, env=env, capture_output=True, text=True,
                                    encoding="utf-8", errors="replace", timeout=90)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            mass = np.loadtxt(root / "ADH_unidecfiles" / "mass.txt")
            self.assertTrue(np.isfinite(mass).all())
            self.assertGreater(mass[:, 1].max(), 0)
            self.assertAlmostEqual(mass[np.argmax(mass[:, 1]), 0], 147910, delta=30)
            np.testing.assert_allclose(np.diff(mass[:, 0]), 10)

    def test_module_command_starts_without_a_spectrum(self):
        result = subprocess.run(
            [sys.executable, "-m", "unidec"],
            cwd=Path(__file__).resolve().parents[1],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Running Command Line UniDec", result.stdout)
        self.assertIn("UniDec Engine", result.stdout)
