import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, call, patch

from unidec.modules import dev_startup


class DevStartupTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.data = self.root / "data" / "sample.txt"
        self.data.parent.mkdir()
        self.data.write_text("1 2\n")
        self.presenter = Mock(spec=["dev_startup_name", "ignore_args", "infile", "top_path", "on_open_file",
                                    "on_dataprep_button", "on_unidec_button", "on_pick_peaks", "on_plot_peaks"],
                              dev_startup_name="IsoDec", ignore_args=False, infile=None, top_path=None)

    def run_startup(self, settings=None):
        """Run startup with the given settings and return the printed text."""
        if settings is not None:
            text = settings if isinstance(settings, str) else json.dumps(settings)
            (self.root / "dev_startup.json").write_text(text, encoding="utf-8")
        with patch.object(dev_startup, "repository_root", return_value=self.root), \
                patch("builtins.print") as output, patch("traceback.print_exc"):
            dev_startup.run_dev_startup(self.presenter)
        return "\n".join(str(entry.args[0]) for entry in output.call_args_list)

    def test_opens_relative_and_absolute_files_then_runs_steps_in_order(self):
        for path in ("data/sample.txt", str(self.data)):
            with self.subTest(path=path):
                self.presenter.reset_mock()
                self.run_startup({"IsoDec": {"file": path, "run": ["unidec", "plot_peaks"]}})
                self.assertEqual(self.presenter.mock_calls, [
                    call.on_open_file("sample.txt", str(self.data.parent)),
                    call.on_unidec_button(), call.on_plot_peaks()])

    def test_project_apps_open_the_full_path(self):
        presenter = Mock(spec=["dev_startup_name", "ignore_args", "infile", "top_path", "open_file", "on_open_file"],
                         dev_startup_name="UniChrom", ignore_args=False, infile=None, top_path=None)
        self.presenter = presenter
        self.run_startup({"UniChrom": {"file": "data/sample.txt"}})
        self.assertEqual(presenter.mock_calls, [call.open_file(str(self.data))])

    def test_absent_or_disabled_settings_are_silent(self):
        entry = {"file": "data/sample.txt"}
        for settings in (None, {"enabled": False, "IsoDec": entry}, {"UniDecCD": entry}, {"notes": ["IsoDec"]}):
            with self.subTest(settings=settings):
                self.assertEqual(self.run_startup(settings), "")
                self.assertEqual(self.presenter.mock_calls, [])

    def test_command_line_file_open_file_and_ignored_arguments_win(self):
        settings = {"IsoDec": {"file": "data/sample.txt"}}
        for name, value in (("infile", "other.txt"), ("top_path", "other.txt"), ("ignore_args", True),
                            ("dev_startup_name", None)):
            with self.subTest(name=name), patch.object(self.presenter, name, value):
                self.assertEqual(self.run_startup(settings), "")
                self.presenter.on_open_file.assert_not_called()

    def test_bad_settings_name_the_problem_and_open_nothing(self):
        for settings, message in (
                ("{", "Expecting"), ([], "JSON object"), ({"IsoDec": {"file": "data/absent.txt"}}, "absent.txt"),
                ({"IsoDec": {"run": []}}, '"file"'),
                ({"IsoDec": {"file": "data/sample.txt", "run": ["quit_application"]}}, "dataprep"),
                ({"IsoDec": {"file": "data/sample.txt", "run": "unidec"}}, "dataprep"),
                ({"IsoDec": {"file": "data/sample.txt", "run": [{}]}}, "dataprep")):
            with self.subTest(settings=settings):
                output = self.run_startup(settings)
                self.assertIn("dev_startup.json", output)
                self.assertIn(message, output)
                self.assertEqual(self.presenter.mock_calls, [])

    def test_open_failure_is_reported_and_stops_the_steps(self):
        self.presenter.on_open_file.side_effect = RuntimeError("unreadable data")
        self.assertIn("unreadable data", self.run_startup({"IsoDec": {"file": "data/sample.txt", "run": ["unidec"]}}))
        self.presenter.on_unidec_button.assert_not_called()

    def test_only_source_checkouts_have_a_settings_folder(self):
        for parts, marker, expected in (
                (("repo", "public", "UniDec"), True, self.root / "repo"),
                (("UniDec",), True, self.root / "UniDec"),
                (("site-packages",), False, None)):
            with self.subTest(parts=parts):
                package = self.root.joinpath(*parts)
                package.mkdir(parents=True)
                if marker:
                    (package / "pyproject.toml").touch()
                module = package / "unidec" / "modules" / "dev_startup.py"
                with patch.object(dev_startup, "__file__", str(module)):
                    root = dev_startup.repository_root()
                    self.assertEqual(root, expected and expected.resolve())
                    with patch.object(sys, "frozen", True, create=True):
                        self.assertIsNone(dev_startup.repository_root())


if __name__ == "__main__":
    unittest.main()
