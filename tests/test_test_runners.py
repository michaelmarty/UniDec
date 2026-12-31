"""Keep automatic collection complete and process grouping deterministic."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
import unittest
import subprocess
from unittest.mock import patch

from tests import run_automatic_tests as automatic, run_headless_tests as headless


class TestTestRunners(unittest.TestCase):
    def test_hung_group_is_killed_with_its_children_and_later_groups_run(self):
        for first, timeout in (("test_gui_launch", 300), ("test_tools_peaks", 900),
                               ("test_gunidec", 900)):
            with self.subTest(first=first), \
                    patch.object(automatic.sys, "platform", "win32"), \
                    patch.object(automatic.subprocess, "Popen") as popen, \
                    patch.object(automatic.subprocess, "run") as kill, \
                    redirect_stdout(StringIO()) as output:
                process = popen.return_value
                process.pid = 12345
                process.wait.side_effect = [subprocess.TimeoutExpired("fake", timeout), 1, 0]
                paths = [Path(first + ".py"), Path("test_parameter_panels.py")]
                self.assertFalse(automatic.run_isolated_tests(paths))
                self.assertEqual(popen.call_count, 2)
                self.assertEqual(process.wait.call_args_list[0].kwargs, {"timeout": timeout})
                self.assertEqual(process.wait.call_args_list[-1].kwargs, {"timeout": 300})
                self.assertEqual(kill.call_args.args[0], ["taskkill", "/PID", "12345", "/T", "/F"])
                self.assertIn(f"Timed out after {timeout} s", output.getvalue())
                self.assertIn(first + ".py", output.getvalue())
                self.assertIn("tests.test_parameter_panels", popen.call_args.args[0])

    def test_hung_macos_group_is_killed_with_its_children(self):
        with patch.object(automatic.sys, "platform", "darwin"), \
                patch.object(automatic.subprocess, "Popen") as popen, \
                patch.object(automatic.os, "killpg", create=True) as kill, \
                patch.object(automatic.signal, "SIGKILL", 9, create=True), \
                redirect_stdout(StringIO()):
            popen.return_value.pid = 12345
            popen.return_value.wait.side_effect = [subprocess.TimeoutExpired("fake", 300), 1]
            self.assertFalse(automatic.run_isolated_tests([Path("test_gui_launch.py")]))
        self.assertTrue(popen.call_args.kwargs["start_new_session"])
        kill.assert_called_once_with(12345, 9)

    def test_required_native_workflow_reports_a_missing_binary_as_failure(self):
        from tests import test_bundled_cd_processing as cd

        case = cd.TestBundledCDProcessing()
        engine = SimpleNamespace(config=SimpleNamespace(UniDecPath="missing-native-batch6.exe"))
        with patch.dict("os.environ", {"UNIDEC_REQUIRE_NATIVE_WORKFLOWS": "1"}), \
                patch.object(cd, "UniDecCD", return_value=engine), \
                patch.object(cd, "copy_unidec_example", return_value=Path("unused.dmt")):
            try:
                with self.assertRaisesRegex(AssertionError, "executable is unavailable"):
                    case.test_bundled_mixture_has_finite_native_cd_scores()
            except unittest.SkipTest as error:
                self.fail(f"Required native workflow skipped: {error}")

    def test_importer_subprocess_skip_is_reported_as_a_real_skip(self):
        from tests.test_importer_gui_workflows import TestImporterGUIWorkflows

        case = TestImporterGUIWorkflows()
        with patch("tests.test_importer_gui_workflows.subprocess.run") as run:
            run.return_value.returncode = 0
            run.return_value.stdout = "UNIDEC_GUI_SKIP:agilent-d: SDK unavailable\n"
            run.return_value.stderr = ""
            with self.assertRaisesRegex(unittest.SkipTest, "agilent-d: SDK unavailable"):
                case._run_gui_script("pass", [])

    def test_every_package_module_has_an_explicit_execution_group(self):
        paths, excluded = automatic.package_test_paths()
        headless_names = {name.rsplit(".", 1)[-1] for name in headless.HEADLESS_TEST_MODULES}
        gui_names = set(automatic.GUI_TEST_MODULES)
        self.assertFalse(headless_names & gui_names)
        self.assertEqual({path.stem for path in paths}, headless_names | gui_names)
        self.assertTrue(set(automatic.SHARED_PRESENTER_MODULES) <= gui_names)

    def test_isolated_run_does_headless_and_presenters_once_and_keeps_gui_isolated(self):
        paths = [Path(name + ".py") for name in (
            "test_tools_peaks", "test_cd_engine", "test_gunidec",
            "test_unidec_presbase", "test_gui_launch", "test_parameter_panels")]
        with patch.object(automatic.subprocess, "Popen") as run, redirect_stdout(StringIO()):
            run.return_value.wait.return_value = 0
            self.assertTrue(automatic.run_isolated_tests(paths))
        commands = [call.args[0] for call in run.call_args_list]
        self.assertEqual(len(commands), 4)
        self.assertEqual(commands[0][1:], ["tests/run_headless_tests.py",
                                         "tests.test_tools_peaks", "tests.test_cd_engine"])
        self.assertEqual(commands[1][1:], ["-m", "unittest", "-v",
                                         "tests.test_gunidec", "tests.test_unidec_presbase"])
        self.assertEqual(commands[2][-1], "tests.test_gui_launch")
        self.assertEqual(commands[3][-1], "tests.test_parameter_panels")
        self.assertEqual([call.kwargs["timeout"] for call in run.return_value.wait.call_args_list],
                         [900, 900, 300, 300])

    def test_failed_shared_group_does_not_hide_later_module_failures(self):
        paths = [Path("test_tools_peaks.py"), Path("test_gui_launch.py")]
        with patch.object(automatic.subprocess, "Popen") as run, redirect_stdout(StringIO()) as output:
            run.return_value.wait.return_value = 1
            self.assertFalse(automatic.run_isolated_tests(paths))
        self.assertEqual(run.call_count, 2)
        self.assertIn("test_tools_peaks", output.getvalue())
        self.assertIn("test_gui_launch", output.getvalue())

    def test_headless_explicit_selection_keeps_the_import_guard_and_verbosity(self):
        with patch.object(headless, "install_headless_import_guard") as guard, \
                patch.object(headless.unittest.defaultTestLoader, "loadTestsFromNames") as load, \
                patch.object(headless.unittest, "TextTestRunner") as runner, \
                patch("sys.argv", ["run_headless_tests.py", "tests.test_tools_peaks"]), \
                self.assertRaises(SystemExit) as exited:
            runner.return_value.run.return_value.wasSuccessful.return_value = True
            headless.main()
        self.assertEqual(exited.exception.code, 0)
        guard.assert_called_once_with()
        load.assert_called_once_with(("tests.test_tools_peaks",))
        runner.assert_called_once_with(verbosity=2)
