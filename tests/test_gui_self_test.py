import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np

from unidec import gui_self_test


class TestGuiSelfTest(unittest.TestCase):
    def test_worker_registry_is_unique_and_fixtures_exist(self):
        names = [worker.name for worker in gui_self_test.WORKERS]
        self.assertEqual(len(names), len(set(names)))
        for worker in gui_self_test.WORKERS:
            self.assertTrue(gui_self_test.resolve_fixture(worker.fixture).exists())

    def test_waters_worker_requires_configured_data_on_windows_x64(self):
        with tempfile.TemporaryDirectory() as directory:
            for data, system, machine, expected in ((directory, "win32", "AMD64", True),
                                                    ("", "win32", "AMD64", False),
                                                    (directory, "win32", "ARM64", False),
                                                    (directory, "linux", "x86_64", False)):
                with self.subTest(data=bool(data), system=system, machine=machine), \
                        patch.dict(os.environ, UNIDEC_IMPORTER_TEST_DATA=data), \
                        patch.object(gui_self_test.sys, "platform", system), \
                        patch.object(gui_self_test.platform, "machine", return_value=machine):
                    workers = gui_self_test._waters_workers()
                self.assertEqual(bool(workers), expected)
                if expected:
                    # Missing configured data must fail instead of being skipped.
                    self.assertFalse(workers[0].optional)
                    with self.assertRaises(FileNotFoundError):
                        gui_self_test.resolve_fixture(workers[0].fixture)
                    Path(directory, "test_waters.raw").mkdir()
                    self.assertEqual(gui_self_test.resolve_fixture(workers[0].fixture),
                                     Path(directory).resolve() / "test_waters.raw")

    def test_copy_fixture_supports_files_and_directories(self):
        with tempfile.TemporaryDirectory() as source_dir, tempfile.TemporaryDirectory() as output_dir:
            source_dir = Path(source_dir)
            source_file = source_dir / "fixture.txt"
            source_file.write_text("data", encoding="utf-8")
            nested_dir = source_dir / "fixture.raw"
            nested_dir.mkdir()
            (nested_dir / "data.bin").write_bytes(b"data")

            copied_file = gui_self_test.copy_fixture(source_file, output_dir)
            copied_dir = gui_self_test.copy_fixture(nested_dir, output_dir)

            self.assertEqual(copied_file.read_text(encoding="utf-8"), "data")
            self.assertEqual((copied_dir / "data.bin").read_bytes(), b"data")

    def test_resolve_fixture_rejects_lfs_pointer(self):
        with tempfile.TemporaryDirectory() as directory:
            pointer = Path(directory) / "fixture.raw"
            pointer.write_text(
                "version https://git-lfs.github.com/spec/v1\n"
                "oid sha256:0000000000000000000000000000000000000000000000000000000000000000\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(RuntimeError, "Git LFS pointer"):
                gui_self_test.resolve_fixture(pointer.name, directory)

    def test_process_timeout_is_reported(self):
        command = [sys.executable, "-c", "import time; time.sleep(2)"]
        started = time.monotonic()
        return_code, stdout, stderr, status = gui_self_test._run_process(command, 0.05)
        self.assertIsNone(return_code)
        self.assertEqual(status, gui_self_test.TIMEOUT)
        self.assertLess(time.monotonic() - started, 1)

    def test_controller_writes_combined_report(self):
        worker = gui_self_test.WORKERS[0]

        def run_process(command, timeout, cancel_event=None):
            report_path = Path(command[command.index("--report") + 1])
            report_path.write_text(json.dumps({
                "name": worker.name,
                "label": worker.label,
                "fixture": worker.fixture,
                "status": gui_self_test.PASS,
                "message": "Opened and validated",
            }), encoding="utf-8")
            return 0, "worker output", "", None

        with tempfile.TemporaryDirectory() as directory:
            report_path = Path(directory) / "report.json"
            with patch.object(gui_self_test, "WORKERS", (worker,)), \
                    patch.object(gui_self_test, "_run_process", side_effect=run_process):
                report = gui_self_test.run_controller(report_path)

            self.assertTrue(report["success"])
            self.assertEqual(report["summary"][gui_self_test.PASS], 1)
            self.assertEqual(report["results"][0]["stdout"], "worker output")
            self.assertEqual(json.loads(report_path.read_text(encoding="utf-8")), report)

    def test_controller_fails_when_a_worker_exits_after_writing_a_pass_report(self):
        worker = gui_self_test.WORKERS[0]

        def worker_command(name, path):
            report = json.dumps({"status": gui_self_test.PASS, "message": "Validated"})
            code = "from pathlib import Path; import sys; Path(sys.argv[1]).write_text(sys.argv[2]); sys.exit(7)"
            return [sys.executable, "-c", code, str(path), report]

        with tempfile.TemporaryDirectory() as directory, \
                patch.object(gui_self_test, "WORKERS", (worker,)), \
                patch.object(gui_self_test, "_worker_command", side_effect=worker_command):
            report = gui_self_test.run_controller(Path(directory, "report.json"))

        self.assertFalse(report["success"])
        self.assertEqual(report["summary"][gui_self_test.FAIL], 1)
        self.assertIn("exited 7", report["results"][0]["message"])

    def test_controller_accepts_only_a_reported_skip_with_the_skip_exit_code(self):
        worker = gui_self_test.WORKERS[0]
        for reported, return_code, expected in ((gui_self_test.SKIP, 2, gui_self_test.SKIP),
                                                (gui_self_test.SKIP, 7, gui_self_test.FAIL),
                                                (gui_self_test.PASS, 2, gui_self_test.FAIL)):
            def run_process(command, timeout, cancel_event=None):
                report_path = Path(command[command.index("--report") + 1])
                report_path.write_text(json.dumps({"status": reported, "message": "Details"}), encoding="utf-8")
                return return_code, "", "", None

            with self.subTest(reported=reported, return_code=return_code), \
                    tempfile.TemporaryDirectory() as directory, \
                    patch.object(gui_self_test, "WORKERS", (worker,)), \
                    patch.object(gui_self_test, "_run_process", side_effect=run_process):
                report = gui_self_test.run_controller(Path(directory, "report.json"))
                self.assertEqual(report["results"][0]["status"], expected)
                self.assertEqual(report["summary"][expected], 1)
                self.assertEqual(report["success"], expected == gui_self_test.SKIP)
                if expected == gui_self_test.SKIP:
                    self.assertEqual(report["results"][0]["message"], "Details")

    def test_controller_reports_cancellation_before_first_worker(self):
        cancel_event = threading.Event()
        cancel_event.set()
        callback = Mock()
        with tempfile.TemporaryDirectory() as directory:
            report = gui_self_test.run_controller(
                Path(directory) / "report.json",
                cancel_event=cancel_event,
                callback=callback,
            )
        self.assertFalse(report["success"])
        self.assertEqual(report["summary"][gui_self_test.CANCELLED], 1)
        self.assertEqual(report["results"][0]["name"], "controller")
        callback.assert_called_once_with(1, report["results"][0])

    def test_unknown_worker_writes_failure_report(self):
        with tempfile.TemporaryDirectory() as directory:
            report_path = Path(directory) / "worker.json"
            self.assertEqual(gui_self_test.run_worker("missing", report_path), 1)
            result = json.loads(report_path.read_text(encoding="utf-8"))
            self.assertEqual(result["status"], gui_self_test.FAIL)


class TestGuiSelfTestExecution(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.report = self.root / "report.json"

    def test_dispatches_each_launcher_constructor(self):
        constructors = (
            ("unidec", "GUniDec", "UniDecApp"),
            ("unidec-im", "UniDecIM", "UniDecIMApp"),
            ("unidec-cd", "UniDecCD", "UniDecCDApp"),
            ("isodec", "IsoDecGUI", "IsoDecPres"),
            ("unichrom", "UniChrom", "ChromApp"),
            ("metaunidec", "MetaUniDec", "UniDecApp"),
            ("unichrom-cd", "UniChromCD", "UniChromCDApp"),
        )
        for application, module, name in constructors:
            with self.subTest(application=application):
                constructor = Mock()
                with patch.dict(sys.modules, {f"unidec.{module}": SimpleNamespace(**{name: constructor})}):
                    self.assertIs(gui_self_test._construct_application(application), constructor.return_value)
                constructor.assert_called_once_with(ignore_args=True)
        with self.assertRaisesRegex(KeyError, "Unknown self-test application"):
            gui_self_test._construct_application("unknown")

    def test_opens_and_validates_each_application(self):
        fixture = self.root / "copied" / "example.txt"
        for spec in gui_self_test.WORKERS:
            with self.subTest(worker=spec.name):
                spectrum = SimpleNamespace(data2=[[1, 2]], data3=[[1, 2, 3]], massdat=[[147910, 1]])
                spectrum.get_spectra = Mock(return_value=[spectrum])
                engine = SimpleNamespace(data=spectrum, farray=[[1, 2]], ticdat=[[1, 2]],
                                         path=fixture, config=SimpleNamespace(hdf_file=fixture, massbins=10))
                app = SimpleNamespace(eng=engine, top_path=fixture, open_file=Mock(), on_open_file=Mock(), on_auto=Mock())
                gui_self_test._open_fixture(app, spec, fixture)
                gui_self_test._validate_application(app, spec, fixture)
                if spec.application in ("metaunidec", "unichrom"):
                    app.open_file.assert_called_once_with(str(fixture))
                else:
                    app.on_open_file.assert_called_once_with(fixture.name, str(fixture.parent))
                if spec.application == "unidec-cd":
                    self.assertIsNone(app.on_dataprep_button())
        with self.assertRaisesRegex(AssertionError, "copied fixture path"):
            gui_self_test._validate_application(SimpleNamespace(eng=engine), gui_self_test.WORKERS[0], fixture)
        app.top_path = self.root / "example.txt"
        with self.assertRaisesRegex(AssertionError, "copied fixture path"):
            gui_self_test._validate_application(app, gui_self_test.WORKERS[0], fixture)
        spectrum.get_spectra.return_value = []
        with self.assertRaisesRegex(AssertionError, "dataset is empty"):
            gui_self_test._validate_application(app, gui_self_test.WORKER_BY_NAME["metaunidec"], fixture)
        unknown = gui_self_test.WorkerSpec("test", "Test", fixture.name, "unknown")
        for operation in (gui_self_test._open_fixture, gui_self_test._validate_application):
            with self.assertRaisesRegex(KeyError, "Unknown self-test application"):
                operation(app, unknown, fixture)

    def test_adh_validation_runs_deconvolution_and_checks_known_mass(self):
        fixture = self.root / "ADH.txt"
        mass = np.array([[147800., 5], [147900, 100], [148000, 10]])
        app = SimpleNamespace(top_path=fixture, on_auto=Mock(),
                              eng=SimpleNamespace(data=SimpleNamespace(data2=[[1, 2]], massdat=mass),
                                                  config=SimpleNamespace(massbins=10)))
        spec = gui_self_test.WORKER_BY_NAME["unidec"]
        gui_self_test._validate_application(app, spec, fixture)
        app.on_auto.assert_called_once_with()
        for invalid in ([[147950., 100]], [[100000., 100]], [[147900., 0]], [[147900., float("nan")]]):
            with self.subTest(invalid=invalid), self.assertRaises(AssertionError):
                app.eng.data.massdat = np.array(invalid)
                gui_self_test._validate_application(app, spec, fixture)

    def test_resolve_fixture_accepts_directories_and_reports_missing_paths(self):
        directory = self.root / "example.raw"
        directory.mkdir()
        self.assertEqual(gui_self_test.resolve_fixture(directory.name, self.root), directory)
        with self.assertRaisesRegex(FileNotFoundError, "missing.raw"):
            gui_self_test.resolve_fixture("missing.raw", self.root)

    def test_array_validation_rejects_empty_nonfinite_and_nonnumeric_values(self):
        for values, message in (([], "empty"), ([float("inf")], "non-finite"), (["bad"], "not numeric")):
            with self.subTest(values=values), self.assertRaisesRegex(AssertionError, message):
                gui_self_test._finite_nonempty(values, "data")

    def test_generates_hdf5_and_closes_native_reader(self):
        fixture = self.root / "example.raw"
        for reader in (None, object(), Mock()):
            with self.subTest(reader=reader):
                engine = Mock(chromdat=reader)
                engine.get_minmax_times.return_value = (1, 2)
                with patch("unidec.modules.ChromEng.ChromEngine", return_value=engine):
                    self.assertEqual(gui_self_test.generate_chrom_hdf5(fixture), fixture.with_suffix(".hdf5"))
                engine.open_chrom.assert_called_once_with(str(fixture))
                engine.get_data_from_times.assert_called_once_with(1, 2)
                engine.data.add_data.assert_called_once_with(
                    engine.get_data_from_times.return_value, name="1", attrs=engine.attrs, export=False)
                engine.reset_vars.assert_called_once_with()
                if isinstance(reader, Mock):
                    reader.close.assert_called_once_with()

    def test_worker_reports_success_optional_skip_and_failure(self):
        specs = (
            (False, None, None, gui_self_test.PASS, 0),
            (True, FileNotFoundError, None, gui_self_test.SKIP, 2),
            (False, FileNotFoundError, None, gui_self_test.FAIL, 1),
            (True, None, ImportError, gui_self_test.SKIP, 2),
            (False, None, ImportError, gui_self_test.FAIL, 1),
        )
        fixture = self.root / "example.txt"
        fixture.write_text("spectrum", encoding="utf-8")
        companion = self.root / "header.txt"
        companion.write_text("header", encoding="utf-8")
        for index, (optional, missing, unavailable, status, code) in enumerate(specs):
            with self.subTest(status=status, optional=optional):
                spec = gui_self_test.WorkerSpec("test", "Test", fixture.name, "unidec",
                                               optional, (companion.name,), generate_hdf5=index == 0)
                workspace = self.root / f"worker-{index}"
                workspace.mkdir()
                engine = SimpleNamespace(importer=Mock(), chromdat=None)
                app = SimpleNamespace(eng=engine, view=Mock(), wx_app=Mock())
                reader = engine.importer
                with patch.object(gui_self_test, "WORKER_BY_NAME", {"test": spec}), \
                        patch.object(gui_self_test.tempfile, "mkdtemp", return_value=str(workspace)), \
                        patch.object(gui_self_test, "example_data_dir", return_value=self.root), \
                        patch.object(gui_self_test, "resolve_fixture", side_effect=missing,
                                     wraps=gui_self_test.resolve_fixture), \
                        patch.object(gui_self_test, "generate_chrom_hdf5",
                                     side_effect=lambda path: path.with_suffix(".hdf5")) as generate, \
                        patch.object(gui_self_test, "_construct_application", return_value=app,
                                     side_effect=unavailable), \
                        patch.object(gui_self_test, "_open_fixture") as open_fixture, \
                        patch.object(gui_self_test, "_validate_application") as validate:
                    self.assertEqual(gui_self_test.run_worker("test", self.report), code)
                result = json.loads(self.report.read_text(encoding="utf-8"))
                self.assertEqual(result["status"], status)
                self.assertEqual(workspace.exists(), status == gui_self_test.FAIL)
                self.assertIn("duration_seconds", result)
                if status == gui_self_test.FAIL:
                    self.assertIn("Traceback", result["traceback"])
                    self.assertEqual(result["workspace"], str(workspace))
                if status == gui_self_test.PASS:
                    generate.assert_called_once_with(workspace / fixture.name)
                    open_fixture.assert_called_once_with(app, spec, workspace / "example.hdf5")
                    validate.assert_called_once_with(*open_fixture.call_args.args)
                    reader.close.assert_called_once_with()
                    app.view.Destroy.assert_called_once_with()

    def test_worker_reports_workspace_cleanup_failure(self):
        fixture = self.root / "example.txt"
        fixture.write_text("spectrum", encoding="utf-8")
        workspace = self.root / "worker"
        workspace.mkdir()
        spec = gui_self_test.WorkerSpec("test", "Test", fixture.name, "unidec")
        app = SimpleNamespace(eng=SimpleNamespace(), wx_app=Mock(), view=Mock())
        app.view.Destroy.side_effect = RuntimeError("already destroyed")
        with patch.object(gui_self_test, "WORKER_BY_NAME", {"test": spec}), \
                patch.object(gui_self_test.tempfile, "mkdtemp", return_value=str(workspace)), \
                patch.object(gui_self_test, "example_data_dir", return_value=self.root), \
                patch.object(gui_self_test, "_construct_application", return_value=app), \
                patch.object(gui_self_test, "_open_fixture"), patch.object(gui_self_test, "_validate_application"), \
                patch.object(gui_self_test.shutil, "rmtree", side_effect=OSError("directory in use")):
            self.assertEqual(gui_self_test.run_worker("test", self.report), 1)
        self.assertIn("directory in use", json.loads(self.report.read_text(encoding="utf-8"))["message"])

    def test_cancelled_worker_terminates_and_escalates_when_needed(self):
        event = threading.Event()
        for slow_exit in (False, True):
            with self.subTest(slow_exit=slow_exit):
                event.clear()
                process = Mock()

                def communicate(timeout=None):
                    if not event.is_set():
                        event.set()
                        raise subprocess.TimeoutExpired("worker", timeout)
                    if slow_exit and timeout is not None:
                        raise subprocess.TimeoutExpired("worker", timeout)
                    return "stdout", "stderr"

                process.communicate.side_effect = communicate
                callback = Mock()
                with patch.object(gui_self_test.subprocess, "Popen", return_value=process):
                    report = gui_self_test.run_controller(self.report, cancel_event=event, callback=callback)
                self.assertFalse(report["success"])
                result, = report["results"]
                self.assertEqual((result["status"], result["stdout"], result["stderr"]),
                                 (gui_self_test.CANCELLED, "stdout", "stderr"))
                callback.assert_called_once_with(1, result)
                process.terminate.assert_called_once_with()
                self.assertEqual(process.kill.called, slow_exit)

    def test_controller_uses_default_path_and_reports_missing_worker_json(self):
        worker = gui_self_test.WORKERS[0]
        with patch.object(gui_self_test.tempfile, "gettempdir", return_value=str(self.root)), \
                patch.object(gui_self_test, "WORKERS", (worker,)), \
                patch.object(gui_self_test.sys, "frozen", True, create=True), \
                patch.object(gui_self_test, "_run_process", return_value=(3, "", "failed", None)) as run:
            report = gui_self_test.run_controller()
        command = run.call_args.args[0]
        self.assertEqual(command[:3], [sys.executable, "--gui-self-test-worker", worker.name])
        self.assertEqual(report["results"][0]["message"], "Worker exited 3 without a report")
        report_path = Path(report["report_path"])
        self.assertEqual(report_path.parent, self.root)
        self.assertEqual(json.loads(report_path.read_text(encoding="utf-8")), report)

    def test_successful_subprocess_passes_through_output(self):
        result = gui_self_test._run_process([sys.executable, "-c", "print('ready')"], 5)
        self.assertEqual(result, (0, "ready\n", "", None))

    def test_cli_validation_and_controller_exit_codes(self):
        for arguments, message in ((["--report"], "requires a value"),
                                   (["--gui-self-test-worker", "missing"], "requires --report"),
                                   ([], "Expected --gui-self-test")):
            with self.subTest(arguments=arguments), self.assertRaisesRegex(ValueError, message):
                gui_self_test.main(arguments)
        for success in (False, True):
            report = {"success": success, "summary": {gui_self_test.PASS: int(success)},
                      "report_path": str(self.report)}
            with patch.object(gui_self_test, "run_controller", return_value=report) as run:
                self.assertEqual(gui_self_test.main(["--gui-self-test", "--timeout", "3"]), int(not success))
            run.assert_called_once_with(None, timeout=3)
        arguments = ["--gui-self-test-worker", "missing", "--report", str(self.report)]
        with patch.object(sys, "argv", ["gui_self_test", *arguments]), self.assertRaises(SystemExit) as exit_info:
            runpy.run_path(gui_self_test.__file__, run_name="__main__")
        self.assertEqual(exit_info.exception.code, 1)
        self.assertEqual(gui_self_test.main(arguments), 1)


if __name__ == "__main__":
    unittest.main()
