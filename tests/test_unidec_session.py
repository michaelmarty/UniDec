import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import zipfile

import numpy as np

from unidec.session import UniDecSession, UniDecSessionEngineAdapter

from tests._test_support import configure_synthetic_triangle, copy_unidec_example, require_engine, synthetic_triangle


class TestUniDecSession(unittest.TestCase):
    def test_constructor_validates_adapter_and_input_roots(self):
        with tempfile.TemporaryDirectory(prefix="unidec-default-") as directory:
            root = Path(directory)
            workspace = root / "default"
            with patch("unidec.session.tempfile.mkdtemp", return_value=str(workspace)) as mkdtemp:
                session = UniDecSession()
            mkdtemp.assert_called_once_with(prefix="unidec-session-")
            self.assertEqual(session.allowed_input_roots, (workspace.resolve(),))
            self.assertTrue(workspace.is_dir())
            for roots, message in (((), "At least one"), ((root / "missing",), "existing directories")):
                with self.subTest(roots=roots), self.assertRaisesRegex(ValueError, message):
                    UniDecSession(working_directory=workspace, allowed_input_roots=roots)
            with self.assertRaisesRegex(ValueError, "must own the same engine"):
                UniDecSession(engine_adapter=UniDecSessionEngineAdapter(session.engine),
                              working_directory=workspace)

    def test_empty_stale_invalid_and_busy_responses_are_structured(self):
        with tempfile.TemporaryDirectory(prefix="unidec-session-unit-") as directory:
            session = UniDecSession(working_directory=directory)
            self.assertEqual(session.get_state()["status"], "empty")
            failed_run = session.run("all")
            self.assertEqual(failed_run["error"]["code"], "empty")
            failed_manifest = session.get_run_manifest()
            self.assertTrue(failed_manifest["ok"])
            self.assertEqual(failed_manifest["manifest"]["status"], "error")
            self.assertEqual(failed_manifest["manifest"]["error"]["code"], "empty")
            session._run_records[-1]["error"]["message"] = "x" * 2001

            run_id = failed_run["error"]["operation_id"]
            exported = session.export_regression_fixture(run_id, "fixtures/empty-run.json")
            self.assertTrue(exported["ok"], exported)
            fixture_path = Path(exported["path"])
            self.assertTrue(fixture_path.is_file())
            fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
            self.assertEqual(fixture["fixture_schema"], "unidec-regression-fixture/v1")
            self.assertEqual(fixture["source"]["requested_stage"], "all")
            self.assertIsNone(fixture["source"]["input"])
            self.assertEqual(fixture["expected_error"]["code"], "empty")
            self.assertEqual(len(fixture["expected_error"]["message"]), 2000)
            self.assertTrue(fixture["expected_error"]["message_truncated"])
            self.assertNotIn("output_prefix", fixture)
            self.assertNotIn("session_id", fixture["source"])
            self.assertEqual(session.get_state()["status"], "error")
            self.assertEqual(session.get_state()["last_error"]["code"], "empty")
            self.assertEqual(
                session.export_regression_fixture(
                    failed_run["error"]["operation_id"], "fixtures/empty-run.json"
                )["error"]["code"],
                "already_exists",
            )
            self.assertEqual(session.run("unknown")["error"]["code"], "invalid_stage")
            self.assertEqual(session.get_results()["error"]["code"], "stale_results")

            before = session.get_state()
            operations = (
                (session.set_parameters, ({"startz": 8},)),
                (session.open_spectrum, ("spectrum.txt",)),
                (session.run, ()),
                (session.export_regression_fixture, (run_id, "busy.json")),
            )
            with session._lock:
                for operation, args in operations:
                    with self.subTest(operation=operation.__name__):
                        rejected = operation(*args)
                        self.assertEqual(rejected["error"]["code"], "busy")
                        self.assertEqual(rejected["state"], before)
                        self.assertTrue(session._lock.locked())
            self.assertFalse((session.working_directory / "busy.json").exists())
            self.assertEqual(session.export_regression_fixture(-1, "missing.json")["error"]["code"],
                             "run_not_found")
            self.assertFalse((session.working_directory / "missing.json").exists())

            target = session.working_directory / "fixtures" / "retry.json"
            with patch.object(Path, "open", autospec=True,
                              side_effect=OSError("fixture write denied")) as open_file:
                rejected = session.export_regression_fixture(run_id, target)
            open_file.assert_called_once_with(target, "x", encoding="utf-8")
            self.assertEqual(rejected["error"]["code"], "export_failed")
            self.assertEqual(rejected["error"]["message"], "fixture write denied")
            self.assertFalse(target.exists())
            retry = session.export_regression_fixture(run_id, target)
            self.assertTrue(retry["ok"], retry)

    def test_parameter_updates_are_atomic_and_invalidate_results(self):
        with tempfile.TemporaryDirectory(prefix="unidec-session-params-") as directory:
            session = UniDecSession(working_directory=directory)
            original = session.engine.config.startz
            failed = session.set_parameters({"startz": 8, "peakthresh": 2})
            self.assertFalse(failed["ok"])
            self.assertEqual(session.engine.config.startz, original)
            self.assertEqual(session.revision, 0)

            updated = session.set_parameters({"startz": 8, "endz": 24, "massbins": 5})
            self.assertTrue(updated["ok"])
            self.assertEqual(session.revision, 1)
            self.assertEqual(session.engine.config.endz, 24)
            self.assertFalse(any(session.get_state()["available"].values()))

    def test_paths_are_restricted_and_unsafe_checkpoints_are_rejected(self):
        with tempfile.TemporaryDirectory(prefix="unidec-session-paths-") as directory:
            root = Path(directory)
            inputs = root / "inputs"
            inputs.mkdir()
            outside = root / "outside.txt"
            outside.write_text("1 1\n2 2\n", encoding="utf-8")
            session = UniDecSession(
                working_directory=root / "work",
                allowed_input_roots=[inputs],
            )
            self.assertEqual(session.open_spectrum(outside)["error"]["code"], "path_not_allowed")
            self.assertEqual(session.load_state(outside)["error"]["code"], "path_not_allowed")
            missing = session.working_directory / "missing.txt"
            self.assertEqual(session.open_spectrum(missing)["error"]["code"], "not_found")
            self.assertEqual(session.save_state("checkpoint.zip")["error"]["code"], "empty")
            session.engine.config.filename = "opened.txt"
            self.assertEqual(
                session.save_state(root / "outside.zip")["error"]["code"], "path_not_allowed")
            self.assertEqual(session.save_state("checkpoint.txt")["error"]["code"], "invalid_path")
            self.assertFalse((session.working_directory / "checkpoint.txt").exists())

            unsafe = inputs / "unsafe.zip"
            with zipfile.ZipFile(unsafe, "w") as archive:
                archive.writestr("../escape.txt", "no")
            self.assertEqual(session.load_state(unsafe)["error"]["code"], "invalid_checkpoint")

            failed_run = session.run("deconvolve")
            failed_operation_id = failed_run["error"]["operation_id"]
            self.assertEqual(
                session.export_regression_fixture(failed_operation_id, root / "outside.json")
                ["error"]["code"],
                "path_not_allowed",
            )
            self.assertEqual(
                session.export_regression_fixture(failed_operation_id, "failure.txt")
                ["error"]["code"],
                "invalid_path",
            )

    def test_open_errors_and_optional_source_hash(self):
        with tempfile.TemporaryDirectory(prefix="unidec-open-errors-") as directory:
            root = Path(directory)
            session = UniDecSession(working_directory=root / "work", allowed_input_roots=(root,))
            source = root / "spectrum.txt"
            self.assertEqual(session.open_spectrum(source)["error"]["code"], "not_found")
            source.write_text("100 1\n101 2\n", encoding="utf-8")
            with patch.object(session.engine_adapter, "open_spectrum", side_effect=OSError("read failed")):
                failure = session.open_spectrum(source)
            self.assertEqual(failure["error"]["code"], "open_failed")
            self.assertEqual(failure["error"]["message"], "read failed")
            self.assertEqual(failure["state"]["revision"], 0)

            with patch.object(UniDecSession, "MAX_HASH_BYTES", 0):
                opened = session.open_spectrum(source)
            self.assertTrue(opened["ok"], opened)
            manifest = session.get_run_manifest(session.run("pick_peaks")["error"]["operation_id"])
            self.assertEqual(manifest["manifest"]["input"]["hash_status"], "omitted_large_file")
            with patch.object(session.engine_adapter, "open_spectrum"), \
                    patch.object(Path, "open", side_effect=OSError("hash read failed")):
                opened = session.open_spectrum(source)
            self.assertTrue(opened["ok"], opened)
            manifest = session.get_run_manifest(session.run("pick_peaks")["error"]["operation_id"])
            identity = manifest["manifest"]["input"]
            self.assertEqual(identity["hash_status"], "unavailable")
            self.assertIsNone(identity["sha256"])

    def test_stage_errors_and_missing_plot_data_preserve_revision(self):
        with tempfile.TemporaryDirectory(prefix="unidec-stage-errors-") as directory:
            root = Path(directory)
            session = UniDecSession(working_directory=root)
            opened = session.open_spectrum(copy_unidec_example(root, "ADH.txt"))
            self.assertTrue(opened["ok"], opened)
            self.assertEqual(session.run("pick_peaks")["error"]["code"], "stale_prerequisite")
            for result, exception, code, message in (
                    (7, None, "processing_failed", "UniDec processing returned 7"),
                    (None, OSError("read failed"), "run_failed", "read failed")):
                with self.subTest(code=code), \
                        patch.object(session.engine, "process_data", return_value=result, side_effect=exception):
                    failed = session.run("process")
                    self.assertEqual(failed["error"]["code"], code)
                    self.assertEqual(failed["error"]["message"], message)
                    self.assertEqual(failed["state"]["revision"], opened["state"]["revision"])
                    self.assertFalse(any(failed["state"]["available"].values()))
            processed = session.run("process")
            self.assertTrue(processed["ok"], processed)
            for limit in ("2", True, -1):
                with self.subTest(max_peaks=limit):
                    self.assertEqual(session.get_results(limit)["error"]["code"], "invalid_limit")
            self.assertEqual(session.get_plot("unknown")["error"]["code"], "unknown_plot")
            for data in (np.array([]), np.empty((1, 1)), np.empty((0, 2))):
                with self.subTest(shape=data.shape), patch.object(session.engine.data, "data2", data):
                    self.assertEqual(session.get_plot("processed_spectrum")["error"]["code"],
                                     "plot_unavailable")
            self.assertEqual(session.get_state(), processed["state"])

    def test_compare_runs_rejects_invalid_and_missing_ids_in_both_positions(self):
        with tempfile.TemporaryDirectory(prefix="unidec-session-compare-") as directory:
            session = UniDecSession(working_directory=directory)
            run_id = session.run()["error"]["operation_id"]
            for invalid_id, code in ((True, "invalid_operation_id"), (-1, "run_not_found")):
                for before, after in ((invalid_id, run_id), (run_id, invalid_id)):
                    with self.subTest(before=before, after=after):
                        result = session.compare_runs(before, after)
                        self.assertFalse(result["ok"], result)
                        self.assertEqual(result["error"]["code"], code)

    def test_checkpoint_failures_preserve_revision_and_stage_availability(self):
        with tempfile.TemporaryDirectory(prefix="unidec-session-checkpoint-") as directory:
            root = Path(directory)
            session = UniDecSession(working_directory=root / "work", allowed_input_roots=[root])
            opened = session.open_spectrum(copy_unidec_example(root, "ADH.txt"))
            self.assertTrue(opened["ok"], opened)
            processed = session.run("process")
            self.assertTrue(processed["ok"], processed)
            before = session.get_state()
            self.assertTrue(before["available"]["process"])

            corrupt = root / "corrupt.zip"
            corrupt.write_bytes(b"not a ZIP archive")
            valid = root / "valid.zip"
            with zipfile.ZipFile(valid, "w") as archive:
                archive.writestr("input.txt", "1 1\n")

            target = session.working_directory / "checkpoint.zip"
            with session._lock:
                for operation, path in ((session.save_state, target), (session.load_state, valid)):
                    with self.subTest(busy=operation.__name__):
                        failure = operation(path)
                        self.assertEqual(failure["error"]["code"], "busy")
                        self.assertEqual(failure["state"], before)
                        self.assertTrue(session._lock.locked())

            non_zip = root / "checkpoint.txt"
            non_zip.touch()
            for path, code in ((root / "missing.zip", "not_found"), (non_zip, "invalid_path"),
                               (corrupt, "load_failed")):
                with self.subTest(path=path):
                    failure = session.load_state(path)
                    self.assertEqual(failure["error"]["code"], code)
                    self.assertEqual(failure["state"]["revision"], before["revision"])
                    self.assertEqual(failure["state"]["available"], before["available"])
                    self.assertFalse(session._lock.locked())

            with patch.object(session.engine_adapter, "load_state", return_value=False) as load:
                failure = session.load_state(valid)
            operation_id = failure["error"]["operation_id"]
            load.assert_called_once_with(session.working_directory / f"operation-{operation_id}" / valid.name)
            self.assertEqual(failure["error"]["code"], "load_failed")
            self.assertEqual(failure["error"]["message"], f"Could not load {valid.resolve()}")
            self.assertEqual(failure["state"]["revision"], before["revision"])
            self.assertEqual(failure["state"]["available"], before["available"])
            self.assertFalse(session._lock.locked())

            cases = (
                (session.save_state, "checkpoint.zip", OSError("write failed"), "save_failed"),
                (session.save_state, "checkpoint.zip", NotImplementedError("save unsupported"),
                 "unsupported_mode"),
                (session.load_state, valid, OSError("read failed"), "load_failed"),
                (session.load_state, valid, NotImplementedError("load unsupported"),
                 "unsupported_mode"),
            )
            for operation, path, error, code in cases:
                with self.subTest(operation=operation.__name__, error=error), \
                        patch.object(session.engine_adapter, operation.__name__, side_effect=error):
                    failure = operation(path)
                    self.assertFalse(failure["ok"], failure)
                    self.assertEqual(failure["error"]["code"], code)
                    self.assertEqual(failure["error"]["message"], str(error))
                    self.assertEqual(session.revision, before["revision"])
                    self.assertEqual(session.get_state()["available"], before["available"])
                    self.assertFalse(session._lock.locked())
            self.assertFalse(target.exists())

    @require_engine
    def test_synthetic_headless_rerun_produces_fresh_bounded_results(self):
        with tempfile.TemporaryDirectory(prefix="unidec-session-adh-") as directory:
            root = Path(directory)
            spectrum = root / "triangle.txt"
            np.savetxt(spectrum, synthetic_triangle())
            session = UniDecSession(
                working_directory=root / "session",
                allowed_input_roots=[root],
            )

            failed = session.run("all")
            self.assertEqual(failed["error"]["code"], "empty")
            opened = session.open_spectrum(spectrum)
            self.assertTrue(opened["ok"], opened)
            configure_synthetic_triangle(session.engine)
            first_revision = session.revision
            first_run = session.run("all")
            self.assertTrue(first_run["ok"], first_run)
            self.assertEqual(
                session.export_regression_fixture(first_run["operation_id"], "successful.json")
                ["error"]["code"],
                "run_succeeded",
            )
            first_operation_id = first_run["operation_id"]
            first_manifest = session.get_run_manifest(first_operation_id)
            self.assertTrue(first_manifest["ok"], first_manifest)
            self.assertEqual(first_manifest["manifest"]["requested_stage"], "all")
            self.assertEqual(first_manifest["manifest"]["input"]["kind"], "spectrum")
            self.assertEqual(first_manifest["manifest"]["input"]["hash_status"], "complete")
            self.assertEqual(len(first_manifest["manifest"]["input"]["sha256"]), 64)
            first_results = session.get_results(max_peaks=2)
            self.assertTrue(first_results["ok"])
            self.assertEqual(first_results["peaks"][0]["mass"], 1000)
            failed_id = failed["error"]["operation_id"]
            manifest_results = first_manifest["manifest"]["results"]
            metrics = {
                "r_squared": manifest_results["r_squared"],
                "peak_count": manifest_results["peak_count"],
                "dominant_peak_mass": manifest_results["peaks"][0]["mass"],
            }
            for before_side, after_side in (("before", "after"), ("after", "before")):
                run_ids = {before_side: failed_id, after_side: first_operation_id}
                comparison = session.compare_runs(run_ids["before"], run_ids["after"])
                self.assertTrue(comparison["ok"], comparison)
                for metric, value in metrics.items():
                    self.assertIsNotNone(value)
                    self.assertEqual(
                        comparison[metric], {before_side: None, after_side: value, "delta": None})
            self.assertEqual(
                first_manifest["manifest"]["results"]["peak_count"],
                first_results["peak_count"],
            )
            self.assertLessEqual(len(first_results["peaks"]), 2)
            plot = session.get_plot("mass_distribution")
            self.assertTrue(plot["ok"], plot)
            self.assertTrue(Path(plot["path"]).is_file())
            self.assertGreater(plot["source_points"], 0)
            self.assertEqual(plot["xlabel"], "Mass (Da)")

            updated = session.set_parameters({"startz": 1, "endz": 3})
            self.assertTrue(updated["ok"], updated)
            self.assertGreater(session.revision, first_revision)
            self.assertEqual(session.get_results()["error"]["code"], "stale_results")
            self.assertEqual(session.get_plot("mass_distribution")["error"]["code"], "stale_plot")
            second_run = session.run("all")
            self.assertTrue(second_run["ok"], second_run)
            comparison = session.compare_runs(first_operation_id, second_run["operation_id"])
            self.assertTrue(comparison["ok"], comparison)
            self.assertEqual(
                comparison["parameter_changes"]["startz"],
                {"before": first_manifest["manifest"]["parameters"]["startz"], "after": 1},
            )
            self.assertEqual(
                comparison["parameter_changes"]["endz"],
                {"before": first_manifest["manifest"]["parameters"]["endz"], "after": 3},
            )
            self.assertIsNotNone(comparison["r_squared"]["delta"])
            self.assertIsNotNone(comparison["dominant_peak_mass"]["delta"])
            second_results = session.get_results()
            self.assertTrue(second_results["ok"])
            self.assertEqual(second_results["revision"], session.revision)
            self.assertTrue(session.get_state()["available"]["pick_peaks"])

            checkpoint = session.save_state("checkpoint.zip")
            self.assertTrue(checkpoint["ok"], checkpoint)
            self.assertTrue(Path(checkpoint["path"]).is_file())
            self.assertEqual(session.save_state("checkpoint.zip")["error"]["code"], "already_exists")

            restored = UniDecSession(
                working_directory=root / "restored",
                allowed_input_roots=[root],
            )
            loaded = restored.load_state(checkpoint["path"])
            self.assertTrue(loaded["ok"], loaded)
            self.assertEqual(restored.get_state()["status"], "ready")
            self.assertEqual(restored.get_results()["error"]["code"], "stale_results")


if __name__ == "__main__":
    unittest.main()
