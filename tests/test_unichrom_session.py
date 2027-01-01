import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np

from unidec.modules.ChromEng import ChromEngine
from unidec.unichrom_session import UniChromSession
from tests._test_support import configure_synthetic_triangle, require_engine, synthetic_triangle


class TestUniChromSession(unittest.TestCase):
    def test_workspace_defaults_and_input_root_validation(self):
        with tempfile.TemporaryDirectory(prefix="unichrom-default-") as directory:
            root = Path(directory)
            workspace = root / "default"
            with patch("unidec.unichrom_session.tempfile.mkdtemp", return_value=str(workspace)) as mkdtemp:
                session = UniChromSession()
            mkdtemp.assert_called_once_with(prefix="unichrom-session-")
            self.assertEqual(session.allowed_input_roots, (workspace.resolve(),))
            self.assertTrue(workspace.is_dir())
            for roots, message in (((), "At least one"), ((root / "missing",), "existing directories")):
                with self.subTest(roots=roots), self.assertRaisesRegex(ValueError, message):
                    UniChromSession(working_directory=workspace, allowed_input_roots=roots)

    def test_empty_session_reports_missing_chromatogram_and_unsupported_stage(self):
        with tempfile.TemporaryDirectory(prefix="unichrom-empty-") as directory:
            root = Path(directory)
            session = UniChromSession(working_directory=root)
            before = session.get_state()
            for response, code in ((session.get_parameters(), "no_chromatogram"),
                                   (session.run("process"), "invalid_stage")):
                self.assertEqual(response["error"]["code"], code)
                self.assertEqual(response["state"], before)
            operations = (
                (session.open_chromatogram, (root / "missing.mzML",), "not_found"),
                (session.create_time_windows, (1.0,), "no_chromatogram"),
                (session.set_parameters, ({"chromsig": 0},), "no_chromatogram"),
                (session.run, (), "no_chromatogram"),
            )
            for operation, args, code in operations:
                with self.subTest(operation=operation.__name__):
                    failed = operation(*args)
                    self.assertEqual(failed["error"]["code"], code)
                    self.assertEqual(failed["state"]["revision"], before["revision"])
                    self.assertFalse(session._lock.locked())
            manifest = session.get_run_manifest()["manifest"]
            self.assertEqual(manifest["error"]["code"], "no_chromatogram")
            self.assertEqual(manifest["workload"], {"scan_count": 0, "window_count": 0})
            self.assertEqual(list(root.iterdir()), [])

    @staticmethod
    def _importer():
        importer = Mock()
        importer.get_polarity.return_value = "Positive"
        importer.get_tic.return_value = [[0.0, 10.0], [1.0, 20.0], [2.0, 5.0]]
        importer.get_bpc.return_value = [[0.0, 4.0], [1.0, 8.0], [2.0, 3.0]]
        importer.scans = [1, 2, 3]
        importer.times = [0.0, 1.0, 2.0]
        importer.get_scans_from_times.side_effect = lambda values: [
            int(values[0]) + 1, int(values[1]) + 1]
        importer.get_avg_scan.return_value = np.array([[500.0, 10.0], [501.0, 5.0]])
        importer.get_times_from_scans.side_effect = lambda values: (
            float(values[0] - 1),
            float((values[0] + values[1]) / 2 - 1),
            float(values[1] - 1),
        )
        return importer

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_open_file_routes_derived_project_to_managed_directory(self, create_importer):
        create_importer.return_value = self._importer()
        with tempfile.TemporaryDirectory(prefix="unichrom-input-") as input_directory, \
                tempfile.TemporaryDirectory(prefix="unichrom-work-") as working_directory:
            source = Path(input_directory, "sample.mzML")
            source.touch()
            session = UniChromSession(
                engine=ChromEngine(),
                working_directory=working_directory,
                allowed_input_roots=(input_directory,),
            )

            response = session.open_chromatogram(source)

            self.assertTrue(response["ok"], response)
            state = response["state"]
            self.assertEqual(state["mode"], "unichrom")
            self.assertEqual(state["chromatogram"]["scan_count"], 3)
            self.assertEqual(state["chromatogram"]["tic"]["points"], 3)
            self.assertEqual(state["chromatogram"]["bpc"]["maximum_intensity"], 8.0)
            for axis in (np.array([]), np.empty((1, 1)), np.empty((0, 2))):
                with self.subTest(shape=axis.shape), patch.object(session.engine, "bpcdat", axis):
                    self.assertEqual(session.get_state()["chromatogram"]["bpc"],
                                     {"points": 0, "time_range": None, "maximum_intensity": None})
            managed = Path(session.engine.config.hdf_file)
            self.assertTrue(managed.resolve().is_relative_to(Path(working_directory).resolve()))
            self.assertTrue(managed.is_file())
            self.assertFalse(Path(input_directory, "sample.hdf5").exists())
            self.assertFalse(Path(input_directory, "sample_unidecfiles").exists())

            parameters = session.get_parameters(("chromatogram_type", "time_window", "chromsig"))
            self.assertTrue(parameters["ok"], parameters)
            self.assertIn("unichrom", parameters["schema"]["time_window"]["modes"])
            self.assertEqual(session.get_parameters(("unknown_parameter",))["error"]["code"],
                             "invalid_parameters")
            with patch.object(session.engine.config, "update_parameters",
                              side_effect=OSError("parameter write failed")):
                failed = session.set_parameters({"chromsig": 0})
            self.assertEqual(failed["error"]["code"], "parameter_update_failed")
            self.assertEqual(failed["error"]["message"], "parameter write failed")
            self.assertEqual(failed["state"]["revision"], state["revision"])
            updated = session.set_parameters({"chromatogram_type": 1, "chromsig": 0})
            self.assertTrue(updated["ok"], updated)
            rejected_parameters = session.set_parameters({"time_start": 2, "time_end": 1})
            self.assertFalse(rejected_parameters["ok"])
            self.assertEqual(rejected_parameters["error"]["code"], "invalid_parameters")
            self.assertEqual(session.engine.config.chromatogram_type, 1)

            failed = session.run()
            self.assertEqual(failed["error"]["code"], "no_windows")
            operation_id = failed["error"]["operation_id"]
            manifest = session.get_run_manifest(operation_id)["manifest"]
            self.assertEqual(manifest["workload"], {"scan_count": 3, "window_count": 0})
            comparison = session.compare_runs(operation_id, operation_id)
            self.assertTrue(comparison["ok"], comparison)
            self.assertEqual(comparison["metrics"]["scan_count"], {"before": 3, "after": 3, "delta": 0})
            for invalid_id, code in ((True, "invalid_operation_id"), (-1, "run_not_found")):
                with self.subTest(operation_id=invalid_id):
                    self.assertEqual(session.get_run_manifest(invalid_id)["error"]["code"], code)
                    self.assertEqual(session.compare_runs(invalid_id, operation_id)["error"]["code"], code)
                    self.assertEqual(session.compare_runs(operation_id, invalid_id)["error"]["code"], code)
                    self.assertEqual(
                        session.export_regression_fixture(invalid_id, "missing.json")["error"]["code"], code)
            self.assertFalse(Path(working_directory, "missing.json").exists())
            for limit in ("2", True, 0, -1):
                with self.subTest(max_peaks=limit):
                    self.assertEqual(session.get_results(limit)["error"]["code"], "invalid_limit")
            for destination, code in (("fixture.txt", "invalid_path"),
                                      (source.with_suffix(".json"), "path_not_allowed")):
                with self.subTest(destination=destination):
                    rejected = session.export_regression_fixture(operation_id, destination)
                    self.assertEqual(rejected["error"]["code"], code)
                    self.assertFalse((Path(working_directory) / destination).exists())
            target = session.working_directory / "fixtures" / "no-windows.json"
            with patch.object(Path, "open", autospec=True,
                              side_effect=OSError("fixture write denied")) as open_file:
                rejected = session.export_regression_fixture(operation_id, target)
            open_file.assert_called_once_with(target, "x", encoding="utf-8")
            self.assertEqual(rejected["error"]["code"], "export_failed")
            self.assertEqual(rejected["error"]["message"], "fixture write denied")
            self.assertFalse(target.exists())

            exported = session.export_regression_fixture(operation_id, target)
            self.assertTrue(exported["ok"], exported)
            fixture_path = Path(exported["path"])
            original = fixture_path.read_bytes()
            fixture = json.loads(original)
            self.assertEqual(fixture["source"]["mode"], "unichrom")
            self.assertEqual(fixture["source"]["workload"]["window_count"], 0)
            rejected = session.export_regression_fixture(operation_id, fixture_path)
            self.assertEqual(rejected["error"]["code"], "already_exists")
            self.assertEqual(fixture_path.read_bytes(), original)

            windows = session.create_time_windows(width=1.0, start=0.0, end=2.0)
            self.assertTrue(windows["ok"], windows)
            self.assertEqual(windows["state"]["chromatogram"]["window_count"], 2)
            self.assertEqual(session.engine.data.v1name, "timemid")
            self.assertEqual(session.engine.data.v2name, "scanstart")
            self.assertTrue(managed.is_file())
            self.assertFalse(Path(input_directory, "sample.hdf5").exists())

            for args, message in (
                    ((True,), "width"), (("1",), "width"), ((float("inf"),), "width"), ((0,), "width"),
                    ((1, True, 2), "start"), ((1, 0, "2"), "end"), ((1, 0, float("nan")), "end"),
                    ((1, 0), "both"), ((1, 2, 2), "less than")):
                with self.subTest(args=args), patch.object(session.engine, "add_regular_times") as add_windows:
                    rejected = session.create_time_windows(*args)
                    add_windows.assert_not_called()
                    self.assertEqual(rejected["error"]["code"], "invalid_windows")
                    self.assertIn(message, rejected["error"]["message"])
                    self.assertEqual(rejected["state"]["revision"], windows["state"]["revision"])
                    self.assertEqual(rejected["state"]["chromatogram"]["window_count"], 2)

            with patch.object(session.engine, "add_regular_times", side_effect=OSError("scan read failed")):
                rejected = session.create_time_windows(width=1.0)
            self.assertEqual(rejected["error"]["code"], "window_creation_failed")
            self.assertEqual(rejected["error"]["message"], "scan read failed")
            self.assertEqual(rejected["state"]["revision"], windows["state"]["revision"])
            self.assertEqual(rejected["state"]["chromatogram"]["window_count"], 2)
            retry = session.create_time_windows(width=1.0)
            self.assertTrue(retry["ok"], retry)
            self.assertEqual(retry["state"]["chromatogram"]["window_count"], 2)

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_open_vendor_directory_and_reject_outside_root(self, create_importer):
        create_importer.return_value = self._importer()
        with tempfile.TemporaryDirectory(prefix="unichrom-input-") as input_directory, \
                tempfile.TemporaryDirectory(prefix="unichrom-other-") as other_directory, \
                tempfile.TemporaryDirectory(prefix="unichrom-work-") as working_directory:
            vendor_directory = Path(input_directory, "sample.raw")
            vendor_directory.mkdir()
            outside = Path(other_directory, "outside.raw")
            outside.mkdir()
            session = UniChromSession(
                engine=ChromEngine(),
                working_directory=working_directory,
                allowed_input_roots=(input_directory,),
            )

            opened = session.open_chromatogram(vendor_directory)
            self.assertTrue(opened["ok"], opened)
            self.assertEqual(opened["state"]["source"]["kind"], "directory")

            rejected = session.open_chromatogram(outside)
            self.assertFalse(rejected["ok"])
            self.assertEqual(rejected["error"]["code"], "path_not_allowed")
            workspace_source = session.working_directory / "sample.raw"
            workspace_source.mkdir()
            rejected = session.open_chromatogram(workspace_source)
            self.assertEqual(rejected["error"]["code"], "path_not_allowed")

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_importer_open_failure_allows_retry(self, create_importer):
        with tempfile.TemporaryDirectory(prefix="unichrom-open-failure-") as directory:
            root = Path(directory)
            source = root / "sample.mzML"
            source.write_bytes(b"test source sentinel")
            session = UniChromSession(working_directory=root / "work", allowed_input_roots=(root,))
            create_importer.side_effect = OSError("importer could not read source")

            failed = session.open_chromatogram(source)

            create_importer.assert_called_once_with(str(source.resolve()))
            self.assertEqual(failed["error"]["code"], "open_failed")
            self.assertEqual(failed["error"]["message"], "importer could not read source")
            self.assertEqual(failed["state"]["revision"], 0)
            self.assertIsNone(failed["state"]["source"])
            self.assertEqual(source.read_bytes(), b"test source sentinel")
            create_importer.side_effect = None
            create_importer.return_value = self._importer()
            retry = session.open_chromatogram(source)
            self.assertTrue(retry["ok"], retry)

    def test_chromatogram_mutations_report_busy_without_changing_state(self):
        with tempfile.TemporaryDirectory(prefix="unichrom-busy-") as directory:
            root = Path(directory)
            session = UniChromSession(working_directory=root)
            before = session.get_state()
            operations = (
                (session.open_chromatogram, (root / "sample.mzML",)),
                (session.create_time_windows, (1.0,)),
                (session.set_parameters, ({"chromsig": 0},)),
                (session.run, ()),
                (session.export_regression_fixture, (1, "failure.json")),
            )
            with session._lock:
                for operation, args in operations:
                    with self.subTest(operation=operation.__name__):
                        response = operation(*args)
                        self.assertEqual(response["error"]["code"], "busy")
                        self.assertEqual(response["state"], before)
                        self.assertTrue(session._lock.locked())
            self.assertEqual(list(root.iterdir()), [])

    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_engine_failures_leave_results_stale_at_the_failed_stage(self, create_importer):
        create_importer.return_value = self._importer()
        with tempfile.TemporaryDirectory(prefix="unichrom-run-failure-") as directory:
            root = Path(directory)
            source = root / "sample.mzML"
            source.touch()
            session = UniChromSession(working_directory=root / "work", allowed_input_roots=(root,))
            opened = session.open_chromatogram(source)
            self.assertTrue(opened["ok"], opened)
            windows = session.create_time_windows(1.0, 0.0, 2.0)
            self.assertTrue(windows["ok"], windows)

            for process_code, deconvolve_code, stage in ((7, 0, "processing"), (0, 9, "deconvolution")):
                with self.subTest(stage=stage), \
                        patch.object(session.engine, "process_data") as process, \
                        patch.object(session.engine, "run_unidec", return_value=deconvolve_code) as deconvolve, \
                        patch.object(session.engine, "pick_peaks") as pick_peaks:
                    session.engine.out = process_code
                    failed = session.run()

                    process.assert_called_once_with()
                    if process_code:
                        deconvolve.assert_not_called()
                    else:
                        deconvolve.assert_called_once_with()
                    pick_peaks.assert_not_called()
                    self.assertEqual(failed["error"]["code"], "run_failed")
                    self.assertEqual(failed["error"]["message"],
                                     f"UniChrom {stage} returned {process_code or deconvolve_code}")
                    self.assertEqual(failed["state"]["available"], {
                        "process": process_code == 0, "deconvolve": False, "pick_peaks": False,
                    })
                    self.assertEqual(failed["state"]["revision"], windows["state"]["revision"])
                    stale = session.get_results()
                    self.assertEqual(stale["error"]["code"], "stale_results")
                    self.assertEqual(stale["state"], failed["state"])
                    self.assertFalse(session._lock.locked())

    @require_engine
    @patch("unidec.modules.ChromEng.ImporterFactory.create_importer")
    def test_managed_windows_complete_native_workflow(self, create_importer):
        importer = self._importer()
        importer.get_avg_scan.return_value = synthetic_triangle()
        create_importer.return_value = importer
        with tempfile.TemporaryDirectory(prefix="unichrom-input-") as input_directory, \
                tempfile.TemporaryDirectory(prefix="unichrom-work-") as working_directory:
            source = Path(input_directory, "workflow.mzML")
            source.write_bytes(b"test source sentinel")
            original = source.read_bytes()
            session = UniChromSession(
                engine=ChromEngine(),
                working_directory=working_directory,
                allowed_input_roots=(input_directory,),
            )
            self.assertTrue(session.open_chromatogram(source)["ok"])
            self.assertTrue(session.create_time_windows(1.0, 0.0, 2.0)["ok"])
            configure_synthetic_triangle(session.engine)
            update = session.set_parameters({
                "startz": 2,
                "endz": 2,
                "masslb": -950,
                "massub": -1050,
                "mzbins": 1,
                "chromsig": 0,
            })
            self.assertTrue(update["ok"], update)

            response = session.run(stage="all")

            self.assertTrue(response["ok"], response)
            self.assertTrue(all(response["state"]["available"].values()))
            results = session.get_results(max_peaks=5)
            self.assertTrue(results["ok"], results)
            self.assertEqual(results["results"]["window_count"], 2)
            self.assertGreater(results["results"]["peak_count"], 0)
            self.assertEqual(results["results"]["peaks"][0]["mass"], 1000)
            self.assertLessEqual(len(results["results"]["peaks"]), 5)
            self.assertEqual(source.read_bytes(), original)
            manifest = session.get_run_manifest(response["operation_id"])["manifest"]
            self.assertEqual(manifest["workload"]["window_count"], 2)
            self.assertEqual(manifest["results"]["window_count"], 2)
            self.assertLessEqual(len(manifest["results"]["peaks"]), 25)
            rejected = session.export_regression_fixture(response["operation_id"], "successful.json")
            self.assertEqual(rejected["error"]["code"], "run_succeeded")
            self.assertFalse(Path(working_directory, "successful.json").exists())


if __name__ == "__main__":
    unittest.main()
