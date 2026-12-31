import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np

from unidec.meta_session import MetaUniDecCollectionSession
from unidec.metaunidec.mudeng import MetaUniDec

from tests._test_support import configure_synthetic_triangle, copy_workflow_spectra, require_engine, synthetic_triangle


def file_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class TestMetaUniDecCollectionSession(unittest.TestCase):
    def test_workspace_defaults_and_input_root_validation(self):
        with tempfile.TemporaryDirectory(prefix="meta-default-") as directory:
            root = Path(directory)
            workspace = root / "default"
            with patch("unidec.meta_session.tempfile.mkdtemp", return_value=str(workspace)) as mkdtemp:
                session = MetaUniDecCollectionSession()
            mkdtemp.assert_called_once_with(prefix="metaunidec-session-")
            self.assertEqual(session.allowed_input_roots, (workspace.resolve(),))
            self.assertTrue(workspace.is_dir())
            for roots, message in (((), "At least one"), ((root / "missing",), "existing directories")):
                with self.subTest(roots=roots), self.assertRaisesRegex(ValueError, message):
                    MetaUniDecCollectionSession(working_directory=workspace, allowed_input_roots=roots)

    def test_collection_is_required_before_reading_parameters_running_or_saving(self):
        with tempfile.TemporaryDirectory(prefix="meta-empty-") as directory:
            session = MetaUniDecCollectionSession(working_directory=directory)
            before = session.get_state()
            parameters = session.get_parameters()
            self.assertEqual(parameters["error"]["code"], "no_collection")
            self.assertEqual(parameters["state"], before)
            operations = (
                (session.set_parameters, ({"startz": 5},)),
                (session.run, ()),
                (session.save_checkpoint, ("checkpoint.hdf5",)),
            )
            for operation, args in operations:
                with self.subTest(operation=operation.__name__):
                    failed = operation(*args)
                    self.assertEqual(failed["error"]["code"], "no_collection")
                    self.assertEqual(failed["state"]["revision"], before["revision"])
                    self.assertFalse(session._lock.locked())
            manifest = session.get_run_manifest()["manifest"]
            self.assertEqual(manifest["error"]["code"], "no_collection")
            self.assertEqual(manifest["workload"], {"spectrum_count": 0})
            self.assertEqual(list(Path(directory).iterdir()), [])

    def test_open_historical_8_2_1_project_without_minratio(self):
        fixture = (Path(__file__).parent / "fixtures" / "historical_8_2_1" /
                   "metaunidec-8.2.1-project.hdf5")
        expected = [
            np.array([[500, 2], [501, 4], [502, 8], [503, 6], [504, 2]], dtype=float),
            np.array([[600, 1], [601, 3], [602, 4], [603, 2], [604, 1]], dtype=float),
        ]
        with tempfile.TemporaryDirectory(prefix="meta-historical-project-") as directory:
            project = Path(directory) / fixture.name
            shutil.copy2(fixture, project)
            with h5py.File(project, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["version"], "8.2.0")
                self.assertNotIn("minratio", hdf["config"].attrs)

            meta = MetaUniDec()
            meta.open(str(project))
            self.assertEqual(meta.config.startz, 5)
            self.assertEqual(meta.config.endz, 15)
            self.assertEqual(meta.config.datanorm, 0)
            self.assertEqual(meta.config.minratio, 0.0)
            self.assertEqual([s.name for s in meta.data.spectra], ["low.txt", "high.txt"])
            for spectrum, raw in zip(meta.data.spectra, expected):
                np.testing.assert_allclose(spectrum.rawdata, raw, rtol=0, atol=1e-6)
                np.testing.assert_allclose(spectrum.data2, raw, rtol=0, atol=1e-6)

    @staticmethod
    def _write_collection(path):
        with h5py.File(path, "w") as hdf:
            hdf.require_group("config").attrs["metamode"] = -1
            dataset = hdf.require_group("ms_dataset")
            dataset.attrs["v1name"] = "Collision Voltage"
            dataset.attrs["v2name"] = "Replicate"
            for index, name in enumerate(("low", "high")):
                spectrum = dataset.require_group(str(index))
                values = np.array([[100.0, index + 1.0], [101.0, index + 2.0]])
                spectrum.create_dataset("raw_data", data=values)
                spectrum.create_dataset("processed_data", data=values)
                spectrum.attrs["name"] = name
                spectrum.attrs["Collision Voltage"] = 10 * (index + 1)
                spectrum.attrs["Replicate"] = index + 1

    def test_open_uses_managed_copy_and_returns_bounded_summary(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-input-") as input_directory, \
                tempfile.TemporaryDirectory(prefix="meta-session-work-") as working_directory:
            source = Path(input_directory, "collection.hdf5")
            self._write_collection(source)
            original_digest = file_digest(source)

            session = MetaUniDecCollectionSession(
                working_directory=working_directory,
                allowed_input_roots=(input_directory,),
            )
            response = session.open_collection(source)

            self.assertTrue(response["ok"], response)
            state = response["state"]
            self.assertEqual(state["mode"], "metaunidec")
            self.assertEqual(state["status"], "ready")
            self.assertEqual(state["collection"]["spectrum_count"], 2)
            self.assertEqual(state["collection"]["spectra"][0]["name"], "low")
            self.assertEqual(state["collection"]["spectra"][1]["variable_1"], 20)
            self.assertFalse(state["collection"]["spectra_truncated"])
            first_spectrum = session.engine.data.spectra[0]
            with patch.object(first_spectrum, "name", b"low\xff"), \
                    patch.object(first_spectrum, "var1", Path("sample")), \
                    patch.object(session, "MAX_SPECTRUM_SUMMARIES", 1):
                summary = session.get_state()["collection"]
            self.assertTrue(summary["spectra_truncated"])
            self.assertEqual(len(summary["spectra"]), 1)
            self.assertEqual(summary["spectra"][0]["name"], "low\ufffd")
            self.assertEqual(summary["spectra"][0]["variable_1"], "sample")

            managed_project = Path(session.engine.config.hdf_file)
            self.assertTrue(managed_project.resolve().is_relative_to(Path(working_directory).resolve()))
            self.assertNotEqual(managed_project, source)
            self.assertEqual(file_digest(source), original_digest)
            self.assertFalse(Path(str(source) + "_unidecfiles").exists())
            self.assertFalse(Path(source.parent, source.stem + "_unidecfiles").exists())
            self.assertTrue(Path(managed_project.parent,
                                 managed_project.stem + "_unidecfiles").is_dir())

            parameters = session.get_parameters(("startz", "endz"))
            self.assertTrue(parameters["ok"], parameters)
            self.assertIn("metaunidec", parameters["schema"]["startz"]["modes"])
            invalid = session.get_parameters(("unknown_parameter",))
            self.assertEqual(invalid["error"]["code"], "invalid_parameters")
            self.assertEqual(invalid["state"], state)
            with patch.object(session.engine.config, "update_parameters",
                              side_effect=OSError("parameter write failed")):
                failed = session.set_parameters({"startz": 4})
            self.assertEqual(failed["error"]["code"], "parameter_update_failed")
            self.assertEqual(failed["error"]["message"], "parameter write failed")
            self.assertEqual(failed["state"]["revision"], state["revision"])

            original_startz = parameters["values"]["startz"]
            update = session.set_parameters({"startz": 4, "endz": 40})
            self.assertTrue(update["ok"], update)
            self.assertEqual(session.get_parameters(("startz",))["values"]["startz"], 4)
            rejected = session.set_parameters({"startz": 41, "endz": 40})
            self.assertFalse(rejected["ok"])
            self.assertEqual(rejected["error"]["code"], "invalid_parameters")
            self.assertEqual(session.get_parameters(("startz",))["values"]["startz"], 4)
            self.assertNotEqual(original_startz, 4)
            self.assertEqual(file_digest(source), original_digest)

    def test_open_rejects_a_collection_outside_allowed_roots(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-allowed-") as allowed_directory, \
                tempfile.TemporaryDirectory(prefix="meta-session-other-") as other_directory, \
                tempfile.TemporaryDirectory(prefix="meta-session-work-") as working_directory:
            source = Path(other_directory, "collection.hdf5")
            self._write_collection(source)
            session = MetaUniDecCollectionSession(
                working_directory=working_directory,
                allowed_input_roots=(allowed_directory,),
            )

            response = session.open_collection(source)

            self.assertFalse(response["ok"])
            self.assertEqual(response["error"]["code"], "path_not_allowed")
            missing = session.working_directory / "missing.hdf5"
            self.assertEqual(session.open_collection(missing)["error"]["code"], "not_found")

    def test_collection_mutations_report_busy_without_changing_state(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-busy-") as directory:
            root = Path(directory)
            session = MetaUniDecCollectionSession(working_directory=root)
            before = session.get_state()
            operations = (
                (session.open_collection, (root / "collection.hdf5",)),
                (session.set_parameters, ({"startz": 5},)),
                (session.run, ()),
                (session.export_regression_fixture, (1, "failure.json")),
                (session.save_checkpoint, ("checkpoint.hdf5",)),
            )
            with session._lock:
                for operation, args in operations:
                    with self.subTest(operation=operation.__name__):
                        response = operation(*args)
                        self.assertEqual(response["error"]["code"], "busy")
                        self.assertEqual(response["state"], before)
                        self.assertTrue(session._lock.locked())
            self.assertEqual(list(root.iterdir()), [])

    def test_collection_open_failures_allow_retry(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-open-") as directory:
            root = Path(directory)
            source = root / "collection.hdf5"
            session = MetaUniDecCollectionSession(
                working_directory=root / "work", allowed_input_roots=(root,))
            missing = session.open_collection(source)
            self.assertEqual(missing["error"]["code"], "not_found")

            original = b"invalid HDF5 project"
            source.write_bytes(original)
            failed = session.open_collection(source)
            self.assertEqual(failed["error"]["code"], "open_failed")
            self.assertEqual(failed["state"]["revision"], 0)
            self.assertIsNone(failed["state"]["collection"])
            self.assertEqual(source.read_bytes(), original)

            valid = root / "valid.hdf5"
            self._write_collection(valid)
            retry = session.open_collection(valid)
            self.assertTrue(retry["ok"], retry)

    def test_unavailable_source_hash_does_not_prevent_open(self):
        with tempfile.TemporaryDirectory(prefix="meta-hash-") as directory:
            root = Path(directory)
            source = root / "collection.hdf5"
            self._write_collection(source)
            session = MetaUniDecCollectionSession(working_directory=root / "work", allowed_input_roots=(root,))
            with patch.object(MetaUniDecCollectionSession, "MAX_HASH_BYTES", 0):
                opened = session.open_collection(source)
            self.assertTrue(opened["ok"], opened)
            self.assertEqual(opened["state"]["source"]["hash_status"], "omitted_large_file")
            with patch.object(Path, "open", side_effect=OSError("hash read failed")):
                opened = session.open_collection(source)
            self.assertTrue(opened["ok"], opened)
            self.assertEqual(opened["state"]["source"]["hash_status"], "unavailable")
            self.assertIsNone(opened["state"]["source"]["sha256"])

    def test_native_status_stops_workflow_at_failed_stage(self):
        with tempfile.TemporaryDirectory(prefix="meta-native-status-") as directory:
            root = Path(directory)
            source = root / "collection.hdf5"
            self._write_collection(source)
            session = MetaUniDecCollectionSession(working_directory=root / "work", allowed_input_roots=(root,))
            opened = session.open_collection(source)
            self.assertTrue(opened["ok"], opened)
            for process_code, deconvolution_code, stage in ((7, 0, "processing"), (0, 9, "deconvolution")):
                with self.subTest(stage=stage), patch.object(session.engine, "process_data"), \
                        patch.object(session.engine, "run_unidec", side_effect=lambda: setattr(
                            session.engine, "out", deconvolution_code)) as deconvolve, \
                        patch.object(session.engine, "pick_peaks") as pick_peaks:
                    session.engine.out = process_code
                    failed = session.run()
                if process_code:
                    deconvolve.assert_not_called()
                else:
                    deconvolve.assert_called_once_with()
                pick_peaks.assert_not_called()
                self.assertEqual(failed["error"]["code"], "run_failed")
                self.assertEqual(failed["error"]["message"],
                                 f"MetaUniDec {stage} returned {process_code or deconvolution_code}")
                self.assertEqual(failed["state"]["available"], {
                    "process": process_code == 0, "deconvolve": False, "pick_peaks": False,
                })
                self.assertEqual(failed["state"]["revision"], opened["state"]["revision"])
                self.assertEqual(session.get_results()["error"]["code"], "stale_results")
                self.assertFalse(session._lock.locked())

    @require_engine
    def test_managed_collection_runs_all_and_returns_bounded_results(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-run-") as input_directory, \
                tempfile.TemporaryDirectory(prefix="meta-session-work-") as working_directory:
            source = Path(input_directory, "workflow.hdf5")
            creator = MetaUniDec()
            creator.data.new_file(str(source))
            for index in range(2):
                creator.data.add_data(synthetic_triangle(), name=f"triangle{index}", export=False)
            creator.data.export_hdf5()
            configure_synthetic_triangle(creator)
            creator.config.write_hdf5(str(source))
            original_digest = file_digest(source)

            session = MetaUniDecCollectionSession(
                working_directory=working_directory,
                allowed_input_roots=(input_directory,),
            )
            self.assertTrue(session.open_collection(source)["ok"])
            update = session.set_parameters({
                "startz": 2,
                "endz": 2,
                "masslb": -950,
                "massub": -1050,
                "mzbins": 1,
            })
            self.assertTrue(update["ok"], update)

            response = session.run(stage="all")

            self.assertTrue(response["ok"], response)
            self.assertTrue(all(response["state"]["available"].values()))
            results = session.get_results(max_peaks=5)
            self.assertTrue(results["ok"], results)
            for limit in ("2", True, 0, -1):
                with self.subTest(max_peaks=limit):
                    rejected = session.get_results(limit)
                    self.assertEqual(rejected["error"]["code"], "invalid_limit")
                    self.assertEqual(rejected["state"], response["state"])
            self.assertEqual(results["results"]["spectrum_count"], 2)
            self.assertGreater(results["results"]["mass_points"], 0)
            self.assertGreater(results["results"]["peak_count"], 0)
            self.assertEqual(results["results"]["peaks"][0]["mass"], 1000)
            self.assertLessEqual(len(results["results"]["peaks"]), 5)
            self.assertEqual(file_digest(source), original_digest)
            manifest = session.get_run_manifest(response["operation_id"])
            self.assertTrue(manifest["ok"], manifest)
            self.assertEqual(manifest["manifest"]["mode"], "metaunidec")
            self.assertEqual(manifest["manifest"]["workload"]["spectrum_count"], 2)
            self.assertLessEqual(len(manifest["manifest"]["results"]["peaks"]), 25)
            rejected = session.export_regression_fixture(response["operation_id"], "successful.json")
            self.assertEqual(rejected["error"]["code"], "run_succeeded")
            self.assertFalse(Path(working_directory, "successful.json").exists())

            checkpoint = session.save_checkpoint("checkpoints/workflow.hdf5")
            self.assertTrue(checkpoint["ok"], checkpoint)
            checkpoint_path = Path(checkpoint["path"])
            self.assertTrue(checkpoint_path.is_file())
            invalid_checkpoint = session.save_checkpoint("checkpoints/workflow.zip")
            self.assertFalse(invalid_checkpoint["ok"])
            self.assertEqual(invalid_checkpoint["error"]["code"], "invalid_path")
            duplicate = session.save_checkpoint("checkpoints/workflow.hdf5")
            self.assertFalse(duplicate["ok"])
            self.assertEqual(duplicate["error"]["code"], "already_exists")
            outside = Path(input_directory, "outside.hdf5")
            self.assertEqual(session.save_checkpoint(outside)["error"]["code"], "path_not_allowed")
            self.assertFalse(outside.exists())

            restored = MetaUniDecCollectionSession(
                working_directory=Path(working_directory, "restored"),
                allowed_input_roots=(input_directory, working_directory),
            )
            loaded = restored.load_checkpoint(checkpoint_path)
            self.assertTrue(loaded["ok"], loaded)
            self.assertEqual(loaded["state"]["collection"]["spectrum_count"], 2)
            self.assertEqual(restored.get_parameters(("startz",))["values"]["startz"], 2)
            stale = restored.get_results()
            self.assertFalse(stale["ok"])
            self.assertEqual(stale["error"]["code"], "stale_results")
            for spectrum in restored.engine.data.spectra:
                self.assertEqual(spectrum.massdat[np.argmax(spectrum.massdat[:, 1]), 0], 1000)
                np.testing.assert_allclose(spectrum.rawdata, synthetic_triangle())
            self.assertEqual(file_digest(source), original_digest)

            invalid = session.run(stage="process")
            self.assertFalse(invalid["ok"])
            self.assertEqual(invalid["error"]["code"], "invalid_stage")

    def test_failed_run_exports_bounded_collection_fixture(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-input-") as input_directory, \
                tempfile.TemporaryDirectory(prefix="meta-session-work-") as working_directory:
            source = Path(input_directory, "collection.hdf5")
            self._write_collection(source)
            session = MetaUniDecCollectionSession(
                working_directory=working_directory,
                allowed_input_roots=(input_directory,),
            )
            self.assertTrue(session.open_collection(source)["ok"])
            with patch.object(session.engine, "process_data", side_effect=RuntimeError("x" * 2100)):
                failed = session.run()

            self.assertEqual(failed["error"]["code"], "run_failed")
            operation_id = failed["error"]["operation_id"]
            manifest = session.get_run_manifest(operation_id)["manifest"]
            self.assertEqual(manifest["status"], "error")
            self.assertEqual(manifest["workload"], {"spectrum_count": 2})
            comparison = session.compare_runs(operation_id, operation_id)
            self.assertTrue(comparison["ok"], comparison)
            self.assertEqual(comparison["metrics"]["spectrum_count"], {"before": 2, "after": 2, "delta": 0})
            for invalid_id, code in ((True, "invalid_operation_id"), (-1, "run_not_found")):
                with self.subTest(operation_id=invalid_id):
                    self.assertEqual(session.get_run_manifest(invalid_id)["error"]["code"], code)
                    self.assertEqual(session.compare_runs(invalid_id, operation_id)["error"]["code"], code)
                    self.assertEqual(session.compare_runs(operation_id, invalid_id)["error"]["code"], code)
                    self.assertEqual(
                        session.export_regression_fixture(invalid_id, "missing.json")["error"]["code"], code)
            self.assertFalse(Path(working_directory, "missing.json").exists())
            for destination, code in (("fixture.txt", "invalid_path"),
                                      (source.with_suffix(".json"), "path_not_allowed")):
                with self.subTest(destination=destination):
                    rejected = session.export_regression_fixture(operation_id, destination)
                    self.assertEqual(rejected["error"]["code"], code)
                    self.assertFalse((Path(working_directory) / destination).exists())
            target = session.working_directory / "fixtures" / "meta.json"
            with patch.object(Path, "open", autospec=True,
                              side_effect=OSError("fixture write denied")) as open_file:
                rejected = session.export_regression_fixture(operation_id, target)
            open_file.assert_called_once_with(target, "x", encoding="utf-8")
            self.assertEqual(rejected["error"]["code"], "export_failed")
            self.assertEqual(rejected["error"]["message"], "fixture write denied")
            self.assertFalse(target.exists())

            exported = session.export_regression_fixture(operation_id, target)
            self.assertTrue(exported["ok"], exported)
            fixture = json.loads(Path(exported["path"]).read_text(encoding="utf-8"))
            self.assertEqual(fixture["source"]["mode"], "metaunidec")
            self.assertEqual(fixture["source"]["workload"]["spectrum_count"], 2)
            self.assertEqual(len(fixture["expected_error"]["message"]), 2000)
            self.assertTrue(fixture["expected_error"]["message_truncated"])
            self.assertEqual(
                session.export_regression_fixture(operation_id, "fixtures/meta.json")
                ["error"]["code"],
                "already_exists",
            )

    def test_checkpoint_write_failure_preserves_source_collection(self):
        with tempfile.TemporaryDirectory(prefix="meta-session-checkpoint-") as directory:
            root = Path(directory)
            source = root / "collection.hdf5"
            self._write_collection(source)
            original_digest = file_digest(source)
            session = MetaUniDecCollectionSession(
                working_directory=root / "work", allowed_input_roots=(root,))
            opened = session.open_collection(source)
            self.assertTrue(opened["ok"], opened)
            target = session.working_directory / "checkpoint.hdf5"

            with patch.object(session.engine.config, "write_hdf5",
                              side_effect=OSError("HDF5 write failed")) as write_hdf5:
                failed = session.save_checkpoint(target)

            write_hdf5.assert_called_once_with(session.engine.config.hdf_file)
            self.assertEqual(failed["error"]["code"], "checkpoint_save_failed")
            self.assertEqual(failed["error"]["message"], "HDF5 write failed")
            self.assertFalse(target.exists())
            self.assertEqual(file_digest(source), original_digest)
            retry = session.save_checkpoint(target)
            self.assertTrue(retry["ok"], retry)
            self.assertEqual(file_digest(source), original_digest)


if __name__ == "__main__":
    unittest.main()
