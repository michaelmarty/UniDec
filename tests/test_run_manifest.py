import unittest

from unidec.run_manifest import RunManifestHistory


class TestRunManifestHistory(unittest.TestCase):
    def test_records_peaks_and_history_are_bounded_and_comparable(self):
        history = RunManifestHistory()
        for operation_id in range(1, 102):
            history.append(
                unidec_version="test",
                session_id="session",
                mode="metaunidec",
                operation_id=operation_id,
                revision=operation_id,
                input_identity={"kind": "test"},
                parameters={"startz": operation_id},
                workload={"spectrum_count": 2},
                stage="all",
                started_at="2026-01-01T00:00:00+00:00",
                duration=0.1,
                response={
                    "ok": True,
                    "results": {
                        "spectrum_count": 2,
                        "peak_count": 30,
                        "mass_points": operation_id,
                        "peaks": [
                            {"mass": float(index), "height": float(30 - index)}
                            for index in range(30)
                        ],
                        "peaks_truncated": False,
                    },
                },
            )

        self.assertIsNone(history.get(1))
        self.assertIsNone(history.compare(1, 101))
        self.assertIsNone(history.compare(101, 102))
        manifest = history.get(101)
        self.assertEqual(history.get(), manifest)
        self.assertEqual(len(manifest["results"]["peaks"]), 25)
        self.assertTrue(manifest["results"]["peaks_truncated"])
        manifest["results"]["peaks"][0]["mass"] = -1.0
        manifest["parameters"]["startz"] = -1
        self.assertEqual(history.get()["results"]["peaks"][0]["mass"], 0.0)
        self.assertEqual(history.get()["parameters"]["startz"], 101)
        comparison = history.compare(100, 101)
        self.assertEqual(comparison["metrics"]["mass_points"]["delta"], 1)
        self.assertEqual(
            comparison["parameter_changes"]["startz"], {"before": 100, "after": 101})

    def test_failed_run_fixture_preserves_provenance_and_bounds_error_text(self):
        history = RunManifestHistory()
        self.assertIsNone(history.get())
        for operation_id, message, expected_message, truncated in (
            (1, "a" * 2000, "a" * 2000, False),
            (2, "b" * 2000 + "extra", "b" * 2000, True),
        ):
            with self.subTest(operation_id=operation_id):
                error = {"code": "invalid_input", "message": message}
                history.append(
                    unidec_version="test",
                    session_id="session",
                    mode="unichrom",
                    operation_id=operation_id,
                    revision=3,
                    input_identity={"kind": "test"},
                    parameters={"startz": 2},
                    workload={"scan_count": 4},
                    stage="all",
                    started_at="2026-01-01T00:00:00+00:00",
                    duration=0.1,
                    response={"ok": False, "error": error, "results": {"peak_count": 1}},
                )
                manifest = history.get()
                self.assertEqual(manifest["status"], "error")
                self.assertEqual(manifest["error"], error)
                self.assertIsNone(manifest["results"])
                self.assertEqual(history.regression_fixture(manifest), {
                    "fixture_schema": "unidec-regression-fixture/v1",
                    "source": {
                        "unidec_version": "test",
                        "mode": "unichrom",
                        "run_operation_id": operation_id,
                        "revision": 3,
                        "input": {"kind": "test"},
                        "parameters": {"startz": 2},
                        "workload": {"scan_count": 4},
                        "requested_stage": "all",
                    },
                    "expected_error": {
                        "code": "invalid_input",
                        "message": expected_message,
                        "message_truncated": truncated,
                    },
                })

    def test_invalid_operation_identifier_is_rejected(self):
        history = RunManifestHistory()
        with self.assertRaisesRegex(ValueError, "integer or null"):
            history.get(True)


if __name__ == "__main__":
    unittest.main()
