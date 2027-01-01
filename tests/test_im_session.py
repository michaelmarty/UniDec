import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from unidec.modules.IMEng import UniDecIM
from unidec.session import UniDecSession

from tests._test_support import configure_synthetic_triangle, require_engine, synthetic_triangle


class TestUniDecIMSession(unittest.TestCase):
    @require_engine
    def test_synthetic_imms_complete_workflow_uses_mode_specific_contract(self):
        with tempfile.TemporaryDirectory(prefix="unidec-im-session-") as directory:
            root = Path(directory)
            spectrum = root / "synthetic_im.txt"
            triangle = synthetic_triangle()
            mz, dt = np.meshgrid(triangle[:, 0], np.arange(8, 13), indexing="ij")
            intensity = triangle[:, 1, None] * [0, 0.5, 1, 0.5, 0]
            np.savetxt(spectrum, np.column_stack((mz.ravel(), dt.ravel(), intensity.ravel())))
            session = UniDecSession(
                engine=UniDecIM(ignore_args=True, silent=True),
                working_directory=root / "session",
                allowed_input_roots=[root],
            )

            opened = session.open_spectrum(spectrum)
            self.assertTrue(opened["ok"], opened)
            self.assertEqual(session.get_state()["mode"], "imms")
            schema = session.get_parameters()["schema"]
            self.assertIn("mindt", schema)
            self.assertIn("ccsbins", schema)
            self.assertEqual(schema["twaveflag"]["choices"], (0, 1, 2, 3, 4, 5))

            revision = session.get_state()["revision"]
            rejected = session.set_parameters({"twaveflag": 4, "tcal3": 0})
            self.assertEqual(rejected["error"]["code"], "invalid_parameters")
            self.assertEqual(session.get_state()["revision"], revision)
            self.assertEqual(session.get_parameters("twaveflag")["values"], {"twaveflag": 0})

            configure_synthetic_triangle(session.engine)
            session.engine.config.poolflag = 0
            updated = session.set_parameters({
                "minmz": 476,
                "maxmz": 525,
                "mzbins": 1,
                "startz": 2,
                "endz": 2,
                "masslb": -950,
                "massub": -1050,
                "massbins": 2,
                "mzsig": 0.5,
                "mindt": 8,
                "maxdt": 12,
                "subbufdt": 0,
                "smoothdt": 0,
                "dtsig": 0.2,
                "twaveflag": 2,
                "tcal1": 8,
                "tcal2": 1,
                "edc": 0,
                "numit": 6,
                "psig": 0,
                "peakwindow": 10,
                "peakthresh": 0.5,
                "temp": 25,
                "tnaught": 0,
                "ccslb": 60,
                "ccsub": 100,
                "ccsbins": 1,
            })
            self.assertTrue(updated["ok"], updated)

            run = session.run("all")
            self.assertTrue(run["ok"], run)
            self.assertTrue(session.get_state()["available"]["pick_peaks"])
            results = session.get_results(max_peaks=5)
            self.assertTrue(results["ok"], results)
            self.assertGreater(results["peak_count"], 0)
            self.assertEqual(results["peaks"][0]["mass"], 1000)

            processed_plot = session.get_plot("processed_spectrum")
            self.assertTrue(processed_plot["ok"], processed_plot)
            self.assertTrue(Path(processed_plot["path"]).is_file())
            fallback = np.array([[100, 5], [101, 7]])
            with patch.object(session.engine.data, "data2", fallback):
                for data3 in (np.array([]), fallback, np.empty((0, 3))):
                    with self.subTest(shape=data3.shape), patch.object(session.engine.data, "data3", data3):
                        plot = session.get_plot("processed_spectrum")
                        self.assertTrue(plot["ok"], plot)
                        self.assertEqual(plot["source_points"], len(fallback))
            ccs_plot = session.get_plot("ccs_distribution")
            self.assertTrue(ccs_plot["ok"], ccs_plot)
            self.assertTrue(Path(ccs_plot["path"]).is_file())
            self.assertEqual(ccs_plot["xlabel"], "CCS")

            manifest = session.get_run_manifest(run["operation_id"])
            self.assertTrue(manifest["ok"], manifest)
            self.assertEqual(manifest["manifest"]["mode"], "imms")

            checkpoint = session.save_state("imms-checkpoint.zip")
            self.assertTrue(checkpoint["ok"], checkpoint)
            restored = UniDecSession(
                engine=UniDecIM(ignore_args=True, silent=True),
                working_directory=root / "restored",
                allowed_input_roots=[root],
            )
            loaded = restored.load_state(checkpoint["path"])
            self.assertTrue(loaded["ok"], loaded)
            self.assertEqual(restored.get_state()["mode"], "imms")
            self.assertEqual(restored.get_state()["status"], "ready")
            self.assertEqual(restored.get_results()["error"]["code"], "stale_results")
            self.assertAlmostEqual(restored.get_parameters()["values"]["mindt"], 8)
            self.assertEqual(
                restored.save_state(root / "outside-imms.zip")["error"]["code"],
                "path_not_allowed",
            )
            rerun = restored.run("all")
            self.assertTrue(rerun["ok"], rerun)
            self.assertGreater(restored.get_results()["peak_count"], 0)


if __name__ == "__main__":
    unittest.main()
