import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch
import zipfile

from unidec.modules.CDEng import UniDecCD
from unidec.modules.unidecstructure import UniDecConfig
from unidec.session import UniChromCDSession, UniDecCDSessionEngineAdapter, UniDecSession

from tests._test_support import copy_unidec_example


class TestUniDecCDSession(unittest.TestCase):
    def test_adapter_handles_reopen_processing_failure_and_checkpoint_without_cache(self):
        with tempfile.TemporaryDirectory(prefix="unidec-cd-session-errors-") as directory:
            root = Path(directory)
            engine = UniDecCD()
            session = UniDecSession(
                engine=engine, engine_adapter=UniDecCDSessionEngineAdapter(engine),
                working_directory=root,
            )
            source = root / "sample.dmt"
            source.touch()
            previous_importer = Mock()
            engine.importer = previous_importer

            def open_file(path, refresh):
                previous_importer.close.assert_called_once_with()
                engine.config.filename = Path(path).name

            with patch.object(engine, "open_file", side_effect=open_file) as open_spectrum:
                opened = session.open_spectrum(source)
                self.assertTrue(opened["ok"], opened)
                open_spectrum.assert_called_once_with(str(source.resolve()), refresh=True)
            with patch.object(engine, "process_data", return_value=0) as process:
                failed = session.run("process")
                process.assert_called_once_with(transform=True)
            self.assertEqual(failed["error"]["code"], "processing_failed")
            self.assertEqual(failed["error"]["message"], "CD-MS processing did not produce a histogram")
            self.assertEqual(failed["state"]["available"], opened["state"]["available"])

            checkpoint = root / "missing-cache.zip"
            with zipfile.ZipFile(checkpoint, "w") as archive:
                archive.writestr("config.dat", "")
            with patch.object(engine, "open_file") as open_spectrum:
                rejected = session.load_state(checkpoint)
            open_spectrum.assert_not_called()
            self.assertEqual(rejected["error"]["code"], "load_failed")
            self.assertEqual(rejected["state"]["revision"], opened["state"]["revision"])

    def test_bundled_cdms_complete_workflow_uses_managed_outputs(self):
        with tempfile.TemporaryDirectory(prefix="unidec-cd-session-") as directory:
            root = Path(directory)
            spectrum = copy_unidec_example(root, "CDMS", "BgalGroEL.dmt")
            engine = UniDecCD()
            session = UniDecSession(
                engine=engine,
                engine_adapter=UniDecCDSessionEngineAdapter(engine),
                working_directory=root / "session",
                allowed_input_roots=[root],
            )
            try:
                opened = session.open_spectrum(spectrum)
                self.assertTrue(opened["ok"], opened)
                self.assertEqual(session.get_state()["mode"], "cdms")
                self.assertTrue(Path(engine.config.udir).resolve().is_relative_to((root / "session").resolve()))
                self.assertFalse((root / "BgalGroEL_unidecfiles").exists())

                updated = session.set_parameters({
                    "minmz": 5000.103515625,
                    "maxmz": 19937.166015625,
                    "mzbins": 10,
                    "startz": 30,
                    "endz": 80,
                    "masslb": 5000,
                    "massub": 1000000,
                    "massbins": 100,
                    "numit": 100,
                    "mzsig": 5,
                    "psig": 1,
                    "psfun": 0,
                    "psfunz": 0,
                    "CDslope": 110750,
                    "CDzbins": 1,
                    "CDres": 0,
                    "zsig": 5,
                    "cdzsig": 1e-6,
                    "CDcalmode": 1,
                })
                self.assertTrue(updated["ok"], updated)

                run = session.run("all")
                self.assertTrue(run["ok"], run)
                results = session.get_results(max_peaks=5)
                self.assertTrue(results["ok"], results)
                self.assertGreater(results["peak_count"], 0)
                self.assertGreaterEqual(results["r_squared"], 0)
                self.assertTrue(Path(session.get_plot("mass_distribution")["path"]).is_file())
                checkpoint = session.save_state("cdms.zip")
                self.assertTrue(checkpoint["ok"], checkpoint)
                restored_engine = UniDecCD()
                restored = UniDecSession(
                    engine=restored_engine,
                    engine_adapter=UniDecCDSessionEngineAdapter(restored_engine),
                    working_directory=root / "restored",
                    allowed_input_roots=[root],
                )
                loaded = restored.load_state(checkpoint["path"])
                self.assertTrue(loaded["ok"], loaded)
                self.assertEqual(restored.get_state()["mode"], "cdms")
                self.assertEqual(restored.get_results()["error"]["code"], "stale_results")
                rerun = restored.run("all")
                self.assertTrue(rerun["ok"], rerun)
                self.assertGreater(restored.get_results()["peak_count"], 0)
                restored_engine.importer.close()
            finally:
                importer = getattr(engine, "importer", None)
                if importer is not None:
                    importer.close()


class TestUniChromCDSession(unittest.TestCase):
    def test_discovers_scoped_defaults_and_updates_live_config_atomically(self):
        with tempfile.TemporaryDirectory(prefix="unidec-uccd-session-") as directory:
            session = UniChromCDSession(working_directory=directory)
            initial = session.get_parameters(["htbit", "HTtimepad", "FTflatten", "CDScanCompress"])
            self.assertEqual(initial["values"], {
                "htbit": "3", "HTtimepad": 0, "FTflatten": True, "CDScanCompress": 0,
            })
            self.assertEqual(UniDecConfig().CDScanCompress, 0)
            schema = initial["schema"]
            self.assertEqual(schema["HTtimepad"]["text_key"], "HTtimepad")
            for mode in ("HT/mHT", "FT/aFT", "MRS/PP"):
                self.assertIn(mode, schema["HTtimepad"]["description"])
            self.assertEqual(schema["HToutputlb"]["text_key"], "HToutputlb")
            self.assertIn("CDslope", schema)
            self.assertIn("uccd", schema["CDslope"]["modes"])
            self.assertIn("chromsig", schema)
            self.assertIn("chromatogram_type", schema)
            self.assertFalse({"HTxaxis", "HTcycletime", "chromatogram_norm", "htseq"} & schema.keys())

            values = {"demultiplexmode": "aFT", "HTtimepad": 2.5, "htbit": "5S4",
                      "FTstart": 15.0, "FTend": 425.0, "FTflatten": False}
            changed = session.set_parameters(values)
            self.assertTrue(changed["ok"], changed)
            self.assertEqual(changed["state"]["mode"], "uccd")
            self.assertEqual(changed["values"], values)
            self.assertEqual(session.get_parameters(list(values))["values"], values)
            self.assertEqual(session.engine.config.HTtimepad, 2.5)
            self.assertIs(session.engine.config.FTflatten, False)

            for invalid in ({"htbit": "unknown"}, {"FTflatten": 0}, {"demultiplexmode": "missing"}):
                with self.subTest(invalid=invalid):
                    failed = session.set_parameters({"HTtimepad": 4.0, **invalid})
                    self.assertFalse(failed["ok"])
                    self.assertEqual(failed["error"]["code"], "invalid_parameters")
                    self.assertEqual(failed["state"]["revision"], changed["state"]["revision"])
                    self.assertEqual(session.get_parameters(list(values))["values"], values)

            self.assertTrue(session.set_parameters({"demultiplexmode": "PP"})["ok"])
            self.assertEqual(session.engine.config.HTtimepad, 2.5)
            session.engine.config.HTksmooth = 11
            session.engine.config.CDScanCompress = 4
            session.engine.config.default_decon_params()
            self.assertEqual(session.engine.config.HTksmooth, 0)
            self.assertEqual(session.engine.config.CDScanCompress, 0)
            self.assertEqual(session.engine.config.htbit, "5S4")
            self.assertEqual(session.engine.config.HTtimepad, 2.5)

    def test_other_session_modes_exclude_demultiplexing_controls(self):
        plain_cd = UniDecCD().config
        plain_cd.cdmsflag = 2
        unichrom = UniDecConfig()
        unichrom.agent_mode = "unichrom"
        for config in (plain_cd, unichrom, UniDecConfig()):
            self.assertFalse({"HTtimepad", "demultiplexmode", "FTflatten"} & config.parameter_schema().keys())


if __name__ == "__main__":
    unittest.main()
