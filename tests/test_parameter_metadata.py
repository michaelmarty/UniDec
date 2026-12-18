import unittest

import numpy as np

from unidec.modules import isodec_config, unidec_data, unidec_parameters, unidecstructure
from unidec.modules.unidecstructure import UniDecConfig


class TestConventionalParameterMetadata(unittest.TestCase):
    def test_extracted_types_keep_legacy_imports(self):
        for module, names in (
                (unidec_parameters, ("ParameterSpec", "HTseqDict")),
                (isodec_config, ("IsoDecConfig",)),
                (unidec_data, ("DataContainer", "OligomerContainer", "Chromatogram",
                               "ChromatogramContainer", "ofile_reader"))):
            for name in names:
                with self.subTest(name=name):
                    self.assertIs(getattr(unidecstructure, name), getattr(module, name))

        config = isodec_config.IsoDecConfig()
        self.assertIsInstance(config.config, UniDecConfig)
        self.assertEqual(config.adductmass, config.config.adductmass)

    def test_initialization_and_deconvolution_reset_keep_distinct_scopes(self):
        config = UniDecConfig()
        self.assertEqual((config.minmz, config.integratelb, config.variablepw), (None, None, 0))
        self.assertIs(type(config.mzbins), int)
        self.assertEqual((config.massdatnorm, config.massdatnormtop), (1, 0))
        self.assertIsNot(config.isoconfig, config.idconfig)

        for action in ("default_decon_params", "initialize"):
            with self.subTest(action=action):
                config = UniDecConfig()
                config.infname = "custom.dat"
                config.cdmsflag = 1
                config.variablepw = 1
                config.minratio = 0.5
                config.minmz = 500
                config.cmap = "viridis"
                config.masslist = [15000]
                config.runtime = 12
                config.massdatnorm = 4
                config.massdatnormtop = 100
                config.linflag = 0
                config.integratelb = -10
                config.adductmass = 22
                config.doubledec = True
                config.kernel = "kernel.dat"
                config.kerneldata = np.ones(3)
                config.endz = 10
                config.cmaps.clear()
                kerneldata = config.kerneldata
                masslist = config.masslist
                idconfig = config.idconfig
                isoconfig = config.isoconfig
                isoconfig.peakwindow = 42

                getattr(config, action)()

                self.assertEqual(config.infname, "custom.dat")
                self.assertEqual((config.cdmsflag, config.variablepw, config.minratio), (1, 1, 0.5))
                self.assertEqual(config.linflag, 2)
                self.assertIsNone(config.integratelb)
                self.assertEqual(config.adductmass, 1.007276467)
                self.assertIs(config.doubledec, False)
                self.assertEqual(config.kernel, "")
                self.assertEqual(config.kerneldata.size, 0)
                self.assertIsNot(config.kerneldata, kerneldata)
                self.assertEqual(config.endz, 50)
                self.assertFalse(hasattr(config, "numz"))
                self.assertEqual(config.massdatnorm, 4)
                self.assertIs(config.isoconfig, isoconfig)
                self.assertEqual(config.isoconfig.peakwindow, 42)
                self.assertIsNot(config.idconfig, idconfig)
                self.assertIsNot(config.idconfig, config.isoconfig)
                self.assertIs(config.idconfig.config, config)
                self.assertEqual(config.idconfig.adductmass, 22)
                if action == "initialize":
                    self.assertEqual((config.minmz, config.cmap, config.masslist, config.runtime),
                                     (None, "nipy_spectral", [], 0))
                    self.assertIsNot(config.masslist, masslist)
                    self.assertEqual(config.massdatnormtop, 0)
                    self.assertIn("viridis", config.cmaps)
                    self.assertEqual(config.cmaps, config.cmaps2)
                    self.assertIsNot(config.cmaps, config.cmaps2)
                else:
                    self.assertEqual((config.minmz, config.cmap, config.masslist, config.runtime),
                                     (500, "viridis", [15000], 12))
                    self.assertIs(config.masslist, masslist)
                    self.assertEqual(config.massdatnormtop, 100)
                    self.assertEqual(config.cmaps, [])
                    self.assertIn("viridis", config.cmaps2)

    def test_presets_keep_explicit_overrides_and_existing_charge_count(self):
        cases = (
            ("default_high_res", 50, 1000, 1, 50),
            ("default_low_res", 100, 10000, 10, 50),
            ("default_nanodisc", 30, 20000, 10, 37),
            ("default_isotopic_res", 30, 100, 0, 37),
            ("default_zero_charge", 1, 7000, 0.4, 37),
            ("cdms_defaults", 200, 7000, 10, 37),
        )
        for action, endz, masslb, mzsig, numit in cases:
            with self.subTest(action=action):
                config = UniDecConfig()
                config.masslb = 7000
                config.numit = 37
                config.integrateub = 100
                getattr(config, action)()
                self.assertEqual((config.endz, config.masslb, config.mzsig, config.numit),
                                 (endz, masslb, mzsig, numit))
                self.assertEqual(config.integrateub, 100)

    def test_scalar_registry_is_valid_and_keeps_internal_fields_private(self):
        config = UniDecConfig()
        config.validate_parameter_registry()

        specs = {spec.attribute: spec for spec in config.scalar_parameter_specs()}
        self.assertEqual(specs["startz"].default, 1)
        self.assertEqual(specs["minmz"].text_unset, -1.0)
        self.assertEqual(specs["minmz"].hdf5_unset, 0.0)
        self.assertFalse(specs["aggressiveflag"].public)
        self.assertNotIn("aggressiveflag", config.parameter_schema())

        text_index = config.serialized_parameter_index("text")
        hdf5_index = config.serialized_parameter_index("hdf5")
        self.assertEqual(text_index["psfunz"].attribute, "psfunz")
        self.assertEqual(text_index["zpsfn"].attribute, "psfunz")
        self.assertEqual(hdf5_index["psfunz"].attribute, "psfunz")
        self.assertEqual(hdf5_index["zpsfn"].attribute, "psfunz")
        self.assertEqual(hdf5_index["separation"].attribute, "separation")
        for canonical, legacy in (("aggressiveflag", "aggressive"), ("detectoreffva", "accvol"),
                                  ("tnaught", "to"), ("nativeccslb", "lbnativeccs"),
                                  ("nativeccsub", "ubnativeccs"), ("time_window", "chrom_time_window"),
                                  ("HToutputlb", "HToutlb"), ("HToutputub", "HToutub"),
                                  ("HTcycletime", "HTcylctime")):
            for index in (text_index, hdf5_index):
                with self.subTest(canonical=canonical):
                    self.assertEqual(index[canonical].text_key, canonical)
                    self.assertIs(index[legacy], index[canonical])
        self.assertIs(text_index["CDslope"], hdf5_index["CDslope"])

        with self.assertRaisesRegex(ValueError, "file_format"):
            config.serialized_parameter_index("json")

    def test_public_schema_shape_is_unchanged_by_persistence_metadata(self):
        schema = UniDecConfig().parameter_schema()["startz"]
        self.assertEqual(set(schema), {
            "attribute", "dtype", "text_key", "hdf5_key", "minimum", "maximum",
            "choices", "modes", "affects", "units", "description", "public", "optional",
        })

    def test_schema_is_serializable_and_records_aliases_and_invalidation(self):
        config = UniDecConfig()
        schema = config.parameter_schema()

        self.assertEqual(schema["psfunz"]["text_key"], "psfunz")
        self.assertEqual(schema["psfunz"]["hdf5_key"], "psfunz")
        self.assertEqual(schema["startz"]["dtype"], "int")
        self.assertEqual(schema["minmz"]["affects"], "processing")
        self.assertEqual(schema["peakthresh"]["affects"], "peaks")
        self.assertNotIn("kernel", schema)
        self.assertNotIn("smashfile", schema)

    def test_parameter_values_expose_unset_optionals_as_none(self):
        config = UniDecConfig()
        self.assertEqual(config.parameter_values(("minmz", "maxmz")), {
            "minmz": None,
            "maxmz": None,
        })

    def test_validation_rejects_unknown_types_bounds_choices_and_nonfinite(self):
        config = UniDecConfig()
        cases = (
            ({"kernel": "unsafe.txt"}, "Unsupported parameters"),
            ({"startz": 2.5}, "must be an integer"),
            ({"startz": True}, "not a boolean"),
            ({"peakthresh": 1.1}, "at most 1"),
            ({"psfunz": 4}, "must be one of"),
            ({"mzsig": np.inf}, "must be finite"),
        )
        for values, message in cases:
            with self.subTest(values=values):
                with self.assertRaisesRegex(ValueError, message):
                    config.validate_parameters(values)

    def test_cross_field_validation_uses_proposed_and_existing_values(self):
        config = UniDecConfig()
        with self.assertRaisesRegex(ValueError, "startz must be less"):
            config.validate_parameters({"startz": 20, "endz": 10})
        with self.assertRaisesRegex(ValueError, "minmz must be less"):
            config.validate_parameters({"minmz": 1000, "maxmz": 100})
        with self.assertRaisesRegex(ValueError, "masslb must be less"):
            config.validate_parameters({"masslb": config.massub})

    def test_update_is_atomic_and_keeps_charge_count_derived(self):
        config = UniDecConfig()
        original_startz = config.startz
        original_endz = config.endz
        with self.assertRaises(ValueError):
            config.update_parameters({"startz": 8, "peakthresh": 2})
        self.assertEqual(config.startz, original_startz)
        self.assertEqual(config.endz, original_endz)

        updated = config.update_parameters({
            "startz": 8,
            "endz": 24,
            "massbins": 5,
            "minmz": None,
        })
        self.assertEqual(updated["massbins"], 5.0)
        self.assertEqual(config.startz, 8)
        self.assertEqual(config.endz, 24)
        self.assertNotIn("numz", config.get_dict())
        self.assertIsNone(config.minmz)


class TestIonMobilityParameterMetadata(unittest.TestCase):
    def setUp(self):
        self.config = UniDecConfig()
        self.config.imflag = 1

    def test_schema_exposes_arrival_time_ccs_and_calibration_only_for_imms(self):
        schema = self.config.parameter_schema()
        self.assertEqual(schema["mindt"]["modes"], ("imms",))
        self.assertEqual(schema["mindt"]["affects"], "processing")
        self.assertEqual(schema["ccsbins"]["units"], "CCS")
        self.assertIn("smoothdt", schema)
        self.assertIn("subbufdt", schema)
        self.assertNotIn("smoothz", schema)
        self.assertNotIn("zout", schema)
        self.assertEqual(schema["pusher"]["affects"], "processing")
        self.assertEqual(schema["twaveflag"]["choices"], (0, 1, 2, 3, 4, 5))
        self.assertEqual(schema["tnaught"]["text_key"], "tnaught")
        self.assertEqual(schema["tnaught"]["hdf5_key"], "tnaught")
        self.assertNotIn("to", schema)
        self.assertFalse(schema["tcal4"]["optional"])

        im_names = {"mindt", "ccsbins", "pusher", "twaveflag", "temp", "pressure", "volt",
                    "gasmass", "tnaught", "driftlength", "tcal1", "tcal2", "tcal3", "tcal4", "edc"}
        self.assertTrue(im_names <= schema.keys())
        for flags in ({}, {"cdmsflag": 1}, {"agent_mode": "metaunidec"},
                      {"agent_mode": "unichrom"}, {"agent_mode": "uccd"}):
            with self.subTest(flags=flags):
                config = UniDecConfig()
                vars(config).update(flags)
                self.assertFalse(im_names & config.parameter_schema().keys())

    def test_calibration_accepts_each_native_mode_and_uses_its_active_fields(self):
        cases = (
            (0, {"temp": -20, "pressure": 2, "volt": 50, "tnaught": -0.2, "tcal3": -1.0}),
            (0, {"pressure": 0, "driftlength": 0.8}),
            (0, {"volt": 0, "driftlength": 0.8}),
            (0, {"temp": -273.15, "driftlength": 0.8}),
            (1, {"tcal1": 0.33, "tcal2": 0, "edc": 0, "driftlength": 0}),
            (2, {"tcal1": 15, "tcal2": -2}),
            (3, {"tcal1": 0.75, "tcal2": 0.5}),
            (4, {"tcal1": 0, "tcal2": 0, "tcal3": -0.01, "tcal4": 0.0, "gasmass": 0}),
            (5, {"tcal1": 0, "tcal2": 0, "tcal3": 0, "tcal4": 0.01}),
            (5, {"tcal3": -1.0, "tcal4": -1.0}),
        )
        for mode, settings in cases:
            with self.subTest(mode=mode, settings=settings):
                values = {"twaveflag": mode, **settings}
                self.assertEqual(self.config.update_parameters(values), values)
                self.assertEqual(self.config.parameter_values(values), values)
                self.config.initialize()

    def test_calibration_rejects_invalid_updates_without_changing_values(self):
        cases = (
            ({"twaveflag": 6}, "twaveflag must be one of"),
            ({"pusher": -1}, "pusher must be at least"),
            ({"temp": -274}, "temp.*twaveflag=0"),
            ({"pressure": -1}, "pressure.*twaveflag=0"),
            ({"volt": -1}, "volt.*twaveflag=0"),
            ({"pressure": 0, "driftlength": 0}, "driftlength.*twaveflag=0"),
            ({"twaveflag": 1, "tcal1": 0}, "tcal1.*twaveflag=1"),
            ({"twaveflag": 2, "gasmass": 0}, "gasmass.*twaveflag=2"),
            ({"twaveflag": 2, "volt": 0, "driftlength": 0}, "driftlength.*twaveflag=2"),
            ({"twaveflag": 3, "tcal1": -1}, "tcal1.*twaveflag=3"),
            ({"twaveflag": 3, "tcal2": 0}, "tcal2.*twaveflag=3"),
            ({"twaveflag": 4}, "tcal3 must be nonzero.*twaveflag=4"),
            ({"twaveflag": 4, "tcal3": None}, "tcal3 may not be None"),
            ({"twaveflag": 5, "tcal4": 0}, "tcal4 must be nonzero.*twaveflag=5"),
            ({"twaveflag": 5, "tcal3": None, "tcal4": 2}, "tcal3 may not be None"),
        )
        initial = self.config.parameter_values()
        for settings, error in cases:
            with self.subTest(settings=settings):
                with self.assertRaisesRegex(ValueError, error):
                    self.config.update_parameters({"startz": 2, **settings})
                self.assertEqual(self.config.parameter_values(), initial)

    def test_calibration_uses_existing_coefficients_and_rechecks_the_target_mode(self):
        self.config.update_parameters({"tcal3": 0.02})
        self.config.update_parameters({"twaveflag": 4})
        with self.assertRaisesRegex(ValueError, "tcal3 must be nonzero.*twaveflag=4"):
            self.config.update_parameters({"tcal3": 0})
        self.config.update_parameters({"tcal3": -1})
        self.assertEqual(self.config.parameter_values("tcal3")["tcal3"], -1.0)
        self.config.tcal3 = 0.0
        with self.assertRaisesRegex(ValueError, "tcal3 must be nonzero.*twaveflag=4"):
            self.config.validate_parameters({})
        self.config.update_parameters({"twaveflag": 0})
        self.assertEqual(self.config.tcal3, 0.0)

    def test_engine_calibration_warning_uses_the_same_mode_rules(self):
        self.config.update_parameters({"mindt": 1, "maxdt": 8, "twaveflag": 2, "tcal2": 0, "edc": 0})
        self.assertEqual(self.config.check_badness(), (0, ""))
        self.config.tcal1 = 0
        badness, warning = self.config.check_badness()
        self.assertEqual(badness, 0)
        self.assertIn("tcal1 must be nonzero for twaveflag=2", warning)

    def test_im_ranges_validate_atomically(self):
        original_mindt = self.config.mindt
        with self.assertRaisesRegex(ValueError, "mindt must be less"):
            self.config.update_parameters({"mindt": 8, "maxdt": 2})
        self.assertEqual(self.config.mindt, original_mindt)

        with self.assertRaisesRegex(ValueError, "ccslb must be less"):
            self.config.update_parameters({"ccslb": 500, "ccsub": 100})
        self.assertEqual(self.config.ccslb, 100)
        self.assertEqual(self.config.ccsub, 25000)

        updated = self.config.update_parameters({
            "mindt": 1,
            "maxdt": 8,
            "smoothdt": 2,
            "subbufdt": 3,
            "ccssig": -2,
            "dtsig": 0.5,
            "ccslb": 200,
            "ccsub": 2000,
            "ccsbins": 10,
        })
        self.assertEqual(updated["mindt"], 1.0)
        self.assertEqual(self.config.maxdt, 8.0)
        self.assertEqual(self.config.ccsbins, 10.0)
        self.assertEqual(self.config.smoothdt, 2.0)
        self.assertEqual(self.config.subbufdt, 3.0)
        self.assertEqual(self.config.ccssig, -2.0)


class TestCDMSParameterMetadata(unittest.TestCase):
    def setUp(self):
        self.config = UniDecConfig()
        self.config.cdmsflag = 1

    def test_schema_adds_reviewed_cdms_parameters_only_in_cdms_mode(self):
        schema = self.config.parameter_schema()
        self.assertIn("CDslope", schema)
        self.assertIn("CDzbins", schema)
        self.assertTrue({"zsig", "cdzsig", "CDcalmode"} <= schema.keys())
        self.assertFalse({"csig", "zzsig", "subtype"} & schema.keys())
        self.assertIn("smoothz", schema)
        self.assertIn("subbufz", schema)
        self.assertNotIn("smoothdt", schema)
        self.assertNotIn("subbufdt", schema)
        self.assertNotIn("CDslope", UniDecConfig().parameter_schema())

    def test_signed_cd_smoothing_and_file_only_aliases(self):
        self.config.update_parameters({"cdzsig": -0.25, "CDcalmode": 0, "zsig": 0})
        self.assertEqual((self.config.cdzsig, self.config.CDcalmode, self.config.zsig), (-0.25, 0, 0))
        for key in ("csig", "zzsig", "subtype"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.config.update_parameters({key: 1})

    def test_zero_slope_is_rejected_atomically(self):
        original = self.config.CDslope
        with self.assertRaisesRegex(ValueError, "CDslope must be nonzero"):
            self.config.update_parameters({"CDslope": 0, "CDzbins": 2})
        self.assertEqual(self.config.CDslope, original)
        self.assertEqual(self.config.CDzbins, 1)


class TestUniChromParameterMetadata(unittest.TestCase):
    def setUp(self):
        self.config = UniDecConfig()
        self.config.agent_mode = "unichrom"

    def test_schema_adds_reviewed_chromatogram_parameters(self):
        schema = self.config.parameter_schema()
        self.assertEqual(schema["chromatogram_type"]["choices"], (0, 1))
        self.assertEqual(schema["time_window"]["affects"], "windowing")
        self.assertIn("chromsig", schema)
        self.assertNotIn("time_window", UniDecConfig().parameter_schema())

    def test_time_range_is_validated_atomically(self):
        self.assertEqual((self.config.time_start, self.config.time_end), (None, None))
        for start, end in ((1, None), (None, 5), (None, None)):
            with self.subTest(start=start, end=end):
                self.config.update_parameters({"time_start": start, "time_end": end})
                self.assertEqual((self.config.time_start, self.config.time_end), (start, end))

        self.config.update_parameters({"time_start": 1, "time_end": None})
        with self.assertRaisesRegex(ValueError, "less than"):
            self.config.update_parameters({"time_start": 5, "time_end": 2})
        with self.assertRaisesRegex(ValueError, "less than"):
            self.config.update_parameters({"time_end": 0.5})
        self.assertEqual((self.config.time_start, self.config.time_end), (1, None))
        updated = self.config.update_parameters({
            "chromatogram_type": 1,
            "time_window": 0.5,
            "time_start": 1,
            "time_end": 5,
            "chromsig": 0,
        })
        self.assertEqual(updated["time_window"], 0.5)
        self.assertEqual(self.config.chromatogram_type, 1)
        self.assertEqual(self.config.time_end, 5.0)


if __name__ == "__main__":
    unittest.main()
