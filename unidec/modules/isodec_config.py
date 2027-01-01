"""IsoDec settings and legacy text configuration."""

import os

from unidec.modules.unidec_parameters import ParameterSpec, parse_parameter_value


class IsoDecConfig:
    parameters = tuple(
        ParameterSpec(attribute, dtype, "iso_" + key, public=False, default=default)
        for attribute, key, dtype, default in (
            ("meanpeakspacing_thresh", "meanpeakspacing_thresh", float, 0.01),
            ("background_subtraction", "background_subtraction", float, 0.0),
            ("adductmass", "adduct_mass", float, None),
            ("mass_diff_c", "mass_diff_c", float, 1.0033),
            ("peakwindow", "peak_window", float, 80.0),
            ("phaseres", "phaseres", int, 8),
            ("matchtol", "matchtol", float, 5.0),
            ("minpeaks", "minpeaks", int, 3),
            ("peakthresh", "peak_thresh", float, 0.0001),
            ("css_thresh", "css_thresh", float, 0.7),
            ("maxshift", "maxshift", int, 3),
            ("mzwindowlb", "mzwindowlb", float, -1.05),
            ("mzwindowub", "mzwindowub", float, 4.05),
            ("plusoneintwindowlb", "plusoneintwindowlb", float, 0.1),
            ("plusoneintwindowub", "plusoneintwindowub", float, 0.6),
            ("knockdown_rounds", "knockdown_rounds", int, 5),
            ("min_score_diff", "min_score_diff", float, 0.1),
            ("minareacovered", "minareacovered", float, 0.20),
            ("minusoneaszero", "minusoneaszero", int, 1),
            ("isotopethreshold", "isotopethreshold", float, 0.01),
            ("datathreshold", "datathreshold", float, 0.05),
            ("zscore_threshold", "zscore_threshold", float, 0.95),
            ("avgpeakmasses", "avgpeakmasses", int, 0),
            ("report_multiple_monoisos", "report_multiple_monoisos", int, 1),
            ("write_scans_without_precs", "write_scans_without_precs", int, 1),
            ("write_msalign", "write_msalign", int, 0),
            ("write_tsv", "write_tsv", int, 1),
            ("analyte_type", "analyte_type", str, "Peptide"),
        )
    )
    legacy_flags = {"minusoneaszero", "report_multiple_monoisos",
                    "write_scans_without_precs", "write_msalign", "write_tsv"}

    def __init__(self, config=None):
        """
        Configuration class for IsoDec Engine. Holds the key parameters for the data processing and deconvolution.
        """
        super().__init__()
        if config is None:
            from unidec.modules.unidecstructure import UniDecConfig

            config = UniDecConfig()
        self.config = config

        self.filepath = ""
        self.batch_size = 32
        self.test_batch_size = 2048
        self.current_KD_round = 0
        self.activescan = -1
        self.activescanrt = -1
        self.activescanorder = -1
        for spec in self.parameters:
            value = self.config.adductmass if spec.attribute == "adductmass" else spec.default
            setattr(self, spec.attribute, value)

    @property
    def verbose(self):
        return self.config.verbose

    @classmethod
    def parse_value(cls, spec, value, legacy_text):
        if legacy_text and spec.attribute in cls.legacy_flags:
            token = str(value).lower()
            if token in ("true", "yes", "false", "no"):
                value = int(token in ("true", "yes"))
        return parse_parameter_value(spec, value, "text" if legacy_text else "hdf5")

    def set_scan_info(self, s, reader=None):
        """
        Sets the active scan info
        :param s: The current scan
        :param reader: The reader object
        :return: None
        """
        self.activescan = s
        if reader is not None:
            self.activescanrt = reader.get_scan_time(s)
            self.activescanorder = reader.get_ms_order(s)
            polarity = reader.polarity
            if polarity == "Negative":
                self.adductmass = -1.007276467
            else:
                self.adductmass = 1.007276467

    def __str__(self):
        outstring = "IsoDec Configuration:\n"
        outstring += f"Filepath: {self.filepath}\n"
        outstring += f"Batch Size: {self.batch_size}\n"
        outstring += f"Test Batch Size: {self.test_batch_size}\n"
        outstring += f"Current KD Round: {self.current_KD_round}\n"
        outstring += f"Active Scan: {self.activescan}\n"
        outstring += f"Active Scan RT: {self.activescanrt}\n"
        outstring += f"Active Scan Order: {self.activescanorder}\n"
        outstring += f"Mean Peak Spacing Threshold: {self.meanpeakspacing_thresh}\n"
        outstring += f"Background Subtraction: {self.background_subtraction}\n"
        outstring += f"Adduct Mass: {self.adductmass}\n"
        outstring += f"Mass Diff C: {self.mass_diff_c}\n"
        outstring += f"Verbose: {self.verbose}\n"
        outstring += f"Peak Window: {self.peakwindow}\n"
        outstring += f"Phase Resolution: {self.phaseres}\n"
        outstring += f"Match Tolerance: {self.matchtol} ppm\n"
        outstring += f"Minimum Peaks: {self.minpeaks}\n"
        outstring += f"Peak Threshold: {self.peakthresh}\n"
        outstring += f"CSS Threshold: {self.css_thresh}\n"
        outstring += f"Max Shift: {self.maxshift}\n"
        outstring += f"m/z Window: {self.mzwindowlb} {self.mzwindowub}\n"
        outstring += f"Plus One Intensity Window: {self.plusoneintwindowlb} {self.plusoneintwindowub}\n"
        outstring += f"Knockdown Rounds: {self.knockdown_rounds}\n"
        outstring += f"Minimum Score Difference: {self.min_score_diff}\n"
        outstring += f"Minimum Area Covered: {self.minareacovered}\n"
        outstring += f"Minus One as Zero: {self.minusoneaszero}\n"
        outstring += f"Isotope Threshold: {self.isotopethreshold}\n"
        outstring += f"Data Threshold: {self.datathreshold}\n"
        outstring += f"Z-Score Threshold: {self.zscore_threshold}\n"
        outstring += f"Report Multiple Monoisotopes: {self.report_multiple_monoisos}\n"
        outstring += f"Write Scans Without Precursors: {self.write_scans_without_precs}\n"
        outstring += f"Write MSAlign: {self.write_msalign}\n"
        outstring += f"Write TSV: {self.write_tsv}\n"
        return outstring

    def config_export(self, file=None):
        """Write the IsoDec settings to a path or text stream."""
        output = "".join(f"{spec.text_key} {getattr(self, spec.attribute)}\n"
                         for spec in self.parameters)
        if isinstance(file, (str, os.PathLike)):
            with open(file, "w", encoding="utf-8") as stream:
                stream.write(output)
        elif file is not None:
            file.write(output)
        return output

    def config_import(self, file):
        """Read IsoDec settings from a path or text stream."""
        if isinstance(file, (str, os.PathLike)):
            with open(file, encoding="utf-8") as stream:
                return self.config_import(stream)
        values = dict(parts for line in file if not line.lstrip().startswith("#")
                      if len(parts := line.strip().split(maxsplit=1)) == 2)
        for spec in self.parameters:
            key = spec.text_key
            if key in values:
                try:
                    value = self.parse_value(spec, values[key], legacy_text=True)
                except (ValueError, TypeError, OverflowError) as error:
                    print(f"Skipping {key}={values[key]!r}: {error}")
                else:
                    setattr(self, spec.attribute, value)
