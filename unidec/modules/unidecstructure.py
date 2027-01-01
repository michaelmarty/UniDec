"""UniDec settings, file names, and configuration file reading and writing."""

import os
import ntpath
import platform
import shutil
from copy import copy

import h5py
import matplotlib as mpl
import numpy as np
import unidec.tools as ud
from unidec._version import __version__
from unidec.modules import unidec_parameters
from unidec.modules.hdf5_tools import replace_dataset, get_dataset

# Keep the established import paths for settings, containers, and constants.
from unidec.modules.isodec_config import IsoDecConfig
from unidec.modules.unidec_data import (
    Chromatogram,
    ChromatogramContainer,
    DataContainer,
    OligomerContainer,
    ofile_reader,
)
from unidec.modules.unidec_parameters import (
    CCS_BOUND_SPECS,
    CDMS_PARAMETER_SPECS,
    CHROMATOGRAM_TYPE_SPEC,
    CONVENTIONAL_PARAMETER_SPECS,
    HT_PARAMETER_SPECS,
    HTseqDict,
    IM_CALIBRATION_MODES,
    IM_CALIBRATION_SPECS,
    ION_MOBILITY_PARAMETER_SPECS,
    META_PLOT_CROSSOVER,
    META_PLOT_TOTAL,
    NO_DEFAULT,
    NO_UNSET_VALUE,
    ParameterSpec,
    UNICHROM_PARAMETER_SPECS,
    WORKFLOW_PARAMETER_SPECS,
)

__author__ = 'Michael.Marty'

version = __version__


CD_AXIS_KEYS = {"smoothz": "smoothdt", "subbufz": "subbufdt"}
CD_SCALAR_KEYS = {"zsig": "csig", "cdzsig": "zzsig", "CDcalmode": "subtype"}
_OPTIONAL_BOUNDS = (
    ("minmz", "maxmz"), ("mindt", "maxdt"), ("time_start", "time_end"),
    ("integratelb", "integrateub"),
)
_RANGE_PAIRS = (*_OPTIONAL_BOUNDS, ("startz", "endz"), ("masslb", "massub"),
                ("ccslb", "ccsub"), ("nativezlb", "nativezub"), ("nativeccslb", "nativeccsub"))
_TEXT_BATCH_ATTRIBUTES = {"imflag", "cdmsflag", "minmz", "maxmz", "mindt", "maxdt"}
_LIST_DATASETS = ("masslist", "manuallist", "oligomerlist", "smashlist", "doubledec_kernel")
_PROVENANCE_SPECS = (
    ParameterSpec("version", str, "version", "version", public=False),
    ParameterSpec("infname", str, "input", public=False),
    ParameterSpec("outfname", str, "output", public=False),
    ParameterSpec("original_file", str, "original_file", "original_file", public=False),
)


def read_attr(thing, string, config_group):
    try:
        if string in config_group.attrs:
            val = config_group.attrs.get(string)
            if isinstance(val, np.ndarray):
                return val[0]
            else:
                return val
        else:
            return thing
    except Exception:
        return thing


class UniDecConfig(object):
    """Mutable engine settings, file paths, and mode-aware parameter validation."""
    """
    Class containing all options and configurations for UniDec GUI and Program. Contains methods to export and import
    config to text file for running UniDec core binaries and for storing parameters for GUI.
    """

    @staticmethod
    def scalar_parameter_specs():
        """Return the reviewed scalar persistence registry."""
        return unidec_parameters.SCALAR_PARAMETER_SPECS

    @classmethod
    def validate_parameter_registry(cls):
        """Raise ``ValueError`` when the scalar registry is ambiguous."""
        unidec_parameters.validate_parameter_registry(cls.scalar_parameter_specs())

    @classmethod
    def serialized_parameter_index(cls, file_format):
        """Return canonical and legacy key lookups for one persistence format."""
        return unidec_parameters.serialized_parameter_index(cls.scalar_parameter_specs(), file_format)

    @staticmethod
    def _value(owner, spec):
        value = getattr(owner, spec.attribute)
        if isinstance(value, str) and value == "" or value is None:
            if spec.optional:
                return None
            if spec.dtype is not str:
                # A cleared GUI number box stores "". Save the default, as older writers
                # omitted the blank value and readers fell back to it.
                if isinstance(owner, IsoDecConfig) and spec.attribute == "adductmass":
                    parent_spec = next(item for item in UniDecConfig.scalar_parameter_specs()
                                       if item.attribute == "adductmass")
                    return UniDecConfig._value(owner.config, parent_spec)
                value = spec.default
        return spec.dtype(value)

    def _parameter_entries(self):
        for spec in (*self.scalar_parameter_specs(), *_PROVENANCE_SPECS):
            yield self, spec
        for spec in IsoDecConfig.parameters:
            yield self.idconfig, spec

    def get_dict(self):
        """Return a fresh snapshot of every declared parameter by canonical key.

        Unset optional values are ``None``. Changing the result leaves the config untouched.
        """
        return {spec.text_key: self._value(owner, spec) for owner, spec in self._parameter_entries()}

    def report_dict(self):
        """Return the snapshot for display, showing unset values as ``unset``."""
        return {key: "unset" if value is None else value for key, value in self.get_dict().items()}

    def __iter__(self):
        return iter(self.get_dict())

    def __getitem__(self, key):
        """Return ``(value, declared_type)`` for a canonical parameter key."""
        for owner, spec in self._parameter_entries():
            if spec.text_key == key:
                return self._value(owner, spec), spec.dtype
        raise KeyError(f"Key '{key}' not found in configuration.")

    def __str__(self):
        return "".join(f"{key}: {value}\n" for key, value in self.report_dict().items())

    def resolved_integration_bounds(self):
        """Return effective offsets, or ``None`` when peak height should be used."""
        if self.integratelb == 0 and self.integrateub == 0:
            return None
        lb = -float(self.peakwindow) if self.integratelb in (None, "") else float(self.integratelb)
        ub = float(self.peakwindow) if self.integrateub in (None, "") else float(self.integrateub)
        if not np.isfinite(lb) or not np.isfinite(ub):
            raise ValueError("Integration bounds must be finite")
        if lb >= ub:
            raise ValueError("Integration lower bound must be less than upper bound")
        return lb, ub

    def _parameter_specs(self):
        agent_mode = getattr(self, "agent_mode", None)
        if agent_mode == "unichrom":
            mode = "unichrom"
        elif agent_mode != "cdms" and self._is_uccd_config():
            mode = "uccd"
        elif self.cdmsflag in (1, 2) and self.imflag != 1:
            mode = "cdms"
        elif self.imflag == 1:
            mode = "imms"
        elif self._uses_meta_outputs():
            mode = "metaunidec"
        else:
            mode = "ms"
        return {
            spec.attribute: spec
            for spec in self.scalar_parameter_specs()
            if spec.public and mode in spec.modes
        }

    def parameter_schema(self):
        """Return serializable metadata by public parameter name for the active mode."""
        return {name: spec.schema() for name, spec in self._parameter_specs().items()}

    def parameter_values(self, names=None):
        """Return public parameter values, representing unset optionals as ``None``."""
        specs = self._parameter_specs()
        if names is None:
            names = tuple(specs)
        elif isinstance(names, str):
            names = (names,)
        unknown = set(names) - set(specs)
        if unknown:
            raise ValueError("Unsupported parameters: " + ", ".join(sorted(unknown)))
        values = {}
        for name in names:
            value = getattr(self, name)
            if specs[name].optional and value in ("", -1, None):
                value = None
            elif name == "htbit":
                # The engine and filename parser can set integer sequence identifiers.
                value = str(value)
            values[name] = value
        return values

    def validate_parameters(self, values):
        """Validate an update and return normalized values without changing this config."""
        if not hasattr(values, "items"):
            raise ValueError("Parameter updates must be a mapping")
        specs = self._parameter_specs()
        normalized = unidec_parameters.normalize_parameter_updates(values, specs)
        proposed = self.parameter_values()
        proposed.update(normalized)
        unidec_parameters.validate_proposed_parameters(
            proposed, specs, getattr(self, "agent_mode", None)
        )
        return normalized

    def update_parameters(self, values):
        """Apply a mapping of public settings and return the normalized values.

        Raises ``ValueError`` without changing the configuration if validation
        fails. This updates the in-memory configuration only.
        """
        normalized = self.validate_parameters(values)
        for name, value in normalized.items():
            setattr(self, name, value)
        return normalized

    def __init__(self):
        self.version = version
        self.dtype = ud.dtype
        self.system = platform.system()
        self._set_initial_paths()

        self._apply_scalar_defaults()
        self.filetype = 0
        self.autotune = False

        self.twavedict = {mode: label for mode, label in IM_CALIBRATION_MODES.items() if mode != 0}
        self.backgroundchoices = ["Subtract Minimum", "Subtract Line", "Subtract Curved", "Subtract Constant"]
        self.isotopechoices = ["Isotopes: Off", "Isotopes: Mono", "Isotopes: Average"]
        self.figsize = (6, 5)
        self.mass_proton = 1.007276467
        self.mass_diff_carbon = 1.0033
        self.polarity = "Positive"
        self.ccsconstant = 0
        self.massdatnorm = 1

        self.htmode = False
        self.htseq = ""
        self.demultiplexchoices = ["HT", "mHT", "FT", "aFT", "MRS"]
        self.showlegends = True

        self._reset_runtime_state(massdatnormtop=1)
        self._reset_deconvolution_state()
        self.cmaps = None
        self.cmaps2 = None
        self.isoconfig = IsoDecConfig(self)
        self.initialize()

    def _set_initial_paths(self):
        self.infname = "input.dat"
        self.outfname = ""
        self.mfile = "mass.dat"
        self.manualfile = "man.dat"
        self.fwhmfile = "fwhm.dat"
        self.smashfile = "smash.dat"
        self.confname = "conf.dat"
        self.hdf_file = "default.hdf5"
        self.ofile = "ofile.dat"
        self.matchfile = "match.csv"
        self.peaksfile = "peaks.dat"
        self.reportfile = "report.html"
        self.dirname = ''
        self.udir = ''
        self.filename = ''
        self.original_file = ''
        self.extension = ''
        self.deconfile = ''
        self.errorfile = ''
        self.fitdatfile = ''
        self.uccdfile = ''
        self.uccddeconfile = ''
        self.uccdfitfile = ''
        self.massgridfile = ''
        self.massdatfile = ''
        self.cdrawextracts = ''
        self.cdchrom = ''
        self.mzgridfile = ''
        self.cdcreaderpath = ''
        self.UniDecPath = ''
        self.UniDecDir = ''
        self.UniDecName = ''
        self.defaultUnidecDir = ''
        self.mplstyledir = ''
        self.mplstylefile = 'UniDec.mplstyle'
        self.opencommand = ''
        self.defaultUnidecName = ''
        self.iconfile = ''
        self.toplogofile = ''
        self.exampledatadirUC = ''
        self.exampledatadirCD = ''
        self.exampledatadir = ''
        self.presetdirCD = ''
        self.presetdir = ''
        self.recentfileCD = ''
        self.recentfile = ''
        self.masstablefile = ''
        self.defaultconfig = ''

    def _apply_scalar_defaults(self, scope=None):
        for spec in self.scalar_parameter_specs():
            if scope is None or spec.default_scope == scope:
                setattr(self, spec.attribute, spec.default)
        if scope in (None, "deconvolution") and getattr(self, "agent_mode", None) == "unichrom":
            self.datanorm = 0
            self.exnorm = 0

    def initialize(self):
        """Reset processing, deconvolution, and plot state while keeping file paths."""
        # Supply a fresh IsoDec config even when a subclass overrides the deconvolution reset.
        self.idconfig = IsoDecConfig(config=self)
        self._apply_scalar_defaults("initialize")
        self._reset_runtime_state()
        self.default_decon_params()
        self.default_colormaps()

    def _reset_runtime_state(self, *, massdatnormtop=0):
        self.intscale = "Linear"
        self.error = 0
        self.runtime = 0
        self.avgscore = 0
        self.batchflag = 0
        self.procflag = 0
        self.massdatnormtop = massdatnormtop
        self.kendrickmass = None

        self.masslist = []
        self.matchlist = []
        self.oligomerlist = []
        self.manuallist = []
        self.smashlist = []
        self.zoffs = []
        self.smashrange = []
        self.massoffset = 0
        self.extractshape = 0
        self.gridparams = None
        self.griddecon = None
        self.defectparams = None
        self.defectcomparefiles = [None, None]
        self.matchtolerance = 1000

    def default_decon_params(self):
        """Reset deconvolution settings and rebuild the active IsoDec config."""
        # IsoDec takes the current adduct mass before UniDec restores its default.
        self.idconfig = IsoDecConfig(config=self)
        self._apply_scalar_defaults("deconvolution")
        self._reset_deconvolution_state()

    def _reset_deconvolution_state(self):
        self.automzsig = 0
        self.autopsfun = 0
        self.numtot = META_PLOT_TOTAL.default
        self.crossover = META_PLOT_CROSSOVER.default
        self.compressflag = 1
        self.kernel = ""
        self.kerneldata = np.array([])

    def default_colormaps(self):
        """Populate independent lists of colormap names for plots."""
        self.cmaps = sorted(mpl.colormaps)
        self.cmaps2 = self.cmaps.copy()

    def _uses_meta_outputs(self):
        return getattr(self, "agent_mode", None) in ("metaunidec", "unichrom")

    def _is_cd_config(self):
        return self.imflag != 1 and (
            self.cdmsflag in (1, 2) or getattr(self, "agent_mode", None) in ("cdms", "uccd"))

    def _is_uccd_config(self):
        return self._is_cd_config() and (
            self.cdmsflag == 2 or getattr(self, "agent_mode", None) == "uccd")

    def config_export(self, name):
        """Write the text configuration and its sidecar files."""
        config_dir = os.path.dirname(os.path.abspath(name))
        values = self.get_dict()
        values["version"] = version
        lines = []
        for key, value in values.items():
            if value is None:
                continue
            if key in ("input", "output"):
                value = self._path_for_config(value, config_dir)
                if key == "output" and value == ".":
                    value = "./"
            if isinstance(value, bool):
                value = int(value)
            if value != "":
                lines.append(f"{key} {value}\n")

        self._export_text_sidecars()
        with open(name, "w", encoding="utf-8") as stream:
            stream.writelines(lines)
            self._write_text_sidecar_paths(stream, config_dir)

    def _write_text_sidecar_paths(self, stream, config_dir):
        if self.mfileflag:
            if not ud.isempty(self.masslist):
                stream.write(f"mfile {self._path_for_config(self.mfile, config_dir)}\n")
            else:
                print("Need to specify mass list. Running without mass list.")
        if self.manualfileflag:
            if not ud.isempty(self.manuallist):
                stream.write(f"manualfile {self._path_for_config(self.manualfile, config_dir)}\n")
            else:
                print("Need to specify manual assignments. Running without assignments.")

        if self.variablepw:
            stream.write(f"fwhmfile {self._path_for_config(self.fwhmfile, config_dir)}\n")

        if self.kernel != "":
            stream.write(f"kernel {self._path_for_config(self.kernel, config_dir)}\n")

    def _export_text_sidecars(self):
        for path, rows, columns in (
            (self.mfile, self.masslist, None),
            (self.manualfile, self.manuallist, 5 if self.imflag else 3),
            (self.smashfile, self.smashlist, 4 if self.imflag or self.cdmsflag else 2),
            (self.ofile, self.oligomerlist, None),
        ):
            if ud.isempty(rows):
                if path in (self.smashfile, self.ofile) and os.path.isfile(path):
                    os.unlink(path)
                continue
            if columns is not None:
                rows = np.atleast_2d(rows)
                if rows.shape[1] != columns:
                    raise ValueError(f"{path} requires {columns} columns")
            if path == self.ofile:
                np.savetxt(path, np.atleast_2d(rows), fmt="%s")
            else:
                ud.dataexport(rows, path)

    def config_import(self, name, *, project=False):
        """Stage and apply text settings. Project opens start from workflow defaults."""
        if self.batchflag == 1:
            return
        values = {}
        with open(name, encoding="utf-8-sig") as stream:
            for line in stream:
                parts = line.strip().split(maxsplit=1)
                if not parts or parts[0].startswith("#"):
                    continue
                key = parts[0]
                values[key] = parts[1] if len(parts) == 2 else ""
        candidate = self._import_candidate(project)
        candidate._load_scalar_values(values, "text", project)
        candidate._load_text_sidecars(self, name, values, project)
        self._apply_import(candidate)

    def _import_candidate(self, project):
        candidate = copy(self)
        if project:
            candidate._apply_scalar_defaults()
            candidate.idconfig = IsoDecConfig(candidate)
            candidate._reset_deconvolution_state()
            candidate.masslist = candidate.manuallist = candidate.smashlist = candidate.oligomerlist = []
            if candidate._uses_meta_outputs():
                candidate.meta_fast = 1
            elif getattr(candidate, "agent_mode", None) == "cdms":
                candidate.cdmsflag = 1
            elif getattr(candidate, "agent_mode", None) == "uccd":
                candidate.cdmsflag = 2
            elif self.imflag:
                candidate.imflag = 1
        else:
            candidate.idconfig = copy(self.idconfig)
            candidate.idconfig.config = candidate
        return candidate

    def _apply_import(self, candidate):
        candidate.idconfig.config = self
        self.__dict__.update(candidate.__dict__)

    @staticmethod
    def _skip(key, value, error):
        print(f"Skipping {key}={value!r}: {error}")

    def _load_scalar_values(self, values, file_format, project, *, collection=False):
        specs = {spec.attribute: spec for spec in self.scalar_parameter_specs()}
        updates = {}
        supplied = set()
        for name, spec in specs.items():
            if file_format == "text" and self.batchflag and name not in _TEXT_BATCH_ATTRIBUTES:
                continue
            key, *aliases = (spec.persistence_key(file_format), *getattr(spec, f"{file_format}_aliases"))
            source = next((item for item in (key, *aliases) if item in values), None)
            if source is None:
                continue
            supplied.add(name)
            try:
                updates[name] = unidec_parameters.parse_parameter_value(spec, values[source], file_format)
            except (ValueError, TypeError, OverflowError) as error:
                self._skip(source, values[source], error)

        im = updates.get("imflag", self.imflag) == 1
        cd = not im and (updates.get("cdmsflag", self.cdmsflag) in (1, 2)
                         or getattr(self, "agent_mode", None) in ("cdms", "uccd"))
        meta = self._uses_meta_outputs() or collection
        if not self.batchflag:
            fallbacks = {**CD_AXIS_KEYS, **CD_SCALAR_KEYS} if cd else {"ccssig": "csig"} if im else {}
            for name, alias in fallbacks.items():
                if name not in supplied and alias in values:
                    try:
                        updates[name] = unidec_parameters.parse_parameter_value(specs[name], values[alias], file_format)
                    except (ValueError, TypeError, OverflowError) as error:
                        self._skip(alias, values[alias], error)
            if file_format == "text" and "endz" not in supplied and "numz" in values:
                try:
                    count = int(values["numz"].split()[0]) if values["numz"].strip() else 0
                    endz = updates.get("startz", self.startz) + count - 1
                    if count < 1:
                        raise ValueError("expected a positive charge count")
                    updates["endz"] = unidec_parameters.validate_parameter_value(specs["endz"], endz)
                except (ValueError, TypeError, OverflowError) as error:
                    self._skip("numz", values["numz"], error)
            if "dtsig" in supplied and "chromsig" not in supplied:
                updates["chromsig"] = 0.0
            if meta:
                if "rawflag" in updates and updates["rawflag"] in (0, 1, 2, 3):
                    raw = updates["rawflag"]
                    updates["rawflag"] = raw % 2
                    if "meta_fast" not in supplied:
                        updates["meta_fast"] = raw // 2
                updates["linflag"] = 2
            if file_format == "text" and updates.get("subbuff", 0) < 0:
                updates["subbuff"] = -updates["subbuff"]
                if "subtype" not in supplied:
                    updates["subtype"] = 2
            # A saved config omits open bounds. A settings fragment can leave them untouched.
            if project or "version" in values:
                for pair in _OPTIONAL_BOUNDS:
                    for name in pair:
                        if name not in supplied:
                            updates[name] = None
            if updates.get("integratelb") == updates.get("integrateub") == -1:
                updates["integratelb"] = updates["integrateub"] = None

        self._validate_import_updates(updates, specs, im, cd)
        for name, value in updates.items():
            setattr(self, name, value)

        if "original_file" in values and not self.original_file:
            try:
                self.original_file = unidec_parameters.parse_parameter_value(
                    _PROVENANCE_SPECS[-1], values["original_file"], file_format)
            except (ValueError, TypeError, OverflowError) as error:
                self._skip("original_file", values["original_file"], error)
        if not self.batchflag:
            for spec in IsoDecConfig.parameters:
                key = spec.text_key
                if key in values:
                    try:
                        value = IsoDecConfig.parse_value(spec, values[key], legacy_text=file_format == "text")
                    except (ValueError, TypeError, OverflowError) as error:
                        self._skip(key, values[key], error)
                    else:
                        setattr(self.idconfig, spec.attribute, value)

    def _validate_import_updates(self, updates, specs, im, cd):
        for lower, upper in _RANGE_PAIRS:
            lo, hi = (updates.get(key, getattr(self, key)) for key in (lower, upper))
            if lo in (None, "") or hi in (None, ""):
                continue
            if lower == "masslb":
                lo, hi = abs(lo), abs(hi)
            allow_equal = lower == "startz" or (lower == "integratelb" and lo == hi == 0)
            if lo > hi or (lo == hi and not allow_equal):
                for key in (lower, upper):
                    if key in updates:
                        self._skip(key, updates.pop(key), f"conflicting bounds {lower} and {upper}")
        if cd and updates.get("CDslope") == 0:
            self._skip("CDslope", updates.pop("CDslope"), "must be nonzero")
        if im:
            calibration = {spec.attribute: spec for spec in IM_CALIBRATION_SPECS}
            proposed = {key: updates.get(key, getattr(self, key)) for key in calibration}
            try:
                unidec_parameters.validate_im_calibration(proposed, specs)
            except ValueError as error:
                for key in calibration.keys() & updates.keys():
                    self._skip(key, updates.pop(key), error)

    def _load_text_sidecars(self, previous, name, values, project):
        if self.batchflag:
            return
        directory = os.path.dirname(os.path.abspath(name))
        if not self.outfname and "output" in values:
            self.outfname = self._resolve_config_path(values["output"], directory)
            self.default_file_names(s="" if self.outfname.endswith(os.sep) else "_")
        if previous.infname == "input.dat" and "input" in values:
            self.infname = self._resolve_config_path(values["input"], directory)
        for attr, path_key, flag, columns in (
            ("masslist", "mfile", "mfileflag", None),
            ("manuallist", "manualfile", "manualfileflag", 5 if self.imflag else 3),
            ("smashlist", "smashfile", "smashflag", 4 if self.imflag or self.cdmsflag else 2),
            ("oligomerlist", "ofile", None, None),
            ("kerneldata", "kernel", "doubledec", 2),
        ):
            explicit = values.get(path_key)
            path = self._resolve_config_path(explicit, directory) if explicit else getattr(self, path_key)
            # Older writers saved neither the list flag nor its path and kept the list
            # in the managed sidecar. Load it as before without changing the flag.
            legacy_list = (path_key in ("mfile", "manualfile") and not explicit and flag not in values
                           and (project or "version" in values))
            managed = path_key in ("smashfile", "ofile") or legacy_list
            if path_key in ("mfile", "manualfile") and explicit and flag not in values:
                setattr(self, flag, 1)
            if not explicit and not managed and flag not in values and not project:
                continue
            enabled = flag is not None and getattr(self, flag)
            if path_key == "kernel" and explicit and not enabled:
                self.kernel = path
                self.kerneldata = np.array([])
                continue
            if not explicit and managed and not (project or ("version" in values and os.path.isfile(path))):
                if path_key == "ofile" and "version" not in values:
                    continue
                if flag not in values and "version" not in values:
                    continue
            if (not explicit and not legacy_list and path_key in ("mfile", "manualfile")
                    and (project or "version" in values)):
                setattr(self, attr, np.array([]))
                continue
            if not explicit and not enabled and not os.path.isfile(path):
                if project or "version" in values:
                    setattr(self, attr, np.array([]))
                continue
            if not enabled and not managed:
                continue
            try:
                if not path:
                    raise OSError("no file named")
                rows = ofile_reader(path) if path_key == "ofile" else np.loadtxt(path, ndmin=2)
                setattr(self, attr, self._checked_sidecar(rows, columns, attr))
                if explicit:
                    setattr(self, path_key, path)
            except (OSError, TypeError, ValueError) as error:
                self._skip(path_key, path, error)
                if flag is not None:
                    setattr(self, flag, getattr(previous, flag) if not project else 0)

        if self.variablepw and ("fwhmfile" in values or "variablepw" in values):
            path = self._resolve_config_path(values.get("fwhmfile", self.fwhmfile), directory)
            try:
                widths = np.loadtxt(path, ndmin=2)
                self._checked_sidecar(widths, 1, "fwhm")
            except (OSError, TypeError, ValueError) as error:
                self._skip("fwhmfile", path, error)
                self.variablepw = previous.variablepw if not project else 0
            else:
                self.fwhmfile = path

    @staticmethod
    def _checked_sidecar(rows, columns, name):
        rows = np.asarray(rows)
        if not rows.size:
            raise ValueError("expected at least one row")
        if name == "oligomerlist":
            rows = np.atleast_2d(rows)
            if rows.shape[1] not in (4, 5):
                raise ValueError("expected four or five columns")
            return rows.astype(str)
        if columns is None:
            if rows.ndim > 2 or (rows.ndim == 2 and rows.shape[1] != 1):
                raise ValueError("expected a single column")
            rows = rows.reshape(-1)
        else:
            rows = np.atleast_2d(rows)
            if rows.ndim != 2 or rows.shape[1] != columns:
                raise ValueError(f"expected {columns} columns")
        if not np.isfinite(rows).all():
            raise ValueError("expected finite values")
        return rows

    def import_smashfile(self, filename=None):
        if filename is not None:
            self.smashfile = filename
        if os.path.isfile(self.smashfile):
            self.smashlist = np.loadtxt(self.smashfile)
            columns = 2 if self.imflag == 0 and self.cdmsflag == 0 else 4
            if self.smashlist.shape == (columns,):
                self.smashlist = np.array([self.smashlist])
        else:
            self.smashlist = np.array([])

    def write_hdf5(self, file_name=None):
        if file_name is None:
            file_name = self.hdf_file
        with h5py.File(file_name, "a") as hdf:
            group = hdf.require_group("config")
            values = self.get_dict()
            values["version"] = version
            self._write_hdf5_attributes(group.attrs, values)
            self._write_hdf5_datasets(group)

    def _write_hdf5_attributes(self, attrs, values):
        for _, spec in self._parameter_entries():
            if spec.attribute in ("infname", "outfname"):
                continue
            key = spec.persistence_key("hdf5")
            if values.get(key) is not None:
                attrs[key] = values[key]
            else:
                attrs.pop(key, None)
            for alias in spec.hdf5_aliases:
                attrs.pop(alias, None)
        for key in ("csig", "metamode", "numz"):
            attrs.pop(key, None)

    def _write_hdf5_datasets(self, config_group):
        kerneldata = np.asarray(self.kerneldata)
        if ud.isempty(kerneldata) and self.kernel and os.path.isfile(self.kernel):
            kerneldata = np.loadtxt(self.kernel, ndmin=2)
        for key, rows in zip(_LIST_DATASETS, (
                self.masslist, self.manuallist, self.oligomerlist, self.smashlist, kerneldata)):
            if ud.isempty(rows):
                if key in config_group:
                    del config_group[key]
                continue
            rows = np.asarray(rows) if key == "masslist" else np.atleast_2d(rows)
            if key == "oligomerlist":
                rows = rows.astype(np.bytes_)
            replace_dataset(config_group, key, data=rows)

    def read_hdf5(self, file_name=None, *, project=False):
        """Stage and apply HDF5 settings or open a project from workflow defaults."""
        file_name = self.hdf_file if file_name is None else file_name
        with h5py.File(file_name, "r") as hdf:
            config_group = hdf.get("config")
            collection = isinstance(hdf.get("ms_dataset"), h5py.Group)
            if config_group is None and not collection and "ms_data" not in hdf:
                raise ValueError(f"No configuration or spectra in {file_name}")
            if config_group is not None and not isinstance(config_group, h5py.Group):
                raise ValueError(f"Invalid /config group in {file_name}")
            candidate = self._import_candidate(project)
            if project:
                candidate.filetype = 1
                candidate.hdf_file = os.path.abspath(file_name)
                candidate.dirname, candidate.filename = os.path.split(candidate.hdf_file)
                candidate.udir = os.path.splitext(candidate.hdf_file)[0] + "_unidecfiles"
                candidate.outfname = os.path.join(candidate.udir, "")
                candidate.default_file_names(s="")
                if collection and not getattr(candidate, "agent_mode", None):
                    candidate.agent_mode = "metaunidec"
                    candidate.meta_fast = 1
            values = dict(config_group.attrs) if config_group is not None else {}
            candidate._load_scalar_values(values, "hdf5", project, collection=collection)
            candidate._load_hdf5_sidecars(self, hdf, config_group, values, project, collection)
        self._apply_import(candidate)

    def _load_hdf5_sidecars(self, previous, hdf, group, values, project, collection):
        for key, attr, flag, columns in (
            ("masslist", "masslist", "mfileflag", None),
            ("manuallist", "manuallist", "manualfileflag", 5 if self.imflag else 3),
            ("oligomerlist", "oligomerlist", None, None),
            ("smashlist", "smashlist", "smashflag", 4 if self.imflag or self.cdmsflag else 2),
            ("doubledec_kernel", "kerneldata", "doubledec", 2),
        ):
            dataset = group.get(key) if group is not None else None
            if dataset is None and not (project or flag in values or "version" in values):
                continue
            if dataset is None and not (flag and getattr(self, flag)):
                setattr(self, attr, np.array([]))
                continue
            try:
                if not isinstance(dataset, h5py.Dataset):
                    raise ValueError("missing or invalid dataset")
                setattr(self, attr, self._checked_sidecar(dataset[()], columns, attr))
                if key == "doubledec_kernel":
                    self.kernel = ""
            except (OSError, TypeError, ValueError) as error:
                self._skip(f"/config/{key}", None, error)
                if flag:
                    setattr(self, flag, getattr(previous, flag) if not project else 0)

        if self.variablepw and ("variablepw" in values or project):
            spectra = hdf["ms_dataset"].values() if collection else (hdf.get("ms_data"),)
            try:
                found = False
                for spectrum in spectra:
                    if not isinstance(spectrum, h5py.Group):
                        continue
                    found = True
                    widths = spectrum.get("fwhm")
                    processed = spectrum.get("processed_data")
                    if not isinstance(widths, h5py.Dataset) or not isinstance(processed, h5py.Dataset):
                        raise ValueError(f"{spectrum.name}: missing fwhm or processed_data")
                    rows = self._checked_sidecar(widths[()].reshape(-1, 1) if widths.ndim == 1
                                                 else widths[()], 1, "fwhm")
                    if len(rows) != len(processed):
                        raise ValueError(f"{widths.name}: expected {len(processed)} widths, got {len(rows)}")
                if not found:
                    raise ValueError("no spectra with per-spectrum widths")
            except (OSError, TypeError, ValueError) as error:
                self._skip("variablepw", self.variablepw, error)
                self.variablepw = previous.variablepw if not project else 0

    def materialize_doubledec_kernel(self):
        """Return a usable kernel path, exporting embedded HDF5 data when needed."""
        if self.kernel and os.path.isfile(self.kernel):
            return self.kernel
        if ud.isempty(self.kerneldata):
            return self.kernel
        self.kernel = self.output_file("doubledec_kernel.txt")
        np.savetxt(self.kernel, np.atleast_2d(self.kerneldata))
        return self.kernel

    def print_config(self):
        """
        Simple debugging command to read in the config file and print out its contents.
        :return: None
        """
        f = open(self.confname)
        print(f.read())
        f.close()

    def default_file_names(self, s="_"):
        """
        Sets the default file names. For things comming into and out of the program. In theory these can be modified,
        but it might be risky.
        :return: None
        """
        self.infname = self.outfname + s + "input.dat"
        self.confname = self.outfname + s + "conf.dat"
        self.mfile = self.outfname + s + "mfile.dat"
        self.manualfile = self.outfname + s + "manualfile.dat"
        self.fwhmfile = self.outfname + s + "fwhm.dat"
        self.smashfile = self.outfname + s + "smashfile.dat"
        self.ofile = self.outfname + s + "ofile.dat"
        self.matchfile = self.outfname + s + "match.dat"
        self.peaksfile = self.outfname + s + "peaks.dat"
        self.massdatfile = self.outfname + s + "mass.txt"
        self.massgridfile = self.outfname + s + "massgrid.bin"
        self.fitdatfile = self.outfname + s + "fitdat.bin"
        self.uccdfile = self.outfname + s + "uccd_input.bin"
        self.uccddeconfile = self.outfname + s + "uccd_decon.bin"
        self.uccdfitfile = self.outfname + s + "uccd_fit.bin"
        self.errorfile = self.outfname + s + "error.txt"
        self.deconfile = self.outfname + s + "decon.txt"
        self.mzgridfile = self.outfname + s + "grid.bin"
        self.cdrawextracts = self.outfname + s + "rawdata.npz"
        self.cdchrom = self.outfname + s + "chroms.txt"
        self.reportfile = self.outfname + s + "report.html"
        if self.filetype == 0:
            self.hdf_file = self.outfname + ".hdf5"

    def output_file(self, name):
        """Return a managed output path for the active short or legacy naming mode."""
        separator = "" if self.outfname.endswith(("/", "\\")) else "_"
        return self.outfname + separator + name

    @staticmethod
    def _is_absolute_path(path):
        """Recognize POSIX, drive-letter, and UNC absolute paths on every host OS."""
        drive, tail = ntpath.splitdrive(path)
        return path.startswith(("/", "\\")) or bool(drive and tail.startswith(("/", "\\")))

    @classmethod
    def _resolve_config_path(cls, path, config_dir):
        """Resolve a relative config value without rewriting foreign absolute paths."""
        if not path or cls._is_absolute_path(path):
            return path
        return os.path.normpath(os.path.join(config_dir, path))

    @classmethod
    def _path_for_config(cls, path, config_dir):
        """Serialize managed paths relative to the config file when possible."""
        if not path:
            return str(path)
        if os.name == "nt":
            if path.startswith("/") and not path.startswith("//"):
                return str(path)
        elif ntpath.isabs(path) and not path.startswith("/"):
            return str(path)
        absolute = os.path.abspath(path)
        try:
            if os.path.commonpath((absolute, config_dir)) == config_dir:
                return os.path.relpath(absolute, config_dir)
        except ValueError:
            pass
        return str(path)

    def check_badness(self):
        """Repair malformed bounds and return the run severity and displayed warning."""
        for attribute, fallback in (("maxmz", 100000.0), ("minmz", 0.0), ("massub", 1000000), ("masslb", 0)):
            if attribute in ("minmz", "maxmz") and getattr(self, attribute) is None:
                continue
            try:
                float(getattr(self, attribute))
            except Exception:
                setattr(self, attribute, fallback)

        severity, warning = 0, ""
        # Later checks can replace the warning while keeping an earlier error's severity.
        if self.minmz is not None and self.maxmz is not None and self.maxmz <= self.minmz:
            severity = 1
            warning = "Max m/z is less or equal to Min m/z\nFix m/z range."

        if 0 < self.mzbins < 0.01 and self.linflag != 2:
            warning = "Bin size is really small!\nGo ahead, but know that it will be really slow."

        if self.endz < self.startz:
            severity = 1
            warning = "Max charge is less than Min charge\nFix charge range."

        if abs(self.massub) <= abs(self.masslb):
            severity = 1
            warning = "Max mass is less or equal to Min mass\nFix mass range."

        if self.nativezub <= self.nativezlb:
            severity = 1
            warning = "Max native z offset is less or equal to Min native z offset\nFix native z offset range."

        if self.suppression_topn > self.endz - self.startz:
            severity = 1
            warning = "The Top N Charges parameter is too large.\n Set to less than total number of charge states"

        if unidec_parameters.SUPPRESSION_TOPX_SPEC.bound_error(self.suppression_topx):
            severity = 1
            warning = "The Z cutoff (Top X%) parameter is out of range.\n Set to 0<= x < 1"

        if self.suppression_startit >= self.numit:
            severity = 1
            warning = "The Z cutoff start iteration parameter is too large.\n Set to less than total number of iterations"

        if unidec_parameters.SUPPRESSION_PERCENT_SPEC.bound_error(self.suppression_percent):
            severity = 1
            warning = "The Z cutoff percent parameter is out of range.\n Set to 0<= x < 1"

        if (self.imflag == 0 and self.cdmsflag == 0 and self.netflag != 1
                and not (self.filetype == 1 and 0 < self.chromsig < float("inf"))
                and self.zzsig == 0 and self.msig == 0):
            severity = 1
            warning = "Charge and mass smoothing cannot both be zero. Set at least one to a nonzero value."

        if self.imflag == 1:
            if self.nativeccsub <= self.nativeccslb:
                severity = 1
                warning = "Max native ccs offset is less or equal to Min native ccs offset" \
                          "\nFix native ccs offset range."

            if self.mindt is not None and self.maxdt is not None and self.maxdt < self.mindt:
                severity = 1
                warning = "Max Arrival Time is less or equal to Min Arrival Time\nFix Arrival Time range."

            if self.ccsub < self.ccslb:
                severity = 1
                warning = "CCS Upper Bound lower then CCS Lower Bound\nFix CCS range."

            specs = self._parameter_specs()
            if not warning and "twaveflag" in specs:
                try:
                    unidec_parameters.validate_im_calibration(self.parameter_values(), specs)
                except ValueError as error:
                    warning = f"Check IM-MS calibration: {error}"

        path = os.path.join(os.getcwd(), self.confname)
        if len(path) > 250:
            severity = 1
            warning = "ERROR: PATH LENGTH TOO LONG: Windows sets a 260 character path length." \
                      "\nPlease shorten your file and folder path lengths."

        try:
            self.resolved_integration_bounds()
        except (TypeError, ValueError):
            severity = 1
            warning = "Integration lower bound must be less than upper bound and both must be finite."

        return severity, warning

    def default_high_res(self):
        """
        Sets some defaults for high resolution spectra. Leaves other values unchanged.
        :return: None
        """
        # Interpolate Spectrum at higher resolution
        self.mzbins = 0
        self.linflag = 2
        self.adductmass = 1.007276467
        # Narrow Charge and Mass Range
        self.startz = 1
        self.endz = 50
        self.massub = 500000
        self.masslb = 1000
        # Increase mass resolution and lower peak shape
        self.massbins = 10
        self.mzsig = 1
        self.psfun = 0
        self.isotopemode = 0
        self.molig = 0
        self.msig = 0
        self.numit = 50
        self.zzsig = 1
        self.psig = 1
        self.poolflag = 2

    def default_low_res(self):
        """
        Sets some defaults for high resolution spectra. Leaves other values unchanged.
        :return: None
        """
        # Interpolate Spectrum at higher resolution
        self.mzbins = 1
        self.linflag = 0
        self.adductmass = 1.007276467
        # Narrow Charge and Mass Range
        self.startz = 1
        self.endz = 100
        self.massub = 1000000
        self.masslb = 10000
        # Increase mass resolution and lower peak shape
        self.massbins = 100
        self.mzsig = 10
        self.psfun = 2
        self.isotopemode = 0
        self.molig = 0
        self.msig = 0
        self.numit = 50
        self.zzsig = 1
        self.psig = 1
        self.poolflag = 2

    def default_nanodisc(self):
        """
        Sets some defaults for high resolution spectra. Leaves other values unchanged.
        :return: None
        """
        # Interpolate Spectrum at higher resolution
        self.mzbins = 0
        self.linflag = 2
        self.adductmass = 1.007276467
        # Narrow Charge and Mass Range
        self.startz = 1
        self.endz = 30
        self.massub = 200000
        self.masslb = 20000
        # Increase mass resolution and lower peak shape
        self.massbins = 10
        self.mzsig = 10
        self.psfun = 0
        self.molig = 760
        self.msig = 1
        self.zzsig = 1
        self.psig = 1
        self.isotopemode = 0
        self.poolflag = 2

    def default_isotopic_res(self):
        """
        Sets some defaults for isotopic resolution spectra. Leaves other values unchanged.
        :return: None
        """
        # Interpolate Spectrum at higher resolution
        self.mzbins = 0
        self.linflag = 2
        self.adductmass = 1.007276467
        # Narrow Charge and Mass Range
        self.startz = 1
        self.endz = 30
        self.massub = 30000
        self.masslb = 100
        # Increase mass resolution and lower peak shape
        self.massbins = 0.1
        self.mzsig = 0
        self.psfun = 0
        self.isotopemode = 1
        self.psig = 0
        self.poolflag = 2

    def default_zero_charge(self):
        """
        Sets some defaults for when the zero-charge mass spectrum itself is to be deisotoped. Leaves other values
        unchanged.
        :return: None
        """
        self.mzbins = 0
        self.linflag = 2
        self.startz = 1
        self.endz = 1
        self.massbins = 0.1
        self.mzsig = 0.4
        self.psfun = 0
        self.isotopemode = 1
        self.adductmass = 0
        self.minmz = None
        self.maxmz = None
        self.poolflag = 2

    def cdms_defaults(self):
        self.mzbins = 10
        self.rawflag = 1
        self.poolflag = 1
        self.massbins = 100
        self.zsig = 5
        self.chromsig = 0.0
        self.massub = 10000000
        self.endz = 200
        self.cdzsig = 1e-6
        self.CDcalmode = 0
        self.mzsig = 10

    _missing_engine_reported = False

    def _report_missing_engine(self, executable):
        """Say once how to get the UniDec engine."""
        if UniDecConfig._missing_engine_reported:
            return
        UniDecConfig._missing_engine_reported = True
        fix = ("Reinstall UniDec" if self.system == "Windows" else
               "Run build_native.sh in the UniDec source folder, or install a UniDec wheel")
        print(f"The UniDec engine ({executable}) was not found. {fix}.")

    def initialize_system_paths(self):
        """Locate the UniDec executable and set the paths for bundled resources."""
        package_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        fallback_dir = os.path.dirname(package_dir)
        if self.system == "Windows":
            executable, self.opencommand = "unidec.exe", 'start "" '
        elif self.system == "Darwin":
            executable, self.opencommand = "unidecmac", "open "
            fallback_dir = "/Applications/GUniDecMac.app/Contents/MacOS"
        else:
            executable, self.opencommand = "unideclinux", "gnome-open "

        for directory in (os.path.join(package_dir, "bin"), package_dir, fallback_dir):
            if os.path.isfile(os.path.join(directory, executable)):
                executable_dir = directory
                break
        else:
            # Without an engine, the presets and tables are still in the package.
            directory = os.path.join(package_dir, "bin")
            executable_dir = ""

        self.defaultUnidecName = self.UniDecName = executable
        self.defaultUnidecDir = self.UniDecDir = directory
        self.UniDecPath = os.path.join(executable_dir, executable)
        # UNIDEC_BIN_DIR selects other native binaries (such as a build with the netflag 1 net); resources stay here.
        override = os.environ.get("UNIDEC_BIN_DIR", "")
        if override and os.path.isfile(os.path.join(override, executable)):
            self.UniDecPath = os.path.join(override, executable)
        elif not executable_dir and shutil.which(executable) is None:
            self._report_missing_engine(executable)

        if self.system == 'Windows' and 'MASSLYNX_RAW_DLL' not in os.environ:
            masslynx_dll = os.path.join(directory, 'MassLynxRaw.dll')
            if os.path.isfile(masslynx_dll):
                os.environ['MASSLYNX_RAW_DLL'] = masslynx_dll

        self.cdcreaderpath = os.path.join(self.UniDecDir, "CDCreader.exe")
        self.defaultconfig = os.path.join(self.UniDecDir, "default_conf.dat")
        self.masstablefile = os.path.join(self.UniDecDir, "mass_table.csv")
        self.recentfile = os.path.join(self.UniDecDir, "recent.txt")
        self.recentfileCD = os.path.join(self.UniDecDir, "recentCD.txt")
        self.presetdir = os.path.join(self.UniDecDir, "Presets")
        self.presetdirCD = os.path.join(self.UniDecDir, "Presets", "CDMS")
        self.exampledatadir = os.path.join(self.UniDecDir, "Example Data")
        self.exampledatadirCD = os.path.join(self.UniDecDir, "Example Data", "CDMS")
        self.exampledatadirUC = os.path.join(self.UniDecDir, "Example Data", "UniChrom")
        self.toplogofile = os.path.join(self.UniDecDir, "UniDecLogoMR.png")
        self.iconfile = os.path.join(self.UniDecDir, "logo.ico")
        self.mplstyledir = os.path.join(self.UniDecDir, "PlotStyles")
        self.mplstylefile = os.path.join(self.mplstyledir, "UniDec.mplstyle")

        print("\nUniDec Path:", self.UniDecPath)

    def net_available(self):
        """True when the net weights for netflag 1 sit beside the UniDec executable."""
        return os.path.isfile(os.path.join(os.path.dirname(self.UniDecPath), "unidecnet.udnet"))

    def check_new(self, other):
        flag = False
        try:
            for item in self.__dict__:
                value = self.__dict__[item]
                value2 = other.__dict__[item]
                try:
                    try:
                        if not np.array_equal(value, value2):
                            flag = True
                            break
                    except RuntimeWarning as e:
                        print(e)
                        print(value, value2)
                except Exception:
                    pass
        except KeyError:
            flag = True
        return flag  # not self.__dict__ == other.__dict__

    def get_colors(self, n, cmap=None):
        if cmap is None:
            cmap = self.peakcmap
        if cmap[:2] == "b'":
            cmap = cmap[2:-1]
        try:
            cmap = str(cmap, encoding="utf-8")
        except Exception:
            pass

        colormap = mpl.colormaps[cmap].resampled(n)
        colors = colormap(np.arange(n))
        return colors

    def get_preset_list(self):
        for dirpath, dirnames, files in os.walk(self.presetdir):
            print(files)


if __name__ == '__main__':
    fname = "test.hdf5"
    data = DataContainer()
    config = UniDecConfig()
    config.initialize_system_paths()
    config.get_preset_list()
    # config.write_hdf5(fname)
    # data.write_hdf5(fname)
    # config.read_hdf5(fname)
    # data.read_hdf5(fname)
