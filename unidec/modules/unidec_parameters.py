"""Scalar parameter declarations and validation for UniDec workflows."""

from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np


class _RegistrySentinel:
    pass


NO_DEFAULT = _RegistrySentinel()
NO_UNSET_VALUE = _RegistrySentinel()


@dataclass(frozen=True)
class ParameterSpec:
    """Metadata for one setting and its applicable acquisition modes.

    Public specs appear in the automation schema. The minimum and maximum
    are inclusive. Private specs can also declare an exclusive maximum.
    Optional specs accept ``None``, and ``affects`` identifies the stage
    associated with the setting.
    """

    attribute: str
    dtype: type
    text_key: str | None
    hdf5_key: str | None = None
    minimum: float | None = None
    maximum: float | None = None
    choices: tuple | None = None
    modes: tuple[str, ...] = ("ms", "imms", "cdms", "metaunidec", "unichrom", "uccd")
    affects: str = "deconvolution"
    units: str | None = None
    description: str = ""
    public: bool = True
    optional: bool = False
    default: object = NO_DEFAULT
    text_aliases: tuple[str, ...] = ()
    hdf5_aliases: tuple[str, ...] = ()
    text_unset: object = NO_UNSET_VALUE
    hdf5_unset: object = NO_UNSET_VALUE
    # Defaults all apply at construction. This selects later resets.
    default_scope: str = "deconvolution"
    exclusive_maximum: float | None = None
    tooltip: str = ""
    choice_labels: tuple[str, ...] = ()

    def bound_error(self, value):
        """Return the first bound violation for a numeric value, if any."""
        if self.minimum is not None and value < self.minimum:
            return f"must be at least {self.minimum:g}"
        if self.maximum is not None and value > self.maximum:
            return f"must be at most {self.maximum:g}"
        if self.exclusive_maximum is not None and value >= self.exclusive_maximum:
            return f"must be less than {self.exclusive_maximum:g}"
        return None

    def persistence_key(self, file_format):
        return getattr(self, f"{file_format}_key") or self.text_key

    def schema(self):
        """Return the public schema fields in their existing order."""
        return {
            "attribute": self.attribute,
            "dtype": self.dtype.__name__,
            "text_key": self.text_key,
            "hdf5_key": self.hdf5_key,
            "minimum": self.minimum,
            "maximum": self.maximum,
            "choices": self.choices,
            "modes": self.modes,
            "affects": self.affects,
            "units": self.units,
            "description": self.description,
            "public": self.public,
            "optional": self.optional,
        }


SUPPRESSION_TOPX_SPEC = ParameterSpec(
    "suppression_topx", float, "suppression_topx", "suppression_topx",
    minimum=0, exclusive_maximum=1, public=False, default=0,
    tooltip="Suppress charge states below this fraction of the local maximum (0 to 1).",
)
SUPPRESSION_PERCENT_SPEC = ParameterSpec(
    "suppression_percent", float, "suppression_percent", "suppression_percent",
    minimum=0, exclusive_maximum=1, public=False, default=0,
)
PEAK_WINDOW_SPEC = ParameterSpec(
    "peakwindow", float, "peakwindow", "peakwindow", 0, 1e9,
    affects="peaks", units="Da", default=500,
    description="Mass neighborhood used to identify local maxima during peak picking.",
    tooltip="Peak detection window. Peak must be maximum in a +/- window range in mass (Da).",
)
PEAK_THRESHOLD_SPEC = ParameterSpec(
    "peakthresh", float, "peakthresh", "peakthresh", 0, 1,
    affects="peaks", default=0.1,
    description="Minimum intensity relative to the maximum for peak picking.",
    tooltip="Peak detection threshold. Peak's intensity must be great than threshold times maximum mass intensity.",
)
MASS_BINS_SPEC = ParameterSpec(
    "massbins", float, "massbins", "massbins", 1e-12, 1e6, units="Da", default=10,
    description="Mass-axis spacing in the deconvolved distribution.",
    tooltip="Sets the resolution of the zero-charge mass spectrum",
)

_INTEGRATION_RANGE_TOOLTIP = (
    "Controls range for integration.\nDefault is +/- Peak Detection Window."
    "\nSet both bounds to 0 to use peak height."
    "\nUse these boxes to manually set - and +"
)


CONVENTIONAL_PARAMETER_SPECS = (
    ParameterSpec("minmz", float, "minmz", "minmz", 0, 1e9,
                  affects="processing", units="m/z", optional=True, default=None,
                  text_unset=-1, hdf5_unset=0.0, default_scope="initialize",
                  description="Lower m/z limit. Unset uses the minimum of the input.",
                  tooltip="Set minimum m/z of data"),
    ParameterSpec("maxmz", float, "maxmz", "maxmz", 0, 1e9,
                  affects="processing", units="m/z", optional=True, default=None,
                  text_unset=-1, hdf5_unset=1000000.0, default_scope="initialize",
                  description="Upper m/z limit. Unset uses the maximum of the input.",
                  tooltip="Set maximum m/z of data"),
    ParameterSpec("mzbins", float, "mzbins", "mzbins", 0, 1000,
                  affects="processing", units="m/z", default=0,
                  description="m/z bin width. Zero skips resampling onto m/z bins.",
                  tooltip="Controls Linearization.\nConstant bin size (Th) for Linear m/z"
                          "\nMinimum bin size (Th) for Linear Resolution"
                          "\nNumber of data points compressed together for Nonlinear"),
    ParameterSpec("startz", int, "startz", "startz", 1, 1000, units="charge", default=1,
                  description="Lowest charge state in the deconvolution range.",
                  tooltip="Minimum allowed charge state in deconvolution."),
    ParameterSpec("endz", int, "endz", "endz", 1, 1000, units="charge", default=50,
                  description="Highest charge state in the deconvolution range.",
                  tooltip="Maximum allowed charge state in deconvolution."),
    ParameterSpec("masslb", float, "masslb", "masslb", -1e9, 1e9, units="Da", default=5000,
                  description="Lower mass limit for deconvolution.",
                  tooltip="Minimum allowed mass in deconvolution.\n"
                          "Tip: A negative value will force the axis to the absolute value."),
    ParameterSpec("massub", float, "massub", "massub", -1e9, 1e9, units="Da", default=500000,
                  description="Upper mass limit for deconvolution.",
                  tooltip="Maximum allowed mass in deconvolution.\n"
                          "Tip: A negative value will force the axis to the absolute value."),
    MASS_BINS_SPEC,
    ParameterSpec("numit", int, "numit", "numit", 1, 1000000, default=100,
                  description="Maximum number of deconvolution iterations.",
                  tooltip="Maximum number of iterations. Deconvolution stops earlier if it converges."),
    ParameterSpec("mzsig", float, "mzsig", "mzsig", 1e-12, 1e6, units="m/z", default=0.85,
                  description="Expected m/z peak width at half maximum.",
                  tooltip="Expected peak FWHM in m/z (Th).\nFor nonlinear mode, minimum FWHM"
                          "\nSee Tools>Peak Width Tool for more tools."),
    ParameterSpec("psig", float, "psig", "psig", 0, 1e6, default=1,
                  description="Width of smoothing across neighboring data points for the same charge state.",
                  tooltip="Parameter for defining the width of the data point smooth.\n"
                          "UniDec will weight +/- n data points to have the same charge state."),
    ParameterSpec("beta", float, "beta", "beta", 0, 1e6, default=0,
                  description="Strength of charge-state softmax. Zero disables it.",
                  tooltip="Strength of softmax weighting across charge states. Zero disables it."),
    ParameterSpec("psfun", int, "psfun", "psfun", choices=(0, 1, 2), default=0,
                  description="Peak shape in the m/z dimension.",
                  choice_labels=("Gaussian", "Lorentzian", "Split G/L"),
                  tooltip="Expected peak shape.\nSee Tools>Peak Width Tool for more tools."),
    ParameterSpec("psfunz", int, "psfunz", "psfunz", choices=(0, 1, 2), default=0,
                  text_aliases=("zpsfn",), hdf5_aliases=("zpsfn",),
                  choice_labels=("Gaussian", "Lorentzian", "Split L/G"),
                  description="Peak shape in the charge dimension."),
    PEAK_WINDOW_SPEC,
    PEAK_THRESHOLD_SPEC,
    ParameterSpec("imflag", int, "imflag", "imflag", public=False, default=0,
                  default_scope="construction"),
    ParameterSpec("cdmsflag", int, "cdmsflag", "cdmsflag", public=False, default=0,
                  default_scope="construction"),
    ParameterSpec("zzsig", float, "zzsig", "zzsig", public=False, default=1,
                  tooltip="Parameter for defining the width of the charge state smooth."
                          "\nUniDec will use a mean filter of width 2n+1 on log_e of the charge distribution"),
    ParameterSpec("suppression_topn", int, "suppression_topn", "suppression_topn",
                  public=False, default=0,
                  tooltip="Keep only the top N charge states at each m/z. Set to 0 to disable."),
    SUPPRESSION_TOPX_SPEC,
    SUPPRESSION_PERCENT_SPEC,
    ParameterSpec("suppression_startit", int, "suppression_startit", "suppression_startit",
                  public=False, default=3, tooltip="Begin applying suppression after this iteration."),
    ParameterSpec("suppression_harmonic", int, "suppression_harmonic", "suppression_harmonic",
                  public=False, default=0,
                  tooltip="Suppress weaker harmonic charge assignments. Requires consecutive integer charges."),
    ParameterSpec("suppression_satellite", int, "suppression_satellite", "suppression_satellite",
                  public=False, default=0,
                  tooltip="Suppress charge states within +/- this many charges of a stronger local maximum."),
    ParameterSpec("netflag", int, "netflag", "netflag", 0, 1, modes=("ms",), public=False, default=0,
                  description="1 replaces the iterative fit with the UniDecNet charge-assignment net "
                              "(experimental).",
                  tooltip="Experimental. Replace the iterative fit with the UniDecNet charge-assignment network.\n"
                          "Needs Linear m/z, Linear Interpolated, or Linear Smart binning; ignores beta and the smoothing widths."),
    ParameterSpec("netfile", str, "netfile", "netfile", modes=("ms",), public=False, optional=True, default="",
                  description="UniDecNet weights file. Empty uses unidecnet.udnet beside the UniDec binary."),
    ParameterSpec("denoiseflag", int, "denoiseflag", "denoiseflag", 0, 1, modes=("ms",), affects="processing",
                  public=False, default=0,
                  description="1 denoises the cropped spectrum with the UniDecPrep denoiser (experimental) and "
                              "skips the other data processing steps.",
                  tooltip="Experimental. Denoise the spectrum with the UniDecPrep network after the m/z crop.\n"
                          "Skips the other data processing settings (smoothing, background, binning, "
                          "normalization, threshold).\nNeeds the UniDecPrep denoiser (UNIDEC_PREP_DIR)."),
    ParameterSpec("variablepw", int, "variablepw", "variablepw", public=False, default=0,
                  default_scope="construction"),
    ParameterSpec("minratio", float, "minratio", "minratio", public=False, default=0.0,
                  default_scope="construction"),
    ParameterSpec("discreteplot", int, "discreteplot", "discreteplot", public=False, default=0,
                  default_scope="initialize",
                  tooltip="Set 2D plots to discrete rather than continuous"),
    ParameterSpec("smashflag", int, "smashflag", "smashflag", public=False, default=0,
                  default_scope="initialize"),
    ParameterSpec("msig", float, "msig", "msig", public=False, default=0,
                  tooltip="Width of Mass Smooth Filter"),
    ParameterSpec("molig", float, "molig", "molig", public=False, default=0,
                  tooltip="Mass difference used for Mass Smooth Filter"),
    ParameterSpec("mtabsig", float, "mtabsig", "mtabsig", public=False, default=0,
                  tooltip="Set window for mass limitations. Setting to 0 will force only listed masses."),
    ParameterSpec("subbuff", float, "subbuff", "subbuff", public=False, default=0,
                  tooltip="Background subtraction parameters.\nMinimum: 0=off 1=on"
                          "\nLine: The first and last n data points will be averaged;"
                          "\n a line between the two averages will be subtracted.\nCurved: Width of smoothed background"),
    ParameterSpec("subtype", int, "subtype", "subtype", public=False, default=2,
                  tooltip="Background subtraction method. Set its strength in the box beside it; 0 turns it off."),
    ParameterSpec("smooth", float, "smooth", "smooth", public=False, default=0,
                  tooltip="Gaussian smooth sigma in units of data point number."),
    ParameterSpec("normthresh", int, "normthresh", "normthresh", public=False, default=1,
                  tooltip="Normalize the peak picking threshold to the mass spectrum."),
    ParameterSpec("peakplotthresh", float, "peakplotthresh", "peakplotthresh",
                  public=False, default=0.1,
                  tooltip="Set threshold for peaks to be plotted in m/z. Peak at given charge state must be "
                          "greater than threshold * maximum m/z intensity."),
    ParameterSpec("separation", float, "plotsep", "plotsep", public=False, default=0.025,
                  hdf5_aliases=("separation",), tooltip="Set distance between isolated peak m/z plots."),
    ParameterSpec("intthresh", float, "intthresh", "intthresh", public=False, default=0,
                  tooltip="Set intensity threshold. Data points below threshold are excluded from deconvolution."),
    ParameterSpec("reductionpercent", float, "reductionpercent", "reductionpercent",
                  public=False, default=0,
                  tooltip="Reduces the amount of data by removing everything below a threshold.\n"
                          "Sets the threshold to fit the percentage of data to remove."),
    ParameterSpec("aggressiveflag", int, "aggressiveflag", "aggressiveflag",
                  text_aliases=("aggressive",), hdf5_aliases=("aggressive",),
                  public=False, default=0),
    ParameterSpec("rawflag", int, "rawflag", "rawflag", public=False, default=0,
                  default_scope="initialize", choice_labels=("Reconvolved/Profile", "Raw/Centroid"),
                  tooltip="Choose peak-shape reconvolution or the raw deconvolution result."),
    ParameterSpec("rescale_newblur", int, "rescale_newblur", "rescale_newblur",
                  public=False, default=1, default_scope="initialize"),
    ParameterSpec("adductmass", float, "adductmass", "adductmass", public=False,
                  default=1.007276467,
                  tooltip="Mass of charge carrying adduct;\ntypically the mass of a proton"),
    ParameterSpec("nativezub", float, "nativezub", "nativezub", public=False, default=1000,
                  tooltip="Maximum offset from a native charge state"),
    ParameterSpec("nativezlb", float, "nativezlb", "nativezlb", public=False, default=-1000,
                  tooltip="Minimum offset from a native charge state"),
    ParameterSpec("poolflag", int, "poolflag", "poolflag", public=False, default=2,
                  choice_labels=("Integrate", "Interpolate", "Smart"),
                  tooltip="Convert m/z to mass by integration or interpolation. Integration assigns each m/z bin "
                          "to the nearest mass bin. Interpolation estimates each mass bin from the m/z data."
                          "\nSmart mode, where available, blends the two based on the data."),
    ParameterSpec("detectoreffva", float, "detectoreffva", "detectoreffva",
                  text_aliases=("accvol",), hdf5_aliases=("accvol",),
                  public=False, default=0,
                  tooltip="QToF Acceleration Voltage: When set, will correct data for detector efficiency"),
    ParameterSpec("noiseflag", int, "noiseflag", "noiseflag", public=False, default=0),
    ParameterSpec("linflag", int, "linflag", "linflag", public=False, default=2,
                  choice_labels=("Linear m/z (Constant \N{GREEK CAPITAL LETTER DELTA}m/z)",
                                 "Linear resolution (Constant (m/z)/(\N{GREEK CAPITAL LETTER DELTA}m/z))",
                                 "Nonlinear", "Linear Interpolated", "Linear Resolution Interpolated",
                                 "Linear Smart", "Linear Resolution Smart"),
                  tooltip="Sets how to bin the data\nValue set by above with Bin Every\nLinear bins with linear m/z axis"
                          "\nLinear Resolution bins with m/z axis that has a constant resolution"
                          "\nNonlinear merges adjacent data points"
                          "\nInterpolation uses the same axes but with interpolation instead of integration"
                          "\nSmart conserves total intensity; centroids use integration."),
    ParameterSpec("cmap", str, "cmap", "cmap", public=False, default="nipy_spectral",
                  default_scope="initialize",
                  tooltip="Set 2D plot color function"),
    ParameterSpec("peakcmap", str, "peakcmap", "peakcmap", public=False, default="rainbow",
                  default_scope="initialize",
                  tooltip="Set the color function for the peaks"),
    ParameterSpec("spectracmap", str, "spectracmap", "spectracmap", public=False,
                  default="rainbow", default_scope="initialize",
                  tooltip="Set the color function for the spectra"),
    ParameterSpec("publicationmode", int, "publicationmode", "publicationmode",
                  public=False, default=1, default_scope="initialize",
                  tooltip="Set plots to look good for publication rather than utility"),
    ParameterSpec("isotopemode", int, "isotopemode", "isotopemode", public=False, default=0,
                  tooltip="Use isotopic distributions in deconvolution.\n"
                          "Output either monoisotopic or average masses."),
    ParameterSpec("peaknorm", int, "peaknorm", "peaknorm", public=False, default=1,
                  choice_labels=("None", "Max", "Total"),
                  tooltip="Normalize the mass data. Max scales the largest peak to 100%.\nTotal scales the sum "
                          "of all peaks to 100%."),
    ParameterSpec("datanorm", int, "datanorm", "datanorm", public=False, default=1,
                  tooltip="Normalize Data and Results"),
    ParameterSpec("baselineflag", int, "baselineflag", "baselineflag", public=False, default=1),
    ParameterSpec("orbimode", int, "orbimode", "orbimode", public=False, default=0,
                  tooltip="Scale intensities by 1/z to compensate for induced charge effects"),
    ParameterSpec("integratelb", float, "integratelb", "integratelb", public=False,
                  optional=True, default=None, text_unset="auto", tooltip=_INTEGRATION_RANGE_TOOLTIP),
    ParameterSpec("integrateub", float, "integrateub", "integrateub", public=False,
                  optional=True, default=None, text_unset="auto", tooltip=_INTEGRATION_RANGE_TOOLTIP),
    ParameterSpec("filterwidth", int, "filterwidth", "filterwidth", public=False, default=20),
    ParameterSpec("zerolog", float, "zerolog", "zerolog", public=False, default=-12),
    ParameterSpec("doubledec", bool, "doubledec", "doubledec", public=False, default=False),
    ParameterSpec("manualfileflag", int, "manualfileflag", "manualfileflag", public=False, default=0,
                  default_scope="initialize"),
    ParameterSpec("mfileflag", int, "mfileflag", "mfileflag", public=False, default=0,
                  default_scope="initialize"),
)


ION_MOBILITY_PARAMETER_SPECS = (
    ParameterSpec("mindt", float, "mindt", "mindt", 0, 1e9,
                  tooltip="Set minimum arrival time in ms",
                  modes=("imms",), affects="processing", units="ms", optional=True,
                  default=None, default_scope="initialize", text_unset=-1,
                  description="Lower drift-time limit for preprocessing."),
    ParameterSpec("maxdt", float, "maxdt", "maxdt", 0, 1e9,
                  tooltip="Set maximum arrival time in ms",
                  modes=("imms",), affects="processing", units="ms", optional=True,
                  default=None, default_scope="initialize", text_unset=-1,
                  description="Upper drift-time limit for preprocessing."),
    ParameterSpec("smoothdt", float, "smoothdt", "smoothdt", 0, 1e6,
                  tooltip="Same as for m/z but in the arrival time dimension",
                  modes=("imms",), affects="processing", units="grid points",
                  default=0,
                  description="Gaussian smoothing sigma along the drift-time axis."),
    ParameterSpec("subbufdt", float, "subbufdt", "subbufdt", 0, 1e6,
                  modes=("imms",), affects="processing",
                  default=0,
                  tooltip="Same as for m/z but in the arrival time dimension",
                  description="Background subtraction window along the drift-time axis."),
    ParameterSpec("ccssig", float, "ccssig", "ccssig", -1e6, 1e6,
                  tooltip="Width of CCS smooth.\nCCS difference is taken as the CCS bin size.",
                  modes=("imms",), units="CCS bins",
                  default=0,
                  description="CCS smoothing neighborhood width. A negative value selects the legacy alternate rule."),
    ParameterSpec("dtsig", float, "dtsig", "dtsig", 0, 1e6,
                  tooltip="Peak width in the arrival time dimension.",
                  modes=("imms",), units="ms",
                  default=0.2,
                  description="Drift-time peak width used in IM-MS deconvolution."),
    ParameterSpec("ccslb", float, "ccslb", "ccslb", 0, 1e9,
                  tooltip="Minimum allowed CCS.",
                  modes=("imms",), units="CCS",
                  default=100,
                  description="Lower collision cross section limit."),
    ParameterSpec("ccsub", float, "ccsub", "ccsub", 0, 1e9,
                  tooltip="Maximum allowed CCS.",
                  modes=("imms",), units="CCS",
                  default=25000,
                  description="Upper collision cross section limit."),
    ParameterSpec("ccsbins", float, "ccsbins", "ccsbins", 1e-12, 1e9,
                  tooltip="Sample CCS at this resolution.",
                  modes=("imms",), units="CCS",
                  default=100,
                  description="Collision cross section bin width."),
)


CDMS_PARAMETER_SPECS = (
    ParameterSpec("CDslope", float, "CDslope", "CDslope", -1e12, 1e12,
                  modes=("cdms", "uccd"), affects="processing",
                  default=0.2074,
                  tooltip="Slope for conversion of intensity to charge.\nz=I/slope",
                  description="Calibration slope used to estimate charge from ion intensity."),
    ParameterSpec("CDzbins", int, "CDzbins", "CDzbins", 1, 1000,
                  modes=("cdms", "uccd"), affects="processing", units="charge",
                  default=1,
                  description="Charge binning setting for the CD-MS histogram."),
    ParameterSpec("CDres", float, "CDres", "CDres", 0, 1e6,
                  tooltip="Width for Centroid Filtering in units of m/z.",
                  modes=("cdms", "uccd"), affects="processing", units="m/z",
                  default=0,
                  description="m/z resolution setting used to filter centroids in CD-MS preprocessing."),
    ParameterSpec("smoothz", float, "smoothz", "smoothz", 0, 1e6,
                  tooltip="Gaussian smooth sigma in units of charge number.",
                  modes=("cdms", "uccd"), affects="processing", units="grid points",
                  default=0,
                  description="Gaussian smoothing sigma along the charge axis of the histogram."),
    ParameterSpec("subbufz", float, "subbufz", "subbufz", 0, 1e6,
                  modes=("cdms", "uccd"), affects="processing",
                  default=0,
                  description="Background subtraction window along the charge axis of the histogram."),
    ParameterSpec("zsig", float, "zsig", "zsig", 0, 1e6,
                  modes=("cdms", "uccd"), units="charge",
                  default=0,
                  tooltip="Width of Charge Distribution.\nFWHM of the charge distribution.",
                  description="Charge-response peak FWHM."),
    ParameterSpec("cdzsig", float, "cdzsig", "cdzsig", -1e6, 1e6,
                  modes=("cdms", "uccd"),
                  default=1,
                  description="Positive smoothing floor, negative neighbor weight, or zero to disable."),
    ParameterSpec("CDcalmode", int, "CDcalmode", "CDcalmode", choices=(0, 1),
                  modes=("cdms", "uccd"), affects="processing",
                  default=0,
                  choice_labels=("Slope: S/N per z", "Slope: Intensity per z"),
                  tooltip="Units of the calibration slope: signal-to-noise per charge or intensity per charge.",
                  description="CD-MS calibration branch. Use 0 for noise-scaled calibration or 1 for direct calibration with a positive slope."),
)


CHROMATOGRAM_TYPE_SPEC = ParameterSpec(
    "chromatogram_type", int, "chromatogram_type", "chromatogram_type",
    choices=(0, 1), modes=("unichrom", "uccd"), affects="windowing",
    default=0, default_scope="construction", choice_labels=("TIC", "BPC"),
    tooltip="Use the total ion chromatogram (TIC) or the base peak chromatogram (BPC).",
    description="Chromatogram selection. Use 0 for TIC or 1 for BPC.",
)


UNICHROM_PARAMETER_SPECS = (
    CHROMATOGRAM_TYPE_SPEC,
    ParameterSpec("time_window", float, "time_window", "time_window", 1e-12, 1e9,
                  modes=("unichrom",), affects="windowing", units="time",
                  text_aliases=("chrom_time_window",), hdf5_aliases=("chrom_time_window",),
                  default=2.0, default_scope="construction",
                  description="Width of regular chromatographic time windows."),
    ParameterSpec("chrom_peak_width", float, "chrom_peak_width", "chrom_peak_width", 1e-12, 1e9,
                  modes=("unichrom",), affects="windowing", units="time",
                  default=2.0, default_scope="construction",
                  description="Time window used to average a spectrum around a chromatographic peak."),
    ParameterSpec("scan_window", float, "scan_window", "scan_window", 1e-12, 1e9,
                  modes=("unichrom",), affects="windowing", units="scan",
                  default=1.0, default_scope="construction",
                  description="Number of scans per scan window."),
    ParameterSpec("time_start", float, "time_start", "time_start", 0, 1e12,
                  modes=("unichrom",), affects="windowing", units="time", optional=True,
                  default=None, default_scope="construction",
                  description="Lower time bound for chromatogram windowing."),
    ParameterSpec("time_end", float, "time_end", "time_end", 0, 1e12,
                  modes=("unichrom",), affects="windowing", units="time", optional=True,
                  default=None, default_scope="construction",
                  description="Upper time bound for chromatogram windowing."),
    ParameterSpec("chromsig", float, "chromsig", "chromsig", 0, 1e6,
                  modes=("unichrom", "uccd"), units="scans or time",
                  default=0.0,
                  description="Chromatographic peak FWHM. Zero selects scan-wise deconvolution."),
)


HTseqDict = {'2': '101', '3': '1110100', '4': '000100110101111', '5': '0000100101100111110001101110101',
             '6': '000001000011000101001111010001110010010110111011001101010111111',
             '7': '0000001000001100001010001111001000101100111010100111110100001110001001001101101011011110110001101001011101110011001010101111111',
             '8': '000000010111000111011110001011001101100001111001110000101011111111001011110100101000011011101101111101011101000001100101010100011010110001100000100101101101010011010011111101110011001111011001000010000001110010010011000100111010101101000100010100100011111',
             '-2': '010', '-3': '0001011', '-4': '111011001010000', '-5': '1111011010011000001110010001010',
             '-103': '0010111', '-105': '1010111011000111110011010010000', '5S4': '1001011001111100011011101010000',
             '5S13': '1111100011011101010000100101100', '5S15': '1110001101110101000010010110011'
             }

HT_PARAMETER_SPECS = (
    ParameterSpec("HTksmooth", float, "HTksmooth", modes=("uccd",), affects="processing",
                  default=0, units="scans",
                  description="Gaussian kernel width for HT/mHT or input smoothing window for FT/aFT. Zero disables smoothing."),
    ParameterSpec("CDScanCompress", int, "CDScanCompress", modes=("uccd",), affects="processing",
                  default=0, units="scans",
                  description="Scan compression factor. Values at or below one leave scans unchanged."),
    ParameterSpec("chromatogram_norm", int, "chromatogram_norm", "chromatogram_norm",
                  public=False, default=0, default_scope="construction",
                  tooltip="Scale each plotted chromatogram to a maximum of 1."),
    ParameterSpec("HTmaxscans", int, "HTmaxscans", modes=("uccd",), affects="processing",
                  default=-1, default_scope="construction", units="scans",
                  description="Maximum acquisition scan count. Negative values infer the count from the data."),
    ParameterSpec("HToutputlb", float, "HToutputlb", "HToutputlb",
                  text_aliases=("HToutlb",), hdf5_aliases=("HToutlb",),
                  modes=("uccd",), affects="processing",
                  default=-1.0, default_scope="construction",
                  description="Lower bound on the demultiplexed axis. Nonpositive values disable the bound."),
    ParameterSpec("HToutputub", float, "HToutputub", "HToutputub",
                  text_aliases=("HToutub",), hdf5_aliases=("HToutub",),
                  modes=("uccd",), affects="processing",
                  default=-1.0, default_scope="construction",
                  description="Upper bound on the demultiplexed axis. Nonpositive values disable the bound."),
    ParameterSpec("HTtimepad", float, "HTtimepad", modes=("uccd",), affects="processing",
                  default=0.0, default_scope="construction",
                  description="Acquisition-time threshold for HT/mHT, zero-padding multiplier for FT/aFT, "
                              "or number of leading cycles to skip for MRS/PP."),
    ParameterSpec("HTanalysistime", float, "HTanalysistime", modes=("uccd",), affects="processing",
                  default=38.0, default_scope="construction", units="minutes",
                  description="Analysis duration used to reconstruct a missing or incomplete acquisition time axis."),
    ParameterSpec("HTxaxis", str, "HTxaxis", public=False, default="Time"),
    ParameterSpec("HTcycleindex", int, "HTcycleindex", modes=("uccd",), affects="processing",
                  default=-1, units="scans",
                  description="Scans per cycle in HT/mHT. Nonpositive values select automatic estimation."),
    ParameterSpec("HTcycletime", float, "HTcycletime", "HTcycletime",
                  text_aliases=("HTcylctime",), hdf5_aliases=("HTcylctime",),
                  public=False, default=2.0,
                  default_scope="construction"),
    ParameterSpec("HTtimeshift", float, "HTtimeshift", modes=("uccd",), affects="processing",
                  default=7.0, default_scope="construction", units="acquisition time",
                  description="HT/mHT shift threshold. Negative values bypass the shift calculation."),
    ParameterSpec("htbit", str, "htbit", choices=tuple(HTseqDict), modes=("uccd",), affects="processing",
                  default="5", default_scope="construction",
                  description="Hadamard sequence identifier for HT/mHT."),
    ParameterSpec("FTstart", float, "FTstart", modes=("uccd",), affects="processing",
                  default=5, default_scope="construction", units="Hz",
                  description="Start of the FT/aFT frequency sweep."),
    ParameterSpec("FTend", float, "FTend", modes=("uccd",), affects="processing",
                  default=1000, default_scope="construction", units="Hz",
                  description="End of the FT/aFT frequency sweep."),
    ParameterSpec("FTflatten", bool, "FTflatten", modes=("uccd",), affects="processing",
                  default=True, default_scope="construction",
                  description="Subtract a smoothed trend before FT/aFT."),
    ParameterSpec("FTapodize", int, "FTapodize", choices=(0, 1), modes=("uccd",), affects="processing",
                  default=1, default_scope="construction",
                  description="Apply a Hann window before FT/aFT. Positive FT padding enables apodization."),
    ParameterSpec("demultiplexmode", str, "demultiplexmode",
                  choices=("HT", "mHT", "FT", "aFT", "MRS", "PP"), modes=("uccd",), affects="processing",
                  default="HT", default_scope="construction",
                  description="Demultiplexing method. PP is a legacy name for MRS."),
    ParameterSpec("FTsmooth", float, "FTsmooth", modes=("uccd",), affects="processing",
                  default=0, default_scope="construction", units="points",
                  description="Post-smoothing window for CCS traces. Zero disables smoothing."),
    ParameterSpec("HTmaskn", int, "HTmaskn", modes=("uccd",), affects="processing",
                  default=1000, default_scope="construction", minimum=0,
                  description="Number of masked HT iterations."),
    ParameterSpec("HTwin", int, "HTwin", modes=("uccd",), affects="processing",
                  default=5, default_scope="construction", minimum=0,
                  description="Number of sequence positions drawn per masked HT iteration."),
)


CCS_BOUND_SPECS = (
    ParameterSpec("nativeccsub", float, "nativeccsub", "nativeccsub",
                  tooltip="Sets upper bound on offset from native CCS.",
                  text_aliases=("ubnativeccs",), hdf5_aliases=("ubnativeccs",),
                  public=False, default=20000),
    ParameterSpec("nativeccslb", float, "nativeccslb", "nativeccslb",
                  tooltip="Sets lower bound on offset from native CCS.",
                  text_aliases=("lbnativeccs",), hdf5_aliases=("lbnativeccs",),
                  public=False, default=-20000),
)


IM_CALIBRATION_MODES = {
    0: "Drift tube", 1: "Logarithmic", 2: "Linear", 3: "Power Law", 4: "SLIM poly2", 5: "SLIM poly3",
}

IM_CALIBRATION_SPECS = (
    ParameterSpec("zout", int, "zout", "zout", public=False, default=0,
                  default_scope="initialize"),
    ParameterSpec("pusher", float, "pusher", "pusher", minimum=0, modes=("imms",),
                  tooltip="Pusher interval to convert ion mobility bin number into arrival time.\nAT=Pusher*Bin/1000",
                  affects="processing", units="µs", default=0, default_scope="initialize",
                  description="Pusher period in microseconds per arrival-time bin. Zero uses the input times as given."),
    ParameterSpec("twaveflag", int, "twaveflag", "twaveflag", choices=tuple(IM_CALIBRATION_MODES),
                  modes=("imms",), default=0, default_scope="initialize",
                  description="CCS calibration: 0 drift tube, 1 logarithmic, 2 linear, 3 power law, "
                              "4 SLIM quadratic, 5 SLIM cubic."),
    ParameterSpec("temp", float, "temp", "temp", modes=("imms",), units="°C", default=25,
                  tooltip="Temperature of drift cell in Celsius.",
                  default_scope="initialize",
                  description="Drift-tube temperature. Absolute zero selects Agilent beta calibration."),
    ParameterSpec("pressure", float, "pressure", "pressure", modes=("imms",), units="Torr", default=2,
                  tooltip="Pressure of drift cell in Torr.",
                  default_scope="initialize",
                  description="Drift-tube pressure. Zero selects Agilent beta calibration."),
    ParameterSpec("volt", float, "volt", "volt", modes=("imms",), units="V", default=50,
                  tooltip="Linear voltage across drift cell.",
                  default_scope="initialize",
                  description="Drift-tube voltage magnitude. Zero selects Agilent beta calibration."),
    ParameterSpec("gasmass", float, "gasmass", "gasmass", modes=("imms",), units="Da", default=4.002602,
                  default_scope="initialize",
                  description="Drift-gas mass for drift-tube and traveling-wave modes 1 through 3. Must be positive."),
    ParameterSpec("tnaught", float, "tnaught", "tnaught", modes=("imms",), units="ms", default=0,
                  text_aliases=("to",), hdf5_aliases=("to",), default_scope="initialize",
                  description="Time offset subtracted from arrival time in drift-tube calibration."),
    ParameterSpec("driftlength", float, "driftlength", "driftlength", modes=("imms",), default=0.18202,
                  default_scope="initialize",
                  description="Positive drift-tube length in meters, or beta for Agilent calibration."),
    ParameterSpec("tcal1", float, "tcal1", "tcal1", modes=("imms",), default=0.3293,
                  tooltip="T-Wave calibration parameter 1.",
                  default_scope="initialize",
                  description="Nonzero slope for modes 1 and 2, positive scale for mode 3, "
                              "or constant coefficient for modes 4 and 5."),
    ParameterSpec("tcal2", float, "tcal2", "tcal2", modes=("imms",), default=6.3597,
                  tooltip="T-Wave calibration parameter 2.",
                  default_scope="initialize",
                  description="Intercept for modes 1 and 2, nonzero exponent for mode 3, "
                              "or linear coefficient for modes 4 and 5."),
    ParameterSpec("tcal3", float, "tcal3", "tcal3", modes=("imms",), default=0.0,
                  tooltip="T-Wave calibration parameter 3 for SLIM poly2.",
                  default_scope="initialize",
                  description="Quadratic coefficient for modes 4 and 5. Must be nonzero in mode 4. "
                              "Defaults to zero."),
    ParameterSpec("tcal4", float, "tcal4", "tcal4", modes=("imms",), default=0.0,
                  tooltip="T-Wave calibration parameter 4 for SLIM poly3.",
                  default_scope="initialize",
                  description="Cubic coefficient for mode 5. Must be nonzero. "
                              "Defaults to zero."),
    ParameterSpec("edc", float, "edc", "edc", modes=("imms",), default=1.57,
                  tooltip="T-Wave instrument EDC parameter.",
                  default_scope="initialize",
                  description="Mass-dependent arrival-time correction for modes 1 through 5. Zero applies no correction."),
)


WORKFLOW_PARAMETER_SPECS = (
    ParameterSpec("CDScanStart", int, "CDScanStart", public=False, default=-1),
    ParameterSpec("CDScanEnd", int, "CDScanEnd", public=False, default=-1),
    ParameterSpec("CDprethresh", float, "CDprethresh", public=False, default=0,
                  tooltip="Set intensity threshold applied during data import."
                          " Data points below threshold are excluded from import. "
                          "If you adjust this, you will need to reimport the data."),
    # Not validated on real data yet, so it must stay off unless the user turns it on
    ParameterSpec("CDiitflag", bool, "CDiitflag", public=False, default=False,
                  default_scope="initialize",
                  tooltip="Experimental. Weight each ion by its inverse injection time in the histogram."
                          " This has not been validated on real data."),
    ParameterSpec("isomode", int, "isomode", public=False, default=0,
                  default_scope="construction"),
    ParameterSpec("centroided", int, "centroided", public=False, default=0,
                  default_scope="construction"),
    ParameterSpec("verbose", int, "verbose", public=False, default=0,
                  default_scope="construction"),
    ParameterSpec("exwindow", float, "exwindow", "exwindow", public=False, default=10),
    ParameterSpec("exchoice", int, "exchoice", "exchoice", public=False, default=0),
    ParameterSpec("exchoicez", int, "exchoicez", "exchoicez", public=False, default=1),
    ParameterSpec("exthresh", float, "exthresh", "exthresh", public=False, default=10),
    ParameterSpec("exnorm", int, "exnorm", "exnorm", public=False, default=1,
                  choice_labels=("None", "Max", "Sum", "Peak Max", "Peak Sum")),
    ParameterSpec("exnormz", int, "exnormz", "exnormz", public=False, default=0),
    ParameterSpec("UClineardecon", int, "UClineardecon", "UClineardecon", public=False, default=1),
    ParameterSpec("UCtype", int, "UCtype", "UCtype", public=False, default=0),
    ParameterSpec("unichromzeropad", int, "unichromzeropad", "unichromzeropad", public=False, default=0),
    ParameterSpec("calc_unichrom_scores", bool, "calc_unichrom_scores", "calc_unichrom_scores", public=False,
                  default=False, default_scope="construction"),
    ParameterSpec("sw_time_window", float, "sw_time_window", "sw_time_window", public=False,
                  default=1.0, default_scope="construction",
                  tooltip="Width of each sliding window in minutes."),
    ParameterSpec("sw_scan_offset", float, "sw_scan_offset", "sw_scan_offset", public=False,
                  default=10.0, default_scope="construction",
                  tooltip="Number of scans between the starts of neighboring sliding windows."),
    ParameterSpec("meta_fast", int, "meta_fast", "meta_fast", choices=(0, 1), public=False, default=0,
                  default_scope="initialize", choice_labels=("Full", "Fast"),
                  tooltip="Fast omits per-spectrum m/z grids, mass grids, and charge distributions."),
)


IM_MZ_BINS = 1
IM_TWAVE_GAS_MASS = 28.0134
META_PLOT_CROSSOVER = ParameterSpec("crossover", float, None, public=False, default=100)
META_PLOT_TOTAL = ParameterSpec("numtot", float, None, public=False, default=20)


SCALAR_PARAMETER_SPECS = (
    CONVENTIONAL_PARAMETER_SPECS + ION_MOBILITY_PARAMETER_SPECS + CDMS_PARAMETER_SPECS
    + UNICHROM_PARAMETER_SPECS + HT_PARAMETER_SPECS + CCS_BOUND_SPECS
    + IM_CALIBRATION_SPECS + WORKFLOW_PARAMETER_SPECS
)


def validate_parameter_registry(specs):
    """Raise ``ValueError`` when the scalar registry is ambiguous."""
    attributes = set()
    errors = []
    for spec in specs:
        if spec.attribute in attributes:
            errors.append(f"duplicate attribute {spec.attribute}")
        attributes.add(spec.attribute)
        if spec.dtype not in (bool, int, float, str):
            errors.append(f"unsupported dtype for {spec.attribute}: {spec.dtype}")
        if spec.default_scope not in ("construction", "initialize", "deconvolution"):
            errors.append(f"invalid default scope for {spec.attribute}: {spec.default_scope}")
        if spec.default is NO_DEFAULT:
            errors.append(f"missing default for {spec.attribute}")
        elif not spec.optional or spec.default not in ("", None):
            if spec.dtype is bool and not isinstance(spec.default, bool):
                errors.append(f"invalid bool default for {spec.attribute}")
            elif spec.dtype is int and (isinstance(spec.default, bool)
                                        or not isinstance(spec.default, Integral)):
                errors.append(f"invalid int default for {spec.attribute}")
            elif spec.dtype is float and (isinstance(spec.default, bool)
                                          or not isinstance(spec.default, Real)):
                errors.append(f"invalid float default for {spec.attribute}")
            elif spec.dtype is str and not isinstance(spec.default, str):
                errors.append(f"invalid string default for {spec.attribute}")
        if spec.persistence_key("text") is None and spec.persistence_key("hdf5") is None:
            errors.append(f"no persistence key for {spec.attribute}")

    for file_format in ("text", "hdf5"):
        try:
            serialized_parameter_index(specs, file_format)
        except ValueError as error:
            errors.append(str(error))
    if errors:
        raise ValueError("Invalid parameter registry: " + "; ".join(errors))


def serialized_parameter_index(specs, file_format):
    """Return canonical and legacy key lookups for one persistence format."""
    if file_format not in ("text", "hdf5"):
        raise ValueError("file_format must be 'text' or 'hdf5'")
    aliases_name = f"{file_format}_aliases"
    index = {}
    for spec in specs:
        keys = (spec.persistence_key(file_format),) + getattr(spec, aliases_name)
        for key in keys:
            if key is None:
                continue
            existing = index.get(key)
            if existing is not None and existing is not spec:
                raise ValueError(
                    f"duplicate {file_format} key {key} for "
                    f"{existing.attribute} and {spec.attribute}")
            index[key] = spec
    return index


def validate_parameter_value(spec, value):
    if value is None:
        if spec.optional:
            return None
        raise ValueError("may not be None")
    if spec.dtype is bool:
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError("must be a boolean")
        return bool(value)
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("must be a number, not a boolean")
    if spec.dtype is int:
        if not isinstance(value, Integral):
            raise ValueError("must be an integer")
        normalized = int(value)
    elif spec.dtype is float:
        if not isinstance(value, Real):
            raise ValueError("must be a number")
        normalized = float(value)
    else:
        if not isinstance(value, spec.dtype):
            raise ValueError(f"must be {spec.dtype.__name__}")
        normalized = value
    if isinstance(normalized, (int, float)) and not np.isfinite(normalized):
        raise ValueError("must be finite")
    if error := spec.bound_error(normalized):
        raise ValueError(error)
    if spec.choices is not None and normalized not in spec.choices:
        raise ValueError(f"must be one of {spec.choices}")
    return normalized


def parse_parameter_value(spec, value, file_format):
    """Convert a serialized scalar, then apply the setting's validation."""
    if isinstance(value, np.ndarray):
        if value.size != 1:
            raise ValueError("expected a single value")
        value = value.item()
    if isinstance(value, bytes):
        value = value.decode("utf-8")
    if spec.optional and (value is None or value == "" or value == "auto"):
        return None
    if spec.dtype is str:
        return validate_parameter_value(spec, value)
    if isinstance(value, str):
        value = value.split(maxsplit=1)[0] if value.strip() else ""
    if spec.dtype is bool:
        if isinstance(value, str):
            value = {"true": 1, "yes": 1, "false": 0, "no": 0}.get(value.lower(), value)
        value = float(value)
        if value not in (0, 1):
            raise ValueError("expected a boolean")
        return bool(value)
    number = float(value)
    if spec.optional and spec.text_unset is not NO_UNSET_VALUE and number == spec.text_unset:
        return None
    if spec.dtype is int:
        if not number.is_integer():
            raise ValueError("expected an integer")
        number = int(number)
    return validate_parameter_value(spec, number)


def validate_im_calibration(proposed, specs):
    mode = validate_parameter_value(specs["twaveflag"], proposed["twaveflag"])
    if mode == 0:
        fields = ("temp", "pressure", "volt", "driftlength", "gasmass", "tnaught")
    elif mode in (1, 2, 3):
        fields = ("tcal1", "tcal2", "edc", "gasmass")
    elif mode == 4:
        fields = ("tcal1", "tcal2", "tcal3", "edc")
    else:
        fields = ("tcal1", "tcal2", "tcal3", "tcal4", "edc")

    def check(name, condition, requirement):
        if not condition:
            raise ValueError(f"{name} {requirement} for twaveflag={mode}")

    for name in fields:
        try:
            validate_parameter_value(specs[name], proposed[name])
        except ValueError as error:
            raise ValueError(f"{name} {error} for twaveflag={mode}") from None

    if mode <= 3:
        check("gasmass", proposed["gasmass"] > 0, "must be positive")
    temp, pressure, volt = (proposed[name] for name in ("temp", "pressure", "volt"))
    if mode == 0:
        check("temp", temp >= -273.15, "must be at or above absolute zero (-273.15 °C)")
        check("pressure", pressure >= 0, "must be nonnegative")
        check("volt", volt >= 0, "must be nonnegative")
        check("driftlength", proposed["driftlength"] > 0, "must be positive (tube length or Agilent beta)")
        return

    # The executable initializes Agilent beta before dispatching by mode.
    if temp == -273.15 or pressure == 0 or volt == 0:
        check("driftlength", proposed["driftlength"] != 0, "must be nonzero when Agilent beta is selected")
    if mode in (1, 2):
        check("tcal1", proposed["tcal1"] != 0, "must be nonzero")
    elif mode == 3:
        check("tcal1", proposed["tcal1"] > 0, "must be positive")
        check("tcal2", proposed["tcal2"] != 0, "must be nonzero")
    else:
        leading = "tcal3" if mode == 4 else "tcal4"
        check(leading, proposed[leading] != 0, "must be nonzero")


def normalize_parameter_updates(values, specs):
    """Validate incoming field names and normalize their values."""
    unknown = set(values) - set(specs)
    if unknown:
        raise ValueError("Unsupported parameters: " + ", ".join(sorted(unknown)))
    normalized = {}
    errors = []
    for name, value in values.items():
        try:
            normalized[name] = validate_parameter_value(specs[name], value)
        except ValueError as error:
            errors.append(f"{name} {error}")
    if errors:
        raise ValueError("; ".join(errors))
    return normalized


def validate_proposed_parameters(proposed, specs, agent_mode):
    """Check cross-field constraints on the complete proposed state."""
    errors = []
    if proposed["startz"] > proposed["endz"]:
        errors.append("startz must be less than or equal to endz")
    if (proposed["minmz"] is not None and proposed["maxmz"] is not None
            and proposed["minmz"] >= proposed["maxmz"]):
        errors.append("minmz must be less than maxmz")
    if abs(proposed["masslb"]) >= abs(proposed["massub"]):
        errors.append("masslb must be less than massub in absolute value")
    if "twaveflag" in proposed:
        if (proposed["mindt"] is not None and proposed["maxdt"] is not None
                and proposed["mindt"] >= proposed["maxdt"]):
            errors.append("mindt must be less than maxdt")
        if proposed["ccslb"] >= proposed["ccsub"]:
            errors.append("ccslb must be less than ccsub")
        try:
            validate_im_calibration(proposed, specs)
        except ValueError as error:
            errors.append(str(error))
    if "CDslope" in proposed and proposed["CDslope"] == 0:
        errors.append("CDslope must be nonzero")
    if agent_mode == "unichrom":
        time_start = proposed["time_start"]
        time_end = proposed["time_end"]
        if time_start is not None and time_end is not None and time_start >= time_end:
            errors.append("time_start must be less than time_end")
    if errors:
        raise ValueError("; ".join(errors))
