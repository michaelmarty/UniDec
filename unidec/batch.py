"""Batch processing of spectra listed in a table, as used by UPP."""

from unidec.engine import UniDec
from unidec.modules.biopolymertools import calc_pep_mass
from unidec.modules.matchtools import (
    UPP_check_peaks,
    calc_pairs,
    dar_calc,
    file_to_df,
    parse_fmoddf,
    parse_global_fixed_mod,
)
from unidec.modules import peakstructure
from unidec.tools import get_unidec_output_path, strip_char_from_string
import functools
import math
import os
import numpy as np
import pandas as pd
import time
import webbrowser
import sys
import re
from UniDecImporter.ImporterFactory import recognized_types

basic_parameters = [
    ["Sample name", True, "The File Name or Path. File extensions are optional."],
    [
        "Data Directory",
        False,
        "The directory of the data files. If you do not specify this, "
        'you will need to put a full path in the "Sample name".',
    ],
    [
        "Start Time",
        False,
        "Deconvolution Setting: The Start Time to Start Extracting "
        "From if Chromatography Data is Used. If not specified, "
        "will assume start with scan 1.",
    ],
    [
        "End Time",
        False,
        "Deconvolution Setting: The End Time to Stop Extracting "
        "From if Chromatography Data is Used. If not specified, "
        "will continue to the last scan. It will sum from Start Time to End Time",
    ],
    [
        "Notes",
        False,
        "Any notes you want to add to the output report. You can include something"
        " like Sample Notes or Experiment Notes to create multiple notes sections.",
    ],
]

config_parameters = [
    [
        "Config Data Norm",
        False,
        "Data Processing Setting: Whether to normalize the data or not. "
        "Should be set as 0 or 1. Default is 1.",
    ],
    [
        "Config Data Subbuff",
        False,
        "Data Processing Setting: The background subtraction buffer width. "
        "Default is 0 for no background subtraction. "
        "A good value to test is 100 for gentle background subtraction and 10 for aggressive. ",
    ],
    [
        "Config Data Binevery",
        False,
        "Data Processing Setting: The Data Bin Size in Number of Data Points",
    ],
    [
        "Config Data Lintype",
        False,
        "Data Processing Setting: The Data Linearization Type. "
        "0=Linear m/z, 1=Linear resolution, 2=Nonlinear (default), "
        "3=Linear Interpolated, 4=Linear Resolution Interpolated, "
        "5=Linear Smart, 6=Linear Resolution Smart.",
    ],
    [
        "Config Data Smoothing",
        False,
        "Data Processing Setting: The Data Smoothing Window Size",
    ],
    ["Config Peak Thres", False, "Deconvolution Setting: The Peak Detection Threshold"],
    [
        "Config Peak Window",
        False,
        "Deconvolution Setting: The Peak Detection Window in Da",
    ],
    [
        "Config Peak Norm",
        False,
        "Deconvolution Setting: The Peak Intensity Normalization mode. 0 is no normalization, "
        "1 is normalization to the max, and 2 is normalization to the sum",
    ],
    ["Config High Mass", False, "Deconvolution Setting: The High Mass Limit in Da"],
    ["Config Low Mass", False, "Deconvolution Setting: The Low Mass Limit in Da"],
    ["Config High m/z", False, "Deconvolution Setting: The High m/z Limit"],
    ["Config Low m/z", False, "Deconvolution Setting: The Low m/z Limit"],
    ["Config High z", False, "Deconvolution Setting: The High Charge Limit"],
    ["Config Low z", False, "Deconvolution Setting: The Low Charge Limit"],
    ["Config Integral Lower", False, "Deconvolution Setting: The Lower Integral Limit"],
    ["Config Integral Upper", False, "Deconvolution Setting: The Upper Integral Limit"],
    [
        "Quant Mode",
        False,
        "Quantification Setting: How to extract intensity from the peaks.  "
        'Unless this is set to "Integral", it will use peak height',
    ],
    [
        "Config Sample Mass Every",
        False,
        "Deconvolution Setting: The Mass Bin Size in Da",
    ],
    [
        "Config m/z Peak FWHM",
        False,
        "Deconvolution Setting: The Peak Width in m/z used for Deconvolution",
    ],
    [
        "Config m/z Peak Shape",
        False,
        "Deconvolution Setting: The peak shape function used for "
        "Deconvolution. 0=gaussian, 1=lorentzian, 2=split G/L",
    ],
    [
        "Config File",
        False,
        "Path to Config File. Will load this file and use the settings. Note,"
        " any settings specified in the batch file will override the config file.",
    ],
    [
        "DoubleDec Kernel File",
        False,
        "Path to DoubleDec Kernel File. If specified, it will load "
        "this file and use DoubleDec. WARNING: Do not use Kernel files "
        "that are also in the list. "
        "If you want to use a kernel file from your list, "
        "first deconvolve it, "
        "then copy the mass.txt (or legacy *_mass.txt) file out to a separate folder. "
        "Then, add that mass file as the path. Otherwise, "
        "you will be overwriting "
        "the kernel each time, which can cause unstable results.",
    ],
    [
        "Config Smash File",
        False,
        "Path to Smash File. If specified, it will load the file and use "
        "the values provided to remove specific m/z ranges. The file "
        "should be a simple text file with two columns, the first "
        "specifying the lower m/z and the second specifying the upper m/z. "
        "All data points between the upper and lower will be zerod. ",
    ],
]

recipe_w = [
    [
        "Tolerance (Da)",
        False,
        "The Tolerance in Da. Default is 50 Da if not specified.",
    ],
    [
        "Variable Mod File",
        False,
        "The File Name or Path of the Variable Mod File. "
        'Can be either Excel or CSV. The file should have "Mass" and "Name" '
        "columns with these exact headers. If not specified,"
        " no modifications will be used. "
        "Note, if a Variable Mod File is provided, it will apply at least one mod "
        "to each complex. In other words, if you only have one line in the file,  "
        "it will act as a global fixed mod (see below) to the whole complex. "
        "If you want an option for unmodified, you need to include a line with "
        'a mass of 0.0 and a name of "Unmodified" or " ". ',
    ],
    [
        "Fixed Mod File",
        False,
        "The File Name or Path of the Fxied Mod File. "
        'Can be either Excel or CSV. The file should have "Mass" and "Name" '
        'columns with these exact headers. Can also have "Number" if a '
        "multiple is used If not specified, no modifications will be used. "
        "Note, it will apply one set of all fixed mods to each sequence. "
        'If you specify, "Seq1+Seq2", it will apply the fixed mods to both sequences.',
    ],
    [
        "Apply Fixed Mods",
        False,
        "A column specifying which sequences should get the fixed mods. "
        'Should have the format of "Seq1 Seq2 Seq3" where Seq1 is the Sequence 1 '
        "column name, etc. Delimiters do not matter. "
        'You can specify "All" to apply mods to all sequences '
        'or "None" to apply to none. '
        "It will assume yes to all if this column is not present. ",
    ],
    [
        "Global Fixed Mod",
        False,
        "A column specifying a global fixed mass shift to apply to all complexes. "
        "Unlike Fixed Mod File, which applies a fixed modification to each sequence, "
        "this is applied only once to each complex. "
        "Also, it is a single float value rather than a file. ",
    ],
    [
        "Disulfides Oxidized",
        False,
        "A column specifying the sequences that should be fully disulfide oxidized. "
        'Should have the format of "Seq1 Seq2 Seq3" where Seq1 is the Sequence 1 '
        "column name, etc. Delimiters do not matter. "
        "It will assume no to all if this column is not present. "
        'You can specify "All" to oxidize all sequences '
        'or "None" to oxidize none. '
        "Will only work if sequences are amino acid codes with C. "
        "It will subtract one H mass for each C.",
    ],
    [
        "PyroGlu",
        False,
        "A column specifying whether to assume pyroglutamate formation. "
        "Can be either True or False. If True, it will subtract the mass of H2O or OH if the first amino acid "
        "is E or Q. If False, it will not. Default is false if not specified.",
    ],
    [
        "Favored Match",
        False,
        "If there are several possible matches within tolerance, which to select. "
        'Default is "Closest" for the closest absolute mass. Also accepts "Incorrect" '
        "to select an incorrect mass within the tolerance even if a correct mass is "
        'closesr. Other keywords like "Ignore" and "Correct" can be used to select '
        "specific types of matches over others.",
    ],
    [
        "Sequence {n}",
        False,
        "The amino acid sequence or mass for the {n} protein or molecule. There can be multiple sequences, "
        "each as their own columns and with unique names. If it can convert to float, it will. "
        "If not, it will assume it is an amino acid sequence with 1 letter codes. "
        "You can in theory use any character or number to define the sequence but + and * are not allowed."
        ,
    ],
    [
        "Correct",
        True,
        "The Correct Pairing. This may be a list of the correct pairs, "
        "listed as Seq1+Seq2, for example. Can also be a single mass value. ",
    ],
    [
        "Ignore",
        False,
        "Known species that can be ignored. This should be similar to the list of correct pairs, "
        "listed as Seq1+Seq2, for example. Can be Seq5 if you want to just ignore Seq5. "
        "Note, mods will also be applied to this. Can be a single mass value as well. ",
    ],
    [
        "Incorrect",
        False,
        "Incorrect Pairings. This can be a list of the incorrect pairs, "
        "listed as Seq2+Seq2, for example. It can also be a single mass value. ",
    ],
    [
        "BsAb (Correct) | LC1 Mispair (Incorrect) | LC2 Mispair (Incorrect)",
        False,
        "This is a special mode for bispecific antibodies. If you specify all of these three columns, "
        "it will calculate the corrected percentages for bispecific antibodies and light chain scrambling. "
        "For more details, see https://pubmed.ncbi.nlm.nih.gov/27610742/. ",
    ],
]

recipe_d = [
    [
        "Protein Mass",
        True,
        "The Protein Mass in either (1) a float in Da, (2) as an amino acid sequence, or "
        "(3) as a string of Seq{n}+Seq{m}, where Seq{n} and Seq{m} are the names of "
        "the columns containing the amino acid sequences or masses of individual species. "
        "See below for more details on the Sequence {n} column. ",
    ],
    ["Drug Mass", True, "The Drug Mass in Da."],
    [
        "Min Drugs",
        False,
        "The minimum number of drug molecules to include in the ADC. Default is 0 if not specified.",
    ],
    ["Max Drugs", True, "The maximum number of drug molecules to include in the ADC."],
    [
        "Tolerance (Da)",
        False,
        "The Tolerance in Da. Default is 50 Da if not specified.",
    ],
    [
        "Fixed Mod File",
        False,
        "The File Name or Path of the Fxied Mod File. "
        'Can be either Excel or CSV. The file should have "Mass" and "Name" '
        'columns with these exact headers. Can also have "Number" if a '
        "multiple is used If not specified, no modifications will be used. "
        "Note, it will apply one set of all fixed mods to each sequence. "
        'If you specify, "Seq1+Seq2", it will apply the fixed mods to both sequences.'
        "If you specify a single amino acid sequence or float mass in the "
        "Protein Mass column, it will apply the fixed mods only once. ",
    ],
    [
        "Apply Fixed Mods",
        False,
        "A column specifying which sequences should get the fixed mods. "
        'Should have the format of "Seq1 Seq2 Seq3" where Seq1 is the Sequence 1 '
        "column name, etc. Delimiters do not matter. "
        'You can specify "All" to apply mods to all sequences '
        'or "None" to apply to none. '
        "It will assume yes to all if this column is not present. ",
    ],
    [
        "Global Fixed Mod",
        False,
        "A column specifying a global fixed mass shift to apply to all complexes. "
        "Unlike Fixed Mod File, which applies a fixed modification to each sequence, "
        "this is applied only once to each complex. "
        "Also, it is a single float value rather than a file. "
        "This will be have identically to the Fixed Mod File "
        "if you specify a single amino acid sequence or mass float in the "
        "Protein Mass column. ",
    ],
    [
        "Sequence {n}",
        False,
        "The amino acid sequence or mass for the {n} protein or molecule. There can be multiple sequences, "
        "each as their own columns and with unique names. If it can convert to float, it will. "
        "If not, it will assume it is an amino acid sequence with 1 letter codes.",
    ],
    [
        "Disulfides Oxidized",
        False,
        "A column specifying the sequences that should be fully disulfide oxidized. "
        'Should have the format of "Seq1 Seq2 Seq3" where Seq1 is the Sequence 1 '
        "column name, etc. It will not work if only the amino acid sequence is given. Delimiters do not matter. "
        "It will assume no to all if this column is not present. "
        'You can specify "All" to oxidize all sequences '
        'or "None" to oxidize none. '
        "Will only work if sequences are amino acid codes with C. "
        "It will subtract one H mass for each C.",
    ],
    [
        "PyroGlu",
        False,
        "A column specifying whether to assume pyroglutamate formation. "
        "Can be either True or False. If True, it will subtract the mass of "
        "H2O or OH if the first amino acid "
        "is E or Q. If False, it will not. Default is false if not specified.",
    ],
]


def find_file(fname, folder, use_converted=True):
    """Find a data file in ``folder``, adding or changing the extension if needed.

    With ``use_converted=True``, any supported file with the same base name can be used, and converted
    files are tried first. Return the path, or ``fname`` unchanged if nothing is found.
    """
    # If use_converted is true, it will look for the converted file first, then the original.
    if use_converted:
        extensions = recognized_types[::-1]
    else:
        extensions = recognized_types

    if use_converted:
        # try to find a converted file first
        fnameroot = os.path.splitext(fname)[0]
        for ext in extensions:
            testpath = os.path.join(folder, fnameroot + ext)
            if os.path.exists(testpath):
                return testpath

    # Tries to find the extension of the file
    extension = os.path.splitext(fname)[1].lower()
    if extension in extensions:
        # If it finds a file extension it recoginzes, it will try to find the file with that extension
        if os.path.exists(os.path.join(folder, fname)):
            # Return the file with the folder
            return os.path.join(folder, fname)
        else:
            # Return the original file name and hope for the best
            return fname
    else:
        # If a file extension is not regonized, it will try to find the file with the extensions it knows
        for ext in extensions:
            testpath = os.path.join(folder, fname + ext)
            if os.path.exists(testpath):
                return testpath
    return fname


def find_kernel_file(kernel_path):
    """Return the mass file to use as a DoubleDec kernel, or None if there is none.

    ``kernel_path`` can be a mass output file or the data file it came from.
    """
    if not os.path.isfile(kernel_path):
        return None
    kernel_name = os.path.basename(kernel_path)

    if kernel_name.split('_')[-1] != "mass.txt":
        # If the filename doesn't end in "_mass.txt", it's not a mass file
        is_mass = False
    else:
        # Otherwise, it might be a mass file. Check if linear
        kernel_dat = np.loadtxt(kernel_path)
        kernel_diff = np.diff(kernel_dat[:, 0])
        is_mass = np.all(kernel_diff == kernel_diff[0])

    if is_mass:
        return kernel_path
    else:
        # If not a mass file, find the mass file
        kernel_path2 = get_unidec_output_path(kernel_path, "mass.txt")

        try:
            with open(kernel_path2, "r") as f:
                return kernel_path2
        except (IOError, FileNotFoundError) as err:
            # print("Please deconvolve the m/z file [" + kernel_name + "] with UniDec first.")
            return None



def check_for_word_in_keys(df, word="Correct"):
    """Return True if any column name contains ``word``."""
    for k in df.keys():
        if word in k:
            return True
    return False


def set_param_from_row(eng, row, dirname=""):
    """Copy the settings in a batch row onto ``eng.config`` and return ``eng``.

    Empty cells are skipped, and values that cannot be read are reported and skipped. ``dirname`` is the
    folder to search for kernel and smash files. ``config_parameters`` lists the columns.
    """
    eng.config.smashflag = 0
    for k in row.keys():
        val = row[k]
        if isinstance(val, (float, int)):
            if math.isnan(val):
                continue
        if isinstance(val, str):
            if val == "nan":
                continue

        if "Config Peak Window" in k:
            try:
                eng.config.peakwindow = float(val)
            except Exception as e:
                print("Error setting peak window", k, val, e)
        if "Config Peak Thres" in k:
            try:
                eng.config.peakthresh = float(val)
            except Exception as e:
                print("Error setting peak threshold", k, val, e)

        if "Config Low Mass" in k:
            try:
                eng.config.masslb = float(val)
            except Exception as e:
                print("Error setting low mass", k, val, e)
        if "Config High Mass" in k:
            try:
                eng.config.massub = float(val)
            except Exception as e:
                print("Error setting high mass", k, val, e)

        if "Config Low m/z" in k or "Config Low mz" in k:
            try:
                eng.config.minmz = float(val)
            except Exception as e:
                print("Error setting low m/z", k, val, e)
        if "Config High m/z" in k or "Config High mz" in k:
            try:
                eng.config.maxmz = float(val)
            except Exception as e:
                print("Error setting high m/z", k, val, e)

        if "Config Low z" in k:
            try:
                eng.config.startz = int(float(val))
            except Exception as e:
                print("Error setting low z", k, val, e)
        if "Config High z" in k:
            try:
                eng.config.endz = int(float(val))
            except Exception as e:
                print("Error setting high z", k, val, e)

        if "Config Sample Mass Every" in k:
            try:
                eng.config.massbins = float(val)
            except Exception as e:
                print("Error setting massbins", k, val, e)

        if "Config m/z Peak FWHM" in k or "Config mz Peak FWHM" in k:
            try:
                eng.config.mzsig = float(val)
            except Exception as e:
                print("Error setting mzsig", k, val, e)

        if "Config m/z Peak Shape" in k or "Config mz Peak Shape" in k:
            try:
                eng.config.psfun = int(float(val))
            except Exception as e:
                print("Error setting psfun", k, val, e)

        if "Config Integral Lower" in k:
            try:
                eng.config.integratelb = float(val)
            except Exception as e:
                print("Error setting integral lower", k, val, e)
                eng.config.integratelb = None

        if "Config Integral Upper" in k:
            try:
                eng.config.integrateub = float(val)
            except Exception as e:
                print("Error setting integral upper", k, val, e)
                eng.config.integrateub = None

        if "Config Data Norm" in k:
            try:
                eng.config.datanorm = int(float(val))
            except Exception as e:
                print("Error setting data norm", k, val, e)

        if "Config Data Subbuff" in k:
            try:
                eng.config.subbuff = int(float(val))
                eng.config.subtype = 2
            except Exception as e:
                print("Error setting data subbuff", k, val, e)

        if "Config Data Binevery" in k:
            try:
                eng.config.mzbins = int(float(val))
            except Exception as e:
                print("Error setting data binevery", k, val, e)

        if "Config Data Lintype" in k:
            try:
                eng.config.linflag = int(float(val))
            except Exception as e:
                print("Error setting data lintype", k, val, e)

        if "Config Data Smoothing" in k:
            try:
                eng.config.smooth = int(float(val))
            except Exception as e:
                print("Error setting data smoothing", k, val, e)

        if "Config Peak Norm" in k:
            try:
                eng.config.peaknorm = int(float(val))
            except Exception as e:
                print("Error setting peak norm", k, val, e)

        if "DoubleDec Kernel File" in k:
            print(val)
            kernel_file = find_kernel_file(val)
            if kernel_file is None:
                kernel_file = find_kernel_file(os.path.join(dirname, val))
            if kernel_file is not None:
                eng.config.kernel = kernel_file
                eng.config.doubledec = True
                print("Using DoubleDec kernel", kernel_file)
            else:
                eng.config.doubledec = False

        if "Config Smash File" in k:
            smash_file = val
            if not os.path.exists(smash_file):
                smash_file = os.path.join(dirname, smash_file)
            if os.path.exists(smash_file):
                eng.config.smashfile = smash_file
                print("Using Smashfile", smash_file)
                eng.config.smashflag = 1
                eng.config.import_smashfile()
            else:
                print("Smash File Not Found", smash_file, val)
                eng.config.smashflag = 0

        # print(eng.config.maxmz, eng.config.minmz, k)
    return eng


def check_for_value(row, key, correcttypetuple):
    """Return True if the row has ``key`` and its value is one of the given types."""
    if key in row:
        if isinstance(row[key], correcttypetuple):
            return True
    return False


def check_for_floatable(row, key):
    """Return True if the row has ``key`` with a value that can be read as a number."""
    try:
        val = float(row[key])
        if math.isnan(val):
            return False
        return True
    except Exception as e:
        return False


def get_time_range(row):
    """Return [start, end] in minutes from a batch row, or None if neither is given or readable."""
    # Look for the time range
    starttime = 0
    endtime = 1e12
    if "Start Time" in row:
        starttime = row["Start Time"]
    if "End Time" in row:
        endtime = row["End Time"]
    if starttime != 0 or endtime != 1e12:
        try:
            starttime = float(starttime)
            endtime = float(endtime)
            time_range = [starttime, endtime]
        except Exception as e:
            print("Error setting time range", starttime, endtime, e)
            time_range = None
    else:
        time_range = None
    return time_range


def set_row_merge(topdf, subdf, indexes):
    """Copy the columns of ``subdf`` into the matching rows of ``topdf``.

    ``topdf`` is changed in place and returned. ``indexes`` lists the rows to copy.
    """
    if subdf.ndim == 1:
        subdf = subdf.to_frame().transpose()

    for index in indexes:
        for k in subdf.keys():
            if k in topdf.keys():
                topdf.loc[index, k] = subdf[k][index]
                pass
            else:
                topdf[k] = subdf[k]
    return topdf


def remove_columns(df, key):
    """Return a copy of ``df`` without the columns whose names contain ``key``."""
    for k in df.keys():
        if key in k:
            df = df.drop(k, axis=1)
            print("Dropping", k)
    return df


def _in_top_dir(method):
    """Run a method from ``top_dir``, so relative paths in the table work, then restore the working directory."""

    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        previous = os.getcwd()
        if os.path.isdir(self.top_dir):
            # Keep the full path, so it still points to the same folder after the directory changes
            self.top_dir = os.path.abspath(self.top_dir)
            os.chdir(self.top_dir)
        try:
            return method(self, *args, **kwargs)
        finally:
            os.chdir(previous)

    return wrapper


class UniDecBatchProcessor(object):
    """Run UniDec on each row of a table, as in the UniDec Processing Pipeline (UPP).

    The lists at the top of this module describe the columns that the table can have.
    """

    def __init__(self, parent=None):
        self.eng = UniDec()
        self.tolerance = 50
        self.data_dir = ""
        self.top_dir = ""
        self.rundf = None
        self.vmodfile = None
        self.fmodfile = None
        self.vmoddf = None
        self.fmoddf = None
        self.autopw = True
        self.correct_pair_mode = False
        self.dar_mode = False
        self.time_range = None
        self.integrate = False
        self.global_html_str = ""
        self.filename = ""
        self.outbase = ""
        self.outfile = ""
        self.global_html_file = "results.html"
        self.parent = parent
        self.runtime = -1
        self.pks = None

    def run_file(
        self, file=None, decon=True, use_converted=True, interactive=False, allpng=False, write_html=True,
            individual_html=True
    ):
        """Load a table from an Excel or CSV file and run every row.

        Results are written next to the file. See ``run_df`` for the options.
        """
        self.filename = file
        self.top_dir = os.path.dirname(file)
        self.rundf = file_to_df(file)

        self.run_df(
            decon=decon,
            use_converted=use_converted,
            interactive=interactive,
            allpng=allpng,
            write_html=write_html,
            individual_html=individual_html
        )

    @_in_top_dir
    def run_df(
        self,
        df=None,
        decon=True,
        use_converted=True,
        interactive=False,
        write_html=True,
        write_xlsx=True,
        write_peaks=True,
        allpng=False,
        individual_html=True
    ):
        """Run every row of a table and return it with the results added.

        Each row needs a "Sample name". A row that fails is reported in "Batch Error", and the rest still
        run. Missing files only print a message. Relative paths start from ``top_dir`` if it is set.

        :param df: Table to run. Defaults to ``rundf``. Result columns may be added to it in place.
        :param decon: Run the deconvolution. If False, load earlier results where they exist.
        :param use_converted: Use converted files and saved data. If False, read the original data again.
        :param interactive: No longer used. Reports always have static figures.
        :param write_html: Write all reports to one ``_report.html`` file.
        :param write_xlsx: Write the table to ``_results.xlsx``.
        :param write_peaks: Write the peaks from all rows to ``_peaks.xlsx``.
        :param allpng: Save all report figures as PNG.
        :param individual_html: List the report of each row in the "Reports" column.
        :return: DataFrame
        """
        self.global_html_str = ""
        self.pks = peakstructure.Peaks()
        # Print the data directory and start the clock
        clockstart = time.perf_counter()
        # Set the Pandas DataFrame
        if df is not None:
            self.rundf = df

        # Set up the lists for the results
        htmlfiles = []
        npeaks = []
        batch_errors = []

        def record_failed_row(stage, error):
            message = f"{stage}: {error}"
            print("Batch row failed:", message)
            htmlfiles.append("")
            npeaks.append(0)
            batch_errors.append(message)

        # Check if the "Correct" column is in the DataFrame to start correct pair mode
        self.correct_pair_mode = check_for_word_in_keys(self.rundf, "Correct")
        # Check for the DAR mode
        self.dar_mode = check_for_word_in_keys(self.rundf, "Max Drugs")
        # if self.correct_pair_mode:
        #    self.rundf = remove_columns(self.rundf, "Height")

        duplicate_paths = self.check_duplicate_filenames(use_converted=use_converted)

        total_n = len(self.rundf)
        # Loop through the DataFrame
        for i, row in self.rundf.iterrows():
            if self.parent is not None:
                self.parent.update_progress(i, total_n)

            self.autopw = True
            self.eng.reset_config()
            path = self.get_file_path(row, use_converted=use_converted)

            if interactive:
                print("Interactive HTML reports are disabled; using static figures.")
                interactive = False

            # Get the time range
            self.time_range = get_time_range(row)

            # If the file exists, open it
            if os.path.exists(path):
                print("Opening:", path)
                if not use_converted:
                    print("Refreshing")
                try:
                    self.eng.open_file(
                        path,
                        time_range=self.time_range,
                        refresh=not use_converted,
                        silent=True,
                    )
                except Exception as err:
                    record_failed_row("open_file", err)
                    continue

                # If the config file is specified, load it
                if "Config File" in row:
                    try:
                        self.eng.load_config(row["Config File"])
                        print("Loaded Config File:", row["Config File"])
                        # If a config file is loaded, it will not use the auto peak width
                        self.autopw = False
                    except Exception as e:
                        print("Error loading config file", row["Config File"], e)

                # Set the deconvolution parameters from the DataFrame
                self.eng = set_param_from_row(self.eng, row, self.data_dir)

                # Check whether to integrate or use peak height
                self.integrate = False
                if "Quant Mode" in row:
                    if row["Quant Mode"] == "Integral":
                        self.integrate = True
                        print("Using Integral Mode")

                # Run the deconvolution or import the prior deconvolution results
                if decon:
                    # If the Config m/z Peak FWHM is specified, do not use the auto peak width
                    if "Config m/z Peak FWHM" in row:
                        self.autopw = not check_for_floatable(
                            row, "Config m/z Peak FWHM"
                        )
                    print("Auto Peak Width", self.autopw)
                    try:
                        self.eng.autorun(auto_peak_width=self.autopw, silent=True)
                    except Exception as err:
                        record_failed_row("autorun", err)
                        continue
                else:
                    try:
                        self.eng.unidec_imports(efficiency=False)
                        self.eng.pick_peaks()
                    except FileNotFoundError:
                        # If the Config m/z Peak FWHM is specified, do not use the auto peak width
                        if "Config m/z Peak FWHM" in row:
                            self.autopw = not check_for_floatable(
                                row, "Config m/z Peak FWHM"
                            )
                        print("Auto Peak Width", self.autopw)
                        try:
                            self.eng.autorun(auto_peak_width=self.autopw, silent=True)
                        except Exception as err:
                            record_failed_row("autorun", err)
                            continue

                # Integrate the peaks
                if self.integrate:
                    try:
                        self.eng.autointegrate()
                    except Exception as err:
                        print("Error in integrating", err)
                        self.integrate = False

                npeaks.append(len(self.eng.pks.peaks))

                results_string = None

                # The First Recipe, correct pair mode
                if self.correct_pair_mode:
                    # Run correct pair mode
                    newrow = self.run_correct_pair(row)

                    # Merge the row back in the df
                    self.rundf = set_row_merge(self.rundf, newrow, [i])

                    # Add the results string
                    if "BsAb Pairing Calculated (%)" in newrow.keys():
                        results_string = "The BsAb Pairing Calculated is: " + str(
                            newrow["BsAb Pairing Calculated (%)"]
                        )

                if self.dar_mode:
                    # Run DAR mode
                    newrow = self.run_dar(row)

                    # Merge the row back in the df
                    self.rundf = set_row_merge(self.rundf, newrow, [i])
                    try:
                        results_string = "The Drug-to-Antibody Ratio (DAR) is: " + str(
                            newrow["DAR"]
                        )
                    except Exception:
                        results_string = None

                ##################
                #
                # Insert your own workflow here
                #
                ###############################

                for c in row.keys():
                    if "Notes" in c and pd.notna(row[c]):
                        notes_string = f"<strong>{c}: </strong>{row[c]}"
                        if results_string is None:
                            results_string = notes_string
                        else:
                            results_string += "<br><br>" + notes_string

                del_columns = ["LowValFWHM", "HighValFWHM"]
                # Generate the HTML report
                if path in duplicate_paths:
                    findex = i
                else:
                    findex = None
                if individual_html or write_html:
                    try:
                        outfile = self.eng.gen_html_report(
                            open_in_browser=False,
                            interactive=interactive,
                            findex=findex,
                            results_string=results_string,
                            del_columns=del_columns,
                            allpng=allpng,
                        )
                    except Exception as err:
                        batch_errors.append(f"gen_html_report: {err}")
                        htmlfiles.append("")
                        print("Batch report failed:", err)
                    else:
                        batch_errors.append("")
                        if individual_html:
                            htmlfiles.append(outfile)
                        else:
                            htmlfiles.append("")
                        if write_html:
                            # Add the HTML report to the global HTML string
                            self.global_html_str += self.eng.html_str
                else:
                    htmlfiles.append("")
                    batch_errors.append("")
                # Add the peaks to the global peaks
                self.pks.merge_in_peaks(self.eng.pks, filename=path, filenumber=i)
            else:
                # When files are not found, print the error and add empty results
                print("File not found:", path)
                htmlfiles.append("")
                npeaks.append(0)
                batch_errors.append("")

        # Write the number of peaks IDed
        self.rundf["NumPeaks"] = npeaks
        self.rundf["Batch Error"] = batch_errors

        if individual_html:
            # Set the HTML file names in the DataFrame
            self.rundf["Reports"] = htmlfiles

        # If the top directory is not set, set it as the directory above the data directory
        if self.top_dir == "" and self.data_dir != "":
            self.top_dir = os.path.dirname(self.data_dir)

        # Get Output File Base Name
        try:
            filebase = os.path.splitext(os.path.basename(self.filename))[0]
            self.outbase = os.path.join(self.top_dir, filebase)
        except Exception:
            self.outbase = os.path.join(self.top_dir, "results")

        if write_xlsx:
            self.write_xlsx()

        if write_html:
            # Write the global HTML string to a file
            self.global_html_file = self.outbase + "_report.html"
            with open(self.global_html_file, "w", encoding="utf-8") as f:
                title_string = "UPP Results " + str(self.filename)
                f.write("<html>")
                f.write("<title>" + title_string + "</title>")
                f.write("<header><h1>" + title_string + "</h1></header>")
                # Remove text between <h1> and </h1> tags
                self.global_html_str = re.sub(r"<h1>.*</h1>", "", self.global_html_str)
                f.write(self.global_html_str)
                f.write("</html>")
            print("Write to: ", self.global_html_file)

        if write_peaks:
            self.write_peaks()

        # Print Run Time
        self.runtime = np.round(time.perf_counter() - clockstart, 1)
        print("Batch Run Time:", self.runtime)
        return self.rundf

    def write_peaks(self, outfile=None):
        """Write the peaks from all rows to an Excel file, by default ``<outbase>_peaks.xlsx``."""
        # Write the peaks to a file
        if outfile is None:
            outfile = self.outbase + "_peaks.xlsx"
        peakdf = self.pks.to_df(type="FullFiles")
        peakdf.to_excel(outfile, index=False)
        print("Write Peaks to: ", outfile)

    def write_xlsx(self, outfile=None):
        """Write the table to an Excel file, by default ``<outbase>_results.xlsx``."""
        # Write the results to an Excel file to the top directory
        if outfile is None:
            self.outfile = self.outbase + "_results.xlsx"
        else:
            self.outfile = outfile
        self.rundf.to_excel(self.outfile, index=False)
        print("Write to: ", self.outfile)
        # print(self.rundf)

    def open_all_html(self):
        """Open the report of each row in the web browser."""
        for i, row in self.rundf.iterrows():
            if os.path.isfile(row["Reports"]):
                webbrowser.open(row["Reports"])

    def open_global_html(self):
        """Open the combined report in the web browser."""
        if os.path.isfile(self.global_html_file):
            webbrowser.open(self.global_html_file)

    @_in_top_dir
    def get_file_path(self, row, use_converted=True):
        """Return the absolute path of the data file for a row.

        Also sets ``data_dir`` from the "Data Directory" column. The file may not exist.
        """
        # Read the file name
        file = strip_char_from_string(str(row["Sample name"]), '"')

        # Look for the data directory
        self.data_dir = ""
        if "Data Directory" in row:
            data_dir = row["Data Directory"]
            # print(data_dir, os.path.isdir(data_dir), os.getcwd())
            if os.path.isdir(str(data_dir)):
                self.data_dir = data_dir
        # Find the file
        outpath = find_file(file, self.data_dir, use_converted)
        # print("File Path:", outpath)
        return os.path.abspath(outpath)

    def check_duplicate_filenames(self, use_converted=True):
        """Return the paths that are used by more than one row."""
        paths = []
        duplicate_paths = []
        for i, row in self.rundf.iterrows():
            path = self.get_file_path(row, use_converted=use_converted)
            paths.append(path)

        upaths = np.unique(paths)
        if len(paths) != len(upaths):
            print("Duplicate Filenames Found:")
            for i, p in enumerate(upaths):
                if paths.count(p) > 1:
                    print(p, paths.count(p))
                    duplicate_paths.append(p)
        return duplicate_paths

    def get_tol(self, row):
        """Set ``tolerance`` from the "Tolerance (Da)" column if it has a number."""
        # Extract the tolerance for peak matching
        if "Tolerance (Da)" in row:
            try:
                self.tolerance = float(row["Tolerance (Da)"])
            except Exception:
                pass

    @_in_top_dir
    def get_mod_files(self, row):
        """Load the variable and fixed modification tables named in a row.

        Sets ``vmoddf`` and ``fmoddf``, which are None if the files are not given or not found.
        """
        self.vmoddf = None
        # Get and read the mod file
        if "Variable Mod File" in row:
            self.vmodfile = row["Variable Mod File"]
            if os.path.isfile(str(self.vmodfile)):
                self.vmoddf = file_to_df(self.vmodfile)
                print("Loaded Variable Mod File: ", self.vmodfile)

        self.fmoddf = None
        # Get and read the mod file
        if "Fixed Mod File" in row:
            self.fmodfile = row["Fixed Mod File"]
            if os.path.isfile(str(self.fmodfile)):
                self.fmoddf = file_to_df(self.fmodfile)
                print("Loaded Fixed Mod File: ", self.fmodfile)

    def run_correct_pair(self, row, pks=None):
        """
        Run Correct Pair workflow on a single row. This is the main function for running Correct Pair on a single pandas row.
        :param row: The row from the rundf to run Correct Pair on.
        :param pks: The peaks to use for Correct Pair. If None, use the peaks from the engine.
        :return: row: The updated row with Correct Pair results.
        """
        if pks is None:
            pks = self.eng.pks
        # Get tolerance
        self.get_tol(row)
        # Get mod files
        self.get_mod_files(row)

        # Match to the correct peaks
        newrow = UPP_check_peaks(
            row,
            pks,
            self.tolerance,
            vmoddf=self.vmoddf,
            fmoddf=self.fmoddf,
            integrate=self.integrate,
        )

        return newrow

    def run_dar(self, row, pks=None):
        """
        Run DAR workflow on a single row. This is the main function for running DAR on a single pandas row.
        :param row: The row from the rundf to run DAR on.
        :param pks: The peaks to use for DAR. If None, use the peaks from the engine.
        :return: row: The updated row with DAR results.
        """
        # Get the peaks
        if pks is None:
            pks = self.eng.pks

        # Extract the tolerance for peak matching
        self.get_tol(row)
        # Get the mod files
        self.get_mod_files(row)

        # Set the Fixed Mod if applicable
        fmod_mass = 0
        if self.fmoddf is not None:
            try:
                fmod_mass, fmod_label = parse_fmoddf(self.fmoddf)
                fmod_mass = float(fmod_mass)
            except Exception:
                print("Error calculating fixed mod mass.", self.fmoddf)
        # Add in the global fixed mod if applicable
        global_fixed_mod = parse_global_fixed_mod(row)
        fmod_mass += global_fixed_mod

        # Read the Protein Mass
        if "Protein Mass" in row:
            try:
                protein_mass = float(row["Protein Mass"])
                protein_mass += fmod_mass
            except Exception:
                try:
                    if "Seq" in row["Protein Mass"]:
                        masses, labels = calc_pairs(
                            row, fmoddf=self.fmoddf, keywords=["Protein Mass"]
                        )
                        protein_mass = masses[0]
                        protein_mass += global_fixed_mod
                    else:
                        protein_mass = calc_pep_mass(row["Protein Mass"])
                        protein_mass += fmod_mass

                except Exception:
                    print(
                        "Error in calculating the protein mass. Please specify Protein Mass in the DataFrame."
                    )
                    return row
        else:
            print(
                "Error: No Protein Mass Specified. Please specify Protein Mass in the DataFrame."
            )
            return row

        # Read the Drug Mass
        if "Drug Mass" in row:
            try:
                drug_mass = float(row["Drug Mass"])
            except Exception:
                print(
                    "Error: Drug Mass is not a number. Please specify Drug Mass in the DataFrame."
                )
                return row
        else:
            print(
                "Error: No Drug Mass Specified. Please specify Drug Mass in the DataFrame."
            )
            return row

        # Read the min and max drugs
        if "Min Drugs" in row:
            try:
                min_drugs = int(float(row["Min Drugs"]))
            except Exception:
                print(
                    "Error: Min Drugs is not an integer. Please specify Min Drugs in the DataFrame. Using 0.",
                    row["Min Drugs"],
                )
                min_drugs = 0
        else:
            min_drugs = 0

        if "Max Drugs" in row:
            try:
                max_drugs = int(float(row["Max Drugs"]))
            except Exception:
                print(
                    "Error: Max Drugs is not an integer. Please specify Max Drugs in the DataFrame.",
                    row["Max Drugs"],
                )
                return row
        else:
            print(
                "Error: No Max Drugs Specified. Please specify Max Drugs in the DataFrame."
            )
            return row

        # Run DAR if it has all the necessary pieces
        if protein_mass > 0 and drug_mass > 0 and min_drugs >= 0 and max_drugs > 0:
            print(
                "Running DAR Calculation. Min Drugs:",
                min_drugs,
                "Max Drugs:",
                max_drugs,
                "Protein Mass:",
                protein_mass,
                "Drug Mass:",
                drug_mass,
            )
            dar_val = dar_calc(
                pks,
                protein_mass,
                drug_mass,
                min_drugs,
                max_drugs,
                self.tolerance,
                integrate=self.integrate,
            )
            row["DAR"] = dar_val
            return row
        else:
            print("Error: DAR Calculation Failed. Please check your parameters.")
            print(
                "Min Drugs:",
                min_drugs,
                "Max Drugs:",
                max_drugs,
                "Protein Mass:",
                protein_mass,
                "Drug Mass:",
                drug_mass,
            )
            return row


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("Usage: python -m unidec.batch <batch.csv or batch.xlsx>")

    batch = UniDecBatchProcessor()
    batch.run_file(sys.argv[1], decon=True, use_converted=True)
    batch.open_all_html()
