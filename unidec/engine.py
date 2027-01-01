"""Main UniDec engine for processing, deconvolution, peak detection, and export."""

# noinspection PyUnresolvedReferences
import os
import time
import shutil
import sys
import getopt
import tempfile
from copy import deepcopy
import zipfile
import io
import numpy as np

from unidec.modules import unidecstructure, peakstructure, MassFitter
import unidec.tools as ud
from unidec.modules import run_binary
import unidec.modules.MassSpecBuilder as MSBuild
from unidec.modules.unidec_enginebase import UniDecEngine
from unidec.modules.plotting import plot1d

__author__ = 'Michael.Marty'


def score_minimum(height, minimum):
    x2 = height
    x1 = height / 2.
    if minimum > x1:
        y = 1 - (minimum - x1) / (x2 - x1)
    else:
        y = 1
    return y


class UniDec(UniDecEngine):
    """Engine for conventional one-dimensional mass spectra.

    Pass ``ignore_args=True`` in Python scripts to skip command-line parsing.
    Open a spectrum before processing. Configuration, arrays, and peak objects
    are available through ``config``, ``data``, and ``pks``, respectively.
    """

    mode_imflag = 0

    def reset_config(self):
        super().reset_config()
        self.config.imflag = self.mode_imflag

    def load_config(self, f_name):
        super().load_config(f_name)
        self.config.imflag = self.mode_imflag

    def __init__(self, *args, **kwargs):
        """
        UniDec Engine

        Consists of three main subclasses: Config, DataContiner, Peaks

        :return: None
        """
        UniDecEngine.__init__(self)
        self.config.imflag = self.mode_imflag
        self.autopeaks = None
        self.peakparams = None
        self.massfit = None
        self.massfitdat = None
        self.errorgrid = None
        self.infile = None
        self.outfile = None
        self.configfile = None
        if kwargs.get("ignore_args"):
            return
        try:
            opts, args = getopt.getopt(sys.argv[1:], "f:o:c:", ["file=", "out=", "config="])
        except getopt.GetoptError as e:
            print("Error in Argv. Likely unknown option: ", sys.argv, e)
            print("Known options: -f, -o, -c")
            return

        for opt, arg in opts:
            if opt in ("-f", "--file"):
                self.infile = arg
                print("Opening File:", self.infile)
            elif opt in ("-o", "--out"):
                self.outfile = arg
                print("Output File:", self.outfile)
            else:
                self.configfile = arg
                print("Config File:", self.configfile)
        if self.infile is None and args:
            maybe_file = args[0]
            ext = os.path.splitext(maybe_file)[1]
            if ext.lower()[1:] in ["mzml", "mzxml", "raw", "hdf5", "txt", "gz", "d"]:
                self.infile = maybe_file
                print("Opening File:", self.infile)
        if self.infile is not None:
            self.open_file(self.infile)
            self.autorun()

    def _load_raw_data(self, importer, time_range=None):
        """Load conventional MS data and return its cache path and contents."""
        self.data.rawdata = importer.get_avg_scan(time_range=time_range)
        if getattr(self, "simple_output", False):
            return self.config.output_file("rawdata.npz"), self.data.rawdata
        return self.config.outfname + "_rawdata.txt", self.data.rawdata

    def _write_raw_cache(self, path, data, source_key, modified_ns=None):
        """Replace the raw snapshot atomically, preserving its age when the spectrum is unchanged."""
        suffix = ".npz" if self.simple_output else ".txt"
        handle = tempfile.NamedTemporaryFile(dir=self.config.udir, suffix=suffix, delete=False)
        temp_path = handle.name
        handle.close()
        try:
            if self.simple_output:
                np.savez_compressed(
                    temp_path,
                    data=np.asarray(data),
                    unidec_rawdata_version=np.array(1),
                    mode=np.array("imms" if self.config.imflag else "ms"),
                    original_file=np.array(self.config.original_file),
                    source_key=np.array(source_key),
                )
            else:
                np.savetxt(temp_path, data)
            if modified_ns is not None:
                os.utime(temp_path, ns=(modified_ns, modified_ns))
            os.replace(temp_path, path)
        finally:
            if os.path.exists(temp_path):
                os.remove(temp_path)

    def _load_managed_raw_cache(self, path):
        """Load a versioned UniDec raw cache and return its original basename."""
        try:
            with np.load(path, allow_pickle=False) as cache:
                if int(cache["unidec_rawdata_version"]) != 1 or str(cache["mode"]) != "ms":
                    return None
                data = np.asarray(cache["data"])
                original_file = str(cache["original_file"])
        except (OSError, ValueError, KeyError, TypeError):
            return None
        if data.ndim != 2 or data.shape[1] < 2 or not np.isfinite(data[:, :2]).all():
            return None
        self.data.rawdata = data
        return original_file

    def _compare_raw_cache(self, path, data, source_key):
        """Return whether the cached spectrum and its source metadata match."""
        try:
            if not self.simple_output:
                same_data = np.array_equal(np.loadtxt(path, ndmin=2), data)
                return same_data, same_data
            with np.load(path, allow_pickle=False) as cache:
                same_data = (
                    int(cache["unidec_rawdata_version"]) == 1
                    and str(cache["mode"]) == ("imms" if self.config.imflag else "ms")
                    and str(cache["original_file"]) == self.config.original_file
                    and np.array_equal(cache["data"], data)
                )
                same_source = "source_key" in cache and str(cache["source_key"]) == source_key
                return same_data, same_source
        except (OSError, ValueError, KeyError, TypeError, EOFError, zipfile.BadZipFile):
            return False, False

    @staticmethod
    def _output_predates_raw(output_path, raw_path):
        try:
            return os.stat(output_path).st_mtime_ns < os.stat(raw_path).st_mtime_ns
        except OSError:
            return False

    def _restore_processed_data(self, refresh=False):
        """Restore cached one-dimensional processed data when available."""
        if os.path.isfile(self.config.infname) and not refresh:
            try:
                self.data.data2 = np.loadtxt(self.config.infname)
                if len(self.data.data2) == 0:
                    raise ValueError("Data array is empty")
                self.config.procflag = 1
                return
            except Exception:
                pass
        self.data.data2 = self.data.rawdata
        self.config.procflag = 0

    def open_file(self, file_name, file_directory=None, time_range=None, refresh=False, load_results=False,
                 isodeceng=None, simple_output=None, *args, **kwargs):
        """Open a spectrum using its format-specific importer.

        Use a full path or pass a filename and its directory separately.
        For scan-based files, pass ``time_range=(start, end)`` in retention-time
        minutes to select the range to average. Selection follows the reader.
        This resets data and peaks and uses a sibling ``_unidecfiles`` directory
        by default. Existing processed data and configuration can be reused
        unless ``refresh=True``. Pass ``load_results=True`` to import native
        results and pick peaks from the working files.

        Returns
        -------
        numpy.ndarray
            The working spectrum in ``data.data2``, with columns for m/z
            and intensity. Contains the imported spectrum when no processed
            spectrum was restored.

        Raises
        ------
        ImportError
            If the imported spectrum is empty. The importer can also raise
            format-specific errors.
        """
        tstart = time.perf_counter()
        self.pks = peakstructure.Peaks()
        previous = self.data.rawdata
        self.data = unidecstructure.DataContainer()
        # Get the directory and file names
        if file_directory is None:
            file_directory = os.path.dirname(file_name)
            file_name = os.path.basename(file_name)

        file_path = os.path.join(file_directory, file_name)

        if not os.path.exists(file_path):
            file_path = file_directory
        managed_cache_original = None
        if os.path.basename(file_path) == "rawdata.npz":
            managed_cache_original = self._load_managed_raw_cache(file_path)

        self.config.filename = file_path
        self.config.dirname = file_directory
        self.config.original_file = managed_cache_original or os.path.basename(file_path)
        if "silent" not in kwargs or not kwargs["silent"]:
            print("Opening File: ", self.config.filename)

        if managed_cache_original is not None and self.outfile is None:
            dirnew = file_directory
            basename = os.path.splitext(managed_cache_original)[0]
        elif self.outfile is None:
            dirnew = os.path.splitext(file_path)[0] + "_unidecfiles"
            basename = os.path.split(os.path.splitext(file_name)[0])[1]
        else:
            splits = os.path.split(self.outfile)
            if splits[0] != '':
                dirnew = os.path.abspath(splits[0])
            else:
                dirnew = os.getcwd()
            basename = splits[1]

        if "clean" in kwargs and kwargs["clean"] and os.path.isdir(dirnew):
            shutil.rmtree(dirnew)

        if not os.path.isdir(dirnew):
            os.mkdir(dirnew)
        self.config.udir = dirnew
        legacy_outfname = os.path.join(self.config.udir, basename)
        short_confname = os.path.join(self.config.udir, "conf.dat")
        legacy_confname = legacy_outfname + "_conf.dat"
        if os.path.isfile(short_confname):
            self.simple_output = True
        elif os.path.isfile(legacy_confname):
            self.simple_output = False
        else:
            self.simple_output = (self.outfile is None if simple_output is None else bool(simple_output))
        if "silent" not in kwargs or not kwargs["silent"]:
            print("Output Directory:", self.config.udir)
        self.config.outfname = (os.path.join(self.config.udir, "") if self.simple_output
                                else legacy_outfname)
        self.config.extension = os.path.splitext(self.config.filename)[1]
        self.config.default_file_names(s="" if self.simple_output else "_")

        curr_importer = None
        source_key = ""
        if managed_cache_original is None:
            source_stat = os.stat(file_path)
            scan_window = None if time_range is None else tuple(
                None if bound is None else float(bound) for bound in time_range
            )
            source_key = repr((source_stat.st_size, source_stat.st_mtime_ns, scan_window))
            # Import vendor readers only when a data file is opened. Their optional
            # dependencies add noticeable overhead to GUI startup.
            from UniDecImporter.ImporterFactory import ImporterFactory
            curr_importer = ImporterFactory.create_importer(self.config.filename)
            if isodeceng is not None:
                isodeceng.reader = curr_importer
            newname, outputdata = self._load_raw_data(curr_importer, time_range=time_range)
        else:
            newname, outputdata = file_path, self.data.rawdata

        if ud.isempty(self.data.rawdata):
            print("Error: Data Array is Empty")
            print("Likely an error with data conversion")
            raise ImportError

        spectrum_changed = False
        if managed_cache_original is None:
            same_data, same_source = self._compare_raw_cache(newname, outputdata, source_key)
            snapshot_age = None
            if not refresh:
                if same_data:
                    snapshot_age = os.stat(newname).st_mtime_ns
                elif time_range is None and not os.path.isfile(newname):
                    # Preserve older projects whose spectrum was processed before raw snapshots were saved.
                    snapshot_age = source_stat.st_mtime_ns
            spectrum_changed = snapshot_age is None
            if refresh or not (same_data and same_source):
                try:
                    self._write_raw_cache(newname, outputdata, source_key, modified_ns=snapshot_age)
                except OSError as error:
                    print("Warning: could not update the raw spectrum cache:", error)

        # A changed raw snapshot is newer than the outputs left by the previous source or window.
        raw_reference = newname if os.path.isfile(newname) else file_path
        stale_input = self._output_predates_raw(self.config.infname, raw_reference)
        self._restore_processed_data(refresh=refresh or spectrum_changed or stale_input)

        # Initialize Config
        # Limits at the ends of the previous spectrum came from its data and removed nothing, so do not keep them
        if not ud.isempty(previous):
            if self.config.minmz == np.amin(previous[:, 0]):
                self.config.minmz = None
            if self.config.maxmz == np.amax(previous[:, 0]):
                self.config.maxmz = None
        if self.configfile is not None:
            self.load_config(self.configfile)
            self.export_config()
        else:
            if os.path.isfile(self.config.confname) and not refresh:
                self.load_config(self.config.confname)
            else:
                self.export_config()

        if curr_importer is not None:
            self.auto_polarity(importer=curr_importer)
        if curr_importer is not None and isodeceng is None:
            curr_importer.close()

        if (load_results and not (refresh or spectrum_changed or stale_input)
                and not self._output_predates_raw(self.config.massdatfile, raw_reference)):
            self.unidec_imports(everything=True)
            self.pick_peaks()

        tend = time.perf_counter()
        if "silent" not in kwargs or not kwargs["silent"]:
            print("Loading Time: %.2gs" % (tend - tstart))

        return self.data.data2

    def raw_process(self, dirname, inflag=False, binsize=1):
        """
        Resolve a vendor directory for conventional MS import.
        :param dirname: .raw directory name
        :param inflag: If True, it will put the output .txt file inside the existing .raw directory. If False, it will
            put the file in the same directory that contains the .raw directory
        :param binsize: Retained for API compatibility; unused for conventional MS.
        :return: self.config.filename, self.config.dirname (name and location of created file)
        """
        self.config.dirname = dirname
        self.config.filename = os.path.split(self.config.dirname)[1]
        print("Opening: ", self.config.filename)
        if os.path.splitext(self.config.filename)[1] == ".zip":
            print("Can't open zip, try Load State.")
            return None, None

        elif os.path.splitext(self.config.filename)[1].lower() == ".d" and self.config.system == "Windows":
            self.config.dirname = os.path.split(self.config.dirname)[0]
            return self.config.filename, self.config.dirname

        elif os.path.splitext(self.config.filename)[1] == ".raw" and self.config.system == "Windows":
            basename = os.path.splitext(self.config.filename)[0]

            newfilename = basename + "_rawdata.txt"

            if inflag:
                newfilepath = os.path.join(self.config.dirname, newfilename)
            else:
                newfilepath = os.path.join(os.path.dirname(self.config.dirname), newfilename)

            if os.path.isfile(newfilepath):
                self.config.filename = newfilename
                print("Data already converted:", newfilename)
            else:
                # Conventional MS vendor directories are opened directly by
                # UniDecImporter, so no IM conversion executable is needed.
                return os.path.basename(dirname), os.path.dirname(dirname)

            return self.config.filename, self.config.dirname

        else:
            print("Error in conversion or file type:", self.config.filename, self.config.dirname)
            return None, None


    def process_data(self, **kwargs):
        """Prepare the opened spectrum for native deconvolution.

        Exports configuration, writes the processed m/z and intensity array
        to the native input file, and stores it in ``data.data2``. Sets
        ``config.procflag`` on success. Pass ``silent=True`` to hide timing.

        Returns
        -------
        int or None
            ``1`` if the configuration check rejects the run, otherwise
            ``None`` on success.
        """
        tstart = time.perf_counter()
        self.export_config()

        if self.config.minmz is None:
            self.config.minmz = float(np.amin(self.data.rawdata[:, 0]))

        if self.config.maxmz is None:
            self.config.maxmz = float(np.amax(self.data.rawdata[:, 0]))
        if self.check_badness() == 1:
            print("Badness found, aborting data prep")
            return 1

        if "centroid" in kwargs and kwargs["centroid"]:
            datatop = self.data.data2
        else:
            datatop = self.data.rawdata

        if self.config.isomode == 1 or self.config.isomode == 3:
            datatop, _ = self.remove_isodists(deepcopy(datatop))

        self.data.data2 = ud.dataprep(datatop, self.config)

        if self.config.isomode == 2 or self.config.isomode == 3:
            self.data.data2, _ = self.remove_isodists(deepcopy(self.data.data2), dropzeros=True)

        if kwargs.get("scramble"):
            self.data.data2[:, 1] = np.abs(
                np.random.normal(0, 100 * np.amax(self.data.data2[:, 1]), len(self.data.data2)))
            self.data.data2[:, 1] /= np.amax(self.data.data2[:, 1])
            print("Added noise to data")

        ud.dataexport(self.data.data2, self.config.infname)

        self.config.procflag = 1
        tend = time.perf_counter()
        if "silent" not in kwargs or not kwargs["silent"]:
            print("Data Prep Time: %.2gs" % (tend - tstart))


    def run_unidec(self, silent=False, efficiency=False):
        """Run the native UniDec executable and import complete outputs.

        Process the opened spectrum first to check preprocessing separately.
        The engine attempts preprocessing if ``config.procflag`` is clear.
        The run exports configuration and clears previous peak and fit data.
        Use ``silent=True`` to suppress routine output and ``efficiency=True``
        to skip importing large outputs such as the fit and charge grids.
        When R-squared is unavailable, ``config.error`` is NaN.

        Returns
        -------
        int
            Zero on success, 51 when an all-zero spectrum wrote blank outputs,
            or another nonzero status on failure. Check ``last_run_diagnostic`` for details.

        Raises
        ------
        ValueError
            If the native process succeeds but the mass output is invalid.
        """
        self.last_run_diagnostic = None
        self.last_run_stderr = ""
        self.config.error = float("nan")
        # Check to make sure everything is in order
        if self.config.procflag == 0:
            print("Need to process data first. Processing...")
            self.process_data()
        if self.check_badness() == 1:
            self.last_run_diagnostic = "Configuration validation failed before launching the native executable."
            print("Badness found, aborting unidec run")
            return 1
        if self.config.doubledec:
            kpath = self.config.materialize_doubledec_kernel()
            try:
                with open(kpath, "r") as f:
                    pass
            except (IOError, FileNotFoundError) as err:
                self.last_run_diagnostic = f"DoubleDec kernel could not be opened: {err}"
                print("Could not open kernel file.\nPlease select a valid kernel file to use DoubleDec")
                return 1
        if self.config.variablepw:
            fwhm = np.asarray(self.data.fwhmlist)
            if fwhm.ndim != 1 or len(fwhm) != len(self.data.data2) or not np.all(np.isfinite(fwhm)) or np.any(fwhm <= 0):
                self.last_run_diagnostic = "Variable peak width requires one finite, positive FWHM value per processed m/z point."
                print("Variable peak width requires one finite, positive FWHM value per processed m/z point.")
                return 1
            ud.dataexport(fwhm, self.config.fwhmfile)
        # Export Config and Call
        self.export_config()
        self.pks = peakstructure.Peaks()
        self.data.massdat = np.array([])
        self.data.massgrid = np.array([])
        self.data.fitdat = np.array([])
        self.data.mzgrid = np.array([])
        tstart = time.perf_counter()

        out = run_binary.unidec_call(self.config, silent=silent)
        self.last_run_diagnostic = getattr(self.config, "last_native_diagnostic", None)
        self.last_run_stderr = getattr(self.config, "last_native_stderr", "")

        tend = time.perf_counter()
        self.config.runtime = (tend - tstart)
        if not silent:
            print("unidec run %.2gs" % self.config.runtime)
        if out in (0, run_binary.UNIDEC_EXIT_NO_SIGNAL):
            self.unidec_imports(efficiency)
            if not silent:
                print("File Name: ", self.config.filename, "R Squared: ", self.config.error)
            return out
        else:
            print("unidec Run Error:", out)
            return out

    def unidec_imports(self, efficiency=False, everything=False):
        """
        Imports files output from the unidec core executable into self.data.
        :param efficiency: If True, it will ignore the larger files to speed up the run.
        :param everything: If True, it will import all files, even the large ones.
        :return: None
        """
        self.config.error = float("nan")
        if everything:
            self.data.data2 = np.loadtxt(self.config.infname)

        # Import Results
        self.pks = peakstructure.Peaks()
        try:
            self.data.massdat = np.loadtxt(self.config.massdatfile)
        except (OSError, ValueError) as error:
            self.data.massdat = np.array([])
            raise ValueError("UniDec mass output must contain at least two columns") from error
        if self.data.massdat.size > 0:
            self.data.massdat = np.atleast_2d(self.data.massdat)
        if self.data.massdat.size == 0 or self.data.massdat.ndim != 2 or self.data.massdat.shape[1] < 2:
            self.data.massdat = np.array([])
            raise ValueError("UniDec mass output must contain at least two columns")

        self.data.ztab = np.arange(self.config.startz, self.config.endz + 1)

        self.config.massdatnormtop = np.amax(self.data.massdat[:, 1])
        if not efficiency:
            try:
                self.data.massgrid = np.fromfile(self.config.massgridfile, dtype=self.config.dtype)
            except Exception:
                pass

            self.data.fitdat = np.fromfile(self.config.fitdatfile, dtype=self.config.dtype)
            try:
                if self.config.aggressiveflag != 0:
                    self.data.baseline = np.fromfile(self.config.output_file("baseline.bin"), dtype=self.config.dtype)
                else:
                    self.data.baseline = np.array([])
            except Exception as e:
                self.data.baseline = np.array([])
                pass

        runstats = ()
        try:
            runstats = np.genfromtxt(self.config.errorfile, dtype="str", ndmin=2)
            if runstats.size == 0 or runstats[0, 0] != "error":
                raise ValueError("missing sum of squared errors")
            sse = float(runstats[0, 2])
            if not np.isfinite(sse) or sse < 0:
                raise ValueError(f"invalid sum of squared errors ({runstats[0, 2]})")
            intensity = self.data.data2[:, 1].astype(float, copy=False)
            sstot = float(np.sum((intensity - np.mean(intensity)) ** 2))
            if not np.isfinite(sstot) or sstot <= 0:
                raise ValueError("processed intensity variance must be finite and positive")
            rsquared = 1 - sse / sstot
            if not np.isfinite(rsquared):
                raise ValueError("non-finite R-squared")
            self.config.error = rsquared
        except (OSError, ValueError, IndexError) as error:
            print(f"Warning: UniDec fit error is unavailable ({error}).")
        if not efficiency:
            # Import Grid
            try:
                self.data.mzgrid = np.fromfile(self.config.mzgridfile, dtype=self.config.dtype)
                xv, yv = np.meshgrid(self.data.ztab, self.data.data2[:, 0])
                xv = np.c_[np.ravel(yv), np.ravel(xv)]
                self.data.mzgrid = np.c_[xv, self.data.mzgrid]
            except Exception as e:
                print("Error: Mismatched dimensions between processed and deconvolved data. ", e)
                self.data.mzgrid = []

        for r in runstats:
            if len(r) >= 3 and r[0] == "avgscore":
                self.config.avgscore = float(r[2])

    def pick_peaks(self, calc_dscore=True):
        """Find peaks in the deconvolved mass distribution.

        When peaks are found, writes the peak list, replaces ``pks``, and
        normalizes peak heights and mass-distribution intensities. Attempts
        to calculate peak quality scores when ``calc_dscore=True``.

        Returns
        -------
        numpy.ndarray
            Detected mass (Da) and height pairs, or an empty array.
        """
        self.export_config()
        # Detect Peaks and Normalize
        peaks = ud.peakdetect(self.data.massdat, self.config)
        if len(peaks) > 0:
            self.setup_peaks(peaks)
            if calc_dscore:
                try:
                    self.dscore()
                except:
                    pass
        else:
            print(f"No peaks detected (mass data shape={np.shape(self.data.massdat)}, "
                  f"peak window={self.config.peakwindow}, threshold={self.config.peakthresh})")
        return peaks

    def setup_peaks(self, peaks):
        """
        Setup Peaks from a list of peaks, mostly by normalizing everything but also generating mztab and error values.
        :param peaks: peaks to setup
        :return: normalization parameter
        """
        norm = 1
        if self.config.peaknorm == 1:
            norm = np.amax(peaks[:, 1]) / 100.
        elif self.config.peaknorm == 2:
            norm = np.sum(peaks[:, 1]) / 100.
        else:
            if self.config.massdatnormtop == 0:
                self.config.massdatnormtop = np.amax(self.data.massdat[:, 1])
            norm = ud.safedivide1(np.amax(peaks[:, 1]), self.config.massdatnormtop)

        if norm == 0:
            norm = 1
            print("Warning: Normalization is 0. Setting to 1.")

        peaks[:, 1] = peaks[:, 1] / norm
        self.data.massdat[:, 1] = self.data.massdat[:, 1] / norm
        self.config.massdatnorm = ud.safedivide1(self.config.massdatnormtop, np.amax(peaks[:, 1]))

        self.pks = peakstructure.Peaks()
        self.pks.add_peaks(peaks, massbins=self.config.massbins)
        self.pks.default_params(cmap=self.config.peakcmap)
        ud.dataexport(peaks, self.config.peaksfile)
        # Generate Intensities of Each Charge State for Each Peak
        try:
            mztab = ud.make_peaks_mztab(self.data.mzgrid, self.pks, self.config.adductmass)
        except Exception:
            mztab = []
            pass
        # Calculate errors for peaks with FWHM
        try:
            ud.peaks_error_FWHM(self.pks, self.data.massdat)
        except Exception as e:
            print(f"Error in FWHM calculation (mass data shape={np.shape(self.data.massdat)}):", e)
        try:
            ud.peaks_error_mean(self.pks, self.data.massgrid, self.data.ztab, self.data.massdat, self.config)
        except Exception as e:
            print("Error in error calculations:", e)
        if self.config.batchflag == 0:
            try:
                ud.make_peaks_mztab_spectrum(self.data.mzgrid, self.pks, self.data.data2, mztab)
                self.export_config()
            except Exception:
                pass

        return norm

    def convolve_peaks(self):
        """
        Convolve peaks with the peak shape and return the individual spectra.
        Return None when native convolution fails.
        """
        if self.config.cdmsflag == 1:
            convdata = ud.makeconvspecies(self.data.data2, self.pks, self.config)
        else:
            # TODO: There's no reason this shouldn't work for CD-MS data, but we'd need to include a write to _grid.bin
            status = run_binary.unidec_call(self.config, conv=True)
            if status != 0:
                self.pks.convolved = False
                print("UniDec peak convolution failed with exit code", status)
                return None

            convdata = np.fromfile(self.config.output_file("conv.bin"), dtype=self.config.dtype)
            xlen = len(self.data.data2)
            try:
                convdata = convdata.reshape((len(self.pks.peaks), xlen))
            except:
                convdata = ud.makeconvspecies(self.data.data2, self.pks, self.config)

            self.pks.composite = np.zeros(xlen)
            for i in range(0, self.pks.plen):
                sd = convdata[i]
                self.pks.peaks[i].stickdat = sd
                self.pks.composite += np.array(sd)
            self.pks.convolved = True
        return np.array(convdata)

    def autorun(self, auto_peak_width=True, silent=False):
        self.process_data(silent=silent)
        if auto_peak_width:
            self.get_auto_peak_width()
        self.run_unidec(silent=silent)
        self.pick_peaks()
        self.autointegrate()
        self.export_params(silent=silent)

    def autocorrelation(self, massdat=None):
        """
        Performs autocorrelation on mass data. Result is stored as self.data.autocorr.
        Picks peaks greater than 0 using peak detection parameters in config file.
        Peaks are stored as a peak structure at self.autopeaks

        :param: massdat Data on which to run autocorrelation. Default is None, in which case self.data.massdat is used.
        :return: float. First peak in autocorrelation.
        """
        if massdat is None:
            massdat = self.data.massdat
        # corr=np.correlate(self.data.massdat[:,1],self.data.massdat[:,1],mode="same")
        self.data.autocorr, cpeaks = ud.autocorr(massdat, self.config)
        self.autopeaks = peakstructure.Peaks()
        self.autopeaks.add_peaks(cpeaks, massbins=self.config.massbins)
        self.autopeaks.default_params()
        print("Autocorrelation:", [p.mass for p in self.autopeaks.peaks])
        return self.autopeaks.peaks[0].mass

    def kendrick_peaks(self, kmass=None, centermode=1):
        """
        Run Kendrick analysis on peaks (self.pks object)
        :param kmass: Kendrick mass. Default is prior kendrick mass if it exists and is >0.
            Otherwise, default is oligomer mass (self.config.molig)
        :param centermode: Set range for normalization 1=(0,1),0=(-0.5,0.5)
        :return: Array of [mass,defect] for each peak in self.pks.
        """
        if kmass is not None:
            self.config.kendrickmass = kmass
        if not self.config.kendrickmass > 0:
            self.config.kendrickmass = self.config.molig
        if self.config.kendrickmass > 0:
            self.pks.get_mass_defects(self.config.kendrickmass, mode=centermode)
            return np.array([[p.mass, p.kendrickdefect] for p in self.pks.peaks])
        else:
            print("Need non-zero Kendrick mass")
            return None

    def kendrick_continuous(self, ref_mass=None, centermode=0, nbins=50, transformmode=0, xaxistype=1):
        """Map mass defects in ``data.massdat`` and write 1D and 2D text exports.

        Uses the configured repeat mass, falling back to the oligomer mass
        when needed. As in ``tools.kendrick_analysis``, centering uses
        rounding (``0``) or flooring (``1``), and the transform sums into
        bins (``0``) or interpolates (``1``). ``xaxistype`` selects fractional
        defects (``0``) or defects in mass units (``1``).

        Returns
        -------
        tuple
            Nominal mass, defect, and intensity grids with one row per
            nominal repeat count and ``nbins`` columns. Returns three
            ``None`` values if no positive repeat mass is available.
        """
        if ref_mass is not None:
            self.config.kendrickmass = ref_mass
        if not self.config.kendrickmass > 0:
            self.config.kendrickmass = self.config.molig
        if self.config.kendrickmass > 0:

            data1, data2, m1grid, m2grid, igrid = ud.kendrick_analysis(self.data.massdat, self.config.kendrickmass,
                                                                       centermode=centermode, nbins=nbins,
                                                                       transformmode=transformmode,
                                                                       xaxistype=xaxistype)
            # Write outputs
            outfile2 = self.config.output_file("2D_Mass_Defects.txt")
            outfile1 = self.config.output_file("1D_Mass_Defects.txt")
            np.savetxt(outfile2, data2)
            np.savetxt(outfile1, data1)
            print("Saved Mass Defects:", outfile2, outfile1)
            return m1grid, m2grid, igrid
        else:
            print("Need non-zero Kendrick mass")
            return None, None, None

    def mass_grid_to_f_grid(self):
        """
        Convert the mass vs charge grid to a mass vs charge offset grid.

        Calculates the charge offset for each (mass,charge) point, creates a new axis of regularly spaced charge
        offsets (oaxis), and the interpolates a new grid of (mass, offset) from oaxis, which is output as outgrid.
        :return: offset axis (N) and flattened offset grid in mass-major order
        """
        mgrid, zgrid = np.meshgrid(self.data.massdat[:, 0], np.array(self.data.ztab), indexing="ij")
        ogrid = ud.get_z_offset(mgrid, zgrid)
        oaxis = np.arange(np.amin(ogrid), np.amax(ogrid), 0.5)
        mgrid2, ogrid2 = np.meshgrid(self.data.massdat[:, 0], oaxis, indexing="ij")
        massgrid = self.data.massgrid.reshape((len(self.data.massdat[:, 0]), len(self.data.ztab)))
        outgrid = ud.mergedata2d(mgrid2, ogrid2, mgrid, ogrid, massgrid)
        outgrid -= np.amin(outgrid)
        outgrid /= np.amax(outgrid)
        return oaxis, outgrid

    def autointegrate(self, ztab=None):
        """
        Perform automatic integration of peaks.

        Automatic bounds use +/- self.config.peakwindow. A configured 0/0 range uses peak height.

        Integral range for each peak is set to peak.integralrange.
        Integral value is set to peak.integral.

        If ztab parameter is set to a list of charge states, it will integrate the mass vs charge grid at each
        individual charge state. Otherwise, this is ignored.
        :param ztab: List of charge states (default = None)
        :return: zarea: P x Z array where P is the number of peaks and Z is the number of charge states.
            Each value of the array is the integral of peak P at charge state Z.
        """
        bounds = self.config.resolved_integration_bounds()
        zarea = []
        for p in self.pks.peaks:
            if bounds is None:
                p.integralrange = []
                p.integral = p.height
                if ztab is None:
                    zarea.append([])
                else:
                    zarea.append(np.asarray(p.mztab)[:, 1].tolist())
                continue
            lb, ub = bounds
            p.integralrange = [p.mass + lb, p.mass + ub]
            p.integral = self.integrate(p.integralrange)[0]
            zlist = []
            if ztab is not None:
                for i in range(0, len(ztab)):
                    integral = self.integrate(p.integralrange,
                                              data=np.reshape(self.data.massgrid, (len(self.data.massdat), len(ztab)))[
                                                   :, i])[0]
                    zlist.append(integral)
            zarea.append(zlist)

        self.normalize_peaks()
        return np.array(zarea)

    def export_params(self, e=None, silent=False):
        """
        Export a number of different parameters about the peaks into different text files.
        :param e: if e is "PostFit", it will output mass fit parameters as well
        :param silent: if True, it will not print the output file names
        :return: None
        """
        if self.pks.plen > 0:
            # Validate the configured integration contract before export fallbacks
            # can substitute heights for unrelated data/shape failures.
            self.config.resolved_integration_bounds()
            # Export Peaks Height by Charge Grid
            mztab = np.array([p.mztab for p in self.pks.peaks])
            ud.dataexport(mztab[:, :, 1], self.config.output_file("chargedata.dat"))
            if not silent:
                print("Exported data to " + self.config.output_file("chargedata.dat"))

            ud.dataexport(mztab[:, :, 0], self.config.output_file("mzpeakdata.dat"))
            if not silent:
                print("Exported data to " + self.config.output_file("mzpeakdata.dat"))

            # Export Peaks Integral by Charge Grid
            if self.config.batchflag == 0:
                try:
                    chargeareas = self.autointegrate(ztab=self.data.ztab)
                    ud.dataexport(chargeareas, self.config.output_file("chargedata_areas.dat"))
                except (IndexError, ValueError, AttributeError, ZeroDivisionError):
                    print("Unable to autointegrate")

            # Get Params
            peaks = np.array([[p.mass, p.height] for p in self.pks.peaks])
            try:
                self.autointegrate()
                areas = [p.integral for p in self.pks.peaks]
            except (IndexError, ValueError, AttributeError, ZeroDivisionError):
                areas = peaks[:, 1]
                print("Failed to integrate. Substituting heights for areas.")

            peakparams = []
            for i in range(0, len(peaks)):
                try:
                    avg = np.average(self.data.ztab, weights=mztab[i, :, 1])
                    std = np.sqrt(np.average((np.array(self.data.ztab) - avg) ** 2, weights=mztab[i, :, 1]))
                except:
                    avg = -1
                    std = -1
                p = self.pks.peaks[i]
                if e == "PostFit":
                    peakparams.append(
                        [peaks[i, 0], self.config.mzsig * avg, avg, std, peaks[i, 1] / np.sum(peaks[:, 1]),
                         self.massfit[i, 1], self.massfit[i, 2] / np.sum(self.massfit[:, 2]),
                         p.centroid, p.errorFWHM, p.errorreplicate, p.dscore])
                else:
                    peakparams.append([peaks[i, 0], self.config.mzsig * avg, avg, std, peaks[i, 1], areas[i],
                                       p.centroid, p.errorFWHM, p.errormean, p.dscore])
            self.peakparams = np.array(peakparams)

            header = "Mass MassStdGuess AvgCharge StdDevCharge Height Area MassCentroid " \
                     "MassFWHM MassErrorBetweenZ DScore"
            if e == "PostFit":
                header = "Mass MassStdGuess AvgCharge StdDevCharge HeightFraction FitFWHM FitAreaFraction " \
                         "MassCentroid MassFWHM MassErrorReplicate DScore"
            outfile = self.config.output_file("peakparam.dat")
            ud.dataexport(self.peakparams, outfile, header)
            if not silent:
                print(header)
                np.set_printoptions(precision=2, formatter={'float': '{: 0.2f}'.format})
                print(self.peakparams)
                np.set_printoptions()
                print("Peak Parameters (Saved To", outfile, ")")
        else:
            print("Pick Peaks First")

            # TODO: Streamline to remove multiple integration steps
            # TODO: Rework params into peakstructure
            # TODO: Better docstring

    def process_mass_data(self):
        """
        Apply the same parameters used to process the data to process the mass distribution. Linearization parameters
        are ignored, but smoothing, baseline subtraction, normalization, and intensity threshold all apply.
        :return: None
        """
        self.pks = peakstructure.Peaks()
        if self.config.smooth > 0:
            self.data.massdat = ud.gsmooth(self.data.massdat, self.config.smooth)
        # Baseline Subtraction
        buff = abs(self.config.subbuff)
        subtype = self.config.subtype
        if subtype == 1 and buff != 0:
            self.data.massdat = ud.datasimpsub(self.data.massdat, buff)
        elif subtype == 2 and buff != 0:
            self.data.massdat = ud.datacompsub(self.data.massdat, buff)
        elif subtype == 0 and buff != 0:
            self.data.massdat[:, 1] = self.data.massdat[:, 1] - np.amin(self.data.massdat[:, 1])
        # Normalization
        self.data.massdat = ud.normalize(self.data.massdat)
        # Intensity Threshold
        self.data.massdat = ud.intensitythresh(self.data.massdat, self.config.intthresh)  # thresh

    def center_of_mass(self, data=None, limits=None):
        """
        Return the center of mass and weighted standard deviation for data within some limits. If data is None,
        self.data.massdat is used. If limits is None, the whole range is used.
        :param data: mass data to determine center of mass
        :param limits: limits to restrict the calculation
        :return: com, std (center of mass, weighted standard deviation)
        """
        if data is None:
            data = self.data.massdat
        if limits is None:
            com = np.average(data[:, 0], weights=data[:, 1])
            std = ud.weighted_std(data[:, 0], data[:, 1])
        else:
            com, std = ud.center_of_mass(data, limits[0], limits[1])
        return com, std

    def fit_all_masses(self):
        """
        Fit all masses to a series of peaks, with initial guesses defined by the peak parameters.
        :return: self.massfitdat, self.massfit (fit to data, fit parameters)
        """
        self.massfitdat, self.massfit = MassFitter.MassFitter(self.data.massdat, self.peakparams,
                                                              self.config.psfun).perform_fit("sort")
        return self.massfitdat, self.massfit

    def get_charge_peaks(self):
        """
        Determines total charge distribution. Imports each charge state as a peak in self.pks.
        Will overwrite mass peaks.
        :return: cpeaks (Z x 2 array of (charge state, intensity))
        """
        if not ud.isempty(self.data.mzgrid):
            dat = self.data.mzgrid
            c = dat[:, 2]
            xlen = len(np.unique(dat[:, 0]))
            ylen = len(np.unique(dat[:, 1]))
            newgrid = np.reshape(c, (xlen, ylen))

            cint = np.sum(newgrid, axis=0)
            if self.config.peaknorm == 1:
                cint = ud.safedivide1(cint, np.amax(cint)) * 100.
            elif self.config.peaknorm == 2:
                cint = ud.safedivide1(cint, np.sum(cint)) * 100.

            cpeaks = np.transpose([self.data.ztab, cint])
            np.savetxt(self.config.output_file("chargepeaks.txt"), cpeaks)
            # com, std = self.center_of_mass(data=cpeaks)
            self.pks = peakstructure.Peaks()
            self.pks.add_peaks(cpeaks, massbins=1)
            self.pks.default_params(self.config.peakcmap)
            for i, p in enumerate(self.pks.peaks):
                p.stickdat = newgrid[:, i]
                p.label = str(int(self.data.ztab[i]))
            return cpeaks
        else:
            print("Error: no m/z grid.")
            return None

    def save_state(self, file_name):
        """Write the current working directory to a ZIP, replacing an existing archive."""
        ud.zip_folder(file_name, directory=self.config.udir)

    def load_state(self, load_path):
        """Restore an engine from a trusted ZIP produced by ``save_state``.

        Extracts working files and writes a reconstructed text spectrum
        alongside the ZIP. Use an isolated directory because files there can
        be overwritten. Imports processed data and results when present.

        Returns
        -------
        bool
            True when restored, or False if no raw spectrum is in the archive.
            Archive and file I/O errors can propagate.
        """
        print("Loading Zip File:", load_path)
        suffix = "_rawdata.txt"
        with zipfile.ZipFile(load_path) as zipf:
            msfile = None
            members = zipf.namelist()
            for file_path in members:
                if os.path.basename(file_path) == "rawdata.npz":
                    msfile = file_path
                    break
                if file_path.endswith(suffix):
                    msfile = file_path
            if msfile is None:
                print("Broken Save File. Unable to find _rawdata")
                return False

            short_cache = os.path.basename(msfile) == "rawdata.npz"
            if short_cache:
                with np.load(io.BytesIO(zipf.read(msfile)), allow_pickle=False) as cache:
                    cached_data = np.asarray(cache["data"])
                    original_file = str(cache["original_file"])
                basename = os.path.splitext(os.path.basename(original_file))[0]
            else:
                basename = os.path.basename(msfile).removesuffix(suffix)

            self.config.dirname = os.path.split(load_path)[0]
            dirnew = os.path.join(self.config.dirname, basename + "_unidecfiles")
            os.makedirs(dirnew, exist_ok=True)
            # Restore the raw snapshot before the processed files that belong to it.
            zipf.extract(msfile, dirnew)
            zipf.extractall(dirnew, (name for name in members if name != msfile))

        # Copy data file from unidecfiles to directory above it
        filename2 = basename + ".txt"
        load_path = os.path.join(self.config.dirname, filename2)
        print("Restored data file:", load_path)
        if short_cache:
            np.savetxt(load_path, cached_data)
        else:
            shutil.copy(os.path.join(dirnew, msfile), load_path)

        # Open File
        self.open_file(filename2, self.config.dirname)

        # Import Processed Data
        if os.path.isfile(self.config.infname):
            self.data.data2 = np.loadtxt(self.config.infname)
            self.config.procflag = 1
        else:
            self.config.procflag = 0

        # Import unidec Results
        if os.path.isfile(self.config.errorfile):
            self.unidec_imports()

        # Import Peaks
        if os.path.isfile(self.config.peaksfile):
            self.pick_peaks()

        return True
        # TODO: Import Matches, others things in state?

    def normalize_peaks(self):
        """
        Noamlize everything in the peaks accoring to the type set in self.config.peaknorm
        0 = No normalization
        1 = Normalize the max value to 1
        2 = Normalize the sum to 1
        :return: None
        """
        if len(self.pks.peaks) == 0:
            print("No Peaks Detected")
            return

        integrals = np.array([p.integral for p in self.pks.peaks])
        heights = np.array([p.height for p in self.pks.peaks])
        # corrints = np.array([p.corrint for p in self.pks.peaks])
        # fitareas = np.array([p.fitarea for p in self.pks.peaks])
        if self.config.peaknorm == 1:
            inorm = np.amax(integrals) / 100.
            hnorm = np.amax(heights) / 100.
            # cnorm = np.amax(corrints) / 100.
            # fnorm = np.amax(fitareas) / 100.
        elif self.config.peaknorm == 2:
            inorm = np.sum(integrals) / 100.
            hnorm = np.sum(heights) / 100.
            # cnorm = np.sum(corrints) / 100.
            # fnorm = np.sum(fitareas) / 100.
        else:
            inorm = 1.
            hnorm = 1.
            # cnorm = 1.
            # fnorm = 1.

        if inorm != 0:
            for p in self.pks.peaks:
                p.integral /= inorm

        if hnorm != 0:
            for p in self.pks.peaks:
                p.height /= hnorm

        # if cnorm != 0:
        #    for p in self.pks.peaks:
        #        p.corrint /= cnorm
        #        p.correrr /= cnorm

        # if fnorm != 0:
        #    for p in self.pks.peaks:
        #        p.fitarea /= fnorm
        #        p.fitareaerr /= fnorm

    def get_zstack(self, xfwhm=1):
        zarr = np.reshape(self.data.massgrid, (len(self.data.massdat), len(self.data.ztab)))
        # zarr = zarr / np.amax(np.sum(zarr, axis=1)) * np.amax(self.data.massdat[:, 1])

        for i, p in enumerate(self.pks.peaks):
            # fwhm = p.errorFWHM
            # if fwhm == 0:
            #    fwhm = self.config.massbins
            # width = fwhm / 2. * xfwhm
            # interval = [p.mass - width, p.mass + width]

            interval = np.abs(np.array(p.intervalFWHM) - p.mass) * xfwhm
            if interval[0] == 0:
                interval[0] = self.config.massbins * xfwhm
            if interval[1] == 0:
                interval[1] = self.config.massbins * xfwhm
            interval = np.array([p.mass - interval[0], p.mass + interval[1]])

            boo1 = self.data.massdat[:, 0] < interval[1]
            boo2 = self.data.massdat[:, 0] > interval[0]
            boo3 = np.all([boo1, boo2], axis=0)
            top = self.data.massdat[boo3]

            stack = [top[:, 0]]
            for j, z in enumerate(self.data.ztab):
                stack.append(zarr[boo3, j])
            p.zstack = np.array(stack)

    def pks_mscore(self, xfwhm=2, power=2):
        self.get_zstack(xfwhm=xfwhm)
        for p in self.pks.peaks:
            m = p.zstack[0]
            ints = p.zstack[1:]  # mzgrid
            msum = np.sum(ints, axis=0)
            zsum = np.sum(ints, axis=1)
            if not np.any(ints):
                p.mdist = np.transpose([m, msum])
                p.zdist = np.transpose([self.data.ztab, zsum])
                p.mscore = 0
                continue
            msum /= np.amax(msum)
            zsum /= np.amax(zsum)
            p.mdist = np.transpose([m, msum])
            # mmax = np.argmax(msum)
            # sumz = np.sum(ints, axis=1)
            # zsum = deepcopy(ints[:, mmax])
            p.zdist = np.transpose([self.data.ztab, zsum])

            rats = []
            weights = []
            for i, z in enumerate(self.data.ztab):
                Y = ints[i]  # mzgrid
                sY = np.sum(Y)
                X = msum * sY / np.sum(msum)  # summed decon
                sX = np.sum(X)
                sae = np.sum(np.abs(Y - X))
                M = 1 - ud.safedivide1(sae, sX)
                rats.append(M)
                weights.append(sY)
            rats = np.array(rats)
            weights = np.array(weights)
            avg = ud.weighted_avg(rats, weights ** power)
            # print("Peak Mass:", p.mass, "Peak Shape Score", avg, p.mscore)
            p.mscore = avg

    def pks_csscore(self, xfwhm=2):
        try:
            if len(self.pks.peaks[0].zstack) < 1:
                self.get_zstack(xfwhm=xfwhm)
        except Exception as e:
            print("Error in z score: Make sure you get peaks first", e)

        for p in self.pks.peaks:
            ints = p.zstack[1:]
            msum = np.sum(ints, axis=0)
            # mmax = np.argmax(msum)
            sumz = np.sum(ints, axis=1)
            # sumz = deepcopy(ints[:, mmax]) # Switch to peak center only
            if not np.any(sumz):
                p.cs_score = 0
                continue
            sumz /= np.amax(sumz)
            # sumz = deepcopy(p.pca_zdist[:, 1])
            # sumz -= np.amin(sumz)
            zm = np.argmax(sumz)

            zs = np.sum(sumz)
            badarea = 0

            index = zm
            low = sumz[zm]
            while index < len(sumz) - 1:
                index += 1
                val = sumz[index]
                if val < low:
                    low = val
                else:
                    badarea += val - low

            index = zm
            low = sumz[zm]
            while index > 0:
                index -= 1
                val = sumz[index]
                if val < low:
                    low = val
                else:
                    badarea += val - low

            p.cs_score = 1 - ud.safedivide1(badarea, zs)
            # print(badarea, zs, p.cs_score)

    def get_mzstack(self, xfwhm=2, fitdat=True):
        zarr = np.reshape(self.data.mzgrid[:, 2], (len(self.data.data2), len(self.data.ztab)))
        # zarr = zarr / np.amax(np.sum(zarr, axis=1)) * np.amax(self.data.data2[:, 1])
        for i, p in enumerate(self.pks.peaks):
            # fwhm = p.errorFWHM
            # if fwhm == 0:
            #    fwhm = self.config.massbins
            # width = fwhm / 2. * xfwhm
            # interval = np.array([p.mass - width, p.mass + width])

            interval = np.abs(np.array(p.intervalFWHM) - p.mass) * xfwhm
            if interval[0] == 0:
                interval[0] = self.config.massbins * xfwhm
            if interval[1] == 0:
                interval[1] = self.config.massbins * xfwhm
            interval = np.array([p.mass - interval[0], p.mass + interval[1]])

            stack = []
            # bvals = []
            intensities = self.data.fitdat if fitdat else self.data.data2[:, 1]
            for j, z in enumerate(self.data.ztab):
                interval2 = (interval + z * self.config.adductmass) / z
                boo1 = self.data.data2[:, 0] <= interval2[1]
                boo2 = self.data.data2[:, 0] >= interval2[0]
                boo3 = np.all([boo1, boo2], axis=0)
                stack.append(np.transpose([self.data.data2[boo3, 0], intensities[boo3], zarr[boo3, j]]))
                # bvals.append(boo3)
            # btot = np.any(bvals, axis=0)
            # fit = self.data.fitdat[btot]
            # top = self.data.data2[btot]
            # sse = np.sum((fit - top[:, 1]) ** 2)
            # denom = np.sum((top[:, 1] - np.mean(top[:, 1])) ** 2)
            # p.rsquared = 1 - ud.safedivide1(sse, denom)
            p.mzstack = np.array(stack, dtype='object')

    def pks_uscore(self, xfwhm=2, power=1, uscore_fitdat=True):
        self.get_mzstack(xfwhm=xfwhm, fitdat=uscore_fitdat)
        for p in self.pks.peaks:
            rats = []
            weights = []
            for i, zval in enumerate(self.data.ztab):
                v = p.mzstack[i]
                X = v[:, 1]  # spectrum
                Y = v[:, 2]  # mzgrid
                if self.config.orbimode == 1:
                    Y = Y * zval
                sx = np.sum(X)
                sy = np.sum(Y)
                # r = 1 - ud.safedivide1(np.abs(sy - sz), sy)
                sae = np.sum(np.abs(X - Y))  # ** 2)
                U = 0 if sx == 0 else 1 - sae / sx
                rats.append(U)
                weights.append(sy)
                # try:
                #    print(sse, r, sz, sy, z[0], z[-1])
                # except:
                # //    print(z)
            rats = np.array(rats)

            weights = np.array(weights)
            avg = ud.weighted_avg(rats, weights ** power)
            # print("Peak Mass:", p.mass, "Uniqueness Score", avg)
            p.uscore = avg

    def pks_fscore(self):
        for p in self.pks.peaks:
            # Tests if the FWHM interval is highly asymetric
            index = ud.nearest(self.data.massdat[:, 0], p.mass)
            height = self.data.massdat[index, 1]

            interval = np.array(p.intervalFWHM)
            diff = np.abs(np.array(p.intervalFWHM) - p.mass)

            p.fscore = 1
            if height == 0:
                p.fscore = 0
                continue
            if p.badFWHM:
                if diff[0] > diff[1]:
                    dcut1 = ud.datachop(self.data.massdat, interval[0] - self.config.massbins, p.mass)
                    lmin = np.amin(dcut1[:, 1])
                    fscore1 = score_minimum(height, lmin)
                    # print("Fscore2", fscore1, lmin, height)
                    p.fscore *= fscore1
                else:
                    dcut2 = ud.datachop(self.data.massdat, p.mass, interval[1] + self.config.massbins)
                    umin = np.amin(dcut2[:, 1])
                    fscore2 = score_minimum(height, umin)
                    # print("Fscore3", fscore2, umin, height)
                    p.fscore *= fscore2

                # diff = np.abs(interval - p.mass)
                # r = ud.safedivide1(diff, fwhm)
                # if np.any(r > thresh):
                #    p.fscore = 1 - (np.amax(r) - thresh) / (1 - thresh)

            # Test if the FWHM dip isn't low enough
            masses = self.pks.masses
            lower = np.all([interval[0] < masses, masses < p.mass], axis=0)
            upper = np.all([p.mass < masses, masses < interval[1]], axis=0)

            if np.any(lower):
                badmasses = masses[lower]
                for m in badmasses:
                    dcut1 = ud.datachop(self.data.massdat, m, p.mass)
                    lmin = np.amin(dcut1[:, 1])
                    fscore1 = score_minimum(height, lmin)
                    # print("Fscore4", fscore1, lmin, height)
                    p.fscore *= fscore1

            if np.any(upper):
                badmasses = masses[upper]
                for m in badmasses:
                    dcut2 = ud.datachop(self.data.massdat, p.mass, m)
                    umin = np.amin(dcut2[:, 1])
                    fscore2 = score_minimum(height, umin)
                    # print("Fscore5", fscore2, umin, height)
                    p.fscore *= fscore2

    '''
    def tscore(self):
        try:
            tscore = 1 - np.sum(np.abs(self.data.fitdat - self.data.data2[:, 1])) / np.sum(self.data.data2[:, 1])
        except Exception as e:
            print("Error in Tscore: ", e)
            tscore = 0
        self.data.tscore = tscore
        return tscore'''

    def dscore(self, xfwhm=2, power=2, uscore_fitdat=True):
        """Update scores for the picked peaks using current deconvolution outputs.

        Each DScore is the product of mass shape, uniqueness, FWHM, and
        charge-distribution scores. UniScore weights each DScore by peak
        height raised to ``power`` and multiplies the weighted mean by fit
        R-squared. ``xfwhm`` scales the scoring window around a peak.
        """
        if len(self.pks.peaks) > 0:
            self.pks_mscore(xfwhm=xfwhm, power=power)
            self.pks_uscore(power=power, xfwhm=xfwhm, uscore_fitdat=uscore_fitdat)
            self.pks_csscore(xfwhm=xfwhm)
            self.pks_fscore()
            # self.tscore()
            dscores = []
            ints = []
            for p in self.pks.peaks:
                scores = np.array([p.mscore, p.uscore, p.fscore, p.cs_score])  # p.rsquared,
                p.dscore = np.prod(scores)
                p.lscore = np.prod(scores[:-1])
                dscores.append(p.dscore)
                ints.append(p.height)
                '''
                print("Mass:", p.mass,
                      "Peak Shape:", round(p.mscore * 100, 2),
                      "Uniqueness:", round(p.uscore * 100, 2),
                      # "Fitting R^2", round(p.rsquared * 100, 2),
                      "Charge:", round(p.cs_score * 100, 2),
                      "FWHM:", round(p.fscore * 100, 2),
                      "Combined:", round(p.dscore * 100, 2))
                # print(p.intervalFWHM)'''
            ints = np.array(ints)
            self.pks.uniscore = ud.weighted_avg(dscores, ints ** power) * self.config.error
            print("R Squared:", self.config.error)
            # print("TScore:", self.data.tscore)
            print("Average Peaks Score (UniScore):", self.pks.uniscore)
        else:
            print("No peaks present")

    def filter_peaks(self, minscore=0.4):
        self.pick_peaks()
        self.dscore()

        newpeaks = []
        for p in self.pks.peaks:
            if p.dscore > minscore:
                newpeaks.append([p.mass, p.height])
        newpeaks = np.array(newpeaks)
        if len(newpeaks) > 0:
            self.setup_peaks(newpeaks)
            self.dscore()
        else:
            print("No Peaks Found with Scores Above", minscore)
            self.pks = peakstructure.Peaks()

    def open_test_spectrum(self, masslist=None, n=1, **kwargs):
        data, ztab = MSBuild.simple_spectrum(masslist, **kwargs)
        testdir = os.path.join(self.config.UniDecDir, "../TestSpectra")
        if not os.path.isdir(testdir):
            os.mkdir(testdir)

        fname = "test_" + str(n) + ".txt"
        np.savetxt(os.path.join(testdir, fname), data)

        self.open_file(fname, testdir, **kwargs)
        self.config.maxmz, self.config.minmz = None, None
        self.data.ztab = ztab
        pass

    def pass_data_in(self, data, n=1, dirname=None, fname=None, **kwargs):
        """Write an m/z and intensity array to text and open it as a spectrum.

        Pass a finite ``(N, 2)`` array with an ascending m/z axis. Use
        ``dirname`` and ``fname`` to choose the file location. The method
        overwrites the input file if it exists and refreshes cached data
        by default. It updates the m/z bounds from the array.
        """
        # Specify the directory for the new file
        # If one is not specified, then use the TestSpectra location
        if dirname is None:
            # Find parent of parent of UniDecDir
            parent = os.path.split(self.config.UniDecDir)[0]
            parent = os.path.split(parent)[0]
            testdir = os.path.join(parent, "TestSpectra")
        else:
            testdir = dirname
        # Create the directory if it doesn't exist
        if not os.path.isdir(testdir):
            os.mkdir(testdir)

        # If the fname is not passed in, create it.
        if fname is None:
            fname = "test_" + str(n) + ".txt"

        # Create the file in the new path
        path = os.path.join(testdir, fname)
        if "silent" in kwargs and not kwargs["silent"]:
            print("Creating file:", path)
        np.savetxt(path, data)

        # The data was just overwritten, so ignore any stale *_conf.dat and cached *_input.dat in the
        # _unidecfiles directory; refresh=True keeps the current config and reprocesses the new data.
        kwargs.setdefault("refresh", True)
        self.open_file(fname, testdir, **kwargs)
        self.config.minmz = float(np.amin(data[:, 0]))
        self.config.maxmz = float(np.amax(data[:, 0]))

    def get_spectrum_peaks(self, threshold=0.05, window=None):
        if window is None:
            window = self.config.mzsig

        peaks = ud.peakdetect(self.data.data2, None, window, threshold)
        self.data.data2 = np.array(peaks)
        ud.dataexport(self.data.data2, self.config.infname)

        print(self.config.dirname)
        return peaks

    def estimate_areas(self):
        gauss_coeff = np.sqrt(np.pi / np.log(2)) / 2
        adjusted_coeff = ((0.5 * gauss_coeff) + (np.pi / 4))
        for p in self.pks.peaks:
            if self.config.psfun == 0:  # Gaussian
                p.estimatedarea = p.height * p.errorFWHM * gauss_coeff
            elif self.config.psfun == 1:  # Lorentzian
                p.estimatedarea = p.height * p.errorFWHM * np.pi / 2
            elif self.config.psfun == 2:  # Split G/L
                p.estimatedarea = p.height * p.errorFWHM * adjusted_coeff

    def make_plot(self, massrange=None, autorange=True, show=True):
        import matplotlib.pyplot as plt

        fig = plt.figure()
        ax1 = plt.subplot(121)
        try:
            plt.plot(self.data.data2[:, 0], self.data.data2[:, 1], color="k")
        except (IndexError, AttributeError):
            plt.plot(self.data.rawdata[:, 0], self.data.rawdata[:, 1], color="k")
        ax2 = plt.subplot(122)
        try:
            plt.plot(self.data.massdat[:, 0], self.data.massdat[:, 1], color="k")
        except (IndexError, AttributeError):
            pass

        if massrange is not None:
            plt.xlim(massrange)
        elif autorange:
            plt.xlim(np.amin(self.pks.masses) - 2000, np.amax(self.pks.masses) + 2000)
        if show:
            plt.show()
        return fig, ax1, ax2

    def label_plot_correct(self, ax, matches):
        for i, match in enumerate(matches):
            p = self.pks.peaks[i]
            m = p.mass
            h = p.height

            if "Correct" in match:
                color = "g"
                ax.text(m, h + 5, match)
            elif match == "":
                color = "y"
            else:
                color = "r"
                ax.text(m, h + 5, match)

            ax.plot(m, h, color=color, marker="o")

    def makeplot1(self, plot=None, intthresh=False, imfit=True, config=None):
        """
        Plot data and fit in self.view.plot1 and optionally in plot1fit
        :param plot: plot to use
        :param intthresh: if True, plot intensity threshold
        :param imfit: if True, plot IM fit
        :param config: config to use, default is self.config
        :return: plot object
        """
        if config is None:
            config = self.config
        if plot is None:
            plot = plot1d.Plot1dBase()

        if self.config.batchflag == 0:
            tstart = time.perf_counter()
            leg = False
            # Honestly, I don't remember what this was supposed to do. Probably something with peak mode.
            try:
                test = float(self.config.reductionpercent)
            except Exception as e:
                self.config.reductionpercent = 0

            if self.config.reductionpercent < 0:
                print("Making Dot Plot")
                data2 = ud.dataprep(self.data.rawdata, self.config, peaks=False, intthresh=False)
                plot.plotrefreshtop(data2[:, 0], data2[:, 1], "Data and UniDec Fit",
                                    "m/z (Th)", "Normalized Intensity", "Data", self.config, nopaint=True)
                plot.plotadddot(self.data.data2[:, 0], self.data.data2[:, 1], 'blue', "o", "Peaks")

                # Add red line if there is a fitdata
                try:
                    if len(self.data.fitdat) > 0 and imfit:
                        plot.plotadddot(self.data.data2[:, 0], self.data.fitdat, 'red', "s", "Fit Data")
                        leg = True
                    pass
                except Exception:
                    pass

            else:
                # Add Processed Data Plot
                plot.plotrefreshtop(self.data.data2[:, 0], self.data.data2[:, 1],
                                    "Data and UniDec Fit",
                                    "m/z (Th)", "Normalized Intensity", "Data", self.config,
                                    nopaint=True)

                # Add red line if there is a threshold
                if self.config.intthresh != 0 and intthresh:
                    plot.plotadd(self.data.data2[:, 0], np.zeros_like(self.data.data2[:, 1]) + self.config.intthresh,
                                 "red", "Noise Threshold")
                    leg = True

                # Add red line for fit
                try:
                    if len(self.data.fitdat) > 0 and imfit:
                        plot.plotadd(self.data.data2[:, 0], self.data.fitdat, 'red', "Fit Data")
                        leg = True
                    pass
                except Exception as e:
                    pass

            # Add baseline if the flag is set
            if self.config.aggressiveflag != 0 and len(self.data.baseline) == len(self.data.data2):
                plot.plotadd(self.data.data2[:, 0], self.data.baseline, 'blue', "Baseline")

            # Add Legend
            if leg:
                plot.add_legend()
            # Repaint
            plot.repaint()
            print("Plot 1: %.2gs" % (time.perf_counter() - tstart))
        return plot

    def remove_isodists(self, data=None, dropzeros=False):
        """
        Find isotope distributions with IsoDec and remove them from the data. The input data are not changed.

        :param data: Data to remove isotope distributions from. Default is None, which uses self.data.data2.
        :param dropzeros: Whether to remove the zeros left in the middle of the data
        :return: Data without the isotope distributions, isotope distributions that were removed
        """
        # st = time.perf_counter()
        if data is None:
            data = self.data.data2
        # data = deepcopy(data)
        # IsoDec is optional for standard UniDec/CDMS workflows. Import it only
        # when isotope-distribution removal is explicitly requested.
        from isodec.runtime import IsoDecRuntime

        isoeng = IsoDecRuntime()
        isoeng.config.matchtol = 25
        isoeng.config.css_thresh = 0.8
        newdata, isodists = isoeng.remove_assigned_peaks(data)
        if dropzeros:
            newdata = ud.remove_middle_zeros(newdata)
        # et = time.perf_counter()
        # print("Remove Isodists: %.2gs" % (et - st))
        return newdata, isodists


if __name__ == "__main__":
    UniDec()
