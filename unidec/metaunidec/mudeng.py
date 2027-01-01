"""MetaUniDec engine for processing collections of spectra in HDF5 projects."""

import os
import numpy as np

import unidec.tools as ud
from unidec.modules import run_binary
from unidec.modules import dia_ptcr, peakstructure, unidec_enginebase
from unidec.metaunidec.mudstruct import MetaDataSet
import unidec.modules.FileParser as automzml
import time

try:
    from pyimzml.ImzMLWriter import ImzMLWriter
    from unidec.metaunidec.imzml_reader import imzml_to_hdf5
except:
    print("pyimzML not found. Imaging features won't work.")

__author__ = 'Michael.Marty'


def metaunidec_call(config, *args, **kwargs):
    """Run the native engine on an HDF5 file and return its exit code.

    The file is ``config.hdf_file`` unless ``path`` is given. Other positional arguments are passed on as
    they are, and keyword arguments as ``-name value``. The settings are read from the HDF5 file, so
    write them there first.
    """
    if "path" in kwargs:
        path = kwargs["path"]
        del kwargs["path"]
    else:
        path = config.hdf_file
    call = [config.UniDecPath, str(path)]
    if len(args) > 0:
        for arg in args:
            call.append(arg)
    if len(kwargs) > 0:
        for key in list(kwargs.keys()):
            call.append("-" + str(key))
            call.append(kwargs[key])
    tstart = time.perf_counter()
    out = run_binary.exe_call(call)
    tend = time.perf_counter()
    # print(call, out)
    print("Execution Time:", (tend - tstart))
    return out


class MetaUniDec(unidec_enginebase.UniDecEngine):
    """Process a spectrum collection stored in a writable HDF5 project."""

    dia_ptcr_enabled = True

    def __init__(self):
        """
        UniDec Engine

        Consists of three main subclasses: Config, DataContiner, Peaks

        :return: None
        """
        unidec_enginebase.UniDecEngine.__init__(self)
        self.data = MetaDataSet(self)
        self.config.filetype = 1
        self.config.agent_mode = "metaunidec"
        self.config.linflag = 2
        self.config.chromsig = 0.0
        # Merged MetaUniDec outputs do not require per-spectrum charge grids.
        self.config.meta_fast = 1

    def open(self, path, speedy=False):
        """Load configuration and spectra from an HDF5 project for in-place analysis."""
        st = time.perf_counter()
        self.clear()
        if path is None:
            path = self.config.hdf_file
        else:
            self.setup_filenames(path)
        self.config.read_hdf5(path, project=True)
        self.data.import_hdf5(path, speedy=speedy)
        self.update_history()
        print("Opening Time:", time.perf_counter()-st)

    def clear(self):
        """Forget the loaded spectra and peaks. The HDF5 file is not changed."""
        self.data = MetaDataSet(self)
        self.pks = peakstructure.Peaks()

    def setup_filenames(self, path):
        """Set the HDF5 path and create its ``_unidecfiles`` folder for exported files."""
        self.config.hdf_file = path
        self.config.dirname, self.config.filename = os.path.split(path)
        legacy_directory = os.path.join(self.config.dirname, "UniDec_Figures_and_Files")
        legacy_prefix = os.path.splitext(self.config.filename)[0]
        self.legacy_outfname = os.path.join(legacy_directory, legacy_prefix)
        dirnew = os.path.splitext(path)[0] + "_unidecfiles"
        if not os.path.isdir(dirnew):
            os.mkdir(dirnew)
        self.config.udir = dirnew
        self.config.outfname = os.path.join(dirnew, "")
        self.config.default_file_names(s="")

    def find_output_file(self, name):
        """Find a project output without redirecting new writes to the legacy folder."""
        current = self.config.output_file(name)
        if os.path.isfile(current):
            return current
        legacy = self.legacy_outfname + "_" + name
        if os.path.isfile(legacy):
            return legacy
        return None

    def process_data(self):
        """Write settings, preprocess project spectra in place, and reload them.

        Clears picked peaks and records the native exit status in ``out``.
        """
        self.pks.peaks = []
        self.config.write_hdf5()
        self.out = metaunidec_call(self.config, "-proc")
        self.data.import_hdf5()
        self.update_history()

    def run_unidec(self):
        """Deconvolve the open project with the native executable.

        Validates settings before dispatch. When dispatched, updates
        ``out`` with the exit status and reloads the project spectra.
        """
        if not self.check_badness():
            self.pks.peaks = []
            self.config.write_hdf5()
            self.out = metaunidec_call(self.config)
            self.data.import_hdf5()
            self.update_history()

    def ensure_full_outputs(self):
        """Materialize charge-resolved scan outputs without changing the saved fast-mode preference."""
        if self.data.spectra and all(np.size(s.mzgrid) and np.size(s.massgrid) and np.size(s.zdata)
                                     for s in self.data.spectra):
            return 0

        meta_fast = self.config.meta_fast
        try:
            self.config.meta_fast = 0
            self.config.write_hdf5()
            result = metaunidec_call(self.config, "-decon")
            if result == 0:
                self.data.import_hdf5()
        finally:
            self.config.meta_fast = meta_fast
            self.config.write_hdf5()
        if result == 0:
            self.update_history()
        return result

    def make_grids(self):
        """Have the native engine combine the spectra into the shared grids in the HDF5 file."""
        self.out = metaunidec_call(self.config, "-grids")

    def sum_masses(self, refresh=True):
        """Load the combined grids and peaks, first recalculating them if ``refresh`` is True."""
        self.data.import_grids_and_peaks(refresh=refresh)

    def pick_peaks(self, refresh=True):
        """Populate aggregate peaks with per-spectrum extracts.

        With ``refresh=True``, request native grid and peak extraction
        first. Reloads aggregate arrays and writes peak parameter exports.
        """
        if refresh:
            self.config.write_hdf5()
        s = time.perf_counter()
        self.sum_masses(refresh=refresh)

        scores_included = False
        try:
            if len(self.data.peaks[0]) == 3:
                scores_included = True
        except:
            pass

        self.pks = peakstructure.Peaks()
        self.pks.add_peaks(self.data.peaks, massbins=self.config.massbins, scores_included=scores_included)
        self.pks.default_params(cmap=self.config.peakcmap)

        if len(self.pks.peaks) > 0:
            ud.peaks_error_FWHM(self.pks, self.data.massdat)

        self.peaks_error_replicates(self.pks, self.data.spectra, self.config)

        for i, p in enumerate(self.pks.peaks):
            p.extracts = self.data.exgrid[i]

        self.update_history()
        self.export_params()


    def pick_scanpeaks(self):
        """Pick peaks in each spectrum, then merge them into one peak list.

        Updates the HDF5 file, replaces ``pks`` and the extracts, and writes the peak text files.
        """
        self.config.write_hdf5()
        self.out = metaunidec_call(self.config, "-scanpeaks")
        self.data.import_hdf5()
        self.sum_masses()

        combined_peaks = self.combine_scanpeaks()

        self.pks = peakstructure.Peaks()
        self.pks.add_peaks(combined_peaks, massbins=self.config.massbins * 0.1, scores_included=True)
        self.pks.default_params(cmap=self.config.peakcmap)

        self.scanpeaks_extracts()
        ud.peaks_error_FWHM(self.pks, self.data.massdat)
        self.peaks_error_replicates(self.pks, self.data.spectra, self.config)

        self.update_history()
        self.export_params()
        pass

    def filter_peaks(self, minscore=0.4):
        """Keep only peaks with a DScore above ``minscore``.

        Renormalizes the extracts and rewrites the peak text files. If no peaks pass, the list is emptied
        and the files are left alone.
        """
        newpeaks = []
        indexes = []
        for i, p in enumerate(self.pks.peaks):
            if p.dscore > minscore:
                newpeaks.append([p.mass, p.height, p.dscore])
                indexes.append(i)
        newpeaks = np.array(newpeaks)
        indexes = np.array(indexes)
        if len(newpeaks) > 0:
            self.pks = peakstructure.Peaks()
            self.pks.add_peaks(newpeaks, massbins=self.config.massbins, scores_included=True)
            self.pks.default_params(cmap=self.config.peakcmap)

            self.data.exgrid = self.data.exgrid[indexes]
            self.normalize_exgrid()

            ud.peaks_error_FWHM(self.pks, self.data.massdat)
            self.peaks_error_replicates(self.pks, self.data.spectra, self.config)

            self.update_history()
            self.export_params()
        else:
            print("No Peaks Found with Scores Above", minscore)
            self.pks = peakstructure.Peaks()

    def combine_scanpeaks(self):
        """Merge peaks from all spectra that are within two mass bins of each other.

        Masses and scores are averaged by height, and heights are added and then normalized by
        ``config.peaknorm``. Each peak in a spectrum gets the ``index`` of its merged peak. Return an N x 3
        array of mass (Da), height, and score.
        """
        allpeaks = np.array([])
        merged = set()
        window = self.config.massbins * 2
        for s in self.data.spectra:
            for i, p in enumerate(s.peaks):
                if len(allpeaks) > 0:
                    masses = allpeaks[:, 0]
                    adiff = np.abs(masses - p[0])
                    if np.any(adiff < window):
                        index = np.argmin(adiff)
                        previous = allpeaks[index]
                        total_height = previous[1] + p[1]
                        if total_height > 0:
                            previous[0] = (previous[1] * previous[0] + p[1] * p[0]) / total_height
                            previous[2] = (previous[1] * previous[2] + p[1] * p[2]) / total_height
                        previous[1] = total_height
                        merged.add(index)

                    else:
                        index = len(allpeaks)
                        allpeaks = np.append(allpeaks, [p], axis=0)
                else:
                    index = 0
                    allpeaks = np.array([p], dtype=float)
                s.pks.peaks[i].index = index

        for index in merged:
            allpeaks[index, 0] = ud.round_to_nearest(allpeaks[index, 0], self.config.massbins * 0.1)

        if len(allpeaks):
            heights = allpeaks[:, 1]
            if self.config.peaknorm == 1 and np.max(heights) > 0:
                heights /= np.max(heights)
            elif self.config.peaknorm == 2 and np.sum(heights) > 0:
                heights /= np.sum(heights)

        return allpeaks

    def scanpeaks_extracts(self):
        """Rebuild the extracts from the peaks picked in each spectrum.

        Sets ``data.exgrid`` with shape (peaks, spectra), then normalizes it.
        """
        if ud.isempty(self.data.exgrid):
            print("Empty extract grid, running UniDec...")
            self.sum_masses()
            self.out = metaunidec_call(self.config, "-scanpeaks")
            self.data.import_hdf5()
            # Reloading drops the link between each scan peak and its merged peak
            self.combine_scanpeaks()

        self.data.exgrid = np.zeros((len(self.pks.peaks), len(self.data.spectra)))
        for i, p in enumerate(self.pks.peaks):
            for j, s in enumerate(self.data.spectra):
                ints = 0
                for p2 in s.pks.peaks:
                    if p2.index == i:
                        ints += p2.height
                self.data.exgrid[i, j] = ints

        self.normalize_exgrid()

    def normalize_exgrid(self):
        """Normalize the extracts in place, and copy them to the peaks.

        ``config.exnorm`` 1 and 2 scale each spectrum by its maximum or sum, 3 and 4 scale each peak by its
        maximum or sum, and 0 does nothing.
        """
        print(self.config.exnorm)
        if self.config.exnorm == 3:
            for i in range(0, len(self.data.exgrid)):
                if np.amax(self.data.exgrid[i]) != 0:
                    self.data.exgrid[i] /= np.amax(self.data.exgrid[i])

        if self.config.exnorm == 4:
            for i in range(0, len(self.data.exgrid)):
                if np.amax(self.data.exgrid[i]) != 0:
                    self.data.exgrid[i] /= np.sum(self.data.exgrid[i])

        if self.config.exnorm == 1:
            for i in range(0, len(self.data.exgrid[0])):
                if np.amax(self.data.exgrid[:, i]) != 0:
                    self.data.exgrid[:, i] /= np.amax(self.data.exgrid[:, i])

        if self.config.exnorm == 2:
            for i in range(0, len(self.data.exgrid[0])):
                if np.amax(self.data.exgrid[:, i]) != 0:
                    self.data.exgrid[:, i] /= np.sum(self.data.exgrid[:, i])

        for i, p in enumerate(self.pks.peaks):
            p.extracts = self.data.exgrid[i]

    def peaks_heights(self):
        """Collect the height of every charge state of each peak in each spectrum.

        Sets ``mztab`` and ``mztab2`` on the peaks. Needs the full charge-resolved outputs; see
        ``ensure_full_outputs``.
        """
        self.sum_masses()
        for p in self.pks.peaks:
            p.mztab = []
            p.mztab2 = []

        for i, s in enumerate(self.data.spectra):
            data2 = s.data2
            mgrid, zgrid = np.meshgrid(s.data2[:, 0], s.ztab, indexing='ij')
            mzgrid = np.transpose([np.ravel(mgrid), np.ravel(zgrid), s.mzgrid])

            mztab = ud.make_peaks_mztab(mzgrid, self.pks, self.config.adductmass, index=i)

            ud.make_peaks_mztab_spectrum(mzgrid, self.pks, data2, mztab, index=i)
        for p in self.pks.peaks:
            p.mztab = np.array(p.mztab)
            p.mztab2 = np.array(p.mztab2)

    def peaks_eic_integrate(self):
        """Integrate each peak extract over the first variable and write ``peaks_apexes.txt``."""
        xvalues = self.data.var1
        self.pks.extract_integrate(xvalues)
        self.export_peaks_2d_apex()

    def peaks_error_replicates(self, pks, spectra, config):
        """Set ``errorreplicate`` on each peak: the spread of its mass (Da) across the spectra.

        This is the standard deviation, weighted by intensity, of the tallest point within
        ``config.peakwindow`` of the peak in each spectrum.
        """
        peakvals = []
        for x in range(0, len(pks.peaks)):
            peakvals.append([])
        for i, pk in enumerate(pks.peaks):
            ints = []
            for spec in spectra:
                chopdat = ud.datachop(spec.massdat, pk.mass - config.peakwindow, pk.mass + config.peakwindow)
                if len(chopdat) > 0:
                    maxind = np.argmax(chopdat[:, 1])
                    peakvals[i].append(chopdat[maxind, 0])
                    ints.append(chopdat[maxind, 1])
                else:
                    peakvals[i].append(0)
                    ints.append(0)
            try:
                pk.errorreplicate = ud.weighted_std(peakvals[i], ints)
            except Exception as e:
                print("Error in error replicates:", e)

    def export_params(self, e=None):
        """Write the peak list to ``peaks.txt`` and the extracts to ``extracts.txt``.

        ``extracts.txt`` has the first variable in the top row and the peak masses in the first column.
        """
        peakparams = []
        for p in self.pks.peaks:
            peakparams.append([str(p.mass), str(p.height), str(p.area), str(p.label)])
        outfile = self.config.output_file("peaks.txt")
        try:
            np.savetxt(outfile, np.array(peakparams), delimiter=",", fmt="%s")
        except:
            pass

        peakexts = list([np.concatenate(([0], self.data.var1))])
        for p in self.pks.peaks:
            peakexts.append(np.concatenate(([p.mass], p.extracts)))
        outfile = self.config.output_file("extracts.txt")
        np.savetxt(outfile, np.array(peakexts))
        print("Peak info saved to:", outfile)

    def export_3column(self, e=None):
        """Write the mass grid and the peak extracts as tab-separated variable, mass, and intensity.

        The files are ``2D_decon_3col.txt`` and ``extracts_3col_peaks.txt``.
        """
        self.export_2D_decon_3column()
        if len(self.pks.peaks) > 0:
            var1 = self.data.var1
            outlist = []
            for p in self.pks.peaks:
                for i, val in enumerate(p.extracts):
                    outlist.append([var1[i], p.mass, val])
            outfile = self.config.output_file("extracts_3col_peaks.txt")
            np.savetxt(outfile, np.array(outlist), delimiter="\t", header="Var1\tMass\tIntensity", comments='', fmt='%.6f')
            print("3 Column Peak info saved to:", outfile)
        else:
            print("No peaks to export extracts. Try picking peaks first.")

    def export_2D_decon_3column(self, e=None):
        """Write nonzero points of the mass grid to ``2D_decon_3col.txt``.

        The tab-separated columns are the first variable, mass (Da), and intensity.
        """
        if ud.isempty(self.data.massgrid):
            print("No 2D Decon data to export, trying to sum masses first.")
            self.sum_masses(refresh=True)

        tstart = time.perf_counter()
        print(len(self.data.massgrid), "Mass Grid Points")
        self.data.massgrid = np.array(self.data.massgrid)
        print(self.data.massgrid.shape)

        xgrid = self.data.massgrid[:, :, 0]
        zgrid = self.data.massgrid[:, :, 1]

        yvals = self.data.var1
        #ygrid = np.tile(yvals, (xgrid.shape[1], 1)).T
        ygrid = np.array([yvals] * xgrid.shape[1]).T  # Create a 2D grid of y values

        # Add zgrid after ygrid to ensure correct shape
        outgrid = np.dstack([ygrid, xgrid, zgrid])

        outlist = np.ravel(outgrid, order='C')
        outlist = outlist.reshape(-1, 3)

        b1 = outlist[:, 2] > 0  # Remove zero intensity points
        outlist = outlist[b1]

        outfile = self.config.output_file("2D_decon_3col.txt")

        np.savetxt(outfile, outlist, delimiter="\t", header="Var1\tMass\tIntensity", comments='', fmt='%.6f')
        tend = time.perf_counter()
        print(outlist.shape)
        print("3 Column Full Decon Data Saved to:", outfile)
        print("Export Time: %.3gs" % (tend - tstart))
        pass

    def export_spectra(self, e=None):
        """Write each raw spectrum to a text file named for its first variable.

        Spectra that share a value get a number added to the name. Also writes the settings file.
        """
        names = [str(s.var1) for s in self.data.spectra]
        # File names that differ only by case are the same file on Windows
        lowered = [name.lower() for name in names]
        used = set(lowered)
        for i, s in enumerate(self.data.spectra):
            name = names[i]
            if lowered.count(lowered[i]) > 1:
                # Spectra that share a value also get a number, starting from their position
                number = i + 1
                while f"{names[i]}_{number}".lower() in used:
                    number += 1
                name = f"{names[i]}_{number}"
                used.add(name.lower())
            outfile = self.config.output_file(name + ".txt")
            np.savetxt(outfile, s.rawdata)
            print("Writing HDF5 spctrum to text file:", outfile)
            self.config.config_export(self.config.confname)

    def export_peaks_2d_apex(self, e=None):
        """Write the height, score, area, and apex position of each peak to ``peaks_apexes.txt``.

        Run ``peaks_eic_integrate`` to calculate the areas and positions first.
        """
        if len(self.pks.peaks) == 0:
            print("No peaks to export. Try picking peaks first.")
            return
        outfile = self.config.output_file("peaks_apexes.txt")
        outputdata = []
        for i, p in enumerate(self.pks.peaks):
            line = [p.mass, p.height, p.dscore, p.area, p.apexvar1, p.avgvar1]
            outputdata.append(line)
        outputdata = np.array(outputdata)
        print(outputdata)
        np.savetxt(outfile, outputdata, header="Mass\tIntensity\tDScore\tExtracts Area\tApex_Var1\tWAvg_Var1", comments='', fmt='%.2f', delimiter="\t")
        print("Writing peak apexes to text file:", outfile)

    def batch_set_config(self, paths):
        """Write the current settings into each HDF5 file. Print errors and continue."""
        for p in paths:
            try:
                self.config.write_hdf5(p)
                print("Assigned Config to:", p)
            except Exception as e:
                print(e)

    def batch_run_unidec(self, paths):
        """Process and deconvolve each HDF5 file with its own saved settings.

        Return the number of files that failed.
        """
        failed = 0
        for p in paths:
            try:
                tstart = time.perf_counter()
                code = metaunidec_call(self.config, "-all", path=p)
                if code != 0:
                    failed += 1
                    print(f"Failed: {p}: UniDec exited with code {code}")
                else:
                    print("Run:", p, " Time:  %.3gs" % (time.perf_counter() - tstart))
            except Exception as e:
                failed += 1
                print(f"Failed: {p}: {e}")
        return failed

    def batch_extract(self, paths):
        """Open each HDF5 file, pick peaks, and write the peak text files.

        Print errors and continue. The last file stays open.
        """
        for p in paths:
            try:
                print("Extracting:", p)
                self.open(p)
                self.pick_peaks()
            except Exception as e:
                print(e)

    def fit_data(self, fit="sig"):
        """Fit each peak extract against the first variable.

        ``fit`` is "exp" for exponential decay, "lin" for a line, or "sig" for a sigmoid. Saves the
        parameters and curves in the HDF5 file and in text files.
        """
        print("Fitting: ", fit)
        xvals = self.data.var1
        self.data.fitgrid = []
        self.data.fits = []
        for i, y in enumerate(self.data.exgrid):
            if fit == "exp":
                fits, fitdat = ud.exp_fit(xvals, y)
                print("Exp Constant", "Height", "Baseline")
                print(fits)
            elif fit == "lin":
                fits, fitdat = ud.lin_fit(xvals, y)
                print("Slope", "Intercept")
                print(fits)
            elif fit == "sig":
                fits, fitdat = ud.sig_fit(xvals, y)
                print("Midpoint", "Slope", "Height", "Baseline")
                print(fits)
            else:
                print("ERROR: Unsupported fit type")
                break

            self.data.fitgrid.append(fitdat)
            self.data.fits.append(fits)
        self.data.export_fits()

        # Save data output to text
        self.export_fits()

    def export_fits(self, e=None):
        """Write ``fits.txt``, ``fitgrid.txt``, and ``exgrid.txt``.

        These hold the fit parameters, the fitted curves, and the extracts with the first variable on top.
        """
        outfile = self.config.output_file("fits.txt")
        np.savetxt(outfile, np.array(self.data.fits))
        print("Writing Fit to text file:", outfile)

        outfile2 = self.config.output_file("fitgrid.txt")
        np.savetxt(outfile2, np.array(self.data.fitgrid))
        print("Writing Fit Grid to text file:", outfile2)

        outfile3 = self.config.output_file("exgrid.txt")
        # Add xvals to top of exgrid
        exgrid = np.vstack((self.data.var1, self.data.exgrid))
        np.savetxt(outfile3, np.array(exgrid))
        print("Writing Exgrid to text file:", outfile3)

    def import_mzml(self, paths, timestep=1.0, scanstep=None, starttp=None, endtp=None, name=None,
                    startscan=None, endscan=None):
        """
        Convert mzML or Thermo Raw files to HDF5 files.

        By default, each file becomes its own HDF5 file with one spectrum per time or scan step, and files that fail are
        reported and skipped. If starttp or startscan is set, that one window is taken from each file, and all files are
        combined into a single HDF5 file. The path of the last file written is stored in self.outpath.

        :param paths: List of file paths
        :param timestep: Time step in minutes
        :param scanstep: Number of scans to combine. If set, it is used in place of timestep.
        :param starttp: Start of the time window in minutes
        :param endtp: End of the time window in minutes
        :param name: Name of the combined HDF5 file
        :param startscan: First scan of the scan window
        :param endscan: End of the scan window
        :return: None
        """
        errors = []
        self.outpath = None
        if starttp is not None:
            self.outpath = self.parse_multiple_files(paths, starttp=starttp, endtp=endtp, timestep=timestep, name=name)
        elif startscan is not None:
            self.outpath = self.parse_multiple_files(paths, startscan=startscan, endscan=endscan, name=name)
        else:
            for p in paths:
                try:
                    if scanstep is not None:
                        self.outpath = self.parse_file(p, scanstep=scanstep)
                    else:
                        self.outpath = self.parse_file(p, timestep=float(timestep))
                except Exception as e:
                    errors.append(p)
                    print(e)
            if not ud.isempty(errors):
                print("Errors:", errors)

    def should_import_dia_ptcr(self, path):
        """Return True if the file is DIA-PTCR data and this engine handles it."""
        return self.dia_ptcr_enabled and dia_ptcr.is_dia_ptcr(path)

    def parse_file(self, p, timestep=None, scanstep=None):
        """
        Convert one mzML or Thermo Raw file to an HDF5 file. DIA-PTCR files are detected and use their own conversion.

        :param p: Path of the file
        :param timestep: Time step in minutes, used if scanstep is None
        :param scanstep: Number of scans to combine
        :return: Path of the HDF5 file
        """
        dirname = os.path.dirname(p)
        filename = os.path.basename(p)
        print("Parsing File:", p)
        if self.should_import_dia_ptcr(p):
            self.outpath = automzml.extract_dia_ptcr(p)
        elif scanstep is not None:
            self.outpath = automzml.extract_scans(filename, dirname, scanstep, "hdf5")
        else:
            self.outpath = automzml.extract(filename, dirname, timestep, "hdf5")
        return self.outpath

    def parse_multiple_files(self, paths, starttp=None, endtp=None, timestep=1.0, name=None,
                             startscan=None, endscan=None, scanstep=None):
        """Combine one time or scan window from each file into a single HDF5 file.

        Times are in minutes. If ``startscan`` is set, the scan window is used in place of the times. Return
        the HDF5 path, or None if any file holds DIA-PTCR data.
        """
        if any(self.should_import_dia_ptcr(path) for path in paths):
            print("Import DIA-PTCR files as individual RAW projects to group scans by isolation setpoint.")
            return None
        dirs = []
        files = []
        print("Parsing multiple files")
        for p in paths:
            dirs.append(os.path.dirname(p))
            files.append(os.path.basename(p))
        if startscan is not None:
            self.outpath = automzml.extract_scans_multiple_files(files, dirs, startscan, endscan, name)
        else:
            self.outpath = automzml.extract_timepoints(files, dirs, starttp, endtp, timestep, outputname=name)
        return self.outpath

    def csv_reader(self, csvpath):
        """Combine the files listed in a CSV file into a single HDF5 file.

        The first line is skipped and the second has the column names. "File Name" gives the name without
        ".raw" and "Path" gives the folder. Files not found there are looked for next to the CSV file. The
        other columns are saved with each spectrum. Return the HDF5 path, or None if a file is missing.
        """
        # Read the CSV file
        print("Reading CSV: ", csvpath)
        # Paths and filenames can grow when resolved below.
        seq = np.genfromtxt(csvpath, delimiter=",", skip_header=1, dtype=str).astype(object)
        keys = seq[0]
        kdict = {keys[i]: i for i in range(len(keys))}
        seq = seq[1:]

        # Sorting the files
        files = seq[:, kdict["File Name"]]
        dirs = seq[:, kdict["Path"]]
        csvdir = os.path.dirname(csvpath)
        # Adding the ability to check if the CSV input path is wrong
        # If it can't find the file, it tries to look in the local directory
        for i in range(len(seq)):
            f = files[i] + ".raw"
            files[i] = f
            path = os.path.join(dirs[i], f)
            if not os.path.isfile(path):
                path2 = os.path.join(csvdir, f)
                if os.path.isfile(path2):
                    dirs[i] = csvdir
                    print("Found file in local directory")
                else:
                    print("Error: Could not find file: ", path)
                    print("Error: Could not find file: ", path2)
                    print("Aborting. Please check csv file.")
                    return None
        print(files, dirs)
        # Creating the outpath
        outname = os.path.split(csvpath)[1]
        outname = os.path.splitext(outname)[0]
        print(outname)

        # Parse the file over all scans
        print("Parsing Files")
        self.outpath = automzml.extract_scans_multiple_files(files, dirs, startscan=0, endscan=-1, outputname=outname,
                                                             vars=seq, keys=kdict)
        print("Completed Parsing. Saved to", self.outpath)
        return self.outpath

    def write_to_imzML(self, outpath):
        """Write the deconvolved mass spectra to an imzML file.

        Each spectrum needs ``xpos``, ``ypos``, and ``zpos`` attributes. Masses in Da are stored in the m/z
        field.
        """
        print("Writing to imzml:", outpath)
        with ImzMLWriter(outpath) as w:
            for i, s in enumerate(self.data.spectra):
                if len(s.massdat) < 2:
                    mzs = [self.config.masslb, self.config.massub]
                    intensities = [0, 0]
                else:
                    mzs = s.massdat[:, 0]
                    intensities = s.massdat[:, 1]
                x = s.attrs['xpos']
                y = s.attrs['ypos']
                z = s.attrs['zpos']
                coords = (int(x), int(y), int(z))
                print(i, coords)
                w.addSpectrum(mzs, intensities, coords)
        print("Done Writing to imzml:", outpath)

    def imzml_to_hdf5(self, infile, outfile):
        """Convert the imzML file ``infile`` to the HDF5 project ``outfile``."""
        print("Writing imzML file", infile)
        print("to HDF5 file: ", outfile)
        imzml_to_hdf5(infile, outfile)
        print("Done Writing")

    def generate_image(self, peak_index=0):
        """Return an N x 3 array of the two variables and the extract for one peak.

        For imaging data, the variables are the x and y positions.
        """
        p = self.pks.peaks[peak_index]
        ex = p.extracts
        x = np.array(self.data.var1)
        y = np.array(self.data.var2)
        dat = np.transpose([x, y, ex])
        return dat
