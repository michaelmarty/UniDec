"""Settings, history, matching, and reports shared by the UniDec engines."""

from unidec.modules import peakstructure
from unidec.modules.plotting import plot1d, plot2d
from unidec._version import __version__
import unidec.modules.unidecstructure as unidecstructure
import unidec.tools as ud
import numpy as np
import os
import time
import webbrowser
from copy import deepcopy
from unidec.modules.html_writer import (
    df_to_html,
    dict_to_html,
    html_close,
    html_open,
    html_pagebreak,
    html_title,
    png_to_html,
    to_html_collapsible,
    to_html_paragraph,
    wrap_to_grid,
)



version = __version__

def copy_config(config):
    """Return an independent copy of the settings."""
    return deepcopy(config)


class UniDecEngine:
    """Shared settings, undo history, peak matching, and reports for the UniDec engines."""

    def __init__(self, *args, **kwargs):
        """
        UniDec Engine Base

        Consists of three main subclasses: Config, DataContiner, Peaks
        
        Establishes some core shared functions

        :return: None
        """


        self.version = version
        if "silent" in kwargs:
            self.silent = kwargs["silent"]
        else:
            self.silent = False
        if not self.silent:
            print("\nUniDec Engine v." + self.version)
        self.config = None
        self.config_history = []
        self.config_count = 0
        self.data = None
        self.pks = None
        self.olg = None
        self.matchcounts = None
        self.altmasses = None
        self.altindexes = None
        self.matchindexes = None
        self.matchlist = None
        self.html_str = ""
        self.initialize()

    def initialize(self):
        """
        Initialize Config, DataContainer, and Peaks
        :return: None
        """
        self.config = unidecstructure.UniDecConfig()
        self.clear_history()
        self.config.initialize_system_paths()
        self.reset_config()
        self.data = unidecstructure.DataContainer()
        self.pks = peakstructure.Peaks()
        self.olg = unidecstructure.OligomerContainer()

    def reset_config(self):
        """
        Resets UniDec config to default. Should not reset paths or filenames.
        :return: None
        """
        self.config.initialize()
        self.update_history()

    def load_config(self, f_name):
        """
        Import UniDec Configuration File
        :param f_name: File name
        :return: None
        """
        if f_name is not None:
            self.config.config_import(f_name)
            self.update_history()
        else:
            print("Load Config Error: No file provided.")

    def export_config(self, f_name=None):
        """
        Export UniDec Configuration File
        :param f_name: File name, Default of None will using config.confname
        :return: None
        """
        self.update_history()
        if f_name is not None:
            self.config.config_export(f_name)
        else:
            self.config.config_export(self.config.confname)

    def save_default(self):
        """
        Saves existing config in default location set at self.config.defaultconfig
        :return: None
        """
        self.config.config_export(self.config.defaultconfig)

    def load_default(self):
        """
        Loads config from default location set at self.config.defaultconfig
        :return: None
        """
        self.config.config_import(self.config.defaultconfig)

    def write_hdf5(self):
        """Save the settings to ``config.hdf_file``. Spectra and results are not written."""
        self.update_history()
        self.config.write_hdf5(self.config.hdf_file)
        # self.data.write_hdf5(self.config.hdf_file)

    def read_hdf5(self):
        """Load the settings from ``config.hdf_file``. Spectra and results are not read."""
        self.config.read_hdf5(self.config.hdf_file)
        self.update_history()
        # self.data.read_hdf5(self.config.hdf_file)

    def update_history(self):
        """Add the settings to the undo history if they have changed. This drops any redo steps."""
        # print "Update"
        try:
            current = self.config_history[self.config_count - 1]
            if self.config_count > 0 and self.config.check_new(current):
                self.config_history = self.config_history[:self.config_count]
                self.config_history.append(copy_config(self.config))
                self.config_count = len(self.config_history)
                # print "Updated History", self.config_count
            elif self.config_count == 0:
                self.clear_history()
                # else:
                # print "No changes"
        except Exception as e:
            self.clear_history()
        # print self.config_count
        pass

    def clear_history(self):
        """Restart the undo history from the current settings."""
        self.config_history = [copy_config(self.config)]
        self.config_count = 1
        pass

    def undo(self):
        """Go back one step in the settings history. Results are not recalculated."""
        if self.config_count > 1:
            self.config_count -= 1
            new = self.config_history[self.config_count - 1]
            old = self.config
            for item in new.__dict__:
                try:
                    old.__dict__[item] = deepcopy(new.__dict__[item])
                except KeyError as e:
                    print(e)
        pass

    def redo(self):
        """Go forward one step in the settings history. Results are not recalculated."""
        # print(self.config_count, len(self.config_history))
        if self.config_count < len(self.config_history):
            self.config_count += 1
            new = self.config_history[self.config_count - 1]
            old = self.config
            for item in new.__dict__:
                try:
                    old.__dict__[item] = deepcopy(new.__dict__[item])
                except KeyError as e:
                    print(e)
        pass

    def get_auto_peak_width(self, set_it=True):
        """Estimate peak width and shape, optionally applying them to the active settings."""
        has_signal = self.data.data2.size and np.any(
            np.isfinite(self.data.data2[:, 1]) & (self.data.data2[:, 1] > 0)
        )
        if not has_signal:
            message = "Automatic peak width requires data with at least one positive finite intensity"
            if set_it:
                raise ValueError(message)
            print(f"Skipping automatic peak width: {message}")
            return
        try:
            fwhm, psfun, mid = ud.auto_peak_width(self.data.data2)
            self.config.automzsig = fwhm
            self.config.autopsfun = psfun
            if set_it:
                self.config.psfun = psfun
                self.config.mzsig = fwhm
            print("Automatic Peak Width:", fwhm)
        except Exception as e:
            print("Failed Automatic Peak Width:", e)
            print(self.data.data2)

    def check_badness(self):
        """
        Check for problematic variables, such as upper bounds less than lower bounds, and print a warning if found.

        :return: Badness value from self.config.check_badness
        """
        badness, warning = self.config.check_badness()
        if warning != "":
            print(warning)
        self.check_isomode()
        return badness

    def check_isomode(self):
        """Return True and print a warning if isotope mode is on."""
        if self.config.isotopemode != 0:
            print("\nIsotope mode is on!!! If you are seeing errors, try turning this off.\n")
            return True
        else:
            return False

    def auto_polarity(self, importer):
        """Set the polarity from the importer, and the sign of the adduct mass to match.

        Uses positive mode if ``importer`` is None.
        """
        if importer is not None:
            self.config.polarity = importer.polarity
        else:
            self.config.polarity = "Positive"
        if self.config.polarity == "Positive":
            self.config.adductmass = np.abs(self.config.adductmass)
            print("Adduct Mass:", self.config.adductmass)
        elif self.config.polarity == "Negative":
            self.config.adductmass = -1 * np.abs(self.config.adductmass)
            print("Adduct Mass:", self.config.adductmass)

    def linear_regression_peaks(self):
        """Fit the peak masses against their number of repeat units.

        The starting repeat mass is ``config.molig`` in Da. Peaks are weighted by height squared, ignored
        peaks are skipped, and the fit is repeated without peaks that miss it by more than 10% of
        ``config.molig``.

        Return [slope, intercept] in Da and R squared, or [0, 0] and 0 if a fit is not possible. The
        intercept can be off by a multiple of the repeat mass, because only the difference in repeats
        between peaks is known.
        """
        print("Starting Linear Regression using a repeating mass of:", self.config.molig)
        fit = [0, 0]
        rsquared = 0
        if self.config.molig != 0:
            y = []
            z = []
            for p in self.pks.peaks:
                if p.ignore == 0:
                    y.append(p.mass)
                    z.append(p.height)

            if not y:
                print("No included peaks for linear regression")
                return fit, rsquared

            y = np.array(y)
            z = np.array(z)
            x = ud.count_repeats(y, z, self.config.molig)
            if np.unique(x[z != 0]).size < 2:
                print("Linear regression needs at least two peaks with different numbers of repeats")
                return fit, rsquared

            fit = np.polyfit(x, y, 1, w=z ** 2)
            slope = fit[0]
            intercept = fit[1]

            fitdat = x * slope + intercept

            sse = np.sum((fitdat - y) ** 2)
            denom = np.sum((y - np.mean(y)) ** 2)
            rsquared = 1 - ud.safedivide1(sse, denom)

            print("Slope:", fit[0], "Intercept:", fit[1], "R-Squared:", rsquared)

            residuals = np.abs(fitdat - y)
            cutoff = self.config.molig * 0.1
            inliers = residuals <= cutoff
            if not np.all(inliers) and np.unique(x[inliers & (z != 0)]).size >= 2:
                print("Removing outliers with residuals greater than:", cutoff)
                print(residuals)
                inlier_masses = y[inliers]
                fit = np.polyfit(x[inliers], inlier_masses, 1, w=z[inliers] ** 2)
                fitdat = np.polyval(fit, x[inliers])
                sse = np.sum((fitdat - inlier_masses) ** 2)
                denom = np.sum((inlier_masses - np.mean(inlier_masses)) ** 2)
                rsquared = 1 - ud.safedivide1(sse, denom)
                print("New Slope:", fit[0], "New Intercept:", fit[1], "R-Squared:", rsquared)

        else:
            print("Need to set the mass difference/mass of oligomer")
        return fit, rsquared

    def integrate(self, limits, data=None):
        """
        Integrate data with the trapezoid rule between limits[0] and limits[1]
        :param limits: [min,max] list of lower and upper bounds on integration
        :param data: N x 2 array of data (mass, intensity)
            If data is None (default), self.data.massdat is used.
        :return: the integral, and the N x 2 data inside the limits
        """
        if data is None:
            massdat = self.data.massdat
        else:
            massdat = np.transpose([self.data.massdat[:, 0], data])
        integral, intdat = ud.integrate(massdat, limits[0], limits[1])
        return integral, intdat

    def polydispersity_index(self, e=None):
        """Print the polydispersity index (Mw / Mn) of the deconvolved mass spectrum."""
        pdi = ud.polydispersity_index(self.data.massdat)
        print(pdi)

    def oxidation_analysis(self, e=None):
        """Measure zero to three oxidations on the tallest peak.

        Integrates at steps of 16 Da with the integration limits in the settings, or uses the intensity at
        each mass if there are none. Return five values: the four signals relative to the largest, then the
        average number of oxidations.
        """
        data = self.data.massdat
        bounds = self.config.resolved_integration_bounds()

        pdata = []
        for p in self.pks.peaks:
            if p.ignore == 0:
                pdata.append([p.mass, p.height])
        pdata = np.array(pdata)
        maxindex = np.argmax(pdata[:, 1])
        maxmass = pdata[maxindex][0]
        nox = np.arange(0, 4)
        oxmasses = maxmass + nox * 16
        areas = []
        for i, m in enumerate(oxmasses):
            if bounds is None:
                low = high = m
                area = ud.data_extract(data, m, extract_method=0)
            else:
                low = m + bounds[0]
                high = m + bounds[1]
                area, intdat = ud.integrate(data, low, high)  # Peak Area
            # area = ud.data_extract(data, (high+low)/2., window=(high-low)/2., extract_method=1) # Peak Height
            areas.append(area)
            print("Peak:", m, "Number of Oxidations:", nox[i], "Range:", low, "to", high, "Local Max:", area)
        areas = np.array(areas, dtype=float)
        areas /= np.amax(areas)
        print("Relative Heights:", areas)

        totox = np.sum(nox * areas) / np.sum(areas)
        print("Total Oxidations:", totox)

        return np.append(areas, totox)

    def load_ofile(self, file=None):
        """Load the oligomer list from ``file``, or from ``config.ofile`` by default."""
        if file is None:
            file = self.config.ofile

        if os.path.isfile(file):
            self.config.oligomerlist = unidecstructure.ofile_reader(file)
        else:
            print("Ofile Not Found: ", file)

    def make_oligomers(self, isolated=False, oligomerlist=None, minsites=None, maxsites=None):
        """Calculate the candidate masses from the oligomer list.

        With ``isolated=True``, oligomers are not combined with each other. ``minsites`` and ``maxsites``
        limit the total number of units beyond the minimum counts in the list.
        """
        if oligomerlist is None:
            oligomerlist = self.config.oligomerlist
        self.olg.make_oligomers(isolated=isolated, oligomerlist=oligomerlist, minsites=minsites, maxsites=maxsites)

    def match(self, tolerance=100, isolated=False, glyco=False, minsites=None, maxsites=None):
        """Match the peaks to the candidate masses within ``tolerance`` in Da.

        Calculates the candidates first if there are none. The other options are passed to
        ``make_oligomers``, except ``glyco``, which pairs glycoforms. Sets the matches on the peaks,
        ``matchlist``, and ``matchindexes``.
        """
        if ud.isempty(self.olg.oligomasslist):
            self.make_oligomers(minsites=minsites, maxsites=maxsites, isolated=isolated)
        if glyco:
            self.olg.pair_glyco()
        print(self.olg.oligomerlist)
        self.matchlist, self.matchindexes = ud.match(self.pks, self.olg.oligomasslist, self.olg.oligonames,
                                                     self.config.oligomerlist, tolerance=tolerance, return_numbers=True)

    def get_alts(self, tolerance=100):
        """Find every candidate within ``tolerance`` (Da) of each peak, not only the closest.

        Sets ``altmasses``, ``altindexes``, and ``matchcounts``. Run ``match`` or ``make_oligomers`` first.
        """
        self.altmasses, self.altindexes, self.matchcounts = self.olg.get_alts(self.pks, tolerance)

    def get_summed_match_intensities(self, index, alts=True, normmode=0, probarray=None, get_2d=False):
        """Sum the peak heights for each count of one oligomer.

        ``index`` is the row of the oligomer list. With ``alts=True``, each peak height is divided among all
        its possible matches, either equally or by ``probarray``, an N x 2 array of count and probability. Run
        ``get_alts`` first. With ``alts=False``, only the best matches from ``match`` are used.

        ``normmode`` 1 normalizes to the sum and 2 to the maximum. Return an N x 2 array of count and
        intensity. With ``get_2d=True``, also return an array with shape (counts, peaks) scaled to a maximum
        of 1.
        """
        # To translate the index into oligomer number
        basenumber = int(self.config.oligomerlist[index, 2])

        # If alts are considered, divide up the intensity proporionately into different potential matches
        # Either uses a probability array to tell which is more probable or assumes all are equally likely
        # Note: it would be possible to assume a peak width and set likelihood based on error relative to PW
        if alts:
            # Merge the alternate indexes together into a single giant list
            altindexes = np.concatenate(self.altindexes)
            # Pull out only the ones with the right index
            snumbers = altindexes[:, index]
            sunique = np.unique(snumbers)

            # Allows input of probability array to filter the potential matches to get the most likely
            if probarray is not None:
                # Translate the probability data into indexes
                nvals = probarray[:, 0]
                probs = np.zeros(np.amax(sunique) + 1)
                for i, s in enumerate(sunique):
                    if s + basenumber in nvals:
                        j = np.argwhere(nvals == s + basenumber)[0][0]
                        probs[s] = probarray[j, 1]
                # Create a large array with probabilities matching the indexes
                probs2 = probs[snumbers]

                # Set the intensities based on the peak height and the normalized probability of each peak
                intensities = []
                index = 0
                for i, p in enumerate(self.pks.peaks):
                    n = self.matchcounts[i]
                    subprobs2 = probs2[index:index + n]
                    if np.sum(subprobs2) == 0:
                        print("No matches compatible with probability for peak:", p.mass)
                        intensities.append(np.ones(n) * p.height * subprobs2)
                    else:
                        intensities.append(np.ones(n) * p.height * subprobs2 / np.sum(subprobs2))
                    index += n
                intensities = np.concatenate(intensities)

            else:
                intensities = []
                for i, p in enumerate(self.pks.peaks):
                    intensities.append(np.ones(self.matchcounts[i]) * p.height / self.matchcounts[i])
                intensities = np.concatenate(intensities)

        else:
            # If alts are not considered, just use the matches and assume they have all the peak height
            intensities = np.array([p.height for p in self.pks.peaks])
            snumbers = self.matchindexes[:, index]
            basenumber = 0  # match() already includes the minimum count
            sunique = np.unique(snumbers)

        sint = []
        psint = []
        for i, s in enumerate(sunique):
            b1 = snumbers == s
            subset = intensities[b1]
            sumval = np.sum(subset)
            sint.append(sumval)
            if get_2d:
                index = 0
                peaksums = []
                for j, p in enumerate(self.pks.peaks):
                    mask = np.zeros_like(intensities)
                    if alts:
                        n = self.matchcounts[j]
                        mask[index:index + n] = 1
                        index += n
                    else:
                        mask[j] = 1
                    peaksum = np.sum(intensities[b1 * mask.astype(bool)])
                    peaksums.append(peaksum)

                peaksums = np.array(peaksums)
                # if np.amax(peaksums) != 0:
                #    peaksums = peaksums / np.sum(peaksums)
                psint.append(peaksums)

        sint = np.array(sint)
        if normmode == 1:
            sint /= np.sum(sint)
        if normmode == 2:
            sint /= np.max(sint)
        if get_2d:
            psint = np.array(psint)
            if np.amax(psint) != 0:
                psint /= np.amax(psint)
            return np.transpose([sunique + basenumber, sint]), psint
        else:
            return np.transpose([sunique + basenumber, sint])

    def load_peaks(self, pfile):
        """Replace the peaks with those in a comma-separated file of mass and height."""
        pdata = np.loadtxt(pfile, delimiter=",", usecols=(0, 1))
        self.pks = peakstructure.Peaks()
        self.pks.add_peaks(pdata)

    def makeplot6(self, plot=None, pks=None, show="height", config=None):
        """
        Plots bar chart of peak heights or areas in self.view.plot6.
        :param plot: plot object to use. If none, will create one
        :param pks: peak structure to use. If none, will use self.pks
        :param show: What parameter to plot
            "height" will plot p.height for p in self.eng.pks.peaks
            "integral" will plot p.integral
        :param config: config object to use. If none, will use self.config
        :return: plot object
        """
        if config is None:
            config = self.config
        if pks is None:
            pks = self.pks
        if plot is None:
            plot = plot1d.Plot1dBase()

        if config.batchflag == 0:
            if pks.plen > 0:
                num = 0
                ints = []
                cols = []
                labs = []
                marks = []
                for i, p in enumerate(pks.peaks):
                    if p.ignore == 0:
                        num += 1
                        if show == "height":
                            ints.append(p.height)
                        elif show == "integral":
                            ints.append(p.integral)
                        else:
                            ints.append(0)
                        cols.append(p.color)
                        labs.append(p.label)
                        marks.append(p.marker)
                indexes = list(range(0, num))
                plot.barplottop(indexes, ints, labs, cols, "Species", "Intensity",
                                "Peak Intensities", repaint=False)
                for i in indexes:
                    plot.plotadddot(i, ints[i], cols[i], marks[i])
            plot.repaint()
        return plot

    def makeplot3(self, plot=None, data=None, config=None):
        """
        Plot m/z vs charge grid.
        :param plot: Plot object to use
        :param data: Data to plot
        :param config: Config object to use
        :return: plot object
        """
        if plot is None:
            plot = plot2d.Plot2dBase()
        if config is None:
            config = self.config
        if data is None:
            data = self.data.mzgrid
        if config.batchflag == 0:
            tstart = time.perf_counter()
            plot.contourplot(data, config)
            print("Plot 3: %.2gs" % (time.perf_counter() - tstart))
        return plot

    def makeplot5(self, plot=None, xdata=None, ydata=None, zdata=None, config=None):
        """
        Plot mass vs charge grid
        :param plot: Plot object to use
        :param xdata: x data (2D array) default is eng.data.massdat
        :param ydata: y data (1D array) default is eng.data.ztab
        :param zdata: z data (1D array) default is eng.data.massgrid
        :param config: Config object to use
        :return: plot object
        """
        if plot is None:
            plot = plot2d.Plot2dBase()
        if xdata is None:
            xdata = self.data.massdat
        if ydata is None:
            ydata = self.data.ztab
        if zdata is None:
            zdata = self.data.massgrid
        if config is None:
            config = self.config

        if self.config.batchflag == 0:
            tstart = time.perf_counter()
            plot.contourplot(xvals=xdata[:, 0], yvals=ydata, zgrid=zdata, config=config, title="Mass vs. Charge",
                             test_kda=True, repaint=False)
            plot.repaint(resetzoom=True, setupzoom=True)
            print("Plot 5: %.2gs" % (time.perf_counter() - tstart))
        return plot

    def makeplot2(self, plot=None, data=None, pks=None, config=None, silent=False):
        """
        Plot mass data and peaks if possible in self.view.plot2
        :param plot: Plot object. Default is None, which will set plot to creating a new plot
        :param data: 2D data with mass in the first column and intensity in the second. Default is self.data.massdat
        :param pks: Peaks object. Default is self.pks
        :param config: Config objet. Default is self.config
        :param silent: If True, does not print the plotting time
        :return plot: The Plot object
        """
        if plot is None:
            plot = plot1d.Plot1dBase()
        if data is None:
            data = self.data.massdat
        if pks is None:
            pks = self.pks
        if config is None:
            config = self.config
        if config.batchflag == 0 and len(data.shape) > 1 and len(data) >= 2:
            tstart = time.perf_counter()
            plot.plotrefreshtop(data[:, 0], data[:, 1],
                                "Zero-charge Mass Spectrum", "Mass (Da)",
                                "Intensity", "Mass Distribution", config, test_kda=True,
                                nopaint=True)
            if pks.plen > 0:
                for p in pks.peaks:
                    if p.ignore == 0:
                        plot.plotadddot(p.mass, p.height, p.color, p.marker)
            plot.repaint()
            tend = time.perf_counter()
            if not silent:
                print("Plot 2: %.2gs" % (tend - tstart))
        if len(data.shape) < 2 or len(data) < 2:
            print("Data Too Small. Adjust parameters.", data)
        return plot

    def makeplot4(self, plot=None, data=None, pks=None, config=None, silent=False):
        """
        Plots isolated peaks against the data in self.view.plot4.
        Will plot dots at peak positions.
        If possible, will plot full isolated spectra.
        :param plot: Plot object. Default is None, which will set plot to creating a new plot
        :param data: 2D data with m/z in the first column and intensity in the second. Default is self.data.data2
        :param pks: Peaks object. Default is self.pks
        :param config: Config objet. Default is self.config
        :param silent: If True, does not print the plotting time
        :return plot: The Plot object
        """
        if plot is None:
            plot = plot1d.Plot1dBase()
        if data is None:
            data = self.data.data2
        if pks is None:
            pks = self.pks
        if config is None:
            config = self.config
        if config.batchflag == 0:
            tstart = time.perf_counter()
            # This plots the normal 1D mass spectrum
            plot.plotrefreshtop(data[:, 0], data[:, 1],
                                "Data with Offset Isolated Species", "m/z (Th)",
                                "Normalized and Offset Intensity", "Data", config, nopaint=True)
            num = 0
            # Corrections for if Isotope mode is on
            if config.isotopemode == 1:
                try:
                    stickmax = np.amax(np.array([p.stickdat for p in pks.peaks]))
                except (AttributeError, ValueError):
                    stickmax = 1.0
            else:
                stickmax = 1.0
            # Loop through each peak
            for i, p in enumerate(pks.peaks):
                # Check if the peak is ignored
                if p.ignore == 0:
                    points = peakstructure.spectrum_peak_points(p, config.peakplotthresh)
                    if points is not None:
                        if len(points) == 0:
                            continue
                        plot.plotadddot(points[:, 0], points[:, 1], p.color, p.marker)
                    # Check if convolved data is present
                    if not ud.isempty(p.stickdat):
                        # Plot the offset reconvolved data from the isolated species
                        plot.plotadd(data[:, 0], np.array(p.stickdat) / stickmax - (
                                num + 1) * config.separation, p.color, "useless label")
                    num += 1
            plot.repaint()
            tend = time.perf_counter()
            if not silent:
                print("Plot 4: %.2gs" % (tend - tstart))
            return plot

    def gen_html_report(self, event=None, outfile=None, plots=None, interactive=False, open_in_browser=True,
                        results_string=None, del_columns=None, findex=None, allpng=False):
        """
        Generate an HTML report of the current UniDec run.
        :param event: Unused Event
        :param outfile: Output file name. Default is None, which will use the default name.
        :param plots: Plots to include in the report. A 2D list gives the rows and columns. A 1D list is split into rows of two.
        :param interactive: Retained for compatibility; interactive plots are disabled.
        :param open_in_browser: If True, will open the report in the default browser. Default is True.
        :param results_string: String to include in the report. Default is None.
        :param del_columns: List of columns to delete from the report. Default is None.
        :param findex: Number added to the end of the file name. Default is None, which adds nothing.
        :param allpng: Whether to save all plots as PNG. If False, 1D plots are saved as SVG.
        :return: path of the report file
        """
        if outfile is None:
            outfile = self.config.reportfile
        if findex is not None:
            outfile = outfile.replace(".html", "_" + str(findex) + ".html")
        html_open(outfile)
        self.html_str = ""
        self.html_str += html_title(self.config.filename, outfile)

        peaks_df = self.pks.to_df()
        colors = [p.color for p in self.pks.peaks]

        if del_columns is not None and len(peaks_df) != 0:
            peaks_df = peaks_df.drop(del_columns, axis=1)

        if len(peaks_df) > 0:
            self.html_str += df_to_html(peaks_df, outfile, colors=colors)

        # array_to_html(np.transpose(self.matchlist), outfile,
        #              cols=["Measured Mass", "Theoretical Mass", "Error", "Match Name"])

        if plots is None:
            plot = self.makeplot2(silent=True)
            plot2 = self.makeplot4(silent=True)
            # plot5 = self.makeplot5()
            # plot3 = self.makeplot3()
            # plot6 = self.makeplot6()
            plots = [[plot, plot2]]  # , [plot5, plot3], [plot6, None]]
        if len(np.shape(plots)) == 1 and len(plots) > 0:
            plots = [list(plots[i:i + 2]) for i in range(0, len(plots), 2)]
            if len(plots[-1]) == 1:
                plots[-1].append(None)

        svg_grid = []
        for row in plots:
            svg_row = []
            goodrow = False
            for c in row:
                if c is not None and c.flag:
                    goodrow = True
                    if c.is2d or allpng:
                        png_str = c.get_png()
                        png_html = png_to_html(png_str)
                        svg_row.append(png_html)
                    else:
                        svg_row.append(c.get_svg())
                else:
                    svg_row.append("<p></p>")
            if goodrow:
                svg_grid.append(svg_row)

        svg_grid_string = wrap_to_grid(svg_grid, outfile)
        self.html_str += svg_grid_string

        if interactive:
            print("Interactive HTML reports are disabled; using static figures.")

        # Write results string paragraph
        if results_string is not None:
            self.html_str += to_html_paragraph(results_string, outfile)

        try:
            spectra_df = self.data.attrs_to_df()
            if len(spectra_df) > 0:
                spectra_df.drop(["beta", "error", "iterations", "psig", "rsquared", "zsig", "mzsig", "length_mass",
                                 "length_mz", "time"], axis=1, inplace=True)
                colors2 = self.data.get_colors()
                self.html_str += df_to_html(spectra_df, outfile, colors=colors2)
        except Exception:
            pass

        config_dict = self.config.report_dict()
        config_htmlstring = dict_to_html(config_dict)
        self.html_str += to_html_collapsible(config_htmlstring, title="UniDec Parameters", outfile=outfile,
                                             htmltext=True)
        self.html_str += html_pagebreak()
        html_close(outfile)

        if open_in_browser:
            webbrowser.open_new_tab(outfile)
            # os.system(self.config.opencommand + "\"" + outfile + "\"")

        return outfile
