"""Containers for the spectra and combined results in a MetaUniDec HDF5 project."""

import numpy as np

from UniDecImporter.ImporterFactory import ImporterFactory
from unidec.modules.hdf5_tools import replace_dataset, get_dataset
import h5py
import pandas as pd
import unidec.tools as ud
import os
from copy import deepcopy
from unidec.modules.peakstructure import Peaks


class MetaDataSet:
    """The spectra in a MetaUniDec HDF5 project, with their combined grids and peaks.

    ``var1`` and ``var2`` hold one value per spectrum, such as time or collision voltage, and ``v1name``
    and ``v2name`` name them.
    """

    def __init__(self, engine):
        self.names = []
        self.indexes = []
        self.spectra = []
        self.topname = "ms_dataset"
        self.filename = None
        self.massdat = []
        self.data2 = []
        self.massgrid = []
        self.mzgrid = []
        self.mzdat = []
        self.exgrid = []
        self.exvals = []
        self.peaks = []
        self.unichrom_scores = []
        self.uniscore = 0
        self.var1 = []
        self.var2 = []
        self.v1name = "Variable 1"
        self.v2name = "Variable 2"
        self.len = 0
        self.eng = engine
        self.fitgrid = []
        self.fits = []
        pass

    def import_hdf5(self, file=None, speedy=False):
        """Load every spectrum from an HDF5 file, or from the current file by default.

        With ``speedy=True``, load only the attributes and not the data. Raises ValueError if the file is
        not a valid project.
        """
        if file is None:
            file = self.filename
        hdf = h5py.File(file, 'r')
        if self.topname not in hdf or not isinstance(hdf[self.topname], h5py.Group):
            hdf.close()
            raise ValueError("MetaUniDec HDF5 file is missing the ms_dataset group")
        msdata = hdf[self.topname]
        keys = list(msdata.keys())
        indexes = []
        for k in keys:
            try:
                indexes.append(int(k))
            except:
                pass
        indexes = sorted(indexes)
        for i in indexes:
            group = msdata.get(str(i))
            if not isinstance(group, h5py.Group) or "raw_data" not in group:
                hdf.close()
                raise ValueError(f"MetaUniDec spectrum {i} is missing required raw_data")
            raw_data = group["raw_data"]
            if not isinstance(raw_data, h5py.Dataset) or len(raw_data.shape) != 2 or raw_data.shape[1] != 2:
                hdf.close()
                raise ValueError(f"MetaUniDec spectrum {i} raw_data must have shape (N, 2)")

        self.filename = file
        self.indexes = indexes
        self.len = len(indexes)

        loaded_indexes = [int(s.index) for s in self.spectra]
        if loaded_indexes != self.indexes:
            self.spectra = []
            for i in self.indexes:
                s = Spectrum(self.topname, i, self.eng)
                s.read_hdf5(file, speedy=speedy, hdfobj=hdf)
                self.spectra.append(s)
        else:
            for s in self.spectra:
                s.read_hdf5(file, speedy=speedy, hdfobj=hdf)

        if not ud.isempty(self.spectra):
            self.data2 = self.spectra[0].data2
            self.import_vars(hdfobj=hdf)

            #try:
            #    self.import_grids()
            #except:
            #    pass
        hdf.close()

    def export_hdf5(self, file=None, vars_only=False, delete=False):
        """Write the spectra and variables to an HDF5 file, or to the current file by default.

        Spectra are renumbered from 0. ``vars_only=True`` skips the data arrays. ``delete=True`` first removes
        all existing spectra and combined grids from the file. A ``file`` given here becomes the current one.
        """
        if file is None:
            file = self.filename
        else:
            self.filename = file

        if file is None:
            print("Error: No HDF5 file present. Please create an HDF5 file first")
            return

        # Clear Group
        hdf = h5py.File(file, 'a')
        if delete:
            try:
                del hdf["/" + self.topname]
            except KeyError:
                pass
        group = hdf.require_group(self.topname)
        group.attrs["num"] = len(self.spectra)
        group.attrs["v1name"] = self.v1name
        group.attrs["v2name"] = self.v2name
        config = hdf.require_group("config")

        self.var1 = []
        self.var2 = []
        for i, s in enumerate(self.spectra):
            s.index = str(i)
            s.attrs[self.v1name] = s.var1
            s.attrs[self.v2name] = s.var2
            s.attrs["name"] = s.name
            self.var1.append(s.var1)
            self.var2.append(s.var2)
            s.write_hdf5(self.filename, vars_only=vars_only, hdfobj=hdf)
        self.var1 = np.array(self.var1)
        # print("Variable 1:", self.var1)
        self.var2 = np.array(self.var2)
        self.len = len(self.spectra)
        hdf.close()

    def export_vars(self):
        """Save only the variables and attributes of every spectrum, including ignored ones, to the current file."""
        self.export_hdf5(vars_only=True)

    def import_grids(self):
        """Load the combined mass and m/z data from the HDF5 file.

        ``massdat`` and ``mzdat`` are N x 2 sums over all spectra. ``massgrid`` and ``mzgrid`` have shape
        (spectra, points, 2). Return the number of spectra in the grids, or 0 if they do not agree.
        """
        hdf = h5py.File(self.filename, 'r')
        msdataset = hdf.require_group(self.topname)
        # Mass Space
        axis = get_dataset(msdataset, "mass_axis")
        sum = get_dataset(msdataset, "mass_sum")
        grid = get_dataset(msdataset, "mass_grid")
        self.massdat = np.transpose([axis, sum])
        try:
            num = int(len(grid) / len(sum))
            grid = grid.reshape((int(num), len(sum))).transpose()
            grid2 = np.transpose([axis for n in range(num)])
            grid3 = [grid2, grid]
            self.massgrid = np.transpose(grid3)
        except:
            print("Mass Grid Warning:", grid.shape, sum.shape)  # , len(grid)/len(sum))
            num = 0
        mass_num = num
        # MZ Space
        axis = get_dataset(msdataset, "mz_axis")
        sum = get_dataset(msdataset, "mz_sum")
        grid = get_dataset(msdataset, "mz_grid")
        self.mzdat = np.transpose([axis, sum])
        try:
            num = int(len(grid) / len(sum))
            grid = grid.reshape((int(num), len(sum))).transpose()
            grid2 = np.transpose([axis for n in range(num)])
            grid3 = [grid2, grid]
            self.mzgrid = np.transpose(grid3)
        except:
            print("mz grid Warning:", grid.shape, sum.shape)  # , len(grid)/len(sum))
            num = 0
        hdf.close()
        return num if num == mass_num else 0

    def import_peaks(self):
        """Load the peaks, extracts, and scores from the HDF5 file.

        ``exgrid`` has shape (peaks, spectra).
        """
        hdf = h5py.File(self.filename, 'r+')
        pdataset = hdf.require_group("/peaks")
        self.peaks = get_dataset(pdataset, "peakdata")
        self.exgrid = get_dataset(pdataset, "extracts").transpose()
        self.unichrom_scores = get_dataset(pdataset, "unichrom_scores")
        self.uniscore = float(pdataset.attrs.get("uniscore", 0))
        self.exvals = self.peaks[:, 0]
        hdf.close()

    def export_unichrom_scores(self, scores, uniscore):
        """Store the UniChrom peak scores and overall UniScore, and save them if a file is open."""
        self.unichrom_scores = np.asarray(scores, dtype=float)
        self.uniscore = float(uniscore)
        if self.filename is None:
            return
        hdf = h5py.File(self.filename, 'a')
        pdataset = hdf.require_group("/peaks")
        if np.asarray(self.peaks).ndim == 2:
            replace_dataset(pdataset, "peakdata", self.peaks)
        if len(self.unichrom_scores) > 0:
            replace_dataset(pdataset, "unichrom_scores", self.unichrom_scores)
        else:
            if "unichrom_scores" in pdataset:
                del pdataset["unichrom_scores"]
            pdataset.create_dataset("unichrom_scores", data=np.empty((0, 5)))
        pdataset.attrs["uniscore"] = self.uniscore
        hdf.close()

    def export_fits(self):
        """Save the extract fits and their parameters in the HDF5 file."""
        hdf = h5py.File(self.filename, 'r+')
        pdataset = hdf.require_group("/peaks")
        replace_dataset(pdataset, "fit_extracts", self.fitgrid)
        replace_dataset(pdataset, "fits", self.fits)
        hdf.close()

    def import_grids_and_peaks(self, refresh=True):
        """Load the combined grids and peaks, first recalculating them if ``refresh`` is True.

        If the grids do not match the number of spectra, the file is saved and the grids are made again.
        """
        if len(self.spectra) > 0:
            if refresh:
                self.eng.make_grids()
            num = self.import_grids()
            self.import_peaks()
            if len(self.spectra) != num:
                self.export_hdf5()
                # self.eng.run_unidec()
                self.eng.make_grids()
                self.import_grids()
                self.import_peaks()

    def new_file(self, path):
        """Start an empty project at ``path``. Any existing file there is deleted."""
        self.__init__(self.eng)
        if os.path.isfile(path):
            os.remove(path)
        self.filename = path
        hdf = h5py.File(self.filename, 'w')
        msdata = hdf.require_group(self.topname)
        config = hdf.require_group("config")
        hdf.close()

    def add_file(self, filename=None, dirname=None, path=None):
        """Average all scans in a data file, add the result as a new spectrum, and save.

        Give either ``path`` or both ``filename`` and ``dirname``.
        """
        if path is None:
            path = os.path.join(dirname, filename)
        else:
            dirname, filename = os.path.split(path)

        data = ImporterFactory.create_importer(path).get_avg_scan()
        self.add_data(data, name=filename)

    def add_data(self, data, name="", attrs=None, export=True):
        """Add an N x 2 array of m/z and intensity as a new spectrum.

        Names with CID, SID, or TEMP followed by an underscore and a number, such as ``sample_CID_20``, set
        the first variable. The input is not copied, so do not change it afterward. Saves the project unless
        ``export`` is False.
        """
        print("Adding:", name, "to", self.topname)
        snew = Spectrum(self.topname, self.len, self.eng)
        snew.rawdata = data
        snew.data2 = deepcopy(data)
        if self.eng.config.datanorm == 1:
            try:
                snew.data2[:, 1] /= np.amax(snew.data2[:, 1])
            except:
                pass

        snew.name = name
        if attrs is not None:
            snew.attrs = attrs

        try:
            if "CID" in name or "SID" in name or "TEMP" in name:
                print(name)
                name = os.path.splitext(name)[0]
                splits = name.split("_")
                for i, s in enumerate(splits):
                    if s == "CID" or s == "SID":
                        try:
                            snew.var1 = float(splits[i + 1])
                        except Exception as e:
                            print(splits, e)

                        self.v1name = "Collision Voltage"

                    if s == "TEMP":
                        try:
                            snew.var1 = float(splits[i + 1])
                            self.v1name = "Temperature"
                        except Exception as e:
                            print(splits, e)


        except Exception as e:
            print("Error in parsing collision voltage:", e)
            print(name)

        self.spectra.append(snew)
        self.len = len(self.spectra)
        if export:
            self.export_hdf5()

    def remove_data(self, indexes):
        """Delete the spectra at the given positions, and save the project."""
        for i in sorted(indexes, reverse=True):
            del self.spectra[i]
        self.export_hdf5(delete=True)
        print("Removed")

    def clear(self):
        """Delete all spectra, including those in the HDF5 file."""
        self.spectra = []
        self.export_hdf5(delete=True)

    def get_spectra(self):
        """Return the spectra that are not ignored."""
        spectra = []
        for i, s in enumerate(self.spectra):
            if s.ignore == 0:
                spectra.append(s)
        return spectra

    def safemax(self, s):
        """Return the highest processed intensity in a spectrum, or 0 if it has no data."""
        try:
            maxval = np.amax(s.data2[:, 1])
        except:
            maxval = 0
        return maxval

    def get_max_data2(self):
        """Return the highest processed intensity across all spectra, or 0 without data."""
        maxes = [self.safemax(s) for s in self.spectra]
        try:
            maxval = np.amax(maxes)
        except:
            maxval = 0
        return maxval

    def get_bool(self):
        """Return a boolean array that is False for ignored spectra."""
        bool_array = []
        for i, s in enumerate(self.spectra):
            if s.ignore == 0:
                bool_array.append(True)
            else:
                bool_array.append(False)
        return np.array(bool_array)

    def import_vars(self, get_vnames=True, hdfobj=None):
        """Update the variables from the spectrum attributes.

        Reads the two variable names from the HDF5 file. With ``get_vnames=False``, writes the current names
        to the file instead.
        """
        if hdfobj is None:
            hdf = h5py.File(self.filename, 'r' if get_vnames else 'a')
        else:
            hdf = hdfobj
        msdata = hdf.get(self.topname) if get_vnames else hdf.require_group(self.topname)
        if msdata is None:
            if hdfobj is None:
                hdf.close()
            raise ValueError("MetaUniDec HDF5 file is missing the ms_dataset group")
        if get_vnames:
            try:
                self.v1name = ud.smartdecode(msdata.attrs["v1name"])
            except:
                pass
            try:
                self.v2name = ud.smartdecode(msdata.attrs["v2name"])
            except:
                pass
        else:
            msdata.attrs["v1name"] = str(self.v1name)
            msdata.attrs["v2name"] = str(self.v2name)
        if hdfobj is None:
            hdf.close()
        self.update_var_array()

    def update_var_array(self):
        """Fill ``var1`` and ``var2`` from the attributes named by ``v1name`` and ``v2name``.

        A missing first variable becomes the position of the spectrum, and a missing second one becomes 0.
        Each array is numeric if all of its values are.
        """
        self.var1 = []
        self.var2 = []
        for i in range(0, len(self.spectra)):
            s = self.spectra[i]
            try:
                s.var1 = s.attrs[self.v1name]
            except:
                s.var1 = i
            try:
                s.var2 = s.attrs[self.v2name]
            except:
                s.var2 = 0
            try:
                s.name = s.attrs["name"]
            except:
                s.name = ""
            if s.var1 is None or s.var1 == "None":
                s.var1 = i
            self.var1.append(s.var1)
            self.var2.append(s.var2)
        self.var1 = np.array(self.var1)
        self.var2 = np.array(self.var2)
        try:
            self.var1 = self.var1.astype(float)
        except:
            pass
        try:
            self.var2 = self.var2.astype(float)
        except:
            pass
        # print("Variable 1:", self.var1)

    def attrs_to_df(self):
        """Return a DataFrame of the attributes, with one row per spectrum."""
        df = pd.DataFrame()
        for i, s in enumerate(self.spectra):
            df = pd.concat([df, pd.DataFrame(s.attrs, index=[i])])
        return df

    def get_attr(self, attr):
        """Return an array of one attribute for every spectrum, with None where it is missing."""
        attr_array = []
        for i, s in enumerate(self.spectra):
            try:
                attr_array.append(s.attrs[attr])
            except:
                attr_array.append(None)
        return np.array(attr_array)

    def get_colors(self):
        """Return an array of the plot color of each spectrum."""
        colors = []
        for i, s in enumerate(self.spectra):
            colors.append(s.color)
        return np.array(colors)


class Spectrum:
    """One spectrum in a MetaUniDec HDF5 project, with its deconvolution results.

    ``rawdata`` and ``data2`` are N x 2 arrays of m/z and intensity before and after processing.
    ``massdat`` and ``zdata`` are the same for mass (Da) and charge.
    """

    def __init__(self, topname, index, eng):
        # self.fitdat = np.array([])
        # self.baseline = np.array([])
        # self.fitdat2d = np.array([])
        self.rawdata = np.array([])
        self.data2 = np.array([])
        self.fwhmlist = np.array([])
        self.massdat = np.array([])
        self.mzgrid = np.array([])
        self.massgrid = np.array([])
        self.ztab = np.array([])
        self.zdata = np.array([])
        self.peaks = np.array([])
        self.pks = Peaks()
        self.index = index
        self.name = ""
        self.topname = topname
        self.filename = ""
        self.attrs = {}
        self.color = "#000000"
        self.ignore = 0
        self.var1 = 0
        self.var2 = 0
        self.eng = eng

    def write_hdf5(self, file=None, vars_only=False, hdfobj=None):
        """Write this spectrum to its group in the HDF5 file.

        ``vars_only=True`` writes only the attributes. Pass an open file as ``hdfobj`` to write to it and
        leave it open.
        """
        if hdfobj is None:
            if file is None:
                file = self.filename
            else:
                self.filename = file
            hdf = h5py.File(file, 'a')
        else:
            hdf = hdfobj
        msdata = hdf.require_group(self.topname + "/" + str(self.index))
        if not vars_only:
            replace_dataset(msdata, "raw_data", self.rawdata.astype(self.eng.config.dtype))
            # print(self.eng.config.dtype)
            # replace_dataset(msdata, "fit_data", self.fitdat)
            replace_dataset(msdata, "processed_data", self.data2.astype(self.eng.config.dtype))
            replace_dataset(msdata, "fwhm", self.fwhmlist.astype(self.eng.config.dtype))
            replace_dataset(msdata, "mass_data", self.massdat.astype(self.eng.config.dtype))
            replace_dataset(msdata, "mz_grid", self.mzgrid.astype(self.eng.config.dtype))
            replace_dataset(msdata, "mass_grid", self.massgrid.astype(self.eng.config.dtype))
            # replace_dataset(msdata, "baseline", self.baseline)
            replace_dataset(msdata, "charge_data", self.zdata.astype(self.eng.config.dtype))
        for key, value in list(self.attrs.items()):
            msdata.attrs[key] = value

        if hdfobj is None:
            hdf.close()

    def read_hdf5(self, file=None, speedy=False, hdfobj=None):
        """Load this spectrum from its group in the HDF5 file.

        ``speedy=True`` loads only the attributes. If ``config.datanorm`` is 1, the processed, mass, and charge
        data are scaled to a maximum of 1. Pass an open file as ``hdfobj`` to read it and leave it open.
        """
        if hdfobj is None:
            if file is None:
                file = self.filename
            else:
                self.filename = file
            hdf = h5py.File(file, 'r')
        else:
            hdf = hdfobj
        msdata = hdf.get(self.topname + "/" + str(self.index))
        if not speedy:
            self.rawdata = get_dataset(msdata, "raw_data")
            # self.fitdat = get_dataset(msdata, "fit_data")
            self.data2 = get_dataset(msdata, "processed_data")
            self.fwhmlist = get_dataset(msdata, "fwhm")
            if ud.isempty(self.data2) and not ud.isempty(self.rawdata):
                self.data2 = deepcopy(self.rawdata)
            self.massdat = get_dataset(msdata, "mass_data")
            if len(self.massdat) < 2 and "mass_data" in msdata:
                self.massdat = np.array([[self.eng.config.masslb, 0], [self.eng.config.massub, 0]])
            self.zdata = get_dataset(msdata, "charge_data")

            if self.eng.config.datanorm == 1:
                try:
                    self.data2[:, 1] /= np.amax(self.data2[:, 1])
                except:
                    pass
                try:
                    max_intensity = np.amax(self.massdat[:, 1])
                    if max_intensity != 0:
                        self.massdat[:, 1] /= max_intensity
                except:
                    pass
                try:
                    self.zdata[:, 1] /= np.amax(self.zdata[:, 1])
                except:
                    pass

            self.mzgrid = get_dataset(msdata, "mz_grid")
            self.massgrid = get_dataset(msdata, "mass_grid")

            try:
                self.ztab = self.zdata[:, 0]
            except:
                pass
            # self.baseline = get_dataset(msdata, "baseline")
            self.peaks = get_dataset(msdata, "peaks")
            self.setup_peaks()
        self.attrs = dict(list(msdata.attrs.items()))
        if hdfobj is None:
            hdf.close()

    def setup_peaks(self):
        """Rebuild ``pks`` from the N x 3 ``peaks`` array of mass, height, and score."""
        self.pks = Peaks()
        self.pks.add_peaks(self.peaks, scores_included=True)
        self.pks.default_params()
        # print([[p.mass, p.height, p.dscore] for p in self.pks.peaks])
