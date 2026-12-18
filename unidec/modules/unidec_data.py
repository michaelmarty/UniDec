"""Containers for engine data, oligomer matches, and chromatograms."""

import time

import h5py
import numpy as np
import unidec.tools as ud
from unidec.modules.hdf5_tools import get_dataset, replace_dataset


def ofile_reader(path):
    oligos = []
    for line in open(path):
        if len(line) > 1:
            a = np.array(line.split())
            string = " ".join(a[4:])
            oarray = np.array([a[0], a[1], a[2], a[3], string])
            oligos.append(oarray)
    return np.array(oligos)


class OligomerContainer:
    def __init__(self):
        self.oligonames = np.array([])
        self.oligomernames = np.array([])
        self.oligomasslist = np.array([])
        self.oligomerlist = np.array([])

    def make_oligomers(self, isolated=False, oligomerlist=None, minsites=None, maxsites=None):
        print("Starting to make oligomers. Isolated=", isolated)
        stime = time.perf_counter()
        self.oligomerlist = oligomerlist
        if not isolated:
            self.oligomasslist, self.oligonames = ud.make_all_matches(oligomerlist)
        else:
            self.oligomasslist, self.oligonames = ud.make_isolated_match(oligomerlist)
        if minsites is not None:
            sums = np.sum(self.oligonames, axis=1)
            b1 = sums >= minsites
            self.oligomasslist = self.oligomasslist[b1]
            self.oligonames = self.oligonames[b1]
        if maxsites is not None:
            sums = np.sum(self.oligonames, axis=1)
            b1 = sums <= maxsites
            self.oligomasslist = self.oligomasslist[b1]
            self.oligonames = self.oligonames[b1]
        print("Oligomers Made in ", time.perf_counter() - stime, "s")

    def pair_glyco(self):
        self.oligomasslist, self.oligonames = ud.pair_glyco_matches(self.oligomasslist, self.oligonames,
                                                                    self.oligomerlist)

    def get_alts(self, pks, tolerance=10):
        altmasses = []
        altindexes = []
        matchcounts = []
        for p in pks.peaks:
            m = p.mass
            b1 = np.abs(self.oligomasslist - m) < tolerance
            altmasses.append(self.oligomasslist[b1])
            altindexes.append(self.oligonames[b1])
            matchcounts.append(np.sum(b1))
        return altmasses, altindexes, np.array(matchcounts)


class DataContainer:
    """Mutable arrays from one engine run.

    For conventional MS, ``rawdata`` and ``data2`` hold m/z and intensity
    pairs before and after processing. ``massdat`` holds mass (Da) and
    intensity after deconvolution, and ``ztab`` holds integer charge states.
    Arrays start empty and stages can replace them.
    """

    def __init__(self):
        """
        Initialize DataContainer with empty arrays.
        :return: None
        """
        self.fitdat = np.array([])  # Fit of m/z data from deconvolution
        self.baseline = np.array([])  # Baseline of the m/z data
        self.fitdat2d = np.array([])  # Fit of 2D data from deconvolution
        self.rawdata = np.array([])  # Raw m/z data
        self.rawdata3 = np.array([])  # Raw IMMS data
        self.data2 = np.array([])  # Processed m/z data
        self.data3 = np.array([])  # Processed IMMS data
        self.massdat = np.array([])  # Deconvolved 1D mass data
        self.mzgrid = np.array([])  # Deconvolved 2D m/z vs charge grid
        self.massgrid = np.array([])  # Deconvolved 2D mass vs charge grid
        self.mzmassgrid = np.array([])  # Deconvolved 2D m/z vs mass grid
        self.ztab = np.array([])  # Charge state table
        self.massccs = np.array([])  # Mass vs CCS table
        self.ccsz = np.array([])  # CCS vs charge table
        self.ccsdata = np.array([])  # CCS data in 1D
        self.fwhmlist = np.array([])  # FWHM list for peaks
        self.tscore = 0

    def write_hdf5(self, file_name):
        hdf = h5py.File(file_name, "a")
        config_group = hdf.require_group("ms_data")
        immsdata = hdf.require_group("imms_data")
        replace_dataset(config_group, "raw_data_ms", data=self.rawdata)
        replace_dataset(immsdata, "raw_data_imms", data=self.rawdata3)
        replace_dataset(config_group, "fit_data", data=self.fitdat)
        replace_dataset(immsdata, "fit_data_2d", data=self.fitdat2d)
        replace_dataset(config_group, "processed_data", data=self.data2)
        replace_dataset(config_group, "fwhm", data=self.fwhmlist)
        replace_dataset(immsdata, "processed_data_2d", data=self.data3)
        replace_dataset(config_group, "mass_data", data=self.massdat)
        replace_dataset(config_group, "mz_grid", data=self.mzgrid)
        replace_dataset(config_group, "mass_grid", data=self.massgrid)
        replace_dataset(config_group, "charges", data=self.ztab)
        replace_dataset(immsdata, "mass_ccs_grid", data=self.massccs)
        replace_dataset(immsdata, "ccs_charge_grid", data=self.ccsz)
        replace_dataset(immsdata, "ccs_data", data=self.ccsdata)
        replace_dataset(config_group, "baseline", data=self.baseline)
        hdf.close()

    def read_hdf5(self, file_name):
        hdf = h5py.File(file_name)
        config_group = hdf.get("ms_data")
        immsdata = hdf.get("imms_data")
        self.rawdata = config_group.get("raw_data_ms")
        self.rawdata3 = immsdata.get("raw_data_imms")
        self.fitdat = config_group.get("fit_data")
        self.fitdat2d = immsdata.get("fit_data_2d")
        self.data2 = config_group.get("processed_data")
        self.fwhmlist = get_dataset(config_group, "fwhm")
        self.data3 = immsdata.get("processed_data_2d")
        self.massdat = config_group.get("mass_data")
        self.mzgrid = config_group.get("mz_grid")
        self.massgrid = config_group.get("mass_grid")
        self.ztab = config_group.get("charges")
        self.massccs = immsdata.get("mass_ccs_grid")
        self.ccsz = immsdata.get("ccs_charge_grid")
        self.ccsdata = immsdata.get("ccs_data")
        self.baseline = config_group.get("baseline")
        hdf.close()


class Chromatogram:
    def __init__(self):
        self.chromdat = np.array([])
        self.decondat = np.array([])
        self.ccsdat = np.array([])
        self.label = ""
        self.color = "#000000"
        self.index = 0
        self.mzrange = [-1, -1]
        self.zrange = [-1, -1]
        self.sarray = [-1, -1, -1, -1]
        self.sum = -1
        self.ignore = 0
        self.ht = False
        self.massrange = [-1, -1]
        self.massmode = False
        self.dataobj = None
        self.swoopmode = False
        self.massdat = None

    def to_row(self):
        out = [self.label, str(self.color), str(self.index), str(self.mzrange[0]), str(self.mzrange[1]),
               str(self.zrange[0]), str(self.zrange[1]), str(self.sum), str(self.ht), str(self.sarray[0])
            , str(self.sarray[1]), str(self.sarray[2]), str(self.sarray[3]), str(self.massrange[0]),
               str(self.massrange[1]), str(self.massmode)]
        return out


class ChromatogramContainer:
    def __init__(self):
        self.chromatograms = []

    def add_chromatogram(self, data, decondat=None, ccsdat=None, label=None, color="#000000", index=None, mzrange=None,
                         zrange=None, massrange=None, massmode=False, mode="DM", sarray=None):
        chrom = Chromatogram()
        chrom.chromdat = data
        chrom.decondat = decondat
        chrom.ccsdat = ccsdat
        chrom.sum = np.sum(data[:, 1])

        if label is None:
            label = ""
            if mzrange is not None:
                label += "m/z: " + str(round(mzrange[0])) + "-" + str(round(mzrange[1]))
            if zrange is not None:
                label += " z: " + str(round(zrange[0])) + "-" + str(round(zrange[1]))
            if sarray is not None:
                label += "Swoop m/z: " + str(round(sarray[0])) + " z: " + str(round(sarray[1]))

        chrom.label = label

        chrom.color = color

        if index is not None:
            chrom.index = index
        else:
            chrom.index = len(self.chromatograms)

        if mzrange is not None and len(mzrange) >= 2 and mzrange[0] != -1:
            chrom.mzrange = mzrange
            chrom.massmode = False

        if zrange is not None and len(zrange) >= 2 and zrange[0] != -1:
            chrom.zrange = zrange

        if massrange is not None and len(massrange) >= 2 and massrange[0] != -1:
            chrom.massrange = massrange
            chrom.massmode = True

        if sarray is not None and len(sarray) >= 2 and sarray[0] != -1 and sarray[1] != -1:
            chrom.sarray = sarray
            chrom.swoopmode = True
            chrom.massmode = False

        # Preserve the mode inferred from the supplied extraction range. This
        # used to reset mass EICs to m/z mode because massmode defaults False.
        if massmode:
            chrom.massmode = True

        # If label already exists, replace it
        if label in [x.label for x in self.chromatograms]:
            for i, x in enumerate(self.chromatograms):
                if x.label == label:
                    self.chromatograms[i] = chrom
                    break
        else:
            # Add it if new
            if type(self.chromatograms) is np.ndarray:
                self.chromatograms = np.concatenate((self.chromatograms, [chrom]))
            else:
                self.chromatograms.append(chrom)

        return chrom

    def clear(self):
        self.chromatograms = []

    def to_array(self):
        arr = []
        for chrom in self.chromatograms:
            arr.append(chrom.to_row())
        return np.array(arr).astype(str)
