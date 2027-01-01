"""Conversion of chromatography files into spectra in HDF5 or text files."""

__author__ = 'Michael.Marty'

import numpy as np

from UniDecImporter.ImporterFactory import ImporterFactory
from unidec.modules import dia_ptcr
from unidec.modules.hdf5_tools import replace_dataset
import os
import fnmatch
import h5py
import unidec.tools as ud


def extract_dia_ptcr(path):
    reader = ImporterFactory.create_importer(path)
    try:
        spectra = list(dia_ptcr.DIAPTCRScans(reader).spectra())
    finally:
        reader.close()

    outpath = dia_ptcr.project_path(path)
    with h5py.File(outpath, "a") as hdf:
        if "ms_dataset" in hdf:
            del hdf["ms_dataset"]
        dataset = hdf.create_group("ms_dataset")
        dataset.attrs.update(v1name=dia_ptcr.SETPOINT, v2name=dia_ptcr.WIDTH, num=len(spectra))
        hdf.require_group("config")
        for index, (data, attrs) in enumerate(spectra):
            group = dataset.create_group(str(index))
            group.attrs.update(attrs)
            group.attrs["name"] = str(attrs[dia_ptcr.SETPOINT])
            replace_dataset(group, "raw_data", data=data)
    print("Saved DIA-PTCR isolation groups:", outpath)
    return outpath


def parse(path, times, timestep, volts, outputheader, directory, output="txt"):
    if output not in ("txt", "hdf5"):
        raise ValueError(f"Unsupported spectrum output format: {output}")
    outpath = None
    if os.path.isfile(path) or os.path.isdir(path):
        if output == "hdf5":
            outfile = outputheader + ".hdf5"
            outpath = os.path.join(directory, outfile)
            hdf = h5py.File(outpath, "a")
            if "ms_dataset" in hdf:
                del hdf["ms_dataset"]
            msdataset = hdf.require_group("ms_dataset")

            if volts is not None:
                msdataset.attrs["v1name"] = "Collision Voltage"
            else:
                msdataset.attrs["v1name"] = "timestart"
            msdataset.attrs["timestep"] = timestep
            hdf.require_group("config")

        num = 0
        d = ImporterFactory.create_importer(path)
        for v, time in enumerate(times):
            data = d.get_avg_scan(time_range=(time, time + timestep))
            if not ud.isempty(data):
                if output == "txt":
                    if volts is not None:
                        outfile = outputheader + "_" + str(int(volts[v])) + ".txt"
                    else:
                        outfile = outputheader + "_" + str(v) + ".txt"
                    if not os.path.isdir(directory):
                        os.mkdir(directory)
                    outpath = os.path.join(directory, outfile)
                    np.savetxt(outpath, data)
                    print("Saved:", outpath)
                else:
                    group = msdataset.require_group(str(num))
                    replace_dataset(group, "raw_data", data=data)
                    if volts is not None:
                        group.attrs["Collision Voltage"] = volts[v]
                    group.attrs["timestart"] = time
                    group.attrs["timeend"] = time + timestep
                    group.attrs["timemid"] = time + timestep * 0.5
                    num += 1
        if output == "hdf5":
            msdataset.attrs["num"] = num
            hdf.close()
    else:
        print("File not found:", path)
    return outpath


def parse_multiple(paths, timestep, newdir, starttp, endtp, voltsarr=None, outputname=None):
    outfile = (outputname or "Combined") + ".hdf5"
    outpath = os.path.join(newdir, outfile)
    hdf = h5py.File(outpath, "a")
    if "ms_dataset" in hdf:
        del hdf["ms_dataset"]
    msdataset = hdf.require_group("ms_dataset")

    if voltsarr is not None:
        msdataset.attrs["v1name"] = "Collision Voltage"
    else:
        msdataset.attrs["v1name"] = "timestart"
    msdataset.attrs["timestep"] = timestep
    msdataset.attrs["v2name"] = "Original File"
    hdf.require_group("config")

    num = 0
    voltages = iter(()) if voltsarr is None else iter(voltsarr)
    print(starttp, endtp, timestep)
    for path in paths:
        volts = next(voltages, None)
        if os.path.isfile(path) or os.path.isdir(path):
            d = ImporterFactory.create_importer(path)
            for t in np.arange(starttp, endtp, timestep):
                data = d.get_avg_scan(time_range=(t, t + timestep))
                if not ud.isempty(data):
                    group = msdataset.require_group(str(num))
                    replace_dataset(group, "raw_data", data=data)
                    if volts is not None:
                        index = int(t / timestep)
                        if index in range(len(volts)):
                            group.attrs["Collision Voltage"] = volts[index]
                    group.attrs["timestart"] = t
                    group.attrs["timeend"] = t + timestep
                    group.attrs["timemid"] = t + timestep * 0.5
                    group.attrs["Original File"] = os.path.basename(path)
                    num += 1
        else:
            print("File not found: ", path)
    msdataset.attrs["num"] = num
    hdf.close()
    return outpath


def extract(file, directory, timestep=1.0, output="txt"):
    print(file)
    path = os.path.join(directory, file)
    name = os.path.splitext(file)[0]
    newdir = os.path.join(directory, name)
    if output == "hdf5":
        newdir = directory
    volts = _ramp_voltages(name)
    if volts is not None:
        times = np.arange(len(volts)) * timestep
        print("Ramp:", times, volts)
        return parse(path, times, timestep, volts, name, newdir, output=output)

    d = ImporterFactory.create_importer(path)
    maxtime = d.get_max_time()
    times = np.arange(0, maxtime, timestep)
    return parse(path, times, timestep, None, name, newdir, output=output)


def _ramp_voltages(name):
    parts = name.split("_")
    try:
        index = [part.lower() for part in parts].index("ramp")
    except ValueError:
        return None
    try:
        start, end, step = map(float, parts[index + 1:index + 4])
        return np.arange(start, end + step, step)
    except (ValueError, ZeroDivisionError):
        print("Error parsing ramp keyword. Ignoring.")
        return None


def extract_scans(file, directory, scanbins=1, output="txt"):
    if output not in ("txt", "hdf5"):
        raise ValueError(f"Unsupported spectrum output format: {output}")
    print(file)
    scanbins = int(float(scanbins))
    path = os.path.join(directory, file)
    outpath = None

    if os.path.isfile(path) or os.path.isdir(path):
        d = ImporterFactory.create_importer(path)

        name = os.path.splitext(file)[0]
        newdir = os.path.join(directory, name)
        if output == "hdf5":
            newdir = directory
        if os.path.splitext(file)[1] == ".mzML":
            maxscans = d.get_max_scan()
        else:
            maxscans = d.get_max_scan() - 1
        scans = np.arange(1, maxscans, scanbins)

        if output == "hdf5":
            outfile = name + ".hdf5"
            outpath = os.path.join(newdir, outfile)
            hdf = h5py.File(outpath, "a")
            if "ms_dataset" in hdf:
                del hdf["ms_dataset"]
            msdataset = hdf.require_group("ms_dataset")
            msdataset.attrs["v1name"] = "timemid"
            hdf.require_group("config")
        num = 0

        for v, scan in enumerate(scans):
            data = d.get_avg_scan(scan_range=(scan, scan + scanbins))

            if not ud.isempty(data):
                if output == "txt":
                    outfile = name + "_" + str(v) + ".txt"
                    if not os.path.isdir(newdir):
                        os.mkdir(newdir)
                    outpath = os.path.join(newdir, outfile)
                    np.savetxt(outpath, data)
                    print("Saved:", outpath)
                else:
                    group = msdataset.require_group(str(num))
                    replace_dataset(group, "raw_data", data=data)
                    times = d.get_times_from_scans([scan, scan + scanbins])
                    group.attrs["timestart"] = times[0]
                    group.attrs["timeend"] = times[2]
                    group.attrs["timemid"] = times[1]
                    group.attrs["scanstart"] = scan
                    group.attrs["scanend"] = scan + scanbins
                    num += 1
        if output == "hdf5":
            msdataset.attrs["num"] = num
            hdf.close()
            print(outpath)
    else:
        print("File not found:", path)
    return outpath


def extract_timepoints(files, directories, starttp=None, endtp=None, timestep=1.0, outputname="Combined"):
    paths = []
    voltsarr = []
    newdir = None
    for f, d in zip(files, directories):
        newdir = d
        paths.append(os.path.join(d, f))
        volts = _ramp_voltages(os.path.splitext(f)[0])
        voltsarr.append(volts)
        if volts is None:
            print("File didn't have ramp")
    if newdir is None:
        return None
    if all(volts is None for volts in voltsarr):
        voltsarr = None
    return parse_multiple(paths, timestep, newdir, starttp, endtp, voltsarr, outputname)


def extract_scans_multiple_files(files, dirs, startscan=1.0, endscan=1.0, outputname="Combined", existing_path=None,
                                 vars=None, keys=None):
    paths = []
    startscan = int(float(startscan))
    endscan = int(float(endscan))
    newdir = None
    for f, d in zip(files, dirs):
        newdir = d
        paths.append(os.path.join(d, f))
    outfile = outputname + ".hdf5"
    if existing_path is None:
        if newdir is None:
            return None
        outpath = os.path.join(newdir, outfile)
    else:
        outpath = existing_path
    print("Creating HDF5 File:", outpath)
    hdf = h5py.File(outpath, "a")
    if existing_path is None and "ms_dataset" in hdf:
        del hdf["ms_dataset"]
    msdataset = hdf.require_group("ms_dataset")
    if vars is not None and keys is not None:
        msdataset.attrs["v1name"] = "Position"
    else:
        msdataset.attrs["v1name"] = "timemid"
    msdataset.attrs["v2name"] = "Original File"
    hdf.require_group("config")
    num = 0
    for index, path in enumerate(paths):
        print("Opening", path)
        if os.path.isfile(path):
            importer = ImporterFactory.create_importer(path)
            lastscan = importer.get_max_scan() if endscan == -1 else endscan
            data = importer.get_avg_scan(scan_range=(startscan, lastscan))
            if not ud.isempty(data):
                group = msdataset.require_group(str(num))
                replace_dataset(group, "raw_data", data=data)
                times = importer.get_times_from_scans([startscan, lastscan])
                group.attrs["timestart"] = times[0]
                group.attrs["timeend"] = times[2]
                group.attrs["timemid"] = times[1]
                group.attrs["scanstart"] = startscan
                group.attrs["scanend"] = lastscan
                group.attrs["Original File"] = os.path.basename(path)
                if vars is not None and keys is not None:
                    v = vars[index]
                    for k in keys:
                        group.attrs[str(k)] = str(v[keys[k]])
                num += 1
        else:
            print("File not found: ", path)
    msdataset.attrs["num"] = num
    hdf.close()
    return outpath


def get_files(directory, timestep=1.0, output="txt"):
    for file in os.listdir(directory):
        if fnmatch.fnmatch(file.lower(), '*.mzml'):
            extract(file, directory, timestep=timestep, output=output)


if __name__ == '__main__':
    directory = "z:\\mtmarty\\Test"
    directory = "C:\\Data\\"
    directory = "C:\\Python\\UniDec3\\TestSpectra\\"
    file = "test_ms.raw"
    timestep = 2.0
    # extract("test.mzML", directory, timestep, output="hdf5")
    extract_scans(file, directory, scanbins=100, output="hdf5")
    # get_files(directory, output="hdf5")
    # parse("C:\\Data\\IsoNN\\23_04_21_PEPPI_1B_B.raw", [0, 1, 2, 3, 4], 1, [0, 1, 2, 3, 4], "test", "C:\\Data\\IsoNN\\",)
    exit()
