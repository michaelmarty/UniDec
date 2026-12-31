"""Group Thermo DIA-PTCR scans by their initial isolation window."""

import os
import re
from collections import defaultdict

import numpy as np


SETPOINT = "Quadrupole Setpoint (m/z)"
WIDTH = "Isolation Width (m/z)"
PROJECT_SUFFIX = ".dia_ptcr"


def is_dia_ptcr(path):
    name = os.path.basename(path)
    return name.lower().endswith(".raw") and re.search(r"dia[_-]?ptcr", name, re.IGNORECASE) is not None


def project_path(path):
    return os.path.splitext(path)[0] + PROJECT_SUFFIX + ".hdf5"


class DIAPTCRScans:
    def __init__(self, reader):
        if not getattr(reader, "thermo_support", False):
            raise ValueError("DIA-PTCR import requires a Thermo RAW file.")
        self.reader = reader
        groups = defaultdict(list)
        for scan, time in zip(reader.scans, reader.times):
            scan = int(scan)
            if int(reader.get_ms_order(scan)) < 2:
                continue
            try:
                mz, width = map(float, reader.get_isolation_mz_width(scan))
            except Exception as error:
                raise ValueError(f"Cannot read the DIA-PTCR isolation window for scan {scan}.") from error
            if not (np.isfinite(mz) and np.isfinite(width) and mz > 0 and width > 0):
                raise ValueError(f"Invalid DIA-PTCR isolation window in scan {scan}: {mz}, {width}.")
            groups[mz, width].append((scan, float(time)))
        if not groups:
            raise ValueError("No DIA-PTCR scans with a precursor isolation window were found.")
        self.groups = sorted(groups.items())

    def average(self, scans):
        if len(scans) == 1:
            return self.reader.get_single_scan(scans[0])

        # The range-based importer API can include intervening isolation windows.
        from UniDecImporter.Thermo.RawFileReader import DotNetArrayToNPArray, Extensions, ToleranceUnits
        from System import Int32
        from System.Collections.Generic import List

        source = self.reader.msrun.source
        scan_ids = List[Int32]()
        for scan in scans:
            scan_ids.Add(int(scan))
        options = Extensions.DefaultMassOptions(source)
        options.ToleranceUnits = ToleranceUnits.ppm
        options.Tolerance = 5.0
        average = Extensions.AverageScans(source, scan_ids, options)
        if average is None:
            raise ValueError(f"Thermo RAW could not average the selected scans ({scans[0]}–{scans[-1]}).")
        if source.GetScanStatsForScanNumber(int(scans[0])).IsCentroidScan:
            stream = average.CentroidScan
            masses = stream.Masses
        else:
            stream = average.SegmentedScan
            masses = stream.Positions
        return np.column_stack((DotNetArrayToNPArray(masses), DotNetArrayToNPArray(stream.Intensities)))

    def spectra(self):
        for (mz, width), entries in self.groups:
            scans, times = zip(*entries)
            yield self.average(scans), {
                SETPOINT: mz, WIDTH: width, "scan_numbers": np.asarray(scans), "scan_times": np.asarray(times),
                "scanstart": scans[0], "scanend": scans[-1],
                "timestart": times[0], "timeend": times[-1], "timemid": float(np.mean(times)),
                # UniChrom's native coordinate reader uses this legacy attribute.
                "retention_time": mz,
            }

    def traces(self):
        source = self.reader.msrun.source
        rows = []
        for (mz, _), entries in self.groups:
            stats = [source.GetScanStatsForScanNumber(scan) for scan, _ in entries]
            rows.append((mz, np.mean([s.TIC for s in stats]), np.mean([s.BasePeakIntensity for s in stats])))
        rows = np.asarray(rows)
        return rows[:, [0, 1]], rows[:, [0, 2]]
