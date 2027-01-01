"""Calculations behind the Data Collector and UltraMeta windows, free of GUI code."""
import numpy as np

import unidec.tools as ud
from unidec.modules import IM_functions


def read_charge_range(path, allow_numz=False):
    """Return the first and last charge stored in a UniDec configuration file.

    ``allow_numz`` accepts older files that give the number of charges instead of ``endz``.
    """
    names = ("startz", "endz", "numz") if allow_numz else ("startz", "endz")
    with open(path, 'r') as f:
        charges = {fields[0]: int(fields[1]) for fields in map(str.split, f) if fields and fields[0] in names}
    startz = charges["startz"]
    if allow_numz and "endz" not in charges:
        return startz, startz + charges["numz"] - 1
    return startz, charges["endz"]


def select_charge_intensity(mass, massgrid, startz, endz, zstate):
    """Return the intensity on the mass axis from one charge or a range of native charge offsets.

    ``zstate`` is a charge such as ``"5"`` or an offset range such as ``"N-2:3"``. Both limits are included.
    """
    massgrid = np.reshape(massgrid, (len(mass), endz - startz + 1))
    if zstate[0] == "N":
        low, high = zstate[1:].split(':')
        low, high = sorted((float(low), float(high)))
        mgrid, zgrid = np.meshgrid(mass, np.arange(startz, endz + 1), indexing='ij')
        offsetgrid = ud.get_z_offset(mgrid, zgrid)
        return np.sum(massgrid * ((offsetgrid >= low) & (offsetgrid <= high)), axis=1)
    charge = int(zstate)
    if not startz <= charge <= endz:
        raise ValueError(f"Charge {charge} is outside {startz}–{endz}")
    return massgrid[:, charge - startz]


def prepare_spectrum(data, limits=(), normalize=False, scale=None):
    """Crop to inclusive limits, normalize to the maximum, and apply a scale factor, in that order."""
    if data.size == 0:
        data = np.empty((0, 2))
    if not ud.isempty(limits):
        data = data[(data[:, 0] >= limits[0]) & (data[:, 0] <= limits[1])]
    if normalize and len(data) and np.amax(data[:, 1]) != 0:
        data[:, 1] = data[:, 1] / np.amax(data[:, 1])
    if scale is not None:
        data[:, 1] = data[:, 1] * scale
    return data


def extract_targets(data, targets, method, window=None):
    """Extract one value per target. Values from targets joined by semicolons are added."""
    return [sum(ud.data_extract(data, float(x), method, window=window) for x in target.split(';'))
            for target in targets]


def normalize_rows(values):
    """Divide each row by its sum. Rows that sum to zero become zero."""
    sums = np.sum(values, axis=1)[:, None]
    return np.divide(values, sums, out=np.zeros_like(values, dtype=float), where=sums != 0)


def sum_spectra(grid):
    """Add spectra that share an axis. ``grid`` is spectrum by point by (x, intensity)."""
    return np.transpose([np.unique(grid[0, :, 0]), np.sum(grid[:, :, 1], axis=0)])


def spectra_to_triplets(grid, positions):
    """Return rows of x, spectrum position, and intensity for a 2D plot."""
    x, y = np.meshgrid(grid[0, :, 0], positions, indexing='ij')
    return np.transpose([np.ravel(x), np.ravel(y), np.ravel(np.transpose(grid[:, :, 1]))])


def charge_grid_triplets(axis, grid, startz, endz, limits=(), normalize=False, compress=0):
    """Return rows of x, charge, and intensity after optional cropping, normalization, and compression."""
    grid = np.reshape(grid, (len(axis), endz - startz + 1))
    xgrid, zgrid = np.meshgrid(axis, np.arange(startz, endz + 1), indexing='ij')
    if not ud.isempty(limits):
        keep = (axis >= limits[0]) & (axis <= limits[1])
        xgrid, zgrid, grid = xgrid[keep], zgrid[keep], grid[keep]
    if normalize:
        grid = grid / np.amax(grid)
    if compress > 1:
        xgrid, zgrid, grid = IM_functions.compress_2d(xgrid, zgrid, grid, compress)
    return np.transpose([np.ravel(xgrid), np.ravel(zgrid), np.ravel(grid)])


def precursor_weights(spectrum, centers, halfwidths):
    """Return relative MS1 signal for each isolation window.

    A zero width takes the nearest point. Otherwise, the signal strictly inside the window is integrated.
    """
    weights = []
    for center, width in zip(centers, halfwidths):
        if width == 0:
            weights.append(spectrum[ud.nearest(spectrum[:, 0], center), 1])
        else:
            inside = spectrum[(spectrum[:, 0] > center - width) & (spectrum[:, 0] < center + width)]
            weights.append(np.trapezoid(inside[:, 1], x=inside[:, 0]))
    weights = np.array(weights, dtype=float)
    if weights.size and np.amax(weights) > 0:
        weights /= np.amax(weights)
    return weights


def read_axis_value(attrs, name, default):
    """Return a spectrum's Variable 1 value and the stored name it came from.

    ``name`` is tried before the names used by older files. ``default`` replaces a missing or nonnumeric value.
    """
    source = next((key for key in (name, "var1", "Variable 1", "collision_voltage", "Collision Voltage")
                   if key in attrs), None)
    try:
        return float(attrs[source]), source
    except (KeyError, TypeError, ValueError):
        return default, source


def align_replicates(axes, extracts, charges, name=""):
    """Keep the x values that every replicate shares, in ascending order.

    When no value is shared, each value of the first replicate is averaged with the values of the
    others that lie closer than 20% of the median spacing, and the group is treated as one. Returns the shared axis and the matching extracts and charges
    for each replicate, or None when nothing can be aligned.
    """
    axes = [list(axis) for axis in axes]

    def shared():
        values, counts = np.unique(np.hstack(axes), return_counts=True)
        return values[counts == len(axes)]

    common = shared()
    if len(common) == 0:
        print("No consensus x values found for", name)
        print("X Values:", axes)
        print("Grouping x values that are close")
        steps = [np.diff(np.sort(axis)) for axis in axes if len(axis) > 1]
        if not steps or len(axes) < 2:
            print("Not enough x values to group, skipping")
            return None
        median_diff = np.median(np.concatenate(steps))
        print("Median Difference:", median_diff)
        cutoff = 0.2 * median_diff
        print("Cutoff for grouping:", cutoff)
        for i, x in enumerate(axes[0]):
            members = [(0, i)]
            for j, axis in enumerate(axes[1:], start=1):
                for k, x2 in enumerate(axis):
                    if np.abs(x - x2) < cutoff:
                        print(f"Grouping {x} and {x2} together")
                        members.append((j, k))
            average = np.mean([axes[j][k] for j, k in members])
            print(f"Average for group: {average}")
            for j, k in members:
                axes[j][k] = average
        common = shared()
        if len(common) == 0:
            return None

    aligned_extracts, aligned_charges = [], []
    for axis, extract, charge in zip(axes, extracts, charges):
        axis = np.array(axis)
        keep = np.isin(axis, common)
        if not np.all(keep):
            print("Removing some data points to take only consensus x values")
            print("X Values:", axis)
            print("Consensus:", common)
        order = np.argsort(axis[keep])
        aligned_extracts.append(extract[keep][order])
        aligned_charges.append(charge[keep][order])
    return common, aligned_extracts, aligned_charges
