"""Calculations for grids of mass combinations, free of GUI code."""
import numpy as np

import unidec.tools as ud


def get_kd(mutant, wt, n=0, l=1, temp=25, units="kJ"):
    if "kcal" in units:
        R = 1.98720425864083 / 1000.
    else:
        R = 8.31446261815324 / 1000.
    T = 273.15 + temp
    a = wt[n]
    al = wt[n + l]
    b = mutant[n]
    bl = mutant[n + l]
    kd = a * bl / (al * b)
    deltag = -R * T * np.log(kd)
    return kd, deltag, deltag / l


def scale_to_peak(data):
    """Divide by the maximum, unless there is no positive signal."""
    peak = np.max(data, initial=0)
    return data / peak if peak != 0 else data


def combination_masses(base, mass1, mass2, numbers1, numbers2):
    """Return grids of both numbers and of the mass of the base plus that many of each unit."""
    grid1, grid2 = np.meshgrid(numbers1, numbers2, indexing='ij')
    return grid1, grid2, base + grid1 * mass1 + grid2 * mass2


def extract_mass_grids(spectra, masses, method, window):
    """Extract every mass from every spectrum. The largest value of all spectra becomes one."""
    grids = np.zeros((len(spectra), *masses.shape))
    for i, data in enumerate(spectra):
        grids[i] = ud.data_extract_grid(data, masses, extract_method=method, window=window)
    return scale_to_peak(grids)


def average_position(grids, positions):
    """Return the intensity-weighted average position at each grid point, or zero without signal."""
    weight = np.sum(grids, axis=0)
    weighted = np.sum(grids * positions[:, None, None], axis=0)
    return np.divide(weighted, weight, out=np.zeros_like(weight), where=weight != 0)


def grid_to_triplets(grid1, grid2, values):
    """Return rows of both coordinates and the value for a 2D plot."""
    return np.transpose([np.ravel(grid1), np.ravel(grid2), np.ravel(values)])
