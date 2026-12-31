"""Mass defect calculations, free of GUI code."""
import numpy as np

import unidec.tools as ud


def total_mass_defects(spectra, refmass, **settings):
    """Run ``kendrick_analysis`` on spectra that share an axis and add the results.

    Returns the defect projection of the sum, rows of nominal mass, defect, and normalized total, and
    one grid per spectrum. The grids share one scale, on which the largest value of all is one.
    """
    results = [ud.kendrick_analysis(spectrum, refmass, **settings) for spectrum in spectra]
    m1grid, m2grid = results[-1][2:4]
    grids = np.array([result[4] for result in results])
    maximum = np.amax(grids)
    if maximum > 0:
        grids /= maximum
    total = np.sum(grids, axis=0)
    maximum = np.amax(total)
    normalized = total / maximum if maximum > 0 else total
    data2d = np.transpose([np.ravel(m1grid), np.ravel(m2grid), np.ravel(normalized)])
    data1d = np.transpose([np.unique(m2grid), np.sum(total, axis=0)])
    return data1d, data2d, grids


def scaled_projections(grids):
    """Sum each grid over the nominal mass, then scale it so that its values run from zero to one."""
    projections = []
    for grid in grids:
        projection = np.sum(grid, axis=0)
        projection = projection - np.amin(projection)
        maximum = np.amax(projection)
        if maximum > 0:
            projection /= maximum
        projections.append(projection)
    return np.array(projections)


def _unpack(data2d):
    """Return the nominal mass axis, the defect axis, and the intensity grid from a flattened map."""
    x, y = np.unique(data2d[:, 0]), np.unique(data2d[:, 1])
    return x, y, data2d[:, 2].reshape((len(x), len(y)))


def fit_repeat_mass(data2d, refmass, threshold, fractional=False):
    """Fit a line through the strongest mass at each repeat number.

    Uses repeat numbers above ``threshold`` times the maximum, weighted by intensity. ``fractional``
    marks defects given as a fraction of the reference mass. Returns the repeat numbers, masses,
    and intensities used, and the slope and intercept, or None with fewer than two points.
    """
    x, y, z = _unpack(data2d)
    defect = y[np.argmax(z, axis=1)]
    if fractional:
        defect = defect * refmass
    masses = x + defect
    intensity = np.max(z, axis=1)
    numbers = ud.count_repeats(masses, intensity, refmass)
    keep = intensity > threshold * np.amax(intensity)
    numbers, masses, intensity = numbers[keep], masses[keep], intensity[keep]
    if len(numbers) < 2:
        return None
    return numbers, masses, intensity, np.polyfit(numbers, masses, 1, w=intensity)


def mean_mass_by_defect(data2d):
    """Return the defect axis and the mean nominal mass at each defect, using signal above 10% of its maximum."""
    x, y, z = _unpack(data2d)
    return y, [ud.center_of_mass(np.transpose([x, d])[d > np.amax(d) * 0.1])[0] for d in z.transpose()]


def extract_defects(axis, spectra, positions, method, window):
    """Extract every position from every spectrum, as a position by spectrum grid."""
    return np.array([[ud.data_extract(np.transpose([axis, spectrum]), x, method, window, zero_edge=False)
                      for spectrum in spectra] for x in positions])


def fit_defects(axis, spectra, positions, fitter, **settings):
    """Fit peaks at the positions in every spectrum.

    Returns a position by spectrum grid of areas, the fit parameters, and the fitted curves.
    """
    results = [fitter(np.transpose([axis, spectrum]), mds=positions, **settings) for spectrum in spectra]
    fits = [fit for fit, _ in results]
    return np.transpose([fit[:, -1] for fit in fits]), np.array(fits), np.array([curve for _, curve in results])


def free_and_bound(grid):
    """Return the first row and the sum of the others, each multiplied by its row number."""
    bound = grid[0] * 0
    for i in range(1, len(grid)):
        bound += grid[i] * i
    return np.array([grid[0], bound])
