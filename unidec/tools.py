"""General functions for spectra: loading, processing, peak detection, fitting, and mass defects."""

import os
import platform
import sys
import decimal
from copy import deepcopy
import zipfile
import fnmatch

import numpy as np
from numba import njit
from scipy.interpolate import interp1d
from scipy.interpolate import griddata
from scipy import signal
from scipy import stats

from unidec.modules.extraction import (
    auto_peak_width,
    autocorr,
    center_of_mass,
    data_extract,
    data_extract_grid,
    extract_from_data_matrix,
    extractchoices,
    integrate,
    localmax,
    localmax2,
    localmaxpos,
    normalize_extracts,
    simple_extract,
    stepmax,
    weighted_std,
)
from unidec.modules.fileio import (
    commonprefix,
    dataexport,
    dataexportbin,
    get_unidec_output_path,
    get_unidec_output_path_from_header,
    match_dirs_recursive,
    match_files,
    match_files_recursive,
    savetxt,
    zip_folder,
    zipdir,
)
from unidec.modules.ffttools import (
    double_fft_diff,
    fft,
    fft_diff,
    fft_process,
    pad_data,
    pad_data_length,
    pad_two_power,
    rfft,
    win_fft_diff,
    win_fft_grid,
    win_fft_grid_single,
    windowed_fft,
    windowed_fft_single,
)
# Re-export the fitting names historically available through unidec.tools.
from unidec.modules.fitting import (
    binomial,
    binomial_fit,
    complex_poisson,
    const,
    exp_decay,
    exp_fit,
    fit_peak,
    gaussfit,
    isolated_peak_fit,
    ldis,
    ldis_fit,
    lin_fit,
    logistic,
    mperror,
    mpinit,
    multipoisson,
    ndis,
    ndis_fit,
    ndis_std,
    poisson,
    poisson_fit,
    poly_fit,
    psfit,
    sig_fit,
    splitdis,
    splitdis_fit,
    voigt,
    voigt_fit,
    weighted_std_2,
)
from unidec.modules.matchtools import (
    combine,
    combine_all,
    get_glyco_indexes,
    index_to_oname,
    lengths,
    make_all_matches,
    make_isolated_match,
    match,
    nearestunsorted,
    pair_glyco_matches,
)
# Keep these imports for existing research scripts.
from unidec.modules.plotting.color_utils import get_luminance, make_alpha_cmap
from unidec.modules.preprocessing import (
    calc_local_mins,
    datachop,
    datacompsub,
    dataprep,
    datasimpsub,
    detectoreff,
    dtype,
    gaussian_backgroud_subtract,
    gsmooth,
    intensitythresh,
    intensitythresh_del,
    intensitythresh_sub,
    linear_interpolation,
    linearize,
    lintegrate,
    linterpolate,
    nearest,
    nonlinear_axis,
    nonlinearize,
    normalize,
    peakdetect,
    peakdetect_nonlinear,
    polynomial_background_subtract,
    remove_middle_zeros,
    remove_noise,
    removeduplicates,
    savgol,
    savgol_background_subtract,
    smash,
)

from unidec.modules.reconstruction import (
    cconv,
    conv_peak_shape_kernel,
    fix_double_zeros,
    make_peak_shape,
    makeconvspecies,
    nonlinstickconv,
    stickconv,
    sticks_only,
)


# ...............................
#
# Constants
#
# .................................

is_64bits = sys.maxsize > 2 ** 32
protmass = 1.007276467
oxmass = 15.994914

luminance_cutoff = 135


# ..........................
#
# Utility Functions
#
# ..................................

def smartdecode(string):
    """Decode bytes to a string. Return any other value unchanged."""
    try:
        string = string.decode()
    except:
        pass
    return string


def isempty(thing):
    """
    Checks wether the thing, a list or array, is empty
    :param thing: Object to check
    :return: Boolean, True if not empty
    """
    try:
        if np.asarray(thing, dtype=object).size == 0 or thing is None:
            out = True
        else:
            out = False
    except (TypeError, ValueError, AttributeError):
        print("Error testing emptiness")
        out = False
    return out


def string_to_value(s):
    """
    Try to convert string to float.
    :param s: String
    :return: Float if possible. Otherwise, empty string.
    """
    try:
        v = float(s)
        return v
    except (ValueError, TypeError):
        return ""


def simp_string_to_value(s):
    """
    Try to convert string to float. Raise False if not possible.
    :param s: String
    :return: Float if possible. Otherwise, False
    """
    try:
        v = float(s)
        return v
    except (ValueError, TypeError):
        return False


def string_to_int(s, default=False):
    """
    Try to convert string to integer.
    :param s: String
    :param default: Value to return if the conversion fails
    :return: Integer if possible. Otherwise, default
    """
    try:
        v = int(s)
        return v
    except (ValueError, TypeError):
        return default


def strip_char_from_string(s, char):
    """
    Strip a character from a string
    :param s: String
    :param char: Character to strip
    :return: String without character
    """
    return s.replace(char, "")


def decimal_formatter(a, template):
    """Format ``a`` with as many decimal places as ``template`` uses.

    Whole-number templates drop the decimals of ``a`` and add thousands separators.
    """
    dec = decimal.Decimal(str(template).rstrip("0"))
    dec2 = dec.as_tuple().exponent
    if dec2 == 0:
        label = "{:,}".format(int(a))
    else:
        label = "%g" % round(a, -dec2)
    return label


def round_to_nearest(n, m):
    """Round ``n`` to the nearest multiple of ``m``. Halfway values round up."""
    r = n % m
    return n + m - r if r + r >= m else n - r


def safedivide(a, b):
    """
    Divide numpy arrays b from a. Define a/0=0 to avoid zero division error.
    :param a: Numerator
    :param b: Denominator
    :return: a/b
    """
    c = deepcopy(b)
    c[b != 0] = a[b != 0] / b[b != 0]
    return c


def count_repeats(masses, intensities, repeat):
    """Return the number of repeat masses in each mass, counted from the most intense one.

    Any leftover mass, such as an end group, cancels in the differences. Only the count of the most
    intense mass is rounded with it, so all counts can be off by the same whole number.
    """
    masses = np.asarray(masses, dtype=float)
    tallest = masses[np.argmax(intensities)]
    return np.rint((masses - tallest) / repeat) + np.rint(tallest / repeat)


def safedivide1(a, b):
    """Divide two scalars, returning 0 when ``b`` is 0. Use ``safedivide`` for arrays."""
    if b != 0:
        return a / b
    else:
        return a * 0


def weighted_avg(values, weights):
    """Return the weighted average of ``values``, or 0 when the weights sum to 0."""
    if np.sum(weights) == 0:
        return 0
    return np.average(values, weights=weights)


def mass_weighted_average(value, weights):
    """Return sum(w * m^2) / sum(w * m), the mass-average molar mass (Mw) for masses m and intensities w."""
    return np.sum(weights * np.power(value, 2)) / np.sum(weights * value)


def polydispersity_index(massdat):
    """Return Mw / Mn for an N x 2 array of mass (Da) and intensity."""
    number_average_molar_mass = weighted_avg(massdat[:, 0], massdat[:, 1])
    mass_average_molar_mass = mass_weighted_average(massdat[:, 0], massdat[:, 1])
    pdi = mass_average_molar_mass / number_average_molar_mass
    return pdi


def interp_pos(array, target):
    """
    On a given array, interpolate the position of the target
    :param array: Array
    :param target: Value
    :return: Interpolated index of value in array.
    """
    indexes = np.arange(0, len(array))
    f = interp1d(array, indexes)
    out = f(target)
    return out


def interp_val(data, target):
    """
    On a given array, interpolate the value of the target
    :param data: data array
    :param target: Value
    :return: Interpolated index of value in array.
    """
    f = interp1d(data[:, 0], data[:, 1])
    out = f(target)
    return out


def get_z_offset(mass, charge):
    """
    For a given mass and charge combination, calculate the charge offset parameter.
    :param mass: Mass in Da
    :param charge: Charge State
    :return: Difference between charge and predicted native charge of the mass
    """
    nativez = predict_charge(mass)
    return charge - nativez


nativez_coefficients = [0.0467, 0.533]  # Coefficients for the native charge prediction formula


def predict_charge(mass):
    """
    Give predicted native charge state of species of defined mass
    https://ora.ox.ac.uk/objects/uuid%3A80bc4bde-76f2-49e0-bbef-bbb9dfc2e1c0
    :param mass: Mass in Da
    :return: Float, predicted average native charge state
    """
    a, b = nativez_coefficients
    nativez = a * (mass ** b)
    return nativez


def simchargefit(x2):
    """Return the predicted average native charge for each mass (Da) in ``x2``."""
    fit = [predict_charge(i) for i in x2]
    return np.array(fit)


def simchargefit_mz(mzs):
    """
    Fit the native charge state for a given m/z value.
    :param mzs: m/z values
    :return: Predicted native charge states
    """
    fit = [predict_charge_from_mz(i) for i in mzs]
    return np.array(fit)


def predict_charge_from_mz(mz):
    """
    Predict the native charge state from m/z value.
    :param mz: m/z value
    :return: Predicted native charge state
    """
    a, b = nativez_coefficients
    mass = predict_mass_from_mz(mz)
    nativez = a * (mass ** b)
    return nativez


def predict_mass_from_mz(mz):
    """
    Predict the native mass from a given m/z value.
    :param mz: m/z value
    :return: Predicted mass in Da
    """
    a, b = nativez_coefficients
    mass = (mz * a) ** (1 / (1 - b))
    return mass


def predict_mz_from_mass(mass):
    """
    Predict the native m/z value from a given mass.
    :param mass: Mass in Da
    :return: Predicted m/z value
    """
    a, b = nativez_coefficients
    naitvemz = 1 / a * (mass ** (1 - b))
    return naitvemz


def get_tvalue(dof, ci=0.99):
    """
    Get t-value for a given degrees of freedom and confidence interval
    :param dof: Degrees of freedom
    :param ci: Confidence interval level (default is 0.99, 99% confidence)
    :return: T value
    """
    return stats.t.isf((1 - ci) / 2., dof)


def get_zvalue(ci=0.99):
    """
    Get z-value for area under a Gaussian for a given confidence level
    :param ci: Confidence interval level (default is 0.99, 99% confidence)
    :return: Z-value
    """
    return stats.norm.isf((1 - ci) / 2.)


def limit_data(data, start, end):
    """Return a copy of the rows with ``start <= x < end``, where x is the first column."""
    boo1 = data[:, 0] < end
    boo2 = data[:, 0] >= start
    intdat = data[np.all([boo1, boo2], axis=0)]
    return intdat


def _kendrick_components(scaled_mass, centermode):
    """Return the nominal repeat count and fractional defect."""
    if centermode == 1:
        nominal = np.floor(scaled_mass)
    else:
        nominal = np.round(scaled_mass)
    return nominal, scaled_mass - nominal


def simple_mass_defect(mass, refmass, centermode=1, normtype=1):
    """Return the residual from an integer multiple of a positive repeat mass.

    Select flooring with ``centermode=1`` or nearest-integer rounding with
    ``centermode=0``. The residual is in mass units for ``normtype=1``
    and fractional otherwise.
    """
    if refmass == 0:
        print("Error: Reference Mass is 0.")
        return None, None, None, None, None
    kmass = float(mass) / float(refmass)
    _, md = _kendrick_components(kmass, centermode)
    if normtype == 1:
        md = md * refmass
    return md


def kendrick_analysis(massdat, kendrickmass, centermode=1, nbins=50, transformmode=1, xaxistype=1, massrange=None):
    """Map a mass/intensity distribution onto nominal mass and defect axes.

    Pass an ascending mass axis and a positive repeat mass. Use
    ``transformmode=0`` to sum intensities into bins or ``1`` to interpolate.
    Integration treats an omitted intensity column as zero signal. A grid
    with a nonzero maximum is normalized to that maximum.
    ``xaxistype=0`` gives fractional defects and ``1`` gives mass-unit defects.

    Returns
    -------
    tuple of numpy.ndarray
        The two-column defect projection, the flattened three-column map,
        and aligned nominal mass, defect, and intensity grids. Each grid
        has one row per nominal repeat count and ``nbins`` columns.
    """
    # Calculate Defects for Deconvolved Masses
    if kendrickmass == 0:
        print("Error: Kendrick mass is 0.")
        return None, None, None, None, None
    if massrange is not None:
        massdat = datachop(massdat, massrange[0], massrange[1])
    xaxis = massdat[:, 0]
    kmass = np.array(xaxis) / float(kendrickmass)
    nominalkmass, kmdefectexact = _kendrick_components(kmass, centermode)
    # Linearize
    defects = np.linspace(np.amin(kmdefectexact), np.amax(kmdefectexact), int(nbins), endpoint=True)
    nominal = np.unique(nominalkmass)
    m1grid, m2grid = np.meshgrid(nominal, defects, indexing='ij')

    # Get Intensities
    igrid = np.zeros((len(nominal), len(defects)))
    if transformmode == 1:
        # Interpolation
        f = interp1d(massdat[:, 0], massdat[:, 1], bounds_error=False, fill_value=0)
        for j in range(0, len(nominal)):
            for k in range(0, len(defects)):
                nommass = nominal[j]
                defect = defects[k]
                mass = (nommass + defect) * kendrickmass
                intensity = f(mass)
                igrid[j, k] = intensity
    else:
        # Integration
        intensities = massdat[:, 1] if massdat.shape[1] > 1 else np.zeros(len(kmass))
        for j in range(0, len(kmass)):
            nommass = nominalkmass[j]
            defect = kmdefectexact[j]
            pos = nearest(defects, defect)
            pos2 = nearest(nominal, nommass)
            igrid[pos2, pos] += intensities[j]
    max_intensity = np.amax(igrid)
    if max_intensity != 0:
        igrid /= max_intensity

    # Write Outputs
    if xaxistype == 0:
        factor = 1
    else:
        factor = kendrickmass

    m1grid *= kendrickmass
    m2grid *= factor
    data2 = np.transpose([np.ravel(m1grid), np.ravel(m2grid), np.ravel(igrid)])
    data1 = np.column_stack((m2grid[0], np.sum(igrid, axis=0)))

    return data1, data2, m1grid, m2grid, igrid


def solve_for_mass(mz1, mz2, adductmass=1.007276467):
    """
    Simple function to solve for mass from two adjacent charge state peaks in m/z.
    :param mz1: Smaller m/z value (charge = z1)
    :param mz2: Larger m/z value (charge = z2 = z1 - 1)
    :param adductmass: Mass of electrospray adduct (default = Hydrogen)
    :return: mass, z1, z2
    """
    z2 = np.round((mz1 - adductmass) / (mz2 - mz1))
    mass = z2 * (mz2 - adductmass)
    return mass, z2 + 1, z2


def mergedata(data1, data2):
    """
    Uses a 1D intepolation to merge the intensity of data2 into the axis of data1
    :param data1: Reference data (N x 2 array)
    :param data2: Data to merge (M x 2 array)
    :return: data2 interpolated into the same axis as data1 (N x 2)
    """
    f = interp1d(data2[:, 0], data2[:, 1], bounds_error=False, fill_value=0)
    intx = data1[:, 0]
    inty = f(intx)
    newdat = np.column_stack((intx, inty))
    return newdat


def mergedata2d(x1, y1, x2, y2, z2, method="linear"):
    """
    Uses a 2D interpolation to merge a 2D grid of data from one set of axes to another.

    Requires rectangular grids of all inputs such as might be created by numpy.meshgrid.
    :param x1: Reference x-value grid (N x M)
    :param y1: Reference y-value grid (N x M)
    :param x2: Data x-value grid (N2 x M2)
    :param y2: Data y-value grid (N2 x M2)
    :param z2: Data intensity grid (N2 x M2)
    :param method: Interpolation method for scipy griddata: "nearest", "linear", or "cubic"
    :return: z2 interpolated onto x1 y1 2D grid (N x M)
    """
    oldx = np.ravel(x2)
    oldy = np.ravel(y2)
    newx = np.ravel(x1)
    newy = np.ravel(y1)
    zout = griddata(np.transpose([oldx, oldy]), np.ravel(z2), (newx, newy), method=method, fill_value=0)
    return zout


# ........................................
#
# Data Processing
#
# ..........................................................


def auto_noise_level(datatop, buffer=10):
    """Estimate a noise cutoff from the ends of a spectrum.

    Return the mean plus five standard deviations of the first and last ``buffer`` intensities.
    ``datatop`` is an N x 2 array of x and intensity.
    """
    ndat = np.ravel([datatop[:buffer, 1], datatop[-buffer:, 1]])
    std = np.std(ndat)
    mean = np.mean(ndat)
    return mean + 5 * std


def noise_level2(ticdat, percent=0.75, number_stddevs=3):
    """Estimate a noise cutoff from the weakest points of an N x 2 array.

    Return the mean plus ``number_stddevs`` standard deviations of the intensities at or below the
    ``percent`` quantile, given as a fraction from 0 to 1.
    """
    sdat = np.sort(ticdat[:, 1])
    index = round(len(sdat) * percent)
    cutoff = sdat[index]
    below = ticdat[:, 1] <= cutoff
    noise = ticdat[below, 1]
    noise = np.std(noise) * number_stddevs + np.mean(noise)
    return noise


def average_bin_size(datatop):
    """Return the average spacing between neighboring x values of an N x 2 array."""
    diffs = np.diff(datatop[:, 0])
    return np.average(diffs)


def cal_data(datatop, poly_coeff=None):
    """Recalibrate the first column of ``datatop`` in place and return the same array.

    ``poly_coeff`` lists polynomial coefficients from the highest power down, as used by ``np.polyval``.
    The default is a fixed correction made for one negative-mode data set, so supply your own.
    """
    if poly_coeff is None:
        poly_coeff = [1.54101412e-08, 1.00077531e+00, 1.86397570e-02]
        # This is a default value for when our neg mode went crazy
    datatop[:, 0] = np.polyval(poly_coeff, datatop[:, 0])
    return datatop



def linear_axis(raw_data):
    """Build an evenly spaced axis that covers ``raw_data``, using its smallest spacing.

    Return the new axis, the unique values of ``raw_data`` snapped to that spacing, and all of
    ``raw_data`` snapped to it. The input is not changed.
    """
    # Get the sparse data
    sparse_data = np.unique(raw_data)
    # Find the sample rate
    sample_rate = np.amin(np.diff(sparse_data))
    # Setup the new axis
    min = np.amin(sparse_data)
    max = np.amax(sparse_data)
    newaxis = np.arange(min, max + sample_rate, sample_rate)
    # Round the old axis to match the new. Otherwise, small differences will be deadly
    oldraw = np.round((raw_data - min) / sample_rate) * sample_rate + min
    oldaxis = np.unique(oldraw)
    return newaxis, oldaxis, oldraw


def mergedata2dexact(x1, y1, x2, y2, z2):
    """Place the intensities ``z2`` onto a larger set of points, filling the rest with 0.

    All inputs are flat arrays. Each (x2, y2) point must appear exactly in (x1, y1), and both sets
    must list their shared points in the same order. Return an array the length of ``x1``.
    """
    p1 = np.vectorize(complex)(x1, y1)
    p2 = np.vectorize(complex)(x2, y2)
    boo3 = np.isin(p1, p2)

    z1 = np.zeros_like(x1)
    z1[boo3] = z2
    return z1


def unsparse(rawdata):
    """Expand sparse ion mobility data into a full, evenly spaced grid.

    ``rawdata`` is an N x 3 array of m/z, arrival time, and intensity, ordered by m/z and then arrival
    time. Its first two columns are changed in place to match the new axes. Return the full grid in
    the same three-column form and an N x 2 spectrum summed over arrival time.
    """
    # Create new axes
    mzaxis2, mzaxis, rawdata[:, 0] = linear_axis(rawdata[:, 0])
    dtaxis2, dtaxis, rawdata[:, 1] = linear_axis(rawdata[:, 1])

    # Create new grids
    mzaxis2grid, dtaxis2grid = np.meshgrid(mzaxis2, dtaxis2, sparse=False, indexing='ij')

    # Unsparse
    ints2 = mergedata2dexact(np.ravel(mzaxis2grid), np.ravel(dtaxis2grid), rawdata[:, 0], rawdata[:, 1], rawdata[:, 2])

    # Wrap everything together
    rawdata3 = np.transpose([np.ravel(mzaxis2grid), np.ravel(dtaxis2grid), ints2])

    # Create 1D sum
    intgrid = ints2.reshape((len(mzaxis2), len(dtaxis2)))
    rawdata = np.transpose([mzaxis2, np.sum(intgrid, axis=1)])

    return rawdata3, rawdata


def sparse(rawdata):
    """Return the rows of an N x 3 array with nonzero intensity in the third column."""
    boo1 = rawdata[:, 2] != 0
    return rawdata[boo1]


def fake_log(data, percent=50):
    """Return log10 of ``data`` shifted to start at 0, for display.

    Values below the ``percent`` percentile of the positive intensities are raised to that value
    first, which avoids the log of 0. The input is not changed.
    """
    nonzerodata = data[data > 0]
    l1 = len(nonzerodata)
    sdat = np.sort(np.ravel(nonzerodata))
    index = round(l1 * percent / 100.)
    non_zero_min = sdat[index]
    newdata = np.log10(np.clip(data, non_zero_min, np.amax(data)))
    newdata -= np.amin(newdata)
    return newdata


def smash2d(data, midpoint, window, ymidpoint, ywindow):
    """Set intensities to 0 inside a rectangle, and return the same array.

    ``data`` is an N x 3 array of x, y, and intensity, and is changed in place. The rectangle extends
    ``window`` and ``ywindow`` to each side of the midpoints, not including the edges.
    """
    # Set all the data from midpoint-window to midpoint+window to zero
    b1 = data[:, 0] > midpoint - window
    b2 = data[:, 0] < midpoint + window
    b3 = np.logical_and(b1, b2)

    b1 = data[:, 1] > ymidpoint - ywindow
    b2 = data[:, 1] < ymidpoint + ywindow
    b4 = np.logical_and(b1, b2)

    b5 = np.logical_and(b3, b4)

    data[b5, 2] = 0
    return data


def dataremove(data, minmz, maxmz):
    """
    Remove data points inside the specified m/z range.
    :param data: Data array (N x 2)
    :param minmz: Minimum m/z value
    :param maxmz: Maximum m/z value
    :return: Data array with points inside the range removed
    """
    boo1 = data[:, 0] >= minmz
    boo2 = data[:, 0] <= maxmz
    boo3 = np.logical_and(boo1, boo2)
    data[boo3, 1] = 0 # np.amin(data[boo3, 1])  # Set to minimum value
    return data


def mergepeaks(peaks1, peaks2, window):
    """
    Merge a test list of peaks to a reference list.

    Each peak in peaks2 is matched to the closest peak in peak1.
    If it within some defined threshold, the new peak replaces that closes peak in the matched list.
    If no new peaks are matched to a reference peak, that peaks mass is unchanged but intensity is set to 0.

    :param peaks1: Reference peaks (P x 2)
    :param peaks2: Test peaks (R x 2)
    :param window: Tolerance window of the x values
    :return: Intensity of peaks2 matched to values of peaks1 (P x 2)
    """
    newpeaks = deepcopy(peaks1)
    newpeaks[:, 1] = newpeaks[:, 1] * 0
    for peak in peaks2:
        i = np.argmin(abs(peaks1[:, 0] - peak[0]))
        minval = np.amin(abs(peaks1[:, 0] - peak[0]))
        closest = np.sort(np.abs(peaks2[:, 0] - peaks1[i, 0]))[0]
        if minval < window and minval == closest:
            newpeaks[i] = peak
    return newpeaks


def make_peaks_mztab(mzgrid, pks, adductmass, index=None):
    """
    For each peak in pks, get the charge state distribution.

    The intensity at each charge state is determined from mzgrid and stored in a list as peak.mztab.
    An array of the results is also output to help speed up make_peaks_mztab_spectrum

    :param mzgrid: 2D grid of m/z vs charge (N x Z)
    :param pks: Peaks object (length P)
    :param adductmass: Mass of electrospray adduct.
    :param index: If None, sets peak.mztab. Otherwise, appends the result to the list in peak.mztab.
    :return: P x Z x 3 array of (m/z, intensity, index of the nearest m/z)
    """
    xvals = np.unique(mzgrid[:, 0])
    xmin = np.amin(xvals)
    xmax = np.amax(xvals)
    yvals = np.unique(mzgrid[:, 1])
    xlen = len(xvals)
    ylen = len(yvals)
    newgrid = np.reshape(mzgrid[:, 2], (xlen, ylen))
    plen = pks.plen
    ftab = [interp1d(xvals, newgrid[:, k]) for k in range(0, ylen)]
    mztab = [[makespecfun(i, k, pks.masses, adductmass, yvals, xvals, ftab, xmax, xmin) for k in range(0, ylen)] for i
             in range(0, plen)]
    if index is None:
        for i in range(0, plen):
            pks.peaks[i].mztab = np.array(mztab[i])
    else:
        for i in range(0, plen):
            pks.peaks[i].mztab.append(np.array(mztab[i]))
    return np.array(mztab)


def makespecfun(i, k, peaks_masses, adductmass, charges, xvals, ftab, xmax, xmin):
    """
    Small helper function to speed things up. May be more better way to do this, but I found this to be fastest.
    :param i: peak mass index
    :param k: charge index
    :param peaks_masses: peak masses list
    :param adductmass: Adduct mass
    :param charges: charge list
    :param xvals: x-values from data
    :param ftab: List of interpolation functions
    :param xmax: Maximum x value
    :param xmin: Minimum x value
    :return: Array of [m/z, intensity, index of the nearest x-value]. The intensity is 0 outside of the x range.
    """
    intx = np.true_divide((peaks_masses[i] + adductmass * charges[k]), charges[k])
    if xmin < intx < xmax:
        f = ftab[k]
        inty = f(intx)
    else:
        inty = 0
    pos = nearest(xvals, intx)
    return np.array([intx, inty, pos])


def make_peaks_mztab_spectrum(mzgrid, pks, data2, mztab, index=None):
    """
    Used for plotting the dots in plot 4.

    Perform the same things as make_peaks_mztab, but instead of using the deconvolved intensities,
    it takes the intensity directly from the spectrum.

    :param mzgrid: m/z grid (N x Z)
    :param pks: Peaks object
    :param data2: Processed data 1D
    :param mztab: Prior mztab from make_peaks_mztab
    :param index: If None, sets peak.mztab2. Otherwise, uses entry number index of the list in peak.mztab and appends
        the result to peak.mztab2.
    :return: mztab but with intensities replaced by value at the spectrum.
    """
    zvals = np.unique(mzgrid[:, 1])
    zlen = len(zvals)
    plen = pks.plen
    mztab2 = deepcopy(mztab)

    if index is None:
        mztab2[:, :, 1] = [[data2[int(pks.peaks[i].mztab[k, 2]), 1] for k in range(0, zlen)] for i in range(0, plen)]
        for i in range(0, plen):
            pks.peaks[i].mztab2 = np.array(mztab2[i])
    else:
        mztab2[:, :, 1] = [[data2[int(pks.peaks[i].mztab[index][k, 2]), 1] for k in range(0, zlen)] for i in
                           range(0, plen)]
        for i in range(0, plen):
            pks.peaks[i].mztab2.append(np.array(mztab2[i]))

    return mztab2


# ...........................................................
#
# Peak Shape Tools
#
# ........................................................................


def get_autocorr_ratio(data):
    """Return the normalized autocorrelation of the intensities at a shift of one point.

    Profile data change slowly from point to point and give values near 1. Centroided data give
    low values. ``data`` is an N x 2 array.
    """
    # evaluate a 1 dimensional merged array ratio to check if a dataset is centroided
    # If ratio >= 0.5, it is more than likely NOT centroided
    # otherwise it probably is
    if len(data) < 2:
        return 0.0
    if len(data) == 2:
        counts = np.asarray(data[:, 1], dtype=float)
        total = np.dot(counts, counts)
        return counts[0] * counts[1] / total if total else 0.0
    corry = signal.fftconvolve(data[:, 1], data[:, 1][::-1], mode='same')

    if np.amax(corry) != 0:
        corry /= np.amax(corry)

    maxindex = np.argmax(corry)
    ratio = corry[maxindex + 1]
    return ratio


def is_centroided(data, cutoff=0.5):
    """Return True if ``get_autocorr_ratio`` is below ``cutoff``, which suggests centroided data."""
    ratio = get_autocorr_ratio(data)
    return ratio < cutoff


def calc_FWHM(peak, data, factor=0.5):
    """Measure the width of a peak at ``factor`` times its height.

    Use the data point nearest to ``peak`` as the apex, and move outward to the first point at or below
    the cutoff on each side, or to the end of the data. Points are not interpolated. ``data`` is an
    N x 2 array sorted by x. Return the width and the [lower, upper] x values.
    """
    index = nearest(data[:, 0], peak)
    int = data[index, 1]
    leftwidth = 0
    rightwidth = 0
    counter = 1
    leftfound = False
    rightfound = False
    while rightfound is False or leftfound is False:
        if leftfound is False:
            if index - counter < 0:
                leftfound = True
            elif data[index - counter, 1] <= int * factor:
                leftfound = True
                leftwidth += 1
            else:
                leftwidth += 1
        if rightfound is False:
            if index + counter >= len(data):
                rightfound = True
            elif data[index + counter, 1] <= int * factor:
                rightfound = True
                rightwidth += 1
            else:
                rightwidth += 1
        counter += 1

    indexstart = index - leftwidth
    indexend = index + rightwidth

    FWHM = data[indexend, 0] - data[indexstart, 0]
    return FWHM, [data[indexstart, 0], data[indexend, 0]]


def peaks_error_FWHM(pks, data, level=0.5):
    """
    Calculate the FWHM and centroid of each peak in pks.

    Finds the points on the left and right of each peak where the data drop to the set level. If one side is much wider
    than the other, it is shortened and the peak is flagged with badFWHM. Sets errorFWHM, intervalFWHM, badFWHM, and
    centroid on each peak.

    :param pks: Peaks object
    :param data: self.data.massdat
    :param level: Fraction of the peak height where the width is measured
    :return: None
    """
    pmax = np.amax([p.height for p in pks.peaks])
    try:
        datamax = np.amax(np.asarray(data)[:, 1])
    except:
        datamax = 0
    try:
        div = datamax / pmax
    except:
        div = 1
    for p in pks.peaks:
        int = p.height
        index = nearest(data[:, 0], p.mass)
        leftwidth = 0
        rightwidth = 0
        counter = 1
        leftfound = False
        rightfound = False
        val = (int * div) * level
        while rightfound is False or leftfound is False:
            if leftfound is False and index - counter >= 0:
                if data[index - counter, 1] <= val:
                    leftfound = True
                    leftwidth += 1
                else:
                    leftwidth += 1
            else:
                leftfound = True
            if rightfound is False and index + counter < len(data):
                if data[index + counter, 1] <= val:
                    rightfound = True
                    rightwidth += 1
                else:
                    rightwidth += 1
            else:
                rightfound = True
            counter += 1

        indexstart = index - leftwidth
        indexend = index + rightwidth

        mlow = data[indexstart, 0]
        mhigh = data[indexend, 0]

        p.errorFWHM = mhigh - mlow
        p.intervalFWHM = [mlow, mhigh]

        diff = np.abs(np.array(p.intervalFWHM) - p.mass)
        r = safedivide1(diff, p.errorFWHM)
        # Check to make sure that the FWHM is symmetric. If not, flag it and bring things back.
        cutoff = 0.75
        if r[0] > cutoff:
            mlow = p.mass - diff[1] * cutoff / (1 - cutoff)
            p.errorFWHM = mhigh - mlow
            p.intervalFWHM = [mlow, mhigh]
            p.badFWHM = True
            pass
        elif r[1] > cutoff:
            mhigh = p.mass + diff[0] * cutoff / (1 - cutoff)
            p.errorFWHM = mhigh - mlow
            p.intervalFWHM = [mlow, mhigh]
            p.badFWHM = True
            pass
        else:
            p.badFWHM = False

        start = p.intervalFWHM[0]
        end = p.intervalFWHM[1]
        p.centroid = center_of_mass(data, start, end)[0]
        # print("Apex:", p.mass, "Centroid:", p.centroid, "FWHM Range:", p.intervalFWHM)
    pks.centroids = np.array([p.centroid for p in pks.peaks])
    pks.fwhms = np.array([p.errorFWHM for p in pks.peaks])


def peaks_error_mean(pks, data, ztab, massdat, config):
    """
    Calculate the error of each peak from its masses at different charge states.

    For each peak, finds the local max at each charge state and takes the weighted standard deviation of their masses.
    Charge states below 1% of the largest are left out. Sets errormean, errormasses, and errorints on each peak.

    :param pks: Peaks object
    :param data: self.data.massgrid
    :param ztab: self.data.ztab
    :param massdat: self.data.massdat
    :param config: self.config
    :return: None
    """
    # Reshape the data
    length = len(data) / len(ztab)
    data2 = data.reshape(int(length), len(ztab))
    # Loop over each peak
    for pk in pks.peaks:
        # Set the window as 2 x FWHM if possible
        window = config.peakwindow
        if pk.errorFWHM > 0:
            window = 2 * pk.errorFWHM

        # Grab a slice of the data around the peak mass
        index = nearest(massdat[:, 0], pk.mass)
        startindmass = nearest(massdat[:, 0], massdat[index, 0] - window)
        endindmass = nearest(massdat[:, 0], massdat[index, 0] + window)
        data3 = data2[startindmass:endindmass]

        # Get the peak mass and intensity at each charge state
        masses = []
        ints = []
        for z in range(0, len(ztab)):
            tmparr = data3[:, z]
            ints.append(np.amax(tmparr))
            masses.append(massdat[startindmass + np.argmax(tmparr), 0])

        # Convert to Arrays
        ints = np.array(ints)
        masses = np.array(masses)

        # Set a 1% Threshold
        b1 = ints > 0.01 * np.amax(ints)
        # Calculate weighted standard deviation
        std = weighted_std(masses[b1], ints[b1])

        # Set the parameters
        pk.errormean = std
        pk.errormasses = masses
        pk.errorints = ints
    pass


def subtract_and_divide(pks, basemass, refguess, outputall=False):
    """Estimate the repeat mass from peaks that share a base mass.

    Subtract ``basemass`` from each peak mass, then divide by the nearest whole number of ``refguess``
    units. All masses are in Da. Ignored peaks and peaks with no repeats are skipped. Each peak used
    gets its repeat count in ``sdnum`` and its repeat mass in ``sdval``.

    Return the average repeat mass weighted by peak height. With ``outputall=True``, also return lists
    of the repeat masses, heights, counts, and peak masses.
    """
    avgmass = []
    ints = []
    nums = []
    masses = []
    for p in pks.peaks:
        if p.ignore == 0:
            mass = p.mass - basemass
            num = np.round(mass / float(refguess))
            if num != 0:
                avg = mass / num
                avgmass.append(avg)
                ints.append(p.height)
                nums.append(num)
                masses.append(p.mass)
                p.sdnum = num
                p.sdval = avg

    average = np.average(avgmass, weights=ints)
    if outputall:
        return average, avgmass, ints, nums, masses
    return average


def calc_swoop(sarray, adduct_mass=1):
    """Calculate the m/z and charge outline of one mass in an m/z vs. charge plot.

    ``sarray`` holds the middle m/z, middle charge, charge spread, and number of charge states to
    include on each side. Return arrays of m/z, charge, upper charge limit, and lower charge limit.
    """
    mz_mid, z_mid, z_spread, z_width = sarray
    z_mid = np.round(z_mid)
    z_width = np.round(z_width)
    mass = mz_mid * z_mid - adduct_mass * z_mid
    minz = z_mid - z_width
    maxz = z_mid + z_width
    z = np.arange(minz, maxz + 1)
    mz = (mass + adduct_mass * z) / z

    zup = np.round(z + z_spread)
    zdown = np.round(z - z_spread)

    return mz, z, zup, zdown


def get_swoop_mz_minmax(mz, i):
    """Return the lower and upper m/z limits for entry ``i``, halfway to its neighbors.

    ``mz`` must be in descending order, as returned by ``calc_swoop``.
    """
    if i == 0:
        mzmax = mz[i]
    else:
        mzmax = (mz[i] + mz[i - 1]) / 2
    if i == len(mz) - 1:
        mzmin = mz[i]
    else:
        mzmin = (mz[i] + mz[i + 1]) / 2
    return mzmin, mzmax


@njit(fastmath=True)
def within_ppm(theo, exp, ppmtol):
    """Return True where ``exp`` is within ``ppmtol`` ppm of ``theo``."""
    # ppm_error = np.abs(((theo - exp) / theo) * 1e6)
    # print("Within ppm ppm-error: " + str(ppm_error))
    return np.abs(((theo - exp) / theo) * 1e6) <= ppmtol


@njit(fastmath=True)
def within_abs(theo, exp, tol):
    """Return True where ``exp`` is within ``tol`` of ``theo``, in the same units."""
    return np.abs(theo - exp) <= tol
