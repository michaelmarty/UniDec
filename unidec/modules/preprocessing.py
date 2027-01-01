"""Preprocess one-dimensional mass spectra and detect peaks."""

import math
import time
from bisect import bisect_left
from copy import deepcopy

import numpy as np
from scipy import signal
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter

dtype = np.single


def nearest(array, target):
    """
    In a sorted array, quickly find the position of the element closest to the target.
    :param array: Array
    :param target: Value
    :return: np.argmin(np.abs(array - target))
    """
    i = bisect_left(array, target)
    if i <= 0:
        return 0
    elif i >= len(array):
        return len(array) - 1
    if np.abs(array[i] - target) > np.abs(array[i - 1] - target):
        i -= 1
    return i


def datachop(datatop, newmin, newmax):
    """
    Chops the range of the data. The [:,0] column of the data is the column that will be indexed.
    :param datatop: Data array
    :param newmin: Minimum value of chopped data
    :param newmax: Maximum value of chopped data
    :return: New data limited between the two bounds
    """
    boo1 = np.logical_and(datatop[:, 0] <= newmax, datatop[:, 0] >= newmin)
    return datatop[boo1]


def datasimpsub(datatop, buff):
    """
    Simple subtraction of a linear background.

    The first n and last n data points are averaged. A line is drawn between the two averages.
    This line is then subtracted from the [:,1] column of the data.
    :param datatop: Data array (N x 2) (m/z, intensity)
    :param buff: Integer, n.
    :return: Subtracted data
    """
    length = len(datatop)
    buff = int(buff)
    frontpart = np.mean(datatop[:buff, 1])
    backpart = np.mean(datatop[length - buff - 1:length - 1, 1])
    background = frontpart + (backpart - frontpart) / length * np.arange(length)
    datatop[:, 1] = datatop[:, 1] - background
    return datatop


def datacompsub(datatop, buff):
    """
    Complex background subtraction.

    Taken from Massign Paper

    First creates an array that matches the data but has the minimum value within a window of +/- buff.
    Then, smooths the minimum array with a Gaussian filter of width buff * 2 to form the background array.
    Finally, subtracts the background array from the data intensities.

    :param datatop: Data array
    :param buff: Width parameter
    :return: Subtracted data
    """
    length = len(datatop)
    mins = list(range(0, length))
    indexes = list(range(0, length))
    for i in indexes:
        mins[i] = np.amin(datatop[int(max([0, i - abs(buff)])):int(min([i + abs(buff), length])), 1])
    background = gaussian_filter(mins, abs(buff) * 2)
    datatop[:, 1] = datatop[:, 1] - background
    return datatop


def calc_local_mins(data, w):
    start = np.amin(data[:, 0])
    stop = np.amax(data[:, 0])
    windows = np.arange(start, stop, step=w)

    localmins = []
    for winstart in windows:
        winend = min(winstart + w, stop)
        chopdata = datachop(data, winstart, winend)
        if len(chopdata):
            localmin = np.amin(chopdata[:, 1])
            localminpos = (winstart + winend) / 2
            localmins.append([localminpos, localmin])
    return np.asarray(localmins).reshape(-1, 2)


def polynomial_background_subtract(datatop, polynomial_order=4, width=20, cutoff_percent=0.25):
    starting_max = np.amax(datatop[:, 1])

    mindat = calc_local_mins(datatop, width)
    if not len(mindat):
        datatop[:, 1] -= np.min(datatop[:, 1])
        return datatop
    gooddat = mindat
    while True:
        order = min(polynomial_order, len(gooddat) - 1)
        coeff = np.polyfit(gooddat[:, 0], gooddat[:, 1], order)
        fitdat = np.polyval(coeff, gooddat[:, 0])
        relative_error = (gooddat[:, 1] - fitdat) / np.where(fitdat == 0, 1, fitdat)
        retained = gooddat[relative_error < cutoff_percent]
        rejected = len(gooddat) - len(retained)
        if len(retained) == 0 or rejected == 0:
            break
        gooddat = retained
        if rejected == 1:
            order = min(polynomial_order, len(gooddat) - 1)
            coeff = np.polyfit(gooddat[:, 0], gooddat[:, 1], order)
            break
    background = np.clip(np.polyval(coeff, datatop[:, 0]), 0, starting_max)
    datatop[:, 1] = np.clip(datatop[:, 1] - background, 0, starting_max)
    return datatop


def savgol(ydata, window=None, order=2):
    # Perform a series of checks to make sure we have enough data points and a sufficient window
    if len(ydata) < 2:
        return ydata
    max_order = (len(ydata) - 1) // 2
    if max_order < order:
        order = max_order
        window = None
    if window is None or window <= order:
        window = int(order) * 2 + 1
    else:
        window = round((window - 1) / 2.) * 2 + 1
    # Execute the filter
    return signal.savgol_filter(ydata, min(window, max_order * 2 + 1), order)


def savgol_background_subtract(datatop, width, cutoff_percent=0.25):
    if datatop[0, 0] == datatop[-1, 0]:
        datatop[:, 1] -= np.min(datatop[:, 1])
        return datatop
    starting_max = np.amax(datatop[:, 1])
    sgorder = 2
    buff = sgorder * 2 + 1

    datatop[:, 1] = savgol(datatop[:, 1], window=buff, order=sgorder)

    meddat = calc_local_mins(datatop, width)
    # The minima are located at window midpoints. Include both endpoints for interpolation.
    meddat = np.concatenate((datatop[:1], meddat, datatop[-1:]))

    def keep_the_extremes(good, bad):
        good[0] = True
        bad[0] = False
        good[len(good) - 1] = True
        bad[len(good) - 1] = False

    sgsmooth = savgol(meddat[:, 1], window=buff, order=sgorder)
    sse = (meddat[:, 1] - sgsmooth) / np.where(sgsmooth == 0, 1, sgsmooth)
    good = sse < cutoff_percent
    bad = np.logical_not(good)
    keep_the_extremes(good, bad)
    baddat = meddat[bad]
    gooddat = meddat[good]

    # import matplotlib.pyplot as plt
    # plt.plot(datatop[:, 0], datatop[:, 1])
    # plt.plot(gooddat[:, 0], gooddat[:, 1], marker="o", linestyle="", color="k")
    while len(baddat) > 1 and len(gooddat) > int(buff):
        sgsmooth = savgol(gooddat[:, 1], window=buff, order=sgorder)
        sse = (gooddat[:, 1] - sgsmooth) / np.where(sgsmooth == 0, 1, sgsmooth)
        good = sse < cutoff_percent
        bad = sse >= cutoff_percent
        keep_the_extremes(good, bad)
        baddat = gooddat[bad]
        gooddat = gooddat[good]
        # plt.plot(gooddat[:,0],gooddat[:,1],marker="o",linestyle="")
    sgsmooth = savgol(gooddat[:, 1], window=buff, order=sgorder)
    f = interp1d(gooddat[:, 0], sgsmooth, kind="linear", fill_value="extrapolate", bounds_error=False)
    background = f(datatop[:, 0])
    background = savgol(background, window=buff, order=sgorder)
    background = np.clip(background, 0, starting_max)
    datatop[:, 1] = np.clip(datatop[:, 1] - background, 0, starting_max)
    # plt.plot(datatop[:, 0], background, color="r")
    # plt.plot(gooddat[:, 0], sgsmooth, color="r", marker="o", linestyle="")
    # plt.plot(datatop[:, 0], datatop[:, 1],color = "k")
    # plt.show()

    return datatop


def gaussian_backgroud_subtract(datatop, sig):
    background = deepcopy(datatop)
    # background[:,1]=np.log(background[:,1])
    gsmooth(background, sig)
    datatop[:, 1] -= background[:, 1]
    normalize(datatop)
    datatop[datatop[:, 1] < 0, 1] = 0
    return datatop


def intensitythresh(datatop, thresh):
    """
    Sets an intensity threshold. Everything below the threshold is set to 0.
    :param datatop: Data array
    :param thresh: Threshold value
    :return: Thresholded array.
    """
    belowint = datatop[:, 1] < thresh
    datatop[belowint, 1] = 0
    return datatop


def intensitythresh_del(datatop, thresh):
    """Return the rows with intensity strictly above the threshold."""
    above = datatop[:, 1] > thresh
    datatop = datatop[above]
    return datatop


def intensitythresh_sub(datatop, thresh):
    """
    Sets an intensity threshold. Everything below the threshold is set to 0. Everything else is subtracted by threshold.
    :param datatop: Data array
    :param thresh: Threshold value
    :return: Thresholded array.
    """
    datatop[:, 1] -= thresh * np.amax(datatop[:, 1])
    belowint = datatop[:, 1] < 0
    datatop[belowint, 1] = 0
    return datatop


def remove_noise(datatop, percent=None, silent=True):
    l1 = len(datatop)
    if percent is None:
        cutoff = np.average(datatop[:, 1]) * 2
        print("Removing points below the mean intensity times 2:", cutoff)
        # datatop = intensitythresh_del(datatop, cutoff)
    else:
        sdat = np.sort(datatop[:, 1])
        index = round(l1 * percent / 100.)
        cutoff = sdat[index]
    datatop = intensitythresh(datatop, cutoff)
    # datatop = remove_middle_zeros(datatop)
    if not silent:
        print("Removed", l1 - len(datatop), "points.")
        print(l1, len(datatop))
    return datatop


def gsmooth(datatop, sig):
    """
    Smooths the data with a Gaussian filter of width sig.
    :param datatop: Data array
    :param sig: Width of Gaussian Array
    :return: Smoothed Data
    """
    print(len(datatop), sig)
    datatop[:, 1] = gaussian_filter(datatop[:, 1], sig)
    return datatop


def nonlinear_axis(start, end, res, bracket=False):
    """
    Creates a nonlinear axis with the m/z values spaced with a defined and constant resolution.
    :param start: Minimum m/z value
    :param end: Maximum m/z value
    :param res: Resolution of the axis ( m / delta m)
    :param bracket: Include the first axis value at or beyond end.
    :return: One dimensional array of the nonlinear axis.
    """
    axis = []
    i = start
    axis.append(i)
    i += i / float(res)
    while i < end:
        axis.append(i)
        i += i / float(res)
    if bracket and axis[-1] < end:
        axis.append(i)
    return np.array(axis)


def linear_interpolation(x1, x2, x):
    """
    Find the fractional position of x between x1 and x2.

    :return: 0 at x1, 1 at x2, and linear in between
    """
    return float(x - x1) / float(x2 - x1)


def lintegrate(datatop, intx, fastmode=False):
    """
    Linearize x-axis by integration.

    Each intensity value in the old data gets proportionally added into the new x-axis.

    Proportional integration conserves the intensity of points within the axis,
    including its endpoints.
    :param datatop: Data array
    :param intx: New x-axis for data
    :param fastmode: If True, uses a faster but less accurate method of integration that just picks the nearest point.
    :return: Integration of intensity from original data onto the new x-axis.
        Same shape as the old data but new length.
    """
    inty = np.zeros_like(intx, dtype=float)
    if len(intx) == 0:
        return np.column_stack((intx, inty))
    if fastmode:
        if len(intx) == 1:
            inty[0] = np.sum(datatop[datatop[:, 0] == intx[0], 1])
        else:
            half_steps = np.diff(intx) / 2
            bins = np.concatenate(([intx[0] - half_steps[0]], intx[:-1] + half_steps,
                                   [intx[-1] + half_steps[-1]]))
            inty, _ = np.histogram(datatop[:, 0], bins=bins, weights=datatop[:, 1])
    else:
        for x, y in datatop:
            if x == intx[0]:
                inty[0] += y
            elif x == intx[-1]:
                inty[-1] += y
            elif intx[0] < x < intx[-1]:
                right = bisect_left(intx, x)
                left = right - 1
                fraction = linear_interpolation(intx[left], intx[right], x)
                inty[left] += (1 - fraction) * y
                inty[right] += fraction * y
    return np.column_stack((intx, inty))


def smart_linearize(datatop, intx):
    """Distribute counts per point by cell overlap with bins centered on intx.

    Input m/z must be sorted; duplicate intensities are summed before forming
    cells. Cells meet halfway between neighbors and stop at the measured range
    at either endpoint. A spacing exceeding three times the smaller adjacent
    spacing is a gap: both facing half-cells are clipped to half that adjacent
    spacing. This local rule tolerates gradual spacing changes without filling
    missing regions. Two distinct points alone cannot establish a gap.

    Bin edges are midpoints of the supplied increasing axis, with extrapolated
    outer half-bins. An axis bracketing the raw m/z range conserves the total;
    a narrower axis retains only overlapping signal. A singleton is deposited
    in its containing bin (an axis of length one accepts only coincident m/z).
    Centroided peaks are spread too; linearize selects the integration fallback.
    """
    data = np.asarray(datatop, dtype=float)
    axis = np.asarray(intx, dtype=float)
    if data.ndim != 2 or data.shape[1] != 2 or axis.ndim != 1:
        raise ValueError("Expected N x 2 data and a one-dimensional axis")
    if (not np.all(np.isfinite(data)) or not np.all(np.isfinite(axis))
            or np.any(np.diff(data[:, 0]) < 0) or np.any(np.diff(axis) <= 0)):
        raise ValueError("Data must be finite and sorted; axis must be finite and strictly increasing")
    result = np.column_stack((axis, np.zeros(len(axis))))
    if len(data) == 0 or len(axis) == 0:
        return result
    x, first = np.unique(data[:, 0], return_index=True)
    y = np.add.reduceat(data[:, 1], first)
    if len(axis) == 1:
        result[0, 1] = y[x == axis[0]].sum()
        return result
    half_bins = np.diff(axis) / 2
    edges = np.concatenate(([axis[0] - half_bins[0]], axis[:-1] + half_bins,
                            [axis[-1] + half_bins[-1]]))
    if len(x) == 1:
        result[:, 1], _ = np.histogram(x, bins=edges, weights=y)
        return result

    spacing = np.diff(x)
    nearby = np.minimum(np.r_[np.inf, spacing[:-1]], np.r_[spacing[1:], np.inf])
    half_cells = np.where(spacing > 3 * nearby, nearby, spacing) / 2
    left = np.r_[x[0], x[1:] - half_cells]
    right = np.r_[x[:-1] + half_cells, x[-1]]
    # Evaluate the cumulative cell counts at all edges without a points x bins array.
    complete = np.searchsorted(right, edges, side="right")
    current = np.minimum(complete, len(x) - 1)
    fraction = np.clip((edges - left[current]) / (right[current] - left[current]), 0, 1)
    cumulative = np.r_[0, np.cumsum(y)][complete]
    cumulative += np.where(complete < len(x), fraction * y[current], 0)
    result[:, 1] = np.diff(cumulative)
    return result


def linterpolate(datatop, intx):
    """
    Linearize x-axis by interpolation.

    The new x-axis is interpolated on the old data and the corresponding intensities and picked out.

    :param datatop: Data array
    :param intx: New x-axis
    :return: Interpolation of intensity from original data onto the new x-axis.
        Same shape as the old data but new length.
    """
    f = interp1d(datatop[:, 0], datatop[:, 1], fill_value=0, bounds_error=False)
    inty = f(intx)
    newdat = np.column_stack((intx, inty))
    return newdat


def linearize(datatop, binsize, linflag):
    """
    Linearize data by defined x-axis bin size by either interpolation or integration
    :param datatop: Data array (N x 2)
    :param binsize: Spacing between first two m/z points
    :param linflag: Integer flag indicating the type of linearization.

    0=Integration with Linear Axis (constant m/z)
    1=Integration with Nonlinear Axis (constant resolution: mz / delta mz)

    3=Interpolation with Linear Axis
    4=Interpolation with Nonlinear Axis
    5=Smart with Linear Axis
    6=Smart with Nonlinear Axis

    Interpolation modes do not conserve the total intensity.

    :return: Linearized data
    """
    length = len(datatop)
    if length <= 1:
        return np.array(datatop, copy=True)
    if linflag in (0, 1, 5, 6):
        low, high = datatop[0, 0], datatop[-1, 0]
        first_bin = math.floor(low / binsize)
        last_bin = math.ceil(high / binsize)
        if first_bin * binsize > low:
            first_bin -= 1
        if last_bin * binsize < high:
            last_bin += 1

        if linflag in (0, 5) or last_bin <= 0:
            intx = np.arange(first_bin, last_bin + 1) * binsize
        else:
            # Use linear bins up to the first positive bin, where m/delta m is defined.
            start = max(first_bin, 1) * binsize
            intx = nonlinear_axis(start, last_bin * binsize, start / binsize, bracket=True)
            if first_bin <= 0:
                intx = np.concatenate((np.arange(first_bin, 1) * binsize, intx))
        if linflag in (5, 6):
            from unidec.tools import is_centroided

            if not is_centroided(datatop):
                return smart_linearize(datatop, intx)
        return lintegrate(datatop, intx)

    firstpoint = math.ceil(datatop[0, 0] / binsize) * binsize
    lastpoint = math.floor(datatop[length - 1, 0] / binsize) * binsize
    if linflag == 0 or linflag == 3:
        intx = np.arange(firstpoint, lastpoint, binsize)
    else:
        intx = nonlinear_axis(firstpoint, lastpoint, firstpoint / binsize)

    if linflag < 2:
        newdat = lintegrate(datatop, intx)
        # print "Integrating"
    else:
        newdat = linterpolate(datatop, intx)
        # print "Interpolating"
    return newdat


def nonlinearize(datatop, num_compressed):
    """
    Compress the data by averaging each group of neighboring points, leaving the spacing nonlinear.

    :param datatop: Data array (N x 2)
    :param num_compressed: Number of points to average together. 0 returns the data unchanged.
    :return: Compressed data array
    """
    num_compressed = int(num_compressed)
    if num_compressed == 0:
        return datatop
    else:
        return np.array([np.mean(datatop[index:index + num_compressed], axis=0) for index in
                         range(0, len(datatop), num_compressed)])


def removeduplicates(datatop):
    """
    Cleans up data that may have the same x value multiple times.
    Each nonunique x gets merged into a single unique x with the sum of all of the nonunique intensities.
    :param datatop: Data array (N x 2)
    :return: Data with unique x values
    """
    floatdata = np.array(datatop[:, 0], dtype=dtype)
    testunique, inverse = np.unique(floatdata, return_inverse=True)
    if len(testunique) != len(floatdata):
        print("Removing Duplicates")
        intensities = np.zeros(len(testunique), dtype=np.result_type(datatop[:, 1], float))
        np.add.at(intensities, inverse, datatop[:, 1])
        datatop = np.column_stack((testunique, intensities))
    return datatop


def normalize(datatop):
    """
    Normalize the data so that the maximum intensity is 1.

    maxval = np.amax(datatop[:, 1])
    datatop[:, 1] = datatop[:, 1] / maxval

    :param datatop: Data array (N x 2)
    :return: Normalized data array (N x 2)
    """
    try:
        maxval = np.amax(datatop[:, 1])
        if maxval != 0:
            datatop[:, 1] = datatop[:, 1] / maxval
    except Exception as e:
        pass
    return datatop


def detectoreff(datatop, va):
    """
    Incorporate a model of TOF detector efficiency used by CHAMP to correct the intensity values.
    :param datatop: Data array (N x 2)
    :param va: TOF acceleration voltage in kV (I think...)
    :return: Detector corrected data (N x 2)
    """
    eff = (1 - np.exp(-1620 * (va / datatop[:, 0]) ** 1.75))
    datatop[:, 1] = datatop[:, 1] / eff
    return datatop


def remove_middle_zeros(data):
    if len(data) <= 2:
        return data
    boo1 = data[1:len(data) - 1, 1] != 0
    boo2 = data[:len(data) - 2, 1] != 0
    boo3 = data[2:len(data), 1] != 0
    boo4 = np.logical_or(boo1, boo2)
    boo5 = np.logical_or(boo3, boo4)
    boo6 = np.concatenate(([True], boo5, [True]))
    return data[boo6]


def smash(data, midpoint, window):
    # Set all the data from midpoint-window to midpoint+window to zero
    b1 = data[:, 0] > midpoint - window
    b2 = data[:, 0] < midpoint + window
    b3 = np.logical_and(b1, b2)
    data[b3, 1] = 0
    return data


def _denoise_data(data, silent=False):
    """UniDecPrep-denoised data, or None (with a message) when the denoiser is unavailable or fails."""
    from unidec.modules import denoiser
    if not denoiser.available():
        print("UniDecPrep denoiser is not installed (set UNIDEC_PREP_DIR); using the data processing settings.")
        return None
    try:
        tstart = time.perf_counter()
        out = denoiser.denoise(data)
    except Exception as e:
        print("UniDecPrep denoiser failed; using the data processing settings:", e)
        return None
    if not silent:
        print("UniDecPrep denoiser: %d points in %.3f s; other data processing skipped"
              % (len(out), time.perf_counter() - tstart))
    return out


def dataprep(datatop, config, peaks=True, intthresh=True, silent=False):
    """
    Main function to process 1D MS data. The order is:

    Crop Data (datacrop)
    Correct for detector efficiency (detectoreff)
    Smooth (gsmooth)
    Remove duplicates (removeduplicates)
    Linearize (linearize or nonlinearize)
    Baseline subtraction (datasimpsub or datacompsub or simply data[:,1]-np.amin(data[:,1])
    Normalization (normalize)
    Intensity Threshold with a threshold of 0 (intthresh)

    With config.denoiseflag 1 (experimental), the cropped data is denoised with the UniDecPrep denoiser
    (unidec.modules.denoiser) and the other steps are skipped. If the denoiser is not installed, the steps run as usual.

    :param datatop: Raw data array (N x 2)
    :param config: UniDecConfig object
    :param peaks: Boolean to perform peak detection
    :param intthresh: Boolean to perform intensity thresholding
    :param silent: Boolean to suppress output
    :return: Processed data
    """
    invalid_columns = [
        name for index, name in enumerate(("m/z", "intensity"))
        if np.any(~np.isfinite(datatop[:, index]))
    ]
    if invalid_columns:
        raise ValueError(f"Input data contains non-finite values in {' and '.join(invalid_columns)}")

    newmin = config.minmz
    newmax = config.maxmz
    buff = config.subbuff
    smooth = config.smooth
    binsize = config.mzbins
    thresh = config.intthresh
    subtype = config.subtype
    va = config.detectoreffva
    linflag = config.linflag
    redper = config.reductionpercent

    data2 = deepcopy(datatop)
    if newmin is not None and newmax is not None:
        # Crop Data
        data2 = datachop(data2, newmin, newmax)

    if config.smashflag == 1:
        print("Smashing!:", config.smashlist)
        for i in range(0, len(config.smashlist)):
            data2 = smash(data2, config.smashlist[i][0], config.smashlist[i][1])

    if len(data2) == 0:
        print("Error: m/z range is too small. No data fits the range.")
        return data2
    if getattr(config, "denoiseflag", 0) == 1:
        denoised = _denoise_data(data2, silent)
        if denoised is not None:
            return denoised
    # correct for detector efficiency
    if va != 0:
        data2 = detectoreff(data2, va)

    # Smooth Data
    if smooth > 0:
        data2 = gsmooth(data2, smooth)

    # Linearize Data
    if binsize > 0:
        if linflag != 2:
            data2 = linearize(data2, binsize, linflag)
        else:
            data2 = nonlinearize(data2, binsize)

    # Baseline Subtraction
    # print(subtype)
    # print(buff)
    buff = abs(buff)
    if subtype == 1 and buff != 0:
        data2 = datasimpsub(data2, buff)
    elif subtype == 2 and buff != 0:
        data2 = datacompsub(data2, buff)
    elif subtype == 0 and buff != 0:
        data2[:, 1] = data2[:, 1] - np.amin(data2[:, 1])
    elif subtype == 4 and buff != 0:
        data2 = polynomial_background_subtract(data2, buff)
    elif subtype == 5 and buff != 0:
        data2 = savgol_background_subtract(data2, buff)
    elif subtype == 3 and buff != 0:
        data2 = intensitythresh_sub(data2, buff)
        pass
    elif buff == 0:
        pass
    else:
        print("Background subtraction code unsupported", subtype, buff)

    # Data Reduction
    if redper > 0:
        data2 = remove_noise(data2, redper)

    if config.datanorm == 1:
        # Normalization

        data2 = normalize(data2)

    # Intensity Threshold
    if thresh > 0 and intthresh:

        # print(len(data2))
        data2 = intensitythresh(data2, thresh)  # thresh
        if not silent:
            print("Intensity Threshold Applied:", thresh, len(data2), np.amax(data2[:, 1]))
        # data2=data2[data2[:,1]>0]
    else:
        data2 = intensitythresh(data2, 0)  # thresh
        # data2=data2[data2[:,1]>0]

    if redper < 0 and peaks:
        # widths = [1, 2, 4, 8, 16]
        # peakind = signal.find_peaks_cwt(data2[:,1], widths)
        # data2 = data2[peakind]
        data2 = peakdetect(data2, window=-redper, threshold=thresh)

        if not silent:
            print(data2)

    if linflag == 2:
        data2 = remove_middle_zeros(data2)

    # Remove Duplicate Data Points
    data2 = removeduplicates(data2)

    return data2


def peakdetect(data, config=None, window=10, threshold=0, ppm=None, norm=True):
    """
    Simple peak detection algorithm.

    Detects a peak if a given data point is a local maximum within plus or minus config.peakwindow.
    Peaks must also be above a threshold of config.peakthresh * max_data_intensity.

    The mass and intensity of peaks meeting these criteria are output as a P x 2 array.

    :param data: Mass data array (N x 2) (mass intensity)
    :param config: UniDecConfig object
    :param window: Tolerance window of the x values
    :param threshold: Threshold of the y values
    :param ppm: Tolerance window in ppm
    :param norm: Whether to normalize the data before peak detection
    :return: Array of peaks positions and intensities (P x 2) (mass intensity)
    """
    if config is not None:
        window = config.peakwindow / config.massbins
        threshold = config.peakthresh
        norm = config.normthresh

    peaks = []
    length = len(data)
    shape = np.shape(data)
    if length == 0 or shape[1] != 2:
        return np.array(peaks)

    if norm == 1 and threshold > 1:
        # Get noise level by averaging lowest 90% of the data and multiplying by threshold
        nonzerodata = data[data[:, 1] > 0][:, 1]
        l1 = len(nonzerodata)
        if l1 == 0:
            return np.array(peaks)
        sdat = np.sort(np.ravel(nonzerodata))
        index = min(round(l1 * 90 / 100.), l1 - 1)
        noise_level = sdat[index]
        print("Noise Level:", noise_level, l1, index, np.amax(sdat))
        threshold = noise_level * threshold / np.amax(sdat)

    if norm:
        maxval = np.amax(data[:, 1])
    else:
        maxval = 1
    for i in range(0, length):
        if data[i, 1] > maxval * threshold:
            if ppm is not None:
                ptmass = data[i, 0]
                newwin = abs(ppm * 1e-6 * ptmass)
                start = np.searchsorted(data[:, 0], ptmass - newwin, side="left")
                end = np.searchsorted(data[:, 0], ptmass + newwin, side="right")
            else:
                start = i - window
                end = i + window

                start = int(start)
                end = int(end) + 1

                if start < 0:
                    start = 0
                if end > length:
                    end = length

            testmax = np.amax(data[start:end, 1])
            if data[i, 1] == testmax and np.all(data[i, 1] != data[start:i, 1]):
                peaks.append([data[i, 0], data[i, 1]])

    return np.array(peaks)


def peakdetect_nonlinear(data, config=None, window=1, threshold=0):
    """
    Simple peak detection algorithm.

    Detects a peak if a given data point is a local maximum within plus or minus config.peakwindow.
    Peaks must also be above a threshold of config.peakthresh * max_data_intensity.

    The mass and intensity of peaks meeting these criteria are output as a P x 2 array.

    :param data: Mass data array (N x 2) (mass intensity)
    :param config: UniDecConfig object. If given, it sets window and threshold.
    :param window: Window used if config is None
    :param threshold: Threshold used if config is None
    :return: Array of peaks positions and intensities (P x 2) (mass intensity)
    """
    if config is not None:
        window = config.peakwindow
        threshold = config.peakthresh
    peaks = []
    length = len(data)
    maxval = np.amax(data[:, 1])
    for i in range(0, length):
        if data[i, 1] > maxval * threshold:
            start = data[i, 0] - window
            end = data[i, 0] + window
            isodat = datachop(data, start, end)
            testmax = np.amax(isodat[:, 1])
            index = nearest(isodat[:, 0], data[i, 0])
            if data[i, 1] == testmax and np.all(data[i, 1] != isodat[:index, 1]):
                peaks.append([data[i, 0], data[i, 1]])

    return np.array(peaks)
