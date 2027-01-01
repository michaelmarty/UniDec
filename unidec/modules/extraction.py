"""Measure peak properties and extract values from mass spectra."""

import numpy as np
from scipy import signal

from unidec.modules.fitting import isolated_peak_fit
from unidec.modules.preprocessing import datachop, nearest, peakdetect


extractchoices = {0: "Height", 1: "Local Max", 2: "Area", 3: "Center of Mass", 4: "Local Max Position",
                  5: "Center of Mass 50%", 6: "Center of Mass 10%", 7: "Center of Mass Squares",
                  8: "Center of Mass Cubes", 9: "Center of Mass 50% Squares", 10: "Center of Mass 50% Cubes"}


def weighted_std(values, weights):
    """
    Calculate weighted standard deviation.
    :param values: Values
    :param weights: Weights
    :return: Weighted standard deviation.
    """
    average = np.average(values, weights=weights)
    variance = np.average(np.power((np.array(values) - average), 2), weights=weights)  # Fast and numerically precise
    return np.sqrt(variance)


def integrate(data, start, end):
    """Return the trapezoidal area and rows with ``start <= x < end``.

    Column zero is the x axis and column one is intensity. The area for
    an empty range is zero. A single row contributes its intensity.
    """
    boo1 = data[:, 0] < end
    boo2 = data[:, 0] >= start
    intdat = data[np.all([boo1, boo2], axis=0)]
    if len(intdat) == 1:
        return intdat[0, 1], intdat
    integral = np.trapezoid(intdat[:, 1], x=intdat[:, 0])
    return integral, intdat


def center_of_mass(data, start=None, end=None, relative_cutoff=None, power=1.):
    if start is not None and end is not None:
        boo1 = data[:, 0] < end
        boo2 = data[:, 0] > start
        cutdat = data[np.all([boo1, boo2], axis=0)]
    else:
        cutdat = data

    if relative_cutoff is not None and len(cutdat):
        maxval = np.amax(cutdat[:, 1])
        boo3 = cutdat[:, 1] > maxval * relative_cutoff
        cutdat = cutdat[boo3]

    try:
        weightedavg = np.average(cutdat[:, 0], weights=np.power(cutdat[:, 1], float(power)))
        weightstd = weighted_std(cutdat[:, 0], np.power(cutdat[:, 1], float(power)))
        return weightedavg, weightstd
    except ZeroDivisionError:
        # print "Error in center of mass determination. Check the limits:", start, end
        return 0, 0


def stepmax(array, index):
    """Follow the steeper uphill neighbor to the nearest local maximum."""
    plus = array[index + 1] if index + 1 < len(array) else -np.inf
    minus = array[index - 1] if index > 0 else -np.inf
    direction = 1 if plus > minus else -1
    val = array[index]
    neighbor = index + direction
    while 0 <= neighbor < len(array) and array[neighbor] > val:
        val = array[neighbor]
        neighbor += direction
    return val


def localmax(array, start, end):
    start = np.amax([0, start])
    end = np.amin([len(array), end])
    try:
        out = np.amax(array[start:end])
    except (ValueError, TypeError):
        out = 0
    return out


def localmaxpos(data, start, end):
    try:
        boo1 = data[:, 0] < end
        boo2 = data[:, 0] > start
        intdat = data[np.all([boo1, boo2], axis=0)]
        pos = np.argmax(intdat[:, 1])
        return intdat[pos, 0]
    except (ValueError, TypeError):
        return 0


def localmax2(array, index, window):
    start = index - window
    end = index + window
    return localmax(array, start, end)


def simple_extract(data, x, zero_edge=True):
    index = nearest(data[:, 0], x)
    if zero_edge:
        if index != 0 and index != len(data) - 1:
            val = data[index, 1]
        else:
            val = 0
    else:
        val = data[index, 1]
    return val


def autocorr(datatop, config=None, window=10):
    """
    Note: ASSUMES LINEARIZED DATA
    :param datatop: 1D data
    :param config: Config file (optional file)
    :param window: Window for peak detection, default 10 data points
    :return: Autocorr spectrum, peaks in autocorrelation.
    """
    corry = signal.fftconvolve(datatop[:, 1], datatop[:, 1][::-1], mode='same')
    if np.amax(corry) != 0:
        corry /= np.amax(corry)
        maxpos1 = np.argmax(datatop[:, 1])
        start = np.amax([maxpos1 - len(datatop) / 10, 0])
        end = np.amin([len(datatop) - 1, maxpos1 + len(datatop) / 10])
        cutdat = datatop[int(start):int(end)]
        if len(cutdat) < 20:
            cutdat = datatop
        # cutdat=datatop # Other old
        xdiff = np.mean(
            cutdat[1:, 0] - cutdat[:len(cutdat) - 1, 0])  # Less dangerous but still dangerous when non-linear
        # xdiff = datatop[1, 0] - datatop[0, 0] #OLD
        corrx = np.arange(0.0, len(corry)) * xdiff
        maxpos = np.argmax(corry)
        corrx = corrx - corrx[maxpos]
        autocorr = np.transpose([corrx, corry])
        boo1 = autocorr[:, 0] > xdiff
        cpeaks = peakdetect(autocorr[boo1], config, window=window)
        return autocorr, cpeaks

    else:
        return [[]], [[]]


def auto_peak_width(datatop, psfun=None, singlepeak=False):
    maxpos = np.argmax(datatop[:, 1])
    maxval = datatop[maxpos, 0]

    if maxval == 0:
        return 1, 0, 0

    # TODO: This is potentially dangerous if nonlinear!
    ac, cpeaks = autocorr(datatop)
    if singlepeak or np.asarray(cpeaks).size:
        if not singlepeak:
            sig = cpeaks[0, 0] / 2.
            boo1 = datatop[:, 0] < maxval + sig
            boo2 = datatop[:, 0] > maxval - sig
            boo3 = np.all([boo1, boo2], axis=0)
            isodat = datatop[boo3]

            if len(isodat) < 6:
                sig = cpeaks[0, 0]
                boo1 = datatop[:, 0] < maxval + sig
                boo2 = datatop[:, 0] > maxval - sig
                boo3 = np.all([boo1, boo2], axis=0)
                isodat = datatop[boo3]
                if len(isodat) < 6 and len(cpeaks) > 1:
                    sig = cpeaks[1, 0]
                    boo1 = datatop[:, 0] < maxval + sig
                    boo2 = datatop[:, 0] > maxval - sig
                    boo3 = np.all([boo1, boo2], axis=0)
                    isodat = datatop[boo3]
                if len(isodat) < 6:
                    print("Warning: Very small range selected for auto peaks width:", sig, isodat)
        else:
            isodat = datatop

        fits = np.array([isolated_peak_fit(isodat[:, 0], isodat[:, 1], i) for i in range(0, 3)], dtype="object")

        errors = [np.sum(np.array(isodat[:, 1] - f) ** 2.) for f in fits[:, 1]]
        if psfun is None:
            psfun = np.argmin(errors)
        fit, fitdat = fits[psfun]

        fwhm = fit[0, 0]
    else:
        fwhm = 0
    if psfun is None:
        psfun = 0
    fwhm = np.round(fwhm, 5)
    return fwhm, psfun, maxval


def data_extract(data, x, extract_method, window=None, **kwargs):
    """
    Extract a single value from the data at or around x.

    Assumes a sorted, finite array in data[:,0]. Non-finite inputs raise
    ``ValueError`` before extraction begins.

    The extraction methods are:

    - 0: Intensity at the nearest data point
    - 1: Local maximum intensity
    - 2: Area
    - 3: Center of mass
    - 4: Position of the local maximum
    - 5: Center of mass of data above 50% of the maximum
    - 6: Center of mass of data above 10% of the maximum
    - 7: Center of mass with squared intensities
    - 8: Center of mass with cubed intensities
    - 9: Center of mass with squared intensities above 50% of the maximum
    - 10: Center of mass with cubed intensities above 50% of the maximum
    - 11: Area estimated from the height and width of the fitted peak shape
    - 12: Area of data above 10% of the maximum

    :param data: Data array (N x 2)
    :param x: Position to extract
    :param extract_method: Integer code for the extraction method
    :param window: Half width of the range around x. Default is None, which uses the whole data range for most methods.
    :param kwargs: Additional keywords for simple_extract, such as zero_edge
    :return: Extracted value. 0 if the method is not recognized.
    """
    if not np.all(np.isfinite(data)):
        raise ValueError("Extraction data must contain only finite values")
    if not np.isfinite(x):
        raise ValueError("Extraction target must be finite")
    if window is not None and not np.isfinite(window):
        raise ValueError("Extraction window must be finite")

    if extract_method == 0:
        val = simple_extract(data, x, **kwargs)

    elif extract_method == 1:
        if window is not None:
            if window == 0:
                val = simple_extract(data, x, **kwargs)
            else:
                start = nearest(data[:, 0], (x - window))
                end = nearest(data[:, 0], (x + window))
                val = localmax(data[:, 1], start, end)
        else:
            index = nearest(data[:, 0], x)
            val = stepmax(data[:, 1], index)

    elif extract_method == 2:
        if window is not None:
            start = x - window
            end = x + window
            val, junk = integrate(data, start, end)
        else:
            index = nearest(data[:, 0], x)
            val = data[index, 1]
            print("NEED TO SET INTEGRAL WINDOW!\nUsing Peak Height Instead")

    elif extract_method == 3:
        # Center of Mass
        if window is not None:
            start = x - window
            end = x + window
            val, junk = center_of_mass(data, start, end)
        else:
            val, junk = center_of_mass(data)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 4:
        # Local Max Position
        if window is not None:
            start = x - window
            end = x + window
            val = localmaxpos(data, start, end)
        else:
            val = localmaxpos(data, np.nextafter(data[0, 0], -np.inf),
                              np.nextafter(data[-1, 0], np.inf))
            print("No window set for local max position!\nUsing entire data range....")

    elif extract_method == 5:
        # Center of Mass Above 50% Threshold
        if window is not None:
            # Cut data Range Down
            start = x - window
            end = x + window
            cutdat = datachop(data, start, end)

            # Remove data points that fall below 50% threshold
            maxval = np.amax(cutdat[:, 1])
            boo2 = cutdat[:, 1] > maxval * 0.5
            cutdat = cutdat[boo2]

            # Extract from thresholded data
            val, junk = center_of_mass(cutdat, start, end)
        else:
            # Remove data points that fall below 50% threshold
            maxval = np.amax(data[:, 1])
            boo2 = data[:, 1] > maxval * 0.5
            cutdat = data[boo2]

            # Extract from cut data
            val, junk = center_of_mass(cutdat)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 6:
        # Center of Mass Above 10% Threshold
        if window is not None:
            # Cut data Range Down
            start = x - window
            end = x + window
            cutdat = datachop(data, start, end)

            # Remove data points that fall below 10% threshold
            maxval = np.amax(cutdat[:, 1])
            boo2 = cutdat[:, 1] > maxval * 0.1
            cutdat = cutdat[boo2]

            # Extract from thresholded data
            val, junk = center_of_mass(cutdat, start, end)
        else:
            # Remove data points that fall below 10% threshold
            maxval = np.amax(data[:, 1])
            boo2 = data[:, 1] > maxval * 0.1
            cutdat = data[boo2]

            # Extract from cut data
            val, junk = center_of_mass(cutdat)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 7:
        # Center of Mass for intensity squared
        if window is not None:
            start = x - window
            end = x + window
            val, junk = center_of_mass(data, start, end, power=2)
        else:
            val, junk = center_of_mass(data, power=2)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 8:
        # Center of Mass for intensity cubed
        if window is not None:
            start = x - window
            end = x + window
            val, junk = center_of_mass(data, start, end, power=3)
        else:
            val, junk = center_of_mass(data, power=3)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 9:
        # Center of mass Remove data points that fall below 50% threshold squared
        cutdat = data if window is None else datachop(data, x - window, x + window)
        maxval = np.max(cutdat[:, 1], initial=0)
        cutdat = cutdat[cutdat[:, 1] > maxval * 0.5]
        # Extract from thresholded data
        if window is not None:
            start = x - window
            end = x + window
            val, junk = center_of_mass(cutdat, start, end, power=2)
        else:
            val, junk = center_of_mass(cutdat, power=2)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 10:
        # Center of Mass Remove data points that fall below 50% threshold cubed
        cutdat = data if window is None else datachop(data, x - window, x + window)
        maxval = np.max(cutdat[:, 1], initial=0)
        cutdat = cutdat[cutdat[:, 1] > maxval * 0.5]
        # Extract from thresholded data
        if window is not None:
            start = x - window
            end = x + window
            val, junk = center_of_mass(cutdat, start, end, power=3)
        else:
            val, junk = center_of_mass(cutdat, power=3)
            print("No window set for center of mass!\nUsing entire data range....")

    elif extract_method == 11:  # Estimate the peak area
        if window is None:
            data_slice = data
        else:
            start = nearest(data[:, 0], (x - window))  # x values should be sorted
            end = nearest(data[:, 0], (x + window))
            data_slice = data[start:end]
        try:
            height = np.max(data_slice[:, 1])
            fwhm, psfun, _ = auto_peak_width(data_slice, singlepeak=True)
        except ValueError:
            return 0
        gauss_coeff = np.sqrt(np.pi / np.log(2)) / 2
        area_coefficients = (gauss_coeff, np.pi / 2, gauss_coeff / 2 + np.pi / 4)
        val = height * fwhm * area_coefficients[psfun]

    elif extract_method == 12:
        if window is not None:
            # Peak Area with 10% relative threshold
            start_index = nearest(data[:, 0], (x - window))  # x values should be sorted
            end_index = nearest(data[:, 0], (x + window))
            data_slice = data[start_index:end_index]
            if not len(data_slice):
                return 0
            local_height = np.max(data_slice[:, 1])
            start, end = x - window, x + window
        else:
            local_height = np.max(data[:, 1], initial=0)
            start, end = -np.inf, np.inf
            print("Window undefined for area extraction!\nUsing entire data range....")
        cutdat = data[data[:, 1] > local_height * 0.1]
        val, junk = integrate(cutdat, start, end)

    else:
        val = 0
        print("Undefined extraction choice")
    return val


def data_extract_grid(data, xarray, extract_method=1, window=0):
    igrid = np.zeros_like(xarray, dtype=np.result_type(xarray, data, np.float32))
    dims = igrid.shape
    for j in range(0, dims[0]):
        for k in range(0, dims[1]):
            x = xarray[j, k]
            igrid[j, k] = data_extract(data, x, extract_method=extract_method, window=window)
    return igrid


def extract_from_data_matrix(xaxis, matrix, midpoint, extract_method=0, window=0):
    if extract_method == 0:
        index = nearest(xaxis, midpoint)
        data = matrix[:, index]
    elif extract_method == 1:
        startindex = nearest(xaxis, midpoint - window)
        endindex = nearest(xaxis, midpoint + window)
        data = np.amax(matrix[:, startindex:endindex], axis=1)
    elif extract_method == 2:
        startindex = nearest(xaxis, midpoint - window)
        endindex = nearest(xaxis, midpoint + window)
        data = np.sum(matrix[:, startindex:endindex], axis=1)
    else:
        print("Grid Extraction Method Not Recognized")
        data = []
    return data


def normalize_extracts(grid, norm_method=0):
    """Normalize an extraction grid in place after validating finite input."""
    if not np.all(np.isfinite(grid)):
        raise ValueError("Extraction grid must contain only finite values")

    xlen, ylen = grid.shape
    xarray = range(0, xlen)
    yarray = range(0, ylen)
    # Max
    if norm_method == 1:
        for j in yarray:
            maximum = np.amax(grid[:, j])
            if maximum != 0:
                grid[:, j] /= maximum

    # Sum
    if norm_method == 2:
        for j in yarray:
            total = np.sum(grid[:, j])
            if total != 0:
                grid[:, j] /= total

    # Peak Max
    if norm_method == 3:
        for j in xarray:
            maximum = np.amax(grid[j])
            if maximum != 0:
                grid[j] /= maximum

    # Peak Sum
    if norm_method == 4:
        for j in xarray:
            total = np.sum(grid[j])
            if total != 0:
                grid[j] /= total

    return grid
