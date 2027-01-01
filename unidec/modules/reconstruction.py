"""Reconstruct spectra from charge-state sticks and peak shapes."""

import numpy as np
from scipy import signal

from unidec.modules.fitting import ldis, ndis, splitdis


def makeconvspecies(processed_data, pks, config):
    """
    For data and peaks, create a simulated spectrum of each peak.
    Assumes p.mztab has been set for each p in pks.peaks by make_peaks_mztab
    Also makes pks.composite, which is a sum of all the simulated spectra.
    :param processed_data: Processed 2D MS data (data2, N x 2)
    :param pks: Peaks object (P Peak objects in pks.peaks)
    :param config: UniDecConfig object
    :return: Array of simulated spectra (P x N)
    """
    xvals = processed_data[:, 0]
    xlen = len(xvals)

    if config.mzsig == 0:
        stickdat = [sticks_only(p.mztab, xvals) for p in pks.peaks]
    else:
        if config.linflag in (0, 3, 5):
            peakwidth = config.mzsig / config.mzbins
            kernel = conv_peak_shape_kernel(xvals, config.psfun, peakwidth)
            stickdat = [stickconv(p.mztab, kernel) for p in pks.peaks]
        else:
            stickdat = [nonlinstickconv(xvals, p.mztab, config.mzsig, config.psfun) for p in pks.peaks]

    pks.composite = np.zeros(xlen)
    for i in range(0, pks.plen):
        sd = fix_double_zeros(processed_data, stickdat[i])
        pks.peaks[i].stickdat = sd
        pks.composite += np.array(sd)
    pks.convolved = True
    return np.array(stickdat)


def fix_double_zeros(processed_data, new_data):
    """Zero reconstructed bins in place wherever the input has adjacent zeros."""
    for i in range(len(processed_data) - 1):
        if processed_data[i, 1] == 0 and processed_data[i + 1, 1] == 0:
            new_data[i] = 0
            new_data[i + 1] = 0
    return new_data


def sticks_only(mztab, kernel):
    """Place charge-state intensities in a stick spectrum of length ``len(kernel)``."""
    sticks = np.zeros(len(kernel))
    sticks[np.array(mztab[:, 2]).astype(int)] = mztab[:, 1]
    return sticks


def stickconv(mztab, kernel):
    """
    Make stick spectrum and then convolves with kernel.
    :param mztab: mztab from make_peaks_mztab
    :param kernel: peak shape kernel
    :return: Convolved output
    """
    return cconv(sticks_only(mztab, kernel), kernel)


def nonlinstickconv(xvals, mztab, fwhm, psfun):
    """
    Python-based Nonlinear convolution. First makes a stick spectrum. Then, convolved with peak shape kernel.
    :param xvals: Sorted m/z axis
    :param mztab: mztab from make_peaks_mztab
    :param fwhm: Full width half max in m/z
    :param psfun: Peak shape function integer
    :return: Convolved output
    """
    if psfun == 0:
        window = 5 * fwhm
    else:
        window = 15 * fwhm
    stick = sticks_only(mztab, xvals)
    output = np.zeros(len(xvals))
    for index in np.flatnonzero(stick):
        center = xvals[index]
        start = np.searchsorted(xvals, center - window, side="right")
        stop = np.searchsorted(xvals, center + window, side="left")
        output[start:stop] += stick[index] * make_peak_shape(xvals[start:stop], psfun, fwhm, center)
    return output


def cconv(a, b):
    """Convolve with the shifted peak kernel and retain the spectrum length."""
    return signal.fftconvolve(a, np.roll(b, (len(b)) // 2 - 1 + len(b) % 2), mode="same")


def conv_peak_shape_kernel(xaxis, psfun, fwhm):
    """
    Create a peak-shape kernel for convolution on a uniformly spaced axis.

    :param xaxis: Array of x axis values
    :param psfun: Integer

    0=Gaussian
    1=Lorentzian
    2=Split Gaussian/Lorentzian

    :param fwhm: Full width half max of peak (in units matching data indexes not values)
    :return: Peak shape kernel centered at 0.
    """
    limit = int(10 * fwhm)
    length = len(xaxis)
    kernel = np.zeros(length)
    for i in range(-limit, limit):
        if psfun == 0:
            kernel[i % length] = ndis(i, 0, fwhm)
        if psfun == 1:
            kernel[i % length] = ldis(i, 0, fwhm)
        if psfun == 2:
            kernel[i % length] = splitdis(i, 0, fwhm)
    return kernel


def make_peak_shape(xaxis, psfun, fwhm, mid, norm_area=False, speedy=False):
    """
    Make a peak of width fwhm centered at mid for given x axis.

    :param xaxis: Array of x axis values
    :param psfun: Peak shape: 0 or 3 = Gaussian, 1 = Lorentzian, 2 = Split Gaussian/Lorentzian
    :param fwhm: Full width at half maximum in the same units as xaxis
    :param mid: Midpoint of peak
    :param norm_area: Whether to normalize to the area instead of the maximum
    :param speedy: If True, calculates only the region within 2 x fwhm of mid and sets the rest to 0
    :return: Peak shape centered at the midpoint.
    """
    if speedy:
        b1 = np.abs(xaxis - mid) < 2 * fwhm
        fullx = xaxis
        xaxis = xaxis[b1]

    if psfun == 0:
        kernel = ndis(xaxis, mid, fwhm, norm_area=norm_area)
    elif psfun == 1:
        kernel = ldis(xaxis, mid, fwhm, norm_area=norm_area)
    elif psfun == 2:
        kernel = splitdis(xaxis, mid, fwhm, norm_area=norm_area)
    elif psfun == 3:
        kernel = ndis(xaxis, mid, fwhm, norm_area=norm_area)
    else:
        kernel = xaxis * 0

    # Merge back in the speedy results
    if speedy:
        fullkernel = fullx * 0
        fullkernel[b1] = kernel
        kernel = fullkernel

    return kernel
