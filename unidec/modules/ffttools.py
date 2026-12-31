"""Fourier transforms and repeat-mass analysis for spectra.

Shared preprocessing helpers are imported inside the functions that use them
so this module can also be imported through unidec.tools.
"""

import math
from copy import deepcopy

import numpy as np
import scipy.fft
from scipy import fftpack

from unidec.modules.fitting import ndis_std


def fft(data, phases=False):
    # X-axis
    massdif = data[1, 0] - data[0, 0]
    fvals = fftpack.fftfreq(len(data), d=massdif)
    # Y-axis
    fft = fftpack.fft(data[:, 1])
    # Cleanup
    aftdat = np.transpose([fvals, np.abs(fft)])
    aftdat[:, 1] /= np.amax(aftdat[:, 1])
    if not phases:
        return aftdat
    phases = np.arctan2(fft.imag, fft.real)
    return aftdat, phases


def rfft(data, nmult=1):
    # X-axis
    massdif = data[1, 0] - data[0, 0]
    fvals = scipy.fft.rfftfreq(len(data) * nmult, d=massdif)
    # Y-axis
    fft = scipy.fft.rfft(data[:, 1], n=len(data) * nmult)
    # Cleanup
    aftdat = np.transpose([fvals, np.abs(fft)])
    aftdat[:, 1] /= np.amax(aftdat[:, 1])
    return aftdat


def fft_diff(data, diffrange=None):
    from unidec.tools import localmaxpos

    if diffrange is None:
        diffrange = [500., 1000.]
    fftdat = fft(data)
    # A zero minimum spacing leaves the maximum frequency unbounded.
    max_frequency = np.inf if diffrange[0] == 0 else 1. / diffrange[0]
    ftrange = [1. / diffrange[1], max_frequency]
    boo1 = fftdat[:, 0] < ftrange[1]
    boo2 = fftdat[:, 0] > ftrange[0]
    boo3 = np.all([boo1, boo2], axis=0)
    ftext = fftdat[boo3]
    maxpos = localmaxpos(ftext, ftrange[0], ftrange[1])

    return 1. / maxpos, ftext


def pad_data(linear_mzdata, pad_until=50000):
    mzdiff = linear_mzdata[1, 0] - linear_mzdata[0, 0]
    maxmz = np.amax(linear_mzdata[:, 0])
    paddedmz = np.arange(maxmz + mzdiff, pad_until, mzdiff)
    paddedint = np.zeros(len(paddedmz))
    paddat = np.transpose([paddedmz, paddedint])
    return np.concatenate((linear_mzdata, paddat))


def pad_data_length(linear_mzdata, pad_until_length=50000):
    mzdiff = linear_mzdata[1, 0] - linear_mzdata[0, 0]
    maxmz = np.amax(linear_mzdata[:, 0])
    paddedmz = np.arange(maxmz + mzdiff, maxmz + mzdiff * (pad_until_length - len(linear_mzdata) + 1), mzdiff)
    paddedint = np.zeros(len(paddedmz))
    paddat = np.transpose([paddedmz, paddedint])
    return np.concatenate((linear_mzdata, paddat))


def pad_two_power(data):
    mzdiff = data[1, 0] - data[0, 0]
    maxmz = np.amax(data[:, 0])
    n_original = len(data)
    n_power_of_2 = 2 ** int(math.ceil(math.log(n_original, 2)))
    n_pad = n_power_of_2 - n_original
    z = np.zeros(n_pad)
    x = np.arange(n_pad) * mzdiff + maxmz
    padding = np.transpose([x, z])
    return np.concatenate((data, padding))


def double_fft_diff(mzdata, diffrange=None, binsize=0.1, pad=None, preprocessed=False):
    maxpos, selected, _, _ = fft_process(
        mzdata, diffrange=diffrange, binsize=binsize, pad=pad, preprocessed=preprocessed
    )
    return maxpos, selected


def fft_process(mzdata, diffrange=None, binsize=0.1, pad=None, preprocessed=False):
    from unidec.tools import linearize, localmaxpos

    if diffrange is None:
        diffrange = [600, 900]
    if not preprocessed:
        mzdata = linearize(mzdata, binsize, 3)
        mzdata = pad_two_power(mzdata)
        if pad is not None:
            mzdata = pad_data(mzdata, pad_until=pad)

    fftdat = fft(mzdata)
    fft2 = fft(fftdat)

    maxpos = localmaxpos(fft2, diffrange[0], diffrange[1])
    boo1 = fft2[:, 0] < diffrange[1]
    boo2 = fft2[:, 0] > diffrange[0]
    boo3 = np.all([boo1, boo2], axis=0)
    ftext2 = fft2[boo3]

    return maxpos, ftext2, fftdat, fft2


def windowed_fft(data, mean, sigma, diffrange=None, norm=True):
    if diffrange is None:
        diffrange = [740, 770]
    window = ndis_std(data[:, 0], mean, sigma)
    newdata = deepcopy(data)
    newdata[:, 1] = newdata[:, 1] * window
    maxpos, fft2 = double_fft_diff(newdata, diffrange=diffrange, preprocessed=True)
    if norm:
        factor = np.sum(newdata[:, 1])
        fft2[:, 1] *= factor
    fft2[:, 1] -= np.amin(fft2[:, 1])
    return maxpos, fft2


def windowed_fft_single(data, mean, sigma, diffrange=None, norm=True):
    if diffrange is None:
        diffrange = [0, 10]
    window = ndis_std(data[:, 0], mean, sigma)
    newdata = deepcopy(data)
    newdata[:, 1] = newdata[:, 1] * window
    maxpos, fft2 = fft_diff(newdata, diffrange=diffrange)
    if norm:
        factor = np.sum(newdata[:, 1])
        fft2[:, 1] *= factor
    fft2[:, 1] -= np.amin(fft2[:, 1])
    return maxpos, fft2


def _windowed_fft_grid(rawdata, binsize, wbin, window_fwhm, diffrange, norm, transform):
    from unidec.tools import linearize

    # Prepare data
    mindat = np.amin(rawdata[:, 0])
    maxdat = np.amax(rawdata[:, 0])

    mzdata = linearize(rawdata, binsize, 3)
    mzdata = pad_two_power(mzdata)

    xvals = np.arange(mindat, maxdat, wbin)

    results = np.array([
        transform(mzdata, x, window_fwhm, diffrange=diffrange, norm=norm)[1]
        for x in xvals
    ])

    intdat = results[:, :, 1]
    yvals = np.unique(results[:, :, 0])
    xgrid, ygrid = np.meshgrid(xvals, yvals, indexing="ij")
    out = np.transpose([np.ravel(xgrid), np.ravel(ygrid), np.ravel(intdat)])
    return out


def win_fft_grid(rawdata, binsize, wbin, window_fwhm, diffrange, norm=True):
    return _windowed_fft_grid(rawdata, binsize, wbin, window_fwhm, diffrange, norm, windowed_fft)


def win_fft_grid_single(rawdata, binsize, wbin, window_fwhm, diffrange, norm=True):
    return _windowed_fft_grid(rawdata, binsize, wbin, window_fwhm, diffrange, norm, windowed_fft_single)


def win_fft_diff(rawdata, binsize=0.05, sigma=1000, diffrange=None, norm=True):
    from unidec.tools import gsmooth, linearize

    smoothdata = deepcopy(rawdata)
    smoothdata = gsmooth(smoothdata, 1000)
    mzdata = linearize(rawdata, binsize, 3)
    mzdata = pad_two_power(mzdata)
    maxpos = smoothdata[np.argmax(smoothdata[:, 1]), 0]
    maxdiff, fftdat = windowed_fft(mzdata, maxpos, sigma, diffrange=diffrange, norm=norm)
    print("Difference:", maxdiff)
    return maxdiff, fftdat
