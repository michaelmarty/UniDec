"""Fitting of overlapping peaks in a mass defect distribution."""

import numpy as np
import unidec.tools as ud
import scipy.optimize as opt


def make_mass_list(massdat, arrayin, psfun, posarray, nparam=3, maxshift=None, *args):
    """
    Simulate the sum of the peaks defined in arrayin, scaled to the maximum of massdat.

    The intensity is cut to 10% if any width or area is negative and again if any peak moves more than maxshift.

    :param massdat: Data to be fit (N x 2)
    :param arrayin: Peak parameters in groups of nparam, starting with (mid, fwhm, area)
    :param psfun: Peak shape function integer code
    :param posarray: Reference position of each peak
    :param nparam: Number of parameters for each peak
    :param maxshift: Largest shift allowed from posarray. Default is None, which sets no limit.
    :param args: Not used
    :return: Array of summed peak intensities (length N)
    """
    length = len(massdat)
    output = np.zeros(length)
    array = np.reshape(arrayin, (-1, nparam))

    for i in np.arange(0, len(array)):
        output += ud.make_peak_shape(massdat[:, 0], psfun, array[i, 1], array[i, 0], norm_area=True, speedy=True) * array[i, 2]
    if np.amax(output) != 0:
        output = output / np.amax(output) * np.amax(massdat[:, 1])
    if np.any(array[:, 1:] < 0):
        output *= 0.1
    if maxshift is not None and np.any(np.abs(array[:, 0] - posarray) > maxshift):
        output *= 0.1
    return output


def error_function(array, massdat, psfun, posarray, nparam, maxshift, *args):
    error = (massdat[:, 1] - make_mass_list(massdat, array, psfun, posarray, nparam, maxshift, *args)) ** 2
    return error

def error_function2(array, massdat, psfun, posarray, nparam, maxshift, *args):
    return np.sum(error_function(array, massdat, psfun, posarray, nparam, maxshift, *args))


def least_squares_minimize(massdat, array, psfun, posarray, nparam=3, maxshift=None, *args):
    """
    Perform least squares minimization of peaks defined in array to massdat.
    :param massdat: Data to fit
    :param array: Array of parameters for defining peaks that will be fit
    :param psfun: Peak shape function integer code
    :param args: Extra arguments for make_mass_list
    :param posarray: Reference position of each peak
    :param nparam: Number of parameters for each peak
    :param maxshift: Largest shift allowed from posarray. Default is None, which sets no limit.
    :return: Best fit of values in array
    """

    #fit = opt.leastsq(error_function, np.ravel(array), args=(massdat, psfun, posarray, nparam, maxshift, args))[0]
    fit = opt.minimize(error_function2, np.ravel(array), args=(massdat, psfun, posarray, nparam, maxshift, args), method="trust-constr").x


    return np.reshape(fit, (-1, nparam))


def MD_Fitter(data, mds=None, maxshift=0.1, widthguess=0.05, shiftguess=None, plot=False):
    mds = np.asarray(mds, dtype=float)
    if mds.ndim != 1 or not mds.size:
        raise ValueError("Supply at least one mass defect to fit.")

    data[:, 1] = data[:, 1] - np.amin(data[:, 1])
    scale = np.amax(data[:, 1])
    if scale == 0:
        return np.column_stack((mds, np.full_like(mds, widthguess), np.zeros_like(mds))), np.zeros(len(data))
    data[:, 1] = data[:, 1] / scale

    if shiftguess is None:
        peaks = ud.peakdetect(data, threshold=0.1)
        shifts = peaks[:, 0] - mds[:, None]
        shiftguess = shifts.flat[np.argmin(np.abs(shifts))]
        if np.abs(shiftguess) > maxshift:
            print("Shift Guess too High:", shiftguess, maxshift)
            shiftguess = 0
        else:
            print("Guess for shift:", shiftguess)

    error = np.inf
    finalfit = None
    finalfitdat = None
    centers = mds + shiftguess
    heights = [ud.data_extract(data, center, 0) for center in centers]
    for multiplier in (0.75, 1., 1.25):
        widths = np.full_like(mds, multiplier * widthguess)
        guessarray = np.column_stack((centers, widths, heights)).ravel()
        fit = least_squares_minimize(data, guessarray, 0, mds, nparam=3, maxshift=maxshift)
        fitdat = make_mass_list(data, fit, 0, mds, nparam=3)

        newerror = np.sum((data[:, 1] - fitdat) ** 2)
        if newerror < error:
            error = newerror
            finalfit = fit
            finalfitdat = fitdat
    fit = finalfit
    fitdat = finalfitdat
    print(fit, error)

    if plot:
        import matplotlib.pyplot as plt
        plt.subplot(121)
        plt.plot(data[:, 0], data[:, 1], color="k")
        plt.plot(data[:, 0], fitdat, linestyle="--", color="r")
        for i, m in enumerate(mds):
            fdat = make_mass_list(data, fit[i], 0, mds, nparam=3)
            plt.plot(data[:,0], fdat*fit[i,2], label=str(i))
        plt.legend()
        plt.subplot(122)
        plt.bar(np.arange(len(mds)), fit[:, -1])
        plt.show()

    return fit, fitdat


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description="Fit peaks to a one-dimensional mass defect spectrum.")
    parser.add_argument("spectrum")
    parser.add_argument("defects", type=float, nargs="+")
    args = parser.parse_args()
    MD_Fitter(np.loadtxt(args.spectrum), args.defects, plot=True)
