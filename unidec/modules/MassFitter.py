"""Fitting of overlapping peaks in a deconvolved mass spectrum."""

import numpy as np
import scipy.optimize as opt

from unidec import tools as ud

__author__ = 'Michael.Marty'


def make_mass_list(massdat, arrayin, psfun, startarray, *args):
    """
    Simulate the sum of the peaks defined in arrayin on the mass axis of massdat.

    The intensity is cut to 10% if any width or area is negative to steer the fit away from those values.

    :param massdat: Data to be fit (N x 2)
    :param arrayin: P x 3 array of peak parameters (mid, fwhm, area)
    :param psfun: Peak shape function integer code
    :param startarray: Starting array (not currently used but can be used to restrict some guesses)
    :param args: Not used. Accepts the options passed to the fit.
    :return: Array of summed peak intensities (length N)
    """
    length = len(massdat)
    output = np.zeros(length)
    num = len(arrayin.flatten()) / 3
    array = np.reshape(arrayin, (int(num), 3))

    for i in range(0, len(array)):
        output += ud.make_peak_shape(massdat[:, 0], psfun, array[i, 1], array[i, 0], norm_area=True) * array[i, 2]
    if np.any(array[:, 1:] < 0):
        output *= 0.1
    # if (np.any(array[:,1]>startarray[:,1]*100000) or np.any(np.ravel(array)<0)):
    #    output=0*output
    return output


def error_function(array, massdat, psfun, startarray, *args):
    """
    Error function for least_squares_minimize
    :param array: Array of test parameters
    :param massdat: Mass data to be fit
    :param psfun: Peak shape function integer code
    :param startarray: Starting array (not currently used but can be used to restrict some guesses)
    :param args: Extra arguments for make_mass_list
    :return: Squared errors array
    """
    error = (massdat[:, 1] - make_mass_list(massdat, array, psfun, startarray, *args)) ** 2
    return error


def least_squares_minimize(massdat, array, psfun, *args):
    """
    Perform least squares minimization of peaks defined in array to massdat.
    :param massdat: Data to fit
    :param array: Array of parameters for defining peaks that will be fit
    :param psfun: Peak shape function integer code
    :param args: Extra arguments for make_mass_list
    :return: Best fit of values in array
    """
    fit = opt.leastsq(error_function, np.ravel(array), args=(massdat, psfun, array, args))[0]
    num = len(array.flatten()) / 3
    fit = np.reshape(fit, (int(num), 3))
    return fit


class MassFitter:
    """
    Class for fitting zero-charge mass spectrum to overlapping peaks.
    """

    def __init__(self, massdat, guessarray, psfun, *args):
        """
        Initialize values and set initial guesses.

        Guess array can be fed in several things. If there are five columns, it expects a P x 5 grid.

        [mass, mass fwhm, charge (not used), charge std (not used), intensity]

        If there are only two columns, it expects a P x 2 grid

        [mass, intensity]

        :param massdat: Mass data to be fit
        :param guessarray: Array of initial peak parameters
        :param psfun: Peak shape function integer code
        :param args: Arguments passed to fits and guesses.
        :return: fitdat
        """
        self.massdat = massdat
        self.finarray = guessarray
        self.psfun = psfun
        self.fit = None
        self.fitdat = None
        try:
            self.initguess = np.array([[self.finarray[i, 0], self.finarray[i, 1] * 1,
                                        self.finarray[i, 4] * self.finarray[i, 1] * 1 * np.sqrt(2 * np.pi)] for i in
                                       range(0, len(self.finarray))])
        except IndexError:
            if "smallguess" in args:
                self.initguess = np.array(
                    [[self.finarray[i, 0], 0.5, self.finarray[i, 1]] for i in range(0, len(self.finarray))])
            elif "microguess" in args:
                self.initguess = np.array(
                    [[self.finarray[i, 0], 0.1, self.finarray[i, 1]] for i in range(0, len(self.finarray))])
                self.initguess[len(self.initguess)-1,1]=10
            else:
                self.initguess = np.array(
                    [[self.finarray[i, 0], 500., self.finarray[i, 1]] for i in range(0, len(self.finarray))])
        print("Inital Guess: ", self.initguess)

    def perform_fit(self, *args):
        """Fit the mixture and store the result on this instance.

        Pass ``"sort"`` to sort parameter rows by center mass.

        Returns
        -------
        tuple of numpy.ndarray
            The fitted intensities on the original mass axis and the
            ``(P, 3)`` array of peak center, FWHM, and area.
        """
        self.fit = least_squares_minimize(self.massdat, self.initguess, self.psfun, *args)
        self.fitdat = make_mass_list(self.massdat, self.fit, self.psfun, self.finarray, *args)
        if "sort" in args:
            self.fit = self.fit[self.fit[:, 0].argsort()]
        return self.fitdat, self.fit
