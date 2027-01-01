"""Native charge offset calculations, free of GUI code."""
import numpy as np

import unidec.tools as ud


def charge_offsets(massaxis, chargeaxis):
    """Return each charge minus the native charge predicted for its mass, as a mass by charge grid."""
    mgrid, zgrid = np.meshgrid(massaxis, chargeaxis, indexing='ij')
    return ud.get_z_offset(mgrid, zgrid)


def total_by_offset(offsets, intensity, low, high, halfwidth=1):
    """Sum the intensity within ``halfwidth`` of offsets from ``low`` up to ``high`` in steps of 0.5.

    Each window includes its lower limit and excludes its upper limit. Returns rows of offset and total.
    """
    return np.array([[f, np.sum(intensity[(offsets >= f - halfwidth) & (offsets < f + halfwidth)])]
                     for f in np.arange(low, high, 0.5)])


def select_offset(offsets, intensity, center, width, gaussian=False):
    """Return the intensity near one offset, with everything else set to zero.

    ``width`` is the half width of a box, or the standard deviation of a Gaussian cut off at three
    standard deviations. A Gaussian of zero width is treated as a box.
    """
    gaussian = gaussian and width > 0
    cutoff = 3 * width if gaussian else width
    selected = intensity * ((offsets >= center - cutoff) & (offsets < center + cutoff))
    if gaussian:
        selected = selected * np.exp(-((offsets - center) ** 2.) / (2. * width * width))
    return selected


def extract_peaks(spectra, peaks, window):
    """Return the local maximum and the area of every peak in every spectrum, as spectrum by peak grids.

    ``window`` is a number of points. The area is zero for peaks without an integration range.
    """
    heights = np.zeros((len(spectra), len(peaks)))
    areas = np.zeros_like(heights)
    for i, spectrum in enumerate(spectra):
        for j, peak in enumerate(peaks):
            heights[i, j] = ud.localmax2(spectrum[:, 1], ud.nearest(spectrum[:, 0], peak.mass), window)
            if not ud.isempty(peak.integralrange):
                areas[i, j] = ud.integrate(spectrum, peak.integralrange[0], peak.integralrange[1])[0]
    return heights, areas
