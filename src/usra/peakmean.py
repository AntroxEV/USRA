"""Vanmarcke-style peak factor estimate from a power spectral density."""

import numpy as np
from scipy.integrate import trapezoid


def peakmean(PSD, wc, p, Ts):
    """Return peak mean, peak count, and zeroth spectral moment."""
    psd = np.asarray(PSD)
    frequencies = np.asarray(wc)
    lb0 = trapezoid(psd, frequencies)
    lb1 = trapezoid(frequencies * psd, frequencies)
    lb2 = trapezoid(frequencies**2 * psd, frequencies)
    niplus = np.sqrt(lb2 / lb0) / (2.0 * np.pi)
    q = np.sqrt(1.0 - lb1**2 / (lb0 * lb2))
    exceedance_scale = 2.0 * niplus * Ts / (-np.log(p))
    npeak = np.sqrt(
        2.0
        * np.log(
            exceedance_scale
            * (
                1.0
                - np.exp(
                    -q**1.2
                    * np.sqrt(np.pi * np.log(exceedance_scale))
                )
            )
        )
    )
    pm = np.sqrt(lb0) * npeak
    return pm, npeak, lb0
