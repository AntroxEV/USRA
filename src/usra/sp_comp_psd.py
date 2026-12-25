"""Spectrum-compatible power spectral density recurrence."""

import numpy as np


def sp_comp_psd(RSA, wc, Ts):
    """Return the compatible PSD and estimated peak counts."""
    target_spectrum = np.asarray(RSA).ravel(order="F")
    frequencies = np.asarray(wc).ravel(order="F")
    nw = frequencies.size
    xi = 0.05
    dw = frequencies[1] - frequencies[0]
    p = 0.5
    G = np.zeros(nw)
    npeak = np.zeros(nw)

    for index in range(1, nw):
        nu = Ts / (2.0 * np.pi) * frequencies[index] / (-np.log(p))
        du = np.sqrt(
            1.0
            - 1.0
            / (1.0 - xi**2)
            * (
                1.0
                - 2.0
                / np.pi
                * np.arctan(xi / np.sqrt(1.0 - xi**2))
            )
            ** 2
        )
        npeak[index] = np.sqrt(
            2.0
            * np.log(
                2.0
                * nu
                * (
                    1.0
                    - np.exp(
                        -du**1.2
                        * np.sqrt(np.pi * np.log(2.0 * nu))
                    )
                )
            )
        )
        G[index] = (
            4.0
            * xi
            / (
                frequencies[index] * np.pi
                - 4.0 * xi * frequencies[index - 1]
            )
            * (
                target_spectrum[index] ** 2 / npeak[index] ** 2
                - dw * np.sum(G)
            )
        )

    G[G < 0] = 0
    npeak[G < 0] = 0
    return G, npeak
