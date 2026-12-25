"""Incomplete equivalent-linear PSD site-response implementation."""

import numpy as np

from .equivalent import equivalent
from .peakmean import peakmean


def lin_eq_conv_psd(spessorilay, passo, G, ro, csi, materiale, PSDbed, omega):
    """Translate the existing MATLAB equivalent-linear PSD routine as-is.

    The original outcrop TODO and malformed two-argument ``Equivalent`` call
    are retained rather than replaced with assumed behavior.
    """
    R = 0.65
    loops = 80
    tolmax = 0.0001
    segnale = "inside"
    npoint = 0
    shake91 = 0

    layer_thicknesses = np.asarray(spessorilay).ravel(order="F")
    step_sizes = np.asarray(passo).ravel(order="F")
    times = layer_thicknesses / step_sizes
    z = np.zeros(int(np.sum(times)) + 1)
    ind = 0
    for index in range(layer_thicknesses.size):
        for _ in range(int(times[index])):
            z[ind + 1] = z[ind] + step_sizes[index]
            ind += 1

    spessori = np.diff(z)
    z3 = np.concatenate((spessori / 2.0, [0.0]))
    discr = z.size
    ilayer = discr - 1

    G = np.asarray(G).ravel(order="F")
    ro = np.asarray(ro).ravel(order="F")
    csi = np.asarray(csi).ravel(order="F")
    materiale = np.asarray(materiale).ravel(order="F")
    if segnale == "inside":
        G = np.concatenate((G, [G[-1]]))
        ro = np.concatenate((ro, [ro[-1]]))
        csi = np.concatenate((csi, [csi[-1]]))
        materiale = np.concatenate((materiale, [materiale[-1]]))
    Gmax = G.copy()
    Csi = csi.copy()
    Ro = ro.copy()
    Mat = materiale.copy()

    angular_frequency = np.asarray(omega).ravel(order="F")
    bedrock_psd = np.asarray(PSDbed).ravel(order="F")
    numfreq = angular_frequency.size
    ciclo = 0
    tol = np.inf
    while tol >= tolmax:
        Gx = np.empty(discr, dtype=complex)
        for index in range(discr):
            if shake91 == 0:
                Gx[index] = G[index] * (1.0 + 2.0j * csi[index])
            elif shake91 == 1:
                Gx[index] = G[index] * (
                    (1.0 - 2.0 * csi[index] ** 2)
                    + 2.0j
                    * csi[index]
                    * np.emath.sqrt(1.0 - csi[index] ** 2)
                )

        K = np.empty((discr, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            for index in range(discr):
                K[index, frequency_index] = np.sqrt(
                    Ro[index]
                    * angular_frequency[frequency_index] ** 2
                    / Gx[index]
                )

        A = np.empty((discr, numfreq), dtype=complex)
        B = np.empty((discr, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            A[0, frequency_index] = 1.0
            B[0, frequency_index] = 1.0
            for index in range(1, discr):
                alpha = np.sqrt(
                    Ro[index - 1]
                    * Gx[index - 1]
                    / (Ro[index] * Gx[index])
                )
                phase = (
                    1j
                    * K[index - 1, frequency_index]
                    * spessori[index - 1]
                )
                A[index, frequency_index] = (
                    0.5
                    * A[index - 1, frequency_index]
                    * (1.0 + alpha)
                    * np.exp(phase)
                    + 0.5
                    * B[index - 1, frequency_index]
                    * (1.0 - alpha)
                    * np.exp(-phase)
                )
                B[index, frequency_index] = (
                    0.5
                    * A[index - 1, frequency_index]
                    * (1.0 - alpha)
                    * np.exp(phase)
                    + 0.5
                    * B[index - 1, frequency_index]
                    * (1.0 + alpha)
                    * np.exp(-phase)
                )

        Gamma = np.empty((discr, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            for index in range(discr):
                phase = 1j * K[index, frequency_index] * z3[index]
                Gamma[index, frequency_index] = (
                    1j
                    * K[index, frequency_index]
                    * (
                        A[index, frequency_index] * np.exp(phase)
                        - B[index, frequency_index] * np.exp(-phase)
                    )
                )

        H = np.empty((discr, numfreq), dtype=complex)
        denominator = A[ilayer, :] + B[ilayer, :]
        for index in range(discr):
            H[index, :] = (A[index, :] + B[index, :]) / denominator

        segnale = segnale.lower()
        if segnale == "outcrop":
            for _ in range(angular_frequency.size):
                diplay("TO DO - ERROR IN OUTCROP TRANSFER FUNCTION")
        elif segnale == "inside":
            Ubed = bedrock_psd

        PSD = np.empty((discr, numfreq))
        for index in range(discr):
            PSD[index, :] = np.abs(H[index, :]) ** 2 * Ubed

        Gammaff = np.empty((discr, numfreq))
        for index in range(discr):
            Gammaff[index, :] = (
                np.abs(Gamma[index, :]) ** 2 * (PSD[index, :] / 2.0)
            )

        Gammamax = np.empty(G.size)
        for index in range(G.size):
            Gammamax[index] = peakmean(
                Gammaff[index, :], angular_frequency, 0.5, 20
            )[0]

        Gnew = np.empty(G.size)
        csii = np.empty(G.size)
        for index in range(G.size):
            material = Mat[index]
            if material == 0:
                Gnew[index] = Gmax[index]
                csii[index] = csi[index] * 100.0
            else:
                gammaeff = Gammamax[index] * R * 100.0
                rappGi, Csii = equivalent(gammaeff, int(material))
                Gnew[index] = rappGi * Gmax[index]
                csii[index] = Csii

        Cconv = np.abs(csi - csii / 100.0) / csi * 100.0
        Gconv = np.abs(G - Gnew) / G * 100.0
        conver = np.concatenate((Cconv, Gconv))
        tol = np.max(conver)
        G = Gnew
        csi = csii / 100.0
        if ciclo > loops:
            break
        ciclo += 1

    Hsoil = H
    return Hsoil, PSD
