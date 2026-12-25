"""Equivalent-linear one-dimensional site response for time histories."""

import numpy as np
from scipy.io import loadmat
from scipy.signal import butter, lfilter

from .baseline import baseline
from .diffsec import diffsec
from .equivalent import equivalent
from .fft_compl import fft_compl


def lin_eq_conv_th(layers, signal, flag, G, ro, csi, ndata, mat, acc, t):
    """Translate the MATLAB iterative equivalent-linear time-history solver."""
    settings = loadmat("solversettings.mat", simplify_cells=True)["sdata"]
    R = settings["R"]
    R2 = settings["R2"]
    loops = settings["maxloops"]
    tolmax = settings["tolmax"]
    npoint = settings["zeropad"]

    layer_thicknesses = np.asarray(layers).ravel(order="F")
    G = np.asarray(G).ravel(order="F")
    ro = np.asarray(ro).ravel(order="F")
    csi = np.asarray(csi).ravel(order="F")
    Mat = np.asarray(mat).ravel(order="F")
    acceleration = np.asarray(acc)
    if acceleration.ndim == 1:
        acceleration = acceleration.reshape(-1, 1)
    times = np.asarray(t).ravel(order="F")
    shake91 = 0

    z = np.concatenate(([0.0], np.cumsum(layer_thicknesses)))
    zi = np.concatenate((layer_thicknesses / 2.0, [0.0]))
    n = z.size
    if flag == 0:
        ilayer = n - 1
    elif flag == 1:
        ilayer = 0
    else:
        raise ValueError("flag must be 0 or 1")

    Gmax = G.copy()
    dt = times[1] - times[0]
    nt = times.size
    t2 = times.copy()
    if npoint != 0:
        xspace = np.logspace(0.0, 1.0, int(npoint)) - 1.0
        last_acceleration = acceleration.ravel(order="F")[-1]
        coda = last_acceleration / 9.0 * (9.0 - xspace)
        acceleration = np.concatenate(
            (acceleration, coda.reshape(-1, 1)), axis=0
        )
        stop = (npoint + times.size - 1) * dt
        extra_times = np.arange(times[-1] + dt, stop + dt / 2.0, dt)
        times = np.concatenate((times, extra_times))

    fs = 1.0 / dt
    wb = 20.0 * 2.0 * np.pi
    filter_b, filter_a = butter(2, wb / 2.0 / fs, btype="low")
    y = lfilter(filter_b, filter_a, acceleration, axis=0)
    y = baseline(y, dt, 2)
    fomega, omega = fft_compl(y[:, 3], times)
    indw = np.flatnonzero(omega == 0)[0]
    fomega = fomega[indw:]
    omega = omega[indw:]
    numfreq = omega.size

    ciclo = 0
    tol = np.inf
    while tol >= tolmax:
        Gx = np.empty(n, dtype=complex)
        for index in range(n):
            if shake91 == 0:
                Gx[index] = G[index] * (1.0 + 2.0j * csi[index])
            elif shake91 == 1:
                Gx[index] = G[index] * (
                    (1.0 - 2.0 * csi[index] ** 2)
                    + 2.0j
                    * csi[index]
                    * np.emath.sqrt(1.0 - csi[index] ** 2)
                )

        K = np.empty((n, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            for index in range(n):
                K[index, frequency_index] = np.sqrt(
                    ro[index]
                    * omega[frequency_index] ** 2
                    / Gx[index]
                )

        A = np.empty((n, numfreq), dtype=complex)
        B = np.empty((n, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            A[0, frequency_index] = 1.0
            B[0, frequency_index] = 1.0
            for index in range(1, n):
                alpha = np.sqrt(
                    ro[index - 1]
                    * Gx[index - 1]
                    / (ro[index] * Gx[index])
                )
                phase = (
                    1j
                    * K[index - 1, frequency_index]
                    * layer_thicknesses[index - 1]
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

        Gamma = np.empty((n, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            for index in range(n):
                phase = 1j * K[index, frequency_index] * zi[index]
                Gamma[index, frequency_index] = (
                    1j
                    * K[index, frequency_index]
                    * (
                        A[index, frequency_index] * np.exp(phase)
                        - B[index, frequency_index] * np.exp(-phase)
                    )
                )

        H = np.empty((n, numfreq, 1), dtype=complex)
        denominator = A[ilayer, :] + B[ilayer, :]
        for index in range(n):
            H[index, :, 0] = (A[index, :] + B[index, :]) / denominator

        signal = signal.lower()
        if signal == "outcrop":
            Ubed = (
                (A[n - 1, :] + B[n - 1, :])
                / (2.0 * A[n - 1, :])
                * fomega
            )
        elif signal == "inside":
            Ubed = fomega
        else:
            raise ValueError("signal must be 'outcrop' or 'inside'")

        Uff = np.empty((n, numfreq, 1), dtype=complex)
        for index in range(n):
            Uff[index, :, 0] = Ubed * H[index, :, 0]

        Gammat = np.empty((n, 2 * numfreq - 1, 1))
        for index in range(n):
            Gammaff = Gamma[index, :] * (Uff[0, :, 0] / 2.0)
            full_spectrum = np.concatenate((np.conj(Gammaff[1:][::-1]), Gammaff))
            Gammat[index, :, 0] = np.fft.ifft(
                np.fft.ifftshift(full_spectrum)
            ).real

        Gnew = np.empty(n)
        csii = np.empty(n)
        for index in range(G.size):
            material = Mat[index]
            if material == 0:
                Gnew[index] = Gmax[index]
                csii[index] = csi[index] * 100.0
            else:
                gammaeff = (
                    np.max(np.abs(Gammat[index, :, 0])) * R * R2 * 100.0
                )
                rappGi, Csii = equivalent(ndata, gammaeff, int(material))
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

    Afft = np.zeros((n, nt, 1))
    for index in range(n):
        U = Uff[index, :, 0]
        full_spectrum = np.concatenate((np.conj(U[1:][::-1]), U))
        Ut = np.fft.ifft(np.fft.ifftshift(full_spectrum)).real
        Afft[index, :, 0] = diffsec(Ut[:nt], dt)

    return Afft, t2, H, omega, z
