"""Linear one-dimensional site response for acceleration time histories."""

import numpy as np
from scipy.io import loadmat
from scipy.signal import butter, lfilter

from .baseline import baseline
from .diffsec import diffsec
from .fft_compl import fft_compl





def lin_conv_th(layers: list, soilmat: tuple, motion: tuple, inputlocation: str, deconv: bool, settings: dict):

    #SETTINGS:
    G, ro, csi = soilmat
    t, acc = motion
    npoint = settings["zeropad"]
    R2 = settings["InputScaling"]
    shake91 = settings["shake91"]
    polin = settings["polin"]
    layer_thicknesses = np.asarray(layers).ravel(order="F")
    shear_modulus = np.asarray(G).ravel(order="F")
    density = np.asarray(ro).ravel(order="F")
    damping = np.asarray(csi).ravel(order="F")
    if deconv == True:
        acceleration = np.multiply(R2, np.asarray(acc).ravel(order="F").reshape(-1, 1))
    else:
        acceleration = np.asarray(acc).ravel(order="F").reshape(-1, 1)
    if acceleration.ndim == 1:
        acceleration = acceleration.reshape(-1, 1)
    times = np.asarray(t).ravel(order="F")
    z = np.concatenate(([0.0], np.cumsum(layer_thicknesses))) #z-vector
    n = z.size
    if deconv == False:
        ilayer = n - 1 #bedrock
    elif deconv == True:
        ilayer = 0 #ground surface
    else:
        raise ValueError("deconv must be True or False")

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
    #FILTERING AND BASELINE CORRECTION
    fs = 1.0 / dt
    wb = 20.0 * 2.0 * np.pi
    filter_b, filter_a = butter(2, wb / 2.0 / fs, btype="low")
    y = lfilter(filter_b, filter_a, acceleration, axis=0)
    y = baseline(y, dt, polin)
    fomega, omega = fft_compl(y[:, 3], times) #fft of the corrected displacement
    indw = np.flatnonzero(omega == 0)[0]
    fomega = fomega[indw:]
    omega = omega[indw:]
    numfreq = omega.size
    # --------------------------------------------------------------------
    # SOLVER: RUNNING THE LINEAR CONVOLUTIONAL SOLVER
    # --------------------------------------------------------------------
    Gx = np.empty(n, dtype=complex)
    for index in range(n):
        if shake91 == 0:
            Gx[index] = shear_modulus[index] * (1.0 + 2.0j * damping[index])
        elif shake91 == 1:
            Gx[index] = shear_modulus[index] * (
                (1.0 - 2.0 * damping[index] ** 2)
                + 2.0j
                * damping[index]
                * np.emath.sqrt(1.0 - damping[index] ** 2)
            )

    K = np.empty((n, numfreq), dtype=complex)
    for frequency_index in range(numfreq):
        for index in range(n):
            K[index, frequency_index] = np.sqrt(
                density[index]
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
                density[index - 1]
                * Gx[index - 1]
                / (density[index] * Gx[index])
            )
            phase = 1j * K[index - 1, frequency_index] * layer_thicknesses[
                index - 1
            ]
            A[index, frequency_index] = (
                0.5 * A[index - 1, frequency_index] * (1.0 + alpha) * np.exp(phase)
                + 0.5
                * B[index - 1, frequency_index]
                * (1.0 - alpha)
                * np.exp(-phase)
            )
            B[index, frequency_index] = (
                0.5 * A[index - 1, frequency_index] * (1.0 - alpha) * np.exp(phase)
                + 0.5
                * B[index - 1, frequency_index]
                * (1.0 + alpha)
                * np.exp(-phase)
            )

    H = np.empty((n, numfreq, 1), dtype=complex)
    denominator = A[ilayer, :] + B[ilayer, :]
    for index in range(n):
        H[index, :, 0] = (A[index, :] + B[index, :]) / denominator

    signal = inputlocation.lower()
    if signal == "outcrop":
        Ubed = (
            (A[n - 1, :] + B[n - 1, :])
            / (2.0 * A[n - 1, :])
            * fomega
        )
    elif signal == "inside":
        Ubed = fomega
    else:
        raise ValueError("inputlocation must be 'outcrop' or 'inside'")

    Uff = np.empty((n, numfreq, 1), dtype=complex)
    for index in range(n):
        Uff[index, :, 0] = Ubed * H[index, :, 0]

    Afft = np.zeros((n, nt, 1))
    for index in range(n):
        U = Uff[index, :, 0]
        full_spectrum = np.concatenate((np.conj(U[1:][::-1]), U))
        Ut = np.fft.ifft(np.fft.ifftshift(full_spectrum)).real
        Afft[index, :, 0] = diffsec(Ut[:nt], dt)

    return Afft, t2, H, omega, z
