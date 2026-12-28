"""Equivalent-linear one-dimensional site response for time histories."""

import numpy as np
from scipy.io import loadmat
from scipy.signal import butter, lfilter

from .baseline import baseline
from .diffsec import diffsec
from .equivalent import equivalent
from .fft_compl import fft_compl


def lin_eq_conv_th(layers: list, soilmat: tuple, LinEq: list[bool],  motion: tuple, inputlocation: str, deconv: bool, settings: dict):

    #SETTINGS:
    G, ro, csi = soilmat
    t, acc = motion
    npoint = settings["zeropad"]
    R2 = settings["InputScaling"]
    GammaRat = settings["GammaRat"]
    shake91 = settings["shake91"]
    polin = settings["polin"]
    tolmax = settings["tolmax"]
    loops = settings["loops"]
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
    zrel=np.concatenate((np.cumsum(layer_thicknesses)/2,[0.0]))
    n = z.size
    if deconv == False:
        ilayer = n - 1 #bedrock
    elif deconv == True:
        ilayer = 0 #ground surface
    else:
        raise ValueError("deconv must be True or False")

    dt = times[1] - times[0]
    nt = times.size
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
    # SOLVER: RUNNING THE LINEAR EQUIVALENT CONVOLUTIONAL SOLVER
    # --------------------------------------------------------------------
    Gmax=G; # initial values
    Csi=csi; # initial values
    Ro=ro; # initial values
    Geq = Gmax
    csieq = Csi
    ciclo = 0
    tol = np.inf
    while tol >= tolmax:
        Gx = np.empty(n, dtype=complex)
        #Complex shear modulus for each layer
        for index in range(n):
            if shake91 == 0:
                Gx[index] = Geq[index] * (1.0 + 2.0j * csieq[index])
            elif shake91 == 1:
                Gx[index] = Geq[index] * (
                    (1.0 - 2.0 * csieq[index] ** 2)
                    + 2.0j
                    * csieq[index]
                    * np.emath.sqrt(1.0 - csieq[index] ** 2)
                )
        #wave number for each layer and frequency
        K = np.empty((n, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            for index in range(n):
                K[index, frequency_index] = np.sqrt(
                    ro[index]
                    * omega[frequency_index] ** 2
                    / Gx[index]
                )
        # Boundary conditions for each layer and frequency
        A = np.empty((n, numfreq), dtype=complex)
        B = np.empty((n, numfreq), dtype=complex)
        # Continuity conditions for each layer and frequency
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
        #Shear deformation for each layer and frequency
        Gamma = np.empty((n, numfreq), dtype=complex)
        for frequency_index in range(numfreq):
            for index in range(n):
                phase = 1j * K[index, frequency_index] * zrel[index]
                Gamma[index, frequency_index] = (
                    1j
                    * K[index, frequency_index]
                    * (
                        A[index, frequency_index] * np.exp(phase)
                        - B[index, frequency_index] * np.exp(-phase)
                    )
                )
        #Transfer function for each layer and frequency
        H = np.empty((n, numfreq), dtype=complex)
        denominator = A[ilayer, :] + B[ilayer, :]
        for index in range(n):
            H[index, :] = (A[index, :] + B[index, :]) / denominator
        # Location of the input motion: outcrop or inside the soil column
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
        #Free field motion for each layer and frequency
        Uff = np.empty((n, numfreq), dtype=complex)
        for index in range(n):
            Uff[index, :] = Ubed * H[index, :]

        # Convert the shear deformation to the time domain
        Gammat = np.empty((n, 2 * numfreq - 1, 1))
        for index in range(n):
            Gammaff = Gamma[index, :] * (Uff[0, :, 0] / 2.0)
            full_spectrum = np.concatenate((np.conj(Gammaff[1:][::-1]), Gammaff))
            Gammat[index, :, 0] = np.fft.ifft(
                np.fft.ifftshift(full_spectrum)
            ).real
        # Update the shear modulus and damping ratio for each layer based on the equivalent linear method
        Gnew = np.empty(n)
        csii = np.empty(n)
        for index in range(n):
            if LinEq[index] == False:  #use linear elastic properties for this layer
                Gnew[index] = Gmax[index]
                csii[index] = csi[index] * 100.0
            else:
                gammaeff = (
                    np.max(np.abs(Gammat[index, :, 0])) * GammaRat * 100.0
                )
                rappGi, Csii = equivalent(ndata, gammaeff, int(material))
                Gnew[index] = rappGi * Gmax[index]
                csii[index] = Csii

        Cconv = np.abs(csi - csii / 100.0) / csi * 100.0
        Gconv = np.abs(G - Gnew) / G * 100.0
        conver = np.concatenate((Cconv, Gconv))
        tol = np.max(conver)
        #Update the shear modulus and damping ratio for the next iteration
        Geq = Gnew
        csieq = csii / 100.0
        if ciclo > loops:
            break
        ciclo += 1
    #---------------------------------------------------------------------
    # END OF THE SOLVER: RUNNING THE LINEAR EQUIVALENT CONVOLUTIONAL SOLVER
    #---------------------------------------------------------------------

    Afft = np.zeros((n, nt, 1))
    for index in range(n):
        U = Uff[index, :, 0]
        full_spectrum = np.concatenate((np.conj(U[1:][::-1]), U))
        Ut = np.fft.ifft(np.fft.ifftshift(full_spectrum)).real
        Afft[index, :, 0] = diffsec(Ut[:nt], dt)

    return Afft, times, H, omega, z, Geq, csieq
