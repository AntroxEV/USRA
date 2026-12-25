"""Linear one-dimensional site response for power spectral densities."""

import numpy as np


def lin_conv_psd(layers, signal, flag, G, ro, csi, PSDbed, omega):
    """Translate the MATLAB linear PSD transfer-matrix calculation.

    ``G``, ``ro``, and ``csi`` include the properties at the base boundary,
    in addition to the entries corresponding to ``layers``.
    """
    layer_thicknesses = np.asarray(layers).ravel(order="F")
    shear_modulus = np.asarray(G).ravel(order="F")
    density = np.asarray(ro).ravel(order="F")
    damping = np.asarray(csi).ravel(order="F")
    bedrock_psd = np.asarray(PSDbed).ravel(order="F")
    angular_frequency = np.asarray(omega).ravel(order="F")
    shake91 = 0

    z = np.concatenate(([0.0], np.cumsum(layer_thicknesses)))
    n = z.size
    nlayer = layer_thicknesses.size
    numfreq = angular_frequency.size
    if flag == 0:
        ilayer = n - 1
    elif flag == 1:
        ilayer = 0
    else:
        raise ValueError("flag must be 0 or 1")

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
                * angular_frequency[frequency_index] ** 2
                / Gx[index]
            )

    A = np.empty((n, numfreq), dtype=complex)
    B = np.empty((n, numfreq), dtype=complex)
    A[0, :] = 1.0
    B[0, :] = 1.0
    for frequency_index in range(numfreq):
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

    H = np.empty((n, numfreq), dtype=complex)
    denominator = A[ilayer, :] + B[ilayer, :]
    for index in range(n):
        H[index, :] = (A[index, :] + B[index, :]) / denominator

    signal = signal.lower()
    if signal == "outcrop":
        hbed = (A[nlayer - 1, :] + B[nlayer - 1, :]) / (
            2.0 * A[nlayer - 1, :]
        )
        Ubed = np.abs(hbed) ** 2 * bedrock_psd
    elif signal == "inside":
        Ubed = bedrock_psd
    else:
        raise ValueError("signal must be 'outcrop' or 'inside'")

    PSD = np.empty((n, numfreq), dtype=float)
    for index in range(n):
        PSD[index, :] = np.abs(H[index, :]) ** 2 * Ubed
    Hsoil = H
    return Hsoil, PSD, z
