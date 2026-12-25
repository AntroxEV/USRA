"""FFT and symmetric angular-frequency axis used by USRA."""

import numpy as np


def fft_compl(acc, t, NFFT=None):
    """Return the shifted FFT and angular-frequency vector.

    The odd/even frequency-grid construction follows ``FFTcompl.m`` exactly,
    including its endpoint-inclusive grid for odd transform lengths.
    """
    acceleration = np.asarray(acc).ravel(order="F")
    times = np.asarray(t).ravel(order="F")
    dt = times[1] - times[0]
    sampling_frequency = 1.0 / dt
    if NFFT is None:
        nfft = 1 << (acceleration.size - 1).bit_length()
    else:
        nfft = NFFT

    if nfft % 2 == 0:
        frequency = (
            sampling_frequency
            / 2.0
            * np.linspace(-1.0, 1.0, nfft + 1)[:-1]
        )
    else:
        frequency = (
            sampling_frequency
            / 2.0
            * np.linspace(-1.0, 1.0, nfft)
        )

    shifted_fft = np.fft.fftshift(np.fft.fft(acceleration, n=nfft))
    omega = 2.0 * np.pi * frequency
    return shifted_fft, omega
