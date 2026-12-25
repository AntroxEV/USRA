"""Average one-sided acceleration PSD from time-history realizations."""

import numpy as np


def acc2psd(Matr):
    """Return average PSD in angular-frequency units and frequency in Hz.

    ``Matr`` has time in its first column and one acceleration realization per
    subsequent column, matching the MATLAB input layout.
    """
    data = np.asarray(Matr, dtype=np.result_type(Matr, float)).copy()
    n, m = data.shape
    n_accelerograms = m - 1
    times = data[:, 0]
    dt = times[1] - times[0]
    sampling_frequency = 1.0 / dt

    if n % 2 > 0:
        padded_row = np.zeros((1, m), dtype=data.dtype)
        padded_row[0, 0] = times[-1] + dt
        data = np.concatenate((data, padded_row), axis=0)
        n, m = data.shape

    psdi = np.zeros((n // 2 + 1, m), dtype=float)
    for column in range(1, n_accelerograms + 1):
        xdft = np.fft.fft(data[:, column])
        psdx = (1.0 / (sampling_frequency * n)) * np.abs(
            xdft[: n // 2 + 1]
        ) ** 2
        psdx[1:-1] *= 2.0
        psdi[:, column] = psdx / (2.0 * np.pi)

    freq = np.arange(n // 2 + 1) * sampling_frequency / n
    PSD = np.mean(psdi[:, 1:], axis=1)
    return PSD, freq
