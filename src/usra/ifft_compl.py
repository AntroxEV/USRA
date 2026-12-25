"""Real-valued inverse FFT for USRA's shifted symmetric spectrum."""

import numpy as np


def ifft_compl(U):
    """Apply ``ifftshift`` and inverse FFT, returning the real component."""
    spectrum = np.asarray(U).ravel(order="F")
    return np.fft.ifft(np.fft.ifftshift(spectrum)).real
