"""Second-order finite-difference derivative."""

import numpy as np


def diffsec(funz, dh):
    """Compute the second derivative at interior points, padding edges with 0."""
    samples = np.asarray(funz)
    if samples.ndim == 0:
        dim = 1
        samples = samples.reshape(1)
    elif samples.size == 0:
        dim = 0
    else:
        dim = max(samples.shape)
        samples = samples.ravel(order="F")

    if dim < 3:
        raise ValueError("funz must contain at least three samples")

    der = np.zeros(dim, dtype=np.result_type(samples, float))
    for index in range(1, dim - 1):
        der[index] = (
            samples[index + 1] - 2 * samples[index] + samples[index - 1]
        ) / dh**2
    return der
