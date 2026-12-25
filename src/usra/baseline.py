"""Polynomial baseline correction for acceleration time histories."""

import numpy as np
from scipy.integrate import cumulative_trapezoid


def baseline(a, dt, n):
    """Return time, corrected acceleration, velocity, displacement, and trend.

    The output column layout mirrors ``baseline.m``. For a single input
    accelerogram, column 4 (zero-based index 3) is the integrated displacement.
    """
    acceleration = np.asarray(a)
    if acceleration.ndim == 1:
        acceleration = acceleration.reshape(-1, 1)

    time = np.arange(max(acceleration.shape), dtype=float) * dt
    if n == 0:
        vcor = cumulative_trapezoid(
            acceleration, time, axis=0, initial=0.0
        )
        dcor = cumulative_trapezoid(vcor, time, axis=0, initial=0.0)
        y = np.concatenate(
            (
                time[:, np.newaxis],
                acceleration,
                vcor,
                dcor,
                np.zeros((max(vcor.shape), 1)),
            ),
            axis=1,
        )
    else:
        ap = np.empty_like(acceleration, dtype=np.result_type(acceleration, float))
        for column in range(acceleration.shape[1]):
            coefficients = np.polyfit(time, acceleration[:, column], n)
            ap[:, column] = np.polyval(coefficients, time)
        acor = acceleration - ap
        vcor = cumulative_trapezoid(acor, time, axis=0, initial=0.0)
        dcor = cumulative_trapezoid(vcor, time, axis=0, initial=0.0)
        y = np.concatenate((time[:, np.newaxis], acor, vcor, dcor, ap), axis=1)
    return y
