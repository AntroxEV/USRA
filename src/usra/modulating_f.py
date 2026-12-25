"""Cacciola-Deodatis quasi-stationary time-history modulation."""

import numpy as np


def modulating_f(t, Ts):
    """Return the modulation function evaluated at the times in ``t``."""
    times = np.asarray(t, dtype=float)
    beta = 9.0 / Ts
    t1 = 2.5 / beta
    t2 = 11.5 / beta

    fi = np.full_like(times, np.nan, dtype=float)
    ramp = times <= t1
    plateau = (times >= t1) & (times <= t2)
    decay = times >= t2
    fi[ramp] = (times[ramp] / t1) ** 2
    fi[plateau] = 1.0
    fi[decay] = np.exp(-beta * (times[decay] - t2))
    return fi
