"""Acceleration response spectrum using matrix-exponential integration."""

import numpy as np

from .matrix_exponential_integrator import matrix_exponential_integrator


def resp_spectr_mexp(acc, dt, *varargin):
    """Return spectral acceleration and periods for the input acceleration."""
    T1 = 0.02
    T2 = 4.0
    csi = 0.05
    if len(varargin) == 1:
        n = int(varargin[0])
        T = np.linspace(T1, T2, n)
    elif len(varargin) == 2:
        n = int(varargin[0])
        csi = varargin[1]
        T = np.linspace(T1, T2, n)
    else:
        step = 0.02
        T = np.arange(T1, T2 + step / 2.0, step)

    acceleration = np.asarray(acc).ravel(order="F")
    f = 1.0 / T
    Sa = np.empty(T.size)
    M = 1.0
    for index in range(T.size):
        wo = 2.0 * np.pi * f[index]
        K = wo**2 * M
        C = 2.0 * csi * wo * M
        Y = matrix_exponential_integrator(K, M, C, acceleration, dt)
        Sa[index] = wo**2 * np.max(np.abs(Y[0, :]))
    return Sa, T
