"""Shinozuka frequency-domain quasi-stationary time-history generation."""

import numpy as np
from scipy.interpolate import interp1d


def qsth_generation(nU, t, ww, G0, phi, *, rng=None):
    """Generate modulated acceleration realizations from a one-sided PSD."""
    times = np.asarray(t).ravel(order="F")
    frequencies = np.asarray(ww).ravel(order="F")
    spectrum = np.asarray(G0).ravel(order="F")
    modulation = np.asarray(phi).ravel(order="F")

    nt = times.size
    dt = times[1] - times[0]
    wn = np.pi / dt
    omegatot = np.linspace(-wn, wn, nt)
    df = 1.0 / (nt * dt)
    w = np.zeros((nU, nt))
    random_source = np.random if rng is None else rng
    phir = 2.0 * np.pi * random_source.random((nt, nU))

    s0 = np.concatenate((spectrum[1:][::-1] / 2.0, spectrum / 2.0))
    wwq = np.concatenate((-frequencies[1:][::-1], frequencies))
    s0i = interp1d(
        wwq,
        s0,
        kind="linear",
        bounds_error=False,
        fill_value=np.nan,
    )(omegatot)
    s0i[np.isnan(s0i)] = 0

    for realization in range(nU):
        for index in range(nt):
            w[realization, :] += np.sqrt(
                2.0 * s0i[index] * 2.0 * np.pi * df
            ) * np.cos(omegatot[index] * times + phir[index, realization])
        w[realization, :] *= modulation

    Matr = np.column_stack((times, w.T))
    return Matr, omegatot
