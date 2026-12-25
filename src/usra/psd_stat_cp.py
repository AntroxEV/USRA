"""Clough-Penzien stationary power spectral density."""

import numpy as np


_SOIL_PARAMETERS = {
    1: (15.0, 0.6, 0.6, None),
    2: (10.0, 0.4, 0.6, None),
    3: (5.0, 0.2, 0.6, None),
    4: (17.57, 0.54, 0.78, 2.22),
    5: (10.73, 0.78, 0.90, 2.33),
    6: (7.49, 0.84, 1.15, 2.14),
    7: (5.34, 0.88, 1.17, 2.12),
    8: (10.76, 0.77, 1.07, 2.03),
}


def psd_stat_cp(w, typesoil, Sw, *custom_parameters):
    """Return PSD and Clough-Penzien parameters for a soil preset.

    Four extra positional parameters override ``wg, zg, wf, zf``, matching the
    MATLAB function's seven-input override.
    """
    try:
        wg, zg, zf, preset_wf = _SOIL_PARAMETERS[typesoil]
    except (KeyError, TypeError):
        raise ValueError("typesoil must be an integer from 1 through 8") from None

    wf = 0.1 * wg if preset_wf is None else preset_wf
    if len(custom_parameters) == 4:
        wg, zg, wf, zf = custom_parameters

    frequencies = np.asarray(w)
    s0 = Sw**2 / (np.pi * wg * (2.0 * zg + 1.0 / (2.0 * zg)))
    ground_filter = (
        s0 * (1.0 + 4.0 * zg**2 * (frequencies / wg) ** 2)
        / ((1.0 - frequencies**2 / wg**2) ** 2 + 4.0 * zg**2 * frequencies**2 / wg**2)
    )
    high_pass_filter = (
        (frequencies / wf) ** 4
        / ((1.0 - (frequencies / wf) ** 2) ** 2
           + 4.0 * zf**2 * (frequencies / wf) ** 2)
    )
    return ground_filter * high_pass_filter, wg, zg, wf, zf
