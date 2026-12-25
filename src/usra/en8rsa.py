"""Generate the EN 1998-1 elastic response spectrum for soil classes A-E."""

from typing import Optional, Tuple, Union

import numpy as np


_SOIL_PARAMETERS = {
    "A": (1.0, 0.15, 0.4),
    "B": (1.2, 0.15, 0.5),
    "C": (1.15, 0.2, 0.6),
    "D": (1.35, 0.2, 0.8),
    "E": (1.4, 0.15, 0.5),
}


def en8rsa(
    ag: float,
    soiltype: str,
    T: Optional[Union[float, np.ndarray]] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return spectral acceleration and periods for an EN 1998-1 soil class.

    Args:
        ag: Peak ground acceleration, in the desired acceleration units.
        soiltype: Soil class ``"A"`` through ``"E"``.
        T: Optional period value or array. If omitted, 100 periods from 0.02
            to 4 seconds are used.

    Returns:
        A tuple ``(RSA, T)``. Both results are NumPy arrays; their shapes
        match the supplied period input, including scalar inputs.

    Raises:
        ValueError: If ``soiltype`` is not one of ``"A"`` through ``"E"``.
    """
    try:
        soil_factor, tb, tc = _SOIL_PARAMETERS[soiltype]
    except (KeyError, TypeError):
        raise ValueError("soiltype must be one of 'A', 'B', 'C', 'D', or 'E'") from None

    periods = (
        np.linspace(0.02, 4.0, 100)
        if T is None
        else np.asarray(T, dtype=float)
    )
    td = 2.0
    plateau = float(ag) * soil_factor * 2.5

    rsa = np.zeros_like(periods, dtype=float)
    short_period = periods <= tb
    plateau_period = (periods > tb) & (periods <= tc)
    descending_period = (periods > tc) & (periods <= td)
    long_period = (periods > td) & (periods <= 4.0)

    rsa[short_period] = float(ag) * soil_factor * (
        1.0 + periods[short_period] / tb * (2.5 - 1.0)
    )
    rsa[plateau_period] = plateau
    rsa[descending_period] = plateau * tc / periods[descending_period]
    rsa[long_period] = (
        plateau * tc * td / periods[long_period] ** 2
    )

    return rsa, periods
