"""Interpolate equivalent modulus ratio and damping from cyclic curves."""

import numpy as np
from scipy.interpolate import interp1d


def equivalent(NLcurve, gammaeff, mat):
    """Return interpolated modulus ratio and damping for a material curve.

    ``mat`` retains MATLAB's one-based material numbering. A collection of
    curve mappings or objects can be passed for ``NLcurve``.
    """
    curve = NLcurve if isinstance(NLcurve, dict) and mat == 1 else NLcurve[mat - 1]

    def curve_values(name):
        if isinstance(curve, dict):
            return np.asarray(curve[name]).ravel(order="F")
        return np.asarray(getattr(curve, name)).ravel(order="F")

    Xg = curve_values("Xg")
    Yg = curve_values("Yg")
    Xcsi = curve_values("Xcsi")
    Ycsi = curve_values("Ycsi")

    if gammaeff == 0:
        rappGi = 1
        csii = Ycsi[0]
    else:
        rappGi = interp1d(
            np.log10(Xg),
            Yg,
            kind="linear",
            bounds_error=False,
            fill_value="extrapolate",
        )(np.log10(gammaeff))
        csii = interp1d(
            np.log10(Xcsi),
            Ycsi,
            kind="linear",
            bounds_error=False,
            fill_value="extrapolate",
        )(np.log10(gammaeff))
    return rappGi, csii
