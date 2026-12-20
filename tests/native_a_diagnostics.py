"""Independent check of the native A-grid differential identities (eta, xi order)."""

import numpy as np


def _difference(a, axis, sign):
    """Third-order biased difference without 1/h; boundary bands are dropped below."""
    return sign * (-2 * np.roll(a, sign, axis) - 3 * a
                   + 6 * np.roll(a, -sign, axis) - np.roll(a, -2 * sign, axis)) / 6


def compatible_errors(du, dv, cu, cv, lat, dlon, radius, periodic):
    """Check D- divergence and D+ circulation with spherical metric factors.

    Use only full interior stencils: no ghost points, polar closures or land.
    Input coordinates are radians; velocities are in m/s. Reverse descending
    latitude just as the Fortran reader does.
    """
    flip = slice(None, None, -1 if lat[0] > lat[-1] else 1)
    y = lat[flip]
    dx = radius * dlon * np.cos(y[:, None])
    dy = radius * (y[-1] - y[0]) / (len(y) - 1)
    div = (_difference(du[flip], 1, -1) * dy
           + _difference(dv[flip] * dx, 0, -1)) / (dx * dy)
    curl = (_difference(cv[flip], 1, 1) * dy
            - _difference(cu[flip] * dx, 0, 1)) / (dx * dy)
    band = 3 if periodic else 2
    for field in (div, curl):
        field[:band] = field[-band:] = np.nan
        if not periodic:
            field[:, :band] = field[:, -band:] = np.nan
    return div[flip], curl[flip]


def report_native(du, dv, cu, cv, lat, dlon, radius, periodic, tag=""):
    """Report matched errors separately from the unchanged finite-volume checks."""
    fields = compatible_errors(du, dv, cu, cv, lat, dlon, radius, periodic)
    results = []
    for label, a in zip(("divFree_divergence", "curlFree_curl"), fields):
        valid = np.isfinite(a)
        if not valid.any():
            raise ValueError("No valid native A-grid diagnostic stencil")
        weights = np.broadcast_to(np.cos(lat[:, None]), a.shape)[valid]
        rms = np.sqrt(np.average(a[valid]**2, weights=weights))
        print(f"{tag}native_{label}_rms={rms:.8e}")
        print(f"{tag}native_{label}_max={np.max(np.abs(a[valid])):.8e}")
        print(f"{tag}native_{label}_count={valid.sum()}")
        results.append((a, rms))
    return results
