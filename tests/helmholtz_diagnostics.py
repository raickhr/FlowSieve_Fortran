"""Conservative spherical operators for (latitude, longitude) velocity arrays.

Coordinate axes are in radians. Use NaN for land. Global grids include both
poles; regional grids don't wrap. Return div, curl and their area weights.
"""
import numpy as np

RADIUS = 6_370_000.0


def centered_derivatives(u, v, lat, dlon, periodic=False):
    """Collocated D0 with the spherical metric inside the latitude difference."""
    lat = np.asarray(lat).reshape(-1, 1)
    if u.shape != v.shape or len(lat) != len(u):
        raise ValueError("A-grid components must share the center grid")
    # Do not differentiate through a pole or a copied polar wind.
    band = 2 if periodic else 1
    rows = slice(band, -band)
    cols = slice(None) if periodic else slice(1, -1)
    c = np.cos(lat)
    dlat = (lat[-1] - lat[0]) / (len(lat) - 1)

    def zonal(a):
        a = a[rows]
        if periodic:
            return (np.roll(a, -1, 1) - np.roll(a, 1, 1)) / (2 * dlon)
        return (a[:, 2:] - a[:, :-2]) / (2 * dlon)

    def meridional(a):
        flux = a[:, cols] * c
        return (flux[band+1:len(a)-band+1] - flux[band-1:-band-1]) / (2 * dlat)

    div = (zonal(u) + meridional(v)) / (RADIUS * c[rows])
    curl = (zonal(v) - meridional(u)) / (RADIUS * c[rows])
    wet = np.isfinite(u[rows, cols]) & np.isfinite(v[rows, cols])
    area = RADIUS**2 * abs(dlon * dlat) * c[rows]
    return np.where(wet, div, np.nan), np.where(wet, curl, np.nan), area, area


def face_derivatives(u, v, lat, dlon, periodic=False):
    """Sum outward fluxes at centers and counterclockwise circulation at corners."""
    y = np.asarray(lat).reshape(-1, 1)
    ny, nx = len(y), v.shape[1]
    if u.shape != (ny, nx if periodic else nx-1) or v.shape != (ny-1, nx):
        raise ValueError("Expected staggered U and V faces")
    mid = (y[1:] + y[:-1]) / 2
    area = RADIUS**2 * dlon * np.diff(np.sin(mid), axis=0)
    dual = RADIUS**2 * dlon * np.diff(np.sin(y), axis=0)
    if periodic:
        du = (u - np.roll(u, 1, 1))[1:-1]
        dv = np.roll(v, -1, 1) - v
        normal = v
    else:
        du = np.diff(u[1:-1], axis=1)
        dv = np.diff(v, axis=1)
        normal = v[:, 1:-1]
    div = RADIUS * (du * np.diff(mid, axis=0)
                    + dlon * np.diff(normal * np.cos(mid), axis=0)) / area
    curl = RADIUS * (dv * np.diff(y, axis=0)
                     - dlon * np.diff(u * np.cos(y), axis=0)) / dual
    return div, curl, abs(area), abs(dual)


def weighted_stats(field, weights):
    """Area RMS and absolute maximum, excluding land and zero-weight poles."""
    w = np.broadcast_to(weights, field.shape)
    valid = np.isfinite(field) & (w > 0)
    if not valid.any():
        raise ValueError("No finite samples with positive area")
    a = field[valid]
    return np.sqrt(np.average(a**2, weights=w[valid])), np.max(np.abs(a))


def diagnose_velocity(x, y, target, div_free, curl_free, *, staggered, periodic,
                      heading, plot_dir=None, tag="", limits=None):
    """Report one velocity pair on its solve grid. Coordinates in degrees, fields in (y, x)."""
    lat = np.deg2rad(y[:, None])
    dlon = np.deg2rad((x[-1] - x[0]) / (len(x) - 1))
    operator = face_derivatives if staggered else centered_derivatives
    div, curl, area, dual = operator(*target, lat, dlon, periodic)
    div_err, curl_rot, _, _ = operator(*div_free, lat, dlon, periodic)
    div_pot, curl_err, _, _ = operator(*curl_free, lat, dlon, periodic)

    xu, yv = x, y
    wu = np.cos(lat)
    if periodic:
        wu[[0, -1]] = 0
    wv = wu
    if staggered:
        xu = x + (x[1]-x[0])/2 if periodic else (x[:-1]+x[1:])/2
        yv = (y[:-1]+y[1:])/2
        wv = np.cos((lat[:-1]+lat[1:])/2)
        if not periodic:
            wu *= np.abs(np.gradient(lat, axis=0))
            wv *= np.abs(np.diff(lat, axis=0))

    metrics = {}
    velocity_panels = []
    for i, (name, xx, yy, weights) in enumerate((("u", xu, y, wu), ("v", x, yv, wv))):
        original = target[i]
        reconstructed = div_free[i] + curl_free[i]
        rms, peak = weighted_stats(reconstructed - original, weights)
        reference = weighted_stats(original, weights)[0]
        metrics[name + "_difference_rms_m_s"] = rms
        metrics[name + "_difference_max_m_s"] = peak
        metrics[name + "_reconstruction_relative_l2"] = rms / max(reference, 1e-30)
        rows = slice(1, -1) if periodic and (not staggered or i == 0) else slice(None)
        velocity_panels.append((xx, yy[rows], original[rows], reconstructed[rows], rms))

    metrics["peak_velocity_component_m_s"] = max(np.nanmax(np.abs(a)) for a in target)
    for key, suffix in (("velocity_difference_rms_m_s", "difference_rms_m_s"),
                        ("reconstruction_relative_l2", "reconstruction_relative_l2")):
        metrics[key] = np.hypot(metrics["u_" + suffix], metrics["v_" + suffix]) / np.sqrt(2)
    metrics["velocity_difference_max_m_s"] = max(metrics["u_difference_max_m_s"],
                                                 metrics["v_difference_max_m_s"])
    for key, field, weights in (
        ("input_divergence", div, area), ("input_curl", curl, dual),
        ("divFree_divergence", div_err, area), ("curlFree_curl", curl_err, dual),
        ("curlFree_divergence", div_pot, area), ("divFree_curl", curl_rot, dual),
    ):
        rms, peak = weighted_stats(field, weights)
        metrics[key + "_rms"] = rms
        metrics[key + "_max"] = peak
        metrics[key + "_l2"] = rms  # Historical ERA5 keys denote area RMS.
    prefix = tag + "." if tag else ""
    for name, value in metrics.items():
        print(f"{prefix}{name}={value:.8e}")

    if plot_dir:
        from diagnostic_plots import derivative_maps, velocity_maps

        stem = tag + "_" if tag else ""
        velocity_maps(plot_dir / f"{stem}velocity_reconstruction.png", heading, velocity_panels,
                      limits=limits)
        xc = x if periodic else x[1:-1]
        yc = y[2:-2] if periodic and not staggered else y[1:-1]
        xq, yq = (xu, yv) if staggered else (xc, yc)
        derivative_maps(plot_dir / f"{stem}decomposed_field_diagnostics.png", heading, [
            (xc, yc, div, div_err, metrics["divFree_divergence_rms"]),
            (xq, yq, curl, curl_err, metrics["curlFree_curl_rms"]),
        ], limits=limits)
    return metrics
