"""Conservative spherical operators for (latitude, longitude) velocity arrays.

Coordinate axes are in radians. Use NaN for land. Global grids include both
poles; regional grids don't wrap. Return div, curl and their area weights.
"""
import numpy as np

RADIUS = 6_370_000.0


def face_axis(centers, *, polar=False):
    """Full q axis in file order. Pole-inclusive centers bound the globe."""
    x = np.asarray(centers, dtype=float)
    first = x[0] if polar else x[0] - (x[1] - x[0]) / 2
    last = x[-1] if polar else x[-1] + (x[-1] - x[-2]) / 2
    return np.r_[first, (x[:-1] + x[1:]) / 2, last]


def solver_faces(field, center_shape, layout, *, periodic=False, check_edges=False):
    """Return unique computational faces from full or legacy compact (y, x) arrays."""
    field = np.ma.asarray(field)
    ny, nx = center_shape
    xq, yq = layout in ("u", "psi"), layout in ("v", "psi")
    compact = (ny - yq, nx - (xq and not periodic))
    if field.shape == compact:
        return field
    if field.shape != (ny + yq, nx + xq):
        raise ValueError(f"Unexpected {layout} shape {field.shape} for centers {center_shape}")
    if check_edges:
        if yq and not np.ma.getmaskarray(np.ma.masked_invalid(field[[0, -1], :])).all():
            raise ValueError(f"Unmasked exterior {layout} latitude faces")
        if xq:
            if periodic:
                np.testing.assert_array_equal(field[:, 0].filled(np.nan), field[:, -1].filled(np.nan))
            elif not np.ma.getmaskarray(np.ma.masked_invalid(field[:, [0, -1]])).all():
                raise ValueError(f"Unmasked exterior {layout} longitude faces")
    if xq:
        field = field[:, 1:] if periodic else field[:, 1:-1]
    return field[1:-1, :] if yq else field


def print_summary_table(title, rows):
    """Write fixed-width RMS/max/min diagnostics for one or more solve modes."""
    name_width = 35
    header = (f"{'':<{name_width}} | {'RMS':>10} | {'Max':>10} | {'Min':>10} | "
              f"{'Max(Abs)':>13} |")
    rule = "=" * len(header)

    for label, metrics in rows:
        print(f"{title} · {label}")
        print(rule)
        print(header)
        print(rule)
        groups = metrics.get("_table_groups")
        if groups is None:
            # Keep a useful fallback for old callers that only provide scalar
            # reconstruction metrics.
            groups = [[
                ("velocity reconstruction", (
                    metrics["velocity_difference_rms_m_s"],
                    metrics["velocity_difference_max_m_s"],
                    np.nan,
                    metrics["velocity_difference_max_m_s"],
                )),
            ]]
        for group in groups:
            for name, values in group:
                if values is None:
                    rendered = ("n/a",) * 4
                else:
                    rendered = tuple(f"{value:.4e}" for value in values)
                print(f"{name:<{name_width}} | {rendered[0]:>10} | {rendered[1]:>10} | "
                      f"{rendered[2]:>10} | {rendered[3]:>13} |")
            print(rule)


def _table_stats(field, weights=None):
    """Return (RMS, max, min, max(abs)) for a finite diagnostic field."""
    array = np.asarray(field, dtype=float)
    valid = np.isfinite(array)
    if weights is not None:
        weight = np.broadcast_to(weights, array.shape)
        valid &= weight > 0
    if not valid.any():
        return None
    values = array[valid]
    if weights is None:
        rms = np.sqrt(np.mean(values * values))
    else:
        rms = np.sqrt(np.average(values * values, weights=weight[valid]))
    return float(rms), float(np.max(values)), float(np.min(values)), float(np.max(np.abs(values)))


def _table_groups(target, div_free, curl_free, derivative_sets, velocity_weights=None):
    """Build the grouped rows used by the fixed-width diagnostic report."""
    reconstructed = tuple(div_free[i] + curl_free[i] for i in range(2))
    groups = [[
        ("u", _table_stats(target[0], None if velocity_weights is None else velocity_weights[0])),
        ("reconstructed u", _table_stats(reconstructed[0], None if velocity_weights is None else velocity_weights[0])),
        ("u - reconstructed u", _table_stats(target[0] - reconstructed[0], None if velocity_weights is None else velocity_weights[0])),
    ], [
        ("v", _table_stats(target[1], None if velocity_weights is None else velocity_weights[1])),
        ("reconstructed v", _table_stats(reconstructed[1], None if velocity_weights is None else velocity_weights[1])),
        ("v - reconstructed v", _table_stats(target[1] - reconstructed[1], None if velocity_weights is None else velocity_weights[1])),
    ]]
    for scheme, values in derivative_sets.items():
        if values is None:
            groups.extend([
                [(f"orig_div ({scheme})", None), (f"divFree_div ({scheme})", None),
                 (f"curlFree_div ({scheme})", None)],
                [(f"orig_curl ({scheme})", None), (f"divFree_curl ({scheme})", None),
                 (f"curlFree_curl ({scheme})", None)],
            ])
            continue
        div, curl, div_free_div, div_free_curl, curl_free_div, curl_free_curl, area, dual = values
        groups.extend([
            [(f"orig_div ({scheme})", _table_stats(div, area)),
             (f"divFree_div ({scheme})", _table_stats(div_free_div, area))],
            [(f"orig_curl ({scheme})", _table_stats(curl, dual)),
             (f"curlFree_curl ({scheme})", _table_stats(curl_free_curl, dual))],
        ])
    return groups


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


def explicit_curvature_derivatives(u, v, lat, dlon, periodic=False):
    """Centered derivatives with the spherical curvature term evaluated explicitly."""
    lat = np.asarray(lat).reshape(-1)
    dlat = (lat[-1] - lat[0]) / (len(lat) - 1)
    if periodic:
        rows = slice(2, -2)
        center_lat = lat[2:-2, None]
        dlon_u = (np.roll(u, -1, axis=1) - np.roll(u, 1, axis=1))[rows] / (2 * dlon)
        dlon_v = (np.roll(v, -1, axis=1) - np.roll(v, 1, axis=1))[rows] / (2 * dlon)
        dlat_u = (u[3:-1] - u[1:-3]) / (2 * dlat)
        dlat_v = (v[3:-1] - v[1:-3]) / (2 * dlat)
        center_u, center_v = u[rows], v[rows]
    else:
        rows = slice(1, -1)
        center_lat = lat[1:-1, None]
        dlon_u = (u[1:-1, 2:] - u[1:-1, :-2]) / (2 * dlon)
        dlon_v = (v[1:-1, 2:] - v[1:-1, :-2]) / (2 * dlon)
        dlat_u = (u[2:, 1:-1] - u[:-2, 1:-1]) / (2 * dlat)
        dlat_v = (v[2:, 1:-1] - v[:-2, 1:-1]) / (2 * dlat)
        center_u, center_v = u[rows, 1:-1], v[rows, 1:-1]
    cosine = np.cos(center_lat)
    tangent = np.tan(center_lat)
    div = dlon_u / (RADIUS * cosine) + dlat_v / RADIUS - center_v * tangent / RADIUS
    curl = dlon_v / (RADIUS * cosine) - dlat_u / RADIUS + center_u * tangent / RADIUS
    wet = np.isfinite(center_u) & np.isfinite(center_v)
    area = RADIUS**2 * abs(dlon * dlat) * cosine
    return np.where(wet, div, np.nan), np.where(wet, curl, np.nan), area, area


def _interpolate_to_faces(u, v, periodic=False):
    """Interpolate collocated A-grid components to the C-grid faces."""
    if periodic:
        u_face = 0.5 * (u + np.roll(u, -1, axis=1))
    else:
        u_face = 0.5 * (u[:, :-1] + u[:, 1:])
    v_face = 0.5 * (v[:-1, :] + v[1:, :])
    return u_face, v_face


def _interpolate_faces_to_centers(u, v, periodic=False):
    """Interpolate staggered C-grid components to a collocated A grid."""
    if periodic:
        u_center = 0.5 * (u + np.roll(u, 1, axis=1))
        v_center = np.full_like(u_center, np.nan, dtype=float)
        v_center[1:-1, :] = 0.5 * (v[:-1, :] + v[1:, :])
        return u_center, v_center
    ny, nx = v.shape[0] + 1, u.shape[1] + 1
    u_center = np.full((ny, nx), np.nan, dtype=float)
    v_center = np.full((ny, nx), np.nan, dtype=float)
    u_center[:, 1:-1] = 0.5 * (u[:, :-1] + u[:, 1:])
    v_center[1:-1, :] = 0.5 * (v[:-1, :] + v[1:, :])
    return u_center, v_center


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
                      heading, plot_dir=None, tag="", limits=None, print_metrics=False):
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
    component_panels = []
    for i, (name, xx, yy, weights) in enumerate((("u", xu, y, wu), ("v", x, yv, wv))):
        original = target[i]
        reconstructed = div_free[i] + curl_free[i]
        rms, peak = weighted_stats(reconstructed - original, weights)
        reference = weighted_stats(original, weights)[0]
        metrics[name + "_difference_rms_m_s"] = rms
        metrics[name + "_difference_max_m_s"] = peak
        metrics[name + "_reconstruction_relative_l2"] = rms / max(reference, 1e-30)
        rows = slice(1, -1) if periodic and (not staggered or i == 0) else slice(None)
        component_panels.append((xx, yy[rows], div_free[i][rows], curl_free[i][rows]))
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
    conservative = (div, curl, div_err, curl_rot, div_pot, curl_err, area, dual)
    if staggered:
        center_target = _interpolate_faces_to_centers(*target, periodic)
        center_free = _interpolate_faces_to_centers(*div_free, periodic)
        center_pot = _interpolate_faces_to_centers(*curl_free, periodic)
        cdiv, ccurl, carea, cdual = centered_derivatives(*center_target, lat, dlon, periodic)
        cdf_div, cdf_curl, _, _ = centered_derivatives(*center_free, lat, dlon, periodic)
        ccf_div, ccf_curl, _, _ = centered_derivatives(*center_pot, lat, dlon, periodic)
        ediv, ecurl, earea, edual = explicit_curvature_derivatives(
            *center_target, lat, dlon, periodic)
        edf_div, edf_curl, _, _ = explicit_curvature_derivatives(
            *center_free, lat, dlon, periodic)
        ecf_div, ecf_curl, _, _ = explicit_curvature_derivatives(
            *center_pot, lat, dlon, periodic)
        derivative_sets = {
            "conservative FD": (cdiv, ccurl, cdf_div, cdf_curl, ccf_div, ccf_curl,
                                carea, cdual),
            "explicit curvature": (ediv, ecurl, edf_div, edf_curl, ecf_div, ecf_curl,
                                   earea, edual),
            "finite volume": conservative,
        }
    else:
        explicit = explicit_curvature_derivatives(*target, lat, dlon, periodic)
        explicit_free = explicit_curvature_derivatives(*div_free, lat, dlon, periodic)
        explicit_pot = explicit_curvature_derivatives(*curl_free, lat, dlon, periodic)
        eu, ev, earea, edual = explicit
        efd, efc, _, _ = explicit_free
        epd, epc, _, _ = explicit_pot
        face_target = _interpolate_to_faces(*target, periodic)
        face_free = _interpolate_to_faces(*div_free, periodic)
        face_pot = _interpolate_to_faces(*curl_free, periodic)
        fv_div, fv_curl, farea, fdual = face_derivatives(*face_target, lat, dlon, periodic)
        fv_df_div, fv_df_curl, _, _ = face_derivatives(*face_free, lat, dlon, periodic)
        fv_cf_div, fv_cf_curl, _, _ = face_derivatives(*face_pot, lat, dlon, periodic)
        derivative_sets = {
            "conservative FD": conservative,
            "explicit curvature": (eu, ev, efd, efc, epd, epc, earea, edual),
            "finite volume": (fv_div, fv_curl, fv_df_div, fv_df_curl,
                              fv_cf_div, fv_cf_curl, farea, fdual),
        }
    metrics["_table_groups"] = _table_groups(
        target, div_free, curl_free, derivative_sets, velocity_weights=(wu, wv))
    prefix = tag + "." if tag else ""
    if print_metrics:
        print_summary_table(heading, [(prefix.rstrip("."), metrics)])

    if plot_dir:
        from diagnostic_plots import component_maps, derivative_maps, velocity_maps

        stem = tag + "_" if tag else ""
        velocity_maps(plot_dir / f"{stem}velocity_reconstruction.png", heading, velocity_panels,
                      limits=limits)
        component_maps(plot_dir / f"{stem}helmholtz_components.png", heading, component_panels)
        xc = x if periodic else x[1:-1]
        yc = y[2:-2] if periodic and not staggered else y[1:-1]
        xq, yq = (xu, yv) if staggered else (xc, yc)
        derivative_maps(plot_dir / f"{stem}decomposed_field_diagnostics.png", heading, [
            (xc, yc, div, div_err, metrics["divFree_divergence_rms"]),
            (xq, yq, curl, curl_err, metrics["curlFree_curl_rms"]),
        ], limits=limits)
    return metrics
