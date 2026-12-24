"""Verify the native C-grid solve against the original MOM6 surface record."""

import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common/python_scripts"))
from diagnostic_plots import _maps, _percentile_limit, case_heading
from helmholtz_diagnostics import diagnose_velocity, face_axis, print_summary_table, solver_faces


def _read_a_output(ds, name, wet):
    field = np.ma.asarray(ds[name][0], dtype=float)
    if field.shape != wet.shape:
        raise ValueError(f"Unexpected dimensions for {name}: {field.shape}")
    valid = wet & ~np.ma.getmaskarray(field)
    values = field.filled(np.nan)
    if not np.isfinite(values[valid]).all():
        raise ValueError(f"Nonfinite wet values in {name}")
    return np.where(valid, values, np.nan)


def _c_to_a_target(src):
    u = np.ma.asarray(src["SSU"][0], dtype=float).filled(np.nan)
    v = np.ma.asarray(src["SSV"][0], dtype=float).filled(np.nan)
    u_valid = np.isfinite(u[:, :-1]) & np.isfinite(u[:, 1:])
    v_valid = np.isfinite(v[:-1, :]) & np.isfinite(v[1:, :])
    wet = u_valid & v_valid
    wet[[0, -1], :] = False
    wet[:, [0, -1]] = False
    return (np.where(wet, 0.5 * (u[:, :-1] + u[:, 1:]), np.nan),
            np.where(wet, 0.5 * (v[:-1, :] + v[1:, :]), np.nan), wet)


def check_c_record(src, dst, plot_dir):
    if (dst.input_grid, dst.output_grid, dst.discretization) != ("C", "C", "native_c"):
        raise ValueError("Expected a native C → C decomposition")
    x, y = src["xh"][:].data, src["yh"][:].data
    for name, axis in (("time", src["time"][:]), ("xh", x), ("yh", y),
                       ("lon_u", face_axis(x)), ("lat_v", face_axis(y))):
        np.testing.assert_allclose(dst[name][:], axis, rtol=0, atol=1e-10)

    for name, centers in (("xq", x), ("yq", y)):
        axis = src[name][:]
        expected = face_axis(centers) if len(axis) == len(centers) + 1 else face_axis(centers)[1:-1]
        np.testing.assert_allclose(axis, expected, rtol=0, atol=1e-10)

    def read(name, valid, layout):
        field = solver_faces(np.ma.asarray(dst[name][0]), wet.shape, layout, check_edges=True)
        np.testing.assert_array_equal(~np.ma.getmaskarray(field), valid, err_msg=name)
        if not np.isfinite(field.data[valid]).all():
            raise ValueError(f"Nonfinite wet values in {name}")
        return field.filled(np.nan)

    wet = dst["wet_mask"][:] == 1
    read("phi_SSU_SSV", wet, "phi")
    read("psi_SSU_SSV", wet[:-1, :-1] & wet[1:, :-1] & wet[:-1, 1:] & wet[1:, 1:], "psi")
    target, div_free, curl_free = [], [], []
    for name, layout in (("SSU", "u"), ("SSV", "v")):
        faces = solver_faces(src[name][0], wet.shape, layout)
        valid = ~np.ma.getmaskarray(np.ma.masked_invalid(faces))
        original = read("input_" + name, valid, layout)
        np.testing.assert_array_equal(original[valid], faces.data[valid])
        target.append(original)
        div_free.append(read("divFree_" + name, valid, layout))
        curl_free.append(read("curlFree_" + name, valid, layout))

    metrics = diagnose_velocity(x, y, target, div_free, curl_free, staggered=True,
                                periodic=False, heading=case_heading("MOM6 · surface currents", dst),
                                plot_dir=plot_dir, limits=None)
    if plot_dir:
        # Keep the two Helmholtz contributions visible at their own scale. The
        # reconstruction figure intentionally uses the common velocity limits;
        # this figure prevents the weaker potential flow from disappearing.
        xu, yv = x[:-1] + np.diff(x) / 2, (y[:-1] + y[1:]) / 2
        panels = []
        for i, (name, xx, yy) in enumerate((("u", xu, y), ("v", x, yv))):
            for label, fields, limit in (
                ("Divergence-free", div_free, _percentile_limit(div_free[i])),
                ("Curl-free", curl_free, _percentile_limit(curl_free[i])),
            ):
                field = fields[i]
                panels.append((f"{label} {name}", xx, yy, field, limit))
        _maps(plot_dir / "helmholtz_components.png",
              case_heading("MOM6 · Helmholtz components", dst), panels, 2, "m/s")
    if not metrics["reconstruction_relative_l2"] < 1e-8:
        raise ValueError("MOM6 velocity reconstruction failed")
    for component, derivative in (("divFree", "divergence"), ("curlFree", "curl")):
        if not metrics[f"{component}_{derivative}_rms"] < 1e-8 * metrics[f"input_{derivative}_rms"]:
            raise ValueError(f"Excess {derivative} in {component} velocity")
    return metrics


def check_a_record(src, dst, plot_dir):
    if (dst.output_grid, dst.discretization) != ("A", "c_to_a") and \
       (dst.input_grid, dst.output_grid, dst.discretization) != ("A", "A", "centered_a"):
        raise ValueError("Expected MOM6 C → A or A → A output")
    x, y = src["xh"][:].data, src["yh"][:].data
    if dst.input_grid == "C":
        target = _c_to_a_target(src)
        u, v, wet = target
    else:
        u = np.ma.asarray(src["SSU"][0], dtype=float).filled(np.nan)
        v = np.ma.asarray(src["SSV"][0], dtype=float).filled(np.nan)
        wet = np.isfinite(u) & np.isfinite(v)
    for name in ("SSU", "SSV"):
        _read_a_output(dst, "divFree_" + name, wet)
        _read_a_output(dst, "curlFree_" + name, wet)
    div_free = (_read_a_output(dst, "divFree_SSU", wet),
                _read_a_output(dst, "divFree_SSV", wet))
    curl_free = (_read_a_output(dst, "curlFree_SSU", wet),
                 _read_a_output(dst, "curlFree_SSV", wet))
    heading = case_heading("MOM6 · surface currents", dst)
    metrics = diagnose_velocity(x, y, (u, v), div_free, curl_free, staggered=False,
                                periodic=False, heading=heading, plot_dir=plot_dir, limits=None)
    if not metrics["reconstruction_relative_l2"] < 1e-8:
        raise ValueError("MOM6 A-grid velocity reconstruction failed")
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Original MOM6 file")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot-dir", type=Path)
    args = parser.parse_args()
    with Dataset(args.input) as source, Dataset(args.output) as output:
        if output.output_grid == "C":
            metrics = check_c_record(source, output, args.plot_dir)
            mode = "C → C"
        else:
            metrics = check_a_record(source, output, args.plot_dir)
            mode = f"{output.input_grid} → A"
    print_summary_table("MOM6 · surface currents", [(mode, metrics)])
