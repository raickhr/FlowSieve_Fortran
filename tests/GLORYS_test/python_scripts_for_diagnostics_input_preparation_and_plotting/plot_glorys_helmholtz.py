"""Check GLORYS surface currents on wet centers or wet periodic faces."""
import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common/python_scripts"))
from diagnostic_plots import case_heading
from helmholtz_diagnostics import diagnose_velocity, face_axis, print_summary_table, solver_faces


def diagnose(source, output, plot_dir=None):
    with Dataset(source) as src, Dataset(output) as dst:
        # The global solve uses a zero extension. Its computational mask is
        # not the observational mask, including when reading back C faces.
        with Dataset(source.parent.parent / "AtoA" / source.name) as centers:
            wet = centers["ocean_mask"][:].astype(bool)
            title = f"GLORYS · currents at {centers.depth_m:.3f} m"
        lon, lat = (src[k][:].data for k in ("longitude", "latitude"))
        for key in ("time", "longitude", "latitude"):
            np.testing.assert_allclose(dst[key][:], src[key][:], atol=1e-10, rtol=0)
        staggered = dst.output_grid == "C"
        if staggered:
            np.testing.assert_allclose(dst["lon_u"][:], face_axis(lon), atol=1e-10, rtol=0)
            np.testing.assert_allclose(dst["lat_v"][:], face_axis(lat, polar=True), atol=1e-10, rtol=0)
            masks = (wet & np.roll(wet, -1, axis=1), wet[:-1] & wet[1:])
        else:
            masks = (wet, wet)

        def pair(ds, prefix, faces):
            result = []
            for name, layout in (("uo", "u"), ("vo", "v")):
                field = ds[prefix + name][0]
                if faces:
                    field = solver_faces(field, wet.shape, layout, periodic=True, check_edges=True)
                values = field.filled(np.nan)
                if not np.isfinite(values).all():
                    raise ValueError(f"Nonfinite values in {prefix}{name}")
                result.append(values)
            return result

        target = pair(src, "", dst.input_grid == "C")
        if staggered:
            saved = pair(dst, "input_", True)
            if dst.input_grid == "C":
                for a, b in zip(saved, target):
                    np.testing.assert_array_equal(a, b)
            elif dst.velocity_interpolation_order == 2:
                u, v = target
                np.testing.assert_allclose(saved[0], (u + np.roll(u, -1, axis=1)) / 2)
                np.testing.assert_allclose(saved[1], (v[:-1] + v[1:]) / 2)
            target = saved
        fields = (target, pair(dst, "divFree_", staggered), pair(dst, "curlFree_", staggered))
        for components in fields:
            for values, mask in zip(components, masks):
                values[~mask] = np.nan
        heading = case_heading(title, dst)
        mode = f"{dst.input_grid} → {dst.output_grid}"

    metrics = diagnose_velocity(lon, lat, *fields, staggered=staggered, periodic=True,
                                heading=heading, plot_dir=plot_dir)
    if not metrics["reconstruction_relative_l2"] < 1:
        raise ValueError("Reconstruction no better than zero velocity")
    return mode, metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot-dir", type=Path)
    args = parser.parse_args()
    print_summary_table("GLORYS surface currents", [diagnose(args.input, args.output, args.plot_dir)])
