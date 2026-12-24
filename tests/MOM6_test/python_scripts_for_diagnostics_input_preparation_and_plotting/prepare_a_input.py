"""Build a collocated A-grid MOM6 input by averaging native C-grid faces."""

import argparse
from pathlib import Path

import numpy as np
from netCDF4 import Dataset


def prepare(source: Path, target: Path) -> None:
    with Dataset(source) as src:
        u = np.ma.asarray(src["SSU"][0], dtype=float).filled(np.nan)
        v = np.ma.asarray(src["SSV"][0], dtype=float).filled(np.nan)
        u_valid = np.isfinite(u[:, :-1]) & np.isfinite(u[:, 1:])
        v_valid = np.isfinite(v[:-1, :]) & np.isfinite(v[1:, :])
        u_center = 0.5 * (u[:, :-1] + u[:, 1:])
        v_center = 0.5 * (v[:-1, :] + v[1:, :])
        wet = u_valid & v_valid
        fill = 1.0e20
        u_center = np.where(wet, u_center, fill)
        v_center = np.where(wet, v_center, fill)

        with Dataset(target, "w") as dst:
            for name in ("time", "yh", "xh"):
                src_dim = src.dimensions[name]
                dst.createDimension(name, len(src_dim))
            for name in ("time", "yh", "xh"):
                src_var = src[name]
                out = dst.createVariable(name, src_var.dtype, src_var.dimensions)
                out.setncatts({key: src_var.getncattr(key) for key in src_var.ncattrs()})
                out[:] = src_var[:]

            mask = dst.createVariable("wet_mask", "i4", ("yh", "xh"))
            mask[:] = wet.astype(np.int32)
            for name, values in (("SSU", u_center), ("SSV", v_center)):
                src_var = src[name]
                out = dst.createVariable(name, "f8", ("time", "yh", "xh"), fill_value=fill)
                out.setncatts({key: src_var.getncattr(key) for key in src_var.ncattrs()
                               if key != "_FillValue"})
                out[0] = values


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    prepare(args.source, args.target)
