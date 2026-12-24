"""Unpack GLORYS surface currents and zero-extend to a pole-inclusive sphere."""
import argparse
from pathlib import Path

import numpy as np
from netCDF4 import Dataset


def prepare(source, target):
    with Dataset(source) as src:
        # The fixture has 1/12-degree float32 axes and starts at 80 S.
        lon = np.arange(4320) / 12 - 180
        lat = np.arange(2161) / 12 - 90
        np.testing.assert_allclose(src["longitude"][:], lon, atol=1e-5, rtol=0)
        np.testing.assert_allclose(src["latitude"][:], lat[120:], atol=1e-5, rtol=0)
        if len(src.dimensions["time"]) != 1:
            raise ValueError("Expected one GLORYS time record")
        u, v = (np.ma.masked_invalid(src[k][0]) for k in ("uo", "vo"))
        wet = ~(np.ma.getmaskarray(u) | np.ma.getmaskarray(v))
        if not wet.any():
            raise ValueError("No valid GLORYS currents")
        with Dataset(target, "w") as dst:
            for name, axis in (("longitude", lon), ("latitude", lat), ("time", src["time"][:])):
                dst.createDimension(name, len(axis))
                coord = dst.createVariable(name, "f8", (name,))
                coord.units = src[name].units
                coord[:] = axis
            dst["time"].calendar = src["time"].calendar
            dst.depth_m = float(src["depth"][...])
            mask = dst.createVariable("ocean_mask", "i1", ("latitude", "longitude"))
            mask[:120] = 0
            mask[120:] = wet
            for name, values in (("uo", u), ("vo", v)):
                out = dst.createVariable(name, "f8", ("time", "latitude", "longitude"))
                out.units = src[name].units
                out.long_name = src[name].long_name
                out[0, :120] = 0
                out[0, 120:] = np.where(wet, values, 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    prepare(args.source, args.target)
