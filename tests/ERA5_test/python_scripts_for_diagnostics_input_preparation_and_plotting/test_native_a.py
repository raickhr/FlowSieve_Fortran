"""Generate or verify a small ERA5-layout solve with a known Helmholtz split.

Use separate generation/verification invocations so Conda never launches MPI.
The manufactured potentials vanish near both polar boundaries.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common/python_scripts"))
from helmholtz_diagnostics import centered_derivatives


def fixture():
    """Apply symmetric centered differences to two smooth potentials."""
    nx, ny = 96, 49
    lon = np.arange(nx) * 360 / nx
    lat = np.linspace(-90, 90, ny)
    x, y = np.deg2rad(lon), np.deg2rad(lat[:, None])
    window = np.maximum(np.cos(2*y), 0)**5
    phi = 1.e6 * window * np.cos(3*x)
    psi = 1.e6 * window * np.sin(5*x)
    dx = 6370000 * np.cos(y) * (2*np.pi / nx)
    dy = 6370000 * np.pi / (ny-1)

    def derivative(a, axis):
        return (np.roll(a, -1, axis) - np.roll(a, 1, axis)) / 2

    return lon, lat, {
        "curlFree_u10": -derivative(phi, 1) / dx,
        "curlFree_v10": -derivative(phi, 0) / dy,
        "divFree_u10": derivative(psi, 0) / dy,
        "divFree_v10": -derivative(psi, 1) / dx,
    }


def generate(path):
    """Write one descending-latitude record without replacing existing data."""
    lon, lat, fields = fixture()
    path.parent.mkdir(parents=True, exist_ok=True)
    with Dataset(path, "w", clobber=False) as ds:
        for name, values, units in (("longitude", lon, "degrees_east"),
                                    ("latitude", lat[::-1], "degrees_north"),
                                    ("valid_time", [0], "seconds since 1970-01-01")):
            ds.createDimension(name, len(values))
            var = ds.createVariable(name, "f8", (name,))
            var[:] = values
            var.units = units
            var.long_name = name
        ds["valid_time"].calendar = "standard"
        for name in ("u10", "v10"):
            var = ds.createVariable(name, "f8", ("valid_time", "latitude", "longitude"))
            var[0] = (fields["curlFree_"+name] + fields["divFree_"+name])[::-1]
            var.units = "m s-1"
            var.long_name = name


def verify(path):
    """Check each recovered part independently, not just their sum."""
    lon, lat, expected = fixture()
    with Dataset(path) as ds:
        if ds.discretization != "centered_a":
            raise ValueError("Expected centered_a output")
        result = {k: ds[k][0, ::-1, :].filled(np.nan) for k in expected}
    for key, ref in expected.items():
        err = np.max(np.abs(result[key][1:-1] - ref[1:-1]))
        print(key, "max absolute error (m/s)", err)
        np.testing.assert_array_less(err, 1.e-6)
    grid = np.deg2rad(lat), 2*np.pi/len(lon), True
    div = centered_derivatives(result["divFree_u10"], result["divFree_v10"], *grid)[0]
    curl = centered_derivatives(result["curlFree_u10"], result["curlFree_v10"], *grid)[1]
    for a in (div, curl):
        np.testing.assert_array_less(np.nanmax(np.abs(a)), 1.e-15)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["generate", "verify"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    (generate if args.action == "generate" else verify)(args.path)
