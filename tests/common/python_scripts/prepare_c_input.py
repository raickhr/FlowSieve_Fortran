"""Extract the saved A → C targets, not the reconstructed velocity, for C → C."""

import argparse
from pathlib import Path

from netCDF4 import Dataset


def extract_faces(source, target):
    with Dataset(source) as src:
        if src.discretization != "a_to_c":
            raise ValueError(f"Expected A → C output: {source}")
        with Dataset(target, "w") as dst:
            for name, dim in src.dimensions.items():
                dst.createDimension(name, len(dim))
            for name, field in src.variables.items():
                if name not in src.dimensions and name != "wet_mask" and not name.startswith("input_"):
                    continue
                # Retain coordinate names, precision, time metadata and ROMS land fill.
                key = name.removeprefix("input_")
                out = dst.createVariable(key, field.dtype, field.dimensions,
                                         fill_value=getattr(field, "_FillValue", None))
                out.setncatts({k: field.getncattr(k) for k in field.ncattrs() if k != "_FillValue"})
                out[:] = field[:]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    extract_faces(args.source, args.target)
