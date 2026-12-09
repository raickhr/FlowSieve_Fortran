# FlowSieve Fortran

This repository contains Fortran code for performing coarse-graining operations on a spherical surface. The approach is based on the methodology presented in the following paper:

- Aluie, Hussein. _["Convolutions on the Sphere: Commutation with Differential Operators"](https://doi.org/10.1007/s13137-019-0133-6)_, GEM - International Journal on Geomathematics, **10**(1), 2019.

Related software and implementation details can also be found in:

- Storer, Benjamin A., and Hussein Aluie. _["FlowSieve: A coarse-graining utility for geophysical flows on the sphere"](https://doi.org/10.21105/joss.04277)_, Journal of Open Source Software, **8**(84), 2023.

## Documentation

For instructions on how to install, configure, build, and run the code, please refer to the full documentation:

📘 [https://newcoarsegraining.readthedocs.io/en/latest](https://newcoarsegraining.readthedocs.io/en/latest)

The build instructions are also available directly at:

📘 [Build instructions](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html)

## Building locally

This project follows the MOM6 build pattern and includes GFDL `mkmf` as a
pinned Git submodule. The submodule generates the dependency-aware Makefile
from `src/`.

```bash
git clone --recurse-submodules https://github.com/raickhr/FlowSieve_Fortran.git
cd FlowSieve_Fortran
make
```

The command creates `build/FlowSieve_Fortran/path_names` and
`build/FlowSieve_Fortran/Makefile`, then builds `build/FlowSieve_Fortran/FlowSieve_Fortran`. Set `PETSC_DIR`
and `NF_CONFIG` when they differ from the defaults in
`config/mkmf/flowsieve-intel.mk`.

## Repository layout

- `src/` — Fortran sources and preprocessor configuration.
- `tests/` — Runtime input files and test fixtures.
- `scripts/` — Auxiliary build scripts.
- `source/` — Sphinx documentation sources.
- `build/` — Generated object files, modules, executable, and documentation output.
- `logs/` — Existing build and runtime logs.
