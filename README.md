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

### Princeton Stellar HPC

Load the Intel/MPI and scientific-library modules before building:

```bash
module load intel-oneapi/2024.2
module load intel-mkl/2024.2
module load intel-mpi/oneapi/2021.13
module load fftw/oneapi-2024.2/intel-mpi/3.3.10
module load hdf5/oneapi-2024.2/intel-mpi/1.14.4
module load netcdf/oneapi-2024.2/hdf5-1.14.4/intel-mpi/4.9.2

which ifx
which mpiifx || which mpiifort
```

Activate the Python environment separately for the test dependencies. Set
`NF_CONFIG` to the `nf-config` supplied by that environment or by Stellar:

```bash
conda activate mpiNetCDF
python -m pip install -r tests/requirements.txt
export PETSC_DIR=/home/$USER/software/petsc_intel_oneapi
export NF_CONFIG="$CONDA_PREFIX/bin/nf-config"

make MKMF_TEMPLATE=config/mkmf/flowsieve-intel.mk \
     FC=mpiifx LD=mpiifx PETSC_DIR="$PETSC_DIR" NF_CONFIG="$NF_CONFIG"
```

If Stellar provides `mpiifort` rather than `mpiifx`, use `FC=mpiifort LD=mpiifort`.
If `which ifx` or the MPI wrapper returns nothing, use `module spider` to find
the Intel Fortran compiler module; the MPI module alone may not provide the
Fortran compiler wrapper.

Run the tests on Stellar with the same dependency overrides:

```bash
FC=mpiifx PETSC_PREFIX="$PETSC_DIR" \
  NETCDF_PREFIX="$(dirname "$(dirname "$(command -v nf-config)")")" \
  NF_CONFIG="$NF_CONFIG" make cgrid-test

MPI_NPROCS=8 NX=1024 NY=512 make analytical-full-sphere-test \
  MKMF_TEMPLATE=config/mkmf/flowsieve-intel.mk \
  FC=mpiifx LD=mpiifx PETSC_DIR="$PETSC_DIR" NF_CONFIG="$NF_CONFIG"
```

## Running tests after cloning

The repository contains the mkmf submodule and test launchers. After installing
the compiler, MPI, NetCDF-Fortran, PETSc, and Python dependencies, run:

```bash
git clone --recurse-submodules https://github.com/raickhr/FlowSieve_Fortran.git
cd FlowSieve_Fortran
conda activate mpiNetCDF                 # or another environment with tests/requirements.txt
make MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
```

The build command above is a one-time build. The production test does not invoke
`make` and therefore does not rebuild the Fortran executable. To run it after
building:

```bash
make analytical-full-sphere-test
```

The production namelist enables runtime verbose reporting, so the executable
prints major steps and timings while it runs. The test defaults to one MPI rank
so a fresh clone has a predictable runtime. To use eight MPI processes and a
larger 1024×512 fixture:

```bash
MPI_NPROCS=8 NX=1024 NY=512 make analytical-full-sphere-test
```

To use another already-built executable, set `FLOWSEIVE_EXE`:

```bash
FLOWSEIVE_EXE=/path/to/FlowSieve_Fortran MPI_NPROCS=8 \
  make analytical-full-sphere-test
```

The production launcher automatically activates the `mpiNetCDF` environment
for Python input generation, deactivates it while running the Fortran/MPI
executable, and reactivates it for Python verification and plotting. Override
the environment name with `CONDA_ENV` if needed. It deactivates the Conda
layers before resolving `mpirun`; set `CONDA_DEACTIVATE_COUNT` if your site
requires a different number of deactivations. Set `MPIEXEC_PATH` explicitly if
the executable must use a specific MPI installation. If Conda initialization is
stored in a custom script such as `~/runConda.sh`, the launcher sources it
automatically; override the path with `CONDA_INIT_SCRIPT`. The standalone test compiles
its small test program when invoked; the production test only runs the existing
production executable.

Test source and generated test data remain under `tests/`. Compiled test
executables are isolated under `build/tests/`, while the production executable
is kept under `build/FlowSieve_Fortran/`.

### Standalone versus production performance

The standalone and production tests are not equivalent performance workloads.
The standalone program assembles one local matrix and performs one solve. It
does not distribute work across MPI ranks. The production program builds the
configured multigrid hierarchy, assembles matrices at each coarse level,
performs residual-correction solves, and synchronizes distributed PETSc data
between MPI ranks. Consequently, production can be slower on a single node or
on moderate grids even with eight MPI processes; communication and hierarchy
setup can exceed the available parallel speedup.

For a fair solver comparison, use the same grid, tolerances, and one coarse
level (`ncoarse_levels = 1`). Use the full `4, 2, 1` hierarchy when measuring
the production configuration intended for large distributed domains. Launching
the standalone executable with multiple MPI ranks does not parallelize its
matrix because it uses `PETSC_COMM_SELF`; each rank would create an independent
copy of the test.

## Discrete Helmholtz matrix system

For a C-grid vector field, FlowSieve solves for the scalar potentials
\(\phi\) and \(\psi\) using the distributed rectangular system

$$
\mathbf{A}\mathbf{x} \simeq \mathbf{b},
$$

where the unknown vector is

$$
\mathbf{x}
=
\begin{bmatrix}
\boldsymbol{\phi}\\[2pt]
\boldsymbol{\psi}
\end{bmatrix}.
$$

The potential locations and number of unknowns are

$$
\boldsymbol{\phi} \in \mathbb{R}^{nx\,ny},
\qquad
\boldsymbol{\psi} \in \mathbb{R}^{(nx-1)(ny-1)},
$$

so that

$$
n_{\mathrm{cols}}
= nx\,ny + (nx-1)(ny-1).
$$

The rows of \(\mathbf{A}\) represent the interior C-grid velocity
relations. At \(u\)-edge points,

$$
u
= \frac{\partial \phi}{\partial x}
- \frac{\partial \psi}{\partial y},
$$

and at \(v\)-edge points,

$$
v
= \frac{\partial \phi}{\partial y}
+ \frac{\partial \psi}{\partial x}.
$$

The right-hand side is

$$
\mathbf{b}
=
\begin{bmatrix}
\boldsymbol{u}\\
\boldsymbol{v}\\
0\\
0
\end{bmatrix},
$$

where the final two rows fix the arbitrary constant (gauge) of each
potential. The number of matrix rows is

$$
n_{\mathrm{rows}}
= (nx-1)(ny-2)
 + (nx-2)(ny-1)
 + 2.
$$

The production solver forms the normal equations

$$
\mathbf{A}^{T}\mathbf{A}\mathbf{x}
= \mathbf{A}^{T}\mathbf{b},
$$

and solves them with conjugate gradients and PETSc GAMG multigrid
preconditioning. This reduces the iteration and communication cost for large
distributed grids. The original rectangular least-squares objective is

$$
\underset{\mathbf{x}}{\operatorname{minimize}}
\;\left\|\mathbf{A}\mathbf{x}-\mathbf{b}\right\|_2.
$$

The normal-equation solve is an algebraic way to minimize that objective. It
can amplify conditioning, so reconstruction and divergence/curl diagnostics
remain part of every production test.

The Python packages required by the test scripts are listed in
`tests/requirements.txt` and can be installed with:

```bash
python -m pip install -r tests/requirements.txt
```

## Repository layout

- `src/` — Fortran sources and preprocessor configuration.
- `tests/` — Runtime input files and test fixtures.
- `scripts/` — Auxiliary build scripts.
- `source/` — Sphinx documentation sources.
- `build/` — Generated object files, modules, executable, and documentation output.
- `logs/` — Existing build and runtime logs.
