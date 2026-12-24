FlowSieve Fortran
=================

`View the repository on GitHub <https://github.com/raickhr/FlowSieve_Fortran>`_

FlowSieve reads geophysical fields from NetCDF, decomposes horizontal
velocities into curl-free and divergence-free parts, and can filter scalars
and velocity potentials on a sphere.

The production executable uses MPI and PETSc. The default solver is
conjugate gradient with geometric multigrid (CG + GMG). The production
examples support conservative centered A → A and conservative staggered
A → C, C → A and C → C solves. The analytical Make target exercises all four
without regularization at a relative solver tolerance of 1e-12. The independent standalone reference uses CG/GAMG.

Quick start on Kumo (WHOI)
--------------------------

Use Bash with the local Intel oneAPI, NetCDF-Fortran and PETSc installations.
The commands assume that the ``mpiNetCDF`` environment contains the packages
in ``tests/requirements.txt``. For another machine, see :doc:`Building-this-code`.
For Conda setup, see :doc:`Running`.

.. code-block:: bash

   git clone --recurse-submodules https://github.com/raickhr/FlowSieve_Fortran.git
   cd FlowSieve_Fortran
   source ~/myLibraries/netcdf_intel/setEnvVars.sh
   export PETSC_DIR="$HOME/myLibraries/petsc"
   export NF_CONFIG="$HOME/myLibraries/netcdf_intel/bin/nf-config"
   make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
   make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
   export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores MKL_NUM_THREADS=1
   export MPIEXEC_PATH="$(command -v mpirun)"
   MPI_NPROCS=4 make analytical-full-sphere-test

The Kumo template builds ``build/FlowSieve_Fortran/FlowSieve_Fortran`` with
``mpiifx``. The six build jobs are independent of the four MPI ranks used to
check the generated 256 × 128 wind field. To run a larger case on all
18 physical cores, use:

.. code-block:: bash

   MPI_NPROCS=18 NX=1024 NY=512 make analytical-full-sphere-test

Next steps
----------

* See :doc:`Running` for all 16 production configurations on four MPI ranks.
  ERA5, GLORYS, ROMS and MOM6 need local NetCDF input files. The standalone
  reference is a separate test.
* For your own grid, variables, land mask and solver settings, see
  :doc:`Configuration`.
* For the equations, V-cycle and MPI workflow, see :doc:`About-this-code`.
* For the filtering method and scientific references, see
  :doc:`About-Coarse-Graining`.

.. toctree::
   :maxdepth: 2
   :caption: Guides

   Building-this-code
   Running
   Examples
   Configuration
   About-this-code
   About-Coarse-Graining
   Tutorials

.. toctree::
   :hidden:
   :caption: Project

   GitHub repository <https://github.com/raickhr/FlowSieve_Fortran>
