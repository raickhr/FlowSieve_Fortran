# mkmf template for FlowSieve Fortran on macOS with Homebrew GNU Fortran,
# Open MPI, NetCDF-Fortran, and PETSc.
#
# Override these variables when Homebrew is installed in a non-default
# location, for example:
#   make MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk \
#        PETSC_DIR=/custom/petsc NF_CONFIG=/custom/bin/nf-config

FC = mpifort
LD = mpifort

PETSC_DIR ?= /opt/homebrew/opt/petsc
NF_CONFIG ?= /opt/homebrew/bin/nf-config
NC_CONFIG ?= /opt/homebrew/bin/nc-config

CPPFLAGS = -cpp
FFLAGS = $(shell $(NF_CONFIG) --fflags) -I$(PETSC_DIR)/include
LDFLAGS = -L$(PETSC_DIR)/lib -lpetsc $(shell $(NF_CONFIG) --flibs) \
          -L$(shell $(NC_CONFIG) --prefix)/lib
