# mkmf template for FlowSieve Fortran on an Intel MPI/Fortran environment.
#
# External dependencies can be overridden on the make command line, e.g.
#   make PETSC_DIR=/path/to/petsc NF_CONFIG=/path/to/nf-config

FC = mpiifx
LD = mpiifx

PETSC_DIR ?= /home/sr9453/software/petsc_intel_oneapi
NF_CONFIG ?= nf-config

CPPFLAGS = -cpp
FFLAGS = $(shell $(NF_CONFIG) --fflags) -I$(PETSC_DIR)/include
LDFLAGS = -L$(PETSC_DIR)/lib -lpetsc $(shell $(NF_CONFIG) --flibs)
