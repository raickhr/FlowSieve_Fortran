# mkmf template for FlowSieve Fortran on the KUMO WHOI Intel environment.

FC = mpiifx
LD = mpiifx

PETSC_DIR ?= /home/shikhar.rai/myLibraries/petsc
NF_CONFIG ?= nf-config
INTEL_ARCH_FLAGS ?= -xCORE-AVX512

CPPFLAGS = -cpp
FFLAGS = -O3 $(INTEL_ARCH_FLAGS) -fp-model=precise \
         $(shell $(NF_CONFIG) --fflags) -I$(PETSC_DIR)/include
LDFLAGS = -L$(PETSC_DIR)/lib -lpetsc $(shell $(NF_CONFIG) --flibs)
