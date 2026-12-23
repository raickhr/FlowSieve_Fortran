MKMF_BUILD_DIR ?= build/FlowSieve_Fortran
TARGET ?= FlowSieve_Fortran
CPPDEFS ?=
MKMF_TEMPLATE ?= config/mkmf/flowsieve-intel.mk

export MKMF LIST_PATHS CPPDEFS MKMF_TEMPLATE

.PHONY: all configure clean test interpolation-test cgrid-test analytical-full-sphere-test

all: configure
	$(MAKE) -C $(MKMF_BUILD_DIR) $(TARGET)

configure:
	./scripts/generate_makefile.sh

clean:
	rm -f $(MKMF_BUILD_DIR)/Makefile \
	      $(MKMF_BUILD_DIR)/path_names \
	      $(MKMF_BUILD_DIR)/.cppdefs \
	      $(MKMF_BUILD_DIR)/.*.cppdefs \
	      $(MKMF_BUILD_DIR)/*.o \
	      $(MKMF_BUILD_DIR)/*.mod \
	      $(MKMF_BUILD_DIR)/$(TARGET)

test: interpolation-test cgrid-test analytical-full-sphere-test

# Use the production compiler wrapper (mpiifx on Kumo) for the standalone check.
ifneq ($(filter test interpolation-test,$(MAKECMDGOALS)),)
include $(MKMF_TEMPLATE)
endif

interpolation-test:
	mkdir -p build/tests/interpolation
	cd build/tests/interpolation && $(FC) $(FFLAGS) ../../../src/kinds.F90 ../../../src/interpolation.F90 \
	    ../../../tests/helmholtz_interpolation.F90 -o test_interpolation && ./test_interpolation

cgrid-test:
	./tests/analytical_vel_Helmholtz_decomp_test/standalone/run_test.sh

analytical-full-sphere-test:
	./tests/analytical_vel_Helmholtz_decomp_test/production/run_test.sh $(if $(GRID_TYPE),,--all)
