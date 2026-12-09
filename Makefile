MKMF_BUILD_DIR ?= build/FlowSieve_Fortran
TARGET ?= FlowSieve_Fortran
CPPDEFS ?= -DGAUSSLANDSMOOTH

export MKMF LIST_PATHS CPPDEFS

.PHONY: all configure clean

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
