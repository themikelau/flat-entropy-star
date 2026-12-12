PHANTOMDIR    := $(abspath $(PHANTOM_DIR))
SETUP         := star
PHANTOM_BUILD := $(PHANTOMDIR)/build
BUILD_DIR     := $(abspath ./build)

.PHONY: flatSstar writeuT calcbinding clean

FC     := gfortran
FFLAGS := -O3 -std=f2008 -fopenmp -fdefault-real-8 -fdefault-double-8

OBJS := $(filter-out %/phantom.o %/main.o %/phantomsetup.o,$(wildcard $(PHANTOM_BUILD)/*.o))

flatSstar: fixed_S_profile.f90 write_fixedSprofile.f90
	@test -f $(PHANTOM_BUILD)/physcon.o || (cd phantom && $(MAKE) SETUP=$(SETUP))
	@mkdir -p $(BUILD_DIR)
	$(FC) $(FFLAGS) -I$(PHANTOM_BUILD) -I$(BUILD_DIR) -J$(BUILD_DIR) $^ $(OBJS) -o $@

writeuT: write_uTprofile.f90
	@test -f $(PHANTOM_BUILD)/physcon.o || (cd phantom && $(MAKE) SETUP=$(SETUP))
	@mkdir -p $(BUILD_DIR)
	$(FC) $(FFLAGS) -I$(PHANTOM_BUILD) -I$(BUILD_DIR) -J$(BUILD_DIR) $^ $(OBJS) -o $@

calcbinding: calc_binding_energy.f90
	@test -f $(PHANTOM_BUILD)/physcon.o || (cd phantom && $(MAKE) SETUP=$(SETUP))
	@mkdir -p $(BUILD_DIR)
	$(FC) $(FFLAGS) -I$(PHANTOM_BUILD) -I$(BUILD_DIR) -J$(BUILD_DIR) $^ $(OBJS) -o $@

clean:
	rm -rf $(BUILD_DIR) flatSstar writeuT calcbinding