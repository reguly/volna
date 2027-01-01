# Unit and integration tests for Volna-OP2.
#
#   make -C tests unit          # kernels and mesh reader, no OP2 required
#   make -C tests               # unit tests plus OP2-backed tests when OP2 is available
#   make -C tests check         # build and run
#                                 CI runs the small volna2hdf5 cases.
#                                 Large cases run when their inputs are present.

ROOT := $(abspath ..)
BUILD := $(abspath build)

CXX ?= g++
CXXFLAGS ?= -O2 -g -Wall
OP2_INSTALL_PATH ?=
HDF5_INSTALL_PATH ?= $(HDF5_SEQ_INSTALL_PATH)

VOLNA_INC := -I$(ROOT)/sp -I$(ROOT)/volna_init -I$(ROOT)/volna_init/external
YAC_FLAGS := -std=gnu++98 -fpermissive

OP2_INC := -I$(OP2_INSTALL_PATH)/include -I$(OP2_INSTALL_PATH)/c/include
OP2_LIB := -L$(OP2_INSTALL_PATH)/lib -L$(OP2_INSTALL_PATH)/c/lib
HDF5_INC := -I$(HDF5_INSTALL_PATH)/include
HDF5_LIB := -L$(HDF5_INSTALL_PATH)/lib -lhdf5_hl -lhdf5 -lz

.PHONY: all unit op2 check clean

all: unit
ifneq ($(OP2_INSTALL_PATH),)
all: op2
endif

unit: $(BUILD)/test_getMaxSpeed $(BUILD)/test_readOceanMesh $(BUILD)/test_gatherLocations $(BUILD)/test_init_helpers

op2: $(BUILD)/test_map_checks $(BUILD)/test_headers $(BUILD)/write_vtk_fixture $(BUILD)/write_solver_fixture

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/test_getMaxSpeed: test_getMaxSpeed.cpp $(ROOT)/sp/getMaxSpeed.h | $(BUILD)
	$(CXX) $(CXXFLAGS) -I$(ROOT)/sp $< -o $@

$(BUILD)/test_gatherLocations: test_gatherLocations.cpp $(ROOT)/sp/gatherLocations.h | $(BUILD)
	$(CXX) $(CXXFLAGS) -I$(ROOT)/sp $< -o $@

$(BUILD)/test_readOceanMesh: test_readOceanMesh.cpp $(ROOT)/volna_init/mesh.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(YAC_FLAGS) $(VOLNA_INC) $< -o $@

$(BUILD)/test_init_helpers: test_init_helpers.cpp $(ROOT)/volna_init/event.cpp $(ROOT)/volna_init/values.cpp $(ROOT)/volna_init/event.hpp $(ROOT)/volna_init/meshIo.hpp $(ROOT)/volna_init/values.hpp $(ROOT)/volna_init/config.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(YAC_FLAGS) $(VOLNA_INC) $< $(ROOT)/volna_init/event.cpp $(ROOT)/volna_init/values.cpp -o $@

$(BUILD)/test_headers: test_headers.cpp $(ROOT)/sp/volna_common.h $(ROOT)/sp/volna_util.h $(ROOT)/sp/volna_writeVTK.h | $(BUILD)
	$(CXX) $(CXXFLAGS) $(VOLNA_INC) $(OP2_INC) $(HDF5_INC) $< $(OP2_LIB) -lop2_seq -o $@

$(BUILD)/test_map_checks: test_map_checks.cpp $(ROOT)/sp/volna_util.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(VOLNA_INC) $(OP2_INC) $(HDF5_INC) \
	  $< $(ROOT)/sp/volna_util.cpp $(OP2_LIB) -lop2_seq $(HDF5_LIB) -o $@

$(BUILD)/write_vtk_fixture: write_vtk_fixture.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(OP2_INC) $(HDF5_INC) \
	  $< $(OP2_LIB) -lop2_hdf5 -lop2_seq $(HDF5_LIB) -o $@

$(BUILD)/write_solver_fixture: write_solver_fixture.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(OP2_INC) $(HDF5_INC) \
	  $< $(OP2_LIB) -lop2_hdf5 -lop2_seq $(HDF5_LIB) -o $@

check: all
	BUILD=$(BUILD) ./run_tests.sh

clean:
	rm -rf $(BUILD)
