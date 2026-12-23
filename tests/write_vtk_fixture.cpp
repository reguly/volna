#include "op_seq.h"
#include "op_hdf5.h"

#include <cstdio>
#include <cstdlib>

int main(int argc, char **argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: write_vtk_fixture geom.h5 sim.h5\n");
    return 1;
  }

  op_init(argc, argv, 2);

  const int nnode = 3;
  const int ncell = 1;
  float coords[6] = {0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 1.0f};
  int cellsToNodesMap[3] = {0, 1, 2};
  float physical[5] = {1.0f, 0.1f, 0.2f, -0.5f, 0.5f};

  op_set nodes = op_decl_set(nnode, "nodes");
  op_set cells = op_decl_set(ncell, "cells");
  op_map cellsToNodes = op_decl_map(cells, nodes, 3, cellsToNodesMap, "cellsToNodes");
  op_decl_dat(nodes, 2, "float", coords, "nodeCoords");
  op_decl_dat(cells, 5, "float", physical, "physical_vars");

  op_dump_to_hdf5(argv[1]);

  // hdf52vtk reads geometry from the first file and physical_vars from the second.
  // Dumping twice keeps both files self-contained OP2 HDF5 archives.
  op_dump_to_hdf5(argv[2]);

  op_exit();
  return 0;
}
