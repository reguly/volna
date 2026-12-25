#include "op_seq.h"
#include "volna_util.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>

void print_map_row(op_map map, int row);
void sortDeg(int *Q, int *deg, int degree);

static int fail(const char *msg) {
  std::fprintf(stderr, "FAIL %s\n", msg);
  return 1;
}

int main(int argc, char **argv) {
  op_init(argc, argv, 2);
  const char *mode = argc > 1 ? argv[1] : "valid";

  if (std::strcmp(mode, "sort") == 0) {
    int Q[3] = {10, 20, 30};
    int deg[3] = {5, 1, 3};
    sortDeg(Q, deg, 3);
    if (deg[0] != 1 || deg[1] != 3 || deg[2] != 5 ||
        Q[0] != 20 || Q[1] != 30 || Q[2] != 10) {
      op_exit();
      return fail("sortDeg did not sort degrees into increasing order");
    }
    std::printf("test_map_checks sort: ok\n");
    op_exit();
    return 0;
  }

  if (std::strcmp(mode, "valid") == 0) {
    op_set nodes = op_decl_set(3, "nodes");
    op_set cells = op_decl_set(1, "cells");
    int mapdata[3] = {0, 1, 2};
    op_map cellsToNodes = op_decl_map(cells, nodes, 3, mapdata, "cellsToNodes");
    check_map(cellsToNodes);
    print_map_row(cellsToNodes, 0);
    std::printf("test_map_checks valid: ok\n");
    op_exit();
    return 0;
  }

  if (std::strcmp(mode, "identity") == 0) {
    // Boundary cellsToCells rows store the cell's own index, and cell 0 is a
    // legitimate neighbour. Both used to be rejected as unset references.
    op_set cells = op_decl_set(3, "cells");
    int mapdata[9] = {
      0, 1, 0,
      0, 1, 1,
      2, 2, 2
    };
    op_map cellsToCells = op_decl_map(cells, cells, 3, mapdata, "cellsToCells");
    check_map(cellsToCells);
    std::printf("test_map_checks identity: ok\n");
    op_exit();
    return 0;
  }

  if (std::strcmp(mode, "print-oob") == 0) {
    op_set cells = op_decl_set(2, "cells");
    op_set edges = op_decl_set(4, "edges");
    int mapdata[2] = {0, 1};
    op_map cellsToEdges = op_decl_map(cells, edges, 1, mapdata, "cellsToEdges");
    print_map_row(cellsToEdges, 1);
    // row == from->size is out of range and must be rejected.
    print_map_row(cellsToEdges, 2);
    op_exit();
    return fail("print_map_row accepted an out-of-range row");
  }

  if (std::strcmp(mode, "unreferenced") == 0) {
    op_set cells = op_decl_set(2, "cells");
    op_set edges = op_decl_set(4, "edges");
    int mapdata[2] = {0, 1};
    op_map cellsToEdges = op_decl_map(cells, edges, 1, mapdata, "cellsToEdges");
    // Edges 2 and 3 are unreferenced. The checker must report both destination
    // indices and exit without treating those indices as map rows.
    check_map(cellsToEdges);
    op_exit();
    return fail("check_map accepted unreferenced destination elements");
  }

  op_exit();
  return fail("unknown mode");
}
