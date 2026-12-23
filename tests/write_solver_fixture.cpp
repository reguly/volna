#include "op_seq.h"
#include "op_hdf5.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <hdf5.h>
#include <hdf5_hl.h>

static void write_string_dataset(hid_t file, const char *name, const char *value) {
  if (H5LTmake_dataset_string(file, name, value) < 0) {
    std::fprintf(stderr, "failed to write %s\n", name);
    std::exit(1);
  }
  int length = static_cast<int>(std::strlen(value)) + 1;
  if (H5LTset_attribute_int(file, name, "length", &length, 1) < 0) {
    std::fprintf(stderr, "failed to write length for %s\n", name);
    std::exit(1);
  }
}

int main(int argc, char **argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: write_solver_fixture out.h5\n");
    return 1;
  }

  op_init(argc, argv, 2);

  // Two triangles covering the unit square.
  const int nnode = 4;
  const int ncell = 2;
  const int nedge = 5;

  float nodeCoords[8] = {
      0.0f, 0.0f,
      1.0f, 0.0f,
      0.0f, 1.0f,
      1.0f, 1.0f};
  int cellsToNodesMap[6] = {0, 1, 2, 1, 3, 2};
  int cellsToEdgesMap[6] = {0, 1, 2, 3, 4, 1};
  int cellsToCellsMap[6] = {0, 1, 0, 1, 1, 0};
  int edgesToCellsMap[10] = {0, 0, 0, 1, 0, 0, 1, 1, 1, 1};
  int isBoundary[5] = {1, 0, 1, 1, 1};

  float cellCenters[4] = {1.0f / 3.0f, 1.0f / 3.0f, 2.0f / 3.0f, 2.0f / 3.0f};
  float cellVolumes[2] = {0.5f, 0.5f};
  float edgeCenters[10] = {
      0.5f, 0.0f,
      0.5f, 0.5f,
      0.0f, 0.5f,
      1.0f, 0.5f,
      0.5f, 1.0f};
  float edgeLength[5] = {1.0f, std::sqrt(2.0f), 1.0f, 1.0f, 1.0f};
  float edgeNormals[10] = {
      0.0f, -1.0f,
      0.70710677f, 0.70710677f,
      -1.0f, 0.0f,
      1.0f, 0.0f,
      0.0f, 1.0f};

  // Old-format bathymetry: cell 0 is dry land, cell 1 is wet.
  float initBathymetry[2] = {1.0f, -1.0f};
  float initEta[2] = {0.0f, 0.0f};
  float values[8] = {0, 0, 0, 0, 0, 0, 0, 0};

  op_set nodes = op_decl_set(nnode, "nodes");
  op_set edges = op_decl_set(nedge, "edges");
  op_set cells = op_decl_set(ncell, "cells");
  op_decl_map(cells, nodes, 3, cellsToNodesMap, "cellsToNodes");
  op_decl_map(cells, edges, 3, cellsToEdgesMap, "cellsToEdges");
  op_decl_map(cells, cells, 3, cellsToCellsMap, "cellsToCells");
  op_decl_map(edges, cells, 2, edgesToCellsMap, "edgesToCells");
  op_decl_dat(nodes, 2, "float", nodeCoords, "nodeCoords");
  op_decl_dat(cells, 2, "float", cellCenters, "cellCenters");
  op_decl_dat(cells, 1, "float", cellVolumes, "cellVolumes");
  op_decl_dat(edges, 2, "float", edgeCenters, "edgeCenters");
  op_decl_dat(edges, 1, "float", edgeLength, "edgeLength");
  op_decl_dat(edges, 2, "float", edgeNormals, "edgeNormals");
  op_decl_dat(edges, 1, "int", isBoundary, "isBoundary");
  op_decl_dat(cells, 1, "float", initBathymetry, "initBathymetry");
  op_decl_dat(cells, 1, "float", initEta, "initEta");
  op_decl_dat(cells, 4, "float", values, "values");

  op_dump_to_hdf5(argv[1]);

  float cfl = 0.45f;
  float mn = 0.0f;
  int spherical = 0;
  float ftime = 0.02f;
  float dtmax = 1.0e3f;
  float g = 9.81f;
  op_write_const_hdf5("CFL", 1, "float", reinterpret_cast<char *>(&cfl), argv[1]);
  op_write_const_hdf5("Mn", 1, "float", reinterpret_cast<char *>(&mn), argv[1]);
  op_write_const_hdf5("Spherical", 1, "int", reinterpret_cast<char *>(&spherical), argv[1]);
  op_write_const_hdf5("ftime", 1, "float", reinterpret_cast<char *>(&ftime), argv[1]);
  op_write_const_hdf5("dtmax", 1, "float", reinterpret_cast<char *>(&dtmax), argv[1]);
  op_write_const_hdf5("g", 1, "float", reinterpret_cast<char *>(&g), argv[1]);

  hid_t file = H5Fopen(argv[1], H5F_ACC_RDWR, H5P_DEFAULT);
  if (file < 0) {
    std::fprintf(stderr, "failed to reopen %s\n", argv[1]);
    return 1;
  }

  hsize_t dims = 1;
  float zero = 0.0f;
  int izero = 0;
  H5LTmake_dataset_float(file, "BoreParamsx0", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "BoreParamsHl", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "BoreParamsul", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "BoreParamsvl", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "BoreParamsS", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "GaussianLandslideParamsA", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "GaussianLandslideParamsv", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "GaussianLandslideParamslx", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "GaussianLandslideParamsly", 1, &dims, &zero);
  H5LTmake_dataset_int(file, "nx", 1, &dims, &izero);
  H5LTmake_dataset_int(file, "ny", 1, &dims, &izero);
  H5LTmake_dataset_float(file, "xmin", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "xmax", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "ymin", 1, &dims, &zero);
  H5LTmake_dataset_float(file, "ymax", 1, &dims, &zero);

  const int num_events = 5;
  H5LTmake_dataset_int(file, "numEvents", 1, &dims, &num_events);

  hsize_t event_dims = num_events;
  float timer_start[5] = {0, 0, 0, 0, 0};
  float timer_end[5] = {1e30f, 1e30f, 1e30f, 1e30f, 1e30f};
  float timer_step[5] = {1e30f, 1e30f, 1e30f, -1.0f, 1e30f};
  int timer_istart[5] = {0, 0, 0, 0, 0};
  int timer_iend[5] = {0, 0, 0, 2147483647, 2147483647};
  int timer_istep[5] = {1, 1, 1, 1, 1};
  float loc[5] = {0, 0, 0, 0, 0};
  int post[5] = {0, 0, 1, 1, 1};

  H5LTmake_dataset(file, "timer_start", 1, &event_dims, H5T_NATIVE_FLOAT, timer_start);
  H5LTmake_dataset(file, "timer_end", 1, &event_dims, H5T_NATIVE_FLOAT, timer_end);
  H5LTmake_dataset(file, "timer_step", 1, &event_dims, H5T_NATIVE_FLOAT, timer_step);
  H5LTmake_dataset(file, "timer_istart", 1, &event_dims, H5T_NATIVE_INT, timer_istart);
  H5LTmake_dataset(file, "timer_iend", 1, &event_dims, H5T_NATIVE_INT, timer_iend);
  H5LTmake_dataset(file, "timer_istep", 1, &event_dims, H5T_NATIVE_INT, timer_istep);
  H5LTmake_dataset(file, "event_location_x", 1, &event_dims, H5T_NATIVE_FLOAT, loc);
  H5LTmake_dataset(file, "event_location_y", 1, &event_dims, H5T_NATIVE_FLOAT, loc);
  H5LTmake_dataset(file, "event_post_update", 1, &event_dims, H5T_NATIVE_INT, post);

  const char *classes[5] = {
      "InitBathymetry", "InitEta", "OutputSimulation", "OutputMaxSpeed", "OutputTime"};
  const char *formulas[5] = {"", "", "", "", ""};
  const char *streams[5] = {
      "bathy", "eta", "final_state.vtk", "maxspeed.vtk", "cout"};
  for (int i = 0; i < num_events; i++) {
    char name[32];
    std::snprintf(name, sizeof(name), "event_className%d", i);
    write_string_dataset(file, name, classes[i]);
    std::snprintf(name, sizeof(name), "event_formula%d", i);
    write_string_dataset(file, name, formulas[i]);
    std::snprintf(name, sizeof(name), "event_streamName%d", i);
    write_string_dataset(file, name, streams[i]);
  }

  H5Fclose(file);
  op_exit();
  return 0;
}
