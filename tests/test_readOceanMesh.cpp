#include "mesh.hpp"

#include <algorithm>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

static int failures = 0;

static void expect_eq(const char *name, int got, int want) {
  if (got != want) {
    std::fprintf(stderr, "FAIL %s: got %d want %d\n", name, got, want);
    failures++;
  }
}

static const char *kTriangle =
    "OceanMesh2D\n"
    "1 3 ascii\n"
    "1 0.0 0.0\n"
    "2 1.0 0.0\n"
    "3 0.0 1.0\n"
    "1 3 1 2 3\n";

int main() {
  {
    std::istringstream in(kTriangle);
    Mesh mesh;
    int rc = mesh.readOceanMesh(in);
    expect_eq("header-first rc", rc, 0);
    expect_eq("header-first nodes", mesh.NPoints, 3);
    expect_eq("header-first cells", mesh.NVolumes, 1);
  }

  {
    std::string text = std::string("comment before header\n") + kTriangle;
    std::istringstream in(text);
    Mesh mesh;
    int rc = mesh.readOceanMesh(in);
    expect_eq("leading-comment rc", rc, 0);
    expect_eq("leading-comment nodes", mesh.NPoints, 3);
    expect_eq("leading-comment cells", mesh.NVolumes, 1);
  }

  {
    std::istringstream in("");
    Mesh mesh;
    int rc = mesh.readOceanMesh(in);
    expect_eq("empty rc", rc, 0);
    expect_eq("empty nodes", mesh.NPoints, 0);
    expect_eq("empty cells", mesh.NVolumes, 0);
  }

  {
    const char *strip =
        "OceanMesh2D\n"
        "3 5\n"
        "1 0 0\n"
        "2 1 0\n"
        "3 2 0\n"
        "4 0 1\n"
        "5 1 1\n"
        "1 3 1 2 5\n"
        "2 3 1 5 4\n"
        "3 3 2 3 5\n";
    std::istringstream in(strip);
    Mesh mesh;
    int rc = mesh.readOceanMesh(in);
    expect_eq("rcm read rc", rc, 0);
    mesh.ComputeConnectivity();
    std::vector<std::string> before;
    for (int i = 0; i < mesh.NVolumes; ++i) {
      boost::array<int, 3> v = mesh.Cells.at(i).vertices();
      int ids[3] = {v[0], v[1], v[2]};
      std::sort(ids, ids + 3);
      char buf[64];
      std::snprintf(buf, sizeof(buf), "%d %d %d", ids[0], ids[1], ids[2]);
      before.push_back(buf);
    }
    mesh.RCMRenumbering();
    expect_eq("rcm cells", mesh.NVolumes, 3);
    std::vector<std::string> after;
    for (int i = 0; i < mesh.NVolumes; ++i) {
      boost::array<int, 3> v = mesh.Cells.at(i).vertices();
      if (v[0] < 1 || v[1] < 1 || v[2] < 1) {
        std::fprintf(stderr, "FAIL rcm cell %d has an unset vertex\n", i);
        failures++;
      }
      int ids[3] = {v[0], v[1], v[2]};
      std::sort(ids, ids + 3);
      char buf[64];
      std::snprintf(buf, sizeof(buf), "%d %d %d", ids[0], ids[1], ids[2]);
      after.push_back(buf);
    }
    std::sort(before.begin(), before.end());
    std::sort(after.begin(), after.end());
    if (before != after) {
      std::fprintf(stderr, "FAIL rcm renumbering changed the cell set\n");
      failures++;
    }
  }

  if (failures) {
    std::fprintf(stderr, "%d readOceanMesh checks failed\n", failures);
    return 1;
  }
  std::printf("test_readOceanMesh: ok\n");
  return 0;
}
