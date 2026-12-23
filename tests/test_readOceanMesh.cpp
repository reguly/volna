#include "mesh.hpp"

#include <cstdio>
#include <sstream>
#include <string>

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

  if (failures) {
    std::fprintf(stderr, "%d readOceanMesh checks failed\n", failures);
    return 1;
  }
  std::printf("test_readOceanMesh: ok\n");
  return 0;
}
