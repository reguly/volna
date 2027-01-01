#include "config.hpp"
#include "event.hpp"
#include "mesh.hpp"
#include "values.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static int failures = 0;

static void expect_true(const char *name, bool ok) {
  if (!ok) {
    std::fprintf(stderr, "FAIL %s\n", name);
    failures++;
  }
}

static void expect_eq(const char *name, int got, int want) {
  if (got != want) {
    std::fprintf(stderr, "FAIL %s: got %d want %d\n", name, got, want);
    failures++;
  }
}

static void expect_near(const char *name, float got, float want) {
  if (std::fabs(got - want) > 1e-5f) {
    std::fprintf(stderr, "FAIL %s: got %g want %g\n", name, got, want);
    failures++;
  }
}

int main() {
  expect_true("MINUS_INFTY is negative", MINUS_INFTY < 0.0f);
  expect_true("MINUS_INFTY equals -INFTY", MINUS_INFTY == -INFTY);

  {
    Timer timer(0, MAXINT, MAXINT, 0.0f, 1.0f, INFTY);
    expect_near("parameterized Timer starts at t=0", timer.t, 0.0f);
    expect_eq("parameterized Timer starts at iter 0", timer.iter, 0);
    expect_eq("parameterized Timer starts at LocalIter 0", timer.LocalIter, 0);
    expect_near("parameterized Timer starts at LocalTime 0", timer.LocalTime, 0.0f);

    for (int i = 0; i < 20; ++i)
      timer.update(0.05f);
    expect_near("LocalTime accumulated twenty 0.05 steps", timer.LocalTime, 1.0f);
    expect_true("fractional LocalTime reaches a 1.0 step", timer.happens());
  }

  {
    Values values(3);
    const char *path = "values_comments.txt";
    {
      std::ofstream out(path);
      out << "// header\n";
      out << "1.5\n";
      out << "// middle\n";
      out << "2.5\n";
      out << "3.5\n";
    }
    std::ifstream in(path);
    values.ReadFromFile(in, 0);
    expect_near("comment lines do not shift H[0]", values.H(0), 1.5f);
    expect_near("comment lines do not shift H[1]", values.H(1), 2.5f);
    expect_near("comment lines do not shift H[2]", values.H(2), 3.5f);
    std::remove(path);
  }

  {
    std::istringstream in("3 10 11 12\n");
    unsigned int ncell = 1;
    std::vector<Triangle> cells;
    vtk_parse_elements_ascii<3, 2>(in, ncell, cells);
    expect_eq("triangle parse count", (int)cells.size(), 1);
    if (!cells.empty()) {
      expect_eq("triangle vertex 0", cells[0].vertices()[0], 10);
      expect_eq("triangle vertex 1", cells[0].vertices()[1], 11);
      expect_eq("triangle vertex 2", cells[0].vertices()[2], 12);
    }
  }

  {
    std::istringstream in("4 1 2 3 4\n");
    unsigned int ncell = 1;
    std::vector< Cell<4, 2> > cells;
    vtk_parse_elements_ascii<4, 2>(in, ncell, cells);
    expect_eq("quad parse count", (int)cells.size(), 1);
    if (!cells.empty()) {
      expect_eq("quad vertex 0", cells[0].vertices()[0], 1);
      expect_eq("quad vertex 1", cells[0].vertices()[1], 2);
      expect_eq("quad swapped vertex 2", cells[0].vertices()[2], 4);
      expect_eq("quad swapped vertex 3", cells[0].vertices()[3], 3);
    }
  }

  if (failures) {
    std::fprintf(stderr, "test_init_helpers: %d failure(s)\n", failures);
    return 1;
  }
  std::printf("test_init_helpers: ok\n");
  return 0;
}
