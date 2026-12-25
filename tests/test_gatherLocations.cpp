#include <cmath>
#include <cstdio>

float EPS = 1e-6f;

#include "gatherLocations.h"

static int failures = 0;

static void expect_true(const char *name, bool cond) {
  if (!cond) {
    std::fprintf(stderr, "FAIL %s\n", name);
    failures++;
  }
}

int main() {
  float zmin = -1.0f;
  float dest[5];

  float wet[4] = {2.0f, 4.0f, -2.0f, -1.0f};
  gatherLocations(wet, &zmin, dest);
  expect_true("wet eta", std::fabs(dest[0] - (-2.0f)) < 1e-6f);
  expect_true("wet H", std::fabs(dest[1] - 2.0f) < 1e-6f);
  expect_true("wet U", std::fabs(dest[2] - 2.0f) < 1e-6f);
  expect_true("wet V", std::fabs(dest[3] - (-1.0f)) < 1e-6f);

  float dry[4] = {0.0f, 0.0f, 0.0f, 0.5f};
  gatherLocations(dry, &zmin, dest);
  expect_true("dry U finite", std::isfinite(dest[2]));
  expect_true("dry V finite", std::isfinite(dest[3]));
  expect_true("dry U zero", std::fabs(dest[2]) < 1e-6f);
  expect_true("dry V zero", std::fabs(dest[3]) < 1e-6f);

  if (failures) {
    std::fprintf(stderr, "%d gatherLocations checks failed\n", failures);
    return 1;
  }
  std::printf("test_gatherLocations: ok\n");
  return 0;
}
