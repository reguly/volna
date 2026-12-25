#include "getMaxSpeed.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>

static int failures = 0;

static void expect_eq(const char *name, float got, float want) {
  if (std::fabs(got - want) > 1e-6f) {
    std::fprintf(stderr, "FAIL %s: got %g want %g\n", name, got, want);
    failures++;
  }
}

static void expect_true(const char *name, bool cond) {
  if (!cond) {
    std::fprintf(stderr, "FAIL %s\n", name);
    failures++;
  }
}

int main() {
  // Dry cells must not update the stored maximum, and must not divide by H=0.
  {
    float current[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float dry[4] = {0.0f, 1.0f, 1.0f, -1.0f};
    getMaxSpeed(dry, current);
    expect_eq("dry leaves H", current[0], 0.0f);
    expect_eq("dry leaves U", current[1], 0.0f);
    expect_eq("dry leaves V", current[2], 0.0f);
  }

  // First wet cell after a dry initial state must be accepted.
  {
    float current[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float wet[4] = {1.0f, 2.0f, 0.0f, -1.0f};  // speed 2
    getMaxSpeed(wet, current);
    expect_eq("first wet H", current[0], 1.0f);
    expect_eq("first wet U", current[1], 2.0f);
    expect_eq("first wet V", current[2], 0.0f);
    expect_eq("first wet Zb", current[3], -1.0f);
  }

  // A slower wet cell must not replace a faster stored state.
  {
    float current[4] = {1.0f, 2.0f, 0.0f, -1.0f};  // speed 2
    float slower[4] = {1.0f, 1.0f, 0.0f, -0.5f};   // speed 1
    getMaxSpeed(slower, current);
    expect_eq("slower keeps H", current[0], 1.0f);
    expect_eq("slower keeps U", current[1], 2.0f);
  }

  // A faster wet cell must replace the stored state.
  {
    float current[4] = {1.0f, 2.0f, 0.0f, -1.0f};  // speed 2
    float faster[4] = {2.0f, 0.0f, 6.0f, -2.0f};   // speed 3
    getMaxSpeed(faster, current);
    expect_eq("faster H", current[0], 2.0f);
    expect_eq("faster U", current[1], 0.0f);
    expect_eq("faster V", current[2], 6.0f);
    expect_eq("faster Zb", current[3], -2.0f);
  }

  // Values at the dry threshold stay dry.
  {
    float current[4] = {1.0f, 2.0f, 0.0f, -1.0f};
    float almost_dry[4] = {1e-3f, 10.0f, 0.0f, 0.0f};
    getMaxSpeed(almost_dry, current);
    expect_eq("threshold keeps H", current[0], 1.0f);
    expect_eq("threshold keeps U", current[1], 2.0f);
  }

  if (failures) {
    std::fprintf(stderr, "%d getMaxSpeed checks failed\n", failures);
    return 1;
  }
  std::printf("test_getMaxSpeed: ok\n");
  return 0;
}
