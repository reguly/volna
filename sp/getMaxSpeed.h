inline void getMaxSpeed(const float* values, float* currentMaxSpeed) {
  /*float tmp = values[0]+values[3];
  *currentMaxSpeed = *currentMaxSpeed > tmp ? *currentMaxSpeed : tmp;*/
  if (values[0] > 1e-3f) {
    float u = values[1] / values[0];
    float v = values[2] / values[0];
    float umax = 0.0f;
    float vmax = 0.0f;
    if (currentMaxSpeed[0] > 1e-3f) {
      umax = currentMaxSpeed[1] / currentMaxSpeed[0];
      vmax = currentMaxSpeed[2] / currentMaxSpeed[0];
    }
    if (u*u + v*v > umax*umax + vmax*vmax) {
      currentMaxSpeed[0] = values[0];
      currentMaxSpeed[1] = values[1];
      currentMaxSpeed[2] = values[2];
      currentMaxSpeed[3] = values[3];
    }
  }
}
