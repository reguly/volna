inline void gatherLocations(const float *values, const float *zmin, float *dest) {
  float truncatedH = values[0] > EPS ? values[0] : EPS;
  dest[0] = values[3] + *zmin;
  dest[1] = values[0];
  dest[2] = values[1] / truncatedH;
  dest[3] = values[2] / truncatedH;
  dest[4] = values[3];
}
