// Kernel function shared by all routines.
#ifndef MGWCR_KERNEL_H
#define MGWCR_KERNEL_H

#include <cmath>

// Kernel codes; they must match `kernel_codes` in R/locations.R.
const int KERNEL_GAUSSIAN = 0;
const int KERNEL_EXPONENTIAL = 1;
const int KERNEL_BISQUARE = 2;

// Weight of a location at the given distance for a given bandwidth.
inline double kernel_weight(double distance, double bandwidth, int kernel) {
  const double ratio = distance / bandwidth;
  if (kernel == KERNEL_GAUSSIAN) {
    return std::exp(-0.5 * ratio * ratio);
  }
  if (kernel == KERNEL_EXPONENTIAL) {
    return std::exp(-ratio);
  }
  // bisquare
  if (ratio >= 1.0) {
    return 0.0;
  }
  const double inside = 1.0 - ratio * ratio;
  return inside * inside;
}

#endif
