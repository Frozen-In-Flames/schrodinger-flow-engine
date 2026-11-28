// track.hpp -- Vortex-core tracking shared by the CLI and the tests.
// The core of the ring at azimuth 0 pierces the y = cy cross-section at
// (cx + R, cz). Tracking scans a small window around the previous core
// position in that plane and returns the centre of the square loop with
// the largest |circulation| -- i.e. the core is located by the measured
// circulation itself, not by assuming it stayed put.
#pragma once

#include <cmath>

#include "schrodinger.hpp"

namespace sfe {

struct TrackedCore {
  double x, z, gamma;
};

inline TrackedCore trackCore(const SchrodingerSolver& s,
                             const std::array<std::vector<double>, 3>& u,
                             double prevX, double prevZ, double cy,
                             double window = 0.05, double loopHalf = 0.05) {
  TrackedCore best{prevX, prevZ, 0};
  double bestAbs = -1;
  const double step = s.h() / 2;
  for (double x = prevX - window; x <= prevX + window; x += step)
    for (double z = prevZ - window; z <= prevZ + window; z += step) {
      double g = s.loopCirculation(u, x, cy, z, loopHalf);
      if (std::fabs(g) > bestAbs) {
        bestAbs = std::fabs(g);
        best = {x, z, g};
      }
    }
  return best;
}

}  // namespace sfe
