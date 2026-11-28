// ringfield.hpp -- Analytic vortex-ring fields shared by both solvers.
//
// A vortex ring (axis = z, radius R, core radius a) is built from a
// two-component spinor. With cylindrical radius rho = sqrt(x^2+y^2),
// cross-section coordinates s = rho - R, z (relative to ring centre), core
// distance d = sqrt(s^2+z^2), and cross-section angle phi = atan2(z, s):
//
//   A(d)   = [ d / sqrt(d^2 + a^2) ] * fall(d)
//   psi_1  = A(d) * exp(i * sign * phi)
//   psi_2  = sqrt(1 - A(d)^2)            (real)
//
// The gauge-invariant velocity of this spinor is exactly
//   u = (hbar/m) * A(d)^2 * grad(phi) * sign,
//   grad(phi) = (-z, s)/d^2  in the (radial, z) cross-section plane.
// Properties, all by construction:
//  * A(0) = 0: the phase singularity sits where psi_1 vanishes, so the
//    velocity is regular at the core (solid-body-like, u ~ d) and the
//    phase of psi_1 winds exactly once around the core line.
//  * Circulation on a loop of radius d around the core is
//    Gamma(d) = 2*pi*(hbar/m)*A(d)^2: it rises through the core and
//    saturates at the quantized value 2*pi*hbar/m on the plateau
//    a << d < fallStart, like a classical vortex filament.
//  * grad(A^2) is radial in the cross-section plane, hence orthogonal to
//    grad(phi), and laplacian(phi) = 0 away from the core; the field is
//    exactly divergence-free.
//  * fall(d) brings A to zero over [fallStart, fallEnd], so psi tends to
//    the constant (0, 1) in the far field. That constant far field is
//    what closes the periodic seam of the simulation box.
#pragma once

#include <array>
#include <cmath>
#include <complex>

namespace sfe {

struct Vec3 {
  double x = 0, y = 0, z = 0;
};

struct RingSpec {
  double cx = 0, cy = 0, cz = 0;  // ring centre (box coordinates)
  double R = 0.20;                // ring radius
  double a = 0.045;               // core radius (circulation rise scale)
  double fallStart = 0.24;        // A begins falling to zero here
  double fallEnd = 0.34;          // A = 0 beyond here (constant far field)
  int sign = +1;                  // circulation orientation
};

inline double smoothstep01(double t) {
  if (t < 0) t = 0;
  if (t > 1) t = 1;
  return t * t * (3.0 - 2.0 * t);
}

// Local ring geometry at a point: core distance and cross-section angle.
struct RingLocal {
  double d;    // distance to the core line
  double phi;  // cross-section angle around the core (signed by spec.sign)
  double s;    // radial cross-section coordinate
  double pz;   // axial cross-section coordinate
  double rho;  // cylindrical radius about the ring axis
};

inline RingLocal ringLocal(double x, double y, double z, const RingSpec& r) {
  double px = x - r.cx, py = y - r.cy, pz = z - r.cz;
  double rho = std::sqrt(px * px + py * py);
  double s = rho - r.R;
  double d = std::sqrt(s * s + pz * pz);
  return {d, std::atan2(pz, s) * r.sign, s, pz, rho};
}

// Amplitude profile A(d) in [0, 1].
inline double ringAmplitude(double d, const RingSpec& r) {
  double rise = d / std::sqrt(d * d + r.a * r.a);
  double fall = 1.0;
  if (d > r.fallStart) {
    double t = (d - r.fallStart) / (r.fallEnd - r.fallStart);
    fall = std::cos(0.5 * M_PI * smoothstep01(t));
  }
  return rise * fall;
}

// Spinor of a single ring at point (x, y, z) (unit density).
inline std::array<std::complex<double>, 2> ringSpinorAt(
    double x, double y, double z, const RingSpec& r) {
  RingLocal loc = ringLocal(x, y, z, r);
  double A = ringAmplitude(loc.d, r);
  double rest = std::sqrt(std::max(0.0, 1.0 - A * A));
  return {{A * std::complex<double>(std::cos(loc.phi), std::sin(loc.phi)),
           {rest, 0.0}}};
}

// Analytic velocity of the same ring (hbarm = hbar/m).
inline Vec3 ringVelocityAt(double x, double y, double z, const RingSpec& r,
                           double hbarm) {
  double px = x - r.cx, py = y - r.cy;
  RingLocal loc = ringLocal(x, y, z, r);
  double A = ringAmplitude(loc.d, r);
  double w = hbarm * r.sign * A * A;
  double d2 = loc.d * loc.d;
  if (d2 < 1e-14 || loc.rho < 1e-12) return {0, 0, 0};
  // grad(phi): radial component -pz/d^2 along e_rho, axial component s/d^2.
  double erx = px / loc.rho, ery = py / loc.rho;
  double vr = w * (-loc.pz / d2);
  double vz = w * (loc.s / d2);
  return {vr * erx, vr * ery, vz};
}

// Kelvin-Saffman self-induced translation speed of a thin-cored ring:
//   U = Gamma / (4*pi*R) * (ln(8R/a) - 1/4),   Gamma = 2*pi*hbarm.
inline double kelvinSaffmanSpeed(double hbarm, double R, double a) {
  double gamma = 2.0 * M_PI * hbarm;
  return gamma / (4.0 * M_PI * R) * (std::log(8.0 * R / a) - 0.25);
}

}  // namespace sfe
