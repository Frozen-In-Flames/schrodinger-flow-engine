// schrodinger.hpp -- Schrodinger-flow (Schrodinger's Smoke) solver.
//
// State: two-component complex wavefunction psi = (psi_1, psi_2) on a
// periodic N^3 grid. Velocity is recovered in the gauge-invariant form
//   u = (hbar/m) * Im( psi^dagger grad psi ) / |psi|^2 .
// Time stepping is split-step:
//   1. Kinetic step, exact and unitary: FFT, multiply by the diagonal
//      phase exp(-i * (hbar/m) * |k|^2 * dt / 2), inverse FFT. These are
//      precisely the unitaries specified in Q# in qsharp/ (QFT + diagonal
//      kinetic phase) -- see the conformance layer.
//   2. Nonlinear step, pointwise and classical: renormalisation of |psi|
//      to the target density. This is the classical half of the hybrid
//      split and is stated as such; it is not a unitary and no quantum
//      implementation of it is claimed.
// Obstacles are handled by volume penalisation: inside a solid mask the
// wavefunction is damped toward zero each step and excluded from
// renormalisation. This is penalisation, not an immersed-boundary method.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "fft3d.hpp"
#include "ringfield.hpp"

namespace sfe {

struct SolverParams {
  int N = 64;          // grid points per axis (power of two)
  double L = 1.0;      // box size (periodic)
  double hbarm = 0.15; // hbar / m
  double dt = 5e-4;    // time step
  // Density floor for the Madelung velocity reconstruction,
  // u = (hbar/m) Im(psi^dagger grad psi) / (rho + densityFloor).
  // In free flow rho = 1 identically (two-component state), so the
  // floor's only effect there is a uniform 1% rescale at the default;
  // where rho -> 0 (vortex-free component zeros are protected by the
  // other component; penalised solid interiors are not) it keeps the
  // reconstructed velocity bounded and sends it to zero with rho,
  // which is the penalisation intent. Used identically by the
  // diagnostics and by the pressure coupling, so the solver and its
  // measurements always see the same velocity.
  double densityFloor = 1e-2;
};

struct SphereObstacle {
  double cx, cy, cz, radius;
  // Exponential damping rate inside the solid. At the default the
  // wavefunction amplitude inside is damped by exp(-1) per step at
  // dt = 5e-4, holding the interior density at or below ~0.1% of the
  // free-flow value against spectral refill (measured; see README).
  double dampRate = 2000.0;
};

class SchrodingerSolver {
 public:
  explicit SchrodingerSolver(const SolverParams& p)
      : p_(p), fft_(p.N), phase_(static_cast<size_t>(p.N) * p.N * p.N) {
    if (p.N <= 0 || (p.N & (p.N - 1)) != 0)
      throw std::invalid_argument("grid size N must be a power of two");
    const int N = p_.N;
    psi_[0].assign(static_cast<size_t>(N) * N * N, {0, 0});
    psi_[1].assign(static_cast<size_t>(N) * N * N, {0, 0});
    // Precomputed kinetic phase table exp(-i * hbarm * |k|^2 * dt / 2).
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double kx = kwave(ix), ky = kwave(iy), kz = kwave(iz);
          double ang = -p_.hbarm * (kx * kx + ky * ky + kz * kz) * p_.dt / 2.0;
          phase_[idx(ix, iy, iz)] = {std::cos(ang), std::sin(ang)};
        }
  }

  const SolverParams& params() const { return p_; }
  int N() const { return p_.N; }
  double h() const { return p_.L / p_.N; }
  double time() const { return t_; }
  const std::vector<std::complex<double>>& psi(int c) const { return psi_[c]; }

  size_t idx(int ix, int iy, int iz) const {
    const int N = p_.N;
    return (static_cast<size_t>(iz) * N + iy) * N + ix;
  }

  // ---- Initial conditions -------------------------------------------------

  // Reset to the constant far-field state psi = (0, 1).
  void resetBackground() {
    std::fill(psi_[0].begin(), psi_[0].end(), std::complex<double>(0, 0));
    std::fill(psi_[1].begin(), psi_[1].end(), std::complex<double>(1, 0));
  }

  // Set the state to exactly one ring's spinor.
  void setRing(const RingSpec& r) {
    const int N = p_.N;
    const double hh = h();
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          size_t id = idx(ix, iy, iz);
          auto rs = ringSpinorAt(ix * hh, iy * hh, iz * hh, r);
          psi_[0][id] = rs[0];
          psi_[1][id] = rs[1];
        }
    projectGauge();
  }

  // Compose several rings by a localised weighted ansatz:
  //   psi = normalize( bg + sum_i w_i (psi_i - bg) ),
  //   w_i = exp(-(d_i/sigma)^2),  d_i = distance to ring i's core.
  // Near any one core w_i = 1 and the other weights are ~0, so each ring's
  // vortex is exact where it matters; far from all cores every psi_i = bg
  // and the composition is exact. In the overlap region between rings the
  // ansatz blends the two fields with Gaussian weights -- an ansatz, not
  // an exact superposition, and documented as such.
  void composeRings(const std::vector<RingSpec>& rings, double sigma = 0.12) {
    const int N = p_.N;
    const double hh = h();
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double x = ix * hh, y = iy * hh, z = iz * hh;
          std::complex<double> p0(0, 0), p1(1, 0);
          for (const auto& r : rings) {
            RingLocal loc = ringLocal(x, y, z, r);
            double w = std::exp(-(loc.d * loc.d) / (sigma * sigma));
            if (w < 1e-6) continue;
            auto rs = ringSpinorAt(x, y, z, r);
            p0 += w * rs[0];
            p1 += w * (rs[1] - 1.0);
          }
          size_t id = idx(ix, iy, iz);
          psi_[0][id] = p0;
          psi_[1][id] = p1;
        }
    normalizeDensity();
    projectGauge();
  }

  // Inject one ring into the evolving state with the same localised
  // weighting (used by the emitter scenario): psi <- normalize(psi +
  // strength * w * (psi_ring - bg)).
  void injectRing(const RingSpec& r, double strength, double sigma = 0.12) {
    const int N = p_.N;
    const double hh = h();
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double x = ix * hh, y = iy * hh, z = iz * hh;
          RingLocal loc = ringLocal(x, y, z, r);
          double w = strength * std::exp(-(loc.d * loc.d) / (sigma * sigma));
          if (w < 1e-6) continue;
          auto rs = ringSpinorAt(x, y, z, r);
          size_t id = idx(ix, iy, iz);
          psi_[0][id] += w * rs[0];
          psi_[1][id] += w * (rs[1] - 1.0);
        }
    normalizeDensity();
  }

  // Hopf-link initial state from the Hopf map. Inverse stereographic
  // projection R^3 -> S^3 gives (X, Y, Z, W); the spinor (X + iY, Z + iW)
  // has phase vortices forming two linked rings (a Hopf link). The Hopf
  // spinor is not periodic on the box, so its deviation from the constant
  // background is blended to zero near the faces with a smooth window;
  // the link itself sits well inside the unblended region.
  void setHopfLink(double cx, double cy, double cz, double scale) {
    const int N = p_.N;
    const double hh = h();
    auto window = [&](double t) {
      double df = std::min(t, p_.L - t);
      return smoothstep01(df / (0.18 * p_.L));
    };
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double bx = ix * hh, by = iy * hh, bz = iz * hh;
          double x = (bx - cx) / scale;
          double y = (by - cy) / scale;
          double z = (bz - cz) / scale;
          double r2 = x * x + y * y + z * z;
          double den = r2 + 1.0;
          double X = 2 * x / den, Y = 2 * y / den;
          double Z = 2 * z / den, W = (r2 - 1) / den;
          double w = window(bx) * window(by) * window(bz);
          size_t id = idx(ix, iy, iz);
          psi_[0][id] = w * std::complex<double>(X, Y);
          psi_[1][id] = 1.0 + w * (std::complex<double>(Z, W) - 1.0);
        }
    normalizeDensity();
    projectGauge();
  }

  // Smooth irrotational phase field (negative control): no phase winding
  // anywhere, so a correct vortex detector must report zero vortices.
  void setIrrotational(double amp = 0.6) {
    const int N = p_.N;
    const double hh = h();
    const double th = M_PI / 3.0;
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double ph = amp * std::sin(2 * M_PI * ix * hh / p_.L) *
                      std::sin(2 * M_PI * iy * hh / p_.L) *
                      std::sin(2 * M_PI * iz * hh / p_.L);
          size_t id = idx(ix, iy, iz);
          psi_[0][id] = std::cos(th / 2) *
                        std::complex<double>(std::cos(ph), std::sin(ph));
          psi_[1][id] = {std::sin(th / 2), 0.0};
        }
  }

  void setObstacle(const SphereObstacle& o) { obstacle_ = o; hasObstacle_ = true; }

  // ---- Time stepping ------------------------------------------------------

  // Pressure of the current state: p solves
  //   laplacian(p) = -div((u . grad) u) = -sum_ij (d_i u_j)(d_j u_i)
  // (the contraction form is valid for divergence-free u), with u and its
  // derivatives evaluated by central differences. Solved directly,
  // spectrally. This is the pressure of the Euler equation; in the
  // Schrodinger picture it enters as a scalar potential (see step()).
  std::vector<double> computePressure() const {
    const int N = p_.N;
    const double hh = h();
    const size_t total = psi_[0].size();
    // FD velocity at cell centres. Neighbour offsets are pointer offsets
    // with explicit wrap fix-ups (no per-access modulo).
    std::array<std::vector<double>, 3> u;
    for (int a = 0; a < 3; ++a) u[a].assign(total, 0.0);
    const std::ptrdiff_t sx = 1, sy = N, sz = static_cast<std::ptrdiff_t>(N) * N;
    const std::ptrdiff_t off[3] = {sx, sy, sz};
    for (int c = 0; c < 2; ++c) {
      const auto& v = psi_[c];
      for (int iz = 0; iz < N; ++iz)
        for (int iy = 0; iy < N; ++iy)
          for (int ix = 0; ix < N; ++ix) {
            size_t id = idx(ix, iy, iz);
            // Wrapped neighbour indices along each axis.
            size_t xp = idx(ix + 1 < N ? ix + 1 : 0, iy, iz);
            size_t xm = idx(ix - 1 >= 0 ? ix - 1 : N - 1, iy, iz);
            size_t yp = idx(ix, iy + 1 < N ? iy + 1 : 0, iz);
            size_t ym = idx(ix, iy - 1 >= 0 ? iy - 1 : N - 1, iz);
            size_t zp = idx(ix, iy, iz + 1 < N ? iz + 1 : 0);
            size_t zm = idx(ix, iy, iz - 1 >= 0 ? iz - 1 : N - 1);
            const size_t nb[3][2] = {{xp, xm}, {yp, ym}, {zp, zm}};
            (void)off;
            std::complex<double> conjv = std::conj(v[id]);
            for (int a = 0; a < 3; ++a) {
              std::complex<double> dpsi =
                  (v[nb[a][0]] - v[nb[a][1]]) / (2 * hh);
              u[a][id] += std::imag(conjv * dpsi);
            }
          }
    }
    for (int a = 0; a < 3; ++a)
      for (size_t i = 0; i < total; ++i) {
        double rho = std::norm(psi_[0][i]) + std::norm(psi_[1][i]);
        u[a][i] = p_.hbarm * u[a][i] / (rho + p_.densityFloor);
      }
    // Nine derivative fields d_i u_j, then the contraction.
    std::vector<double> du[3][3];
    for (int j = 0; j < 3; ++j)
      for (int i = 0; i < 3; ++i) {
        du[i][j].assign(total, 0.0);
        const auto& f = u[j];
        for (int iz = 0; iz < N; ++iz)
          for (int iy = 0; iy < N; ++iy)
            for (int ix = 0; ix < N; ++ix) {
              size_t id = idx(ix, iy, iz);
              size_t pp, mm;
              if (i == 0) {
                pp = idx(ix + 1 < N ? ix + 1 : 0, iy, iz);
                mm = idx(ix - 1 >= 0 ? ix - 1 : N - 1, iy, iz);
              } else if (i == 1) {
                pp = idx(ix, iy + 1 < N ? iy + 1 : 0, iz);
                mm = idx(ix, iy - 1 >= 0 ? iy - 1 : N - 1, iz);
              } else {
                pp = idx(ix, iy, iz + 1 < N ? iz + 1 : 0);
                mm = idx(ix, iy, iz - 1 >= 0 ? iz - 1 : N - 1);
              }
              du[i][j][id] = (f[pp] - f[mm]) / (2 * hh);
            }
      }
    std::vector<std::complex<double>> rhs(total);
    for (size_t i = 0; i < total; ++i) {
      double S = 0;
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) S += du[a][b][i] * du[b][a][i];
      rhs[i] = {-S, 0.0};
    }
    return solvePoisson(rhs);
  }

  // Solve laplacian(x) = rhs (real field) spectrally; mean of x is zero.
  std::vector<double> solvePoisson(std::vector<std::complex<double>> rhs) const {
    const int N = p_.N;
    fft_.transform(rhs, false);
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double kx = kwave(ix), ky = kwave(iy), kz = kwave(iz);
          double k2 = kx * kx + ky * ky + kz * kz;
          size_t id = idx(ix, iy, iz);
          rhs[id] = k2 > 0 ? rhs[id] / (-k2) : std::complex<double>(0, 0);
        }
    fft_.transform(rhs, true);
    std::vector<double> out(rhs.size());
    for (size_t i = 0; i < rhs.size(); ++i) out[i] = rhs[i].real();
    return out;
  }

  // One time step, Strang-split:
  //   half potential step (pressure as scalar potential, pointwise phase
  //     exp(-i p dt / (2 hbar/m)) -- the classical, non-unitary-in-effect
  //     coupling that supplies the Euler pressure force),
  //   exact unitary kinetic step (FFT phase),
  //   half potential step with the same pressure,
  //   obstacle penalisation, density renormalisation, gauge projection.
  void step() {
    const size_t total = psi_[0].size();
    std::vector<double> press = computePressure();
    auto applyPotential = [&](double frac) {
      for (size_t i = 0; i < total; ++i) {
        double ang = -press[i] * (frac * p_.dt) / p_.hbarm;
        std::complex<double> e(std::cos(ang), std::sin(ang));
        psi_[0][i] *= e;
        psi_[1][i] *= e;
      }
    };
    applyPotential(0.5);
    for (int c = 0; c < 2; ++c) {
      fft_.transform(psi_[c], false);
      for (size_t i = 0; i < total; ++i) psi_[c][i] *= phase_[i];
      fft_.transform(psi_[c], true);
    }
    applyPotential(0.5);
    if (hasObstacle_) applyPenalization();
    normalizeDensity();
    projectGauge();
    t_ += p_.dt;
  }

  void run(int steps) {
    for (int i = 0; i < steps; ++i) step();
  }

  // ---- Diagnostics --------------------------------------------------------

  // Cell-centred velocity field, u = hbarm * Im(psi^dagger grad psi)/|psi|^2,
  // with spectral gradients. Output arrays are indexed like psi.
  void velocityField(std::array<std::vector<double>, 3>& u) const {
    const int N = p_.N;
    const size_t total = static_cast<size_t>(N) * N * N;
    for (int a = 0; a < 3; ++a) u[a].assign(total, 0.0);
    std::vector<std::complex<double>> grad(total);
    std::array<std::vector<double>, 3> num;
    for (int a = 0; a < 3; ++a) num[a].assign(total, 0.0);
    for (int c = 0; c < 2; ++c) {
      for (int a = 0; a < 3; ++a) {
        spectralDerivative(psi_[c], a, grad);
        for (size_t i = 0; i < total; ++i)
          num[a][i] += std::imag(std::conj(psi_[c][i]) * grad[i]);
      }
    }
    for (size_t i = 0; i < total; ++i) {
      double rho = std::norm(psi_[0][i]) + std::norm(psi_[1][i]);
      double inv = p_.hbarm / (rho + p_.densityFloor);
      for (int a = 0; a < 3; ++a) u[a][i] = num[a][i] * inv;
    }
  }

  double maxAbsDivergence() const {
    std::array<std::vector<double>, 3> u;
    velocityField(u);
    return maxAbsDivergenceOf(u);
  }

  double maxAbsDivergenceOf(const std::array<std::vector<double>, 3>& u) const {
    const size_t total = psi_[0].size();
    std::vector<std::complex<double>> f(total), df(total);
    std::vector<double> div(total, 0.0);
    for (int a = 0; a < 3; ++a) {
      for (size_t i = 0; i < total; ++i) f[i] = {u[a][i], 0.0};
      spectralDerivative(f, a, df);
      for (size_t i = 0; i < total; ++i) div[i] += df[i].real();
    }
    double m = 0;
    for (double v : div) m = std::max(m, std::fabs(v));
    return m;
  }

  // Vorticity (curl of u) via spectral derivatives of the velocity field.
  void vorticityField(const std::array<std::vector<double>, 3>& u,
                      std::array<std::vector<double>, 3>& w) const {
    const size_t total = psi_[0].size();
    std::vector<std::complex<double>> f(total), df(total);
    std::array<std::vector<double>, 3> d[3];
    for (int a = 0; a < 3; ++a) {
      for (size_t i = 0; i < total; ++i) f[i] = {u[a][i], 0.0};
      for (int b = 0; b < 3; ++b) {
        spectralDerivative(f, b, df);
        d[a][b].resize(total);
        for (size_t i = 0; i < total; ++i) d[a][b][i] = df[i].real();
      }
    }
    for (int a = 0; a < 3; ++a) w[a].assign(total, 0.0);
    for (size_t i = 0; i < total; ++i) {
      w[0][i] = d[2][1][i] - d[1][2][i];
      w[1][i] = d[0][2][i] - d[2][0][i];
      w[2][i] = d[1][0][i] - d[0][1][i];
    }
  }

  // Integer winding of arg(psi_comp) on every plaquette of a coordinate
  // plane (axis = 0,1,2 fixed at grid index `plane`). Returns the N x N
  // array of windings in the plane's two free coordinates. Plaquettes
  // whose four corners do not all have |psi_comp| > minAmp are reported
  // as zero: the phase of a component is only defined where that
  // component does not (numerically) vanish, and in the far field psi_1
  // is zero to machine precision by construction.
  std::vector<int> plaquetteWindings(int comp, int axis, int plane,
                                     double minAmp = 0.02) const {
    const int N = p_.N;
    std::vector<int> out(static_cast<size_t>(N) * N, 0);
    auto idAt = [&](int a, int b) {
      int ix, iy, iz;
      if (axis == 0) { ix = plane; iy = a; iz = b; }
      else if (axis == 1) { iy = plane; ix = a; iz = b; }
      else { iz = plane; ix = a; iy = b; }
      return idx(ix, iy, iz);
    };
    auto phaseAt = [&](int a, int b) { return std::arg(psi_[comp][idAt(a, b)]); };
    auto ampAt = [&](int a, int b) { return std::abs(psi_[comp][idAt(a, b)]); };
    auto wrap = [](double d) {
      while (d > M_PI) d -= 2 * M_PI;
      while (d <= -M_PI) d += 2 * M_PI;
      return d;
    };
    for (int b = 0; b < N; ++b)
      for (int a = 0; a < N; ++a) {
        int a2 = (a + 1) % N, b2 = (b + 1) % N;
        if (std::min(std::min(ampAt(a, b), ampAt(a2, b)),
                     std::min(ampAt(a2, b2), ampAt(a, b2))) < minAmp)
          continue;
        double t00 = phaseAt(a, b), t10 = phaseAt(a2, b);
        double t11 = phaseAt(a2, b2), t01 = phaseAt(a, b2);
        double sum = wrap(t10 - t00) + wrap(t11 - t10) + wrap(t01 - t11) +
                     wrap(t00 - t01);
        out[static_cast<size_t>(b) * N + a] =
            static_cast<int>(std::lround(sum / (2 * M_PI)));
      }
    return out;
  }

  // Spectral divergence field of a velocity field.
  void divergenceField(const std::array<std::vector<double>, 3>& u,
                       std::vector<double>& div) const {
    const size_t total = psi_[0].size();
    div.assign(total, 0.0);
    std::vector<std::complex<double>> f(total), df(total);
    for (int a = 0; a < 3; ++a) {
      for (size_t i = 0; i < total; ++i) f[i] = {u[a][i], 0.0};
      spectralDerivative(f, a, df);
      for (size_t i = 0; i < total; ++i) div[i] += df[i].real();
    }
  }

  // Gauge projection: multiply psi by exp(i*chi) with chi solving
  //   laplacian(chi) = -(div u)/(hbar/m),
  // which shifts u by (hbar/m)*grad(chi) and so removes the divergent
  // part of u exactly (in the discrete sense below). The phase factor is
  // smooth and single-valued, so it changes no phase winding and no loop
  // circulation; vortex positions and strengths are untouched. The
  // divergence is evaluated with the identity div u = (hbar/m) *
  // Im(psi^dagger * Lap psi) using a 7-point finite-difference Laplacian,
  // and the Poisson equation is solved directly (spectrally, one FFT
  // pair -- a direct solve, not an iterative pressure iteration).
  void projectGauge() {
    const int N = p_.N;
    const double hh = h();
    const size_t total = psi_[0].size();
    std::vector<std::complex<double>> f(total);
    auto lap = [&](const std::vector<std::complex<double>>& v, size_t id,
                   int ix, int iy, int iz) {
      std::complex<double> s = -6.0 * v[id];
      s += v[idx((ix + 1) % N, iy, iz)] + v[idx((ix + N - 1) % N, iy, iz)];
      s += v[idx(ix, (iy + 1) % N, iz)] + v[idx(ix, (iy + N - 1) % N, iz)];
      s += v[idx(ix, iy, (iz + 1) % N)] + v[idx(ix, iy, (iz + N - 1) % N)];
      return s / (hh * hh);
    };
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          size_t id = idx(ix, iy, iz);
          std::complex<double> acc(0, 0);
          for (int c = 0; c < 2; ++c)
            acc += std::conj(psi_[c][id]) * lap(psi_[c], id, ix, iy, iz);
          f[id] = {-acc.imag(), 0.0};  // rhs = -(div u)/(hbar/m)
        }
    // Solve laplacian(chi) = rhs spectrally.
    fft_.transform(f, false);
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double kx = kwave(ix), ky = kwave(iy), kz = kwave(iz);
          double k2 = kx * kx + ky * ky + kz * kz;
          size_t id = idx(ix, iy, iz);
          f[id] = k2 > 0 ? f[id] / (-k2) : std::complex<double>(0, 0);
        }
    fft_.transform(f, true);
    for (size_t i = 0; i < total; ++i) {
      std::complex<double> e(std::cos(f[i].real()), std::sin(f[i].real()));
      psi_[0][i] *= e;
      psi_[1][i] *= e;
    }
  }

  int countVortices(int comp, int axis, int plane) const {
    auto w = plaquetteWindings(comp, axis, plane);
    int n = 0;
    for (int v : w)
      if (v != 0) ++n;
    return n;
  }

  // Circulation: line integral of u around a square loop in the x-z plane
  // (y = cy) centred at (cx, cz) with the given half-size. Trilinear
  // sampling of the cell-centred velocity, fixed segment count.
  double loopCirculation(const std::array<std::vector<double>, 3>& u,
                         double cx, double cy, double cz,
                         double half) const {
    const int M = 64;  // segments per side
    double gamma = 0;
    auto sample = [&](double x, double y, double z, double& ux, double& uy,
                      double& uz) {
      trilinear(u, x, y, z, ux, uy, uz);
    };
    // Four sides of the square, traversed counter-clockwise in (x, z).
    const double xs[4] = {-1, 1, 1, -1}, zs[4] = {-1, -1, 1, 1};
    const double xe[4] = {1, 1, -1, -1}, ze[4] = {-1, 1, 1, -1};
    for (int s = 0; s < 4; ++s) {
      for (int i = 0; i < M; ++i) {
        double t0 = static_cast<double>(i) / M, t1 = static_cast<double>(i + 1) / M;
        double x0 = cx + half * (xs[s] + (xe[s] - xs[s]) * t0);
        double z0 = cz + half * (zs[s] + (ze[s] - zs[s]) * t0);
        double x1 = cx + half * (xs[s] + (xe[s] - xs[s]) * t1);
        double z1 = cz + half * (zs[s] + (ze[s] - zs[s]) * t1);
        double ux, uy, uz;
        sample((x0 + x1) / 2, cy, (z0 + z1) / 2, ux, uy, uz);
        gamma += ux * (x1 - x0) + uz * (z1 - z0);
      }
    }
    return gamma;
  }

  // Centroid of |omega| along z within z in [zlo, zhi).
  double vorticityCentroidZ(const std::array<std::vector<double>, 3>& u,
                            double zlo, double zhi) const {
    std::array<std::vector<double>, 3> w;
    vorticityField(u, w);
    const int N = p_.N;
    const double hh = h();
    double num = 0, den = 0;
    for (int iz = 0; iz < N; ++iz) {
      double z = iz * hh;
      if (z < zlo || z >= zhi) continue;
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          size_t id = idx(ix, iy, iz);
          double m = std::sqrt(std::norm(w[0][id]) + std::norm(w[1][id]) +
                               std::norm(w[2][id]));
          num += m * z;
          den += m;
        }
    }
    return den > 0 ? num / den : 0.0;
  }

  double kineticEnergy(const std::array<std::vector<double>, 3>& u) const {
    double e = 0;
    for (size_t i = 0; i < u[0].size(); ++i)
      e += 0.5 * (u[0][i] * u[0][i] + u[1][i] * u[1][i] + u[2][i] * u[2][i]);
    return e * std::pow(h(), 3);
  }

  bool hasNaN() const {
    for (int c = 0; c < 2; ++c)
      for (auto& v : psi_[c])
        if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) return true;
    return false;
  }

  // FNV-1a 64-bit checksum over the raw wavefunction bytes, fixed order.
  uint64_t snapshotHash() const {
    uint64_t hash = 1469598103934665603ULL;
    auto mix = [&](const unsigned char* data, size_t n) {
      for (size_t i = 0; i < n; ++i) {
        hash ^= data[i];
        hash *= 1099511628211ULL;
      }
    };
    for (int c = 0; c < 2; ++c)
      mix(reinterpret_cast<const unsigned char*>(psi_[c].data()),
          psi_[c].size() * sizeof(std::complex<double>));
    return hash;
  }

  // Snapshot: raw complex-double wavefunction + JSON metadata sidecar.
  bool saveSnapshot(const std::string& base) const {
    std::ofstream bin(base + ".bin", std::ios::binary);
    if (!bin) return false;
    for (int c = 0; c < 2; ++c)
      bin.write(reinterpret_cast<const char*>(psi_[c].data()),
                static_cast<std::streamsize>(psi_[c].size() *
                                             sizeof(std::complex<double>)));
    std::ofstream js(base + ".json");
    if (!js) return false;
    js << "{\n  \"format\": \"sfe-snapshot-v1\",\n  \"N\": " << p_.N
       << ",\n  \"L\": " << p_.L << ",\n  \"hbarm\": " << p_.hbarm
       << ",\n  \"dt\": " << p_.dt << ",\n  \"time\": " << t_
       << ",\n  \"components\": 2,\n  \"dtype\": \"complex128\",\n"
       << "  \"layout\": \"[component][z][y][x], interleaved re/im\"\n}\n";
    return true;
  }

 private:
  double kwave(int i) const {
    const int N = p_.N;
    int k = i <= N / 2 ? i : i - N;
    return 2.0 * M_PI * k / p_.L;
  }

  void spectralDerivative(const std::vector<std::complex<double>>& f, int axis,
                          std::vector<std::complex<double>>& df) const {
    const int N = p_.N;
    df = f;
    fft_.transform(df, false);
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double k = axis == 0 ? kwave(ix) : axis == 1 ? kwave(iy) : kwave(iz);
          df[idx(ix, iy, iz)] *= std::complex<double>(0, k);
        }
    fft_.transform(df, true);
  }

  void trilinear(const std::array<std::vector<double>, 3>& u, double x,
                 double y, double z, double& ux, double& uy,
                 double& uz) const {
    const int N = p_.N;
    const double hh = h();
    auto grid = [&](double v) {
      double g = v / hh;
      g = std::fmod(g, N);
      if (g < 0) g += N;
      return g;
    };
    double gx = grid(x), gy = grid(y), gz = grid(z);
    int ix = static_cast<int>(std::floor(gx)) % N;
    int iy = static_cast<int>(std::floor(gy)) % N;
    int iz = static_cast<int>(std::floor(gz)) % N;
    double fx = gx - std::floor(gx), fy = gy - std::floor(gy),
           fz = gz - std::floor(gz);
    int ix2 = (ix + 1) % N, iy2 = (iy + 1) % N, iz2 = (iz + 1) % N;
    double out[3] = {0, 0, 0};
    for (int a = 0; a < 3; ++a) {
      auto& f = u[a];
      double v000 = f[idx(ix, iy, iz)], v100 = f[idx(ix2, iy, iz)];
      double v010 = f[idx(ix, iy2, iz)], v110 = f[idx(ix2, iy2, iz)];
      double v001 = f[idx(ix, iy, iz2)], v101 = f[idx(ix2, iy, iz2)];
      double v011 = f[idx(ix, iy2, iz2)], v111 = f[idx(ix2, iy2, iz2)];
      out[a] = (v000 * (1 - fx) + v100 * fx) * (1 - fy) * (1 - fz) +
               (v010 * (1 - fx) + v110 * fx) * fy * (1 - fz) +
               (v001 * (1 - fx) + v101 * fx) * (1 - fy) * fz +
               (v011 * (1 - fx) + v111 * fx) * fy * fz;
    }
    ux = out[0];
    uy = out[1];
    uz = out[2];
  }

  bool inObstacle(double x, double y, double z) const {
    if (!hasObstacle_) return false;
    double dx = x - obstacle_.cx, dy = y - obstacle_.cy, dz = z - obstacle_.cz;
    return dx * dx + dy * dy + dz * dz < obstacle_.radius * obstacle_.radius;
  }

  // Smooth penalisation mask: 1 deep inside the solid (d <= 0.8 r),
  // 0 outside the transition layer (d >= 1.15 r), smoothstep between.
  // A hard mask makes the wavefunction discontinuous at the surface;
  // the spectral steps then ring across the whole domain and the
  // pressure coupling amplifies the ringing (measured: exterior
  // max|u| of 21 against a free-flow 1.3 with a hard mask at the same
  // damping rate). The two-to-three-cell transition layer is the
  // standard remedy.
  double obstacleMask(double x, double y, double z) const {
    if (!hasObstacle_) return 0.0;
    double dx = x - obstacle_.cx, dy = y - obstacle_.cy, dz = z - obstacle_.cz;
    double d = std::sqrt(dx * dx + dy * dy + dz * dz);
    double r = obstacle_.radius;
    if (d <= 0.8 * r) return 1.0;
    if (d >= 1.15 * r) return 0.0;
    return smoothstep01((1.15 * r - d) / (0.35 * r));
  }

  void applyPenalization() {
    const int N = p_.N;
    const double hh = h();
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          double m = obstacleMask(ix * hh, iy * hh, iz * hh);
          if (m <= 0.0) continue;
          double f = std::exp(-obstacle_.dampRate * p_.dt * m);
          size_t id = idx(ix, iy, iz);
          psi_[0][id] *= f;
          psi_[1][id] *= f;
        }
  }

  void normalizeDensity() {
    const int N = p_.N;
    const double hh = h();
    for (int iz = 0; iz < N; ++iz)
      for (int iy = 0; iy < N; ++iy)
        for (int ix = 0; ix < N; ++ix) {
          if (obstacleMask(ix * hh, iy * hh, iz * hh) > 0.0) continue;
          size_t id = idx(ix, iy, iz);
          double rho = std::norm(psi_[0][id]) + std::norm(psi_[1][id]);
          if (rho > 1e-14) {
            double s = 1.0 / std::sqrt(rho);
            psi_[0][id] *= s;
            psi_[1][id] *= s;
          }
        }
  }

  SolverParams p_;
  FFT3D fft_;
  std::array<std::vector<std::complex<double>>, 2> psi_;
  std::vector<std::complex<double>> phase_;
  double t_ = 0.0;
  bool hasObstacle_ = false;
  SphereObstacle obstacle_{0, 0, 0, 0};
};

}  // namespace sfe
