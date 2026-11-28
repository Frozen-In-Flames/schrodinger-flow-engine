// baseline.hpp -- Classical baseline solver used only for comparison.
//
// MAC-grid incompressible Navier-Stokes on the same periodic box and the
// same analytic vortex-ring initial condition as the Schrodinger solver:
//   * semi-Lagrangian advection (RK2 backtrace, trilinear sampling),
//   * vorticity confinement (Featherstone et al.) with strength eps,
//   * pressure projection: the discrete MAC Poisson equation is solved
//     directly in Fourier space (its eigenvalues are known in closed
//     form), so the projection itself is exact for the discrete operator
//     and deterministic -- the baseline is deliberately not handicapped
//     by an under-converged iterative solve. Its circulation decay is
//     therefore attributable to the advection scheme's numerical
//     diffusion, which is the effect under study.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <vector>

#include "fft3d.hpp"
#include "ringfield.hpp"

namespace sfe {

class BaselineNS {
 public:
  BaselineNS(int n, double L, double confinementEps = 0.2)
      : N_(n), L_(L), eps_(confinementEps), fft_(n) {
    size_t total = static_cast<size_t>(n) * n * n;
    for (int a = 0; a < 3; ++a) vel_[a].assign(total, 0.0);
  }

  int N() const { return N_; }
  double h() const { return L_ / N_; }

  size_t idx(int ix, int iy, int iz) const {
    auto w = [&](int i) { return ((i % N_) + N_) % N_; };
    return (static_cast<size_t>(w(iz)) * N_ + w(iy)) * N_ + w(ix);
  }

  // Face positions: component 0 (u) lives at (i*h, (j+.5)*h, (k+.5)*h),
  // component 1 (v) at ((i+.5)*h, j*h, (k+.5)*h), component 2 (w) at
  // ((i+.5)*h, (j+.5)*h, k*h), indices periodic.
  void initFromField(const std::function<Vec3(double, double, double)>& f) {
    const double hh = h();
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          Vec3 a = f(ix * hh, (iy + 0.5) * hh, (iz + 0.5) * hh);
          Vec3 b = f((ix + 0.5) * hh, iy * hh, (iz + 0.5) * hh);
          Vec3 c = f((ix + 0.5) * hh, (iy + 0.5) * hh, iz * hh);
          vel_[0][id] = a.x;
          vel_[1][id] = b.y;
          vel_[2][id] = c.z;
        }
  }

  // Sample one staggered component at an arbitrary point (trilinear).
  double sampleComp(int comp, double x, double y, double z) const {
    const double hh = h();
    double off[3] = {0, 0, 0};
    off[comp] = -0.5;  // shift so the component's grid is cell-centred
    double gx = x / hh + off[0], gy = y / hh + off[1], gz = z / hh + off[2];
    auto base = [&](double g, int& i0, double& fr) {
      double fl = std::floor(g);
      i0 = static_cast<int>(fl);
      fr = g - fl;
    };
    int ix, iy, iz;
    double fx, fy, fz;
    base(gx, ix, fx);
    base(gy, iy, fy);
    base(gz, iz, fz);
    const auto& f = vel_[comp];
    auto V = [&](int a, int b, int c) { return f[idx(ix + a, iy + b, iz + c)]; };
    double v000 = V(0, 0, 0), v100 = V(1, 0, 0), v010 = V(0, 1, 0),
           v110 = V(1, 1, 0), v001 = V(0, 0, 1), v101 = V(1, 0, 1),
           v011 = V(0, 1, 1), v111 = V(1, 1, 1);
    return (v000 * (1 - fx) + v100 * fx) * (1 - fy) * (1 - fz) +
           (v010 * (1 - fx) + v110 * fx) * fy * (1 - fz) +
           (v001 * (1 - fx) + v101 * fx) * (1 - fy) * fz +
           (v011 * (1 - fx) + v111 * fx) * fy * fz;
  }

  Vec3 sampleVelocity(double x, double y, double z) const {
    return {sampleComp(0, x, y, z), sampleComp(1, x, y, z),
            sampleComp(2, x, y, z)};
  }

  void step(double dt) {
    applyConfinement(dt);
    advect(dt);
    project();
  }

  void run(int steps, double dt) {
    for (int i = 0; i < steps; ++i) step(dt);
  }

  // Circulation around a square loop in the x-z plane (y = cy) centred at
  // (cx, cz); same geometry and segment count as the Schrodinger
  // diagnostic, sampled from this solver's own velocity field.
  double loopCirculation(double cx, double cy, double cz, double half) const {
    const int M = 64;
    double gamma = 0;
    const double xs[4] = {-1, 1, 1, -1}, zs[4] = {-1, -1, 1, 1};
    const double xe[4] = {1, 1, -1, -1}, ze[4] = {-1, 1, 1, -1};
    for (int s = 0; s < 4; ++s)
      for (int i = 0; i < M; ++i) {
        double t0 = static_cast<double>(i) / M, t1 = static_cast<double>(i + 1) / M;
        double x0 = cx + half * (xs[s] + (xe[s] - xs[s]) * t0);
        double z0 = cz + half * (zs[s] + (ze[s] - zs[s]) * t0);
        double x1 = cx + half * (xs[s] + (xe[s] - xs[s]) * t1);
        double z1 = cz + half * (zs[s] + (ze[s] - zs[s]) * t1);
        Vec3 v = sampleVelocity((x0 + x1) / 2, cy, (z0 + z1) / 2);
        gamma += v.x * (x1 - x0) + v.z * (z1 - z0);
      }
    return gamma;
  }

  // Vorticity at cell centres (from face differences).
  void vorticityCenters(std::array<std::vector<double>, 3>& w) const {
    const double hh = h();
    size_t total = static_cast<size_t>(N_) * N_ * N_;
    for (int a = 0; a < 3; ++a) w[a].assign(total, 0.0);
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          // Centre (i+.5, j+.5, k+.5): differences of the staggered faces.
          double dwdy = (vel_[2][idx(ix, iy + 1, iz)] - vel_[2][id]) / hh;
          double dvdz = (vel_[1][idx(ix, iy, iz + 1)] - vel_[1][id]) / hh;
          double dudz = (vel_[0][idx(ix, iy, iz + 1)] - vel_[0][id]) / hh;
          double dwdx = (vel_[2][idx(ix + 1, iy, iz)] - vel_[2][id]) / hh;
          double dvdx = (vel_[1][idx(ix + 1, iy, iz)] - vel_[1][id]) / hh;
          double dudy = (vel_[0][idx(ix, iy + 1, iz)] - vel_[0][id]) / hh;
          w[0][id] = dwdy - dvdz;
          w[1][id] = dudz - dwdx;
          w[2][id] = dvdx - dudy;
        }
  }

  double vorticityCentroidZ(double zlo, double zhi) const {
    std::array<std::vector<double>, 3> w;
    vorticityCenters(w);
    const double hh = h();
    double num = 0, den = 0;
    for (int iz = 0; iz < N_; ++iz) {
      double z = (iz + 0.5) * hh;
      if (z < zlo || z >= zhi) continue;
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          double m = std::sqrt(w[0][id] * w[0][id] + w[1][id] * w[1][id] +
                               w[2][id] * w[2][id]);
          num += m * z;
          den += m;
        }
    }
    return den > 0 ? num / den : 0.0;
  }

  double maxAbsDivergence() const {
    const double hh = h();
    double m = 0;
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          double div = (vel_[0][idx(ix + 1, iy, iz)] - vel_[0][id] +
                        vel_[1][idx(ix, iy + 1, iz)] - vel_[1][id] +
                        vel_[2][idx(ix, iy, iz + 1)] - vel_[2][id]) /
                       hh;
          m = std::max(m, std::fabs(div));
        }
    return m;
  }

  bool hasNaN() const {
    for (int a = 0; a < 3; ++a)
      for (double v : vel_[a])
        if (!std::isfinite(v)) return true;
    return false;
  }

 private:
  void applyConfinement(double dt) {
    if (eps_ == 0) return;
    std::array<std::vector<double>, 3> w;
    vorticityCenters(w);
    const double hh = h();
    size_t total = static_cast<size_t>(N_) * N_ * N_;
    std::vector<double> mag(total);
    for (size_t i = 0; i < total; ++i)
      mag[i] = std::sqrt(w[0][i] * w[0][i] + w[1][i] * w[1][i] + w[2][i] * w[2][i]);
    // Force at centres: f = eps * (grad|w| / |grad|w||) x w.
    std::array<std::vector<double>, 3> force;
    for (int a = 0; a < 3; ++a) force[a].assign(total, 0.0);
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          double gx = (mag[idx(ix + 1, iy, iz)] - mag[idx(ix - 1, iy, iz)]) / (2 * hh);
          double gy = (mag[idx(ix, iy + 1, iz)] - mag[idx(ix, iy - 1, iz)]) / (2 * hh);
          double gz = (mag[idx(ix, iy, iz + 1)] - mag[idx(ix, iy, iz - 1)]) / (2 * hh);
          double gl = std::sqrt(gx * gx + gy * gy + gz * gz);
          if (gl < 1e-12) continue;
          double nx = gx / gl, ny = gy / gl, nz = gz / gl;
          force[0][id] = eps_ * (ny * w[2][id] - nz * w[1][id]);
          force[1][id] = eps_ * (nz * w[0][id] - nx * w[2][id]);
          force[2][id] = eps_ * (nx * w[1][id] - ny * w[0][id]);
        }
    // Add centre forces to faces (average of the two adjacent centres).
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          vel_[0][id] += dt * 0.5 * (force[0][idx(ix - 1, iy, iz)] + force[0][id]);
          vel_[1][id] += dt * 0.5 * (force[1][idx(ix, iy - 1, iz)] + force[1][id]);
          vel_[2][id] += dt * 0.5 * (force[2][idx(ix, iy, iz - 1)] + force[2][id]);
        }
  }

  void advect(double dt) {
    const double hh = h();
    std::array<std::vector<double>, 3> old = vel_;
    auto sampleOld = [&](int comp, double x, double y, double z) {
      // Temporarily swap in the old field for sampling.
      return sampleCompFrom(old[comp], comp, x, y, z);
    };
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          double pos[3][3] = {{ix * hh, (iy + 0.5) * hh, (iz + 0.5) * hh},
                              {(ix + 0.5) * hh, iy * hh, (iz + 0.5) * hh},
                              {(ix + 0.5) * hh, (iy + 0.5) * hh, iz * hh}};
          for (int c = 0; c < 3; ++c) {
            double px = pos[c][0], py = pos[c][1], pz = pos[c][2];
            Vec3 v1 = sampleVelocityFrom(old, px, py, pz);
            double mx = px - 0.5 * dt * v1.x, my = py - 0.5 * dt * v1.y,
                   mz = pz - 0.5 * dt * v1.z;
            Vec3 v2 = sampleVelocityFrom(old, mx, my, mz);
            double bx = px - dt * v2.x, by = py - dt * v2.y, bz = pz - dt * v2.z;
            vel_[c][id] = sampleOld(c, bx, by, bz);
          }
        }
  }

  double sampleCompFrom(const std::vector<double>& f, int comp, double x,
                        double y, double z) const {
    const double hh = h();
    double off[3] = {0, 0, 0};
    off[comp] = -0.5;
    double gx = x / hh + off[0], gy = y / hh + off[1], gz = z / hh + off[2];
    int ix, iy, iz;
    double fx, fy, fz;
    auto base = [&](double g, int& i0, double& fr) {
      double fl = std::floor(g);
      i0 = static_cast<int>(fl);
      fr = g - fl;
    };
    base(gx, ix, fx);
    base(gy, iy, fy);
    base(gz, iz, fz);
    auto V = [&](int a, int b, int c) { return f[idx(ix + a, iy + b, iz + c)]; };
    double v000 = V(0, 0, 0), v100 = V(1, 0, 0), v010 = V(0, 1, 0),
           v110 = V(1, 1, 0), v001 = V(0, 0, 1), v101 = V(1, 0, 1),
           v011 = V(0, 1, 1), v111 = V(1, 1, 1);
    return (v000 * (1 - fx) + v100 * fx) * (1 - fy) * (1 - fz) +
           (v010 * (1 - fx) + v110 * fx) * fy * (1 - fz) +
           (v001 * (1 - fx) + v101 * fx) * (1 - fy) * fz +
           (v011 * (1 - fx) + v111 * fx) * fy * fz;
  }

  Vec3 sampleVelocityFrom(const std::array<std::vector<double>, 3>& vel,
                          double x, double y, double z) const {
    return {sampleCompFrom(vel[0], 0, x, y, z),
            sampleCompFrom(vel[1], 1, x, y, z),
            sampleCompFrom(vel[2], 2, x, y, z)};
  }

  void project() {
    const double hh = h();
    size_t total = static_cast<size_t>(N_) * N_ * N_;
    std::vector<std::complex<double>> div(total);
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          div[id] = {(vel_[0][idx(ix + 1, iy, iz)] - vel_[0][id] +
                      vel_[1][idx(ix, iy + 1, iz)] - vel_[1][id] +
                      vel_[2][idx(ix, iy, iz + 1)] - vel_[2][id]) /
                         hh,
                     0.0};
        }
    fft_.transform(div, false);
    // Eigenvalues of the discrete MAC Laplacian (periodic).
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          auto lam = [&](int i) {
            return 2.0 * std::cos(2.0 * M_PI * i / N_) - 2.0;
          };
          double L = (lam(ix) + lam(iy) + lam(iz)) / (hh * hh);
          size_t id = idx(ix, iy, iz);
          div[id] = L != 0 ? div[id] / L : std::complex<double>(0, 0);
        }
    fft_.transform(div, true);
    // u -= grad(phi), phi at centres.
    for (int iz = 0; iz < N_; ++iz)
      for (int iy = 0; iy < N_; ++iy)
        for (int ix = 0; ix < N_; ++ix) {
          size_t id = idx(ix, iy, iz);
          vel_[0][id] -= (div[id].real() - div[idx(ix - 1, iy, iz)].real()) / hh;
          vel_[1][id] -= (div[id].real() - div[idx(ix, iy - 1, iz)].real()) / hh;
          vel_[2][id] -= (div[id].real() - div[idx(ix, iy, iz - 1)].real()) / hh;
        }
  }

  int N_;
  double L_;
  double eps_;
  FFT3D fft_;
  std::array<std::vector<double>, 3> vel_;
};

}  // namespace sfe
