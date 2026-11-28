// main.cpp -- CLI demos and benchmark for the Schrodinger-flow engine.
//
// Scenarios:
//   ring       single vortex ring: diagnostics table + Kelvin-Saffman check
//   benchmark  Schrodinger vs MAC Navier-Stokes baseline on the same ring
//   collision  two rings in head-on collision (the chosen demo)
//   hopf       Hopf-link initial state, short run
//   emitter    continuous ring emission (game-effect style demo)
//   obstacle   ring driven into a penalised sphere obstacle
//   snapshot   run the ring and export a snapshot (for the TT study)
//   smoke128   128^3 construction + two steps (resolution support check)
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

#include "baseline.hpp"
#include "schrodinger.hpp"
#include "track.hpp"

using namespace sfe;

namespace {

SolverParams canonicalParams(int n = 64) {
  SolverParams p;
  p.N = n;
  p.L = 1.0;
  p.hbarm = 0.05;
  p.dt = 5e-4;
  return p;
}

RingSpec canonicalRing(const SolverParams& p) {
  RingSpec r;
  r.cx = 0.5;
  r.cy = 0.5;
  r.cz = 0.5 + 0.5 / p.N;  // half-cell offset: core not on a grid edge
  r.R = 0.20;
  r.a = 0.05;
  r.fallStart = 0.24;
  r.fallEnd = 0.34;
  r.sign = +1;
  return r;
}

double rmsDivergence(const SchrodingerSolver& s,
                     const std::array<std::vector<double>, 3>& u) {
  std::vector<double> div;
  s.divergenceField(u, div);
  double acc = 0;
  for (double v : div) acc += v * v;
  return std::sqrt(acc / div.size());
}

double maxU(const std::array<std::vector<double>, 3>& u) {
  double m = 0;
  for (int a = 0; a < 3; ++a)
    for (double v : u[a]) m = std::max(m, std::fabs(v));
  return m;
}

int cmdRing() {
  auto p = canonicalParams();
  SchrodingerSolver s(p);
  RingSpec ring = canonicalRing(p);
  s.setRing(ring);
  const double ks = kelvinSaffmanSpeed(p.hbarm, ring.R, ring.a);
  std::printf("Schrodinger-flow vortex ring, N=%d, hbar/m=%.3f, dt=%g\n", p.N,
              p.hbarm, p.dt);
  std::printf("Kelvin-Saffman speed estimate: %.4f (ring sign %+d travels "
              "in -z for this construction)\n",
              ks, ring.sign);
  std::printf("%6s %8s %9s %9s %10s %10s\n", "t", "core_z", "Gamma", "speed",
              "max|div|", "rms|div|");
  std::array<std::vector<double>, 3> u;
  double bx = 0.5 + ring.R, bz = ring.cz, zPrev = ring.cz, tPrev = 0;
  auto report = [&](bool first) {
    s.velocityField(u);
    auto core = trackCore(s, u, bx, bz, 0.5);
    bx = core.x;
    bz = core.z;
    double speed = first ? 0 : (core.z - zPrev) / (s.time() - tPrev);
    zPrev = core.z;
    tPrev = s.time();
    std::printf("%6.3f %8.4f %9.4f %9.4f %10.4f %10.5f\n", s.time(), core.z,
                core.gamma, speed, s.maxAbsDivergenceOf(u), rmsDivergence(s, u));
    return core;
  };
  auto c0 = report(true);
  auto wall0 = std::chrono::steady_clock::now();
  TrackedCore cN = c0;
  for (int blk = 0; blk < 5; ++blk) {
    s.run(100);
    cN = report(false);
  }
  auto wall1 = std::chrono::steady_clock::now();
  double dz = cN.z - c0.z;
  std::printf("mean speed %.4f vs Kelvin-Saffman %.4f (ratio %.3f); "
              "Gamma %.4f -> %.4f (quantized %.4f)\n",
              dz / s.time(), ks, (dz / s.time()) / ks, c0.gamma, cN.gamma,
              2 * M_PI * p.hbarm);
  std::printf("wall time for 500 steps: %.1f s\n",
              std::chrono::duration<double>(wall1 - wall0).count());
  return s.hasNaN() ? 1 : 0;
}

int cmdBenchmark() {
  auto p = canonicalParams();
  RingSpec ring = canonicalRing(p);
  const double T = 0.25;
  const int stepsS = static_cast<int>(T / p.dt);

  SchrodingerSolver s(p);
  s.setRing(ring);

  BaselineNS b(p.N, p.L, 0.2);
  b.initFromField(
      [&](double x, double y, double z) { return ringVelocityAt(x, y, z, ring, p.hbarm); });
  // CFL-based baseline step.
  double umax = 0;
  for (int iz = 0; iz < p.N; ++iz)
    for (int iy = 0; iy < p.N; ++iy)
      for (int ix = 0; ix < p.N; ++ix) {
        Vec3 v = ringVelocityAt(ix * s.h(), iy * s.h(), iz * s.h(), ring, p.hbarm);
        umax = std::max({umax, std::fabs(v.x), std::fabs(v.y), std::fabs(v.z)});
      }
  int stepsB = static_cast<int>(std::ceil(T / (0.35 * s.h() / umax)));
  double dtB = T / stepsB;
  std::printf("Benchmark: same ring, same grid (N=%d), T=%.2f\n", p.N, T);
  std::printf("baseline: MAC NS, semi-Lagrangian + vorticity confinement "
              "(eps=0.2), dt=%.4f x %d steps\n",
              dtB, stepsB);
  std::printf("%6s %9s %9s %9s %9s %10s %10s\n", "t", "Gamma_S", "Gamma_B",
              "corez_S", "corez_B", "div_S", "div_B");

  std::array<std::vector<double>, 3> u;
  double bxS = 0.5 + ring.R, bzS = ring.cz;
  double bxB = 0.5 + ring.R, bzB = ring.cz;
  auto trackB = [&]() {
    TrackedCore best{bxB, bzB, 0};
    double ba = -1;
    for (double x = bxB - 0.05; x <= bxB + 0.05; x += b.h() / 2)
      for (double z = bzB - 0.05; z <= bzB + 0.05; z += b.h() / 2) {
        double g = b.loopCirculation(x, 0.5, z, 0.05);
        if (std::fabs(g) > ba) {
          ba = std::fabs(g);
          best = {x, z, g};
        }
      }
    bxB = best.x;
    bzB = best.z;
    return best;
  };
  auto row = [&](double t) {
    s.velocityField(u);
    auto cS = trackCore(s, u, bxS, bzS, 0.5);
    bxS = cS.x;
    bzS = cS.z;
    auto cB = trackB();
    std::printf("%6.3f %9.4f %9.4f %9.4f %9.4f %10.4f %10.2e\n", t, cS.gamma,
                cB.gamma, cS.z, cB.z, s.maxAbsDivergenceOf(u),
                b.maxAbsDivergence());
    return std::pair<double, double>(cS.gamma, cB.gamma);
  };
  auto g0 = row(0.0);
  std::pair<double, double> gN = g0;
  int per = stepsS / 5, perB = stepsB / 5;
  for (int blk = 1; blk <= 5; ++blk) {
    s.run(per);
    b.run(perB, dtB);
    gN = row(blk * T / 5);
  }
  std::printf("circulation retention: Schrodinger %.3f (%.4f -> %.4f), "
              "baseline %.3f (%.4f -> %.4f)\n",
              gN.first / g0.first, g0.first, gN.first, gN.second / g0.second,
              g0.second, gN.second);
  return (s.hasNaN() || b.hasNaN()) ? 1 : 0;
}

int windingSummary(const SchrodingerSolver& s, const char* tag) {
  auto w = s.plaquetteWindings(0, 0, s.N() / 2);
  int cnt = 0, sum = 0, absSum = 0;
  for (int v : w) {
    if (v != 0) {
      ++cnt;
      sum += v;
      absSum += std::abs(v);
    }
  }
  std::printf("%s: vortex plaquettes=%d, signed sum=%+d, total |winding|=%d\n",
              tag, cnt, sum, absSum);
  return absSum;
}

int cmdCollision() {
  auto p = canonicalParams();
  p.dt = 1e-3;
  SchrodingerSolver s(p);
  RingSpec a = canonicalRing(p), b = canonicalRing(p);
  a.cz = 0.41;
  a.sign = -1;  // travels +z
  b.cz = 0.59;
  b.sign = +1;  // travels -z
  s.composeRings({a, b});
  std::printf("Head-on collision of two rings (dt=%g)\n", p.dt);
  int before = windingSummary(s, "before");
  s.run(300);
  int after = windingSummary(s, "after ");
  std::array<std::vector<double>, 3> u;
  s.velocityField(u);
  std::printf("t=%.2f, max|div u|=%.4f, kinetic energy=%.5f, NaN=%s\n",
              s.time(), s.maxAbsDivergenceOf(u), s.kineticEnergy(u),
              s.hasNaN() ? "YES" : "no");
  std::printf("total |winding| before=%d after=%d\n", before, after);
  return s.hasNaN() ? 1 : 0;
}

static int windingSummaryPlane(const SchrodingerSolver& s, const char* tag,
                               int comp, int axis, int plane) {
  auto w = s.plaquetteWindings(comp, axis, plane);
  int cnt = 0, sum = 0, absSum = 0;
  for (int v : w) {
    if (v != 0) {
      ++cnt;
      sum += v;
      absSum += std::abs(v);
    }
  }
  std::printf("%s: vortex plaquettes=%d, signed sum=%+d, total |winding|=%d\n",
              tag, cnt, sum, absSum);
  return absSum;
}

int cmdHopf() {
  auto p = canonicalParams();
  SchrodingerSolver s(p);
  // Centre offset by half a cell in x/y so the link's axis line passes
  // through plaquette centres; centred exactly on a grid node, the
  // core amplitude vanishes at the node and the winding detector's
  // amplitude mask (correctly) refuses to call it.
  s.setHopfLink(0.5 + 0.5 / p.N, 0.5 + 0.5 / p.N, 0.5, 0.16);
  std::printf("Hopf-link initial state\n");
  // Link evidence: component 0 vanishes on the axis line (one winding
  // where it pierces the z = N/2 plane); component 1 vanishes on a
  // ring in the z = centre plane, which pierces the x = N/2 plane
  // twice with opposite signs (total |winding| 2, signed sum 0).
  windingSummaryPlane(s, "axis line (z=N/2 plane, comp 0), before", 0, 2,
                      p.N / 2);
  windingSummaryPlane(s, "ring      (x=N/2 plane, comp 1), before", 1, 0,
                      p.N / 2);
  s.run(60);
  windingSummaryPlane(s, "axis line (z=N/2 plane, comp 0), after ", 0, 2,
                      p.N / 2);
  std::array<std::vector<double>, 3> u;
  s.velocityField(u);
  std::printf("t=%.3f, max|div u|=%.4f, NaN=%s\n", s.time(),
              s.maxAbsDivergenceOf(u), s.hasNaN() ? "YES" : "no");
  return s.hasNaN() ? 1 : 0;
}

int cmdEmitter() {
  auto p = canonicalParams();
  p.dt = 1e-3;
  SchrodingerSolver s(p);
  s.resetBackground();
  RingSpec e;
  e.cx = 0.5;
  e.cy = 0.5;
  e.cz = 0.32;
  e.R = 0.08;
  e.a = 0.03;
  e.fallStart = 0.12;
  e.fallEnd = 0.20;
  e.sign = -1;  // travels +z, away from the emitter plane
  std::printf("Emitter: ring injected every 40 steps at z=%.2f\n", e.cz);
  for (int blk = 0; blk < 5; ++blk) {
    s.injectRing(e, 0.5);
    s.run(40);
    std::printf("  t=%.2f: ", s.time());
    windingSummary(s, "plane x=N/2");
  }
  std::printf("NaN=%s\n", s.hasNaN() ? "YES" : "no");
  return s.hasNaN() ? 1 : 0;
}

int cmdObstacle() {
  auto p = canonicalParams();
  SchrodingerSolver s(p);
  RingSpec ring = canonicalRing(p);
  s.setRing(ring);
  SphereObstacle o;
  o.cx = 0.5;
  o.cy = 0.5;
  o.cz = 0.30;
  o.radius = 0.085;
  s.setObstacle(o);
  std::printf("Ring vs penalised sphere at z=%.2f, r=%.3f (damp rate %.0f)\n",
              o.cz, o.radius, o.dampRate);
  s.run(240);
  std::array<std::vector<double>, 3> u;
  s.velocityField(u);
  // Penalisation quality is measured by what the solid excludes: the
  // wavefunction density rho = |psi|^2 (1 in free flow) and the
  // momentum density rho|u| inside, against the exterior flow.
  double inMax = 0, outMax = 0, rhoIn = 0, rhoMean = 0, momIn = 0,
         momLayer = 0;
  int nIn = 0;
  const double hh = s.h();
  for (int iz = 0; iz < p.N; ++iz)
    for (int iy = 0; iy < p.N; ++iy)
      for (int ix = 0; ix < p.N; ++ix) {
        size_t id = s.idx(ix, iy, iz);
        double m = std::sqrt(u[0][id] * u[0][id] + u[1][id] * u[1][id] +
                             u[2][id] * u[2][id]);
        double rho = std::norm(s.psi(0)[id]) + std::norm(s.psi(1)[id]);
        double dx = ix * hh - o.cx, dy = iy * hh - o.cy, dz = iz * hh - o.cz;
        double d = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (d < o.radius * 0.8) {
          inMax = std::max(inMax, m);
          rhoIn = std::max(rhoIn, rho);
          rhoMean += rho;
          ++nIn;
          momIn = std::max(momIn, rho * m);
        } else if (d < o.radius * 1.15) {
          // The penalisation transition layer (mask between 0 and 1):
          // rho passes through ~0.01 there, so the reconstructed u
          // itself is not a meaningful field; the momentum rho|u| is.
          momLayer = std::max(momLayer, rho * m);
        } else {
          outMax = std::max(outMax, m);
        }
      }
  std::printf(
      "t=%.2f: inside (0.8r): max rho=%.4f, mean rho=%.4f, max rho|u|=%.4f, "
      "max|u|=%.4f | layer (0.8-1.15r) max rho|u|=%.4f | exterior max|u|="
      "%.4f, NaN=%s\n",
      s.time(), rhoIn, rhoMean / nIn, momIn, inMax, momLayer, outMax,
      s.hasNaN() ? "YES" : "no");
  return s.hasNaN() ? 1 : 0;
}

int cmdSnapshot(const std::string& path) {
  // Snapshot of the collision run (the state the tensor-train codec
  // study in tools/tt_codec.py is measured on).
  auto p = canonicalParams();
  p.dt = 1e-3;
  SchrodingerSolver s(p);
  RingSpec a = canonicalRing(p);
  a.cz = 0.41;
  a.sign = -1;
  RingSpec b = canonicalRing(p);
  b.cz = 0.59;
  b.sign = +1;
  s.composeRings({a, b});
  s.run(100);
  if (!s.saveSnapshot(path)) {
    std::fprintf(stderr, "failed to write snapshot\n");
    return 1;
  }
  std::printf("snapshot written: %s.bin / %s.json, hash=%016llx, t=%.3f\n",
              path.c_str(), path.c_str(),
              (unsigned long long)s.snapshotHash(), s.time());
  return 0;
}

int cmdSmoke128() {
  SolverParams p = canonicalParams(128);
  SchrodingerSolver s(p);
  RingSpec ring = canonicalRing(p);
  auto wall0 = std::chrono::steady_clock::now();
  s.setRing(ring);
  s.run(2);
  auto wall1 = std::chrono::steady_clock::now();
  std::printf("128^3: constructed, 2 steps in %.1f s, hash=%016llx, NaN=%s\n",
              std::chrono::duration<double>(wall1 - wall0).count(),
              (unsigned long long)s.snapshotHash(), s.hasNaN() ? "YES" : "no");
  return s.hasNaN() ? 1 : 0;
}

}  // namespace

int main(int argc, char** argv) {
  std::string cmd = argc > 1 ? argv[1] : "ring";
  if (cmd == "ring") return cmdRing();
  if (cmd == "benchmark") return cmdBenchmark();
  if (cmd == "collision") return cmdCollision();
  if (cmd == "hopf") return cmdHopf();
  if (cmd == "emitter") return cmdEmitter();
  if (cmd == "obstacle") return cmdObstacle();
  if (cmd == "snapshot")
    return cmdSnapshot(argc > 2 ? argv[2] : "snapshot");
  if (cmd == "smoke128") return cmdSmoke128();
  std::fprintf(stderr, "unknown scenario: %s\n", cmd.c_str());
  return 2;
}
