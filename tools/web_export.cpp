// web_export.cpp -- time-series exporter for the web demo (copy-only tool).
//
// Runs the Schrodinger solver and the MAC Navier-Stokes baseline on the
// same initial conditions and records, per scenario:
//   * per-step telemetry (step, time, tracked circulation, max |div u|,
//     and for Schrodinger the total |plaquette winding|),
//   * per-frame vorticity-magnitude volumes |curl u|, quantized to uint8
//     with ONE scale shared by both solvers in the scenario,
//   * per-frame vortex-core points for Schrodinger only, from plaquette
//     windings of both wavefunction components on every coordinate plane
//     (the baseline has no equivalent diagnostic; it ships slices only).
// Output: <outdir>/<scenario>/manifest.json, sfe_volume.bin,
// baseline_volume.bin, sfe_cores.json, plus <outdir>/manifest.json.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "baseline.hpp"
#include "schrodinger.hpp"
#include "track.hpp"

using namespace sfe;

namespace {

constexpr int kN = 32;
constexpr double kHbarm = 0.05;

std::string fmt(double v, int prec = 6) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.*g", prec, v);
  return buf;
}

void writeFile(const std::string& path, const std::string& data) {
  FILE* f = std::fopen(path.c_str(), "wb");
  std::fwrite(data.data(), 1, data.size(), f);
  std::fclose(f);
}

template <typename T>
std::string jsonArray(const std::vector<T>& v, int prec = 6) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) {
    if (i) s += ",";
    s += fmt(static_cast<double>(v[i]), prec);
  }
  return s + "]";
}

// ---- vortex core points from plaquette windings (Schrodinger only) -------
// Returns points in half-cell integer units: [2x, 2y, 2z, sign], deduplicated
// by grid cell across components and plane orientations. Component choice
// follows the engine's own diagnostic convention: the CLI and tests read
// vortices from component 0 (component 1's phase develops free windings
// away from cores as the state evolves); the Hopf link is the exception,
// whose two linked rings live one in each component by construction.
std::vector<std::array<int, 4>> corePoints(const SchrodingerSolver& s,
                                           const std::vector<int>& comps,
                                           const std::vector<float>& omega,
                                           float omMax) {
  // A raw plaquette winding (engine default amplitude gate 0.02) is kept
  // as a core point if EITHER the winding sits where the component
  // carrying the phase has non-negligible amplitude (all four corners
  // >= 0.15: the winding survives the strict gate) OR the cell carries
  // at least 10% of the frame's maximum vorticity magnitude. Measured
  // on the ring (43 core cells): the strict gate alone gives 43 / 0 /
  // 43 at t = 0 / 0.125 / 0.25 (the core fattens during relaxation and
  // its corner amplitudes dip); the vorticity clause alone gives
  // 43 / 53 / 20 (the sharpened core's peak outruns the rest of the
  // ring); the union is stable, and it rejects the windings that
  // nucleate across the near-zero-amplitude far shell (364 raw points
  // by t = 0.25, in cells with neither amplitude nor vorticity).
  const int N = s.N();
  std::map<std::tuple<int, int, int>, int> cells;
  for (int comp : comps)
    for (int axis = 0; axis < 3; ++axis)
      for (int plane = 0; plane < N; ++plane) {
        auto w = s.plaquetteWindings(comp, axis, plane);
        auto wAmp = s.plaquetteWindings(comp, axis, plane, 0.15);
        for (int b = 0; b < N; ++b)
          for (int a = 0; a < N; ++a) {
            int v = w[static_cast<size_t>(b) * N + a];
            if (v == 0) continue;
            int cell[3];
            if (axis == 0) { cell[0] = plane; cell[1] = a; cell[2] = b; }
            if (axis == 1) { cell[0] = a; cell[1] = plane; cell[2] = b; }
            if (axis == 2) { cell[0] = a; cell[1] = b; cell[2] = plane; }
            bool strongAmp = wAmp[static_cast<size_t>(b) * N + a] != 0;
            bool strongOm = omMax > 0 &&
                omega[s.idx(cell[0], cell[1], cell[2])] >= 0.10f * omMax;
            if (!strongAmp && !strongOm) continue;
            // Plaquette centre in half-cell units per axis.
            int c[3];
            if (axis == 0) { c[0] = 2 * plane;     c[1] = 2 * a + 1; c[2] = 2 * b + 1; }
            if (axis == 1) { c[0] = 2 * a + 1;     c[1] = 2 * plane; c[2] = 2 * b + 1; }
            if (axis == 2) { c[0] = 2 * a + 1;     c[1] = 2 * b + 1; c[2] = 2 * plane; }
            auto key = std::make_tuple(c[0] / 2, c[1] / 2, c[2] / 2);
            if (!cells.count(key)) cells[key] = v > 0 ? 1 : -1;
          }
      }
  std::vector<std::array<int, 4>> out;
  for (auto& [key, sign] : cells) {
    auto [ix, iy, iz] = key;
    out.push_back({2 * ix + 1, 2 * iy + 1, 2 * iz + 1, sign});
  }
  return out;
}

std::string coresJson(const std::vector<std::vector<std::array<int, 4>>>& frames) {
  std::string s = "{\"frames\":[";
  for (size_t f = 0; f < frames.size(); ++f) {
    if (f) s += ",";
    s += "[";
    for (size_t i = 0; i < frames[f].size(); ++i) {
      if (i) s += ",";
      auto& p = frames[f][i];
      s += "[" + std::to_string(p[0]) + "," + std::to_string(p[1]) + "," +
           std::to_string(p[2]) + "," + std::to_string(p[3]) + "]";
    }
    s += "]";
  }
  return s + "]}";
}

// Total |winding| on the scenario's diagnostic planes (same planes the CLI
// uses): mode 0 -> comp 0, x = N/2 plane; mode 1 (hopf) -> comp 0 z-plane
// plus comp 1 x-plane.
int totalWinding(const SchrodingerSolver& s, int mode) {
  auto sum = [&](int comp, int axis, int plane) {
    auto w = s.plaquetteWindings(comp, axis, plane);
    int t = 0;
    for (int v : w) t += std::abs(v);
    return t;
  };
  if (mode == 1) return sum(0, 2, s.N() / 2) + sum(1, 0, s.N() / 2);
  return sum(0, 0, s.N() / 2);
}

struct Telemetry {
  std::vector<int> step;
  std::vector<double> time, gamma, div, winding;
};

struct FrameSet {
  std::vector<std::vector<float>> vol;  // |omega| per frame, N^3 each
  std::vector<double> gamma, div;       // per frame
};

std::vector<float> sfeOmega(const SchrodingerSolver& s) {
  std::array<std::vector<double>, 3> u, w;
  s.velocityField(u);
  s.vorticityField(u, w);
  std::vector<float> out(u[0].size());
  for (size_t i = 0; i < out.size(); ++i)
    out[i] = static_cast<float>(std::sqrt(w[0][i] * w[0][i] + w[1][i] * w[1][i] +
                                          w[2][i] * w[2][i]));
  return out;
}

std::vector<float> baseOmega(const BaselineNS& b) {
  std::array<std::vector<double>, 3> w;
  b.vorticityCenters(w);
  std::vector<float> out(w[0].size());
  for (size_t i = 0; i < out.size(); ++i)
    out[i] = static_cast<float>(std::sqrt(w[0][i] * w[0][i] + w[1][i] * w[1][i] +
                                          w[2][i] * w[2][i]));
  return out;
}

// Baseline core tracker: window scan with loopCirculation, as in the CLI
// benchmark (there is no track.hpp equivalent for the baseline).
TrackedCore trackBaseline(const BaselineNS& b, double prevX, double prevZ) {
  TrackedCore best{prevX, prevZ, 0};
  double ba = -1;
  for (double x = prevX - 0.05; x <= prevX + 0.05; x += b.h() / 2)
    for (double z = prevZ - 0.05; z <= prevZ + 0.05; z += b.h() / 2) {
      double g = b.loopCirculation(x, 0.5, z, 0.05);
      if (std::fabs(g) > ba) {
        ba = std::fabs(g);
        best = {x, z, g};
      }
    }
  return best;
}

RingSpec canonicalRing(const SolverParams& p) {
  RingSpec r;
  r.cx = 0.5;
  r.cy = 0.5;
  r.cz = 0.5 + 0.5 / p.N;
  r.R = 0.20;
  r.a = 0.05;
  r.fallStart = 0.24;
  r.fallEnd = 0.34;
  r.sign = +1;
  return r;
}

struct ScenarioSpec {
  std::string name, title;
  double sfeDt;
  int sfeSteps, frameEvery;
  int windingMode = 0;
  bool hasBaseline = true;
  std::string circulationDefinition;
  std::vector<int> coreComps{0};
};

// seeds: initial core positions (x = cx + R) for one or two rings.
struct RunOut {
  Telemetry sfeTel, baseTel;
  FrameSet sfeFrames, baseFrames;
  std::vector<std::vector<std::array<int, 4>>> cores;
  std::vector<double> frameTimes;
  double baseDt = 0;
  int baseSteps = 0;
};

RunOut runScenario(const ScenarioSpec& sc,
                   const std::vector<RingSpec>& rings, bool hopf) {
  RunOut out;
  SolverParams p;
  p.N = kN;
  p.L = 1.0;
  p.hbarm = kHbarm;
  p.dt = sc.sfeDt;

  // ---- Schrodinger ----
  SchrodingerSolver s(p);
  std::vector<double> seedX, seedZ;
  if (hopf) {
    s.setHopfLink(0.5 + 0.5 / p.N, 0.5 + 0.5 / p.N, 0.5, 0.16);
  } else if (rings.size() == 1) {
    s.setRing(rings[0]);
    seedX = {rings[0].cx + rings[0].R};
    seedZ = {rings[0].cz};
  } else {
    s.composeRings(rings);
    for (auto& r : rings) {
      seedX.push_back(r.cx + r.R);
      seedZ.push_back(r.cz);
    }
  }
  auto trackSfe = [&](const std::array<std::vector<double>, 3>& u) {
    if (seedX.empty()) return 0.0;
    double acc = 0;
    for (size_t i = 0; i < seedX.size(); ++i) {
      auto c = trackCore(s, u, seedX[i], seedZ[i], 0.5);
      seedX[i] = c.x;
      seedZ[i] = c.z;
      acc += std::fabs(c.gamma);
    }
    return acc / seedX.size();
  };
  {
    std::array<std::vector<double>, 3> u;
    s.velocityField(u);
    double g = trackSfe(u);
    out.sfeTel.step.push_back(0);
    out.sfeTel.time.push_back(0.0);
    out.sfeTel.gamma.push_back(g);
    out.sfeTel.div.push_back(s.maxAbsDivergenceOf(u));
    out.sfeTel.winding.push_back(totalWinding(s, sc.windingMode));
    {
      auto om = sfeOmega(s);
      float omMax = *std::max_element(om.begin(), om.end());
      out.cores.push_back(corePoints(s, sc.coreComps, om, omMax));
      out.sfeFrames.vol.push_back(std::move(om));
    }
    out.sfeFrames.gamma.push_back(g);
    out.sfeFrames.div.push_back(out.sfeTel.div.back());
    out.frameTimes.push_back(0.0);
    for (int step = 1; step <= sc.sfeSteps; ++step) {
      s.step();
      s.velocityField(u);
      double gg = trackSfe(u);
      out.sfeTel.step.push_back(step);
      out.sfeTel.time.push_back(s.time());
      out.sfeTel.gamma.push_back(gg);
      out.sfeTel.div.push_back(s.maxAbsDivergenceOf(u));
      out.sfeTel.winding.push_back(totalWinding(s, sc.windingMode));
      if (step % sc.frameEvery == 0) {
        auto om = sfeOmega(s);
        float omMax = *std::max_element(om.begin(), om.end());
        out.cores.push_back(corePoints(s, sc.coreComps, om, omMax));
        out.sfeFrames.vol.push_back(std::move(om));
        out.sfeFrames.gamma.push_back(gg);
        out.sfeFrames.div.push_back(out.sfeTel.div.back());
        out.frameTimes.push_back(s.time());
      }
    }
  }
  std::printf("  sfe done: %zu frames, gamma %.4f -> %.4f\n",
              out.sfeFrames.vol.size(), out.sfeTel.gamma.front(),
              out.sfeTel.gamma.back());

  // ---- Baseline ----
  if (sc.hasBaseline) {
    BaselineNS b(kN, 1.0, 0.2);
    if (rings.size() == 1) {
      b.initFromField([&](double x, double y, double z) {
        return ringVelocityAt(x, y, z, rings[0], kHbarm);
      });
    } else {
      b.initFromField([&](double x, double y, double z) {
        Vec3 v{0, 0, 0};
        for (auto& r : rings) {
          Vec3 w = ringVelocityAt(x, y, z, r, kHbarm);
          v.x += w.x;
          v.y += w.y;
          v.z += w.z;
        }
        return v;
      });
    }
    double frameInterval = sc.sfeDt * sc.frameEvery;
    out.baseDt = frameInterval / 2;
    out.baseSteps = static_cast<int>(std::lround(sc.sfeDt * sc.sfeSteps / out.baseDt));
    std::vector<double> bx, bz;
    for (auto& r : rings) {
      bx.push_back(r.cx + r.R);
      bz.push_back(r.cz);
    }
    auto trackB = [&]() {
      double acc = 0;
      for (size_t i = 0; i < bx.size(); ++i) {
        auto c = trackBaseline(b, bx[i], bz[i]);
        bx[i] = c.x;
        bz[i] = c.z;
        acc += std::fabs(c.gamma);
      }
      return acc / bx.size();
    };
    double g0 = trackB();
    out.baseTel.step.push_back(0);
    out.baseTel.time.push_back(0.0);
    out.baseTel.gamma.push_back(g0);
    out.baseTel.div.push_back(b.maxAbsDivergence());
    out.baseFrames.vol.push_back(baseOmega(b));
    out.baseFrames.gamma.push_back(g0);
    out.baseFrames.div.push_back(out.baseTel.div.back());
    for (int step = 1; step <= out.baseSteps; ++step) {
      b.step(out.baseDt);
      double gg = trackB();
      out.baseTel.step.push_back(step);
      out.baseTel.time.push_back(step * out.baseDt);
      out.baseTel.gamma.push_back(gg);
      out.baseTel.div.push_back(b.maxAbsDivergence());
      if (step % 2 == 0) {
        out.baseFrames.vol.push_back(baseOmega(b));
        out.baseFrames.gamma.push_back(gg);
        out.baseFrames.div.push_back(out.baseTel.div.back());
      }
    }
    std::printf("  baseline done: %zu frames, gamma %.4f -> %.4f\n",
                out.baseFrames.vol.size(), out.baseTel.gamma.front(),
                out.baseTel.gamma.back());
  }
  return out;
}

std::string telemetryJson(const Telemetry& t, bool winding) {
  std::string s = "{\"step\":" + jsonArray(t.step, 1) +
                  ",\"time\":" + jsonArray(t.time) +
                  ",\"gamma\":" + jsonArray(t.gamma) +
                  ",\"div\":" + jsonArray(t.div, 4);
  if (winding) s += ",\"winding\":" + jsonArray(t.winding, 1);
  return s + "}";
}

void emitScenario(const std::string& dir, const ScenarioSpec& sc,
                  const RunOut& r) {
  std::string cmd = "mkdir -p " + dir;
  (void)std::system(cmd.c_str());
  // One fixed scale per scenario, shared by both solvers.
  float scale = 0;
  for (auto& f : r.sfeFrames.vol)
    for (float v : f) scale = std::max(scale, v);
  for (auto& f : r.baseFrames.vol)
    for (float v : f) scale = std::max(scale, v);
  auto quantize = [&](const FrameSet& fs, const std::string& path) {
    std::vector<unsigned char> bytes;
    bytes.reserve(fs.vol.size() * static_cast<size_t>(kN) * kN * kN);
    for (auto& f : fs.vol)
      for (float v : f)
        bytes.push_back(static_cast<unsigned char>(
            std::lround(255.0 * std::min(1.0f, v / scale))));
    writeFile(path, std::string(reinterpret_cast<char*>(bytes.data()), bytes.size()));
  };
  quantize(r.sfeFrames, dir + "/sfe_volume.bin");
  if (sc.hasBaseline) quantize(r.baseFrames, dir + "/baseline_volume.bin");
  writeFile(dir + "/sfe_cores.json", coresJson(r.cores));

  std::string m = "{\n";
  m += "\"scenario\":\"" + sc.name + "\",\"title\":\"" + sc.title + "\",\n";
  m += "\"grid\":" + std::to_string(kN) + ",\"box\":1.0,\"hbarm\":" + fmt(kHbarm) + ",\n";
  m += "\"quantizedCirculation\":" + fmt(2 * M_PI * kHbarm, 10) + ",\n";
  m += "\"quantity\":\"vorticity magnitude |curl u|; Schrodinger: spectral curl of the "
       "reconstructed velocity; baseline: centred differences of the MAC field\",\n";
  m += "\"volumeLayout\":\"uint8, frame-major, per frame [z][y][x] with x fastest; "
       "value = 255 * |omega| / scale, clipped\",\n";
  m += "\"scale\":" + fmt(scale) + ",\n";
  m += "\"frames\":" + std::to_string(r.sfeFrames.vol.size()) + ",\n";
  m += "\"frameTimes\":" + jsonArray(r.frameTimes) + ",\n";
  m += "\"circulationDefinition\":\"" + sc.circulationDefinition + "\",\n";
  m += "\"coresDefinition\":\"plaquette phase windings (engine default gate 0.02), kept where "
       "all four corners have component amplitude >= 0.15 OR the cell carries >= 10% of the "
       "frame's peak |omega|; deduplicated by cell across components and plane orientations; "
       "positions in half-cell units [2x,2y,2z,sign]\",\n";
  m += std::string("\"chartSeries\":\"") + (sc.windingMode == 1 ? "winding" : "gamma") + "\",\n";
  m += "\"solvers\":{\n";
  m += "\"sfe\":{\"label\":\"Schrodinger flow (C++)\",\"dt\":" + fmt(sc.sfeDt) +
       ",\"steps\":" + std::to_string(sc.sfeSteps) +
       ",\"volume\":\"sfe_volume.bin\",\"cores\":\"sfe_cores.json\"" +
       ",\"frameGamma\":" + jsonArray(r.sfeFrames.gamma) +
       ",\"frameDiv\":" + jsonArray(r.sfeFrames.div, 4) +
       ",\"telemetry\":" + telemetryJson(r.sfeTel, true) + "}";
  if (sc.hasBaseline) {
    m += ",\n\"baseline\":{\"label\":\"MAC Navier-Stokes baseline (C++)\",\"dt\":" +
         fmt(r.baseDt) + ",\"steps\":" + std::to_string(r.baseSteps) +
         ",\"volume\":\"baseline_volume.bin\",\"cores\":null" +
         ",\"frameGamma\":" + jsonArray(r.baseFrames.gamma) +
         ",\"frameDiv\":" + jsonArray(r.baseFrames.div, 4) +
         ",\"telemetry\":" + telemetryJson(r.baseTel, false) + "}";
  }
  m += "\n}}\n";
  writeFile(dir + "/manifest.json", m);
  std::printf("  wrote %s (scale %.3f, %zu frames)\n", dir.c_str(), scale,
              r.sfeFrames.vol.size());
}

// Cores-only pass: re-runs the (deterministic) Schrodinger scenarios with
// no per-step telemetry and rewrites only sfe_cores.json, using the
// component selection of the engine's diagnostic convention.
void runCoresOnly(const std::string& outdir, const ScenarioSpec& sc,
                  const std::vector<RingSpec>& rings, bool hopf,
                  const SolverParams& p) {
  SchrodingerSolver s(p);
  if (hopf)
    s.setHopfLink(0.5 + 0.5 / p.N, 0.5 + 0.5 / p.N, 0.5, 0.16);
  else if (rings.size() == 1)
    s.setRing(rings[0]);
  else
    s.composeRings(rings);
  std::vector<std::vector<std::array<int, 4>>> cores;
  auto capture = [&]() {
    auto om = sfeOmega(s);
    float omMax = *std::max_element(om.begin(), om.end());
    cores.push_back(corePoints(s, sc.coreComps, om, omMax));
  };
  capture();
  for (int step = 1; step <= sc.sfeSteps; ++step) {
    s.step();
    if (step % sc.frameEvery == 0) capture();
  }
  std::string dir = outdir + "/" + sc.name;
  std::string cmd = "mkdir -p " + dir;
  if (std::system(cmd.c_str()) != 0) return;
  writeFile(dir + "/sfe_cores.json", coresJson(cores));
  std::printf("cores %s: frames=%zu pts[0]=%zu pts[mid]=%zu pts[last]=%zu\n",
              sc.name.c_str(), cores.size(), cores.front().size(),
              cores[cores.size() / 2].size(), cores.back().size());
}

}  // namespace

int main(int argc, char** argv) {
  std::string outdir = argc > 1 ? argv[1] : "webdata";
  bool coresOnly = argc > 2 && std::string(argv[2]) == "cores";
  SolverParams p32;
  p32.N = kN;
  p32.L = 1.0;
  p32.hbarm = kHbarm;

  {
    ScenarioSpec sc{"ring", "Single vortex ring", 5e-4, 500, 10, 0, true,
                    "tracked loop circulation Gamma around the ring core "
                    "(loopCirculation, half-size 0.05, y = 0.5 plane)"};
    std::printf("scenario ring\n");
    if (coresOnly) {
      runCoresOnly(outdir, sc, {canonicalRing(p32)}, false, p32);
    } else {
      auto r = runScenario(sc, {canonicalRing(p32)}, false);
      emitScenario(outdir + "/ring", sc, r);
    }
  }
  {
    ScenarioSpec sc{"collision", "Head-on two-ring collision", 1e-3, 300, 6, 0,
                    true,
                    "mean of |Gamma| over the two tracked ring cores "
                    "(loopCirculation, half-size 0.05, y = 0.5 plane)"};
    RingSpec a = canonicalRing(p32), b = canonicalRing(p32);
    a.cz = 0.41;
    a.sign = -1;
    b.cz = 0.59;
    b.sign = +1;
    std::printf("scenario collision\n");
    if (coresOnly) {
      runCoresOnly(outdir, sc, {a, b}, false, p32);
    } else {
      auto r = runScenario(sc, {a, b}, false);
      emitScenario(outdir + "/collision", sc, r);
    }
  }
  {
    ScenarioSpec sc{"hopf", "Hopf link", 5e-4, 300, 6, 1, false,
                    "no single ring to track; telemetry carries the total "
                    "|plaquette winding| (comp 0 z-plane + comp 1 x-plane) "
                    "instead of a loop circulation"};
    sc.coreComps = {0, 1};
    std::printf("scenario hopf\n");
    if (coresOnly) {
      runCoresOnly(outdir, sc, {}, true, p32);
    } else {
      auto r = runScenario(sc, {}, true);
      emitScenario(outdir + "/hopf", sc, r);
    }
  }

  std::string idx = "{\"scenarios\":["
                    "{\"id\":\"ring\",\"title\":\"Single vortex ring\",\"baseline\":true},"
                    "{\"id\":\"collision\",\"title\":\"Head-on two-ring collision\",\"baseline\":true},"
                    "{\"id\":\"hopf\",\"title\":\"Hopf link\",\"baseline\":false}],"
                    "\"repo\":\"https://github.com/Frozen-In-Flames/schrodinger-flow-engine\"}\n";
  writeFile(outdir + "/manifest.json", idx);
  std::printf("done\n");
  return 0;
}
