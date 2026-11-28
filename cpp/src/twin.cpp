// twin.cpp -- Classical C++ twin of the Q# conformance operations.
//
// Applies the same operations the Q# file specifies, classically and
// exactly, and writes the shared test vectors as JSON:
//   * the positive-exponent DFT (the QFT matrix) applied to every basis
//     state of an n = 3 register,
//   * the closed product-form phases of QFT|j> under the documented
//     big-endian convention (self-checked against the DFT amplitudes),
//   * the kinetic-phase eigenvalues theta_j = -alpha * k(j)^2 for the
//     physical alpha of the C++ solver's step and for a larger test
//     alpha, with the centered wavenumber k(j) of kwave().
// The Python host compares these vectors against a brute-force numpy
// reference and against live Q# execution.
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <vector>

int main(int argc, char** argv) {
  const char* out = argc > 1 ? argv[1] : "vectors.json";
  const double hbarm = argc > 2 ? std::atof(argv[2]) : 0.05;
  const double dt = argc > 3 ? std::atof(argv[3]) : 5e-4;
  const int n = 3;
  const int N = 1 << n;
  const double alphaPhys = hbarm * dt / 2.0 * std::pow(2.0 * M_PI, 2);
  const double alphas[2] = {alphaPhys, 0.35};

  auto kc = [&](int j) { return j <= N / 2 ? j : j - N; };

  // Self-check: product form vs DFT matrix.
  double worst = 0;
  for (int j = 0; j < N; ++j) {
    // Product form: qubit q (big-endian) carries phase 2*pi*j/2^(q+1).
    for (int k = 0; k < N; ++k) {
      std::complex<double> prod(1, 0);
      for (int q = 0; q < n; ++q) {
        int bit = (k >> (n - 1 - q)) & 1;
        double phi = 2.0 * M_PI * j / (1 << (q + 1));
        prod *= (bit ? std::complex<double>(std::cos(phi), std::sin(phi))
                     : std::complex<double>(1, 0)) /
                std::sqrt(2.0);
      }
      std::complex<double> dft =
          std::complex<double>(std::cos(2.0 * M_PI * j * k / N),
                               std::sin(2.0 * M_PI * j * k / N)) /
          std::sqrt(static_cast<double>(N));
      worst = std::max(worst, std::abs(prod - dft));
    }
  }
  std::fprintf(stderr, "twin self-check: product form vs DFT, max err %.3e\n",
               worst);
  if (worst > 1e-12) {
    std::fprintf(stderr, "twin self-check FAILED\n");
    return 1;
  }

  FILE* f = std::fopen(out, "w");
  if (!f) return 1;
  std::fprintf(f, "{\n  \"n\": %d, \"N\": %d,\n", n, N);
  std::fprintf(f,
               "  \"convention\": {\"register\": \"big-endian, qs[0] is MSB\", "
               "\"dft\": \"|j> -> sum_k exp(+2 pi i j k / N) |k> / sqrt(N)\", "
               "\"wavenumber\": \"k(j) = j if j <= N/2 else j - N\"},\n");
  std::fprintf(f, "  \"hbarm\": %.17g, \"dt\": %.17g,\n", hbarm, dt);
  std::fprintf(f, "  \"dft\": [");
  for (int j = 0; j < N; ++j) {
    std::fprintf(f, "%s\n    {\"j\": %d, \"amplitudes\": [", j ? "," : "", j);
    for (int k = 0; k < N; ++k) {
      std::complex<double> a =
          std::complex<double>(std::cos(2.0 * M_PI * j * k / N),
                               std::sin(2.0 * M_PI * j * k / N)) /
          std::sqrt(static_cast<double>(N));
      std::fprintf(f, "%s[%.17g, %.17g]", k ? ", " : "", a.real(), a.imag());
    }
    std::fprintf(f, "]}");
  }
  std::fprintf(f, "\n  ],\n  \"product_phases\": [");
  for (int j = 0; j < N; ++j) {
    std::fprintf(f, "%s\n    {\"j\": %d, \"phi\": [", j ? "," : "", j);
    for (int q = 0; q < n; ++q)
      std::fprintf(f, "%s%.17g", q ? ", " : "", 2.0 * M_PI * j / (1 << (q + 1)));
    std::fprintf(f, "]}");
  }
  std::fprintf(f, "\n  ],\n  \"kinetic\": [");
  for (int ai = 0; ai < 2; ++ai) {
    std::fprintf(f, "%s\n    {\"alpha\": %.17g, \"theta\": [", ai ? "," : "",
                 alphas[ai]);
    for (int j = 0; j < N; ++j) {
      double th = -alphas[ai] * kc(j) * kc(j);
      std::fprintf(f, "%s%.17g", j ? ", " : "", th);
    }
    std::fprintf(f, "]}");
  }
  std::fprintf(f, "\n  ]\n}\n");
  std::fclose(f);
  std::fprintf(stderr, "wrote %s (alpha_phys = %.6g)\n", out, alphaPhys);
  return 0;
}
