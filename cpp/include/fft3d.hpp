// fft3d.hpp -- Deterministic radix-2 complex FFT (1D and separable 3D).
//
// Written in-repo (no external dependency) so that the transform is fully
// deterministic: fixed butterfly order, precomputed twiddle tables, and a
// fixed line order in the 3D passes. Threading splits whole lines across
// workers; each line's summation order is unchanged, so results are
// bit-identical for any thread count.
//
// Convention: forward  F[k] = sum_j f[j] * exp(-2*pi*i*j*k/N)
//            inverse  f[j] = (1/N) sum_k F[k] * exp(+2*pi*i*j*k/N)
#pragma once

#include <complex>
#include <cmath>
#include <cstddef>
#include <thread>
#include <vector>

namespace sfe {

class FFT1D {
 public:
  explicit FFT1D(int n) : n_(n), rev_(n), roots_() {
    int logn = 0;
    while ((1 << logn) < n) ++logn;
    for (int i = 0; i < n; ++i) {
      int r = 0;
      for (int b = 0; b < logn; ++b)
        if (i & (1 << b)) r |= 1 << (logn - 1 - b);
      rev_[i] = r;
    }
    roots_.resize(n / 2);
    for (int i = 0; i < n / 2; ++i) {
      double ang = -2.0 * M_PI * i / n;
      roots_[i] = {std::cos(ang), std::sin(ang)};
    }
  }

  // In-place transform of a strided line. inverse=true applies the
  // conjugate transform scaled by 1/n.
  void transform(std::complex<double>* a, std::ptrdiff_t stride,
                 bool inverse) const {
    // Gather into scratch in bit-reversed order.
    thread_local std::vector<std::complex<double>> buf;
    buf.resize(n_);
    for (int i = 0; i < n_; ++i) buf[rev_[i]] = a[i * stride];
    for (int len = 2; len <= n_; len <<= 1) {
      int step = n_ / len;
      for (int base = 0; base < n_; base += len) {
        for (int j = 0; j < len / 2; ++j) {
          std::complex<double> w = roots_[j * step];
          if (inverse) w = std::conj(w);
          std::complex<double> u = buf[base + j];
          std::complex<double> v = buf[base + j + len / 2] * w;
          buf[base + j] = u + v;
          buf[base + j + len / 2] = u - v;
        }
      }
    }
    double scale = inverse ? 1.0 / n_ : 1.0;
    for (int i = 0; i < n_; ++i) a[i * stride] = buf[i] * scale;
  }

  int size() const { return n_; }

 private:
  int n_;
  std::vector<int> rev_;
  std::vector<std::complex<double>> roots_;
};

// Separable 3D FFT on an N x N x N array, index = (z*N + y)*N + x.
class FFT3D {
 public:
  explicit FFT3D(int n) : n_(n), fft_(n) {}

  void transform(std::vector<std::complex<double>>& a, bool inverse) const {
    const int n = n_;
    auto run_lines = [&](int axis) {
      // Lines are indexed by the two fixed coordinates; process them in a
      // fixed order, split into contiguous chunks across threads. Each
      // line is transformed in place with its natural stride, so no
      // gather/scatter copies are needed.
      int total = n * n;
      unsigned hw = std::thread::hardware_concurrency();
      int nthreads = static_cast<int>(hw == 0 ? 1 : hw);
      if (nthreads > 4) nthreads = 4;
      auto worker = [&](int lo, int hi) {
        for (int li = lo; li < hi; ++li) {
          int c0 = li / n, c1 = li % n;  // fixed coords (slow, fast)
          std::ptrdiff_t offset, stride;
          if (axis == 0) { offset = c0 * n * n + c1 * n; stride = 1; }
          else if (axis == 1) { offset = c0 * n * n + c1; stride = n; }
          else { offset = c0 * n + c1; stride = static_cast<std::ptrdiff_t>(n) * n; }
          fft_.transform(a.data() + offset, stride, inverse);
        }
      };
      if (nthreads == 1) {
        worker(0, total);
        return;
      }
      std::vector<std::thread> pool;
      int chunk = (total + nthreads - 1) / nthreads;
      for (int t = 0; t < nthreads; ++t) {
        int lo = t * chunk, hi = std::min(total, lo + chunk);
        if (lo < hi) pool.emplace_back(worker, lo, hi);
      }
      for (auto& th : pool) th.join();
    };
    run_lines(0);
    run_lines(1);
    run_lines(2);
  }

  int n_;
  FFT1D fft_;
};

}  // namespace sfe
