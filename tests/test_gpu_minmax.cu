// SPDX-License-Identifier: GPL-3.0-or-later
// The floating-point selections of the device code (core/minmax.hpp and every scheme's MIN / MAX helper built on it)
// on the GPU against the same functions on the host, bit for bit: every ordered pair of +0.0, -0.0, quiet and
// signaling NaNs of either sign with payloads, +-Inf, +-1, +-2, the smallest subnormal and DBL_MAX, through each
// helper with both operands variables, and through the forms nvcc turns into min.f64 / max.f64 when the second
// operand is a constant (x against +0.0, -0.0, 1.0, -80.0, 1.e-2, 0.5 as the dycore's fmin0 / fmax0 / fmin1, the
// schemes' c_min(x, 0.), fmn(x, 0.), minr(x, 0.), Noah's 1.e-2 and the saturation functions' -80. clamps write
// them). Without the PTX selection the device gives -0.0 for min(-0.0, +0.0) where the CPU (minsd) gives +0.0: the
// plain C++ conditional of the same forms is evaluated too and its differences are printed (not counted: whether
// nvcc folds it is the compiler's choice, which is why the helpers do not rely on it).
//
// usage: test_gpu_minmax    exit 0 ok, 1 mismatch, 77 no CUDA device
#include <cuda_runtime.h>

#include <cfloat>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "core/backend.hpp"
#include "core/minmax.hpp"
#include "operators/geometry_utils.hpp"
#include "physics/bl_gwdo.hpp"
#include "physics/bl_mynn.hpp"
#include "physics/bl_ysu.hpp"
#include "physics/cu_gf.hpp"
#include "physics/cu_ntiedtke.hpp"
#include "physics/mp_radar.hpp"
#include "physics/mp_thompson.hpp"

using namespace cppmpas;

namespace {

// the two-variable helpers: f(a, b)
constexpr int kPair = 22;
const char* kPairName[kPair] = {
    "sel_lt", "sel_gt", "sel_min", "sel_max", "geometry minsd", "geometry maxsd", "mynn fmn", "mynn fmx",
    "gf minr", "gf maxr", "ysu c_min", "ysu c_max", "gwdo c_min", "gwdo c_max", "radar c_min", "radar c_max",
    "thompson c_min", "thompson c_max", "ntiedtke cmin", "ntiedtke cmax", "ntiedtke vmin", "ntiedtke vmax"};
CPPMPAS_HD void eval_pair(double a, double b, double* o) {
  namespace ph = phys;
  o[0] = sel_lt(a, b);
  o[1] = sel_gt(a, b);
  o[2] = sel_min(a, b);
  o[3] = sel_max(a, b);
  o[4] = minsd(a, b);
  o[5] = maxsd(a, b);
  o[6] = ph::mynn::fmn(a, b);
  o[7] = ph::mynn::fmx(a, b);
  o[8] = ph::cu_gf::minr(a, b);
  o[9] = ph::cu_gf::maxr(a, b);
  o[10] = ph::ysu::c_min(a, b);
  o[11] = ph::ysu::c_max(a, b);
  o[12] = ph::bl_gwdo::c_min(a, b);
  o[13] = ph::bl_gwdo::c_max(a, b);
  o[14] = ph::radar::detail::c_min(a, b);
  o[15] = ph::radar::detail::c_max(a, b);
  o[16] = ph::thompson::detail::c_min(a, b);
  o[17] = ph::thompson::detail::c_max(a, b);
  o[18] = ph::cu_ntiedtke::cmin(a, b);
  o[19] = ph::cu_ntiedtke::cmax(a, b);
  o[20] = ph::cu_ntiedtke::vmin(a, b);
  o[21] = ph::cu_ntiedtke::vmax(a, b);
}

// the constant forms: f(x) with the constant in the source (as the helpers are called)
constexpr int kConst = 24;
const char* kConstName[kConst] = {
    "sel_lt(x, +0.)", "sel_gt(x, +0.)", "sel_lt(x, -0.)", "sel_gt(x, -0.)", "sel_lt(x, 1.)", "sel_gt(x, -80.)",
    "sel_min(x, 0.)", "sel_max(x, 0.)", "sel_min(0., x)", "sel_max(0., x)", "sel_max(x, 1.e-2)", "sel_min(1., x)",
    "mynn fmn(x, 0.)", "mynn fmx(x, 0.)", "gf minr(x, 0.)", "gf maxr(x, 0.)", "ysu c_min(x, 0.)",
    "ysu c_max(x, 0.)", "thompson c_max(1.e-10, x)", "radar c_min(x, 0.5)", "minsd(maxsd(x, 0.), 1.)",
    "gwdo c_max(x, 0.)", "ntiedtke cmin(x, 0.)", "ntiedtke cmax(x, 0.)"};
CPPMPAS_HD void eval_const(double x, double* o) {
  namespace ph = phys;
  o[0] = sel_lt(x, 0.0);
  o[1] = sel_gt(x, 0.0);
  o[2] = sel_lt(x, -0.0);
  o[3] = sel_gt(x, -0.0);
  o[4] = sel_lt(x, 1.0);
  o[5] = sel_gt(x, -80.);
  o[6] = sel_min(x, 0.0);
  o[7] = sel_max(x, 0.0);
  o[8] = sel_min(0.0, x);
  o[9] = sel_max(0.0, x);
  o[10] = sel_max(x, 1.e-2);
  o[11] = sel_min(1.0, x);
  o[12] = ph::mynn::fmn(x, 0.0);
  o[13] = ph::mynn::fmx(x, 0.0);
  o[14] = ph::cu_gf::minr(x, 0.);
  o[15] = ph::cu_gf::maxr(x, 0.);
  o[16] = ph::ysu::c_min(x, 0.0);
  o[17] = ph::ysu::c_max(x, 0.0);
  o[18] = ph::thompson::detail::c_max(1.e-10, x);
  o[19] = ph::radar::detail::c_min(x, 0.5);
  o[20] = minsd(maxsd(x, 0.0), 1.0);
  o[21] = ph::bl_gwdo::c_max(x, 0.0);
  o[22] = ph::cu_ntiedtke::cmin(x, 0.0);
  o[23] = ph::cu_ntiedtke::cmax(x, 0.0);
}
// the plain C++ conditionals of the first constant forms (informational)
constexpr int kPlain = 4;
const char* kPlainName[kPlain] = {"x < 0. ? x : 0.", "x > 0. ? x : 0.", "x < 1. ? x : 1.", "x > -80. ? x : -80."};
CPPMPAS_HD void eval_plain(double x, double* o) {
  o[0] = x < 0.0 ? x : 0.0;
  o[1] = x > 0.0 ? x : 0.0;
  o[2] = x < 1.0 ? x : 1.0;
  o[3] = x > -80. ? x : -80.;
}

__global__ void kern(const double* xs, int n, double* pair, double* cons, double* plain) {
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t < n * n) eval_pair(xs[t / n], xs[t % n], pair + std::size_t(t) * kPair);
  if (t < n) {
    eval_const(xs[t], cons + std::size_t(t) * kConst);
    eval_plain(xs[t], plain + std::size_t(t) * kPlain);
  }
}

std::uint64_t bits(double v) {
  std::uint64_t b;
  std::memcpy(&b, &v, 8);
  return b;
}
double from_bits(std::uint64_t b) {
  double v;
  std::memcpy(&v, &b, 8);
  return v;
}

}  // namespace

int main() {
  int ndev = 0;
  const cudaError_t dev_err = cudaGetDeviceCount(&ndev);
  if (dev_err == cudaErrorNoDevice || (dev_err == cudaSuccess && ndev < 1)) {
    std::printf("SKIP: no usable CUDA device\n");
    return 77;
  }
  if (dev_err != cudaSuccess) {
    std::printf("FAIL: cudaGetDeviceCount: %s\n", cudaGetErrorString(dev_err));
    return 1;
  }
  const std::vector<std::uint64_t> in_bits = {
      0x0000000000000000ull,  // +0
      0x8000000000000000ull,  // -0
      0x7ff8000000000000ull,  // +qNaN
      0xfff8000000000000ull,  // -qNaN (the x86 default NaN)
      0x7ff8000000000123ull,  // +qNaN with a payload
      0xfff4000000000456ull,  // -sNaN with a payload
      0x7ff0000000000001ull,  // +sNaN
      0x7ff0000000000000ull,  // +Inf
      0xfff0000000000000ull,  // -Inf
      0x3ff0000000000000ull,  // 1
      0xbff0000000000000ull,  // -1
      0x4000000000000000ull,  // 2
      0xc000000000000000ull,  // -2
      0x0000000000000001ull,  // the smallest subnormal
      0x8000000000000001ull,  // its negative
      0x7fefffffffffffffull,  // DBL_MAX
      0x3f847ae147ae147bull,  // 1.e-2
      0xc054000000000000ull,  // -80
  };
  const int n = int(in_bits.size());
  std::vector<double> xs(n);
  for (int i = 0; i < n; ++i) xs[i] = from_bits(in_bits[i]);

  double *d_x = nullptr, *d_pair = nullptr, *d_cons = nullptr, *d_plain = nullptr;
  const std::size_t np = std::size_t(n) * n * kPair, nc = std::size_t(n) * kConst, nq = std::size_t(n) * kPlain;
  if (cudaMalloc(&d_x, n * sizeof(double)) != cudaSuccess || cudaMalloc(&d_pair, np * sizeof(double)) != cudaSuccess ||
      cudaMalloc(&d_cons, nc * sizeof(double)) != cudaSuccess || cudaMalloc(&d_plain, nq * sizeof(double)) != cudaSuccess) {
    std::printf("FAIL: cudaMalloc\n");
    return 1;
  }
  cudaMemcpy(d_x, xs.data(), n * sizeof(double), cudaMemcpyHostToDevice);
  kern<<<(n * n + 127) / 128, 128>>>(d_x, n, d_pair, d_cons, d_plain);
  cudaError_t e = cudaGetLastError();
  if (e == cudaSuccess) e = cudaDeviceSynchronize();
  if (e != cudaSuccess) {
    std::printf("FAIL: kernel: %s\n", cudaGetErrorString(e));
    return 1;
  }
  std::vector<double> g_pair(np), g_cons(nc), g_plain(nq);
  cudaMemcpy(g_pair.data(), d_pair, np * sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(g_cons.data(), d_cons, nc * sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(g_plain.data(), d_plain, nq * sizeof(double), cudaMemcpyDeviceToHost);

  long bad = 0, checked = 0;
  double h[kPair > kConst ? kPair : kConst];
  for (int a = 0; a < n; ++a)
    for (int b = 0; b < n; ++b) {
      eval_pair(xs[a], xs[b], h);
      for (int f = 0; f < kPair; ++f, ++checked) {
        const double g = g_pair[(std::size_t(a) * n + b) * kPair + f];
        if (bits(g) != bits(h[f])) {
          if (bad < 40)
            std::printf("MISMATCH %s(%016llx, %016llx): GPU %016llx, CPU %016llx\n", kPairName[f],
                        (unsigned long long)in_bits[a], (unsigned long long)in_bits[b], (unsigned long long)bits(g),
                        (unsigned long long)bits(h[f]));
          ++bad;
        }
      }
    }
  for (int a = 0; a < n; ++a) {
    eval_const(xs[a], h);
    for (int f = 0; f < kConst; ++f, ++checked) {
      const double g = g_cons[std::size_t(a) * kConst + f];
      if (bits(g) != bits(h[f])) {
        if (bad < 40)
          std::printf("MISMATCH %s with x = %016llx: GPU %016llx, CPU %016llx\n", kConstName[f],
                      (unsigned long long)in_bits[a], (unsigned long long)bits(g), (unsigned long long)bits(h[f]));
        ++bad;
      }
    }
  }
  long plain_diff = 0;
  for (int a = 0; a < n; ++a) {
    eval_plain(xs[a], h);
    for (int f = 0; f < kPlain; ++f) {
      const double g = g_plain[std::size_t(a) * kPlain + f];
      if (bits(g) != bits(h[f])) {
        std::printf("note: the plain conditional %s with x = %016llx: GPU %016llx, CPU %016llx\n", kPlainName[f],
                    (unsigned long long)in_bits[a], (unsigned long long)bits(g), (unsigned long long)bits(h[f]));
        ++plain_diff;
      }
    }
  }
  cudaFree(d_x);
  cudaFree(d_pair);
  cudaFree(d_cons);
  cudaFree(d_plain);
  std::printf("%ld selections compared (%d inputs, %d two-variable helpers, %d constant forms): %ld differ; the plain "
              "conditionals differ in %ld\n",
              checked, n, kPair, kConst, bad, plain_diff);
  if (checked != long(n) * n * kPair + long(n) * kConst) {
    std::printf("FAIL: not every selection was compared\n");
    return 1;
  }
  return bad ? 1 : 0;
}
