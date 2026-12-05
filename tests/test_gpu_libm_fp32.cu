// SPDX-License-Identifier: GPL-3.0-or-later
// The float libm / libmvec wrappers of src/core/libm.hpp (the FP32 build, MPAS PRECISION=single) on the GPU against
// the same wrappers on the host, where the CPU FP32 build (cppmpas_fp32) calls them: glibc 2.41's scalar float
// functions (core/glibc_mathf.hpp: sinf, cosf, sincosf, asinf, acosf, atanf, atan2f, tanf, tanhf, erff, powf, expf,
// logf, log10f) and one lane of libmvec's 4-lane SSE4 float functions (core/libmvec_f4.hpp: _ZGVbN4v_sinf, cosf,
// expf, logf, atanf, _ZGVbN4vv_powf with Intel's rcpps), and the lane rule libm::mvec_lane. The kernels of
// cppmpas_fp32_gpu call exactly these wrappers (nvcc --fmad=false, no CUDA math function: gpu_fp32_no_approx).
// Arguments: special values (+-0, +-Inf, NaN, subnormals, the range limits of each function's fast path), a sweep
// over the float bit patterns (a Weyl sequence of n distinct 32-bit patterns: every sign, exponent and mantissa
// region), and pseudo-random pairs in the ranges the model calls powf / atan2f with. Also core/minmax.hpp's float
// selections sel_lt / sel_gt / sel_max (with a constant operand too), whose results must be the host's bits exactly.
// Rule: every non-NaN result bit-identical (signed zero included), NaN on both sides or neither. NaN signs and payloads
// are counted and printed, not required (no field the FP32 GPU tests compare holds a NaN).
//
// usage: test_gpu_libm_fp32 [n_sweep]    exit 0 ok, 1 mismatch, 77 no CUDA device
#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"

#if !defined(CPPMPAS_SINGLE_PRECISION)
#error "test_gpu_libm_fp32 is built against cppmpas_fp32_cuda (CPPMPAS_SINGLE_PRECISION)"
#endif

using namespace cppmpas;

namespace {

constexpr int kFuncs = 26;
constexpr int kFirstSel = 22;  // the selections: bit-identical, NaN results too
const char* kName[kFuncs] = {"sinf",       "cosf",       "sincosf.sin", "sincosf.cos", "asinf",      "acosf",
                             "atanf",      "atan2f(y,x)", "tanf",       "tanhf",       "erff",       "powf(x,y)",
                             "expf",       "logf",        "log10f",     "mvec_sinf",   "mvec_cosf",  "mvec_powf(x,y)",
                             "mvec_expf",  "mvec_logf",   "mvec_atanf", "mvec_lane",
                             "sel_lt(x,y)", "sel_gt(x,y)", "sel_lt(x,0)", "sel_max(0,x)"};

static_assert(libm::kLanes == 4, "the FP32 build's libmvec vectors are 4 floats wide");

CPPMPAS_HD void eval(float x, float y, int i, float* out) {
  out[0] = libm::sin(x);
  out[1] = libm::cos(x);
  libm::sincos(x, &out[2], &out[3]);
  out[4] = libm::asin(x);
  out[5] = libm::acos(x);
  out[6] = libm::atan(x);
  out[7] = libm::atan2(y, x);
  out[8] = libm::tan(x);
  out[9] = libm::tanh(x);
  out[10] = libm::erf(x);
  out[11] = libm::pow(x, y);
  out[12] = libm::exp(x);
  out[13] = libm::log(x);
  out[14] = libm::log10(x);
  out[15] = libm::mvec_sin(x);
  out[16] = libm::mvec_cos(x);
  out[17] = libm::mvec_pow(x, y);
  out[18] = libm::mvec_exp(x);
  out[19] = libm::mvec_log(x);
  out[20] = libm::mvec_atan(x);
  // the lane rule of a loop of n = i % 23 iterations at iteration i % 7 (1 when a libmvec lane), as the kernels ask it
  out[21] = libm::mvec_lane(i % 7, i % 23) ? 1.0f : 0.0f;
  // core/minmax.hpp's float selections (the CPU's minss / maxss: b on a tie of +-0 and for a NaN operand), with
  // variables and with a constant operand (the pattern ptxas 13 folds into FMNMX when written as setp + selp)
  out[22] = sel_lt(x, y);
  out[23] = sel_gt(x, y);
  out[24] = sel_lt(x, 0.0f);
  out[25] = sel_max(0.0f, x);
}

__global__ void kern(const float* xs, const float* ys, int n, float* out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  eval(xs[i], ys[i], i, out + std::size_t(i) * kFuncs);
}

std::uint32_t bits(float v) {
  std::uint32_t b;
  std::memcpy(&b, &v, 4);
  return b;
}
float from_bits(std::uint32_t b) {
  float v;
  std::memcpy(&v, &b, 4);
  return v;
}

}  // namespace

int main(int argc, char** argv) {
  int ndev = 0;
  // only a machine without a device skips (77); any other CUDA error is a failure
  const cudaError_t dev_err = cudaGetDeviceCount(&ndev);
  if (dev_err == cudaErrorNoDevice || (dev_err == cudaSuccess && ndev < 1)) {
    std::printf("SKIP: no usable CUDA device\n");
    return 77;
  }
  if (dev_err != cudaSuccess) {
    std::printf("FAIL cudaGetDeviceCount: %s\n", cudaGetErrorString(dev_err));
    return 1;
  }
  const long nsweep = argc > 1 ? std::atol(argv[1]) : (1L << 22);
  std::vector<float> xs = {0.0f, -0.0f, 1.0f, -1.0f, 0.5f, -0.5f, 2.0f, 0x1.fffffep-1f, 0x1.000002p0f, 1e-45f,
                           -1e-45f, 0x1.fffffcp-127f, 0x1p-126f, 3.4028235e38f, -3.4028235e38f, 88.72283f, 88.72284f,
                           -87.33654f, -103.97208f, -103.97209f, 0x1.921fb6p0f, 0x1.921fb6p1f, 1e10f, 105414.35f,
                           from_bits(0x7f800000u), from_bits(0xff800000u), from_bits(0x7fc00000u),
                           from_bits(0xffc00000u), from_bits(0x7fa00001u)};
  std::vector<float> ys(xs.size(), 0.5f);
  const float yspecial[] = {2.0f, -1.0f, 0.0f, -0.0f, 0.2857143f, 3.0f, 1.0f / 3.0f, 0.5f, 1e-45f, 128.0f,
                            from_bits(0x7f800000u), from_bits(0xff800000u), from_bits(0x7fc00000u)};
  for (float y : yspecial)
    for (float x : {0.0f, -0.0f, 1.0f, -1.0f, 2.0f, -2.0f, 0.5f, 101325.0f, 1e-45f, from_bits(0x7f800000u)}) {
      xs.push_back(x);
      ys.push_back(y);
    }
  std::uint64_t s = 0x9e3779b97f4a7c15ull;
  auto rnd = [&] {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return s;
  };
  // the sweep: x = 32-bit patterns of a Weyl sequence (distinct for nsweep <= 2^32), y = another pattern or a value
  // in the ranges the model takes powf of (exner (p/p0)^(R/cp), Kessler's 0.875 / 0.2046 / 0.525 powers)
  for (long i = 0; i < nsweep; ++i) {
    const std::uint32_t xb = std::uint32_t(std::uint64_t(i) * 0x9E3779B1ull + 0x7f4a7c15ull);
    xs.push_back(from_bits(xb));
    const int r = int(rnd() % 3);
    const float u = float(rnd() >> 40) * 0x1.0p-24f;
    ys.push_back(r == 0 ? from_bits(std::uint32_t(rnd() >> 32)) : r == 1 ? u * 8.0f - 4.0f : u * 0.5f + 0.1f);
    if (r == 2) xs.back() = float(rnd() >> 40) * 0x1.0p-24f * 2.0f;  // (0, 2): pressure / density ratios
  }
  const long n = long(xs.size());
  const long batch = 1L << 20;
  float *dx, *dy, *dout;
  cudaMalloc(&dx, batch * 4);
  cudaMalloc(&dy, batch * 4);
  cudaMalloc(&dout, std::size_t(batch) * kFuncs * 4);
  std::vector<float> gpu(std::size_t(batch) * kFuncs);
  long finite_bad = 0, nanness_bad = 0, compared = 0, nan_total[kFuncs] = {}, nan_bits_diff[kFuncs] = {};
  long bad_by_func[kFuncs] = {};
  for (long b0 = 0; b0 < n; b0 += batch) {
    const int m = int(std::min(batch, n - b0));
    cudaMemcpy(dx, xs.data() + b0, m * 4, cudaMemcpyHostToDevice);
    cudaMemcpy(dy, ys.data() + b0, m * 4, cudaMemcpyHostToDevice);
    kern<<<(m + 127) / 128, 128>>>(dx, dy, m, dout);
    if (cudaDeviceSynchronize() != cudaSuccess ||
        cudaMemcpy(gpu.data(), dout, std::size_t(m) * kFuncs * 4, cudaMemcpyDeviceToHost) != cudaSuccess) {
      std::printf("CUDA error: %s\n", cudaGetErrorString(cudaGetLastError()));
      return 1;
    }
    for (int k = 0; k < m; ++k) {
      float host[kFuncs];
      eval(xs[b0 + k], ys[b0 + k], k, host);
      for (int f = 0; f < kFuncs; ++f) {
        const float h = host[f], g = gpu[std::size_t(k) * kFuncs + f];
        ++compared;
        if (f >= kFirstSel) {  // a selection returns one operand's bits: identical, NaN sign and payload included
          if (bits(h) != bits(g)) {
            ++bad_by_func[f];
            if (++finite_bad <= 20)
              std::printf("DIFF %s x=%08x y=%08x host %08x gpu %08x\n", kName[f], bits(xs[b0 + k]), bits(ys[b0 + k]),
                          bits(h), bits(g));
          }
        } else if (std::isnan(h) != std::isnan(g)) {
          ++bad_by_func[f];
          if (++nanness_bad <= 10)
            std::printf("NaN-ness differs: %s x=%a y=%a host %08x gpu %08x\n", kName[f], double(xs[b0 + k]),
                        double(ys[b0 + k]), bits(h), bits(g));
        } else if (std::isnan(h)) {
          ++nan_total[f];
          if (bits(h) != bits(g)) ++nan_bits_diff[f];
        } else if (bits(h) != bits(g)) {
          ++bad_by_func[f];
          if (++finite_bad <= 20)
            std::printf("DIFF %s x=%a y=%a host %a gpu %a\n", kName[f], double(xs[b0 + k]), double(ys[b0 + k]),
                        double(h), double(g));
        }
      }
    }
  }
  std::printf("%ld results compared (%ld arguments, %d functions)\n", compared, n, kFuncs);
  for (int f = 0; f < kFuncs; ++f)
    std::printf("  %-15s differ %ld, NaN results %ld (sign / payload differ %ld)\n", kName[f], bad_by_func[f],
                nan_total[f], nan_bits_diff[f]);
  std::printf("non-NaN results that differ (signed zero included): %ld\n", finite_bad);
  std::printf("results NaN on one side only: %ld\n", nanness_bad);
  return finite_bad || nanness_bad ? 1 : 0;
}
