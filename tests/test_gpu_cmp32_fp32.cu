// SPDX-License-Identifier: GPL-3.0-or-later
// The FP32 device code's float comparisons CPPMPAS_LT32 / GT32 / LE32 / GE32 (core/minmax.hpp: on the device of the
// FP32 build an integer-domain comparison, on the host the operator) on the GPU against the host, bit for bit: every
// ordered pair of +0.0, -0.0, quiet and signaling NaNs of either sign with payloads, +-Inf, +-1, +-2, the smallest
// subnormal of either sign, FLT_MAX, and the clamp constants of the sites (1.e-8, 1.e-10, 0.9, 0.1, -35, 273.15,
// RRTMG's oneminus): the four comparisons themselves, and the selections they decide in the sites' three forms, a
// clamp `if (x OP c) x = c;`, a conditional `c OP x ? c : x` and RRTMG's `(-(x)) >= 0 ? 0 : x`, with both operands
// variables and with constants as the sites write them (no arithmetic on the inputs: the GPU's sub.f32 returns the
// canonical NaN where x86 keeps the operand's, a difference of the arithmetic, not of the comparison). ptxas for sm_120 folds the plain forms into FMNMX, which
// gives -0.0 for min(-0.0, +0.0) and the other operand for a NaN where the CPU's comparison does not
// (gpu_no_fp_minmax_fp32 checks that none is left; this test checks the values).
//
// usage: test_gpu_cmp32_fp32    exit 0 ok, 1 mismatch, 77 no CUDA device
#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "core/backend.hpp"
#include "core/minmax.hpp"

namespace {

// f(a, b) for two variables: the comparisons (0 / 1) and the selections they decide
constexpr int kPair = 13;
const char* kPairName[kPair] = {
    "LT32(a, b)", "GT32(a, b)", "LE32(a, b)", "GE32(a, b)",
    "if (LT32(a, b)) a = b", "if (GT32(a, b)) a = b", "if (LE32(a, b)) a = b", "if (GE32(a, b)) a = b",
    "LT32(a, b) ? a : b", "GT32(a, b) ? a : b", "LE32(a, b) ? a : b", "GE32(a, b) ? a : b",
    "GE32(-a, b) ? b : a"};
CPPMPAS_HD void eval_pair(float a, float b, float* o) {
  o[0] = CPPMPAS_LT32(a, b) ? 1.f : 0.f;
  o[1] = CPPMPAS_GT32(a, b) ? 1.f : 0.f;
  o[2] = CPPMPAS_LE32(a, b) ? 1.f : 0.f;
  o[3] = CPPMPAS_GE32(a, b) ? 1.f : 0.f;
  float x = a;
  if (CPPMPAS_LT32(x, b)) x = b;
  o[4] = x;
  x = a;
  if (CPPMPAS_GT32(x, b)) x = b;
  o[5] = x;
  x = a;
  if (CPPMPAS_LE32(x, b)) x = b;
  o[6] = x;
  x = a;
  if (CPPMPAS_GE32(x, b)) x = b;
  o[7] = x;
  o[8] = CPPMPAS_LT32(a, b) ? a : b;
  o[9] = CPPMPAS_GT32(a, b) ? a : b;
  o[10] = CPPMPAS_LE32(a, b) ? a : b;
  o[11] = CPPMPAS_GE32(a, b) ? a : b;
  o[12] = CPPMPAS_GE32(-a, b) ? b : a;
}
// the sites' forms with their constants (x the variable)
constexpr int kConst = 12;
const char* kConstName[kConst] = {
    "if (GE32(x, oneminus)) x = oneminus", "if (LE32(x, 1.e-10)) x = 1.e-10", "if (LT32(x, 1.e-8)) x = 1.e-8",
    "if (GT32(x, 0.9)) x = 0.9; if (LT32(x, 0.1)) x = 0.1", "if (LE32(x, 0)) x = 0", "if (LT32(x, 0)) x = 0",
    "GT32(-35, x) ? -35 : x", "LT32(15, x) ? 15 : x", "LT32(x, 1.e-8) ? 1.e-8 : x",
    "GE32(-x, 0) ? 0 : x", "GT32(x, 273.15) ? 273.15 : x", "GT32(x, 0) || GT32(-x, 0)"};
CPPMPAS_HD void eval_const(float x, float* o) {
  constexpr float oneminus = 1.f - 1.0e-6f;
  float y = x;
  if (CPPMPAS_GE32(y, oneminus)) y = oneminus;
  o[0] = y;
  y = x;
  if (CPPMPAS_LE32(y, 1.e-10f)) y = 1.e-10f;
  o[1] = y;
  y = x;
  if (CPPMPAS_LT32(y, 1.e-8f)) y = 1.e-8f;
  o[2] = y;
  y = x;
  if (CPPMPAS_GT32(y, 0.9f)) y = 0.9f;
  if (CPPMPAS_LT32(y, 0.1f)) y = 0.1f;
  o[3] = y;
  y = x;
  if (CPPMPAS_LE32(y, 0.f)) y = 0.f;
  o[4] = y;
  y = x;
  if (CPPMPAS_LT32(y, 0.f)) y = 0.f;
  o[5] = y;
  o[6] = CPPMPAS_GT32(-35.f, x) ? -35.f : x;
  o[7] = CPPMPAS_LT32(15.f, x) ? 15.f : x;
  o[8] = CPPMPAS_LT32(x, 1.e-8f) ? 1.e-8f : x;
  o[9] = CPPMPAS_GE32(-x, 0.f) ? 0.f : x;
  o[10] = CPPMPAS_GT32(x, 273.15f) ? 273.15f : x;
  o[11] = (CPPMPAS_GT32(x, 0.f) || CPPMPAS_GT32(-x, 0.f)) ? 1.f : 0.f;
}

__global__ void kern(const float* xs, int n, float* pair, float* cons) {
  const int t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t < n * n) eval_pair(xs[t / n], xs[t % n], pair + std::size_t(t) * kPair);
  if (t < n) eval_const(xs[t], cons + std::size_t(t) * kConst);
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
  const std::vector<std::uint32_t> in_bits = {
      0x00000000u,  // +0
      0x80000000u,  // -0
      0x7fc00000u,  // +qNaN
      0xffc00000u,  // -qNaN (the x86 default NaN)
      0x7fc00123u,  // +qNaN with a payload
      0xffa00456u,  // -sNaN with a payload
      0x7f800001u,  // +sNaN
      0x7f800000u,  // +Inf
      0xff800000u,  // -Inf
      0x3f800000u,  // 1
      0xbf800000u,  // -1
      0x40000000u,  // 2
      0xc0000000u,  // -2
      0x00000001u,  // the smallest subnormal
      0x80000001u,  // its negative
      0x7f7fffffu,  // FLT_MAX
      0xff7fffffu,  // -FLT_MAX
      0x322bcc77u,  // 1.e-8
      0x2edbe6ffu,  // 1.e-10
      0x3f666666u,  // 0.9
      0x3dcccccdu,  // 0.1
      0xc20c0000u,  // -35
      0x43889333u,  // 273.15
      0x3f7fffefu,  // 1 - 1.e-6 (RRTMG's oneminus)
  };
  const int n = int(in_bits.size());
  std::vector<float> xs(n);
  for (int i = 0; i < n; ++i) xs[i] = from_bits(in_bits[i]);

  float *d_x = nullptr, *d_pair = nullptr, *d_cons = nullptr;
  const std::size_t np = std::size_t(n) * n * kPair, nc = std::size_t(n) * kConst;
  if (cudaMalloc(&d_x, n * sizeof(float)) != cudaSuccess || cudaMalloc(&d_pair, np * sizeof(float)) != cudaSuccess ||
      cudaMalloc(&d_cons, nc * sizeof(float)) != cudaSuccess) {
    std::printf("FAIL: cudaMalloc\n");
    return 1;
  }
  cudaMemcpy(d_x, xs.data(), n * sizeof(float), cudaMemcpyHostToDevice);
  kern<<<(n * n + 127) / 128, 128>>>(d_x, n, d_pair, d_cons);
  cudaError_t e = cudaGetLastError();
  if (e == cudaSuccess) e = cudaDeviceSynchronize();
  if (e != cudaSuccess) {
    std::printf("FAIL: kernel: %s\n", cudaGetErrorString(e));
    return 1;
  }
  std::vector<float> g_pair(np), g_cons(nc);
  cudaMemcpy(g_pair.data(), d_pair, np * sizeof(float), cudaMemcpyDeviceToHost);
  cudaMemcpy(g_cons.data(), d_cons, nc * sizeof(float), cudaMemcpyDeviceToHost);

  long bad = 0, checked = 0;
  float h[kPair > kConst ? kPair : kConst];
  for (int a = 0; a < n; ++a)
    for (int b = 0; b < n; ++b) {
      eval_pair(xs[a], xs[b], h);
      for (int f = 0; f < kPair; ++f, ++checked) {
        const float g = g_pair[(std::size_t(a) * n + b) * kPair + f];
        if (bits(g) != bits(h[f])) {
          if (bad < 40)
            std::printf("MISMATCH %s with a = %08x, b = %08x: GPU %08x, CPU %08x\n", kPairName[f], in_bits[a],
                        in_bits[b], bits(g), bits(h[f]));
          ++bad;
        }
      }
    }
  for (int a = 0; a < n; ++a) {
    eval_const(xs[a], h);
    for (int f = 0; f < kConst; ++f, ++checked) {
      const float g = g_cons[std::size_t(a) * kConst + f];
      if (bits(g) != bits(h[f])) {
        if (bad < 40)
          std::printf("MISMATCH %s with x = %08x: GPU %08x, CPU %08x\n", kConstName[f], in_bits[a], bits(g),
                      bits(h[f]));
        ++bad;
      }
    }
  }
  cudaFree(d_x);
  cudaFree(d_pair);
  cudaFree(d_cons);
  std::printf("%ld results compared (%d inputs, %d two-variable forms, %d constant forms): %ld differ\n", checked, n,
              kPair, kConst, bad);
  if (checked != long(n) * n * kPair + long(n) * kConst) {
    std::printf("FAIL: not every result was compared\n");
    return 1;
  }
  return bad ? 1 : 0;
}
