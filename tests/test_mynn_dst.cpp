// SPDX-License-Identifier: GPL-3.0-or-later
// unit_mynn_dst_order (and _intel, built with -masm=intel; the unit_fp32_ ones in float): physics/bl_mynn.hpp's
// mul_dst and add_dst give a * b and a + b bit for bit on finite operands (+-0, subnormals, infinities included)
// and the first operand's NaN when both are NaNs (the destination of mulsd / addsd), whichever assembler dialect
// the compiler is told to use; and phim / phih of a NaN zet give MPAS's NaN (the opposite sign, nan_points.c).
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>

#include "physics/bl_mynn.hpp"

using cppmpas::real;
namespace my = cppmpas::phys::mynn;

namespace {
std::uint64_t bits(real x) {
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof x);
  return u;
}
real qnan(bool neg) {
  real r = std::numeric_limits<real>::quiet_NaN();
  return neg ? -r : r;  // the sign bit only (negation of a NaN)
}
}  // namespace

int main() {
  int bad = 0;
  const real v[] = {real(0.), -real(0.), real(1.), -real(2.5), real(3.0e-5), real(1.0e30), -real(7.25e-3),
                    std::numeric_limits<real>::denorm_min(), std::numeric_limits<real>::infinity(),
                    -std::numeric_limits<real>::infinity(), real(0.1), real(1.0) / real(3.0)};
  for (real a : v)
    for (real b : v) {
      volatile real va = a, vb = b;
      const real p = va * vb, s = va + vb;
      if (bits(my::mul_dst(a, b)) != bits(p)) {
        std::printf("FAIL mul_dst(%a, %a) = %a, a * b = %a\n", double(a), double(b), double(my::mul_dst(a, b)), double(p));
        ++bad;
      }
      if (bits(my::add_dst(a, b)) != bits(s)) {
        std::printf("FAIL add_dst(%a, %a) = %a, a + b = %a\n", double(a), double(b), double(my::add_dst(a, b)), double(s));
        ++bad;
      }
    }
  for (int n = 0; n < 2; ++n) {  // two NaNs: the first operand's
    const real a = qnan(n == 0), b = qnan(n == 1);
    if (bits(my::mul_dst(a, b)) != bits(a) || bits(my::add_dst(a, b)) != bits(a)) {
      std::printf("FAIL the NaN of mul_dst / add_dst(%016llx, %016llx) is not the first operand's\n",
                  (unsigned long long)bits(a), (unsigned long long)bits(b));
      ++bad;
    }
    if (bits(my::mul_dst(real(2.), a)) != bits(a) || bits(my::add_dst(a, real(2.))) != bits(a)) {
      std::printf("FAIL one NaN operand is not the result\n");
      ++bad;
    }
  }
  for (int n = 0; n < 2; ++n) {  // MPAS: phim(+NaN) = -NaN, phim(-NaN) = +NaN (BS:6375), phih as phim (BS:6427)
    const real z = qnan(n == 1), want = qnan(n == 0);
    if (bits(my::phim(z)) != bits(want) || bits(my::phih(z)) != bits(want)) {
      std::printf("FAIL phim / phih of the %s NaN: %016llx %016llx\n", n ? "negative" : "positive",
                  (unsigned long long)bits(my::phim(z)), (unsigned long long)bits(my::phih(z)));
      ++bad;
    }
  }
  std::printf("%s: mul_dst, add_dst and phim / phih NaNs %s\n", sizeof(real) == 8 ? "FP64" : "FP32", bad ? "FAIL" : "OK");
  return bad ? 1 : 0;
}
