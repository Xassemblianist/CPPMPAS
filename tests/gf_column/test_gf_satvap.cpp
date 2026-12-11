// SPDX-License-Identifier: GPL-3.0-or-later
// CPPMPAS's satvap (physics/cu_gf.hpp, GF:4126-4149) in the FP32 build on the binary32 temperatures of standard input
// (one bit pattern per line, an integer): one line "bits satvap-bits" each, as satvap_ref.F90 writes MPAS's
#include <cstdint>
#include <cstdio>
#include <cstring>

#include "physics/cu_gf.hpp"

int main() {
  static_assert(sizeof(cppmpas::real) == 4, "the FP32 build (real = float)");
  long long b = 0;
  while (std::scanf("%lld", &b) == 1) {
    const auto u = static_cast<std::uint32_t>(b);
    float t, e;
    std::memcpy(&t, &u, 4);
    e = cppmpas::phys::cu_gf::satvap(t);
    std::int32_t r;
    std::memcpy(&r, &e, 4);
    std::printf("%lld %d\n", b, r);
  }
  return 0;
}
