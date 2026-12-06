// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The CPPWRF core functions that CPPWRF's Noah-MP kernel calls (CPPWRF 0ba7a753 src/core/backend.hpp:65-195,
// 197-215, 242-251 and the Noah-MP fatal codes of :1111-1132), on CPPMPAS's libm (core/libm.hpp) and kernel_fail.
// rpow / rexp / rlog are glibc's scalar pow / exp / log of the working precision (powf / expf / logf in the FP32
// build; CPPWRF's CPPWRF_GLIBC_MATH path), rpow2c(x) is x * x (gcc folds x**2.0 in the reference build), powi is libgcc's __powidf2, and vm:: is
// CPPWRF's libmvec lane rule (lane(i, n): libmvec's 2-lane call for the pairs of iterations from the first, the scalar
// call for an odd last iteration and a 1-trip loop).
#include "core/backend.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/precision.hpp"

namespace cppmpas::phys::noahmp {

using ::cppmpas::sel_max;
using ::cppmpas::sel_min;

CPPMPAS_HD inline real rpow(real a, real b) { return ::cppmpas::libm::pow(a, b); }
CPPMPAS_HD inline real rexp(real a) { return ::cppmpas::libm::exp(a); }
CPPMPAS_HD inline real rlog(real a) { return ::cppmpas::libm::log(a); }
template <typename T>
CPPMPAS_HD inline T rpow2c(T a) {
  return a * a;
}
template <typename T>
CPPMPAS_HD inline T powi(T x, int m) {
  unsigned int n = m < 0 ? 0u - unsigned(m) : unsigned(m);
  T y = (n % 2) ? x : T(1);
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? T(1) / y : y;
}
namespace vm {
#if defined(CPPMPAS_SINGLE_PRECISION)
// MPAS's single-precision build (objdump of the mpas-8.4.2-single asset): the same loops call libmvec's 4-lane float
// functions for iterations 0 .. 4*(n/4)-1 and the scalar one for the n mod 4 last (libm::mvec_lane): soilwatermain's
// _ZGVbN4v_expf (SoilWaterMainMod.F90), snowthermalproperty's _ZGVbN4vv_powf, the MOST routines' one _ZGVbN4v_logf
// of four logarithms (kMostLogN)
CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }
#else
CPPMPAS_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }
#endif
CPPMPAS_HD inline real log(real a, int i, int n) {
  return lane(i, n) ? ::cppmpas::libm::mvec_log(a) : ::cppmpas::libm::log(a);
}
CPPMPAS_HD inline real exp(real a, int i, int n) {
  return lane(i, n) ? ::cppmpas::libm::mvec_exp(a) : ::cppmpas::libm::exp(a);
}
CPPMPAS_HD inline real pow(real a, real b, int i, int n) {
  return lane(i, n) ? ::cppmpas::libm::mvec_pow(a, b) : ::cppmpas::libm::pow(a, b);
}
}  // namespace vm

// The `stop` statements of MPAS's Noah-MP (physics_noahmp/src): MPAS's executable ends there; CPPMPAS throws
// cppmpas::Error with the same message (on the device: kernel_fail, which the launch rethrows)
enum FatalCode {
  kFatalNoahmpWater = 8,            // BalanceErrorCheckMod.F90:151, BalanceErrorCheckGlacierMod.F90:92
  kFatalNoahmpSolar = 9,            // BalanceErrorCheckMod.F90:227, BalanceErrorCheckGlacierMod.F90:142
  kFatalNoahmpEnergy = 10,          // BalanceErrorCheckMod.F90:248
  kFatalNoahmpLongwave = 11,        // EnergyMainMod.F90:295, EnergyMainGlacierMod.F90:136
  kFatalNoahmpZeroPlane = 12,       // SurfaceEnergyFluxVegetatedMod.F90:209
  kFatalNoahmpRefHeightCanopy = 13, // ResistanceAboveCanopyMostMod.F90:77
  kFatalNoahmpRefHeightBare = 14,   // ResistanceBareGroundMostMod.F90:78
  kFatalNoahmpGlacierEnergy = 15,   // BalanceErrorCheckGlacierMod.F90:156
};
CPPMPAS_HD inline void raise_fatal(int code) {
  const char* m = code == kFatalNoahmpWater          ? "Noah-MP: Error: Water budget problem in NoahMP LSM"
                  : code == kFatalNoahmpSolar        ? "Noah-MP: Error: Solar radiation budget problem in NoahMP LSM"
                  : code == kFatalNoahmpEnergy       ? "Noah-MP: Error: Energy budget problem in NoahMP LSM"
                  : code == kFatalNoahmpLongwave     ? "Noah-MP: Error: Longwave radiation budget problem in NoahMP LSM"
                  : code == kFatalNoahmpZeroPlane    ? "Noah-MP: Error: ZeroPlaneDisp problem in NoahMP LSM"
                  : code == kFatalNoahmpRefHeightCanopy ? "Noah-MP: Error in ResistanceAboveCanopyMostMod.F90"
                  : code == kFatalNoahmpRefHeightBare   ? "Noah-MP: Error in ResistanceBareGroundMostMod.F90"
                  : code == kFatalNoahmpGlacierEnergy
                      ? "Noah-MP: Error: Surface energy budget problem in NoahMP LSM"
                      : "Noah-MP: fatal error";
  ::cppmpas::kernel_fail(m);
}

}  // namespace cppmpas::phys::noahmp
