// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// cal_cldfra3, find_cloudLayers, adjust_cloudIce, adjust_cloudH2O and adjust_cloudFinal of
// physics_wrf/module_mp_thompson_cldfra3.F (CF3, MPAS v8.4.2: WRF 3.8.1's Thompson cloud fraction, without the
// random perturbation), the scheme of config_radt_cld_scheme = 'cld_fraction_thompson', statement by statement for
// one column i (cal_cldfra3's loops over i are independent: the k, i loop of CF3:95-139 sets column i from column i's
// values only, and CF3:143-182 calls find_cloudLayers on column i's copies).
//
// Reference object code (bin/atmosphere_model, sha256 524a1cf4...): __module_mp_thompson_cldfra3_MOD_cal_cldfra3
// (find_cloudLayers and the adjust_* routines inlined) calls rslf and rsif (mpas_atmphys_functions, not inlined:
// physics/mpas_atmphys_microphysics.cpp) and pow@plt five times (CF3:214, 221, 223, 242, 243, all scalar: no
// libmvec call, no FMA, no ymm register). SQRT is sqrtsd.
//
// MPAS's oddities, kept as they are:
//  * CF3:326 `k = min(k_m12C, k_m12C+2)` is k_m12C (the comment of CF3:13-15 meant min(kte, k_m12C+2));
//  * the ELSE branches of CF3:314-317 and CF3:352-355 test and change level k_cldb, which a clear level does not
//    move: k_tropo before the first cloud layer (also in the water loop, CF3:322), the bottom of the last layer
//    after it;
//  * CF3:101-103: a resolved cloud sets qvsat = qv (with qi >= 1.E-7, not >), the qvs1d adjust_cloud* read;
//  * 273.16 (CF3:106, 215-216), not 273.15;
//  * CF3:239-250: without a tropopause the DO ends with k = kts-1 and k_tropo = kts+2; CF3:270-273: without a
//    stable layer the DO ends with k = max(k_m12C+1, kbot) (k = kbot when it runs no iteration);
//  * kmid (CF3:399, 443), debug_flag and k_m40C are unused and left out (k_m40C changes nothing).
// Products are evaluated left to right as written (gridkm*gridkm*gridkm*0.5, 0.1*cfr(k)*iwc, cfr(k)*cfr(k)*lwc,
// max_iwc*this_dz/tdz). MIN / MAX: gfortran 14 emits MIN_EXPR / MAX_EXPR, whose operand order at a tie of +0 / -0 or
// a NaN is the compiler's choice per site; each is written as the object code's minsd / maxsd (a < b ? a : b with a
// the destination register) through sel_lt / sel_gt (core/minmax.hpp): RHUM = 0.9999 < r ? 0.9999 : r (CF3:118) and
// s < r ? s : r (CF3:130) with r = qv/qvsat, every other site x < c ? x : c / x > c ? x : c.
#include <cmath>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/precision.hpp"
#include "physics/mpas_atmphys_microphysics.hpp"

namespace cppmpas::phys::cldfra3 {

inline constexpr int kMaxLevels = 128;  // nVertLevels <= kMaxLevels (driver_cloudiness)
inline constexpr int kColumnLevels = kMaxLevels + 1;  // a column array, 1-based (index 0 unused)

// CF3:384-425. Arrays 1-based (a[k], k = kts..kte).
CPPMPAS_HD inline void adjust_cloudIce(const real* cfr, real* qi, const real* qs, const real* qvs, const real* T,
                                       const real* Rho, const real* dz, real entr, int k1, int k2) {
  real tdz = real(0.);
  for (int k = k1; k <= k2; ++k) tdz = tdz + dz[k];
  const real max_iwc = std::fabs(qvs[k2 - 1] - qvs[k1]);
  real iwp_exists = real(0.);
  for (int k = k1; k <= k2; ++k) iwp_exists = iwp_exists + (qi[k] + qs[k]) * Rho[k] * dz[k];
  if (iwp_exists > real(1.0)) return;
  real this_dz = real(0.0);
  for (int k = k1; k <= k2; ++k) {
    if (k == k1) {
      this_dz = this_dz + real(0.5) * dz[k];
    } else {
      this_dz = this_dz + dz[k];
    }
    const real this_iwc = max_iwc * this_dz / tdz;
    const real iwc = sel_gt(this_iwc * (real(1.) - entr), real(1.E-6));
    if (cfr[k] > real(0.01) && cfr[k] < real(0.99) && T[k] >= real(203.16)) {
      qi[k] = qi[k] + real(0.1) * cfr[k] * iwc;
    } else if (qi[k] < real(1.E-5) && cfr[k] >= real(0.99) && T[k] >= real(203.16)) {
      qi[k] = qi[k] + real(0.01) * iwc;
    }
  }
}

// CF3:429-469
CPPMPAS_HD inline void adjust_cloudH2O(const real* cfr, real* qc, const real* qvs, const real* T, const real* Rho,
                                       const real* dz, real entr, int k1, int k2) {
  real tdz = real(0.);
  for (int k = k1; k <= k2; ++k) tdz = tdz + dz[k];
  const real max_lwc = std::fabs(qvs[k2 - 1] - qvs[k1]);
  real lwp_exists = real(0.);
  for (int k = k1; k <= k2; ++k) lwp_exists = lwp_exists + qc[k] * Rho[k] * dz[k];
  if (lwp_exists > real(1.0)) return;
  real this_dz = real(0.0);
  for (int k = k1; k <= k2; ++k) {
    if (k == k1) {
      this_dz = this_dz + real(0.5) * dz[k];
    } else {
      this_dz = this_dz + dz[k];
    }
    const real this_lwc = max_lwc * this_dz / tdz;
    const real lwc = sel_gt(this_lwc * (real(1.) - entr), real(1.E-6));
    if (cfr[k] > real(0.01) && cfr[k] < real(0.99) && T[k] < real(298.16) && T[k] >= real(253.16)) {
      qc[k] = qc[k] + cfr[k] * cfr[k] * lwc;
    } else if (cfr[k] >= real(0.99) && qc[k] < real(1.E-5) && T[k] < real(298.16) && T[k] >= real(253.16)) {
      qc[k] = qc[k] + real(0.1) * lwc;
    }
  }
}

// CF3:476-518
CPPMPAS_HD inline void adjust_cloudFinal(const real* cfr, real* qc, real* qi, const real* Rho, const real* dz, int kts,
                                         int k_tropo) {
  real lwp = real(0.);
  for (int k = kts; k <= k_tropo; ++k)
    if (cfr[k] > real(0.01) && cfr[k] < real(0.99)) lwp = lwp + qc[k] * Rho[k] * dz[k];
  real iwp = real(0.);
  for (int k = kts; k <= k_tropo; ++k)
    if (cfr[k] > real(0.01) && cfr[k] < real(0.99)) iwp = iwp + qi[k] * Rho[k] * dz[k];
  if (lwp > real(1.0)) {
    const real xfac = real(1.) / lwp;
    for (int k = kts; k <= k_tropo; ++k)
      if (cfr[k] > real(0.01) && cfr[k] < real(0.99)) qc[k] = qc[k] * xfac;
  }
  if (iwp > real(1.0)) {
    const real xfac = real(1.) / iwp;
    for (int k = kts; k <= k_tropo; ++k)
      if (cfr[k] > real(0.01) && cfr[k] < real(0.99)) qi[k] = qi[k] * xfac;
  }
}

// CF3:191-380 (debugfl unused). theta and dz: the routine's local arrays (kts..kte), passed in by the caller.
CPPMPAS_HD inline void find_cloudLayers(const real* qvs1d, real* cfr1d, const real* T1d, const real* P1d,
                                        const real* R1d, real entrmnt, real* qc1d, real* qi1d, real* qs1d, int kts,
                                        int kte, real* theta, real* dz) {
  int k_m12C = 0;
  int k;
  for (k = kte; k >= kts; --k) {  // CF3:213-217
    theta[k] = T1d[k] * libm::pow(real(100000.0) / P1d[k], real(287.05) / real(1004.));
    if (T1d[k] - real(273.16) > -real(12.0)) k_m12C = k_m12C > k ? k_m12C : k;
  }
  if (k_m12C <= kts) k_m12C = kts;

  real Z2 = real(44307.692) * (real(1.0) - libm::pow(P1d[kte] / real(101325.), real(0.190)));  // CF3:221-227
  for (k = kte - 1; k >= kts; --k) {
    const real Z1 = real(44307.692) * (real(1.0) - libm::pow(P1d[k] / real(101325.), real(0.190)));
    dz[k + 1] = Z2 - Z1;
    Z2 = Z1;
  }
  dz[kts] = dz[kts + 1];

  for (k = kte - 3; k >= kts; --k) {  // CF3:239-249
    const real theta1 = theta[k];
    const real theta2 = theta[k + 2];
    const real ht1 = real(44307.692) * (real(1.0) - libm::pow(P1d[k] / real(101325.), real(0.190)));
    const real ht2 = real(44307.692) * (real(1.0) - libm::pow(P1d[k + 2] / real(101325.), real(0.190)));
    if ((((theta2 - theta1) / (ht2 - ht1)) < real(10.) / real(1500.)) && (ht1 < real(19000.)) && (ht1 > real(4000.))) break;  // goto 86
  }
  const int k_tropo = kts + 2 > k + 2 ? kts + 2 : k + 2;  // CF3:250

  for (k = k_tropo + 1; k <= kte; ++k)  // CF3:259-263
    if (cfr1d[k] > real(0.0) && cfr1d[k] < real(0.999)) cfr1d[k] = real(0.);

  int kbot = kts + 2;  // CF3:269-276
  for (k = kbot; k <= k_m12C; ++k)
    if ((theta[k] - theta[k - 1]) > real(0.05E-3) * dz[k]) break;  // EXIT
  kbot = kts + 1 > k - 2 ? kts + 1 : k - 2;
  for (k = kts; k <= kbot; ++k)
    if (cfr1d[k] > real(0.0) && cfr1d[k] < real(0.999)) cfr1d[k] = real(0.);

  int k_cldb = k_tropo;  // CF3:285-319
  bool in_cloud = false;
  k = k_tropo;
  while (!in_cloud && k > k_m12C) {
    int k_cldt = 0;
    if (cfr1d[k] >= real(0.01)) {
      in_cloud = true;
      k_cldt = k_cldt > k ? k_cldt : k;
    }
    if (in_cloud) {
      for (int k2 = k_cldt - 1; k2 >= k_m12C; --k2) {
        if (cfr1d[k2] < real(0.01) || k2 == k_m12C) {
          k_cldb = k2 + 1;
          break;  // goto 87
        }
      }
      in_cloud = false;
    }
    if ((k_cldt - k_cldb + 1) >= 2) {
      adjust_cloudIce(cfr1d, qi1d, qs1d, qvs1d, T1d, R1d, dz, entrmnt, k_cldb, k_cldt);
      k = k_cldb;
    } else {
      if (cfr1d[k_cldb] > 0 && qi1d[k_cldb] < real(1.E-6)) qi1d[k_cldb] = real(1.E-5) * cfr1d[k_cldb];
    }
    k = k - 1;
  }

  k_cldb = k_tropo;  // CF3:322-357
  in_cloud = false;
  k = k_m12C < k_m12C + 2 ? k_m12C : k_m12C + 2;  // CF3:326, MPAS's min(k_m12C, k_m12C+2)
  while (!in_cloud && k > kbot) {
    int k_cldt = 0;
    if (cfr1d[k] >= real(0.01)) {
      in_cloud = true;
      k_cldt = k_cldt > k ? k_cldt : k;
    }
    if (in_cloud) {
      for (int k2 = k_cldt - 1; k2 >= kbot; --k2) {
        if (cfr1d[k2] < real(0.01) || k2 == kbot) {
          k_cldb = k2 + 1;
          break;  // goto 88
        }
      }
      in_cloud = false;
    }
    if ((k_cldt - k_cldb + 1) >= 2) {
      adjust_cloudH2O(cfr1d, qc1d, qvs1d, T1d, R1d, dz, entrmnt, k_cldb, k_cldt);
      k = k_cldb;
    } else {
      if (cfr1d[k_cldb] > 0 && qc1d[k_cldb] < real(1.E-6)) qc1d[k_cldb] = real(1.E-5) * cfr1d[k_cldb];
    }
    k = k - 1;
  }

  adjust_cloudFinal(cfr1d, qc1d, qi1d, R1d, dz, kts, k_tropo);  // CF3:362
}

// CF3:88-139 for column i: RH_00L / RH_00O (CF3:88-93) and the cloud fraction and qvsat of every level
// (qvsat(k) into qvs1d, cldfra into cfr1d: CF3:157-159 copies them unchanged). qv, qc, qi, qs, p, t: column i's
// levels 1..kte. gridkm: dx_p(i).
CPPMPAS_HD inline void cldfra3_levels(int kts, int kte, const real* qv, const real* qc, const real* qi, const real* qs,
                                      const real* p, const real* t, real xland, real gridkm, real* cfr1d,
                                      real* qvs1d) {
  const real RH_00L = real(0.781) + std::sqrt(real(1.) / (real(35.0) + gridkm * gridkm * gridkm * real(0.5)));
  const real RH_00O = real(0.831) + std::sqrt(real(1.) / (real(70.0) + gridkm * gridkm * gridkm * real(0.5)));
  for (int k = kts; k <= kte; ++k) {
    cfr1d[k] = real(0.0);
    if (qc[k] > real(1.E-6) || qi[k] >= real(1.E-7) || qs[k] > real(1.E-5)) {
      cfr1d[k] = real(1.0);
      qvs1d[k] = qv[k];
    } else {
      const real TK = t[k];
      const real TC = TK - real(273.16);
      const real qvsw = rslf(p[k], TK);
      const real qvsi = rsif(p[k], TK);
      if (TC >= -real(12.0)) {
        qvs1d[k] = qvsw;
      } else if (TC < -real(20.0)) {
        qvs1d[k] = qvsi;
      } else {
        qvs1d[k] = qvsw - (qvsw - qvsi) * (-real(12.0) - TC) / (-real(12.0) + real(20.));
      }
      real RHUM = sel_gt(sel_lt(real(0.9999), qv[k] / qvs1d[k]), real(0.01));
      real RH_00;
      if ((xland - real(1.5)) > real(0.)) {  // ocean
        RH_00 = RH_00O;
      } else {  // land
        RH_00 = RH_00L;
      }
      if (TC >= -real(12.0)) {
        RHUM = sel_lt(RHUM, real(0.999));
        cfr1d[k] = sel_gt(real(1.0) - std::sqrt((real(1.0) - RHUM) / (real(1.) - RH_00)), real(0.0));
      } else if (TC < -real(12.) && TC > -real(70.) && RHUM > RH_00O) {
        RHUM = sel_gt(sel_lt(qvsw / qvsi - real(1.E-6), qv[k] / qvs1d[k]), real(0.01));
        const real RHI_max = sel_gt(RHUM + real(1.E-6), qvsw / qvsi);
        cfr1d[k] = sel_gt(real(1.0) - std::sqrt((RHI_max - RHUM) / (RHI_max - RH_00O)), real(0.));
      }
      cfr1d[k] = sel_lt(cfr1d[k], real(0.90));
    }
  }
}

}  // namespace cppmpas::phys::cldfra3
