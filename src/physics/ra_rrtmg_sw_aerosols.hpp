// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The RRTMG shortwave aerosol optics of mp_thompson_aerosols (aer_opt = 3), statement by statement, for one column:
//   gt_aod (physics_wrf/module_mp_thompson_aerosols.F:23-210, TA): the 550 nm optical depth of the water- and
//     ice-friendly aerosols nwfa / nifa per layer;
//   calc_aerosol_rrtmg_sw (physics_wrf/module_ra_rrtmg_sw_aerosols.F:70-451, SA) with MPAS's options
//     (mpas_atmphys_vars.F:667-681: taer_aod550_opt = 2, taer_angexp_opt = 3, taer_ssa_opt = 3, taer_asy_opt = 3,
//     aod5503d present, angexp2d / aerssa2d / aerasy2d absent): calc_relative_humidity (SA:890-921),
//     calc_spectral_aod_rrtmg_sw with aod550_3d (SA:453-607), calc_spectral_ssa_rrtmg_sw (SA:609-722) and
//     calc_spectral_asy_rrtmg_sw (SA:724-837). The unused options (fixed values, Angstrom exponents, aod_profiler)
//     are not reached with these options.
// The caller (mpas_atmphys_radiation.cpp, radiation_sw_from_MPAS RS:531-586) sums taod5502d in between.
//
// Reference object code (gfortran 14.2 -O3, as the reference build): gt_aod has no libm call besides RSLF
// (mpas_atmphys_functions, a call) and lround (NINT); its loop is not vectorised. calc_aerosol_rrtmg_sw inlines
// calc_relative_humidity, whose k loop (the innermost, stride ime) is vectorised: _ZGVbN2v_exp for the pairs
// (kts, kts+1), (kts+2, kts+3), ..., the scalar exp for an odd last k (and a 1-level column); its
// max(0., qv) / max(0., x) / min(99., x) are maxpd / minpd with the variable as destination (sel_gt / sel_lt here).
// The spectral interpolations have no libm call; the _ZGVbN2v_log / scalar log / pow calls of the object are the
// Angstrom-exponent and fixed-value options, which MPAS's options do not run. No FMA.
//
// The tables are the DATA statements and assignments of SA / TA, copied as written (with -fdefault-real-8 every
// literal is a double).
#include <cstddef>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/precision.hpp"

namespace cppmpas::phys {
CPPMPAS_HD real rslf(real p, real t);
}

namespace cppmpas::phys::aerosols {

inline constexpr int kBands = 14;  // N_BANDS (nbndsw)
#include "physics/ra_rrtmg_sw_aerosols_tables.inc"
#if defined(CPPMPAS_GPUCC)
// the device's copy (constant-initialised from the host one): the kernels index the tables at run time
static __device__ const AerosolTables kAerosolTablesDev = kAerosolTables;
#endif
CPPMPAS_HD inline const AerosolTables& tables() {
#if defined(CPPMPAS_DEVICE_CODE)
  return kAerosolTablesDev;
#else
  return kAerosolTables;
#endif
}

// gt_aod (TA:23-210) for layer k of one column: taod5503d = AOD_wfa + AOD_ifa
CPPMPAS_HD inline real gt_aod_layer(real p_phy, real dz8w, real t_phy, real qvapor, real nwfa, real nifa) {
  const real rhoa = p_phy / (real(287.) * t_phy);  // TA:139-176
  int t_idx = static_cast<int>(std::lround(real(10.999) - real(0.0333) * t_phy));
  t_idx = t_idx < 4 ? t_idx : 4;
  t_idx = 1 > t_idx ? 1 : t_idx;
  const real qvsat = rslf(p_phy, t_phy);
  const real RH = sel_lt(sel_gt(qvapor / qvsat * real(100.), real(10.1)), real(98.));  // MIN(98., MAX(10.1, ...))
  int RH_idx, RH_idx1, RH_idx2;
  real a_RH, b_RH, rh_d;
  if (RH < 60) {
    RH_idx1 = 1;
    RH_idx2 = 2;
  } else if (RH >= 60 && RH < 80) {
    a_RH = real(0.1);
    b_RH = -4;
    RH_idx = static_cast<int>(std::lround(a_RH * RH + b_RH));
    rh_d = RH - tables().rh_arr[RH_idx - 1];
    if (rh_d < 0) {
      RH_idx1 = RH_idx - 1;
      RH_idx2 = RH_idx;
    } else {
      RH_idx1 = RH_idx;
      RH_idx2 = RH_idx + 1;
      if (RH_idx2 > 8) {
        RH_idx2 = 8;
        RH_idx1 = 8 - 1;
      }
    }
  } else {
    a_RH = real(0.2);
    b_RH = -real(12.);
    RH_idx = static_cast<int>(std::lround(a_RH * RH + b_RH));
    RH_idx = 8 < RH_idx ? 8 : RH_idx;
    rh_d = RH - tables().rh_arr[RH_idx - 1];
    if (rh_d < 0) {
      RH_idx1 = RH_idx - 1;
      RH_idx2 = RH_idx;
    } else {
      RH_idx1 = RH_idx;
      RH_idx2 = RH_idx + 1;
      if (RH_idx2 > 8) {
        RH_idx2 = 8;
        RH_idx1 = 8 - 1;
      }
    }
  }
  const real r1 = tables().rh_arr[RH_idx1 - 1], r2 = tables().rh_arr[RH_idx2 - 1];
  const real rh_f = sel_gt(sel_lt((RH / (100 - RH) - r1 / (100 - r1)) / (r2 / (100 - r2) - r1 / (100 - r1)), real(1.0)), real(0.));
  const AerosolTables& T = tables();
  const auto L = [&](int r, int s) { return T.gt_aod_lookup[r - 1][t_idx - 1][s - 1]; };
  const real unit_bext1 = L(RH_idx1, 1) + (L(RH_idx2, 1) - L(RH_idx1, 1)) * rh_f;
  const real unit_bext3 = L(RH_idx1, 2) + (L(RH_idx2, 2) - L(RH_idx1, 2)) * rh_f;
  real ntemp = sel_gt(sel_lt(nwfa, real(99999.E6)), real(1.));
  const real aod_wfa = unit_bext1 * ntemp * dz8w * rhoa;
  ntemp = sel_gt(sel_lt(nifa, real(9999.E6)), real(0.01));
  const real aod_ifa = unit_bext3 * ntemp * dz8w * rhoa;
  return aod_wfa + aod_ifa;  // TA:198-204
}

// calc_relative_humidity (SA:890-921) for layer k (k = 1 .. kte, `lane`: a _ZGVbN2v_exp lane of the vectorised k loop)
CPPMPAS_HD inline real relative_humidity(real p, real t3d, real qv3d, bool lane) {
  const real tc = t3d - real(273.15);
  const real rv = sel_gt(qv3d, real(0.));
  const real x = (real(17.6) * tc) / (tc + real(243.5));
  const real es = real(6.112) * (lane ? libm::mvec_exp(x) : libm::exp(x));
  const real e = real(0.01) * rv * p / (rv + real(0.62197));
  return sel_lt(sel_gt(real(100.) * e / es, real(0.)), real(99.));
}

// The Lagrange weights of calc_spectral_*_rrtmg_sw (SA:563-578, 685-698, 800-813) for one relative humidity:
// ii the first rhs above rh, nodes imin = max(1, ii-3) .. imax = min(8, ii+2)
struct LagrangeNodes {
  int imin, imax;
  real lj[8];  // lj[jj-1] for jj = imin .. imax
};
CPPMPAS_HD inline LagrangeNodes lagrange(real rh) {
  constexpr int N_RH = 8, N_INT_POINTS = 4;
  const real* rhs = tables().rhs;
  int ii = 1;
  while ((ii <= N_RH) && (rh > rhs[ii - 1])) ii = ii + 1;
  LagrangeNodes n;
  n.imin = ii - N_INT_POINTS / 2 - 1;
  n.imin = 1 > n.imin ? 1 : n.imin;
  n.imax = ii + N_INT_POINTS / 2;
  n.imax = N_RH < n.imax ? N_RH : n.imax;
  for (int jj = n.imin; jj <= n.imax; ++jj) {
    real lj = real(1.);
    for (int k = n.imin; k <= n.imax; ++k)
      if (k != jj) lj = lj * (rh - rhs[k - 1]) / (rhs[jj - 1] - rhs[k - 1]);
    n.lj[jj - 1] = lj;
  }
  return n;
}

// calc_aerosol_rrtmg_sw (SA:70-451) for layer k of one column with MPAS's options: tauaer, ssaaer, asyaer of the 14
// bands from the relative humidity rh of the layer, the aerosol type aer_t (1 land, 3 water) and aod5503d of the layer
template <class Out>
CPPMPAS_HD inline void spectral_layer(real rh, int aer_t, real aod5503d, Out&& out) {
  const LagrangeNodes n = lagrange(rh);
  const AerosolTables& T = tables();
  for (int ib = 1; ib <= kBands; ++ib) {
    real tau = real(0.), ssa = real(0.), asy = real(0.);  // SA:567, 690, 805
    for (int jj = n.imin; jj <= n.imax; ++jj) {
      tau = tau + n.lj[jj - 1] * T.raod_lut[aer_t - 1][jj - 1][ib - 1] * aod5503d;
      ssa = ssa + n.lj[jj - 1] * T.ssa_lut[aer_t - 1][jj - 1][ib - 1];
      asy = asy + n.lj[jj - 1] * T.asy_lut[aer_t - 1][jj - 1][ib - 1];
    }
    out(ib, tau, ssa, asy);  // tauaer = aod550spc3d (SA:276-285)
  }
}

}  // namespace cppmpas::phys::aerosols
