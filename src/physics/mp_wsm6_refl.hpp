// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// refl10cm_wsm6 of MMM-physics a4baf7f mp_wsm6.F90 (MW6:2275-2444), the 10 cm radar reflectivity of one WSM6
// column, which MPAS's compute_radar_reflectivity calls (mpas_atmphys_driver_microphysics.F:713). Rayleigh
// scattering at 10 cm; melting snow / graupel below the melting level as water-coated ice spheres
// (rayleigh_soak_wetgraupel, physics/mp_radar.hpp).
// Taken from CPPWRF 7fac5bf src/phys/mp_wsm6/wsm6.hpp:2525-2649 (Wsm6ReflKernel, the same mp_wsm6.F90): the
// statements are CPPWRF's; the column comes in as arrays 1..kte (kts = 1) and the result is dBZ(k), not yet
// limited to -35 (MPAS's driver does that). REAL is double (-fdefault-real-8): CPPWRF's Real(...) casts vanish.
// Lanes as in the reference executable (__mp_wsm6_MOD_refl10cm_wsm6 0x498620): the first loop's pow / exp, the
// ze loop's pow and the melting loops' pow / exp are scalar (pow@plt, exp@plt); the final dBZ loop
// (MW6:2439-2441, k = kte down to kts) is vectorised: _ZGVbN2v_log10 on the pairs (kte, kte-1), (kte-2, kte-3),
// ..., an odd last k = kts (and a 1-trip loop) with log10@plt, the sum (ze_rain + ze_snow) + ze_graupel, times
// 1.d18, log10, times 10. No FMA, no ymm register, no single-precision conversion (sngl is the default REAL
// kind, real*8, in this build).
// The single-precision build (FP32, real = float: mpas-8.4.2-single __mp_wsm6_MOD_refl10cm_wsm6 0x4c5dd0) keeps the
// declared kinds: the real(kind_phys) arrays and scalars are float, ilamr ... n0_g, lamr ..., fmelt, eta, x, f_d and
// cback double, as CPPWRF's Wsm6ReflKernel<float> (CPPWRF 492d33c9 src/phys/mp_wsm6/wsm6.hpp) has them. Its calls:
// pow@plt for lamr / lams / lamg (a double base, the exponent 1./xcre(1) a float quotient), expf@plt for n0_s,
// pow@plt in the ze loop and the bins, exp@plt; the final dBZ loop takes the float sum, converts it to double, times
// 1.d18, and calls _ZGVbN2v_log10 twice per four levels from k = kte (j = kte - k < 4*(nz/4), vectorised for
// nz >= 4: cmp $0x2 on nz - 1 at 0x4c6764) and log10@plt for the rest (0x4c68db ...), times 10 in double,
// converted to float (cvtpd2ps).
#include "core/column_work.hpp"
#include "core/error.hpp"
#include "core/libm.hpp"
#include "physics/mp_radar.hpp"

namespace cppmpas::phys::wsm6 {

// mp_wsm6's module values refl10cm_wsm6 reads (MW6:16-43 parameters; pi, n0g from mp_wsm6_init: real(kind_phys)) and
// the radar tables mp_wsm6_init's radar_init call leaves (MW6:174-184)
struct Wsm6Radar {
  real n0r = real(8.e6), n0s = real(2.e6), n0smax = real(1.e11), alpha = real(.12), n0g = real(4.e6), pi = real(0.);
  radar::RadarTables t{};
};

// mp_wsm6_init MW6:102 (pi) and 174-184: xam_x = PI * den_x / 6., xbm = 3., xmu = 0., radar_init
inline Wsm6Radar wsm6_radar_init(real pi, real denr, real dens, real deng, real n0g) {
  Wsm6Radar r;
  r.pi = pi;
  r.n0g = n0g;
  r.t = radar::radar_init(pi * denr / real(6.), real(3.), real(0.), pi * dens / real(6.), real(3.), real(0.),
                          pi * deng / real(6.), real(3.), real(0.));
  return r;
}

inline constexpr int kReflMaxLevels = 128;

// the bytes of refl10cm_wsm6's column arrays in the column work buffer (InBuffer): l_qr, l_qs, l_qg, then temp ..
// ze_graupel (real), ilamr .. n0_g (double)
inline constexpr std::size_t kReflBytes =
    3 * column_bytes<bool>(kReflMaxLevels) + 7 * column_bytes<real>(kReflMaxLevels) +
    6 * column_bytes<double>(kReflMaxLevels);

// MW6:2275-2444 on the column qv1d ... p1d (1..kte), dBZ out (1..kte). MPAS parameter InBuffer (core/column_work.hpp
// column_store_for; default false = CPPWRF's kernel): the column arrays in the column work buffer (the cursor)
template <bool InBuffer = false>
CPPMPAS_HD inline void refl10cm_wsm6(const Wsm6Radar& w, const real* qv1d, const real* qr1d, const real* qs1d,
                                     const real* qg1d, const real* t1d, const real* p1d, real* dBZ, int kte,
                                     CPPMPAS_COLUMN_CURSOR = ColumnSlots()) {
  using radar::detail::c_max;
  using radar::detail::c_min;
  if (kte < 1 || kte > kReflMaxLevels) ::cppmpas::kernel_fail("refl10cm_wsm6: nVertLevels outside 1..128");
  const radar::RadarTables& t = w.t;
  const int nz = kte;
  constexpr real R = real(287.);
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, bool, l_qr, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, bool, l_qs, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, bool, l_qg, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, temp, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, rr, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, rs, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, rg, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, ze_rain, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, ze_snow, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, ze_graupel, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, double, ilamr, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, double, ilams, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, double, ilamg, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, double, n0_r, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, double, n0_s, kReflMaxLevels)
  CPPMPAS_COLUMN_ARRAY_IN(InBuffer, double, n0_g, kReflMaxLevels)
  for (int k = 0; k < nz; ++k) dBZ[k] = real(-35.0);  // MW6:2304-2306
  for (int k = 0; k < nz; ++k) {               // MW6:2311-2350
    temp[k] = t1d[k];
    const real temp_c = sel_lt(real(-0.001), temp[k] - real(273.15));
    const real qvk = sel_gt(real(1.e-10), qv1d[k]);
    const real pres = p1d[k];
    const real rho = real(0.622) * pres / (R * temp[k] * (qvk + real(0.622)));
    n0_r[k] = n0_s[k] = n0_g[k] = ilamr[k] = ilams[k] = ilamg[k] = 0.0;  // read only where l_q* is set
    if (qr1d[k] > real(1.e-9)) {
      rr[k] = qr1d[k] * rho;
      n0_r[k] = double(w.n0r);
      const double lamr = libm::pow(double(t.xam_r * t.xcrg[2]) * n0_r[k] / double(rr[k]), double(real(1.) / t.xcre[0]));
      ilamr[k] = 1. / lamr;
      l_qr[k] = true;
    } else {
      rr[k] = real(1.e-12);
      l_qr[k] = false;
    }
    if (qs1d[k] > real(1.e-9)) {
      rs[k] = qs1d[k] * rho;
      n0_s[k] = double(sel_lt(w.n0smax, w.n0s * libm::exp(-w.alpha * temp_c)));
      const double lams = libm::pow(double(t.xam_s * t.xcsg[2]) * n0_s[k] / double(rs[k]), double(real(1.) / t.xcse[0]));
      ilams[k] = 1. / lams;
      l_qs[k] = true;
    } else {
      rs[k] = real(1.e-12);
      l_qs[k] = false;
    }
    if (qg1d[k] > real(1.e-9)) {
      rg[k] = qg1d[k] * rho;
      n0_g[k] = double(w.n0g);
      const double lamg = libm::pow(double(t.xam_g * t.xcgg[2]) * n0_g[k] / double(rg[k]), double(real(1.) / t.xcge[0]));
      ilamg[k] = 1. / lamg;
      l_qg[k] = true;
    } else {
      rg[k] = real(1.e-12);
      l_qg[k] = false;
    }
  }
  // MW6:2355-2365: the level of the start of melting (k_0 the level above)
  bool melti = false;
  int k_0 = 0;
  for (int k = nz - 2; k >= 0; --k)
    if (temp[k] > real(273.15) && l_qr[k] && (l_qs[k + 1] || l_qg[k + 1])) {
      k_0 = k + 1 > k_0 ? k + 1 : k_0;
      melti = true;
      break;
    }
  // MW6:2373-2384: Rayleigh: rain at all temperatures, dry snow and graupel; the default REAL factors from the left
  // ((0.176/0.93)*(6.0/pi)*(6.0/pi)*(xam_s/900.0)*(xam_s/900.0)) times the double n0_s
  const real cs = real(0.176) / real(0.93) * (real(6.0) / w.pi) * (real(6.0) / w.pi) * (t.xam_s / real(900.0)) *
                  (t.xam_s / real(900.0));
  const real cg = real(0.176) / real(0.93) * (real(6.0) / w.pi) * (real(6.0) / w.pi) * (t.xam_g / real(900.0)) *
                  (t.xam_g / real(900.0));
  for (int k = 0; k < nz; ++k) {
    ze_rain[k] = real(1.e-22);
    ze_snow[k] = real(1.e-22);
    ze_graupel[k] = real(1.e-22);
    if (l_qr[k]) ze_rain[k] = real(n0_r[k] * double(t.xcrg[3]) * libm::pow(ilamr[k], double(t.xcre[3])));
    if (l_qs[k]) ze_snow[k] = real(double(cs) * n0_s[k] * double(t.xcsg[3]) * libm::pow(ilams[k], double(t.xcse[3])));
    if (l_qg[k]) ze_graupel[k] = real(double(cg) * n0_g[k] * double(t.xcgg[3]) * libm::pow(ilamg[k], double(t.xcge[3])));
  }
  // MW6:2395-2437: melting snow and graupel, the meltwater fraction from the amount at the melting level
  if (melti && k_0 >= 1) {
    for (int k = k_0 - 1; k >= 0; --k) {
      if (l_qs[k] && l_qs[k_0]) {
        const double fmelt_s = c_max(0.005, c_min(1.0 - double(rs[k] / rs[k_0]), 0.99));
        double eta = 0.0;
        const double lams = 1. / ilams[k];
        for (int n = 0; n < radar::nrbins; ++n) {
          const double x = double(t.xam_s) * libm::pow(t.xxDs[n], double(t.xbm_s));
          const double cback = radar::rayleigh_soak_wetgraupel(x, double(t.xocms), double(t.xobms), fmelt_s, t.m_w_0,
                                                               t.m_i_0, t.pi5, t.lamda4);
          const double f_d = n0_s[k] * libm::pow(t.xxDs[n], double(t.xmu_s)) * libm::exp(-lams * t.xxDs[n]);
          eta = eta + f_d * cback * t.simpson[n] * t.xdts[n];
        }
        ze_snow[k] = real(t.lamda4 / (t.pi5 * t.k_w) * eta);  // sngl(...)
      }
      if (l_qg[k] && l_qg[k_0]) {
        const double fmelt_g = c_max(0.005, c_min(1.0 - double(rg[k] / rg[k_0]), 0.99));
        double eta = 0.0;
        const double lamg = 1. / ilamg[k];
        for (int n = 0; n < radar::nrbins; ++n) {
          const double x = double(t.xam_g) * libm::pow(t.xxDg[n], double(t.xbm_g));
          const double cback = radar::rayleigh_soak_wetgraupel(x, double(t.xocmg), double(t.xobmg), fmelt_g, t.m_w_0,
                                                               t.m_i_0, t.pi5, t.lamda4);
          const double f_d = n0_g[k] * libm::pow(t.xxDg[n], double(t.xmu_g)) * libm::exp(-lamg * t.xxDg[n]);
          eta = eta + f_d * cback * t.simpson[n] * t.xdtg[n];
        }
        ze_graupel[k] = real(t.lamda4 / (t.pi5 * t.k_w) * eta);  // sngl(...)
      }
    }
  }
  // MW6:2439-2441, vectorised from k = kte: lane j = kte - k of nz (the 2-lane log10 of double precision in both
  // builds; FP64: pairs, FP32: two calls per four levels, libm::mvec_lane)
  for (int k = nz - 1; k >= 0; --k) {
    const int j = nz - 1 - k;
    const bool lane = libm::mvec_lane(j, nz);
    const double ze = double(ze_rain[k] + ze_snow[k] + ze_graupel[k]) * 1.e18;
    dBZ[k] = real(10. * (lane ? libm::mvec_log10(ze) : libm::log10(ze)));
  }
}

}  // namespace cppmpas::phys::wsm6
