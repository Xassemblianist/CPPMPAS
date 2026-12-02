// SPDX-License-Identifier: GPL-3.0-or-later AND Apache-2.0
// Ported to C++ by CPPMPAS from NOAA-GSL/UGWP (tag MPAS_20241223 = c1c893e), Copyright 2026, NOAA, UCAR/NCAR
// CU/CIRES, licensed under the Apache License, Version 2.0 (licenses/Apache-2.0.txt, THIRD_PARTY.md).
// See ugwp_ngw.hpp. NG = bl_ugwpv1_ngw.F, CM = cires_ugwpv1_module.F, CI = cires_ugwpv1_initialize.F,
// CT = cires_tauamf_data.F (NOAA-GSL/UGWP c1c893e); MC = MPAS v8.4.2 src/framework/mpas_constants.F.
#include "physics/ugwp_ngw.hpp"

#include <cmath>
#include <vector>

#include "core/error.hpp"
#include "core/libm.hpp"

namespace cppmpas::phys::ugwp_ngw {

namespace {

// CI:103-177 init_global_gwdis (kvg and kion; ktg and krad are not read by the run)
void init_global_gwdis(int levs, const std::vector<double>& zkm, const std::vector<double>& pmb, double pih,
                       double* kvg, double* kion) {
  const double vusurf = 2.e-5, hpmol = 7.0, kturbo = 100., zturbo = 130., zturw = 30.;
  const double alpha = 1. / 86400. / 15.;
  const double pa_alp = 750., tau_alp = 10.;
  const double kdrag = 1. / 86400. / 30.;
  const double ptop = pmb[levs];
  const double rtau_fv3 = 1. / 86400. / tau_alp;
  const double pih_dlog = pih / libm::log(pa_alp / ptop);
  double krad_k = 0.;
  for (int k = 1; k <= levs; ++k) {
    const double ae1 = zkm[k] / hpmol;
    const double vumol = vusurf * libm::exp(ae1);
    const double zt = (zkm[k] - zturbo) / zturw;
    const double ae2 = -(zt * zt);
    const double keddy = kturbo * libm::exp(ae2);
    kvg[k] = vumol + keddy;
    krad_k = alpha;
    const double ion_drag = kdrag;
    kion[k] = ion_drag;
    if (pmb[k] <= pa_alp) {
      const double sn = libm::sin(pih_dlog * libm::log(pa_alp / pmb[k]));
      const double rf_fv3 = rtau_fv3 * (sn * sn);
      krad_k = krad_k + rf_fv3;
      kion[k] = kion[k] + rf_fv3;
    }
  }
  (void)krad_k;
  kion[levs + 1] = kion[levs];
  kvg[levs + 1] = kvg[levs];
}

}  // namespace

void ugwpv1_ngw_init(const double* lat_r, int n_lat, int levs, double dtp, const double* rdzw, const double* dzu,
                     int ntau_d1y, double knob_ugwp_tauamp, const double* ugwp_taulat, int* jindx1_tau,
                     int* jindx2_tau, double* ddy_j1tau, double* ddy_j2tau, NgwState& s) {
  if (levs < 4 || levs > kMaxLevels) throw Error("ugwpv1_ngw_init: nVertLevels outside 4..128");
  (void)dtp;  // rcpdt = rcpd/dtp (NG:146) is not read by the run
  s = NgwState{};
  s.levs = levs;
  // MC:43-50 (mpas_constants)
  const double pii = 3.141592653589793, gravity = 9.80616, omega = 7.29212e-5, rgas = 287.0, rv_moist = 461.6;
  const double cp = 7.0 * rgas / 2.0;
  // NG:84-146
  s.pi = pii;
  s.grav = gravity;
  const double omega1 = omega, cpd = cp, rd = rgas, rv = rv_moist;
  s.fv = rv / rd - 1.;
  s.rgrav = 1. / s.grav;
  s.rdi = 1. / rd;
  s.rcpd = 1. / cpd;
  s.gor = s.grav / rd;
  const double grcp = s.grav * s.rcpd;
  s.rcpdl = cpd * s.rgrav;
  s.grav2cpd = s.grav * grcp;
  s.pi2 = 2. * s.pi;
  const double pih = .5 * s.pi;
  s.rad_to_deg = 180.0 / s.pi;
  s.deg_to_rad = s.pi / 180.0;
  s.bnv2min = (s.pi2 / 1800.) * (s.pi2 / 1800.);
  s.bnv2max = (s.pi2 / 30.) * (s.pi2 / 30.);
  s.dw2min = 1.0;
  s.omega2 = 2. * omega1;
  const double hpscale = 7000.;
  s.rhp = 1. / hpscale;
  const double rhp2 = 0.5 * s.rhp;
  (void)rhp2;
  s.rh4 = 0.25 * s.rhp;
  s.mkzmin = s.pi2 / 80.0e3;
  s.mkz2min = s.mkzmin * s.mkzmin;
  const double mkzmax = s.pi2 / 500.;
  s.cdmin = 2.e-2 / mkzmax;
  // NG:150-153
  std::vector<double> zu(levs + 1);
  zu[1] = 0.5 / rdzw[0];
  for (int k = 2; k <= levs; ++k) zu[k] = zu[k - 1] + dzu[k - 1];

  // NG:155 -> CM:144-296 cires_ugwpv1_init(levs, zu, p0_std = 101325, dtp, knob_ugwp_tauamp)
  const double pref = 101325.;
  const double knob_ugwp_palaunch = 275.e2, knob_ugwp_lzmax = 15.750e3, knob_ugwp_lzstar = 2.0e3,
               knob_ugwp_lzmin = 0.75e3, knob_ugwp_taumin = 0.25e-3, knob_ugwp_lhmet = 200.e3;
  const int knob_ugwp_nslope = 1;
  std::vector<double> zkm(levs + 1), pmb(levs + 1);
  for (int k = 1; k <= levs; ++k) {  // CM:195-198 (2-lane exp in pairs from k = 1)
    zkm[k] = 0.001 * zu[k];
    const double x = -zu[k] / hpscale;
    pmb[k] = pref * (vector_lane(k - 1, levs) ? libm::mvec_exp(x) : libm::exp(x));
  }
  // CM:203-207: knob_ugwp_palaunch = 27500 <= 900 hPa
  int k = levs;
  for (; k >= 1; --k)
    if (pmb[k] > knob_ugwp_palaunch) break;
  s.launch_level = c_max(k - 1, 5);  // CM:213
  init_global_gwdis(levs, zkm, pmb, pih, s.kvg, s.kion);  // CM:221
  // CM:235-261: the physics-based sources' tables (init_okw_gws, init_fjet_gws, init_conv_gws) are not read by the
  // solver of knob_ugwp_solver = 2
  // CM:275-293 (knob_ugwp_solver = 2)
  s.nslope = knob_ugwp_nslope;
  const double lzstar = knob_ugwp_lzstar, lzmax = knob_ugwp_lzmax, lzmin = knob_ugwp_lzmin,
               lhmet = knob_ugwp_lhmet;
  s.tamp_mpa = knob_ugwp_tauamp;
  s.tau_min = knob_ugwp_taumin;
  const double kxw = s.pi2 / lhmet;
  s.psrc = knob_ugwp_palaunch;
  // CI:508-675 initsolv_wmsdis(25, 4, 0, 1.0, .true., kxw, version 1)
  const int nwav = kNwav, nazd = kNazd;
  s.gw_eff = 1.0;  // knob_ugwp_effac(2)
  s.v_kxw = kxw;
  s.rv_kxw = 1. / s.v_kxw;
  const double zang = s.pi2 / double(nazd);
  double znorm = 0.0;
  for (int iazi = 1; iazi <= nazd; ++iazi) {  // CI:576-581 (sincos@plt)
    const double zang1 = double(iazi - 1) * zang;
    libm::sincos(zang1, &s.zsinang[iazi], &s.zcosang[iazi]);
    znorm = znorm + std::fabs(s.zcosang[iazi]);
  }
  s.zaz_fct = 2.0 / znorm;
  s.zms = s.pi2 / lzstar;
  // CI:621-641 version 1 (CI:606-615 are overwritten)
  const double bnfix = 6.28 / 300.;
  const double dlzmet = (lzmax - lzmin) / double(nwav - 1);
  for (int inc = 1; inc <= nwav; ++inc) {
    const double lzmet = lzmin + double(inc - 1) * dlzmet;
    s.zci[inc] = lzmet / (s.pi2 / bnfix);
  }
  const double zdx = (s.zci[nwav] - s.zci[1]) / double(nwav - 1);
  for (int inc = 1; inc <= nwav; ++inc) s.zdci[inc] = zdx;

  // NG:157-158 -> CT:13-56 cires_indx_ugwp
  for (int j = 1; j <= n_lat; ++j) {
    const double dlat = s.rad_to_deg * lat_r[j - 1];
    int j2 = ntau_d1y;
    for (int i = 1; i <= ntau_d1y; ++i) {
      if (dlat < ugwp_taulat[i - 1]) {
        j2 = i;
        break;
      }
    }
    j2 = c_min(j2, ntau_d1y);
    const int j1 = c_max(j2 - 1, 1);
    double w2;
    if (j1 != j2)
      w2 = (dlat - ugwp_taulat[j1 - 1]) / (ugwp_taulat[j2 - 1] - ugwp_taulat[j1 - 1]);
    else
      w2 = 1.0;
    jindx2_tau[j - 1] = j2;
    jindx1_tau[j - 1] = j1;
    ddy_j2tau[j - 1] = w2;
    ddy_j1tau[j - 1] = 1.0 - w2;
  }
}

TauTime tau_amf_time(double fddd, int ntau_d2t, const double* days_limb) {
  TauTime t;
  int it2 = 0;
  bool found = false;
  for (int iday = 1; iday <= ntau_d2t; ++iday) {  // CT:82-87
    if (fddd < days_limb[iday - 1]) {
      it2 = iday;
      found = true;
      break;
    }
  }
  if (!found)
    throw Error("tau_amf_interp: the day of year is not before the last DAYS of ugwp_limb_tau.nc (MPAS leaves it2 "
                "undefined)");
  it2 = c_min(it2, ntau_d2t);  // CT:89-90
  const int it1 = c_max(it2 - 1, 1);
  t.it1 = it1;
  t.it2 = it2;
  t.w2 = (fddd - days_limb[it1 - 1]) / (days_limb[it2 - 1] - days_limb[it1 - 1]);  // CT:100-101
  t.w1 = 1.0 - t.w2;
  return t;
}

}  // namespace cppmpas::phys::ugwp_ngw
