// SPDX-License-Identifier: GPL-3.0-or-later AND Apache-2.0
// Ported to C++ by CPPMPAS from NOAA-GSL/UGWP (tag MPAS_20241223 = c1c893e), Copyright 2026, NOAA, UCAR/NCAR
// CU/CIRES, licensed under the Apache License, Version 2.0 (licenses/Apache-2.0.txt, THIRD_PARTY.md).
#pragma once
// The non-stationary gravity wave drag of UGWP v1 (NOAA-GSL/UGWP tag MPAS_20241223 = c1c893e), statement by
// statement: ugwpv1_ngw_init and ugwpv1_ngw_run (bl_ugwpv1_ngw.F, NG), cires_ugwpv1_init and ngwflux_update
// (cires_ugwpv1_module.F, CM), init_global_gwdis and initsolv_wmsdis (cires_ugwpv1_initialize.F, CI),
// cires_indx_ugwp and tau_amf_interp (cires_tauamf_data.F, CT), slat_geos5_2020 (cires_ugwpv1_triggers.F, TR) and
// cires_ugwpv1_ngw_solv2 (cires_ugwpv1_solv2.F, CS).
//
// Reference object code (bin/atmosphere_model, sha256 524a1cf4...; each file compiled standalone with the reference
// flags has the reference's arithmetic opcode and call counts). No FMA, no ymm register. libm:
// - cires_ugwpv1_init: pmb(k) = pref*exp(-zu(k)/hpscale) (CM:195-198) is vectorised in pairs from k = 1:
//   _ZGVbN2v_exp on k = 1..2*(levs/2), the scalar exp@plt on the last k of an odd levs (levs = 1: scalar).
// - init_global_gwdis (an external procedure, init_global_gwdis_): scalar exp x2, log x2, sin.
// - initsolv_wmsdis: zcosang / zsinang by sincos@plt (CI:578-579); its exp loops (CI:597, 606-615) are dead (the
//   version 1 branch CI:621-641 overwrites zci and zdci).
// - solv2: sinlat (CS:228-230) vectorised in pairs from j = 1 (_ZGVbN2v_sin, the last j of an odd im scalar sin@plt,
//   im = 1 scalar); zgrow = exp(zmetk) in the loops CS:288-333 and CS:862-892 vectorised in pairs from jk = km1
//   (_ZGVbN2v_exp, the last jk of an odd count scalar exp@plt, one iteration scalar); scalar exp@plt for expdis
//   (CS:565) and the sponge (CS:661); zcin**nslope3 (CS:401) is scalar pow@plt. log(ze1/fluxs) (CS:639) is dead
//   (ze2 is not read before it is set again) and not called.
// Column order: every loop over j (columns) is a loop over independent columns; the module variable ilaunch, which
// the column loop sets (CS:252), is set before it is read in each column.
#include <cmath>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "physics/bl_gwdo.hpp"

namespace cppmpas::phys::ugwp_ngw {

inline constexpr int kMaxLevels = bl_gwdo::kMaxLevels;
inline constexpr int KM = kMaxLevels + 2;
inline constexpr int kNwav = 25;  // CI:457 incdim (knob_ugwp_wvspec(2) = 25, CM:56)
inline constexpr int kNazd = 4;   // knob_ugwp_azdir(2) = 4 (CM:57)
using bl_gwdo::c_max;
using bl_gwdo::c_min;

// The module state the run reads (ugwp_common, ugwp_wmsdis_init, cires_ugwpv1_module), set by ugwpv1_ngw_init.
// Trivially copyable: the column kernels capture it.
struct NgwState {
  int levs = 0;
  // ugwp_common (NG:84-149)
  double pi = 0, pi2 = 0, deg_to_rad = 0, rad_to_deg = 0, grav = 0, rgrav = 0, rdi = 0, rcpd = 0, gor = 0,
         rcpdl = 0, grav2cpd = 0, fv = 0, omega2 = 0, bnv2min = 0, bnv2max = 0, dw2min = 0, rhp = 0, rh4 = 0,
         mkzmin = 0, mkz2min = 0, cdmin = 0;
  // cires_ugwpv1_module (CM:27-71) and cires_ugwpv1_init
  double psrc = 0;  // knob_ugwp_palaunch
  int launch_level = 0;
  double kvg[KM] = {}, kion[KM] = {};  // 1..levs+1
  // ugwp_wmsdis_init (initsolv_wmsdis)
  double nslope = 0, tamp_mpa = 0, tau_min = 0, gw_eff = 0, v_kxw = 0, rv_kxw = 0, zms = 0, zaz_fct = 0;
  double zci[kNwav + 1] = {}, zdci[kNwav + 1] = {}, zcosang[kNazd + 1] = {}, zsinang[kNazd + 1] = {};
};

// NG:16-148 ugwpv1_ngw_init on the host: lat_r(1..n_lat) = latCell (MPAS passes the whole array, n_lat = nCells
// + 1; the driver passes n_lat = nCells: the garbage cell's jindx / ddy, never read, are not computed), rdzw / dzu (1..levs), the table latitudes ugwp_taulat(1..ntau_d1y); writes jindx1_tau, jindx2_tau,
// ddy_j1tau, ddy_j2tau (1..n_lat) and the state.
void ugwpv1_ngw_init(const double* lat_r, int n_lat, int levs, double dtp, const double* rdzw, const double* dzu,
                     int ntau_d1y, double knob_ugwp_tauamp, const double* ugwp_taulat, int* jindx1_tau,
                     int* jindx2_tau, double* ddy_j1tau, double* ddy_j2tau, NgwState& s);

// CT:59-112 tau_amf_interp: the time indices and weights of day fddd (the same for every column). Throws when MPAS's
// search finds no day after fddd (it2 is then undefined in the Fortran).
struct TauTime {
  int it1 = 0, it2 = 0;
  double w1 = 0, w2 = 0;
};
TauTime tau_amf_time(double fddd, int ntau_d2t, const double* days_limb);

// CT:103-109 for one column: tau_limb(j, it) at tau_limb[(it - 1) * ntau_d1y + j - 1]
CPPMPAS_HD inline double tau_amf_column(const TauTime& t, int j1, int j2, double ddy_j1, double ddy_j2,
                                        const double* tau_limb, int ntau_d1y) {
  auto tl = [&](int j, int it) { return tau_limb[(it - 1) * ntau_d1y + (j - 1)]; };
  const double tx1 = tl(j1, t.it1) * ddy_j1 + tl(j2, t.it1) * ddy_j2;
  const double tx2 = tl(j1, t.it2) * ddy_j1 + tl(j2, t.it2) * ddy_j2;
  return tx1 * t.w1 + t.w2 * tx2;
}

// TR:10-62 slat_geos5_2020 for one column (scalar exp@plt)
CPPMPAS_HD inline double slat_geos5_2020(double tau_amp, double xlatdeg) {
  const double fampqbo = 1.25, famp60S = 1.0, famp60N = 1.0, famp30 = 0.25, swid15 = 12.5, swid60S = 30.0,
               swid60N = 25.0;
  double flat_gw = 0., tem;
  const double latdeg = std::fabs(xlatdeg);
  if (latdeg < 15.3) {
    tem = (latdeg - 3.0) / swid15;
    flat_gw = fampqbo * libm::exp(-tem * tem);
    if (latdeg <= 3.0) flat_gw = fampqbo;
  } else if (latdeg < 31.0 && latdeg >= 15.3) {
    flat_gw = famp30;
  } else if (latdeg < 60.0 && latdeg >= 31.0) {
    tem = (latdeg - 60.0) / 23.0;
    flat_gw = famp60N * libm::exp(-tem * tem);
  } else if (latdeg >= 60.0) {
    tem = (latdeg - 60.0) / swid60N;
    flat_gw = famp60N * libm::exp(-tem * tem);
  } else {
    kernel_fail("slat_geos5_2020: a latitude MPAS leaves flat_gw undefined for (NaN)");
  }
  if (xlatdeg <= -31.0) {
    if (latdeg < 60.0 && latdeg >= 31.0) {
      tem = (latdeg - 60.0) / 23.0;
      flat_gw = famp60S * libm::exp(-tem * tem);
    }
    if (latdeg >= 60.0) {
      tem = (latdeg - 60.0) / swid60S;
      flat_gw = famp60S * libm::exp(-tem * tem);
    }
  }
  return tau_amp * flat_gw;
}

// CM:326-382 ngwflux_update for one column (w_merra = 1, w_rain = 1, metoum_rain = 0)
CPPMPAS_HD inline double ngwflux_update(double tau_ddd, double xlatd, double rain, double tau_ngw) {
  const double rain_max = 8.e-5, rain_lat = 41.0, rain_lim = 1.e-5;
  const double w_merra = 1.0, w_nomerra = 1. - w_merra, w_rain = 1.;
  const double mtau_rain = 1.e-3, ft_min = 0.5, ft_max = 2;
  double tau_3dt = tau_ngw * w_merra + w_nomerra * tau_ddd;
  if (w_rain > 0. && rain > 0.) {
    const double wlat = std::fabs(xlatd);
    if (wlat <= rain_lat && rain > rain_lim) {
      const double flat_rain = wlat / rain_lat;
      const double rw1 = 0.75 * flat_rain;
      const double rw2 = 1. - rw1;
      double tau_rain = tau_3dt * rw1 + rw2 * mtau_rain * c_min(rain_max, rain) / rain_lim;
      tau_rain = tau_3dt * (1. - w_rain) + w_rain * tau_rain;
      if (tau_rain < ft_min * tau_3dt) tau_rain = ft_min * tau_3dt;
      if (tau_rain > ft_max * tau_3dt) tau_rain = ft_max * tau_3dt;
      tau_3dt = tau_rain;
    }
  }
  return tau_3dt;
}

// One column of cires_ugwpv1_ngw_solv2 (CS:17-1018): level arrays 1..levs (interfaces 1..levs+1).
struct NgwColumn {
  double tm[KM], um[KM], vm[KM], qm[KM], prsl[KM], prslk[KM], zmet[KM], prsi[KM], zmeti[KM];
  double pdudt[KM], pdvdt[KM], pdtdt[KM], dked[KM];
  double tau_ngw, zngw;
};

// libm entries of the vectorised loops (see the header comment): a 2-lane loop over n iterations from its first
// one calls libmvec on the first 2*(n/2) of them (none when n = 1) and the scalar function on an odd last one.
CPPMPAS_HD inline bool vector_lane(int t, int n) { return n >= 2 && t < 2 * (n / 2); }

// CS:17-1018 for the column j of im (1-based; sinlat's lane depends on it)
CPPMPAS_HD inline void ngw_solv2_column(const NgwState& s, NgwColumn& c, double xlatd, int j, int im, double dtp) {
  const int levs = s.levs;
  if (levs < 4 || levs > kMaxLevels) kernel_fail("cires_ugwpv1_ngw_solv2: levs outside 4..128");
  constexpr int nwav = kNwav, nazd = kNazd;
  // CS:58-63 and the module parameters (CM:27-49)
  const double zsp_gw = 106.5e3, dturb_max = 100.0;
  const double max_kdis = 450., max_axyz = 450.e-5, max_eps = max_kdis * 4.e-4;
  const double maxdudt = max_axyz, maxdtdt = max_eps * 1.e-3, dked_min = 0.01, dked_max = max_kdis;
  const double iPr_ktgw = 1. / 3.;
  const double sc2 = 30. * 30.;  // CI:500 lturb*lturb
  // CS:195-215
  const double nslope3 = s.nslope + 3.0;
  const double iPr_max = c_max(1.0, iPr_ktgw);
  const double gipr = s.grav * iPr_ktgw;
  // rci = 1./zci, rdci = 1./zdci (CS:205-206): not read where the run uses them (akzw, the ener_lsat branch)
  const double rdtp = 1. / dtp;
  const int ktop = levs + 1;
  // CS:219-225
  for (int k = 1; k <= levs; ++k) {
    c.pdvdt[k] = 0.0;
    c.pdudt[k] = 0.0;
    c.pdtdt[k] = 0.0;
    c.dked[k] = 0.0;
  }
  // CS:228-230
  const double xs = xlatd * s.deg_to_rad;
  const double sinlat = vector_lane(j - 1, im) ? libm::mvec_sin(xs) : libm::sin(xs);
  // CS:237-241
  const double tx1 = s.omega2 * sinlat * s.rv_kxw;
  const double cf1 = std::fabs(tx1);
  const double c2f2 = tx1 * tx1;
  const double ucrit_max = c_max(s.cdmin, cf1);
  // CS:245-259
  int kk = 1;
  for (; kk <= levs; ++kk)
    if (c.prsl[kk] < s.psrc) break;
  const int ilaunch = c_max(kk - 1, 3);
  const int ksrc = c_max(ilaunch, 3);
  // CS:283 reads azmeti(km2 - 1): below the column when ksrc = 3
  if (ksrc < 4 || ksrc > levs) kernel_fail("cires_ugwpv1_ngw_solv2: the launch level is outside 4..levs");
  c.zngw = c.zmet[ksrc];
  const int km2 = ksrc - 2, km1 = ksrc - 1;
  // CS:271-277
  const double rho_src = c.prsl[ksrc] * s.rdi / c.tm[ksrc];
  const double taub_ch = c_max(c.tau_ngw, s.tau_min);
  const double taub_src = taub_ch;

  double dz_meti[KM], dz_met[KM], uint_[KM], vint[KM], tint[KM], rhomid[KM], rhoint[KM], v_zmet[KM], bn2[KM], bn[KM],
      wrk3[KM], vueff[KM], akt[KM], fden_bn[KM], taux[KM], tauy[KM], qmid[KM], dktur[KM], adif[KM], cdif[KM],
      acdif[KM], kvint[KM], ktint[KM], uold[KM], vold[KM], told[KM], unew[KM], vnew[KM], tnew[KM];
  int anstab[KM];
  double ui[kNazd + 1][KM], fpu[kNazd + 1][KM], dfdz_v[kNazd + 1][KM], dfdz_heat[kNazd + 1][KM];
  double flux[kNwav + 1][kNazd + 1], flux_m[kNwav + 1][kNazd + 1], wave_act[kNwav + 1][kNazd + 1];
  double sig_u2az[kNazd + 1];
  for (int k = 0; k < KM; ++k) {
    dz_meti[k] = dz_met[k] = uint_[k] = vint[k] = tint[k] = rhomid[k] = rhoint[k] = v_zmet[k] = bn2[k] = bn[k] = 0.;
    wrk3[k] = vueff[k] = akt[k] = fden_bn[k] = taux[k] = tauy[k] = qmid[k] = dktur[k] = adif[k] = cdif[k] = 0.;
    acdif[k] = kvint[k] = ktint[k] = uold[k] = vold[k] = told[k] = unew[k] = vnew[k] = tnew[k] = 0.;
    anstab[k] = 0;
    for (int iaz = 0; iaz <= nazd; ++iaz) ui[iaz][k] = fpu[iaz][k] = dfdz_v[iaz][k] = dfdz_heat[iaz][k] = 0.;
  }
  // CS:276-277
  const double sigu2 = taub_src / rho_src / s.v_kxw * s.zms;
  for (int iaz = 1; iaz <= nazd; ++iaz) sig_u2az[iaz] = sigu2;
  // CS:281-284
  for (int jk = km2; jk <= levs; ++jk) {
    dz_meti[jk] = c.zmeti[jk + 1] - c.zmeti[jk];
    dz_met[jk] = c.zmet[jk] - c.zmeti[jk - 1];
  }
  // CS:288-333 (zgrow: _ZGVbN2v_exp in pairs from km1)
  const int nloop = levs - km1 + 1;
  for (int jk = km1; jk <= levs; ++jk) {
    const double tvc = c.tm[jk] * (1. + s.fv * c.qm[jk]);
    const double tvm = c.tm[jk - 1] * (1. + s.fv * c.qm[jk - 1]);
    const double zthm = 2.0 / (tvc + tvm);
    uint_[jk] = 0.5 * (c.um[jk - 1] + c.um[jk]);
    vint[jk] = 0.5 * (c.vm[jk - 1] + c.vm[jk]);
    tint[jk] = 0.5 * (tvc + tvm);
    rhomid[jk] = c.prsl[jk] * s.rdi / c.tm[jk];
    rhoint[jk] = c.prsi[jk] * s.rdi * zthm;
    const double zdelp = dz_meti[jk];
    v_zmet[jk] = 2. * zdelp;
    const double zdelm = 1. / dz_met[jk];
    bn2[jk] = s.grav2cpd * zthm * (1.0 + s.rcpdl * (tvc - tvm) * zdelm);
    bn2[jk] = c_max(c_min(bn2[jk], s.bnv2max), s.bnv2min);
    bn[jk] = std::sqrt(bn2[jk]);
    wrk3[jk] = 1. / zdelp / rhomid[jk];
    const double uz = c.um[jk] - c.um[jk - 1];
    const double vz = c.vm[jk] - c.vm[jk - 1];
    const double shr2 = (c_max(uz * uz + vz * vz, s.dw2min)) * zdelm * zdelm;
    const double zmetk = c.zmet[jk] * s.rh4;
    const double zgrow = vector_lane(jk - km1, nloop) ? libm::mvec_exp(zmetk) : libm::exp(zmetk);
    const double ritur = bn2[jk] / shr2;
    const double kamp = std::sqrt(shr2) * sc2 * zgrow;
    const double w1 = 1. / (1. + 5 * ritur);
    const double ktur = c_min(c_max(kamp * w1 * w1, dked_min), dked_max);
    vueff[jk] = ktur + s.kvg[jk];
    akt[jk] = gipr / tvc;
  }
  {  // CS:345-355
    const int jk = levs;
    rhoint[ktop] = 0.5 * c.prsi[levs] * s.rdi / c.tm[jk];
    tint[ktop] = c.tm[jk] * (1. + s.fv * c.qm[jk]);
    uint_[ktop] = c.um[jk];
    vint[ktop] = c.vm[jk];
    v_zmet[ktop] = v_zmet[jk];
    vueff[ktop] = vueff[jk];
    bn2[ktop] = bn2[jk];
    bn[ktop] = bn[jk];
  }
  for (int jk = km1; jk <= levs; ++jk)  // CS:359-361
    akt[jk] = -akt[jk] * (s.gor + (tint[jk + 1] - tint[jk]) / dz_meti[jk]);
  // CS:364-365
  const double bvi = bn[ksrc];
  // CS:374-384
  double cstar_src = 0.;
  for (int jk = ksrc; jk <= ktop; ++jk) {
    const double cstar = bn[jk] / s.zms;
    if (jk == ksrc) cstar_src = cstar;
    for (int iaz = 1; iaz <= nazd; ++iaz) ui[iaz][jk] = s.zcosang[iaz] * uint_[jk] + s.zsinang[iaz] * vint[jk];
  }
  const double rstar = 1. / cstar_src;  // CS:386-387
  const double rstar2 = rstar * rstar;
  // CS:392-411 (fpu(1:nazd, km2:ktop) = 0: zero above)
  for (int inc = 1; inc <= nwav; ++inc) {
    const double zcin = s.zci[inc] * rstar;
    flux[inc][1] = rstar * (zcin * zcin) / (1. + libm::pow(zcin, nslope3));
    fpu[1][ksrc] = fpu[1][ksrc] + flux[inc][1] * s.zdci[inc];
  }
  // CS:415-423
  const double flux_norm = taub_src / fpu[1][ksrc];
  {
    const double ze1 = flux_norm * bvi / rhoint[ksrc] * rstar * rstar2;
    for (int jk = ksrc; jk <= ktop; ++jk) fden_bn[jk] = ze1 * rhoint[jk] / bn[jk];
  }
  for (int inc = 1; inc <= nwav; ++inc) flux[inc][1] = flux_norm * flux[inc][1];
  // CS:457-470 (ener_norm = 0)
  for (int iaz = 1; iaz <= nazd; ++iaz) {
    fpu[iaz][ksrc] = taub_src;
    fpu[iaz][km1] = taub_src;
  }
  for (int iaz = 2; iaz <= nazd; ++iaz)
    for (int inc = 1; inc <= nwav; ++inc) flux[inc][iaz] = flux[inc][1];
  // CS:489
  for (int inc = 1; inc <= nwav; ++inc)
    for (int iaz = 1; iaz <= nazd; ++iaz) wave_act[inc][iaz] = 1.0;
  // the sponge (CS:653-666) reads the v_wdi of an earlier wave when kzw2 <= mkz2min: refused (never above 106.5 km)
  if (c.zmeti[ktop] >= zsp_gw) kernel_fail("cires_ugwpv1_ngw_solv2: a model top at or above the 106.5 km sponge");
  // CS:491-736
  for (int jk = ksrc; jk <= levs; ++jk) {
    const int jkp = jk + 1;
    for (int iaz = 1; iaz <= nazd; ++iaz) {
      const double umfp = ui[iaz][jkp];
      dfdz_v[iaz][jk] = 0.0;
      dfdz_heat[iaz][jk] = 0.0;
      fpu[iaz][jkp] = 0.0;
      sig_u2az[iaz] = 0.0;
      double flux_2_sig = 0., v_cdp = 0.;
      for (int inc = 1; inc <= nwav; ++inc) {
        flux_m[inc][iaz] = flux[inc][iaz];
        const double zcin = s.zci[inc];
        if (wave_act[inc][iaz] == 1.0) {
          v_cdp = zcin - umfp;
          const double v_cdp2 = v_cdp * v_cdp;
          const double cdf2 = v_cdp2 - c2f2;
          if (v_cdp <= ucrit_max || cdf2 <= 0.0) {
            wave_act[inc][iaz] = 0.;
            flux[inc][iaz] = 0.0;
          } else {
            double v_wdp = s.v_kxw * v_cdp;
            const double wdop2 = v_wdp * v_wdp;
            const double kzw2 = (bn2[jkp] - wdop2) / cdf2;
            double expdis, fmode;
            if (kzw2 > s.mkz2min) {
              const double v_kzw = std::sqrt(kzw2);
              v_cdp = std::sqrt(cdf2);
              v_wdp = s.v_kxw * v_cdp;
              const double v_wdi = kzw2 * vueff[jk] + s.kion[jk];
              const double v_wdpc = std::sqrt(v_wdp * v_wdp + v_wdi * v_wdi);
              const double v_kzi = v_kzw * v_wdi / v_wdpc;
              const double ze1 = v_kzi * v_zmet[jk];
              if (ze1 >= 1.e-2)
                expdis = c_max(libm::exp(-ze1), 0.01);
              else
                expdis = 1. / (1. + ze1);
              wave_act[inc][iaz] = 1.0;
              fmode = flux[inc][iaz];
              flux_2_sig = v_kzw / s.v_kxw / rhoint[jkp];
            } else {
              expdis = 1.0;
              v_cdp = 0.;
              wave_act[inc][iaz] = 0.0;
              fmode = 0.;
            }
            const double fdis = fmode * expdis * wave_act[inc][iaz];
            const double fluxs = fden_bn[jkp] * cdf2 * wave_act[inc][iaz];
            const double zdep = fdis - fluxs;
            if (zdep > 0.0)
              flux[inc][iaz] = fluxs;
            else
              flux[inc][iaz] = fdis;
            const double dtau = flux_m[inc][iaz] - flux[inc][iaz];
            if (dtau < 0) flux[inc][iaz] = flux_m[inc][iaz];
          }
        }
        if (wave_act[inc][iaz] == 1) {  // CS:673-701
          const double zcinc = s.zdci[inc];
          double vc_zflx_mode = flux[inc][iaz];
          const double vmdiff = c_max(0., flux_m[inc][iaz] - vc_zflx_mode);
          if (vmdiff <= 0.) vc_zflx_mode = flux_m[inc][iaz];
          const double ze1 = vc_zflx_mode * zcinc;
          fpu[iaz][jkp] = fpu[iaz][jkp] + ze1;
          sig_u2az[iaz] = sig_u2az[iaz] + ze1 * flux_2_sig;
          const double zdelp = wrk3[jk] * v_cdp * zcinc * vmdiff;
          dfdz_v[iaz][jk] = dfdz_v[iaz][jk] + zdelp;
          dfdz_heat[iaz][jk] = dfdz_heat[iaz][jk] + zdelp;
        }
      }
      const double ze1 = fpu[iaz][jk];  // CS:705-706
      if (fpu[iaz][jkp] > ze1) fpu[iaz][jkp] = ze1;
    }
    // CS:731-734 (sum: in order)
    double sabs = 0.;
    for (int iaz = 1; iaz <= nazd; ++iaz) sabs = sabs + std::fabs(dfdz_heat[iaz][jk]);
    const double tx = sabs / bn2[jk];
    const double ze1 = c_max(dked_min, tx);
    const double ze2 = c_min(dked_max, ze1);
    vueff[jkp] = ze2 + vueff[jkp];
  }
  // CS:752-766
  for (int jk = ksrc; jk <= levs; ++jk) {
    taux[jk] = 0.0;
    tauy[jk] = 0.0;
    for (int iaz = 1; iaz <= nazd; ++iaz) {
      taux[jk] = taux[jk] + fpu[iaz][jk] * s.zcosang[iaz];
      tauy[jk] = tauy[jk] + fpu[iaz][jk] * s.zsinang[iaz];
      c.pdtdt[jk] = c.pdtdt[jk] + dfdz_v[iaz][jk];
      c.dked[jk] = c.dked[jk] + dfdz_heat[iaz][jk];
    }
  }
  {
    const int jk = ktop;
    taux[jk] = 0.;
    tauy[jk] = 0.;
    for (int iaz = 1; iaz <= nazd; ++iaz) {
      taux[jk] = taux[jk] + fpu[iaz][jk] * s.zcosang[iaz];
      tauy[jk] = tauy[jk] + fpu[iaz][jk] * s.zsinang[iaz];
    }
  }
  // CS:779-811 (knob_ugwp_doheat = 1)
  for (int jk = ksrc + 1; jk <= levs; ++jk) {
    const int jkp = jk + 1;
    const double zdelp = wrk3[jk] * s.gw_eff;
    double ze1 = (taux[jkp] - taux[jk]) * zdelp;
    double ze2 = (tauy[jkp] - tauy[jk]) * zdelp;
    if (std::fabs(ze1) >= maxdudt) ze1 = std::copysign(maxdudt, ze1);
    if (std::fabs(ze2) >= maxdudt) ze2 = std::copysign(maxdudt, ze2);
    c.pdudt[jk] = -ze1;
    c.pdvdt[jk] = -ze2;
    c.pdtdt[jk] = c.pdtdt[jk] * s.gw_eff;
    ze2 = c.pdtdt[jk];
    if (std::fabs(ze2) >= max_eps) c.pdtdt[jk] = std::copysign(max_eps, ze2);
    c.dked[jk] = c.dked[jk] / bn2[jk];
    ze1 = c_max(dked_min, c.dked[jk]);
    c.dked[jk] = c_min(dked_max, ze1);
    qmid[jk] = c.pdtdt[jk];
  }
  // CS:819-828 (nstdif = 1)
  for (int k = 1; k <= levs; ++k) dktur[k] = c.dked[k];
  for (int jk = ksrc; jk <= levs - 1; ++jk) adif[jk] = .25 * (dktur[jk - 1] + dktur[jk + 1]) + .5 * dktur[jk];
  for (int jk = ksrc; jk <= levs - 1; ++jk) dktur[jk] = adif[jk];
  dktur[levs] = .5 * (c.dked[levs] + c.dked[levs - 1]);
  dktur[levs + 1] = dktur[levs];
  for (int jk = ksrc; jk <= levs + 1; ++jk) {  // CS:830-834
    const double ze1 = .5 * (dktur[jk] + dktur[jk - 1]);
    kvint[jk] = ze1;
    ktint[jk] = ze1 * iPr_ktgw;
  }
  for (int jk = ksrc + 1; jk <= levs; ++jk) {  // CS:839-845
    const double ze2 = qmid[jk] + dktur[jk] * akt[jk] + s.grav * (ktint[jk + 1] - ktint[jk]) / dz_meti[jk];
    qmid[jk] = ze2;
    if (std::fabs(ze2) >= max_eps) qmid[jk] = std::copysign(max_eps, ze2);
    c.pdtdt[jk] = qmid[jk] * s.rcpd;
    c.dked[jk] = dktur[jk];
  }
  // CS:853-860
  for (int k = km2; k <= levs; ++k) {
    uold[k] = c.um[k] + c.pdudt[k] * dtp;
    vold[k] = c.vm[k] + c.pdvdt[k] * dtp;
    told[k] = c.tm[k] + c.pdtdt[k] * dtp;
  }
  for (int k = km2; k <= levs; ++k) dktur[k] = dked_min;
  // CS:862-892 (zgrow: _ZGVbN2v_exp in pairs from km1)
  for (int jk = km1; jk <= levs; ++jk) {
    const double uz = uold[jk] - uold[jk - 1];
    const double vz = vold[jk] - vold[jk - 1];
    const double ze1 = dz_met[jk];
    const double zdelm = 1. / ze1;
    const double tvc = told[jk] * (1. + s.fv * c.qm[jk]);
    const double tvm = told[jk - 1] * (1. + s.fv * c.qm[jk - 1]);
    const double zthm = 2.0 / (tvc + tvm);
    const double shr2 = (c_max(uz * uz + vz * vz, s.dw2min)) * zdelm * zdelm;
    bn2[jk] = s.grav2cpd * zthm * (1.0 + s.rcpdl * (tvc - tvm) * zdelm);
    bn2[jk] = c_max(c_min(bn2[jk], s.bnv2max), s.bnv2min);
    const double zmetk = c.zmet[jk] * s.rh4;
    const double zgrow = vector_lane(jk - km1, nloop) ? libm::mvec_exp(zmetk) : libm::exp(zmetk);
    const double ritur = bn2[jk] / shr2;
    const double w1 = 1. / (1. + 5 * ritur);
    const double ze2 = c_min(sc2 * zgrow, 4. * ze1 * ze1);
    const double kamp = std::sqrt(shr2) * ze2 * w1 * w1;
    const double ktur = c_min(c_max(kamp, dked_min), dked_max);
    dktur[jk] = ktur;
    c.dked[jk] = c.dked[jk] + ktur;
  }
  // CS:897-991 (knob_ugwp_dokdis = 2)
  for (int jk = ksrc; jk <= levs; ++jk) {
    const double ze1 = c_min(.5 * (dktur[jk] + dktur[jk - 1]), dturb_max);
    kvint[jk] = kvint[jk] + ze1;
  }
  kvint[km1] = kvint[ksrc];
  kvint[ktop] = kvint[levs];
  double dzmetm = 1. / dz_met[km1];
  for (int k = km1; k <= levs; ++k) {
    adif[k] = 0.;
    cdif[k] = 0.;
  }
  for (int jk = km1; jk <= levs - 1; ++jk) {
    const double dzmetp = 1. / dz_met[jk + 1];
    const double dzmetf = 1. / (dz_meti[jk] * rhomid[jk]);
    const double ktur = kvint[jk] * rhoint[jk] * dzmetf;
    const double kturp = kvint[jk + 1] * rhoint[jk + 1] * dzmetf;
    adif[jk] = ktur * dzmetm;
    cdif[jk] = kturp * dzmetp;
    const double apc = adif[jk] + cdif[jk];
    acdif[jk] = apc;
    const double w1 = apc * iPr_max;
    if (rdtp < w1)
      anstab[jk] = int(std::floor(w1 * dtp)) + 1;
    else
      anstab[jk] = 1;
    dzmetm = dzmetp;
  }
  if (levs - 1 < ksrc) kernel_fail("cires_ugwpv1_ngw_solv2: maxval of an empty Anstab");
  int nstab = anstab[ksrc];
  for (int jk = ksrc + 1; jk <= levs - 1; ++jk) nstab = anstab[jk] > nstab ? anstab[jk] : nstab;
  const double dtdif = dtp / double(nstab);
  const double ze1d = 1. / dtdif;
  for (int ist = 1; ist <= nstab; ++ist) {
    for (int k = ksrc; k <= levs - 1; ++k) {
      const double bdif = ze1d - acdif[k];
      const double bt_dif = ze1d - acdif[k] * iPr_ktgw;
      unew[k] = uold[k] * bdif + uold[k - 1] * adif[k] + uold[k + 1] * cdif[k];
      vnew[k] = vold[k] * bdif + vold[k - 1] * adif[k] + vold[k + 1] * cdif[k];
      tnew[k] = told[k] * bt_dif + (told[k - 1] * adif[k] + told[k + 1] * cdif[k]) * iPr_ktgw;
    }
    for (int k = ksrc; k <= levs - 1; ++k) {
      uold[k] = unew[k] * dtdif;
      vold[k] = vnew[k] * dtdif;
      told[k] = tnew[k] * dtdif;
    }
    uold[levs] = uold[levs - 1];
    vold[levs] = vold[levs - 1];
    told[levs] = told[levs - 1];
  }
  for (int k = ksrc; k <= levs - 1; ++k) {
    double ze2 = rdtp * (uold[k] - c.um[k]);
    double ze1 = rdtp * (vold[k] - c.vm[k]);
    c.pdtdt[k] = rdtp * (told[k] - c.tm[k]);
    if (std::fabs(c.pdtdt[k]) >= maxdtdt) c.pdtdt[k] = std::copysign(maxdtdt, c.pdtdt[k]);
    if (std::fabs(ze1) >= maxdudt) ze1 = std::copysign(maxdudt, ze1);
    if (std::fabs(ze2) >= maxdudt) ze2 = std::copysign(maxdudt, ze2);
    c.pdudt[k] = ze2;
    c.pdvdt[k] = ze1;
    const double uz = uold[k + 1] - uold[k - 1];
    const double vz = vold[k + 1] - vold[k - 1];
    ze2 = 1. / (dz_met[k + 1] + dz_met[k]);
    const double mf_diss_heat = s.rcpd * kvint[k] * (uz * uz + vz * vz) * ze2 * ze2;
    c.pdtdt[k] = c.pdtdt[k] + mf_diss_heat;
  }
}

}  // namespace cppmpas::phys::ugwp_ngw
