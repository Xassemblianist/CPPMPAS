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
  real pi = 0, pi2 = 0, deg_to_rad = 0, rad_to_deg = 0, grav = 0, rgrav = 0, rdi = 0, rcpd = 0, gor = 0,
         rcpdl = 0, grav2cpd = 0, fv = 0, omega2 = 0, bnv2min = 0, bnv2max = 0, dw2min = 0, rhp = 0, rh4 = 0,
         mkzmin = 0, mkz2min = 0, cdmin = 0;
  // cires_ugwpv1_module (CM:27-71) and cires_ugwpv1_init
  real psrc = 0;  // knob_ugwp_palaunch
  int launch_level = 0;
  real kvg[KM] = {}, kion[KM] = {};  // 1..levs+1
  // ugwp_wmsdis_init (initsolv_wmsdis)
  real nslope = 0, tamp_mpa = 0, tau_min = 0, gw_eff = 0, v_kxw = 0, rv_kxw = 0, zms = 0, zaz_fct = 0;
  real zci[kNwav + 1] = {}, zdci[kNwav + 1] = {}, zcosang[kNazd + 1] = {}, zsinang[kNazd + 1] = {};
};

// NG:16-148 ugwpv1_ngw_init on the host: lat_r(1..n_lat) = latCell (MPAS passes the whole array, n_lat = nCells
// + 1; the driver passes n_lat = nCells: the garbage cell's jindx / ddy, never read, are not computed), rdzw / dzu (1..levs), the table latitudes ugwp_taulat(1..ntau_d1y); writes jindx1_tau, jindx2_tau,
// ddy_j1tau, ddy_j2tau (1..n_lat) and the state.
void ugwpv1_ngw_init(const real* lat_r, int n_lat, int levs, real dtp, const real* rdzw, const real* dzu,
                     int ntau_d1y, real knob_ugwp_tauamp, const real* ugwp_taulat, int* jindx1_tau,
                     int* jindx2_tau, real* ddy_j1tau, real* ddy_j2tau, NgwState& s);

// CT:59-112 tau_amf_interp: the time indices and weights of day fddd (the same for every column). Throws when MPAS's
// search finds no day after fddd (it2 is then undefined in the Fortran).
struct TauTime {
  int it1 = 0, it2 = 0;
  real w1 = 0, w2 = 0;
};
TauTime tau_amf_time(real fddd, int ntau_d2t, const real* days_limb);

// CT:103-109 for one column: tau_limb(j, it) at tau_limb[(it - 1) * ntau_d1y + j - 1]
CPPMPAS_HD inline real tau_amf_column(const TauTime& t, int j1, int j2, real ddy_j1, real ddy_j2,
                                        const real* tau_limb, int ntau_d1y) {
  auto tl = [&](int j, int it) { return tau_limb[(it - 1) * ntau_d1y + (j - 1)]; };
  const real tx1 = tl(j1, t.it1) * ddy_j1 + tl(j2, t.it1) * ddy_j2;
  const real tx2 = tl(j1, t.it2) * ddy_j1 + tl(j2, t.it2) * ddy_j2;
  return tx1 * t.w1 + t.w2 * tx2;
}

// TR:10-62 slat_geos5_2020 for one column (scalar exp@plt)
CPPMPAS_HD inline real slat_geos5_2020(real tau_amp, real xlatdeg) {
  const real fampqbo = real(1.25), famp60S = real(1.0), famp60N = real(1.0), famp30 = real(0.25), swid15 = real(12.5), swid60S = real(30.0),
               swid60N = real(25.0);
  real flat_gw = real(0.), tem;
  const real latdeg = std::fabs(xlatdeg);
  if (latdeg < real(15.3)) {
    tem = (latdeg - real(3.0)) / swid15;
    flat_gw = fampqbo * libm::exp(-tem * tem);
    if (latdeg <= real(3.0)) flat_gw = fampqbo;
  } else if (latdeg < real(31.0) && latdeg >= real(15.3)) {
    flat_gw = famp30;
  } else if (latdeg < real(60.0) && latdeg >= real(31.0)) {
    tem = (latdeg - real(60.0)) / real(23.0);
    flat_gw = famp60N * libm::exp(-tem * tem);
  } else if (latdeg >= real(60.0)) {
    tem = (latdeg - real(60.0)) / swid60N;
    flat_gw = famp60N * libm::exp(-tem * tem);
  } else {
    kernel_fail("slat_geos5_2020: a latitude MPAS leaves flat_gw undefined for (NaN)");
  }
  if (xlatdeg <= -real(31.0)) {
    if (latdeg < real(60.0) && latdeg >= real(31.0)) {
      tem = (latdeg - real(60.0)) / real(23.0);
      flat_gw = famp60S * libm::exp(-tem * tem);
    }
    if (latdeg >= real(60.0)) {
      tem = (latdeg - real(60.0)) / swid60S;
      flat_gw = famp60S * libm::exp(-tem * tem);
    }
  }
  return tau_amp * flat_gw;
}

// CM:326-382 ngwflux_update for one column (w_merra = 1, w_rain = 1, metoum_rain = 0)
CPPMPAS_HD inline real ngwflux_update(real tau_ddd, real xlatd, real rain, real tau_ngw) {
  const real rain_max = real(8.e-5), rain_lat = real(41.0), rain_lim = real(1.e-5);
  const real w_merra = real(1.0), w_nomerra = real(1.) - w_merra, w_rain = real(1.);
  const real mtau_rain = real(1.e-3), ft_min = real(0.5), ft_max = 2;
  real tau_3dt = tau_ngw * w_merra + w_nomerra * tau_ddd;
  if (w_rain > real(0.) && rain > real(0.)) {
    const real wlat = std::fabs(xlatd);
    if (wlat <= rain_lat && rain > rain_lim) {
      const real flat_rain = wlat / rain_lat;
      const real rw1 = real(0.75) * flat_rain;
      const real rw2 = real(1.) - rw1;
      real tau_rain = tau_3dt * rw1 + rw2 * mtau_rain * c_min(rain_max, rain) / rain_lim;
      tau_rain = tau_3dt * (real(1.) - w_rain) + w_rain * tau_rain;
      if (tau_rain < ft_min * tau_3dt) tau_rain = ft_min * tau_3dt;
      if (tau_rain > ft_max * tau_3dt) tau_rain = ft_max * tau_3dt;
      tau_3dt = tau_rain;
    }
  }
  return tau_3dt;
}

// One column of cires_ugwpv1_ngw_solv2 (CS:17-1018): level arrays 1..levs (interfaces 1..levs+1).
struct NgwColumn {
  real tm[KM], um[KM], vm[KM], qm[KM], prsl[KM], prslk[KM], zmet[KM], prsi[KM], zmeti[KM];
  real pdudt[KM], pdvdt[KM], pdtdt[KM], dked[KM];
  real tau_ngw, zngw;
};

// libm entries of the vectorised loops (see the header comment): a 2-lane loop over n iterations from its first
// one calls libmvec on the first 2*(n/2) of them (none when n = 1) and the scalar function on an odd last one; in
// MPAS single the same loops call the 4-lane float functions on the first 4*(n/4) (objdump of the
// mpas-8.4.2-single asset: cires_ugwpv1_init one _ZGVbN4v_expf, cires_ugwpv1_ngw_solv2 two _ZGVbN4v_expf and one
// _ZGVbN4v_sinf): libm::mvec_lane in both precisions
CPPMPAS_HD inline bool vector_lane(int t, int n) { return libm::mvec_lane(t, n); }

// CS:17-1018 for the column j of im (1-based; sinlat's lane depends on it)
CPPMPAS_HD inline void ngw_solv2_column(const NgwState& s, NgwColumn& c, real xlatd, int j, int im, real dtp) {
  const int levs = s.levs;
  if (levs < 4 || levs > kMaxLevels) kernel_fail("cires_ugwpv1_ngw_solv2: levs outside 4..128");
  constexpr int nwav = kNwav, nazd = kNazd;
  // CS:58-63 and the module parameters (CM:27-49)
  const real zsp_gw = real(106.5e3), dturb_max = real(100.0);
  const real max_kdis = real(450.), max_axyz = real(450.e-5), max_eps = max_kdis * real(4.e-4);
  const real maxdudt = max_axyz, maxdtdt = max_eps * real(1.e-3), dked_min = real(0.01), dked_max = max_kdis;
  const real iPr_ktgw = real(1.) / real(3.);
  const real sc2 = real(30.) * real(30.);  // CI:500 lturb*lturb
  // CS:195-215
  const real nslope3 = s.nslope + real(3.0);
  const real iPr_max = c_max(real(1.0), iPr_ktgw);
  const real gipr = s.grav * iPr_ktgw;
  // rci = 1./zci, rdci = 1./zdci (CS:205-206): not read where the run uses them (akzw, the ener_lsat branch)
  const real rdtp = real(1.) / dtp;
  const int ktop = levs + 1;
  // CS:219-225
  for (int k = 1; k <= levs; ++k) {
    c.pdvdt[k] = real(0.0);
    c.pdudt[k] = real(0.0);
    c.pdtdt[k] = real(0.0);
    c.dked[k] = real(0.0);
  }
  // CS:228-230
  const real xs = xlatd * s.deg_to_rad;
  const real sinlat = vector_lane(j - 1, im) ? libm::mvec_sin(xs) : libm::sin(xs);
  // CS:237-241
  const real tx1 = s.omega2 * sinlat * s.rv_kxw;
  const real cf1 = std::fabs(tx1);
  const real c2f2 = tx1 * tx1;
  const real ucrit_max = c_max(s.cdmin, cf1);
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
  const real rho_src = c.prsl[ksrc] * s.rdi / c.tm[ksrc];
  const real taub_ch = c_max(c.tau_ngw, s.tau_min);
  const real taub_src = taub_ch;

  real dz_meti[KM], dz_met[KM], uint_[KM], vint[KM], tint[KM], rhomid[KM], rhoint[KM], v_zmet[KM], bn2[KM], bn[KM],
      wrk3[KM], vueff[KM], akt[KM], fden_bn[KM], taux[KM], tauy[KM], qmid[KM], dktur[KM], adif[KM], cdif[KM],
      acdif[KM], kvint[KM], ktint[KM], uold[KM], vold[KM], told[KM], unew[KM], vnew[KM], tnew[KM];
  int anstab[KM];
  real ui[kNazd + 1][KM], fpu[kNazd + 1][KM], dfdz_v[kNazd + 1][KM], dfdz_heat[kNazd + 1][KM];
  real flux[kNwav + 1][kNazd + 1], flux_m[kNwav + 1][kNazd + 1], wave_act[kNwav + 1][kNazd + 1];
  real sig_u2az[kNazd + 1];
  for (int k = 0; k < KM; ++k) {
    dz_meti[k] = dz_met[k] = uint_[k] = vint[k] = tint[k] = rhomid[k] = rhoint[k] = v_zmet[k] = bn2[k] = bn[k] = real(0.);
    wrk3[k] = vueff[k] = akt[k] = fden_bn[k] = taux[k] = tauy[k] = qmid[k] = dktur[k] = adif[k] = cdif[k] = real(0.);
    acdif[k] = kvint[k] = ktint[k] = uold[k] = vold[k] = told[k] = unew[k] = vnew[k] = tnew[k] = real(0.);
    anstab[k] = 0;
    for (int iaz = 0; iaz <= nazd; ++iaz) ui[iaz][k] = fpu[iaz][k] = dfdz_v[iaz][k] = dfdz_heat[iaz][k] = real(0.);
  }
  // CS:276-277
  const real sigu2 = taub_src / rho_src / s.v_kxw * s.zms;
  for (int iaz = 1; iaz <= nazd; ++iaz) sig_u2az[iaz] = sigu2;
  // CS:281-284
  for (int jk = km2; jk <= levs; ++jk) {
    dz_meti[jk] = c.zmeti[jk + 1] - c.zmeti[jk];
    dz_met[jk] = c.zmet[jk] - c.zmeti[jk - 1];
  }
  // CS:288-333 (zgrow: _ZGVbN2v_exp in pairs from km1)
  const int nloop = levs - km1 + 1;
  for (int jk = km1; jk <= levs; ++jk) {
    const real tvc = c.tm[jk] * (real(1.) + s.fv * c.qm[jk]);
    const real tvm = c.tm[jk - 1] * (real(1.) + s.fv * c.qm[jk - 1]);
    const real zthm = real(2.0) / (tvc + tvm);
    uint_[jk] = real(0.5) * (c.um[jk - 1] + c.um[jk]);
    vint[jk] = real(0.5) * (c.vm[jk - 1] + c.vm[jk]);
    tint[jk] = real(0.5) * (tvc + tvm);
    rhomid[jk] = c.prsl[jk] * s.rdi / c.tm[jk];
    rhoint[jk] = c.prsi[jk] * s.rdi * zthm;
    const real zdelp = dz_meti[jk];
    v_zmet[jk] = real(2.) * zdelp;
    const real zdelm = real(1.) / dz_met[jk];
    bn2[jk] = s.grav2cpd * zthm * (real(1.0) + s.rcpdl * (tvc - tvm) * zdelm);
    bn2[jk] = c_max(c_min(bn2[jk], s.bnv2max), s.bnv2min);
    bn[jk] = std::sqrt(bn2[jk]);
    wrk3[jk] = real(1.) / zdelp / rhomid[jk];
    const real uz = c.um[jk] - c.um[jk - 1];
    const real vz = c.vm[jk] - c.vm[jk - 1];
    const real shr2 = (c_max(uz * uz + vz * vz, s.dw2min)) * zdelm * zdelm;
    const real zmetk = c.zmet[jk] * s.rh4;
    const real zgrow = vector_lane(jk - km1, nloop) ? libm::mvec_exp(zmetk) : libm::exp(zmetk);
    const real ritur = bn2[jk] / shr2;
    const real kamp = std::sqrt(shr2) * sc2 * zgrow;
    const real w1 = real(1.) / (real(1.) + 5 * ritur);
    const real ktur = c_min(c_max(kamp * w1 * w1, dked_min), dked_max);
    vueff[jk] = ktur + s.kvg[jk];
    akt[jk] = gipr / tvc;
  }
  {  // CS:345-355
    const int jk = levs;
    rhoint[ktop] = real(0.5) * c.prsi[levs] * s.rdi / c.tm[jk];
    tint[ktop] = c.tm[jk] * (real(1.) + s.fv * c.qm[jk]);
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
  const real bvi = bn[ksrc];
  // CS:374-384
  real cstar_src = real(0.);
  for (int jk = ksrc; jk <= ktop; ++jk) {
    const real cstar = bn[jk] / s.zms;
    if (jk == ksrc) cstar_src = cstar;
    for (int iaz = 1; iaz <= nazd; ++iaz) ui[iaz][jk] = s.zcosang[iaz] * uint_[jk] + s.zsinang[iaz] * vint[jk];
  }
  const real rstar = real(1.) / cstar_src;  // CS:386-387
  const real rstar2 = rstar * rstar;
  // CS:392-411 (fpu(1:nazd, km2:ktop) = 0: zero above)
  for (int inc = 1; inc <= nwav; ++inc) {
    const real zcin = s.zci[inc] * rstar;
    flux[inc][1] = rstar * (zcin * zcin) / (real(1.) + libm::pow(zcin, nslope3));
    fpu[1][ksrc] = fpu[1][ksrc] + flux[inc][1] * s.zdci[inc];
  }
  // CS:415-423
  const real flux_norm = taub_src / fpu[1][ksrc];
  {
    const real ze1 = flux_norm * bvi / rhoint[ksrc] * rstar * rstar2;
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
    for (int iaz = 1; iaz <= nazd; ++iaz) wave_act[inc][iaz] = real(1.0);
  // the sponge (CS:653-666) reads the v_wdi of an earlier wave when kzw2 <= mkz2min: refused (never above 106.5 km)
  if (c.zmeti[ktop] >= zsp_gw) kernel_fail("cires_ugwpv1_ngw_solv2: a model top at or above the 106.5 km sponge");
  // CS:491-736
  for (int jk = ksrc; jk <= levs; ++jk) {
    const int jkp = jk + 1;
    for (int iaz = 1; iaz <= nazd; ++iaz) {
      const real umfp = ui[iaz][jkp];
      dfdz_v[iaz][jk] = real(0.0);
      dfdz_heat[iaz][jk] = real(0.0);
      fpu[iaz][jkp] = real(0.0);
      sig_u2az[iaz] = real(0.0);
      real flux_2_sig = real(0.), v_cdp = real(0.);
      for (int inc = 1; inc <= nwav; ++inc) {
        flux_m[inc][iaz] = flux[inc][iaz];
        const real zcin = s.zci[inc];
        if (wave_act[inc][iaz] == real(1.0)) {
          v_cdp = zcin - umfp;
          const real v_cdp2 = v_cdp * v_cdp;
          const real cdf2 = v_cdp2 - c2f2;
          if (v_cdp <= ucrit_max || cdf2 <= real(0.0)) {
            wave_act[inc][iaz] = real(0.);
            flux[inc][iaz] = real(0.0);
          } else {
            real v_wdp = s.v_kxw * v_cdp;
            const real wdop2 = v_wdp * v_wdp;
            const real kzw2 = (bn2[jkp] - wdop2) / cdf2;
            real expdis, fmode;
            if (kzw2 > s.mkz2min) {
              const real v_kzw = std::sqrt(kzw2);
              v_cdp = std::sqrt(cdf2);
              v_wdp = s.v_kxw * v_cdp;
              const real v_wdi = kzw2 * vueff[jk] + s.kion[jk];
              const real v_wdpc = std::sqrt(v_wdp * v_wdp + v_wdi * v_wdi);
              const real v_kzi = v_kzw * v_wdi / v_wdpc;
              const real ze1 = v_kzi * v_zmet[jk];
              if (ze1 >= real(1.e-2))
                expdis = c_max(libm::exp(-ze1), real(0.01));
              else
                expdis = real(1.) / (real(1.) + ze1);
              wave_act[inc][iaz] = real(1.0);
              fmode = flux[inc][iaz];
              flux_2_sig = v_kzw / s.v_kxw / rhoint[jkp];
            } else {
              expdis = real(1.0);
              v_cdp = real(0.);
              wave_act[inc][iaz] = real(0.0);
              fmode = real(0.);
            }
            const real fdis = fmode * expdis * wave_act[inc][iaz];
            const real fluxs = fden_bn[jkp] * cdf2 * wave_act[inc][iaz];
            const real zdep = fdis - fluxs;
            if (zdep > real(0.0))
              flux[inc][iaz] = fluxs;
            else
              flux[inc][iaz] = fdis;
            const real dtau = flux_m[inc][iaz] - flux[inc][iaz];
            if (dtau < 0) flux[inc][iaz] = flux_m[inc][iaz];
          }
        }
        if (wave_act[inc][iaz] == 1) {  // CS:673-701
          const real zcinc = s.zdci[inc];
          real vc_zflx_mode = flux[inc][iaz];
          const real vmdiff = c_max(real(0.), flux_m[inc][iaz] - vc_zflx_mode);
          if (vmdiff <= real(0.)) vc_zflx_mode = flux_m[inc][iaz];
          const real ze1 = vc_zflx_mode * zcinc;
          fpu[iaz][jkp] = fpu[iaz][jkp] + ze1;
          sig_u2az[iaz] = sig_u2az[iaz] + ze1 * flux_2_sig;
          const real zdelp = wrk3[jk] * v_cdp * zcinc * vmdiff;
          dfdz_v[iaz][jk] = dfdz_v[iaz][jk] + zdelp;
          dfdz_heat[iaz][jk] = dfdz_heat[iaz][jk] + zdelp;
        }
      }
      const real ze1 = fpu[iaz][jk];  // CS:705-706
      if (fpu[iaz][jkp] > ze1) fpu[iaz][jkp] = ze1;
    }
    // CS:731-734 (sum: in order)
    real sabs = real(0.);
    for (int iaz = 1; iaz <= nazd; ++iaz) sabs = sabs + std::fabs(dfdz_heat[iaz][jk]);
    const real tx = sabs / bn2[jk];
    const real ze1 = c_max(dked_min, tx);
    const real ze2 = c_min(dked_max, ze1);
    vueff[jkp] = ze2 + vueff[jkp];
  }
  // CS:752-766
  for (int jk = ksrc; jk <= levs; ++jk) {
    taux[jk] = real(0.0);
    tauy[jk] = real(0.0);
    for (int iaz = 1; iaz <= nazd; ++iaz) {
      taux[jk] = taux[jk] + fpu[iaz][jk] * s.zcosang[iaz];
      tauy[jk] = tauy[jk] + fpu[iaz][jk] * s.zsinang[iaz];
      c.pdtdt[jk] = c.pdtdt[jk] + dfdz_v[iaz][jk];
      c.dked[jk] = c.dked[jk] + dfdz_heat[iaz][jk];
    }
  }
  {
    const int jk = ktop;
    taux[jk] = real(0.);
    tauy[jk] = real(0.);
    for (int iaz = 1; iaz <= nazd; ++iaz) {
      taux[jk] = taux[jk] + fpu[iaz][jk] * s.zcosang[iaz];
      tauy[jk] = tauy[jk] + fpu[iaz][jk] * s.zsinang[iaz];
    }
  }
  // CS:779-811 (knob_ugwp_doheat = 1)
  for (int jk = ksrc + 1; jk <= levs; ++jk) {
    const int jkp = jk + 1;
    const real zdelp = wrk3[jk] * s.gw_eff;
    real ze1 = (taux[jkp] - taux[jk]) * zdelp;
    real ze2 = (tauy[jkp] - tauy[jk]) * zdelp;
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
  for (int jk = ksrc; jk <= levs - 1; ++jk) adif[jk] = real(.25) * (dktur[jk - 1] + dktur[jk + 1]) + real(.5) * dktur[jk];
  for (int jk = ksrc; jk <= levs - 1; ++jk) dktur[jk] = adif[jk];
  dktur[levs] = real(.5) * (c.dked[levs] + c.dked[levs - 1]);
  dktur[levs + 1] = dktur[levs];
  for (int jk = ksrc; jk <= levs + 1; ++jk) {  // CS:830-834
    const real ze1 = real(.5) * (dktur[jk] + dktur[jk - 1]);
    kvint[jk] = ze1;
    ktint[jk] = ze1 * iPr_ktgw;
  }
  for (int jk = ksrc + 1; jk <= levs; ++jk) {  // CS:839-845
    const real ze2 = qmid[jk] + dktur[jk] * akt[jk] + s.grav * (ktint[jk + 1] - ktint[jk]) / dz_meti[jk];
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
    const real uz = uold[jk] - uold[jk - 1];
    const real vz = vold[jk] - vold[jk - 1];
    const real ze1 = dz_met[jk];
    const real zdelm = real(1.) / ze1;
    const real tvc = told[jk] * (real(1.) + s.fv * c.qm[jk]);
    const real tvm = told[jk - 1] * (real(1.) + s.fv * c.qm[jk - 1]);
    const real zthm = real(2.0) / (tvc + tvm);
    const real shr2 = (c_max(uz * uz + vz * vz, s.dw2min)) * zdelm * zdelm;
    bn2[jk] = s.grav2cpd * zthm * (real(1.0) + s.rcpdl * (tvc - tvm) * zdelm);
    bn2[jk] = c_max(c_min(bn2[jk], s.bnv2max), s.bnv2min);
    const real zmetk = c.zmet[jk] * s.rh4;
    const real zgrow = vector_lane(jk - km1, nloop) ? libm::mvec_exp(zmetk) : libm::exp(zmetk);
    const real ritur = bn2[jk] / shr2;
    const real w1 = real(1.) / (real(1.) + 5 * ritur);
    const real ze2 = c_min(sc2 * zgrow, real(4.) * ze1 * ze1);
    const real kamp = std::sqrt(shr2) * ze2 * w1 * w1;
    const real ktur = c_min(c_max(kamp, dked_min), dked_max);
    dktur[jk] = ktur;
    c.dked[jk] = c.dked[jk] + ktur;
  }
  // CS:897-991 (knob_ugwp_dokdis = 2)
  for (int jk = ksrc; jk <= levs; ++jk) {
    const real ze1 = c_min(real(.5) * (dktur[jk] + dktur[jk - 1]), dturb_max);
    kvint[jk] = kvint[jk] + ze1;
  }
  kvint[km1] = kvint[ksrc];
  kvint[ktop] = kvint[levs];
  real dzmetm = real(1.) / dz_met[km1];
  for (int k = km1; k <= levs; ++k) {
    adif[k] = real(0.);
    cdif[k] = real(0.);
  }
  for (int jk = km1; jk <= levs - 1; ++jk) {
    const real dzmetp = real(1.) / dz_met[jk + 1];
    const real dzmetf = real(1.) / (dz_meti[jk] * rhomid[jk]);
    const real ktur = kvint[jk] * rhoint[jk] * dzmetf;
    const real kturp = kvint[jk + 1] * rhoint[jk + 1] * dzmetf;
    adif[jk] = ktur * dzmetm;
    cdif[jk] = kturp * dzmetp;
    const real apc = adif[jk] + cdif[jk];
    acdif[jk] = apc;
    const real w1 = apc * iPr_max;
    if (rdtp < w1)
      anstab[jk] = int(std::floor(w1 * dtp)) + 1;
    else
      anstab[jk] = 1;
    dzmetm = dzmetp;
  }
  if (levs - 1 < ksrc) kernel_fail("cires_ugwpv1_ngw_solv2: maxval of an empty Anstab");
  int nstab = anstab[ksrc];
  for (int jk = ksrc + 1; jk <= levs - 1; ++jk) nstab = anstab[jk] > nstab ? anstab[jk] : nstab;
  const real dtdif = dtp / real(nstab);
  const real ze1d = real(1.) / dtdif;
  for (int ist = 1; ist <= nstab; ++ist) {
    for (int k = ksrc; k <= levs - 1; ++k) {
      const real bdif = ze1d - acdif[k];
      const real bt_dif = ze1d - acdif[k] * iPr_ktgw;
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
    real ze2 = rdtp * (uold[k] - c.um[k]);
    real ze1 = rdtp * (vold[k] - c.vm[k]);
    c.pdtdt[k] = rdtp * (told[k] - c.tm[k]);
    if (std::fabs(c.pdtdt[k]) >= maxdtdt) c.pdtdt[k] = std::copysign(maxdtdt, c.pdtdt[k]);
    if (std::fabs(ze1) >= maxdudt) ze1 = std::copysign(maxdudt, ze1);
    if (std::fabs(ze2) >= maxdudt) ze2 = std::copysign(maxdudt, ze2);
    c.pdudt[k] = ze2;
    c.pdvdt[k] = ze1;
    const real uz = uold[k + 1] - uold[k - 1];
    const real vz = vold[k + 1] - vold[k - 1];
    ze2 = real(1.) / (dz_met[k + 1] + dz_met[k]);
    const real mf_diss_heat = s.rcpd * kvint[k] * (uz * uz + vz * vz) * ze2 * ze2;
    c.pdtdt[k] = c.pdtdt[k] + mf_diss_heat;
  }
}

}  // namespace cppmpas::phys::ugwp_ngw
