// SPDX-License-Identifier: GPL-3.0-or-later AND Apache-2.0
// Ported to C++ by CPPMPAS from NOAA-GSL/UGWP (tag MPAS_20241223 = c1c893e), Copyright 2026, NOAA, UCAR/NCAR
// CU/CIRES, licensed under the Apache License, Version 2.0 (licenses/Apache-2.0.txt, THIRD_PARTY.md).
#pragma once
// The NOAA-GSL orographic drag suite of UGWP (bl_ugwp_run, NOAA-GSL/UGWP tag MPAS_20241223 = c1c893e, bl_ugwp.F,
// cited UG) for one column, statement by statement: the mesoscale gravity wave drag, the flow-blocking drag, the
// small-scale gravity wave drag and the turbulent orographic form drag, with their diagnostics.
//
// MPAS v8.4.2 builds UGWP from the external pinned in its Externals.cfg (cppmpas-data `inputs`, ugwp-c1c893e.tar.gz,
// unpacked into physics/physics_noaa/UGWP) with the core's FFLAGS. The wrapper module_bl_ugwp_gwdo.F (MPAS
// physics_wrf, BU) calls bl_ugwp_run on all columns its..ite at once; every i loop of UG is a loop over independent
// columns, so the column order and gfortran's 2-lane vectorisation of those loops do not change a value: bl_ugwp_run
// has no libmvec call. Its libm calls (reference executable bin/atmosphere_model, sha256 524a1cf4..., objdump of
// __bl_ugwp_MOD_bl_ugwp_run) are scalar: sin@plt (UG:293), atan2@plt (UG:452), lround@plt (nint, UG:453), pow@plt
// x4 (UG:577, 589, 764 (**1.5), 765 (**(-1.2))) and exp@plt (UG:764); no FMA, no ymm register. x**2 and x**2. are
// x*x (gfortran folds pow(x, 2.0)). UG compiled standalone with the reference flags (gfortran 14.2 -O3
// -ffree-line-length-none -fconvert=big-endian -ffree-form -fdefault-real-8 -fdefault-double-8) has the reference's
// arithmetic opcode and call counts.
//
// Layout: level arrays 1-based (k = 1 the lowest level), interfaces 1 .. kte + 1, as bl_gwdo.hpp (CPPWRF's
// GwdoColumn form); min / max are Fortran's (bl_gwdo::c_min / c_max).
#include <cmath>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "physics/bl_gwdo.hpp"

namespace cppmpas::phys::bl_ugwp {

inline constexpr int kMaxLevels = bl_gwdo::kMaxLevels;
inline constexpr int KM = kMaxLevels + 2;
using bl_gwdo::c_max;
using bl_gwdo::c_min;

// One column of bl_ugwp_run's arguments (BU:324-355): level arrays 1..kte (prsi 1..kte + 1).
// rublten, rvblten in: the PBL tendencies; out: + the drag. The _ls/_bl/_ss/_fd diagnostics are written only with
// ugwp_diags (UG:344-349).
template <typename T>
struct UgwpColumn {
  T uproj[KM], vproj[KM], t1[KM], q1[KM], prslk[KM], zl[KM], dz[KM], prsl[KM], prsi[KM], rublten[KM], rvblten[KM];
  T dtaux3d[KM], dtauy3d[KM];
  T dtaux3d_ls[KM], dtauy3d_ls[KM], dtaux3d_bl[KM], dtauy3d_bl[KM], dtaux3d_ss[KM], dtauy3d_ss[KM], dtaux3d_fd[KM],
      dtauy3d_fd[KM];
  T hpbl, xland1, br1;
  int kpbl;
  T var, oc1, oa2d1, oa2d2, oa2d3, oa2d4, ol2d1, ol2d2, ol2d3, ol2d4;
  T varss, oc1ss, oa2d1ss, oa2d2ss, oa2d3ss, oa2d4ss, ol2d1ss, ol2d2ss, ol2d3ss, ol2d4ss;
  T sina, cosa, dxmeter;
  T dusfcg, dvsfcg, dusfc_ls, dvsfc_ls, dusfc_bl, dvsfc_bl, dusfc_ss, dvsfc_ss, dusfc_fd, dvsfc_fd;
};

// UG:15-1059 for one column (its = ite): kte levels, kme = kte + 1 (BU:354)
template <typename T>
CPPMPAS_HD inline void bl_ugwp_run(UgwpColumn<T>& c, bool ugwp_diags, int kte, T g_, T cp_, T rd_, T fv_, T pi_,
                                   T deltim) {
  // UG:403 kbl >= kpblmin = 2 reads prsl(2) and prsi(2): one level is past MPAS's column
  if (kte < 2 || kte > kMaxLevels) kernel_fail("bl_ugwp_run: kte outside 2..128");
  constexpr int kts = 1;  // UG:105
  // UG:148-187, 238, 246-249, 267-269
  const T dxmin_ls = T(3000.), dxmax_ls = T(13000.);
  const T varmax_fd = T(500.), beta_fd = T(0.2);
  const T ric = T(0.25), dw2min = T(1.), rimin = T(-100.), bnv2min = T(1.0e-5), efmin = T(0.0), efmax = T(10.0);
  const T xl = T(4.0e4), gmax = T(1.), veleps = T(1.0), frc = T(1.0), ce = T(0.8), cg = T(0.5);
  const T sgmalolev = T(0.5), plolevmeso = T(70.0), facmeso = T(0.5);
  constexpr int kpblmin = 2, mdir = 8;
  constexpr int nwdir[mdir] = {6, 7, 5, 8, 2, 3, 1, 4};
  const T coeff_fd = T(6.325e-3);
  const T frmax = T(10.), olmin = T(1.0e-5), odmin = T(0.1), odmax = T(10.);
  const T a1_coeff = T(0.00026615161), a2_coeff = T(0.005363);

  T taup[KM], velco[KM], bnv2[KM], usqj[KM], taud_ls[KM], taud_bl[KM], rho[KM], vtk[KM], vtj[KM], del[KM], u1[KM],
      v1[KM], dudt[KM], dvdt[KM], dtaux2d_ls[KM], dtauy2d_ls[KM], dtaux2d_bl[KM], dtauy2d_bl[KM], utendwave[KM],
      vtendwave[KM], utendform[KM], vtendform[KM], thx[KM], thvx[KM], za[KM], taufb[KM];

  // UG:274-277
  const int lcap = kte;
  const int lcapp1 = lcap + 1;
  const T fdir = T(mdir) / (T(2.0) * pi_);
  const T inv_g = T(1.0) / g_;
  // UG:286-297 (the reference's scalar sin@plt)
  T ls_taper;
  if (c.dxmeter >= dxmax_ls) {
    ls_taper = T(1.);
  } else {
    if (c.dxmeter <= dxmin_ls) {
      ls_taper = T(0.);
    } else {
      ls_taper = T(0.5) * (libm::sin(pi_ * (c.dxmeter - T(0.5) * (dxmax_ls + dxmin_ls)) / (dxmax_ls - dxmin_ls)) +
                           T(1.));
    }
  }
  const T ss_taper = T(1.);  // UG:300
  const T alpha_fd = T(12.);  // UG:303
  // UG:308-317
  const T delx = c.dxmeter, dely = c.dxmeter;
  T dxy4[5], dxy4p[5];
  dxy4[1] = delx;
  dxy4[2] = dely;
  dxy4[3] = std::sqrt(delx * delx + dely * dely);
  dxy4[4] = dxy4[3];
  dxy4p[1] = dxy4[2];
  dxy4p[2] = dxy4[1];
  dxy4p[3] = dxy4[4];
  dxy4p[4] = dxy4[3];
  // UG:321-349
  bool ldrag = false, icrilv = false;
  int klowtop = 0, kbl = 0;
  T xn = T(0.), yn = T(0.), ubar = T(0.), vbar = T(0.), rhobar = T(0.), ulow = T(0.);
  T oa = T(0.), ol = T(0.), oass = T(0.), olss = T(0.), taub = T(0.);
  for (int k = 0; k < KM; ++k) {
    usqj[k] = T(0.); bnv2[k] = T(0.); vtj[k] = T(0.); vtk[k] = T(0.);
    taup[k] = T(0.); taud_ls[k] = T(0.); taud_bl[k] = T(0.);
    dtaux2d_ls[k] = T(0.); dtauy2d_ls[k] = T(0.); dtaux2d_bl[k] = T(0.); dtauy2d_bl[k] = T(0.);
    taufb[k] = T(0.0);
    dudt[k] = T(0.0); dvdt[k] = T(0.0);
    utendwave[k] = T(0.); vtendwave[k] = T(0.);  // UG:616-617
    velco[k] = T(0.);  // not set by the Fortran; read only where UG:509-516 set it (see UG:980-983 below)
    c.dtaux3d[k] = T(0.); c.dtauy3d[k] = T(0.);
  }
  T dtfac = T(1.0);
  T xlinv = T(1.0) / xl;
  int komax = 0;
  T dusfc = T(0.0), dvsfc = T(0.0);
  c.dusfcg = T(0.0);
  c.dvsfcg = T(0.0);
  if (ugwp_diags) {
    c.dusfc_ls = T(0.0); c.dvsfc_ls = T(0.0); c.dusfc_bl = T(0.0); c.dvsfc_bl = T(0.0);
    c.dusfc_ss = T(0.0); c.dvsfc_ss = T(0.0); c.dusfc_fd = T(0.0); c.dvsfc_fd = T(0.0);
    for (int k = 0; k < KM; ++k) {
      c.dtaux3d_ls[k] = T(0.0); c.dtauy3d_ls[k] = T(0.0); c.dtaux3d_bl[k] = T(0.0); c.dtauy3d_bl[k] = T(0.0);
      c.dtaux3d_ss[k] = T(0.0); c.dtauy3d_ss[k] = T(0.0); c.dtaux3d_fd[k] = T(0.0); c.dtauy3d_fd[k] = T(0.0);
    }
  }
  // locals the Fortran leaves undefined on the columns that do not set them (ldrag, ls_taper <= 0.01)
  T coefm = T(0.), bnv = T(0.), fr = T(0.), brvf = T(0.), rulow = T(0.), od = T(0.), olp = T(0.), dxy = T(0.),
    dxyp = T(0.);
  (void)dxyp;  // UG:478: set, not used (the blocking drag of UG:920 has no grid length)
  (void)oass;
  (void)olss;
  // UG:351-370
  for (int k = kts; k <= kte; ++k) {
    vtj[k] = c.t1[k] * (T(1.) + fv_ * c.q1[k]);
    vtk[k] = vtj[k] / c.prslk[k];
    rho[k] = T(1.) / rd_ * c.prsl[k] / vtj[k];
    del[k] = c.prsi[k] - c.prsi[k + 1];
    u1[k] = c.uproj[k] * c.cosa - c.vproj[k] * c.sina;
    v1[k] = c.uproj[k] * c.sina + c.vproj[k] * c.cosa;
  }
  // UG:374-379
  {
    const T zs = c.zl[1] - T(0.5) * c.dz[1];
    for (int k = kts; k <= kte; ++k) za[k] = c.zl[k] - zs;
  }
  // UG:381-398
  const T zlowtop = T(2.) * c.var;
  bool kloop1 = true;
  for (int k = kts + 1; k <= kte; ++k) {
    if (zlowtop > T(0.)) {
      if (kloop1 && c.zl[k] - c.zl[1] >= zlowtop) {
        klowtop = k + 1;
        kloop1 = false;
      }
    }
  }
  // UG:400-409
  const int kpblmax = kte;
  kbl = c.kpbl > klowtop ? c.kpbl : klowtop;
  kbl = c_max(c_min(kbl, kpblmax), kpblmin);
  komax = klowtop - 1;
  // UG:411-414
  const T delks = T(1.0) / (c.prsi[1] - c.prsi[kbl]);
  const T delks1 = T(1.0) / (c.prsl[1] - c.prsl[kbl]);
  // UG:418-428
  for (int k = kts; k <= kpblmax; ++k) {
    if (k < kbl) {
      const T rcsks = del[k] * delks;
      const T rdelks = del[k] * delks;
      ubar = ubar + rcsks * u1[k];
      vbar = vbar + rcsks * v1[k];
      rhobar = rhobar + rdelks * rho[k];
    }
  }
  // UG:435-479
  {
    T oa4[5], ol4[5], oa4ss[5], ol4ss[5], ol4p[5];
    oa4[1] = c.oa2d1; oa4[2] = c.oa2d2; oa4[3] = c.oa2d3; oa4[4] = c.oa2d4;
    ol4[1] = c.ol2d1; ol4[2] = c.ol2d2; ol4[3] = c.ol2d3; ol4[4] = c.ol2d4;
    oa4ss[1] = c.oa2d1ss; oa4ss[2] = c.oa2d2ss; oa4ss[3] = c.oa2d3ss; oa4ss[4] = c.oa2d4ss;
    ol4ss[1] = c.ol2d1ss; ol4ss[2] = c.ol2d2ss; ol4ss[3] = c.ol2d3ss; ol4ss[4] = c.ol2d4ss;
    const T wdir = libm::atan2(ubar, vbar) + pi_;
    const int idir = int(std::lround(fdir * wdir) % mdir) + 1;
    const int nwd = nwdir[idir - 1];
    oa = T(1 - 2 * ((nwd - 1) / 4)) * oa4[(nwd - 1) % 4 + 1];
    ol = ol4[(nwd - 1) % 4 + 1];
    oass = T(1 - 2 * ((nwd - 1) / 4)) * oa4ss[(nwd - 1) % 4 + 1];
    olss = ol4ss[(nwd - 1) % 4 + 1];
    ol4p[1] = ol4[2]; ol4p[2] = ol4[1]; ol4p[3] = ol4[4]; ol4p[4] = ol4[3];
    olp = ol4p[(nwd - 1) % 4 + 1];
    od = olp / c_max(ol, olmin);
    od = c_min(od, odmax);
    od = c_max(od, odmin);
    dxy = dxy4[(nwd - 1) % 4 + 1];
    dxyp = dxy4p[(nwd - 1) % 4 + 1];
  }
  // UG:483-608 (ugwp_ms = ugwp_bl = 1)
  if (ls_taper > T(1.e-02)) {
    for (int k = kts; k <= kte - 1; ++k) {  // UG:491-502
      const T ti = T(2.0) / (c.t1[k] + c.t1[k + 1]);
      const T rdz = T(1.) / (c.zl[k + 1] - c.zl[k]);
      const T tem1 = u1[k] - u1[k + 1];
      const T tem2 = v1[k] - v1[k + 1];
      const T dw2 = tem1 * tem1 + tem2 * tem2;
      const T shr2 = c_max(dw2, dw2min) * rdz * rdz;
      const T bvf2 = g_ * (g_ / cp_ + rdz * (vtj[k + 1] - vtj[k])) * ti;
      usqj[k] = c_max(bvf2 / shr2, rimin);
      bnv2[k] = T(2.0) * g_ * rdz * (vtk[k + 1] - vtk[k]) / (vtk[k + 1] + vtk[k]);
      bnv2[k] = c_max(bnv2[k], bnv2min);
    }
    ulow = c_max(std::sqrt(ubar * ubar + vbar * vbar), T(1.0));  // UG:506-507
    rulow = T(1.) / ulow;
    for (int k = kts; k <= kte - 1; ++k) {  // UG:509-516
      velco[k] = T(0.5) * ((u1[k] + u1[k + 1]) * ubar + (v1[k] + v1[k + 1]) * vbar);
      velco[k] = velco[k] * rulow;
      if ((velco[k] < veleps) && (velco[k] > T(0.))) velco[k] = veleps;
    }
    ldrag = velco[1] <= T(0.);  // UG:520
    for (int k = kpblmin; k <= kpblmax; ++k)  // UG:524-526
      if (k < kbl) ldrag = ldrag || velco[k] <= T(0.);
    {  // UG:533-535
      const T wtkbj = (c.prsl[1] - c.prsl[2]) * delks1;
      bnv2[1] = wtkbj * bnv2[1];
      usqj[1] = wtkbj * usqj[1];
    }
    for (int k = kpblmin; k <= kpblmax; ++k) {  // UG:537-543
      if (k < kbl) {
        const T rdelks = (c.prsl[k] - c.prsl[k + 1]) * delks1;
        bnv2[1] = bnv2[1] + bnv2[k] * rdelks;
        usqj[1] = usqj[1] + usqj[k] * rdelks;
      }
    }
    ldrag = ldrag || bnv2[1] <= T(0.0);  // UG:545-547
    ldrag = ldrag || ulow == T(1.0);
    ldrag = ldrag || c.var <= T(0.0);
    const T ksmax = T(4.0) * pi_ / c.dxmeter;  // UG:552-555
    if (bnv2[1] > T(0.0)) ldrag = ldrag || std::sqrt(bnv2[1]) * rulow < ksmax;
    for (int k = kpblmin; k <= kpblmax; ++k)  // UG:559-561
      if (k < kbl) usqj[k] = usqj[1];
    if (!ldrag) {  // UG:563-569
      bnv = std::sqrt(bnv2[1]);
      fr = bnv * rulow * c.var * od;
      fr = c_min(fr, frmax);
      xn = ubar * rulow;
      yn = vbar * rulow;
    }
    if (!ldrag) {  // UG:576-598
      T efact = libm::pow(oa + T(2.), ce * fr / frc);
      efact = c_min(c_max(efact, efmin), efmax);
      const T cleff = T(8.84e-6);
      coefm = libm::pow(T(1.) + ol, oa + T(1.));
      xlinv = coefm * cleff;
      const T tem = fr * fr * c.oc1;
      const T gfobnv = gmax * tem / ((tem + cg) * bnv);
      taub = xlinv * rhobar * ulow * ulow * ulow * gfobnv * efact;  // ugwp_ms /= 0
    } else {  // UG:599-603
      taub = T(0.0);
      xn = T(0.0);
      yn = T(0.0);
    }
  }
  (void)xlinv;

  // UG:613-734: small-scale gravity wave drag (ugwp_ss = 1; ss_taper = 1)
  if (ss_taper > T(1.e-02)) {
    for (int k = kts; k <= kte; ++k) thx[k] = c.t1[k] / c.prslk[k];
    for (int k = kts; k <= kte; ++k) {
      const T tvcon = (T(1.) + fv_ * c.q1[k]);
      thvx[k] = thx[k] * tvcon;
    }
    T hpbl2 = c.hpbl + T(10.);  // UG:635-650
    int kpbl2 = c.kpbl;
    const int kvar = 1;
    for (int k = kts + 1; k <= (c.kpbl > kts + 1 ? c.kpbl : kts + 1); ++k) {
      if (za[k] > T(300.)) {
        kpbl2 = k;
        if (k == c.kpbl)
          hpbl2 = c.hpbl + T(10.);
        else
          hpbl2 = za[k] + T(10.);
        break;
      }
    }
    // the levels read below: thvx(kpbl2), u1 / v1 (kpbl2), the tendencies up to kpbl
    if (kpbl2 < 1 || kpbl2 > kte || c.kpbl > kte) kernel_fail("bl_ugwp_run: kpbl outside the column");
    if ((c.xland1 - T(1.5)) <= T(0.) && T(2.) * c.varss <= c.hpbl) {  // UG:651-713
      if (c.br1 > T(0.) && thvx[kpbl2] - thvx[kts] > T(0.)) {
        const T xlinv_ss = T(0.001) * pi_;
        const T govrth = g_ / (T(0.5) * (thvx[kpbl2] + thvx[kts]));
        const T xnbv = std::sqrt(govrth * (thvx[kpbl2] - thvx[kts]) / hpbl2);
        T tauwavex0, tauwavey0;
        bool prop_test;
        if (u1[kpbl2] == T(0.))
          prop_test = true;
        else if (std::fabs(xnbv / u1[kpbl2]) > xlinv_ss)
          prop_test = true;
        else
          prop_test = false;
        if (prop_test) {
          const T var_temp = c.varss;
          const T var_temp2 = T(0.5) * xnbv * xlinv_ss * ((T(2.) * var_temp) * (T(2.) * var_temp)) * rho[kvar];
          tauwavex0 = var_temp2 * u1[kvar] / (T(1.) + var_temp2 * deltim);
          tauwavex0 = tauwavex0 * ss_taper;
        } else {
          tauwavex0 = T(0.);
        }
        if (v1[kpbl2] == T(0.))
          prop_test = true;
        else if (std::fabs(xnbv / v1[kpbl2]) > xlinv_ss)
          prop_test = true;
        else
          prop_test = false;
        if (prop_test) {
          const T var_temp = c.varss;
          const T var_temp2 = T(0.5) * xnbv * xlinv_ss * ((T(2.) * var_temp) * (T(2.) * var_temp)) * rho[kvar];
          tauwavey0 = var_temp2 * v1[kvar] / (T(1.) + var_temp2 * deltim);
          tauwavey0 = tauwavey0 * ss_taper;
        } else {
          tauwavey0 = T(0.);
        }
        for (int k = kts; k <= c.kpbl; ++k) {  // UG:701-711
          utendwave[k] = T(-1.) * tauwavex0 * T(2.) * c_max((T(1.) - za[k] / hpbl2), T(0.)) / hpbl2;
          vtendwave[k] = T(-1.) * tauwavey0 * T(2.) * c_max((T(1.) - za[k] / hpbl2), T(0.)) / hpbl2;
        }
      }
    }
    for (int k = kts; k <= kte; ++k) {  // UG:715-722
      dudt[k] = dudt[k] + utendwave[k];
      dvdt[k] = dvdt[k] + vtendwave[k];
      c.dtaux3d[k] = c.dtaux3d[k] + utendwave[k];
      c.dtauy3d[k] = c.dtauy3d[k] + vtendwave[k];
      dusfc = dusfc + utendwave[k] * del[k];
      dvsfc = dvsfc + vtendwave[k] * del[k];
    }
    if (ugwp_diags) {  // UG:723-730
      for (int k = kts; k <= kte; ++k) {
        c.dtaux3d_ss[k] = utendwave[k];
        c.dtauy3d_ss[k] = vtendwave[k];
        c.dusfc_ss = c.dusfc_ss + utendwave[k] * del[k];
        c.dvsfc_ss = c.dvsfc_ss + vtendwave[k] * del[k];
      }
    }
  }

  // UG:739-795: turbulent orographic form drag (ugwp_fd = 1)
  if (ss_taper > T(1.E-02)) {
    for (int k = 0; k < KM; ++k) {
      utendform[k] = T(0.);
      vtendform[k] = T(0.);
    }
    if ((c.xland1 - T(1.5)) <= T(0.)) {
      T var_temp = c_min(c.varss, varmax_fd) + c_max(T(0.), beta_fd * (c.varss - varmax_fd));
      const T a1 = a1_coeff * (var_temp * var_temp);
      const T a2 = a1 * a2_coeff;
      const T H_efold = T(1500.);
      for (int k = kts; k <= kte; ++k) {
        const T wsp = std::sqrt(u1[k] * u1[k] + v1[k] * v1[k]);
        var_temp = alpha_fd * coeff_fd * libm::exp(-libm::pow(za[k] / H_efold, T(1.5))) * a2 *
                   libm::pow(za[k], T(-1.2)) * ss_taper;
        utendform[k] = -var_temp * wsp * u1[k] / (T(1.) + var_temp * deltim * wsp);
        vtendform[k] = -var_temp * wsp * v1[k] / (T(1.) + var_temp * deltim * wsp);
        if (za[k] / H_efold > T(4.)) break;
      }
    }
    for (int k = kts; k <= kte; ++k) {  // UG:774-781
      dudt[k] = dudt[k] + utendform[k];
      dvdt[k] = dvdt[k] + vtendform[k];
      c.dtaux3d[k] = c.dtaux3d[k] + utendform[k];
      c.dtauy3d[k] = c.dtauy3d[k] + vtendform[k];
      dusfc = dusfc + utendform[k] * del[k];
      dvsfc = dvsfc + vtendform[k] * del[k];
    }
    if (ugwp_diags) {  // UG:782-789
      for (int k = kts; k <= kte; ++k) {
        c.dtaux3d_fd[k] = utendform[k];
        c.dtauy3d_fd[k] = vtendform[k];
        c.dusfc_fd = c.dusfc_fd + utendform[k] * del[k];
        c.dvsfc_fd = c.dvsfc_fd + vtendform[k] * del[k];
      }
    }
  }
  if (ugwp_diags) {  // UG:798-804
    c.dusfc_ss = -inv_g * c.dusfc_ss;
    c.dvsfc_ss = -inv_g * c.dvsfc_ss;
    c.dusfc_fd = -inv_g * c.dusfc_fd;
    c.dvsfc_fd = -inv_g * c.dvsfc_fd;
  }

  // UG:810-877: the vertical structure of the mesoscale stress (ugwp_ms = 1)
  if (ls_taper > T(1.e-02)) {
    for (int k = kts; k <= kpblmax; ++k)
      if (k <= kbl) taup[k] = taub;
    for (int k = kpblmin; k <= kte - 1; ++k) {
      const int kp1 = k + 1;
      if (k >= kbl) {
        icrilv = icrilv || (usqj[k] < ric) || (velco[k] <= T(0.0));
        brvf = c_max(bnv2[k], bnv2min);
        brvf = std::sqrt(brvf);
      }
      if (k >= kbl && (!ldrag)) {
        if (!icrilv && taup[k] > T(0.0)) {
          const T temv = T(1.0) / velco[k];
          const T tem1 = coefm / dxy * (rho[kp1] + rho[k]) * brvf * velco[k] * T(0.5);
          T hd = std::sqrt(taup[k] / tem1);
          const T fro = brvf * hd * temv;
          const T tem2 = std::sqrt(usqj[k]);
          const T tem = T(1.) + tem2 * fro;
          const T rim = usqj[k] * (T(1.) - fro) / (tem * tem);
          if (rim <= ric) {
            if ((oa <= T(0.)) || (kp1 >= kpblmin)) {
              const T temc = T(2.0) + T(1.0) / tem2;
              hd = velco[k] * (T(2.) * std::sqrt(temc) - temc) / brvf;
              taup[kp1] = tem1 * hd * hd;
            }
          } else {
            taup[kp1] = taup[k];
          }
        }
      }
    }
    if (lcap < kte) {  // UG:867-871
      for (int klcap = lcapp1; klcap <= kte; ++klcap) taup[klcap] = c.prsi[klcap] / c.prsi[lcap] * taup[lcap];
    }
  }

  // UG:883-938: the flow-blocking drag (ugwp_bl = 1)
  if (ls_taper > T(1.e-02)) {
    const T blk_coeff = T(1.92e-4);
    if (!ldrag) {
      int kblk = 0;
      T pe = T(0.0), zblk = T(0.);
      for (int k = kte; k >= kpblmin; --k) {
        if (kblk == 0 && k <= komax) {
          pe = pe + bnv2[k] * (c.zl[komax] - c.zl[k]) * del[k] / g_ / rho[k];
          const T ke = T(0.5) * (u1[k] * u1[k] + v1[k] * v1[k]);
          if (pe >= ke) {
            kblk = k;
            kblk = c_min(kblk, kbl);
            zblk = za[kblk];
          }
        }
      }
      if (kblk != 0) {
        const T cd = c_max(T(2.0) - T(1.0) / od, T(0.0));
        taufb[kts] = T(0.5) * blk_coeff * rhobar * coefm * cd * olp * zblk * (ulow * ulow);
        const T tautem = taufb[kts] / T(kblk - kts);
        for (int k = kts + 1; k <= kblk; ++k) taufb[k] = taufb[k - 1] - tautem;
      }
    }
  }

  // UG:941-1017
  if (ls_taper > T(1.E-02)) {
    taup[kte + 1] = taup[kte];
    for (int k = kts; k <= kte; ++k) {
      taud_ls[k] = T(1.) * (taup[k + 1] - taup[k]) * g_ / del[k];
      taud_bl[k] = T(1.) * (taufb[k + 1] - taufb[k]) * g_ / del[k];
    }
    for (int k = kts; k <= kpblmax - 1; ++k) {  // UG:965-973
      if (c.prsi[k] >= sgmalolev * c.prsi[1]) {
        if ((taud_ls[k] + taud_bl[k]) != T(0.))
          dtfac = c_min(dtfac, std::fabs(velco[k] / (deltim * (taud_ls[k] + taud_bl[k]))));
      } else {
        break;
      }
    }
    for (int k = kts; k <= kte; ++k) {  // UG:975-1000
      T dtfac_meso = T(1.0);
      if (c.prsl[k] <= plolevmeso) {
        if (taud_ls[k] != T(0.)) {
          // velco is (its:ite, kts:kte-1) (UG:217): at k = kte MPAS reads past the array
          if (k == kte) kernel_fail("bl_ugwp_run: prsl(kte) <= 70 Pa with mesoscale drag (MPAS reads velco(kte))");
          dtfac_meso = c_min(dtfac_meso, facmeso * std::fabs(velco[k] / (deltim * taud_ls[k])));
        }
      }
      taud_ls[k] = taud_ls[k] * dtfac * dtfac_meso * ls_taper;
      taud_bl[k] = taud_bl[k] * dtfac * dtfac_meso * ls_taper;
      dtaux2d_ls[k] = taud_ls[k] * xn;
      dtauy2d_ls[k] = taud_ls[k] * yn;
      dtaux2d_bl[k] = taud_bl[k] * xn;
      dtauy2d_bl[k] = taud_bl[k] * yn;
      dudt[k] = dtaux2d_ls[k] + dtaux2d_bl[k] + dudt[k];
      dvdt[k] = dtauy2d_ls[k] + dtauy2d_bl[k] + dvdt[k];
      c.dtaux3d[k] = c.dtaux3d[k] + dtaux2d_ls[k] + dtaux2d_bl[k];
      c.dtauy3d[k] = c.dtauy3d[k] + dtauy2d_ls[k] + dtauy2d_bl[k];
      dusfc = dusfc + (dtaux2d_ls[k] + dtaux2d_bl[k]) * del[k];
      dvsfc = dvsfc + (dtauy2d_ls[k] + dtauy2d_bl[k]) * del[k];
    }
    if (ugwp_diags) {  // UG:1002-1013
      for (int k = kts; k <= kte; ++k) {
        c.dtaux3d_ls[k] = dtaux2d_ls[k];
        c.dtauy3d_ls[k] = dtauy2d_ls[k];
        c.dtaux3d_bl[k] = dtaux2d_bl[k];
        c.dtauy3d_bl[k] = dtauy2d_bl[k];
        c.dusfc_ls = c.dusfc_ls + dtaux2d_ls[k] * del[k];
        c.dvsfc_ls = c.dvsfc_ls + dtauy2d_ls[k] * del[k];
        c.dusfc_bl = c.dusfc_bl + dtaux2d_bl[k] * del[k];
        c.dvsfc_bl = c.dvsfc_bl + dtauy2d_bl[k] * del[k];
      }
    }
  }
  // UG:1019-1032
  c.dusfcg = -inv_g * dusfc;
  c.dvsfcg = -inv_g * dvsfc;
  if (ugwp_diags) {
    c.dusfc_ls = -inv_g * c.dusfc_ls;
    c.dvsfc_ls = -inv_g * c.dvsfc_ls;
    c.dusfc_bl = -inv_g * c.dusfc_bl;
    c.dvsfc_bl = -inv_g * c.dvsfc_bl;
  }
  // UG:1038-1048: the tendencies back to the model grid (the diagnostics stay zonal / meridional)
  for (int k = kts; k <= kte; ++k) {
    c.rublten[k] = c.rublten[k] + dudt[k] * c.cosa + dvdt[k] * c.sina;
    c.rvblten[k] = c.rvblten[k] - dudt[k] * c.sina + dvdt[k] * c.cosa;
  }
}

}  // namespace cppmpas::phys::bl_ugwp
