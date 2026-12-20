// SPDX-License-Identifier: GPL-3.0-or-later
// NaN points of mym_predict, mynn_tendencies, mym_condensation and DMP_mf: synthetic columns with one quiet NaN (both
// signs) in one input, each output printed as its bits, one line per output array. Included by
// nan_points_mynn_ref.cpp (MPAS's own routines, the reference objects of build_ref.sh) and test_mynn_column.cpp
// (`test_mynn_column nanpoints_mynn`, CPPMPAS's port); run_check.sh compares the two outputs line by line. R is the
// working precision (nan_points_mynn::R, declared by the includer), Impl the routines (see mynn_points). The inputs
// are made in double with + - * / only (no libm) and rounded once to R, so the two programs see the same bits.
// What the points pin (the object code of the reference build; minsd / maxsd return the source operand on a NaN):
//   mym_predict BS:2237-2241 and mynn_tendencies BS:3122-3126 (an odd trip count's scalar last iteration: the bound
//   -(0.5*(..)), kmdz(k) the source of the second MAX), the a(k) = Q - P of the tridiagonal solvers (BS:2287, 3153 ..
//   3747), tridiag2's products (BS:4401-4409, NaNs of both signs in one solve), BS:3873 MIN(sqw2(k),qsat) (mixqt 1),
//   BS:2813 / 2823 (cloudpdf 2: sgm the source) and BS:5733 MAXVAL (NaNs skipped; all NaN at mfs:kte=3:rho(2), BS:5734 skipped); DMP_mf's maxwidth clamps
//   BS:4968 / 4970 (cloud_base's product the destination) and BS:4981 (width_flx the destination in double, maxwidth
//   in single), over land and water; mym_length's BS:1126 MAX (mixlength 2: the loop copy of rmo > 0 takes alp2*qkw(k)
//   as the source, the other copy the mass-flux term).
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace nan_points_mynn {

constexpr int N = 40;  // array length, 1-based (element 0 unused), >= kte + 2
using Arr = std::vector<R>;

struct Lcg {  // 64-bit LCG (Knuth's MMIX constants), u() in [0, 1) from the top 53 bits
  std::uint64_t s;
  explicit Lcg(std::uint64_t seed) : s(seed * 2862933555777941757ull + 3037000493ull) {}
  double u() {
    s = s * 6364136223846793005ull + 1442695040888963407ull;
    return double(s >> 11) * (1.0 / 9007199254740992.0);
  }
  double operator()(double a, double b) { return a + (b - a) * u(); }
};

inline R qnan(bool neg) {
  R r;
  if (sizeof(R) == 8) {
    const std::uint64_t u = neg ? 0xfff8000000000000ull : 0x7ff8000000000000ull;
    std::memcpy(&r, &u, 8);
  } else {
    const std::uint32_t u = neg ? 0xffc00000u : 0x7fc00000u;
    std::memcpy(&r, &u, 4);
  }
  return r;
}

inline void put(const std::string& tag, const char* name, const R* a, int n) {  // a[0..n-1]
  std::printf("%s %s", tag.c_str(), name);
  for (int i = 0; i < n; ++i) {
    if (sizeof(R) == 8) {
      std::uint64_t u;
      std::memcpy(&u, &a[i], 8);
      std::printf(" %016llx", static_cast<unsigned long long>(u));
    } else {
      std::uint32_t u;
      std::memcpy(&u, &a[i], 4);
      std::printf(" %08x", u);
    }
  }
  std::printf("\n");
}

// mym_predict (BS:2156): closure 3 (prognostic tsq and cov), bl_mynn_tkebudget on
struct Pred {
  int kte, edmf_tke = 0, tkebudget = 1;
  R closure = R(3.0), delt = R(60.), ust, flt, flq, pmz, phh;
  Arr dz, el, dfq, rho, pdk, pdt, pdq, pdc, qke, tsq, qsq, cov, s_aw, s_awqke;
};
inline Pred make_pred(int kte, std::uint64_t seed) {
  Lcg U(seed);
  Pred p;
  p.kte = kte;
  p.ust = R(U(0.1, 0.6));
  p.flt = R(U(-0.05, 0.2));
  p.flq = R(U(-1e-5, 1e-4));
  p.pmz = R(U(0.5, 1.5));
  p.phh = R(U(0.5, 1.5));
  for (Arr* a : {&p.dz, &p.el, &p.dfq, &p.rho, &p.pdk, &p.pdt, &p.pdq, &p.pdc, &p.qke, &p.tsq, &p.qsq, &p.cov, &p.s_aw,
                 &p.s_awqke})
    a->assign(N, R(0));
  for (int k = 1; k <= kte; ++k) {
    p.dz[k] = R(U(20, 300));
    p.el[k] = R(U(5, 200));
    p.dfq[k] = R(U(0.1, 30));
    p.rho[k] = R(U(0.6, 1.2));
    p.pdk[k] = R(U(-1e-3, 1e-2));
    p.pdt[k] = R(U(-1e-5, 1e-4));
    p.pdq[k] = R(U(-1e-9, 1e-8));
    p.pdc[k] = R(U(-1e-7, 1e-6));
    p.qke[k] = R(U(0.01, 3));
    p.tsq[k] = R(U(0, 0.1));
    p.qsq[k] = R(U(0, 1e-7));
    p.cov[k] = R(U(-1e-5, 1e-5));
  }
  for (int k = 1; k <= kte + 1; ++k) {
    p.s_aw[k] = R(U(-0.05, 0.3));
    p.s_awqke[k] = R(U(-0.05, 0.3));
  }
  return p;
}
inline const char* const kPredOut[] = {"qke", "tsq", "qsq", "cov", "qWT"};  // Impl::pred returns these, kte each

// mynn_tendencies (BS:3020): all species and number concentrations mixed, mass-flux terms set
struct Tend {
  int kte, mixqt, edmf_mom = 1, cloudmix = 1, mixscalars = 1;
  R delt = R(60.), psfc, ust, flt, flq, flqv, flqc, wspd, uoce = R(0), voce = R(0);
  Arr dz, rho, u, v, th, tk, qv, qc, qi, qs, qnc, qni, p, exner, thl, sqv, sqc, sqi, sqs, sqw, qnwfa, qnifa, qnbca,
      ozone, tsq, qsq, cov, tcd, qcd, dfm, dfh, dfq, diss_heat, sub_thl, sub_sqv, sub_u, sub_v, det_thl, det_sqv,
      det_sqc, det_u, det_v, cldfra;
  Arr s_aw, s_awthl, s_awqt, s_awqv, s_awqc, s_awu, s_awv, s_awqnc, s_awqni, s_awqnwfa, s_awqnifa, s_awqnbca, sd_aw,
      sd_awthl, sd_awqt, sd_awqv, sd_awqc, sd_awu, sd_awv;
};
inline Tend make_tend(int kte, int mixqt, std::uint64_t seed) {
  Lcg U(seed);
  Tend t;
  t.kte = kte;
  t.mixqt = mixqt;
  for (Arr* a : {&t.dz, &t.rho, &t.u, &t.v, &t.th, &t.tk, &t.qv, &t.qc, &t.qi, &t.qs, &t.qnc, &t.qni, &t.p, &t.exner,
                 &t.thl, &t.sqv, &t.sqc, &t.sqi, &t.sqs, &t.sqw, &t.qnwfa, &t.qnifa, &t.qnbca, &t.ozone, &t.tsq,
                 &t.qsq, &t.cov, &t.tcd, &t.qcd, &t.dfm, &t.dfh, &t.dfq, &t.diss_heat, &t.sub_thl, &t.sub_sqv,
                 &t.sub_u, &t.sub_v, &t.det_thl, &t.det_sqv, &t.det_sqc, &t.det_u, &t.det_v, &t.cldfra, &t.s_aw,
                 &t.s_awthl, &t.s_awqt, &t.s_awqv, &t.s_awqc, &t.s_awu, &t.s_awv, &t.s_awqnc, &t.s_awqni,
                 &t.s_awqnwfa, &t.s_awqnifa, &t.s_awqnbca, &t.sd_aw, &t.sd_awthl, &t.sd_awqt, &t.sd_awqv, &t.sd_awqc,
                 &t.sd_awu, &t.sd_awv})
    a->assign(N, R(0));
  const double psfc = U(95000, 101000);
  t.psfc = R(psfc);
  t.ust = R(U(0.1, 0.6));
  t.flt = R(U(-0.05, 0.2));
  t.flq = R(U(-1e-5, 1e-4));
  t.flqv = R(U(-1e-5, 1e-4));
  t.flqc = R(U(0, 1e-6));
  t.wspd = R(U(1, 10));
  double pp = psfc;
  for (int k = 1; k <= kte; ++k) {
    const double dz = U(20, 300);
    pp -= 1.1 * 9.81 * dz;
    t.dz[k] = R(dz);
    t.p[k] = R(pp);
    t.qnc[k] = R(U(1e6, 1e8));
    t.qni[k] = R(U(1e2, 1e4));
    t.qnwfa[k] = R(U(1e8, 1e9));
    t.qnifa[k] = R(U(1e5, 1e6));
    t.rho[k] = R(U(0.6, 1.2));
    t.u[k] = R(U(-10, 10));
    t.v[k] = R(U(-10, 10));
    t.th[k] = R(U(290, 310));
    t.tk[k] = R(U(260, 300));
    t.qv[k] = R(U(1e-3, 1.5e-2));
    t.qc[k] = R(U(0, 1e-4));
    t.qi[k] = R(U(0, 1e-5));
    t.qs[k] = R(U(0, 1e-5));
    t.exner[k] = R(U(0.8, 1.0));
    t.thl[k] = R(U(290, 310));
    const double sqv = U(1e-3, 1.5e-2), sqc = U(0, 1e-4);
    t.sqv[k] = R(sqv);
    t.sqc[k] = R(sqc);
    t.sqi[k] = R(U(0, 1e-5));
    t.sqs[k] = R(U(0, 1e-5));
    t.sqw[k] = R(sqv + sqc);
    t.tcd[k] = R(U(-1e-5, 1e-5));
    t.qcd[k] = R(U(-1e-9, 1e-9));
    t.dfm[k] = R(U(0.1, 20));
    t.dfh[k] = R(U(0.1, 20));
    t.diss_heat[k] = R(U(0, 1e-5));
    t.sub_thl[k] = R(U(-1e-5, 1e-5));
    t.sub_sqv[k] = R(U(-1e-8, 1e-8));
    t.sub_u[k] = R(U(-1e-5, 1e-5));
    t.sub_v[k] = R(U(-1e-5, 1e-5));
    t.det_thl[k] = R(U(-1e-5, 1e-5));
    t.det_sqv[k] = R(U(-1e-8, 1e-8));
    t.det_sqc[k] = R(U(-1e-8, 1e-8));
    t.det_u[k] = R(U(-1e-5, 1e-5));
    t.det_v[k] = R(U(-1e-5, 1e-5));
  }
  for (int k = 1; k <= kte + 1; ++k) {
    t.s_aw[k] = R(U(0, 0.3));
    t.s_awthl[k] = R(U(0, 90));
    t.s_awqt[k] = R(U(0, 3e-3));
    t.s_awqv[k] = R(U(0, 3e-3));
    t.s_awqc[k] = R(U(0, 1e-5));
    t.s_awu[k] = R(U(-3, 3));
    t.s_awv[k] = R(U(-3, 3));
    t.sd_aw[k] = R(U(-0.1, 0));
    t.sd_awthl[k] = R(U(-30, 0));
    t.sd_awqt[k] = R(U(-1e-3, 0));
    t.sd_awqv[k] = R(U(-1e-3, 0));
    t.sd_awqc[k] = R(U(-1e-6, 0));
    t.sd_awu[k] = R(U(-1, 1));
    t.sd_awv[k] = R(U(-1, 1));
    t.s_awqnc[k] = R(U(0, 1e7));
    t.s_awqni[k] = R(U(0, 1e3));
    t.s_awqnwfa[k] = R(U(0, 1e8));
    t.s_awqnifa[k] = R(U(0, 1e5));
  }
  return t;
}
inline const char* const kTendOut[] = {"du",  "dv",   "dth",    "dqv",    "dqc", "dqi", "dqs",
                                       "dqnc", "dqni", "dqnwfa", "dqnifa", "thl", "sqw"};  // kte each

// mym_condensation (BS:2600) with bl_mynn_cloudpdf 2 (MPAS's default), over land
struct Cond {
  int kte, pdf = 2;
  R dx = R(3000.), xland = R(1.), pblh = R(600.), hfx = R(100.), rmo = R(-0.01);
  Arr dz, zw, thl, qw, qv, qc, qi, qs, p, exner, tsq, qsq, cov, sh, el, th, vt, vq, sgm, rstoch;
};
inline Cond make_cond(int kte, std::uint64_t seed) {
  Lcg U(seed);
  Cond c;
  c.kte = kte;
  for (Arr* a : {&c.dz, &c.zw, &c.thl, &c.qw, &c.qv, &c.qc, &c.qi, &c.qs, &c.p, &c.exner, &c.tsq, &c.qsq, &c.cov,
                 &c.sh, &c.el, &c.th, &c.vt, &c.vq, &c.sgm, &c.rstoch})
    a->assign(N, R(0));
  double z = 0, pp = 100000;
  for (int k = 1; k <= kte; ++k) {
    const double dz = U(50, 400);
    c.dz[k] = R(dz);
    c.zw[k] = R(z);
    z += dz;
    pp -= 1.15 * 9.81 * dz;
    const double ex = 1.0 - 0.2857 * (1.0 - pp / 1e5);  // (p/p0)**(R/cp) to first order: any profile does
    const double th = 295 + 0.004 * z + U(-0.5, 0.5);
    const double qv = 0.012 / (1.0 + z / 2500.) * U(0.85, 1.1);
    const double qc = U(0, 1) < 0.7 ? U(2e-6, 3e-4) : 0.0;
    c.p[k] = R(pp);
    c.exner[k] = R(ex);
    c.th[k] = R(th);
    c.qv[k] = R(qv);
    c.qc[k] = R(qc);
    c.qw[k] = R(qv + qc);
    c.thl[k] = R(th - 2.5e6 / 1004.5 / ex * qc);
    c.tsq[k] = R(U(0, 0.5));
    c.qsq[k] = R(U(0, 1e-6));
    c.cov[k] = R(U(-1e-4, 1e-4));
    c.sh[k] = R(U(0.1, 1.5));
    c.el[k] = R(U(10, 300));
  }
  c.zw[kte + 1] = R(z);
  return c;
}
inline const char* const kCondOut[] = {"qc_bl", "qi_bl", "cldfra_bl", "vt", "vq", "sgm"};  // kte each

// DMP_mf (BS:5000): a dry convective boundary layer (no condensation in the plumes: edmf_qc 0 below the top), the
// scalar plumes only; maxmf's sign is BS:5733-5734's
struct Mf {
  int kte, kpbl = 1, mom = 0, tke = 0, scal = 1;
  R dt = R(60.), ust = R(0.35), flt = R(0.15), fltv = R(0.17), flq = R(1e-4), flqv = R(1e-4), pblh = R(1200.),
    dx = R(12000.), landsea = R(1.), ts = R(303.), psig = R(1.);
  Arr zw, dz, p, rho, u, v, w, th, thl, thv, tk, qt, qv, qc, qke, qnc, qni, qnwfa, qnifa, qnbca, exner, vt, vq, sgm,
      qc_bl, cldfra_bl, rstoch;
};
inline Mf make_mf(int kte, std::uint64_t seed) {
  Lcg U(seed);
  Mf m;
  m.kte = kte;
  for (Arr* a : {&m.zw, &m.dz, &m.p, &m.rho, &m.u, &m.v, &m.w, &m.th, &m.thl, &m.thv, &m.tk, &m.qt, &m.qv, &m.qc,
                 &m.qke, &m.qnc, &m.qni, &m.qnwfa, &m.qnifa, &m.qnbca, &m.exner, &m.vt, &m.vq, &m.sgm, &m.qc_bl,
                 &m.cldfra_bl, &m.rstoch})
    a->assign(N, R(0));
  double z = 0, pp = 100000, dz = 20;
  for (int k = 1; k <= kte; ++k) {
    if (k == 2) dz = 30;
    if (k > 2) dz = dz * 1.15 < 400 ? dz * 1.15 : 400;
    const double zm = z + 0.5 * dz;
    m.dz[k] = R(dz);
    m.zw[k] = R(z);
    z += dz;
    pp -= 1.15 * 9.81 * dz;
    const double ex = 1.0 - 0.2857 * (1.0 - pp / 1e5);
    const double th = (zm < 60 ? 301.0 - 0.02 * zm : zm < 1200 ? 299.8 : 299.8 + 0.005 * (zm - 1200)) + U(-0.01, 0.01);
    const double qv = 0.004 * (zm < 1200 ? 1.0 : 1.0 / (1.0 + (zm - 1200) / 1500.));
    const double tk = th * ex;
    m.p[k] = R(pp);
    m.exner[k] = R(ex);
    m.th[k] = R(th);
    m.thl[k] = R(th);
    m.thv[k] = R(th * (1 + 0.608 * qv));
    m.tk[k] = R(tk);
    m.qv[k] = R(qv);
    m.qt[k] = R(qv);
    m.rho[k] = R(pp / (287. * tk * (1 + 0.608 * qv)));
    m.u[k] = R(U(3, 6));
    m.v[k] = R(U(-2, 2));
    m.qke[k] = R(zm < 1200 ? 1.0 : 0.05);
    if (zm < 1200) m.kpbl = k;
  }
  m.zw[kte + 1] = R(z);
  return m;
}
// mym_length (BS:808), bl_mynn_mixlength 2: a stable column (dtv > 0) with a mass-flux area and velocity at every level
struct Len {
  int kte = 12, mixlength = 2;
  R xland = R(1.), dx = R(240000.), rmo = R(0.01), flt = R(0.01), fltv = R(0.01), flq = R(1e-5), zi = R(300.),
    psig = R(1.);
  Arr dz, zw, vt, vq, u1, v1, qke, dtv, theta, cldfra, edmf_w1, edmf_a1;
};
inline Len make_len(R rmo) {
  Len l;
  l.rmo = rmo;
  for (Arr* a : {&l.dz, &l.zw, &l.vt, &l.vq, &l.u1, &l.v1, &l.qke, &l.dtv, &l.theta, &l.cldfra, &l.edmf_w1, &l.edmf_a1})
    a->assign(N, R(0));
  double z = 0;
  for (int k = 1; k <= l.kte; ++k) {
    const double dz = 40. + 10. * k;
    l.dz[k] = R(dz);
    l.zw[k] = R(z);
    l.theta[k] = R(300. + 0.003 * z);
    z += dz;
    l.qke[k] = R(0.5);
    l.dtv[k] = R(1e-4);
    l.edmf_w1[k] = R(1.0);
    l.edmf_a1[k] = R(0.05);
  }
  l.zw[l.kte + 1] = R(z);
  for (int k = l.kte + 2; k < N; ++k) l.zw[k] = R(1e9);  // past the column
  return l;
}
inline const char* const kLenOut[] = {"el", "qkw"};  // kte each

// Impl::mf returns maxmf, ktop, ztop, maxwidth, then these (kte each, s_aw* kte + 1)
inline const char* const kMfOut[] = {"edmf_a", "edmf_w",  "edmf_qt", "edmf_thl", "edmf_ent", "edmf_qc", "s_aw",
                                     "s_awthl", "s_awqt", "s_awqv", "s_awqc",   "sub_thl",  "sub_sqv", "det_thl",
                                     "det_sqv", "det_sqc", "vt",    "vq",      "qc_bl",    "cldfra_bl"};

template <class V>
void put_arrays(const std::string& tag, const V& out, const char* const* names, int narr, int kte, int extra_s_aw) {
  int at = 0;
  for (int i = 0; i < narr; ++i) {
    const int n = (extra_s_aw && std::strncmp(names[i], "s_aw", 4) == 0) ? kte + 1 : kte;
    put(tag, names[i], &out[at], n);
    at += n;
  }
}

// every point, in order. Impl: std::vector<R> pred(Pred), tend(Tend), cond(Cond), mf(Mf), len(Len) (the outputs above)
template <class Impl>
void mynn_points(Impl& im) {
  char tag[160];
  // mym_predict: an odd (7: the scalar last iteration of BS:2237) and an even (8) trip count; NaN s_aw(kte),
  // s_aw(kte-1) and dfq(kte-1) (kqdz / kmdz there)
  for (int kte : {7, 8})
    for (int what = 0; what < 4; ++what)
      for (int neg = 0; neg < 2; ++neg) {
        Pred p = make_pred(kte, 100 + kte);
        const char* nm = "none";
        if (what == 1) nm = "s_aw", p.s_aw[kte] = qnan(neg);
        if (what == 2) nm = "s_aw", p.s_aw[kte - 1] = qnan(neg);
        if (what == 3) nm = "dfq", p.dfq[kte - 1] = qnan(neg);
        if (what == 0 && neg) continue;
        std::snprintf(tag, sizeof tag, "pred:kte=%d:%s(%d)=%s", kte, nm, what == 1 ? kte : kte - 1, neg ? "-N" : "+N");
        put_arrays(tag, im.pred(p), kPredOut, 5, kte, 0);
      }
  // mynn_tendencies: trip counts 5, 7 (odd) and 8, mixqt 0 and 1; NaN s_aw(kte), s_aw(kte-1), dfm(kte-1) and
  // dfh(kte-1) (BS:3122's clamps, the a(k) of the solvers) and exner, thl, p at mid level (BS:3873 with mixqt 1)
  for (int kte : {5, 7, 8})
    for (int mixqt : {0, 1})
      for (int what = 0; what < 8; ++what)
        for (int neg = 0; neg < 2; ++neg) {
          if (what == 0 && neg) continue;
          Tend t = make_tend(kte, mixqt, 200 + kte);
          const int km = kte / 2;
          const char* nm = "none";
          int k = 0;
          if (what == 1) nm = "s_aw", k = kte, t.s_aw[k] = qnan(neg);
          if (what == 2) nm = "s_aw", k = kte - 1, t.s_aw[k] = qnan(neg);
          if (what == 3) nm = "dfm", k = kte - 1, t.dfm[k] = qnan(neg);
          if (what == 4) nm = "dfh", k = kte - 1, t.dfh[k] = qnan(neg);
          if (what == 5) nm = "exner", k = km, t.exner[k] = qnan(neg);
          if (what == 6) nm = "thl", k = km, t.thl[k] = qnan(neg);
          if (what == 7) nm = "p", k = km, t.p[k] = qnan(neg);
          std::snprintf(tag, sizeof tag, "tend:kte=%d:mixqt=%d:%s(%d)=%s", kte, mixqt, nm, k, neg ? "-N" : "+N");
          put_arrays(tag, im.tend(t), kTendOut, 13, kte, 0);
        }
  // mym_condensation, cloudpdf 2: NaN p, exner and th at each level (qsat_tk NaN: BS:2813 / 2823)
  constexpr int kc = 20;
  for (int k = 0; k <= kc; ++k)
    for (int what = 0; what < 3; ++what)
      for (int neg = 0; neg < 2; ++neg) {
        if (k == 0 && (what || neg)) continue;
        Cond c = make_cond(kc, 400);
        const char* nm = k == 0 ? "none" : what == 0 ? "p" : what == 1 ? "exner" : "th";
        if (k && what == 0) c.p[k] = qnan(neg);
        if (k && what == 1) c.exner[k] = qnan(neg);
        if (k && what == 2) c.th[k] = qnan(neg);
        std::snprintf(tag, sizeof tag, "cond:kte=%d:%s(%d)=%s", kc, nm, k, neg ? "-N" : "+N");
        put_arrays(tag, im.cond(c), kCondOut, 6, kc, 0);
      }
  // DMP_mf: NaN rho at each level (a NaN edmf_qc at the plume top: BS:5733's MAXVAL)
  constexpr int km = 24;
  for (int k = 0; k <= km; ++k)
    for (int neg = 0; neg < 2; ++neg) {
      if (k == 0 && neg) continue;
      Mf m = make_mf(km, 500);
      if (k) m.rho[k] = qnan(neg);
      std::snprintf(tag, sizeof tag, "mf:kte=%d:rho(%d)=%s", km, k, neg ? "-N" : "+N");
      const std::vector<R> o = im.mf(m);
      put(tag, "maxmf:ktop:ztop:maxwidth", &o[0], 4);
      const std::vector<R> rest(o.begin() + 4, o.end());
      put_arrays(tag, rest, kMfOut, 20, km, 1);
    }
  // DMP_mf's maxwidth (BS:4963-4981): pblh 500 m (1.1*pblh below width_flx), a cloud base at the first level above
  // 500 m (qc_bl, cldfra_bl), over land and water; a NaN zw at the cloud base's upper face (cloud_base NaN) or a NaN
  // pblh
  for (int sea = 0; sea < 2; ++sea)
    for (int what = 1; what <= 2; ++what)
      for (int neg = 0; neg < 2; ++neg) {
        Mf m = make_mf(km, 500);
        m.landsea = sea ? R(2.) : R(1.);
        m.pblh = R(500.);
        int kc = 1;
        while (m.zw[kc] <= R(500.)) ++kc;
        m.qc_bl[kc] = R(1e-4);
        m.cldfra_bl[kc] = R(0.8);
        if (what == 1) m.zw[kc + 1] = qnan(neg);
        if (what == 2) m.pblh = qnan(neg);
        std::snprintf(tag, sizeof tag, "mfw:kte=%d:landsea=%d:%s=%s", km, sea + 1, what == 1 ? "zw(kc+1)" : "pblh",
                      neg ? "-N" : "+N");
        const std::vector<R> o = im.mf(m);
        put(tag, "maxmf:ktop:ztop:maxwidth", &o[0], 4);
        const std::vector<R> rest(o.begin() + 4, o.end());
        put_arrays(tag, rest, kMfOut, 20, km, 1);
      }
  // BS:5733's all-NaN MAXVAL: a shallow column (the plume's top at level 2) with a NaN rho at one level (rhoz of both
  // faces NaN: edmf_qc(1:ktop) all NaN, MPAS skips BS:5734)
  for (int km2 : {3, 4})
    for (int j = 1; j <= km2; ++j)
      for (int neg = 0; neg < 2; ++neg) {
        Mf m = make_mf(km2, 700 + km2);
        m.rho[j] = qnan(neg);
        std::snprintf(tag, sizeof tag, "mfs:kte=%d:rho(%d)=%s", km2, j, neg ? "-N" : "+N");
        const std::vector<R> o = im.mf(m);
        put(tag, "maxmf:ktop:ztop:maxwidth", &o[0], 4);
        const std::vector<R> rest(o.begin() + 4, o.end());
        put_arrays(tag, rest, kMfOut, 20, km2, 1);
      }
  // mym_length, mixlength 2, rmo > 0 and < 0: a NaN edmf_a1 or edmf_w1 at level 5 (BS:1126's k-1 at k = 6)
  for (int pos = 0; pos < 2; ++pos)
    for (int what = 0; what < 3; ++what)
      for (int neg = 0; neg < 2; ++neg) {
        if (what == 0 && neg) continue;
        Len l = make_len(pos ? R(-0.01) : R(0.01));
        if (what == 1) l.edmf_a1[5] = qnan(neg);
        if (what == 2) l.edmf_w1[5] = qnan(neg);
        std::snprintf(tag, sizeof tag, "len:rmo=%s:%s(5)=%s", pos ? "-0.01" : "+0.01",
                      what == 0 ? "none" : what == 1 ? "edmf_a1" : "edmf_w1", neg ? "-N" : "+N");
        put_arrays(tag, im.len(l), kLenOut, 2, l.kte, 0);
      }
}

}  // namespace nan_points_mynn
