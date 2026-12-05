// SPDX-License-Identifier: GPL-3.0-or-later
// CAM longwave radiation of one column (cam_column.hpp): radclwmx (RC:4565-5512) and what it calls: radtpl
// (RC:4377-4562), radoz2 (RC:7694-7754), trcpth (CS:1523-1673), aer_pth / aer_trn (RC:1313-1424), radems
// (RC:3442-4375) with trcplk (CS:1431-1521) and trcems (CS:1022-1293), radabs (RC:2032-3438) with trcab (CS:441-725)
// and trcabn (CS:729-1018); trcmix (CS:1295-1429). RC = physics_wrf/module_ra_cam.F, CS = module_ra_cam_support.F.
//
// libm: every call site's entry from the reference object code (see cam_column.hpp). vexp / vlog / vpow: a loop over
// i that gfortran vectorises (the 2-lane libmvec function in a pair, the scalar one for the last column of an odd
// count); exp / log / log10 / pow: a scalar call (a loop gfortran does not vectorise, or a call it hoists).
#include <cmath>
#include <limits>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/cam/cam_column.hpp"
#include "physics/cam/cam_lw_detail.hpp"

namespace cppmpas::phys::cam {

using detail::c_max;
using detail::c_min;

namespace {

// psi / phi / fh2oself (CS:2669-2776): functions the object code calls (radtpl, radems and radabs call them)
CPPMPAS_HD double psi(double tpx, int iband) {
  constexpr double psi_r0[2] = {real(5.65308452E-01), -real(7.30087891E+01)};
  constexpr double psi_r1[2] = {real(4.07519005E-03), real(1.22199547E+00)};
  constexpr double psi_r2[2] = {-real(1.04347237E-05), -real(7.12256227E-03)};
  constexpr double psi_r3[2] = {real(1.23765354E-08), real(1.47852825E-05)};
  const int b = iband - 1;
  return (((psi_r3[b] * tpx) + psi_r2[b]) * tpx + psi_r1[b]) * tpx + psi_r0[b];
}
CPPMPAS_HD double phi(double tpx, int iband) {
  constexpr double phi_r0[2] = {real(9.60917711E-01), -real(2.21031342E+01)};
  constexpr double phi_r1[2] = {real(4.86076751E-04), real(4.24062610E-01)};
  constexpr double phi_r2[2] = {-real(1.84806265E-06), -real(2.95543415E-03)};
  constexpr double phi_r3[2] = {real(2.11239959E-09), real(7.52470896E-06)};
  const int b = iband - 1;
  return (((phi_r3[b] * tpx) + phi_r2[b]) * tpx + phi_r1[b]) * tpx + phi_r0[b];
}
CPPMPAS_HD double fh2oself(double temp) { return libm::pow(double(real(2.0727484)), (real(296.0) - temp) / real(36.0)); }

// the statement function dbvt of radems / radabs (RC:3796-3797, 2407-2408)
CPPMPAS_HD inline double dbvt(double t) {
  return (-real(2.8911366682e-4) + (real(2.3771251896e-6) + real(1.1305188929e-10) * t) * t) /
         (real(1.0) + (-real(6.1364820707e-3) + real(1.5550319767e-5) * t) * t);
}
// fo3 (RC:3799) and func (CS:600, 890, 1171)
CPPMPAS_HD inline double fo3(double ux, double vx) { return ux / std::sqrt(real(4.) + ux * (real(1.) + vx)); }
CPPMPAS_HD inline double func(double u, double b) { return u / std::sqrt(real(4.0) + u * (real(1.0) + real(1.0) / b)); }

// int(aint(dvar,r8)) + 1 clamped to [1, n - 1] and the weight dvar - floor(dvar) (FLOOR: a default integer)
struct Idx {
  int i, i1;
  double w, w1;
};
CPPMPAS_HD inline Idx table_index(double dvar, int n) {
  Idx r;
  r.i = detail::i_min(detail::i_max(int(std::trunc(dvar)) + 1, 1), n - 1);
  r.i1 = r.i + 1;
  r.w = dvar - double(int(std::floor(dvar)));
  r.w1 = real(1.0) - r.w;
  return r;
}

// trcab / trcabn / trcems data (CS:588-595, 878-885, 1159-1166, identical): local constants of each routine, as in
// the Fortran (a namespace-scope array indexed in a loop has no device copy in the CUDA build)
#define CAM_TRC_DATA                                                                                              \
  constexpr double g1[6] = {real(0.0468556), real(0.0397454), real(0.0407664), real(0.0304380), real(0.0540398), real(0.0321962)}; \
  constexpr double g2[6] = {real(14.4832), real(4.30242), real(5.23523), real(3.25342), real(0.698935), real(16.5599)}; \
  constexpr double g3[6] = {real(26.1898), real(18.4476), real(15.3633), real(12.1927), real(9.14992), real(8.07092)}; \
  constexpr double g4[6] = {real(0.0261782), real(0.0369516), real(0.0307266), real(0.0243854), real(0.0182932), real(0.0161418)}; \
  constexpr double ab[6] = {real(3.0857e-2), real(2.3524e-2), real(1.7310e-2), real(2.6661e-2), real(2.8074e-2), real(2.2915e-2)}; \
  constexpr double bb[6] = {-real(1.3512e-4), -real(6.8320e-5), -real(3.2609e-5), -real(1.0228e-5), -real(9.5743e-5), -real(1.0304e-4)}; \
  constexpr double abp[6] = {real(2.9129e-2), real(2.4101e-2), real(1.9821e-2), real(2.6904e-2), real(2.9458e-2), real(1.9892e-2)}; \
  constexpr double bbp[6] = {-real(1.3139e-4), -real(5.5688e-5), -real(4.6380e-5), -real(8.0362e-5), -real(1.0115e-4), -real(8.8061e-5)};
// CS:113-117 (idx_LW_*: indices of aer_trn_ttl's bands)
constexpr int idx_LW_0500_0650 = 3, idx_LW_0650_0800 = 4, idx_LW_0800_1000 = 5, idx_LW_1000_1200 = 6,
              idx_LW_1200_2000 = 7;

}  // namespace

// The h2o look-up: the 32-term sum of radabs / radems (RC:2689-2721 and the seven like it), in the source's order:
// for (ip, ip1) x (itp, itp1) x (iu, iu1) x ((ite, irh), (ite, irh1), (ite1, irh), (ite1, irh1)), each term
// table * w<p><tp>_<te><rh> * wu<..>, summed left to right
CPPMPAS_HD double detail::h2o_table_sum(const double* tab, int ip, int ip1, int itp, int itp1, int iu, int iu1, int ite,
                             int ite1, int irh, int irh1, const H2oWeights& w, double wu, double wu1) {
  auto e = [&](int a, int b, int c, int d, int f) { return tab[CamTables::ix5(a, b, c, d, f)]; };
  const int ips[2] = {ip, ip1}, itps[2] = {itp, itp1}, ius[2] = {iu, iu1}, ites[2] = {ite, ite1}, irhs[2] = {irh, irh1};
  const double wus[2] = {wu1, wu};
  double s = real(0.0);
  bool first = true;
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b)
      for (int c = 0; c < 2; ++c)
        for (int d = 0; d < 2; ++d)
          for (int f = 0; f < 2; ++f) {
            // w<p><tp>_<te><rh>: p = 1 - a (wp1 for ip, wp for ip1), tp = 1 - b, te = 1 - d, rh = 1 - f
            const double term = e(ips[a], itps[b], ius[c], ites[d], irhs[f]) * w.w[1 - a][1 - b][1 - d][1 - f] * wus[c];
            if (first) {
              s = term;
              first = false;
            } else {
              s = s + term;
            }
          }
  return s;
}

// The weights of the look-up (RC:2575-2587 and 2662-2677): w_<tp>_<te><rh> then w<p><tp>_<te><rh>
CPPMPAS_HD detail::H2oWeights detail::h2o_weights(double wtp, double wtp1, double wte, double wte1, double wrh,
                                                  double wrh1, double wp, double wp1) {
  const double w_0_0_ = wtp * wte, w_0_1_ = wtp * wte1, w_1_0_ = wtp1 * wte, w_1_1_ = wtp1 * wte1;
  double w_[2][2][2];  // w_<tp>_<te><rh>
  w_[0][0][0] = w_0_0_ * wrh;
  w_[0][0][1] = w_0_0_ * wrh1;
  w_[0][1][0] = w_0_1_ * wrh;
  w_[0][1][1] = w_0_1_ * wrh1;
  w_[1][0][0] = w_1_0_ * wrh;
  w_[1][0][1] = w_1_0_ * wrh1;
  w_[1][1][0] = w_1_1_ * wrh;
  w_[1][1][1] = w_1_1_ * wrh1;
  H2oWeights r;
  for (int tp = 0; tp < 2; ++tp)
    for (int te = 0; te < 2; ++te)
      for (int rh = 0; rh < 2; ++rh) {
        r.w[0][tp][te][rh] = wp * w_[tp][te][rh];
        r.w[1][tp][te][rh] = wp1 * w_[tp][te][rh];
      }
  return r;
}

}  // namespace cppmpas::phys::cam

namespace cppmpas::phys::cam {

namespace {
// aer_trn (RC:1313-1391) with strat_volcanic = .false. (CS:356): aer_trn_ttl = 1.0 for every pair of levels and
// band; aer_trn_ngh = 1.0 in radabs (RC:3104-3106). The products with them are kept (x*1.0 is x, bit for bit).
constexpr double aer_trn_ttl = real(1.0);
constexpr double aer_trn_ngh = real(1.0);
CPPMPAS_HD inline double p4(double x) {  // x**4: gfortran's integer power, (x*x)*(x*x)
  const double x2 = x * x;
  return x2 * x2;
}
CPPMPAS_HD inline double p3(double x) { return (x * x) * x; }  // x**3
}  // namespace


CPPMPAS_HD void Column::lw_alloc() {
  Lw& L = lw_;
  A1* const pverp_arrays[] = {&L.plco2, &L.plh2o, &L.plol, &L.plos, &L.aer_mpp, &L.co2em, &L.cldp, &L.ful, &L.fsul,
                              &L.fdl, &L.fsdl, &L.tplnka, &L.s2c, &L.tcg, &L.w, &L.h2otr, &L.co2t, &L.tint, &L.tint4,
                              &L.tlayr, &L.tlayr4, &L.ucfc11, &L.ucfc12, &L.un2o0, &L.un2o1, &L.uch4, &L.uco211,
                              &L.uco212, &L.uco213, &L.uco221, &L.uco222, &L.uco223, &L.bn2o0, &L.bn2o1, &L.bch4,
                              &L.uptype, &L.h2oems, &L.co2ems, &L.o3ems, &L.emstrc, &L.pnmsq, &L.dbvtit};
  for (A1* a : pverp_arrays) *a = ar_.a1(1, pverp);
  A1* const pver_arrays[] = {&L.co2eml, &L.asort, &L.dbvtly};
  for (A1* a : pver_arrays) *a = ar_.a1(1, pver);
  L.fclb4 = ar_.a1(-1, pver);
  L.fclt4 = ar_.a1(0, pver);
  L.emx = ar_.a1(0, pverp);
  L.s = ar_.a2(1, pverp, 1, pverp);
  L.plh2ob = ar_.a2(1, nbands, 1, pverp);
  L.wb = ar_.a2(1, nbands, 1, pverp);
  L.abplnk1 = ar_.a2(1, 14, 1, pverp);
  L.abplnk2 = ar_.a2(1, 14, 1, pverp);
  L.kx1 = ar_.i1(1, pverp);
  L.kx2 = ar_.i1(0, pverp);
  L.nxs = ar_.i1(1, pverp);
  L.ksort = ar_.i1(0, pverp);
  L.kxs = ar_.i2(0, pverp, 1, pverp);
  L.emplnk = ar_.a1(1, 14);
  L.ncolmx = ar_.i1(0, pverp);
}

CPPMPAS_HD void Column::trcmix() {  // CS:1295-1429 (pmid in Pa)
  const double rmwn2o = T.mwn2o / T.mwdry, rmwch4 = T.mwch4 / T.mwdry, rmwf11 = T.mwf11 / T.mwdry,
               rmwf12 = T.mwf12 / T.mwdry;
  double coslat = detail::vcos(lv, clat);  // CS:1376-1378 (_ZGVbN2v_cos)
  const double ch40 = rmwch4 * ch4vmr, n2o0 = rmwn2o * n2ovmr, cfc110 = rmwf11 * f11vmr, cfc120 = rmwf12 * f12vmr;
  coslat = detail::vcos(lv, clat);  // CS:1387-1389, again
  for (int k = 1; k <= pver; ++k) {
    const double dlat = std::fabs(real(57.2958) * clat);
    double xn2o, xch4, xcfc11, xcfc12;
    if (dlat <= real(45.0)) {
      xn2o = real(0.3478) + real(0.00116) * dlat;
      xch4 = real(0.2353);
      xcfc11 = real(0.7273) + real(0.00606) * dlat;
      xcfc12 = real(0.4000) + real(0.00222) * dlat;
    } else {
      xn2o = real(0.4000) + real(0.013333) * (dlat - 45);
      xch4 = real(0.2353) + real(0.0225489) * (dlat - 45);
      xcfc11 = real(1.00) + real(0.013333) * (dlat - 45);
      xcfc12 = real(0.50) + real(0.024444) * (dlat - 45);
    }
    const double ptrop = real(250.0e2) - real(150.0e2) * (coslat * coslat);  // coslat**2.0
    if (pmid(k) >= ptrop) {
      ch4(k) = ch40;
      n2o(k) = n2o0;
      cfc11(k) = cfc110;
      cfc12(k) = cfc120;
    } else {
      const double pratio = pmid(k) / ptrop;
      ch4(k) = ch40 * libm::pow(pratio, xch4);
      n2o(k) = n2o0 * libm::pow(pratio, xn2o);
      cfc11(k) = cfc110 * libm::pow(pratio, xcfc11);
      cfc12(k) = cfc120 * libm::pow(pratio, xcfc12);
    }
  }
}

// RC:4377-4562 (pnm: radctl's pnm, the interfaces in dyn/cm2; tnm: t; qnm: q(:,1); pmln / piln: lnpmid / lnpint)
CPPMPAS_HD void Column::radtpl() {
  Lw& L = lw_;
  const A1 pnm = this->pnm;
  auto tnm = [&](int k) { return t(k); };
  auto qnm = [&](int k) { return q(k, 1); };
  const int nt = T.ntoplw;
  const double repsil = real(1.) / T.epsilo;
  const double cpwpl = T.amco2 / T.amd * real(0.5) / (T.gravit * T.p0);
  L.plh2o(nt) = T.rgsslp * qnm(nt) * pnm(nt) * pnm(nt);
  L.plco2(nt) = co2vmr_ * cpwpl * pnm(nt) * pnm(nt);
  for (int k = nt; k <= pver; ++k) {
    L.plh2o(k + 1) = L.plh2o(k) + T.rgsslp * (pnm(k + 1) * pnm(k + 1) - pnm(k) * pnm(k)) * qnm(k);
    L.plco2(k + 1) = co2vmr_ * cpwpl * (pnm(k + 1) * pnm(k + 1));
  }
  L.tint4(pverp) = lwups / T.stebol;
  L.tint(pverp) = std::sqrt(std::sqrt(L.tint4(pverp)));
  L.tplnka(nt) = tnm(nt);
  L.tint(nt) = L.tplnka(nt);
  L.tlayr4(nt) = p4(L.tplnka(nt));
  L.tint4(nt) = L.tlayr4(nt);
  for (int k = nt + 1; k <= pver; ++k) {
    const double dy = (lnpint(k) - lnpmid(k)) / (lnpmid(k - 1) - lnpmid(k));
    L.tint(k) = tnm(k) - dy * (tnm(k) - tnm(k - 1));
    L.tint4(k) = p4(L.tint(k));
  }
  for (int k = nt + 1; k <= pverp; ++k) {
    L.tlayr(k) = tnm(k - 1);
    L.tlayr4(k) = p4(L.tlayr(k));
    L.tplnka(k) = real(.5) * (L.tint(k) + L.tint(k - 1));
  }
  L.tplnke = L.tplnka(nt);
  L.tlayr(nt) = L.tint(nt);
  L.tcg(nt) = T.rga * qnm(nt) * pnm(nt) * tnm(nt);
  L.w(nt) = T.sslp * (L.plh2o(nt) * real(2.)) / pnm(nt);
  L.wb(1, nt) = L.w(nt) * phi(tnm(nt), 1);
  L.wb(2, nt) = L.w(nt) * phi(tnm(nt), 2);
  L.plh2ob(1, nt) = L.plh2o(nt) * psi(tnm(nt), 1);
  L.plh2ob(2, nt) = L.plh2o(nt) * psi(tnm(nt), 2);
  L.s2c(nt) = L.plh2o(nt) * fh2oself(tnm(nt)) * qnm(nt) * repsil;
  for (int k = nt; k <= pver; ++k) {
    const double dpnm = pnm(k + 1) - pnm(k);
    const double dpnmsq = pnm(k + 1) * pnm(k + 1) - pnm(k) * pnm(k);
    const double dw = T.rga * qnm(k) * dpnm;
    const int kp1 = k + 1;
    L.w(kp1) = L.w(k) + dw;
    L.wb(1, kp1) = L.wb(1, k) + dw * phi(tnm(k), 1);
    L.wb(2, kp1) = L.wb(2, k) + dw * phi(tnm(k), 2);
    const double dplh2o = L.plh2o(kp1) - L.plh2o(k);
    L.plh2ob(1, kp1) = L.plh2ob(1, k) + dplh2o * psi(tnm(k), 1);
    L.plh2ob(2, kp1) = L.plh2ob(2, k) + dplh2o * psi(tnm(k), 2);
    L.tcg(kp1) = L.tcg(k) + dw * tnm(k);
    L.s2c(kp1) = L.s2c(k) + T.rgsslp * dpnmsq * qnm(k) * fh2oself(tnm(k)) * qnm(k) * repsil;
  }
}

// RC:7694-7754 (pint: the interfaces in dyn/cm2)
CPPMPAS_HD void Column::radoz2() {
  Lw& L = lw_;
  const int nt = T.ntoplw;
  L.plos(nt) = real(0.1) * T.cplos * o3vmr(nt) * pnm(nt);
  L.plol(nt) = real(0.01) * T.cplol * o3vmr(nt) * pnm(nt) * pnm(nt);
  for (int k = nt + 1; k <= pverp; ++k) {
    L.plos(k) = L.plos(k - 1) + real(0.1) * T.cplos * o3vmr(k - 1) * (pnm(k) - pnm(k - 1));
    L.plol(k) = L.plol(k - 1) + real(0.01) * T.cplol * o3vmr(k - 1) * (pnm(k) * pnm(k) - pnm(k - 1) * pnm(k - 1));
  }
}

// CS:1523-1673. The ntoplw loop (CS:1609-1632) is vectorised (_ZGVbN2v_exp, _ZGVbN2vv_pow); the level loop is not.
CPPMPAS_HD void Column::trcpth(const CamCall& c) {
  Lw& L = lw_;
  auto tnm = [&](int k) { return t(k); };
  auto qnm = [&](int k) { return q(k, 1); };
  const int nt = T.ntoplw;
  const double diff = real(1.66);
  const double rga = T.rga, sslp = T.sslp, co2mmr = c.co2mmr;
  {
    const int k = nt;
    L.ucfc11(k) = real(1.8) * cfc11(k) * pnm(k) * rga;
    L.ucfc12(k) = real(1.8) * cfc12(k) * pnm(k) * rga;
    L.un2o0(k) = diff * real(1.02346e5) * n2o(k) * pnm(k) * rga / std::sqrt(tnm(k));
    L.un2o1(k) = diff * real(2.01909) * L.un2o0(k) * detail::vexp(lv, -real(847.36) / tnm(k));
    L.uch4(k) = diff * real(8.60957e4) * ch4(k) * pnm(k) * rga / std::sqrt(tnm(k));
    const double co2fac = diff * co2mmr * pnm(k) * rga;
    const double alpha1 = detail::vpow(lv, real(1.0) - detail::vexp(lv, -real(1540.0) / tnm(k)), real(3.0)) / std::sqrt(tnm(k));
    const double alpha2 = detail::vpow(lv, real(1.0) - detail::vexp(lv, -real(1360.0) / tnm(k)), real(3.0)) / std::sqrt(tnm(k));
    L.uco211(k) = real(3.42217e3) * co2fac * alpha1 * detail::vexp(lv, -real(1849.7) / tnm(k));
    L.uco212(k) = real(6.02454e3) * co2fac * alpha1 * detail::vexp(lv, -real(2782.1) / tnm(k));
    L.uco213(k) = real(5.53143e3) * co2fac * alpha1 * detail::vexp(lv, -real(3723.2) / tnm(k));
    L.uco221(k) = real(3.88984e3) * co2fac * alpha2 * detail::vexp(lv, -real(1997.6) / tnm(k));
    L.uco222(k) = real(3.67108e3) * co2fac * alpha2 * detail::vexp(lv, -real(3843.8) / tnm(k));
    L.uco223(k) = real(6.50642e3) * co2fac * alpha2 * detail::vexp(lv, -real(2989.7) / tnm(k));
    L.bn2o0(k) = diff * real(19.399) * (pnm(k) * pnm(k)) * n2o(k) * real(1.02346e5) * rga / (sslp * tnm(k));
    L.bn2o1(k) = L.bn2o0(k) * detail::vexp(lv, -real(847.36) / tnm(k)) * real(2.06646e5);
    L.bch4(k) = diff * real(2.94449) * ch4(k) * (pnm(k) * pnm(k)) * rga * real(8.60957e4) / (sslp * tnm(k));
    L.uptype(k) = diff * qnm(k) * (pnm(k) * pnm(k)) * detail::vexp(lv, real(1800.0) * (real(1.0) / tnm(k) - real(1.0) / real(296.0))) * rga / sslp;
  }
  for (int k = nt; k <= pver; ++k) {
    const double rt = real(1.) / tnm(k);
    const double rsqrt = std::sqrt(rt);
    const double pbar = real(0.5) * (pnm(k + 1) + pnm(k)) / sslp;
    const double dpnm = (pnm(k + 1) - pnm(k)) * rga;
    const double alpha1 = diff * rsqrt * libm::pow(real(1.0) - libm::exp(-real(1540.0) / tnm(k)), double(real(3.0)));
    const double alpha2 = diff * rsqrt * libm::pow(real(1.0) - libm::exp(-real(1360.0) / tnm(k)), double(real(3.0)));
    L.ucfc11(k + 1) = L.ucfc11(k) + real(1.8) * cfc11(k) * dpnm;
    L.ucfc12(k + 1) = L.ucfc12(k) + real(1.8) * cfc12(k) * dpnm;
    L.un2o0(k + 1) = L.un2o0(k) + diff * real(1.02346e5) * n2o(k) * rsqrt * dpnm;
    L.un2o1(k + 1) = L.un2o1(k) + diff * real(2.06646e5) * n2o(k) * rsqrt * libm::exp(-real(847.36) / tnm(k)) * dpnm;
    L.uch4(k + 1) = L.uch4(k) + diff * real(8.60957e4) * ch4(k) * rsqrt * dpnm;
    L.uco211(k + 1) = L.uco211(k) + real(1.15) * real(3.42217e3) * alpha1 * co2mmr * libm::exp(-real(1849.7) / tnm(k)) * dpnm;
    L.uco212(k + 1) = L.uco212(k) + real(1.15) * real(6.02454e3) * alpha1 * co2mmr * libm::exp(-real(2782.1) / tnm(k)) * dpnm;
    L.uco213(k + 1) = L.uco213(k) + real(1.15) * real(5.53143e3) * alpha1 * co2mmr * libm::exp(-real(3723.2) / tnm(k)) * dpnm;
    L.uco221(k + 1) = L.uco221(k) + real(1.15) * real(3.88984e3) * alpha2 * co2mmr * libm::exp(-real(1997.6) / tnm(k)) * dpnm;
    L.uco222(k + 1) = L.uco222(k) + real(1.15) * real(3.67108e3) * alpha2 * co2mmr * libm::exp(-real(3843.8) / tnm(k)) * dpnm;
    L.uco223(k + 1) = L.uco223(k) + real(1.15) * real(6.50642e3) * alpha2 * co2mmr * libm::exp(-real(2989.7) / tnm(k)) * dpnm;
    L.bn2o0(k + 1) = L.bn2o0(k) + diff * real(19.399) * pbar * rt * real(1.02346e5) * n2o(k) * dpnm;
    L.bn2o1(k + 1) = L.bn2o1(k) + diff * real(19.399) * pbar * rt * real(2.06646e5) * libm::exp(-real(847.36) / tnm(k)) * n2o(k) * dpnm;
    L.bch4(k + 1) = L.bch4(k) + diff * real(2.94449) * rt * pbar * real(8.60957e4) * ch4(k) * dpnm;
    L.uptype(k + 1) = L.uptype(k) + diff * qnm(k) * libm::exp(real(1800.0) * (real(1.0) / tnm(k) - real(1.0) / real(296.0))) * pbar * dpnm;
  }
}

// CS:1431-1521. emplnk: gfortran interchanges the loops and vectorises over wvl (14 bands, 7 pairs; no scalar tail),
// with tplnke**4.0 a scalar pow per column; abplnk1 / abplnk2: vectorised over i.
CPPMPAS_HD void Column::trcplk() {
  Lw& L = lw_;
  constexpr double f1[14] = {real(5.85713e8), real(7.94950e8), real(1.47009e9), real(1.40031e9), real(1.34853e8), real(1.05158e9), real(3.35370e8),
                             real(3.99601e8), real(5.35994e8), real(8.42955e8), real(4.63682e8), real(5.18944e8), real(8.83202e8), real(1.03279e9)};
  constexpr double f2[14] = {real(2.02493e11), real(3.04286e11), real(6.90698e11), real(6.47333e11), real(2.85744e10), real(4.41862e11), real(9.62780e10),
                             real(1.21618e11), real(1.79905e11), real(3.29029e11), real(1.48294e11), real(1.72315e11), real(3.50140e11), real(4.31364e11)};
  constexpr double f3[14] = {real(1383.0), real(1531.0), real(1879.0), real(1849.0), real(848.0), real(1681.0), real(1148.0),
                             real(1217.0), real(1343.0), real(1561.0), real(1279.0), real(1328.0), real(1586.0), real(1671.0)};
  const double t4 = libm::pow(L.tplnke, double(real(4.0)));
  for (int wvl = 1; wvl <= 14; ++wvl)
    L.emplnk(wvl) = f1[wvl - 1] / (t4 * (libm::mvec_exp(f3[wvl - 1] / L.tplnke) - real(1.0)));
  for (int wvl = 1; wvl <= 14; ++wvl) {
    for (int k = T.ntoplw; k <= pverp; ++k) {
      const double e1 = detail::vexp(lv, f3[wvl - 1] / L.tint(k));
      const double d1 = e1 - real(1.0);
      L.abplnk1(wvl, k) = (f2[wvl - 1] * e1) / (detail::vpow(lv, L.tint(k), real(5.0)) * (d1 * d1));
      const double e2 = detail::vexp(lv, f3[wvl - 1] / L.tlayr(k));
      const double d2 = e2 - real(1.0);
      L.abplnk2(wvl, k) = (f2[wvl - 1] * e2) / (detail::vpow(lv, L.tlayr(k), real(5.0)) * (d2 * d2));
    }
  }
}

// CS:1022-1293 at level k: the 6-band loop (CS:1183-1192) vectorised over i, the rest scalar. up2: radems's u(i).
CPPMPAS_HD double Column::trcems(int k, double up2, double th2o, double tco2, double to3) {
  CAM_TRC_DATA
  Lw& L = lw_;
  const double sslp = T.sslp;
  const double sqti = std::sqrt(L.co2t(k));
  const double tt = std::fabs(L.co2t(k) - real(250.0));
  double tw[7];
  for (int l = 1; l <= 6; ++l) {
    const double psi1 = detail::vexp(lv, abp[l - 1] * tt + bbp[l - 1] * tt * tt);
    const double phi1 = detail::vexp(lv, ab[l - 1] * tt + bb[l - 1] * tt * tt);
    const double p1 = pnm(k) * (psi1 / phi1) / sslp;
    const double w1 = L.w(k) * phi1;
    tw[l] = detail::vexp(lv, -g1[l - 1] * p1 * (std::sqrt(real(1.0) + g2[l - 1] * (w1 / p1)) - real(1.0)) - g3[l - 1] * L.s2c(k) -
                                 g4[l - 1] * L.uptype(k));
  }
  tw[1] = tw[1] * (real(0.7) * aer_trn_ttl + real(0.3) * aer_trn_ttl);
  tw[2] = tw[2] * aer_trn_ttl;
  tw[3] = tw[3] * aer_trn_ttl;
  tw[4] = tw[4] * aer_trn_ttl;
  tw[5] = tw[5] * aer_trn_ttl;
  tw[6] = tw[6] * aer_trn_ttl;
  const double tcfc3 = libm::exp(-real(175.005) * L.ucfc11(k));
  const double tcfc4 = libm::exp(-real(1202.18) * L.ucfc11(k));
  const double tcfc6 = libm::exp(-real(5786.73) * L.ucfc12(k));
  const double tcfc7 = libm::exp(-real(2873.51) * L.ucfc12(k));
  const double tcfc8 = libm::exp(-real(2085.59) * L.ucfc12(k));
  const double ecfc1 = real(50.0) * (real(1.0) - libm::exp(-real(54.09) * L.ucfc11(k))) * tw[1] * L.emplnk(7);
  const double ecfc2 = real(60.0) * (real(1.0) - libm::exp(-real(5130.03) * L.ucfc11(k))) * tw[2] * L.emplnk(8);
  const double ecfc3 = real(60.0) * (real(1.0) - tcfc3) * tw[4] * tcfc6 * L.emplnk(9);
  const double ecfc4 = real(100.0) * (real(1.0) - tcfc4) * tw[5] * L.emplnk(10);
  const double ecfc5 = real(45.0) * (real(1.0) - libm::exp(-real(1272.35) * L.ucfc12(k))) * tw[3] * L.emplnk(11);
  const double ecfc6 = real(50.0) * (real(1.0) - tcfc6) * tw[4] * L.emplnk(12);
  const double ecfc7 = real(80.0) * (real(1.0) - tcfc7) * tw[5] * tcfc4 * L.emplnk(13);
  const double ecfc8 = real(70.0) * (real(1.0) - tcfc8) * tw[6] * L.emplnk(14);
  double tlw = libm::exp(-real(1.0) * std::sqrt(up2));
  tlw = tlw * aer_trn_ttl;
  const double betac = L.bch4(k) / L.uch4(k);
  const double ech4 = real(6.00444) * sqti * libm::log(real(1.0) + func(L.uch4(k), betac)) * tlw * L.emplnk(3);
  const double tch4 = real(1.0) / (real(1.0) + real(0.02) * func(L.uch4(k), betac));
  const double u01 = L.un2o0(k), u11 = L.un2o1(k);
  const double beta01 = L.bn2o0(k) / L.un2o0(k), beta11 = L.bn2o1(k) / L.un2o1(k);
  const double en2o1 = real(2.35558) * sqti * libm::log(real(1.0) + func(u01, beta01) + func(u11, beta11)) * tlw * tch4 * L.emplnk(4);
  const double u02 = real(0.100090) * u01, u12 = real(0.0992746) * u11, beta02 = real(0.964282) * beta01;
  const double en2o2 = real(2.65581) * sqti * libm::log(real(1.0) + func(u02, beta02) + func(u12, beta02)) * tco2 * th2o * L.emplnk(5);
  const double u03 = real(0.0333767) * u01, beta03 = real(0.982143) * beta01;
  const double en2o3 = real(2.54034) * sqti * libm::log(real(1.0) + func(u03, beta03)) * tw[6] * tcfc8 * L.emplnk(6);
  const double betac1 = real(2.97558) * pnm(k) / (sslp * sqti);
  const double betac2 = real(2.0) * betac1;
  const double eco21 = real(3.7571) * sqti *
                       libm::log(real(1.0) + func(L.uco211(k), betac1) + func(L.uco212(k), betac2) + func(L.uco213(k), betac2)) *
                       to3 * tw[5] * tcfc4 * tcfc7 * L.emplnk(2);
  const double eco22 = real(3.8443) * sqti *
                       libm::log(real(1.0) + func(L.uco221(k), betac1) + func(L.uco222(k), betac1) + func(L.uco223(k), betac2)) *
                       tw[4] * tcfc3 * tcfc6 * L.emplnk(1);
  return ecfc1 + ecfc2 + ecfc3 + ecfc4 + ecfc5 + ecfc6 + ecfc7 + ecfc8 + en2o1 + en2o2 + en2o3 + ech4 + eco21 + eco22;
}

// RC:3442-4375 (pnm: the interfaces in dyn/cm2; emstot: the column's emstot)
CPPMPAS_HD void Column::radems(const CamCall& c) {
  Lw& L = lw_;
  const int nt = T.ntoplw;
  const double r250 = real(1.) / real(250.), r300 = real(1.) / real(300.), rsslp = real(1.) / T.sslp;
  const double fdif = real(1.66), sslp_mks = T.sslp / real(10.0), omeps = real(1.0) - T.epsilo;
  const double epsilo = T.epsilo, rga = T.rga;
  // RC:3819-3824 (vectorised)
  double ex = detail::vexp(lv, real(960.) / L.tplnke);
  const double co2plk = real(5.e8) / (p4(L.tplnke) * (ex - real(1.)));
  L.co2t(nt) = L.tplnke;
  double sum = L.co2t(nt) * pnm(nt);
  {  // RC:3825-3835
    int k = nt;
    for (int k1 = pverp; k1 >= nt + 1; --k1) {
      k = k + 1;
      sum = sum + L.tlayr(k) * (pnm(k) - pnm(k - 1));
      ex = detail::vexp(lv, real(960.) / L.tlayr(k1));
      const double tlayr5 = L.tlayr(k1) * L.tlayr4(k1);
      const double em1 = ex - real(1.);
      L.co2eml(k1 - 1) = real(1.2e11) * ex / (tlayr5 * (em1 * em1));
      L.co2t(k) = sum / pnm(k);
    }
  }
  const double dbvtt = dbvt(L.tplnke);  // RC:3839-3841
  trcplk();
  for (int k1 = nt; k1 <= pverp; ++k1) {
    // RC:3866-4257: h2o (scalar loop)
    const double u = L.plh2o(k1);
    double uc1, dtx, dty;
    {
      const double pnew = u / L.w(k1);
      const double pnew_mks = pnew * sslp_mks;
      uc1 = (L.s2c(k1) + real(1.7e-3) * L.plh2o(k1)) * (real(1.) + real(2.) * L.s2c(k1)) / (real(1.) + real(15.) * L.s2c(k1));
      const double pch2o = L.s2c(k1);
      const double tpathe = L.tcg(k1) / L.w(k1);
      const double t_p = c_min(c_max(tpathe, min_tp_h2o), max_tp_h2o);
      const int iest = int(double(int(std::floor(t_p))) - min_tp_h2o);
      const double esx = T.estblh2o[iest] + (T.estblh2o[iest + 1] - T.estblh2o[iest]) * (t_p - min_tp_h2o - iest);
      const double qsx = epsilo * esx / (pnew_mks - omeps * esx);
      const double q_path = L.w(k1) / pnm(k1) / rga;
      double ub[3], pnewb[3];
      ub[1] = L.plh2ob(1, k1) / psi(t_p, 1);
      ub[2] = L.plh2ob(2, k1) / psi(t_p, 2);
      pnewb[1] = ub[1] / L.wb(1, k1) * phi(t_p, 1);
      pnewb[2] = ub[2] / L.wb(2, k1) * phi(t_p, 2);
      dtx = L.tplnke - real(250.);
      dty = tpathe - real(250.);
      const double te1 = L.tplnke, te2 = te1 * te1, te3 = te2 * te1, te4 = te3 * te1, te5 = te4 * te1;
      const Idx tp = table_index((t_p - min_tp_h2o) / dtp_h2o, n_tp);
      const double t_e = c_min(c_max(L.tplnke - t_p, min_te_h2o), max_te_h2o);
      const Idx te = table_index((t_e - min_te_h2o) / dte_h2o, n_te);
      const double rh_path = c_min(c_max(q_path / qsx, min_rh_h2o), max_rh_h2o);
      const Idx rh = table_index((rh_path - min_rh_h2o) / drh_h2o, n_rh);
      const double fch2o = fh2oself(t_p);
      const double uch2o = (pch2o * epsilo) / (q_path * fch2o);
      double emis_[3];
      {  // ib = 1
        const double uvar = ub[1] * fdif;
        const double log_u = c_min(libm::log10(c_max(uvar, min_u_h2o)), max_lu_h2o);
        const Idx iu = table_index((log_u - min_lu_h2o) / dlu_h2o, n_u);
        const double log_p = c_min(libm::log10(c_max(pnewb[1], min_p_h2o)), max_lp_h2o);
        const Idx ip = table_index((log_p - min_lp_h2o) / dlp_h2o, n_p);
        const detail::H2oWeights w = detail::h2o_weights(tp.w, tp.w1, te.w, te.w1, rh.w, rh.w1, ip.w, ip.w1);
        const double fe = fet[0][0] + fet[0][1] * te1 + fet[0][2] * te2 + fet[0][3] * te3 + fet[0][4] * te4 + fet[0][5] * te5;
        const double e_star = detail::h2o_table_sum(T.eh2onw, ip.i, ip.i1, tp.i, tp.i1, iu.i, iu.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iu.w, iu.w1);
        emis_[1] = c_min(c_max(fe * (real(1.0) - (real(1.0) - e_star) * aer_trn_ttl), real(0.0)), real(1.0));
        if (uvar < min_u_h2o) {
          const double uscl = uvar / min_u_h2o;
          emis_[1] = emis_[1] * uscl;
        }
      }
      {  // ib = 2
        const double uvar = ub[2] * fdif;
        const double log_u = c_min(libm::log10(c_max(uvar, min_u_h2o)), max_lu_h2o);
        const Idx iu = table_index((log_u - min_lu_h2o) / dlu_h2o, n_u);
        const double log_p = c_min(libm::log10(c_max(pnewb[2], min_p_h2o)), max_lp_h2o);
        const Idx ip = table_index((log_p - min_lp_h2o) / dlp_h2o, n_p);
        const detail::H2oWeights w = detail::h2o_weights(tp.w, tp.w1, te.w, te.w1, rh.w, rh.w1, ip.w, ip.w1);
        const double log_uc = c_min(libm::log10(c_max(uch2o * fdif, min_u_h2o)), max_lu_h2o);
        const Idx iuc = table_index((log_uc - min_lu_h2o) / dlu_h2o, n_u);
        const double fe = fet[1][0] + fet[1][1] * te1 + fet[1][2] * te2 + fet[1][3] * te3 + fet[1][4] * te4 + fet[1][5] * te5;
        const double l_star = detail::h2o_table_sum(T.ln_eh2ow, ip.i, ip.i1, tp.i, tp.i1, iu.i, iu.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iu.w, iu.w1);
        const double c_star = detail::h2o_table_sum(T.cn_eh2ow, ip.i, ip.i1, tp.i, tp.i1, iuc.i, iuc.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iuc.w, iuc.w1);
        emis_[2] = c_min(c_max(fe * (real(1.0) - l_star * c_star * aer_trn_ttl), real(0.0)), real(1.0));
        if (uvar < min_u_h2o) {
          const double uscl = uvar / min_u_h2o;
          emis_[2] = emis_[2] * uscl;
        }
      }
      L.h2oems(k1) = emis_[1] + emis_[2];
    }
    // RC:4262-4289 (the second loop vectorised)
    const double term7_1 = coefj[0][0] + coefj[0][1] * dty * (real(1.) + T.c16 * dty);
    const double term8_1 = coefk[0][0] + coefk[0][1] * dty * (real(1.) + T.c17 * dty);
    const double term7_2 = coefj[1][0] + coefj[1][1] * dty * (real(1.) + T.c26 * dty);
    const double term8_2 = coefk[1][0] + coefk[1][1] * dty * (real(1.) + T.c27 * dty);
    double th2o, troco2;
    {
      const double k21 = term7_1 + term8_1 / (real(1.) + (T.c30 + T.c31 * (dty - real(10.)) * (dty - real(10.))) * std::sqrt(u));
      const double k22 = term7_2 + term8_2 / (real(1.) + (T.c28 + T.c29 * (dty - real(10.))) * std::sqrt(u));
      const double fwk = T.fwcoef + T.fwc1 / (real(1.) + T.fwc2 * u);
      double tr1 = detail::vexp(lv, -(k21 * (std::sqrt(u) + T.fc1 * fwk * u)));
      double tr2 = detail::vexp(lv, -(k22 * (std::sqrt(u) + T.fc1 * fwk * u)));
      tr1 = tr1 * aer_trn_ttl;
      tr2 = tr2 * aer_trn_ttl;
      const double tr3 = detail::vexp(lv, -((coefh[0][0] + coefh[0][1] * dtx) * uc1));
      const double tr4 = detail::vexp(lv, -((coefh[1][0] + coefh[1][1] * dtx) * uc1));
      const double tr7 = tr1 * tr3;
      const double tr8 = tr2 * tr4;
      troco2 = real(0.65) * tr7 + real(0.35) * tr8;
      th2o = tr8;
    }
    // RC:4293-4335 (vectorised): co2
    double tco2;
    {
      const double t1i = detail::vexp(lv, -real(480.) / L.co2t(k1));
      const double sqti = std::sqrt(L.co2t(k1));
      const double rsqti = real(1.) / sqti;
      const double et = t1i, et2 = et * et, et4 = et2 * et2;
      const double omet = real(1.) - real(1.5) * et2;
      const double f1co2 = real(899.70) * omet * (real(1.) + real(1.94774) * et + real(4.73486) * et2) * rsqti;
      const double sqwp = std::sqrt(L.plco2(k1));
      const double f1sqwp = f1co2 * sqwp;
      const double t1co2 = real(1.) / (real(1.) + real(245.18) * omet * sqwp * rsqti);
      const double oneme = real(1.) - et2;
      const double alphat = p3(oneme) * rsqti;
      const double wco2 = real(2.5221) * c.co2vmr * pnm(k1) * rga;
      const double u7 = real(4.9411e4) * alphat * et2 * wco2;
      const double u8 = real(3.9744e4) * alphat * et4 * wco2;
      const double u9 = real(1.0447e5) * alphat * et4 * et2 * wco2;
      const double u13 = real(2.8388e3) * alphat * et4 * wco2;
      const double tpath = L.co2t(k1), tlocal = L.tplnke;
      const double tcrfac = std::sqrt((tlocal * r250) * (tpath * r300));
      const double pi = pnm(k1) * rsslp + real(2.) * T.dpfco2 * tcrfac;
      const double posqt = pi / (real(2.) * sqti);
      const double rbeta7 = real(1.) / (real(5.3288) * posqt);
      const double rbeta8 = real(1.) / (real(10.6576) * posqt);
      const double rbeta9 = rbeta7, rbeta13 = rbeta9;
      const double f2co2 = (u7 / std::sqrt(real(4.) + u7 * (real(1.) + rbeta7))) + (u8 / std::sqrt(real(4.) + u8 * (real(1.) + rbeta8))) +
                           (u9 / std::sqrt(real(4.) + u9 * (real(1.) + rbeta9)));
      const double f3co2 = u13 / std::sqrt(real(4.) + u13 * (real(1.) + rbeta13));
      const double tmp1 = detail::vlog(lv, real(1.) + f1sqwp);
      const double tmp2 = detail::vlog(lv, real(1.) + f2co2);
      const double tmp3 = detail::vlog(lv, real(1.) + f3co2);
      const double absbnd = (tmp1 + real(2.) * t1co2 * tmp2 + real(2.) * tmp3) * sqti;
      tco2 = real(1.0) / (real(1.0) + real(10.0) * (u7 / std::sqrt(real(4.) + u7 * (real(1.) + rbeta7))));
      L.co2ems(k1) = troco2 * absbnd * co2plk;
      const double ex2 = detail::vexp(lv, real(960.) / L.tint(k1));
      const double exm1 = ex2 - real(1.);
      const double exm1sq = exm1 * exm1;
      L.co2em(k1) = real(1.2e11) * ex2 / (L.tint(k1) * L.tint4(k1) * exm1sq);
    }
    // RC:4339-4353 (vectorised): o3
    double to3;
    {
      L.h2otr(k1) = detail::vexp(lv, -real(12.) * L.s2c(k1));
      L.h2otr(k1) = L.h2otr(k1) * aer_trn_ttl;
      const double te = detail::vpow(lv, L.co2t(k1) / real(293.), real(.7));
      const double u1 = real(18.29) * L.plos(k1) / te;
      const double u2 = real(.5649) * L.plos(k1) / te;
      const double phat = L.plos(k1) / L.plol(k1);
      const double tlocal = L.tplnke;
      const double tcrfac = std::sqrt(tlocal * r250) * te;
      const double beta = (real(1.) / real(.3205)) * ((real(1.) / phat) + (T.dpfo3 * tcrfac));
      const double realnu = (real(1.) / beta) * te;
      const double o3bndi = real(74.) * te * (L.tplnke / real(375.)) * detail::vlog(lv, real(1.) + fo3(u1, realnu) + fo3(u2, realnu));
      L.o3ems(k1) = dbvtt * L.h2otr(k1) * o3bndi;
      to3 = real(1.0) / (real(1.) + real(0.1) * fo3(u1, realnu) + real(0.1) * fo3(u2, realnu));
    }
    L.emstrc(k1) = trcems(k1, u, th2o, tco2, to3);  // RC:4357-4364
    emstot(k1) = L.h2oems(k1) + L.co2ems(k1) + L.o3ems(k1) + L.emstrc(k1);  // RC:4368-4371
  }
}

// CS:441-725 for the level pair (k1, k2): the 6-band loop (CS:614-623) vectorised over i, the rest scalar.
// to3co2, dw, pnew, dplh2o (radabs's u), tco2, th2o, to3: radabs's (i) values of the pair.
CPPMPAS_HD double Column::trcab(int k1, int k2, double to3co2, double dw, double pnew, double dplh2o, double tco2,
                                double th2o, double to3) {
  CAM_TRC_DATA
  Lw& L = lw_;
  const double sslp = T.sslp;
  const double sqti = std::sqrt(to3co2);
  const double tt = std::fabs(to3co2 - real(250.0));
  const double ds2c = std::fabs(L.s2c(k1) - L.s2c(k2));
  const double duptyp = std::fabs(L.uptype(k1) - L.uptype(k2));
  double tw[7];
  for (int l = 1; l <= 6; ++l) {
    const double psi1 = detail::vexp(lv, abp[l - 1] * tt + bbp[l - 1] * tt * tt);
    const double phi1 = detail::vexp(lv, ab[l - 1] * tt + bb[l - 1] * tt * tt);
    const double p1 = pnew * (psi1 / phi1) / sslp;
    const double w1 = dw * phi1;
    tw[l] = detail::vexp(lv, -g1[l - 1] * p1 * (std::sqrt(real(1.0) + g2[l - 1] * (w1 / p1)) - real(1.0)) - g3[l - 1] * ds2c -
                                 g4[l - 1] * duptyp);
  }
  tw[1] = tw[1] * (real(0.7) * aer_trn_ttl + real(0.3) * aer_trn_ttl);
  tw[2] = tw[2] * aer_trn_ttl;
  tw[3] = tw[3] * aer_trn_ttl;
  tw[4] = tw[4] * aer_trn_ttl;
  tw[5] = tw[5] * aer_trn_ttl;
  tw[6] = tw[6] * aer_trn_ttl;
  const double du1 = std::fabs(L.ucfc11(k1) - L.ucfc11(k2));
  const double du2 = std::fabs(L.ucfc12(k1) - L.ucfc12(k2));
  const double tcfc3 = libm::exp(-real(175.005) * du1);
  const double tcfc4 = libm::exp(-real(1202.18) * du1);
  const double tcfc6 = libm::exp(-real(5786.73) * du2);
  const double tcfc7 = libm::exp(-real(2873.51) * du2);
  const double tcfc8 = libm::exp(-real(2085.59) * du2);
  const double acfc1 = real(50.0) * (real(1.0) - libm::exp(-real(54.09) * du1)) * tw[1] * L.abplnk1(7, k2);
  const double acfc2 = real(60.0) * (real(1.0) - libm::exp(-real(5130.03) * du1)) * tw[2] * L.abplnk1(8, k2);
  const double acfc3 = real(60.0) * (real(1.0) - tcfc3) * tw[4] * tcfc6 * L.abplnk1(9, k2);
  const double acfc4 = real(100.0) * (real(1.0) - tcfc4) * tw[5] * L.abplnk1(10, k2);
  const double acfc5 = real(45.0) * (real(1.0) - libm::exp(-real(1272.35) * du2)) * tw[3] * L.abplnk1(11, k2);
  const double acfc6 = real(50.0) * (real(1.0) - tcfc6) * tw[4] * L.abplnk1(12, k2);
  const double acfc7 = real(80.0) * (real(1.0) - tcfc7) * tw[5] * tcfc4 * L.abplnk1(13, k2);
  const double acfc8 = real(70.0) * (real(1.0) - tcfc8) * tw[6] * L.abplnk1(14, k2);
  double tlw = libm::exp(-real(1.0) * std::sqrt(dplh2o));
  tlw = tlw * aer_trn_ttl;
  const double duch4 = std::fabs(L.uch4(k1) - L.uch4(k2));
  const double dbetac = std::fabs(L.bch4(k1) - L.bch4(k2)) / duch4;
  const double ach4 = real(6.00444) * sqti * libm::log(real(1.0) + func(duch4, dbetac)) * tlw * L.abplnk1(3, k2);
  const double tch4 = real(1.0) / (real(1.0) + real(0.02) * func(duch4, dbetac));
  const double du01 = std::fabs(L.un2o0(k1) - L.un2o0(k2));
  double du11 = std::fabs(L.un2o1(k1) - L.un2o1(k2));
  const double dbeta01 = std::fabs(L.bn2o0(k1) - L.bn2o0(k2)) / du01;
  const double dbeta11 = std::fabs(L.bn2o1(k1) - L.bn2o1(k2)) / du11;
  const double an2o1 = real(2.35558) * sqti * libm::log(real(1.0) + func(du01, dbeta01) + func(du11, dbeta11)) * tlw * tch4 *
                       L.abplnk1(4, k2);
  const double du02 = real(0.100090) * du01;
  double du12 = real(0.0992746) * du11;
  const double dbeta02 = real(0.964282) * dbeta01;
  const double an2o2 = real(2.65581) * sqti * libm::log(real(1.0) + func(du02, dbeta02) + func(du12, dbeta02)) * th2o * tco2 *
                       L.abplnk1(5, k2);
  const double du03 = real(0.0333767) * du01;
  const double dbeta03 = real(0.982143) * dbeta01;
  const double an2o3 = real(2.54034) * sqti * libm::log(real(1.0) + func(du03, dbeta03)) * tw[6] * tcfc8 * L.abplnk1(6, k2);
  du11 = std::fabs(L.uco211(k1) - L.uco211(k2));
  du12 = std::fabs(L.uco212(k1) - L.uco212(k2));
  const double du13 = std::fabs(L.uco213(k1) - L.uco213(k2));
  const double dbetc1 = real(2.97558) * std::fabs(pnm(k1) + pnm(k2)) / (real(2.0) * sslp * sqti);
  const double dbetc2 = real(2.0) * dbetc1;
  const double aco21 = real(3.7571) * sqti * libm::log(real(1.0) + func(du11, dbetc1) + func(du12, dbetc2) + func(du13, dbetc2)) *
                       to3 * tw[5] * tcfc4 * tcfc7 * L.abplnk1(2, k2);
  const double du21 = std::fabs(L.uco221(k1) - L.uco221(k2));
  const double du22 = std::fabs(L.uco222(k1) - L.uco222(k2));
  const double du23 = std::fabs(L.uco223(k1) - L.uco223(k2));
  const double aco22 = real(3.8443) * sqti * libm::log(real(1.0) + func(du21, dbetc1) + func(du22, dbetc1) + func(du23, dbetc2)) *
                       tw[4] * tcfc3 * tcfc6 * L.abplnk1(1, k2);
  return acfc1 + acfc2 + acfc3 + acfc4 + acfc5 + acfc6 + acfc7 + acfc8 + an2o1 + an2o2 + an2o3 + ach4 + aco21 + aco22;
}

// CS:729-1018 for layer k2 and sub-interval kn: the 6-band loop (CS:905-914) vectorised over i, the rest scalar.
CPPMPAS_HD double Column::trcabn(int k2, int kn, const double* tbar, const A2& bplnk, const double* winpl,
                                 const double* pinpl, double tco2, double th2o, double to3, double dw, double up2,
                                 double pnew, const double* uinpl) {
  CAM_TRC_DATA
  Lw& L = lw_;
  const double sslp = T.sslp;
  const double sqti = std::sqrt(tbar[kn]);
  const double rsqti = real(1.) / sqti;
  const double tt = std::fabs(tbar[kn] - real(250.0));
  const double ds2c = std::fabs(L.s2c(k2 + 1) - L.s2c(k2)) * uinpl[kn];
  const double duptyp = std::fabs(L.uptype(k2 + 1) - L.uptype(k2)) * uinpl[kn];
  double tw[7];
  for (int l = 1; l <= 6; ++l) {
    const double psi1 = detail::vexp(lv, abp[l - 1] * tt + bbp[l - 1] * tt * tt);
    const double phi1 = detail::vexp(lv, ab[l - 1] * tt + bb[l - 1] * tt * tt);
    const double p1 = pnew * (psi1 / phi1) / sslp;
    const double w1 = dw * winpl[kn] * phi1;
    tw[l] = detail::vexp(lv, -g1[l - 1] * p1 * (std::sqrt(real(1.0) + g2[l - 1] * (w1 / p1)) - real(1.0)) - g3[l - 1] * ds2c -
                                 g4[l - 1] * duptyp);
  }
  tw[1] = tw[1] * (real(0.7) * aer_trn_ngh + real(0.3) * aer_trn_ngh);
  tw[2] = tw[2] * aer_trn_ngh;
  tw[3] = tw[3] * aer_trn_ngh;
  tw[4] = tw[4] * aer_trn_ngh;
  tw[5] = tw[5] * aer_trn_ngh;
  tw[6] = tw[6] * aer_trn_ngh;
  const double du1 = std::fabs(L.ucfc11(k2 + 1) - L.ucfc11(k2)) * winpl[kn];
  const double du2 = std::fabs(L.ucfc12(k2 + 1) - L.ucfc12(k2)) * winpl[kn];
  const double tcfc3 = libm::exp(-real(175.005) * du1);
  const double tcfc4 = libm::exp(-real(1202.18) * du1);
  const double tcfc6 = libm::exp(-real(5786.73) * du2);
  const double tcfc7 = libm::exp(-real(2873.51) * du2);
  const double tcfc8 = libm::exp(-real(2085.59) * du2);
  const double acfc1 = real(50.0) * (real(1.0) - libm::exp(-real(54.09) * du1)) * tw[1] * bplnk(7, kn);
  const double acfc2 = real(60.0) * (real(1.0) - libm::exp(-real(5130.03) * du1)) * tw[2] * bplnk(8, kn);
  const double acfc3 = real(60.0) * (real(1.0) - tcfc3) * tw[4] * tcfc6 * bplnk(9, kn);
  const double acfc4 = real(100.0) * (real(1.0) - tcfc4) * tw[5] * bplnk(10, kn);
  const double acfc5 = real(45.0) * (real(1.0) - libm::exp(-real(1272.35) * du2)) * tw[3] * bplnk(11, kn);
  const double acfc6 = real(50.0) * (real(1.0) - tcfc6) * tw[4] * bplnk(12, kn);
  const double acfc7 = real(80.0) * (real(1.0) - tcfc7) * tw[5] * tcfc4 * bplnk(13, kn);
  const double acfc8 = real(70.0) * (real(1.0) - tcfc8) * tw[6] * bplnk(14, kn);
  double tlw = libm::exp(-real(1.0) * std::sqrt(up2));
  tlw = tlw * aer_trn_ngh;
  const double duch4 = std::fabs(L.uch4(k2 + 1) - L.uch4(k2)) * winpl[kn];
  const double dbetac = real(2.94449) * pinpl[kn] * rsqti / sslp;
  const double ach4 = real(6.00444) * sqti * libm::log(real(1.0) + func(duch4, dbetac)) * tlw * bplnk(3, kn);
  const double tch4 = real(1.0) / (real(1.0) + real(0.02) * func(duch4, dbetac));
  const double du01 = std::fabs(L.un2o0(k2 + 1) - L.un2o0(k2)) * winpl[kn];
  double du11 = std::fabs(L.un2o1(k2 + 1) - L.un2o1(k2)) * winpl[kn];
  const double dbeta01 = real(19.399) * pinpl[kn] * rsqti / sslp;
  const double dbeta11 = dbeta01;
  const double an2o1 =
      real(2.35558) * sqti * libm::log(real(1.0) + func(du01, dbeta01) + func(du11, dbeta11)) * tlw * tch4 * bplnk(4, kn);
  const double du02 = real(0.100090) * du01;
  double du12 = real(0.0992746) * du11;
  const double dbeta02 = real(0.964282) * dbeta01;
  const double an2o2 =
      real(2.65581) * sqti * libm::log(real(1.0) + func(du02, dbeta02) + func(du12, dbeta02)) * tco2 * th2o * bplnk(5, kn);
  const double du03 = real(0.0333767) * du01;
  const double dbeta03 = real(0.982143) * dbeta01;
  const double an2o3 = real(2.54034) * sqti * libm::log(real(1.0) + func(du03, dbeta03)) * tw[6] * tcfc8 * bplnk(6, kn);
  du11 = std::fabs(L.uco211(k2 + 1) - L.uco211(k2)) * winpl[kn];
  du12 = std::fabs(L.uco212(k2 + 1) - L.uco212(k2)) * winpl[kn];
  const double du13 = std::fabs(L.uco213(k2 + 1) - L.uco213(k2)) * winpl[kn];
  const double dbetc1 = real(2.97558) * pinpl[kn] * rsqti / sslp;
  const double dbetc2 = real(2.0) * dbetc1;
  const double aco21 = real(3.7571) * sqti * libm::log(real(1.0) + func(du11, dbetc1) + func(du12, dbetc2) + func(du13, dbetc2)) *
                       to3 * tw[5] * tcfc4 * tcfc7 * bplnk(2, kn);
  const double du21 = std::fabs(L.uco221(k2 + 1) - L.uco221(k2)) * winpl[kn];
  const double du22 = std::fabs(L.uco222(k2 + 1) - L.uco222(k2)) * winpl[kn];
  const double du23 = std::fabs(L.uco223(k2 + 1) - L.uco223(k2)) * winpl[kn];
  const double aco22 = real(3.8443) * sqti * libm::log(real(1.0) + func(du21, dbetc1) + func(du22, dbetc1) + func(du23, dbetc2)) *
                       tw[4] * tcfc3 * tcfc6 * bplnk(1, kn);
  return acfc1 + acfc2 + acfc3 + acfc4 + acfc5 + acfc6 + acfc7 + acfc8 + an2o1 + an2o2 + an2o3 + ach4 + aco21 + aco22;
}

// RC:2032-3438 (pbr / pnm: radctl's pbr / pnm in dyn/cm2; pmln / piln: lnpmid / lnpint)
CPPMPAS_HD void Column::radabs(const CamCall& c) {
  Lw& L = lw_;
  const int nt = T.ntoplw;
  const double sslp = T.sslp, rga = T.rga, epsilo = T.epsilo;
  constexpr double inf = real(1.e20);  // CS:13
  for (int k = nt; k <= pverp; ++k) abstot(k, k) = inf;  // RC:2426-2428 (ntoplw = 1: RC:2415-2424 set nothing)
  for (int k = nt; k <= pver; ++k) {  // RC:2430-2438
    L.dbvtly(k) = dbvt(L.tlayr(k + 1));
    L.dbvtit(k) = dbvt(L.tint(k));
  }
  L.dbvtit(pverp) = dbvt(L.tint(pverp));
  const double r293 = real(1.) / real(293.), r250 = real(1.) / real(250.), r3205 = real(1.) / real(.3205), r300 = real(1.) / real(300.), rsslp = real(1.) / sslp,
               r2sslp = real(1.) / (real(2.) * sslp);
  const double fdif = real(1.66), sslp_mks = sslp / real(10.0), omeps = real(1.0) - epsilo;
  for (int k = nt; k <= pverp; ++k) L.pnmsq(k) = pnm(k) * pnm(k);  // RC:2468-2473 (dtx(i) there: overwritten)

  // RC:2477-2994: the non-adjacent layers
  for (int k1 = pverp; k1 >= nt; --k1) {
    for (int k2 = pverp; k2 >= nt; --k2) {
      if (k1 == k2) continue;
      double abso[5];
      // RC:2480-2864 (scalar)
      const double dplh2o = L.plh2o(k1) - L.plh2o(k2);
      const double u = std::fabs(dplh2o);
      const double sqrtu = std::sqrt(u);
      const double ds2c = std::fabs(L.s2c(k1) - L.s2c(k2));
      const double dw = std::fabs(L.w(k1) - L.w(k2));
      const double uc1 = (ds2c + real(1.7e-3) * u) * (real(1.) + real(2.) * ds2c) / (real(1.) + real(15.) * ds2c);
      const double pch2o = ds2c;
      const double pnew = u / dw;
      const double pnew_mks = pnew * sslp_mks;
      const double tpatha = std::fabs(L.tcg(k1) - L.tcg(k2)) / dw;
      const double t_p = c_min(c_max(tpatha, min_tp_h2o), max_tp_h2o);
      const int iest = int(double(int(std::floor(t_p))) - min_tp_h2o);
      const double esx = T.estblh2o[iest] + (T.estblh2o[iest + 1] - T.estblh2o[iest]) * (t_p - min_tp_h2o - iest);
      const double qsx = epsilo * esx / (pnew_mks - omeps * esx);
      const double q_path = dw / std::fabs(pnm(k1) - pnm(k2)) / rga;
      double ub[3], pnewb[3];
      ub[1] = std::fabs(L.plh2ob(1, k1) - L.plh2ob(1, k2)) / psi(t_p, 1);
      ub[2] = std::fabs(L.plh2ob(2, k1) - L.plh2ob(2, k2)) / psi(t_p, 2);
      pnewb[1] = ub[1] / std::fabs(L.wb(1, k1) - L.wb(1, k2)) * phi(t_p, 1);
      pnewb[2] = ub[2] / std::fabs(L.wb(2, k1) - L.wb(2, k2)) * phi(t_p, 2);
      const double dtx = L.tplnka(k2) - real(250.);
      const double dty = tpatha - real(250.);
      const double fwk = T.fwcoef + T.fwc1 / (real(1.) + T.fwc2 * u);
      const double fwku = fwk * u;
      const double te1 = L.tplnka(k2), te2 = te1 * te1, te3 = te2 * te1, te4 = te3 * te1, te5 = te4 * te1;
      const Idx tp = table_index((t_p - min_tp_h2o) / dtp_h2o, n_tp);
      const double t_e = c_min(c_max(L.tplnka(k2) - t_p, min_te_h2o), max_te_h2o);
      const Idx te = table_index((t_e - min_te_h2o) / dte_h2o, n_te);
      const double rh_path = c_min(c_max(q_path / qsx, min_rh_h2o), max_rh_h2o);
      const Idx rh = table_index((rh_path - min_rh_h2o) / drh_h2o, n_rh);
      const double fch2o = fh2oself(t_p);
      const double uch2o = (pch2o * epsilo) / (q_path * fch2o);
      {  // ib = 1
        const double uvar = ub[1] * fdif;
        const double log_u = c_min(libm::log10(c_max(uvar, min_u_h2o)), max_lu_h2o);
        const Idx iu = table_index((log_u - min_lu_h2o) / dlu_h2o, n_u);
        const double log_p = c_min(libm::log10(c_max(pnewb[1], min_p_h2o)), max_lp_h2o);
        const Idx ip = table_index((log_p - min_lp_h2o) / dlp_h2o, n_p);
        const detail::H2oWeights w = detail::h2o_weights(tp.w, tp.w1, te.w, te.w1, rh.w, rh.w1, ip.w, ip.w1);
        const double fa = fat[0][0] + fat[0][1] * te1 + fat[0][2] * te2 + fat[0][3] * te3 + fat[0][4] * te4 + fat[0][5] * te5;
        const double a_star = detail::h2o_table_sum(T.ah2onw, ip.i, ip.i1, tp.i, tp.i1, iu.i, iu.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iu.w, iu.w1);
        abso[1] = c_min(c_max(fa * (real(1.0) - (real(1.0) - a_star) * aer_trn_ttl), real(0.0)), real(1.0));
        if (uvar < min_u_h2o) {
          const double uscl = uvar / min_u_h2o;
          abso[1] = abso[1] * uscl;
        }
      }
      {  // ib = 2
        const double uvar = ub[2] * fdif;
        const double log_u = c_min(libm::log10(c_max(uvar, min_u_h2o)), max_lu_h2o);
        const Idx iu = table_index((log_u - min_lu_h2o) / dlu_h2o, n_u);
        const double log_p = c_min(libm::log10(c_max(pnewb[2], min_p_h2o)), max_lp_h2o);
        const Idx ip = table_index((log_p - min_lp_h2o) / dlp_h2o, n_p);
        const detail::H2oWeights w = detail::h2o_weights(tp.w, tp.w1, te.w, te.w1, rh.w, rh.w1, ip.w, ip.w1);
        const double log_uc = c_min(libm::log10(c_max(uch2o * fdif, min_u_h2o)), max_lu_h2o);
        const Idx iuc = table_index((log_uc - min_lu_h2o) / dlu_h2o, n_u);
        const double fa = fat[1][0] + fat[1][1] * te1 + fat[1][2] * te2 + fat[1][3] * te3 + fat[1][4] * te4 + fat[1][5] * te5;
        const double l_star = detail::h2o_table_sum(T.ln_ah2ow, ip.i, ip.i1, tp.i, tp.i1, iu.i, iu.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iu.w, iu.w1);
        const double c_star = detail::h2o_table_sum(T.cn_ah2ow, ip.i, ip.i1, tp.i, tp.i1, iuc.i, iuc.i1, te.i, te.i1,
                                                    rh.i, rh.i1, w, iuc.w, iuc.w1);
        abso[2] = c_min(c_max(fa * (real(1.0) - l_star * c_star * aer_trn_ttl), real(0.0)), real(1.0));
        if (uvar < min_u_h2o) {
          const double uscl = uvar / min_u_h2o;
          abso[2] = abso[2] * uscl;
        }
      }
      // RC:2868-2894 (the second loop vectorised)
      const double term7_1 = coefj[0][0] + coefj[0][1] * dty * (real(1.) + T.c16 * dty);
      const double term8_1 = coefk[0][0] + coefk[0][1] * dty * (real(1.) + T.c17 * dty);
      const double term7_2 = coefj[1][0] + coefj[1][1] * dty * (real(1.) + T.c26 * dty);
      const double term8_2 = coefk[1][0] + coefk[1][1] * dty * (real(1.) + T.c27 * dty);
      double th2o, trab2;
      {
        const double k21 = term7_1 + term8_1 / (real(1.) + (T.c30 + T.c31 * (dty - real(10.)) * (dty - real(10.))) * sqrtu);
        const double k22 = term7_2 + term8_2 / (real(1.) + (T.c28 + T.c29 * (dty - real(10.))) * sqrtu);
        double tr1 = detail::vexp(lv, -(k21 * (sqrtu + T.fc1 * fwku)));
        double tr2 = detail::vexp(lv, -(k22 * (sqrtu + T.fc1 * fwku)));
        tr1 = tr1 * aer_trn_ttl;
        tr2 = tr2 * aer_trn_ttl;
        const double tr5 = detail::vexp(lv, -((coefh[2][0] + coefh[2][1] * dtx) * uc1));
        const double tr6 = detail::vexp(lv, -((coefh[3][0] + coefh[3][1] * dtx) * uc1));
        const double tr9 = tr1 * tr5;
        const double tr10 = tr2 * tr6;
        th2o = tr10;
        trab2 = real(0.65) * tr9 + real(0.35) * tr10;
      }
      const double to3h2o = k2 < k1 ? L.h2otr(k1) / L.h2otr(k2) : L.h2otr(k2) / L.h2otr(k1);  // RC:2895-2903
      // RC:2907-2925 (vectorised): o3
      double dpnm, to3co2, to3;
      {
        dpnm = pnm(k1) - pnm(k2);
        to3co2 = (pnm(k1) * L.co2t(k1) - pnm(k2) * L.co2t(k2)) / dpnm;
        const double te = detail::vpow(lv, to3co2 * r293, real(.7));
        const double dplos = L.plos(k1) - L.plos(k2);
        const double dplol = L.plol(k1) - L.plol(k2);
        const double u1 = real(18.29) * std::fabs(dplos) / te;
        const double u2 = real(.5649) * std::fabs(dplos) / te;
        const double rphat = dplol / dplos;
        const double tlocal = L.tint(k2);
        const double tcrfac = std::sqrt(tlocal * r250) * te;
        const double beta = r3205 * (rphat + T.dpfo3 * tcrfac);
        const double realnu = te / beta;
        const double tmp1 = u1 / std::sqrt(real(4.) + u1 * (real(1.) + realnu));
        const double tmp2 = u2 / std::sqrt(real(4.) + u2 * (real(1.) + realnu));
        const double o3bndi = real(74.) * te * detail::vlog(lv, real(1.) + tmp1 + tmp2);
        abso[3] = o3bndi * to3h2o * L.dbvtit(k2);
        to3 = real(1.0) / (real(1.) + real(0.1) * tmp1 + real(0.1) * tmp2);
      }
      // RC:2929-2974: co2 (the loops RC:2929 and RC:2967 vectorised)
      double tco2;
      {
        const double sqwp = std::sqrt(std::fabs(L.plco2(k1) - L.plco2(k2)));
        const double et = detail::vexp(lv, -real(480.) / to3co2);
        double sqti = std::sqrt(to3co2);
        const double rsqti = real(1.) / sqti;
        const double et2 = et * et, et4 = et2 * et2;
        const double omet = real(1.) - real(1.5) * et2;
        const double f1co2 = real(899.70) * omet * (real(1.) + real(1.94774) * et + real(4.73486) * et2) * rsqti;
        const double f1sqwp = f1co2 * sqwp;
        const double t1co2 = real(1.) / (real(1.) + (real(245.18) * omet * sqwp * rsqti));
        const double oneme = real(1.) - et2;
        const double alphat = p3(oneme) * rsqti;
        const double pi = std::fabs(dpnm);
        const double wco2 = real(2.5221) * c.co2vmr * pi * rga;
        const double u7 = real(4.9411e4) * alphat * et2 * wco2;
        const double u8 = real(3.9744e4) * alphat * et4 * wco2;
        const double u9 = real(1.0447e5) * alphat * et4 * et2 * wco2;
        const double u13 = real(2.8388e3) * alphat * et4 * wco2;
        const double tpath = to3co2;
        const double tlocal = L.tint(k2);
        const double tcrfac = std::sqrt(tlocal * r250 * tpath * r300);
        const double posqt = ((pnm(k2) + pnm(k1)) * r2sslp + T.dpfco2 * tcrfac) * rsqti;
        const double rbeta7 = real(1.) / (real(5.3228) * posqt);
        const double rbeta8 = real(1.) / (real(10.6576) * posqt);
        const double rbeta9 = rbeta7, rbeta13 = rbeta9;
        const double f2co2 = (u7 / std::sqrt(real(4.) + u7 * (real(1.) + rbeta7))) + (u8 / std::sqrt(real(4.) + u8 * (real(1.) + rbeta8))) +
                             (u9 / std::sqrt(real(4.) + u9 * (real(1.) + rbeta9)));
        const double f3co2 = u13 / std::sqrt(real(4.) + u13 * (real(1.) + rbeta13));
        if (k2 >= k1) sqti = std::sqrt(L.tlayr(k2));  // RC:2961-2965
        const double tmp1 = detail::vlog(lv, real(1.) + f1sqwp);
        const double tmp2 = detail::vlog(lv, real(1.) + f2co2);
        const double tmp3 = detail::vlog(lv, real(1.) + f3co2);
        const double absbnd = (tmp1 + real(2.) * t1co2 * tmp2 + real(2.) * tmp3) * sqti;
        abso[4] = trab2 * L.co2em(k2) * absbnd;
        tco2 = real(1.) / (real(1.0) + real(10.0) * (u7 / std::sqrt(real(4.) + u7 * (real(1.) + rbeta7))));
      }
      const double abstrc = trcab(k1, k2, to3co2, dw, pnew, u, tco2, th2o, to3);  // RC:2978-2985
      abstot(k1, k2) = abso[1] + abso[2] + abso[3] + abso[4] + abstrc;              // RC:2989-2992
    }
  }

  // RC:3013-3435: the nearest layer
  for (int k2 = pver; k2 >= nt; --k2) {
    double tbar[5], emm[5], o3emm[5], temh2o[5], uinpl[5], winpl[5], zinpl[5], pinpl[5];
    tbar[1] = real(0.5) * (L.tint(k2 + 1) + L.tlayr(k2 + 1));
    emm[1] = real(0.5) * (L.co2em(k2 + 1) + L.co2eml(k2));
    tbar[2] = real(0.5) * (L.tlayr(k2 + 1) + L.tint(k2));
    emm[2] = real(0.5) * (L.co2em(k2) + L.co2eml(k2));
    tbar[3] = real(0.5) * (tbar[2] + tbar[1]);
    emm[3] = emm[1];
    tbar[4] = tbar[3];
    emm[4] = emm[2];
    o3emm[1] = real(0.5) * (L.dbvtit(k2 + 1) + L.dbvtly(k2));
    o3emm[2] = real(0.5) * (L.dbvtit(k2) + L.dbvtly(k2));
    o3emm[3] = o3emm[1];
    o3emm[4] = o3emm[2];
    temh2o[1] = tbar[1];
    temh2o[2] = tbar[2];
    temh2o[3] = tbar[1];
    temh2o[4] = tbar[2];
    const double dpnm = pnm(k2 + 1) - pnm(k2);
    double bplnk_[14 * 4];
    const A2 bplnk{bplnk_, 1, 14, 1};
    for (int wvl = 1; wvl <= 14; ++wvl) {  // RC:3036-3043
      bplnk(wvl, 1) = real(0.5) * (L.abplnk1(wvl, k2 + 1) + L.abplnk2(wvl, k2));
      bplnk(wvl, 2) = real(0.5) * (L.abplnk1(wvl, k2) + L.abplnk2(wvl, k2));
      bplnk(wvl, 3) = bplnk(wvl, 1);
      bplnk(wvl, 4) = bplnk(wvl, 2);
    }
    {  // RC:3045-3072
      const double rdpnmsq = real(1.) / (L.pnmsq(k2 + 1) - L.pnmsq(k2));
      const double rdpnm = real(1.) / dpnm;
      const double p1 = real(.5) * (pbr(k2) + pnm(k2 + 1));
      const double p2 = real(.5) * (pbr(k2) + pnm(k2));
      uinpl[1] = (L.pnmsq(k2 + 1) - p1 * p1) * rdpnmsq;
      uinpl[2] = -(L.pnmsq(k2) - p2 * p2) * rdpnmsq;
      uinpl[3] = -(L.pnmsq(k2) - p1 * p1) * rdpnmsq;
      uinpl[4] = (L.pnmsq(k2 + 1) - p2 * p2) * rdpnmsq;
      winpl[1] = (real(.5) * (pnm(k2 + 1) - pbr(k2))) * rdpnm;
      winpl[2] = (real(.5) * (-pnm(k2) + pbr(k2))) * rdpnm;
      winpl[3] = (real(.5) * (pnm(k2 + 1) + pbr(k2)) - pnm(k2)) * rdpnm;
      winpl[4] = (real(.5) * (-pnm(k2) - pbr(k2)) + pnm(k2 + 1)) * rdpnm;
      const double tmp1 = real(1.) / (lnpint(k2 + 1) - lnpint(k2));
      const double tmp2 = lnpint(k2 + 1) - lnpmid(k2);
      const double tmp3 = lnpint(k2) - lnpmid(k2);
      zinpl[1] = (real(.5) * tmp2) * tmp1;
      zinpl[2] = (-real(.5) * tmp3) * tmp1;
      zinpl[3] = (real(.5) * tmp2 - tmp3) * tmp1;
      zinpl[4] = (tmp2 - real(.5) * tmp3) * tmp1;
      pinpl[1] = real(0.5) * (p1 + pnm(k2 + 1));
      pinpl[2] = real(0.5) * (p2 + pnm(k2));
      pinpl[3] = real(0.5) * (p1 + pnm(k2));
      pinpl[4] = real(0.5) * (p2 + pnm(k2 + 1));
    }
    for (int kn = 1; kn <= 4; ++kn) {
      double abso[5];
      // RC:3074-3324 (scalar)
      const double u = uinpl[kn] * std::fabs(L.plh2o(k2) - L.plh2o(k2 + 1));
      const double sqrtu = std::sqrt(u);
      const double dw = std::fabs(L.w(k2) - L.w(k2 + 1));
      const double pnew = u / (winpl[kn] * dw);
      const double pnew_mks = pnew * sslp_mks;
      const double t_p = c_min(c_max(tbar[kn], min_tp_h2o), max_tp_h2o);
      const int iest = int(double(int(std::floor(t_p))) - min_tp_h2o);
      const double esx = T.estblh2o[iest] + (T.estblh2o[iest + 1] - T.estblh2o[iest]) * (t_p - min_tp_h2o - iest);
      const double qsx = epsilo * esx / (pnew_mks - omeps * esx);
      const double q_path = dw / std::fabs(dpnm) / rga;
      const double ds2c = std::fabs(L.s2c(k2) - L.s2c(k2 + 1));
      double uc1 = uinpl[kn] * ds2c;
      uc1 = (uc1 + real(1.7e-3) * u) * (real(1.) + real(2.) * uc1) / (real(1.) + real(15.) * uc1);
      const double dtx = temh2o[kn] - real(250.);
      const double dty = tbar[kn] - real(250.);
      const double fwk = T.fwcoef + T.fwc1 / (real(1.) + T.fwc2 * u);
      const double fwku = fwk * u;
      const double te1 = temh2o[kn], te2 = te1 * te1, te3 = te2 * te1, te4 = te3 * te1, te5 = te4 * te1;
      const double uvar = u * fdif;
      const double log_u = c_min(libm::log10(c_max(uvar, min_u_h2o)), max_lu_h2o);
      const Idx iu = table_index((log_u - min_lu_h2o) / dlu_h2o, n_u);
      const double log_p = c_min(libm::log10(c_max(pnew, min_p_h2o)), max_lp_h2o);
      const Idx ip = table_index((log_p - min_lp_h2o) / dlp_h2o, n_p);
      const Idx tp = table_index((t_p - min_tp_h2o) / dtp_h2o, n_tp);
      const double t_e = c_min(c_max(temh2o[kn] - t_p, min_te_h2o), max_te_h2o);
      const Idx te = table_index((t_e - min_te_h2o) / dte_h2o, n_te);
      const double rh_path = c_min(c_max(q_path / qsx, min_rh_h2o), max_rh_h2o);
      const Idx rh = table_index((rh_path - min_rh_h2o) / drh_h2o, n_rh);
      const detail::H2oWeights w = detail::h2o_weights(tp.w, tp.w1, te.w, te.w1, rh.w, rh.w1, ip.w, ip.w1);
      {  // ib = 1
        const double fa = fat[0][0] + fat[0][1] * te1 + fat[0][2] * te2 + fat[0][3] * te3 + fat[0][4] * te4 + fat[0][5] * te5;
        const double a_star = detail::h2o_table_sum(T.ah2onw, ip.i, ip.i1, tp.i, tp.i1, iu.i, iu.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iu.w, iu.w1);
        abso[1] = c_min(c_max(fa * (real(1.0) - (real(1.0) - a_star) * aer_trn_ngh), real(0.0)), real(1.0));
        if (uvar < min_u_h2o) {
          const double uscl = uvar / min_u_h2o;
          abso[1] = abso[1] * uscl;
        }
      }
      {  // ib = 2
        const double fa = fat[1][0] + fat[1][1] * te1 + fat[1][2] * te2 + fat[1][3] * te3 + fat[1][4] * te4 + fat[1][5] * te5;
        const double a_star = detail::h2o_table_sum(T.ah2ow, ip.i, ip.i1, tp.i, tp.i1, iu.i, iu.i1, te.i, te.i1, rh.i,
                                                    rh.i1, w, iu.w, iu.w1);
        abso[2] = c_min(c_max(fa * (real(1.0) - (real(1.0) - a_star) * aer_trn_ngh), real(0.0)), real(1.0));
        if (uvar < min_u_h2o) {
          const double uscl = uvar / min_u_h2o;
          abso[2] = abso[2] * uscl;
        }
      }
      // RC:3328-3355 (the second loop vectorised)
      const double term7_1 = coefj[0][0] + coefj[0][1] * dty * (real(1.) + T.c16 * dty);
      const double term8_1 = coefk[0][0] + coefk[0][1] * dty * (real(1.) + T.c17 * dty);
      const double term7_2 = coefj[1][0] + coefj[1][1] * dty * (real(1.) + T.c26 * dty);
      const double term8_2 = coefk[1][0] + coefk[1][1] * dty * (real(1.) + T.c27 * dty);
      double th2o, trab2;
      {
        const double dtym10 = dty - real(10.);
        double denom = real(1.) + (T.c30 + T.c31 * dtym10 * dtym10) * sqrtu;
        const double k21 = term7_1 + term8_1 / denom;
        denom = real(1.) + (T.c28 + T.c29 * dtym10) * sqrtu;
        const double k22 = term7_2 + term8_2 / denom;
        double tr1 = detail::vexp(lv, -(k21 * (sqrtu + T.fc1 * fwku)));
        double tr2 = detail::vexp(lv, -(k22 * (sqrtu + T.fc1 * fwku)));
        tr1 = tr1 * aer_trn_ngh;
        tr2 = tr2 * aer_trn_ngh;
        const double tr5 = detail::vexp(lv, -((coefh[2][0] + coefh[2][1] * dtx) * uc1));
        const double tr6 = detail::vexp(lv, -((coefh[3][0] + coefh[3][1] * dtx) * uc1));
        const double tr9 = tr1 * tr5;
        const double tr10 = tr2 * tr6;
        trab2 = real(0.65) * tr9 + real(0.35) * tr10;
        th2o = tr10;
      }
      // RC:3359-3373 (vectorised): o3
      double to3;
      {
        const double te = detail::vpow(lv, tbar[kn] * r293, real(.7));
        const double dplos = std::fabs(L.plos(k2 + 1) - L.plos(k2));
        const double u1 = zinpl[kn] * real(18.29) * dplos / te;
        const double u2 = zinpl[kn] * real(.5649) * dplos / te;
        const double tlocal = tbar[kn];
        const double tcrfac = std::sqrt(tlocal * r250) * te;
        const double beta = r3205 * (pinpl[kn] * rsslp + T.dpfo3 * tcrfac);
        const double realnu = te / beta;
        const double tmp1 = u1 / std::sqrt(real(4.) + u1 * (real(1.) + realnu));
        const double tmp2 = u2 / std::sqrt(real(4.) + u2 * (real(1.) + realnu));
        const double o3bndi = real(74.) * te * detail::vlog(lv, real(1.) + tmp1 + tmp2);
        abso[3] = o3bndi * o3emm[kn] * (L.h2otr(k2 + 1) / L.h2otr(k2));
        to3 = real(1.0) / (real(1.) + real(0.1) * tmp1 + real(0.1) * tmp2);
      }
      // RC:3377-3415 (vectorised): co2
      double tco2;
      {
        const double dplco2 = L.plco2(k2 + 1) - L.plco2(k2);
        const double sqwp = std::sqrt(uinpl[kn] * dplco2);
        const double et = detail::vexp(lv, -real(480.) / tbar[kn]);
        const double sqti = std::sqrt(tbar[kn]);
        const double rsqti = real(1.) / sqti;
        const double et2 = et * et, et4 = et2 * et2;
        const double omet = (real(1.) - real(1.5) * et2);
        const double f1co2 = real(899.70) * omet * (real(1.) + real(1.94774) * et + real(4.73486) * et2) * rsqti;
        const double f1sqwp = f1co2 * sqwp;
        const double t1co2 = real(1.) / (real(1.) + (real(245.18) * omet * sqwp * rsqti));
        const double oneme = real(1.) - et2;
        const double alphat = p3(oneme) * rsqti;
        const double pi = std::fabs(dpnm) * winpl[kn];
        const double wco2 = real(2.5221) * c.co2vmr * pi * rga;
        const double u7 = real(4.9411e4) * alphat * et2 * wco2;
        const double u8 = real(3.9744e4) * alphat * et4 * wco2;
        const double u9 = real(1.0447e5) * alphat * et4 * et2 * wco2;
        const double u13 = real(2.8388e3) * alphat * et4 * wco2;
        const double tpath = tbar[kn], tlocal = tbar[kn];
        const double tcrfac = std::sqrt((tlocal * r250) * (tpath * r300));
        const double posqt = (pinpl[kn] * rsslp + T.dpfco2 * tcrfac) * rsqti;
        const double rbeta7 = real(1.) / (real(5.3228) * posqt);
        const double rbeta8 = real(1.) / (real(10.6576) * posqt);
        const double rbeta9 = rbeta7, rbeta13 = rbeta9;
        const double f2co2 = u7 / std::sqrt(real(4.) + u7 * (real(1.) + rbeta7)) + u8 / std::sqrt(real(4.) + u8 * (real(1.) + rbeta8)) +
                             u9 / std::sqrt(real(4.) + u9 * (real(1.) + rbeta9));
        const double f3co2 = u13 / std::sqrt(real(4.) + u13 * (real(1.) + rbeta13));
        const double tmp1 = detail::vlog(lv, real(1.) + f1sqwp);
        const double tmp2 = detail::vlog(lv, real(1.) + f2co2);
        const double tmp3 = detail::vlog(lv, real(1.) + f3co2);
        const double absbnd = (tmp1 + real(2.) * t1co2 * tmp2 + real(2.) * tmp3) * sqti;
        abso[4] = trab2 * emm[kn] * absbnd;
        tco2 = real(1.0) / (real(1.0) + real(10.0) * u7 / std::sqrt(real(4.) + u7 * (real(1.) + rbeta7)));
      }
      const double abstrc = trcabn(k2, kn, tbar, bplnk, winpl, pinpl, tco2, th2o, to3, dw, u, pnew, uinpl);  // RC:3419
      absnxt(k2, kn) = abso[1] + abso[2] + abso[3] + abso[4] + abstrc;  // RC:3430-3433
    }
  }
}

namespace {
// sortarray (CS:385-440): Shell sort of ain(1:n) with the index vector indxa(1:n) carried along
CPPMPAS_HD void sortarray(int n, double* ain, int* indxa) {  // ain, indxa: 1-based
  int ni = 1;
  for (;;) {
    ni = 3 * ni + 1;
    if (ni <= n) continue;
    break;
  }
  for (;;) {
    ni = ni / 3;
    for (int i = ni + 1; i <= n; ++i) {
      const double atmp = ain[i];
      const int itmp = indxa[i];
      int j = i;
      for (;;) {
        if (ain[j - ni] <= atmp) break;
        ain[j] = ain[j - ni];
        indxa[j] = indxa[j - ni];
        j = j - ni;
        if (j > ni) continue;
        break;
      }
      ain[j] = atmp;
      indxa[j] = itmp;
    }
    if (ni > 1) continue;
    break;
  }
}
}  // namespace

// RC:4565-5512 for one column (lwupcgs: lwups; tnm: t; qnm: q(:,1); pmid / pint: pbr / pnm in dyn/cm2; pmln / piln:
// lnpmid / lnpint; aer_mass: the volcanic aerosol, 0). Outputs: qrl, flns, flnt, flwds, flut and the fluxes.
//
// The maximum-overlap regions (RC:5060-5383): MPAS's version loops over the cloudy columns ilon and, inside, gathers
// for each region irgn the columns with a cloud >= cldmin in it into indxmx(1:ncolmx(irgn), irgn), which holds at most
// ilon itself (n = 0 or 1). The branch "ilon < indxmx(1, irgn)" (RC:5172, 5287) is then true only when indxmx(1, irgn)
// holds a value no column of this call set (it is set only to columns <= ilon): uninitialised memory, for a region of
// cloudy column with no cloud >= cldmin in it. cldovrlap ends every region after a layer with cld > 0, and MPAS's cloud
// fractions are 0 or >= 1e-16 (cld_fraction: 1 - exp(-x) of a double is 0 or at least the double spacing near 1;
// cld_incidence: 0 or 1), so every region of a cloudy column has a cloud >= cldmin = 1e-80 and that branch never runs:
// a region without one is a hard error here (MPAS would read undefined memory).
CPPMPAS_HD void Column::radclwmx(const CamCall& c) {
  Lw& L = lw_;
  const int nt = T.ntoplw;
  const int pverp2 = pver + 2;
  constexpr double cldmin = 1.0e-80;  // 1.0d-80 (RC:4607)
  const double stebol = T.stebol;
  // aer_pth (RC:1393-1424): aer_mpp(1) = 0, aer_mpp(k) = aer_mpp(k-1) + aer_mass(k-1); aer_mass = the volcanic
  // aerosol, 0 (get_aerosol: AEROSOLt(:,:,idxVOLC) = 0)
  L.aer_mpp(1) = real(0.0);
  for (int k = 2; k <= pverp; ++k) L.aer_mpp(k) = L.aer_mpp(k - 1) + aerosol(k - 1, T.idxVOLC);
  radtpl();
  if (c.doabsems) {
    radoz2();
    trcpth(c);
    // aer_trn: aer_trn_ttl = 1.0 (strat_volcanic = .false.)
    radems(c);
    radabs(c);
  }
  // RC:4842-4900: the clear-sky fluxes
  double delt = L.tint4(pver) - L.tlayr4(pverp);
  double delt1 = L.tlayr4(pverp) - L.tint4(pverp);
  L.s(pverp, pverp) = stebol * (delt1 * absnxt(pver, 1) + delt * absnxt(pver, 4));
  L.s(pver, pverp) = stebol * (delt * absnxt(pver, 2) + delt1 * absnxt(pver, 3));
  for (int k = nt; k <= pver - 1; ++k) {
    const double bk2 = (abstot(k, pver) + abstot(k, pverp)) * real(0.5);
    const double bk1 = bk2;
    L.s(k, pverp) = stebol * (bk2 * delt + bk1 * delt1);
  }
  for (int km = pver; km >= nt + 1; --km) {
    delt = L.tint4(km - 1) - L.tlayr4(km);
    delt1 = L.tlayr4(km) - L.tint4(km);
    for (int k = pverp; k >= nt; --k) {
      double bk1, bk2;
      if (k == km) {
        bk2 = absnxt(km - 1, 4);
        bk1 = absnxt(km - 1, 1);
      } else if (k == km - 1) {
        bk2 = absnxt(km - 1, 2);
        bk1 = absnxt(km - 1, 3);
      } else {
        bk2 = (abstot(k, km - 1) + abstot(k, km)) * real(0.5);
        bk1 = bk2;
      }
      L.s(k, km) = L.s(k, km + 1) + stebol * (bk2 * delt + bk1 * delt1);
    }
  }
  L.fsul(pverp) = lwups;
  const double tmp0 = L.fsul(pverp) - stebol * L.tint4(pverp);
  L.fsul(nt) = L.fsul(pverp) - abstot(nt, pverp) * tmp0 + L.s(nt, nt + 1);
  L.fsdl(nt) = stebol * p4(L.tplnke) * emstot(nt);
  for (int k = nt + 1; k <= pver; ++k) {
    L.fsul(k) = L.fsul(pverp) - abstot(k, pverp) * tmp0 + L.s(k, k + 1);
    L.fsdl(k) = stebol * p4(L.tplnke) * emstot(k) - (L.s(k, nt + 1) - L.s(k, k + 1));
  }
  const double absbt = stebol * p4(L.tplnke) * emstot(pverp);
  L.fsdl(pverp) = absbt - L.s(pverp, nt + 1);
  // RC:4910-4945
  for (int k = nt; k <= pver; ++k) L.cldp(k) = cld(k);
  L.cldp(pverp) = real(0.0);
  // maxval(cldp(i,ntoplw:pver)) (_gfortran_maxval_r8: the largest, NaN only if every value is NaN)
  double maxcld = -std::numeric_limits<double>::infinity();
  bool any = false;
  for (int k = nt; k <= pver; ++k) {
    if (!any) {
      if (L.cldp(k) >= maxcld) {
        maxcld = L.cldp(k);
        any = true;
      }
    } else {
      maxcld = sel_gt(L.cldp(k), maxcld);  // if (cldp > maxcld) maxcld = cldp: no device max.f64 (core/minmax.hpp)
    }
  }
  if (!any) maxcld = __builtin_nan("");
  if (maxcld < cldmin) {
    for (int k = nt; k <= pverp; ++k) {
      L.fdl(k) = L.fsdl(k);
      L.ful(k) = L.fsul(k);
    }
  } else if (maxcld >= cldmin) {
    // RC:4946-4975
    L.fdl(nt) = L.fsdl(nt);
    L.fdl(pverp) = real(0.0);
    L.ful(nt) = real(0.0);
    L.ful(pverp) = L.fsul(pverp);
    for (int k = nt + 1; k <= pver; ++k) {
      L.fdl(k) = real(0.0);
      L.ful(k) = real(0.0);
    }
    for (int k = nt; k <= pver; ++k) {
      L.fclt4(k - 1) = stebol * L.tint4(k);
      L.fclb4(k - 1) = stebol * L.tint4(k + 1);
    }
    L.fclb4(nt - 2) = stebol * L.tint4(nt);
    L.fclt4(pver) = stebol * L.tint4(pverp);
    for (int irgn = 0; irgn <= nmxrgn; ++irgn) L.kx2(irgn) = nt - 1;
    int nrgn = 0;
    // RC:4977-5058: the regions of this column (ncolmx(irgn) = 0 or 1, this column)
    const I1 ncolmx = L.ncolmx;
    for (int irgn = 1; irgn <= nmxrgn; ++irgn) {
      int n = 0;
      if (L.kx2(irgn - 1) < pver) {
        nrgn = irgn;
        const int k1 = L.kx2(irgn - 1) + 1;
        L.kx1(irgn) = k1;
        L.kx2(irgn) = 0;
        for (int k2 = pver; k2 >= k1; --k2) {
          if (pbr(k2) <= pmxrgn(irgn)) {
            L.kx2(irgn) = k2;
            break;
          }
        }
        // `do k = k1, k2` with k2 the DO variable after the search: kx2(irgn) when found, k1 - 1 otherwise
        int k2e = k1 - 1;
        for (int k2 = pver; k2 >= k1; --k2) {
          if (pbr(k2) <= pmxrgn(irgn)) {
            k2e = k2;
            break;
          }
        }
        for (int k = k1; k <= k2e; ++k) {
          if (L.cldp(k) >= cldmin) {
            n = n + 1;
            break;
          }
        }
        if (n == 0)
          kernel_fail("radclwmx: a maximum-overlap region without a cloud >= cldmin (MPAS reads undefined memory "
                      "there)");
      }
      ncolmx(irgn) = n;
      if (n == 1) {
        int nn = 0;
        for (int k = L.kx1(irgn); k <= L.kx2(irgn); ++k) {
          if (L.cldp(k) >= cldmin) {
            nn = nn + 1;
            L.ksort(nn) = k;
            L.asort(nn) = real(1.0) - L.cldp(k);
          }
        }
        L.nxs(irgn) = nn;
        if (L.nxs(irgn) == 2) {
          // asort(2) < asort(1), as a predicate: no device min.f64 / max.f64 of the swap (core/minmax.hpp)
          if (cmp_lt(L.asort(2), L.asort(1))) {
            const int ktmp = L.ksort(1);
            L.ksort(1) = L.ksort(2);
            L.ksort(2) = ktmp;
            const double atmp = L.asort(1);
            L.asort(1) = L.asort(2);
            L.asort(2) = atmp;
          }
        } else if (L.nxs(irgn) >= 3) {
          sortarray(L.nxs(irgn), L.asort.p - 1, L.ksort.p);  // asort(1:), ksort(1:)
        }
        for (int l = 1; l <= L.nxs(irgn); ++l) L.kxs(l, irgn) = L.ksort(l);
      }
    }
    auto smin = [&](int k2, int k3) {
      return L.s(k2, detail::i_min(k3, pverp)) * double(detail::i_min(1, pverp2 - k3));
    };
    // RC:5060-5173: downward fluxes, region by region from the top
    for (int irgn = 1; irgn <= nmxrgn; ++irgn) {
      // (the clear-region branch RC:5062-5084 never runs, see above)
      for (int iimx = 1; iimx <= ncolmx(irgn); ++iimx) {
        int k1 = L.kx1(irgn);
        double emx0 = 0;
        int km1;
        for (km1 = nt - 2; km1 <= k1 - 2; ++km1) {
          const int km4 = km1 + 3;
          const int k2 = k1;
          const int k3 = k2 + 1;
          const double tmp = smin(k2, k3);
          const double tmp2 = smin(k2, km4);
          emx0 = (L.fdl(k1) - L.fsdl(k1)) / ((L.fclb4(km1) - tmp2 + tmp) - L.fsdl(k1));
          if (emx0 >= real(0.0) && emx0 <= real(1.0)) break;
        }
        km1 = detail::i_min(km1, k1 - 2);
        L.ksort(0) = km1 + 1;
        int nxsk = 0;
        for (int k = L.kx1(irgn); k <= L.kx2(irgn); ++k) {
          if (nxsk < L.nxs(irgn)) {
            nxsk = 0;
            for (int l = 1; l <= L.nxs(irgn); ++l) {
              k1 = L.kxs(l, irgn);
              if (k >= k1) {
                nxsk = nxsk + 1;
                L.ksort(nxsk) = k1;
              }
            }
          }
          L.ksort(nxsk + 1) = pverp;
          for (int l = 1; l <= nxsk; ++l) L.emx(l) = emis(L.ksort(l));
          L.emx(0) = emx0;
          double cld0 = real(1.0);
          const int k2 = k + 1;
          const int k3 = k2 + 1;
          const double tmp = smin(k2, k3);
          for (int l = 1; l <= nxsk + 1; ++l) {
            const double cld1 = L.cldp(L.ksort(l)) * double(detail::i_min(1, nxsk + 1 - l));
            if (cld0 != cld1) {
              L.fdl(k2) = L.fdl(k2) + (cld0 - cld1) * L.fsdl(k2);
              for (int l1 = 0; l1 <= l - 1; ++l1) {
                km1 = L.ksort(l1) - 1;
                const int km4 = km1 + 3;
                const double tmp2 = smin(k2, km4);
                L.fdl(k2) = L.fdl(k2) + (cld0 - cld1) * L.emx(l1) * (L.fclb4(km1) - tmp2 + tmp - L.fsdl(k2));
              }
            }
            cld0 = cld1;
            if (l <= nxsk) {
              k1 = L.ksort(l);
              const double trans = real(1.0) - emis(k1);
              for (int l1 = 0; l1 <= nxsk; ++l1) {
                if (L.ksort(l1) < k1) L.emx(l1) = L.emx(l1) * trans;
              }
            }
          }
        }
      }
    }
    // RC:5175-5288: upward fluxes, region by region from the bottom
    for (int irgn = nmxrgn; irgn >= 1; --irgn) {
      for (int iimx = 1; iimx <= ncolmx(irgn); ++iimx) {
        int k1 = L.kx2(irgn) + 1;
        double emx0;
        int km1;
        if (k1 < pverp) {
          emx0 = 0;
          for (km1 = pver - 1; km1 >= L.kx2(irgn); --km1) {
            const int km3 = km1 + 2;
            const int k2 = k1;
            const int k3 = k2 + 1;
            const double tmp = smin(k2, km3);
            emx0 = (L.ful(k1) - L.fsul(k1)) / ((L.fclt4(km1) + L.s(k2, k3) - tmp) - L.fsul(k1));
            if (emx0 >= real(0.0) && emx0 <= real(1.0)) break;
          }
          km1 = detail::i_max(km1, L.kx2(irgn));
        } else {
          emx0 = real(1.0);
          km1 = k1 - 1;
        }
        L.ksort(0) = km1 + 1;
        int nxsk = 0;
        for (int k = L.kx2(irgn); k >= L.kx1(irgn); --k) {
          if (nxsk < L.nxs(irgn)) {
            nxsk = 0;
            for (int l = 1; l <= L.nxs(irgn); ++l) {
              k1 = L.kxs(l, irgn);
              if (k <= k1) {
                nxsk = nxsk + 1;
                L.ksort(nxsk) = k1;
              }
            }
          }
          L.ksort(nxsk + 1) = pverp;
          for (int l = 1; l <= nxsk; ++l) L.emx(l) = emis(L.ksort(l));
          L.emx(0) = emx0;
          double cld0 = real(1.0);
          const int k2 = k;
          const int k3 = k2 + 1;
          for (int l = 1; l <= nxsk + 1; ++l) {
            const double cld1 = L.cldp(L.ksort(l)) * double(detail::i_min(1, nxsk + 1 - l));
            if (cld0 != cld1) {
              L.ful(k2) = L.ful(k2) + (cld0 - cld1) * L.fsul(k2);
              for (int l1 = 0; l1 <= l - 1; ++l1) {
                km1 = L.ksort(l1) - 1;
                const int km3 = km1 + 2;
                const double tmp = smin(k2, km3);
                L.ful(k2) = L.ful(k2) + (cld0 - cld1) * L.emx(l1) * (L.fclt4(km1) + L.s(k2, k3) - tmp - L.fsul(k2));
              }
            }
            cld0 = cld1;
            if (l <= nxsk) {
              k1 = L.ksort(l);
              const double trans = real(1.0) - emis(k1);
              for (int l1 = 0; l1 <= nxsk; ++l1) {
                if (L.ksort(l1) > k1) L.emx(l1) = L.emx(l1) * trans;
              }
            }
          }
        }
      }
    }
    (void)nrgn;
  }
  // RC:5290-5330
  flwds = L.fdl(pverp);
  flns = L.ful(pverp) - L.fdl(pverp);
  const double flnsc = L.fsul(pverp) - L.fsdl(pverp);
  flnt = L.ful(nt) - L.fdl(nt);
  const double flntc = L.fsul(nt) - L.fsdl(nt);
  flut = L.ful(nt);
  flutc_ = L.fsul(nt);
  (void)flnsc;
  (void)flntc;
  for (int k = nt; k <= pver; ++k)
    qrl(k) = (L.ful(k) - L.fdl(k) - L.ful(k + 1) + L.fdl(k + 1)) * real(1.E-4) * T.gravit / ((pnm(k) - pnm(k + 1)));
  for (int k = nt; k <= pverp; ++k) {
    flup(k) = L.ful(k);
    flupc(k) = L.fsul(k);
    fldn(k) = L.fdl(k);
    fldnc(k) = L.fsdl(k);
  }
}

}  // namespace cppmpas::phys::cam
