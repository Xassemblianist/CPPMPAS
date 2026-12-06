// SPDX-License-Identifier: GPL-3.0-or-later
// CAM shortwave radiation of one column (cam_column.hpp): radcswmx (RC:5514-7331) with raddedmx (RC:7333-7607) and
// findvalue (CS:3110-3202). RC = physics_wrf/module_ra_cam.F, CS = module_ra_cam_support.F.
// The reference object code of radcswmx and raddedmx calls no vectorised libm function (raddedmx's four exp are
// scalar calls): the day columns need no lane bit.
#include <cmath>
#include <cstdint>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "physics/cam/cam_column.hpp"
#include "physics/cam/cam_lw_detail.hpp"

namespace cppmpas::phys::cam {

using detail::c_max;
using detail::c_min;

namespace {

constexpr int nconfgmax = 15;

// CS:3110-3202 (ain, indxa: 1-based)
CPPMPAS_HD int findvalue(int ix, int n, const double* ain, int* indxa) {
  int il = 1, ir = n;
  for (;;) {
    if (ir - il <= 1) {
      if (ir - il == 1) {
        if (ain[indxa[ir]] < ain[indxa[il]]) {
          const int itmp = indxa[il];
          indxa[il] = indxa[ir];
          indxa[ir] = itmp;
        }
      }
      return indxa[ix];
    }
    const int im = (il + ir) / 2;
    int itmp = indxa[im];
    indxa[im] = indxa[il + 1];
    indxa[il + 1] = itmp;
    if (ain[indxa[il + 1]] > ain[indxa[ir]]) {
      itmp = indxa[il + 1];
      indxa[il + 1] = indxa[ir];
      indxa[ir] = itmp;
    }
    if (ain[indxa[il]] > ain[indxa[ir]]) {
      itmp = indxa[il];
      indxa[il] = indxa[ir];
      indxa[ir] = itmp;
    }
    if (ain[indxa[il + 1]] > ain[indxa[il]]) {
      itmp = indxa[il + 1];
      indxa[il + 1] = indxa[il];
      indxa[il] = itmp;
    }
    int i = il + 1, j = ir;
    const int ia = indxa[il];
    for (;;) {
      do {
        i = i + 1;
      } while (!(ain[indxa[i]] >= ain[ia]));
      do {
        j = j - 1;
      } while (!(ain[indxa[j]] <= ain[ia]));
      if (j < i) break;
      itmp = indxa[i];
      indxa[i] = indxa[j];
      indxa[j] = itmp;
    }
    indxa[il] = indxa[j];
    indxa[j] = ia;
    if (j >= ix) ir = j - 1;
    if (j <= ix) il = i;
  }
}

CPPMPAS_HD void sortarray_sw(int n, double* ain, int* indxa) {  // CS:385-440 (1-based)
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


CPPMPAS_HD void Column::sw_alloc() {
  Sw& S = sw_;
  S.pflx = ar_.a1(0, pverp);
  A1* const pver0_arrays[] = {&S.uh2o, &S.uo3, &S.uco2, &S.uo2, &S.wcl, &S.gcl, &S.fcl, &S.wci, &S.gci, &S.fci,
                              &S.tauxar, &S.wa, &S.ga, &S.fa};
  for (A1* a : pver0_arrays) *a = ar_.a1(0, pver);
  A1* const pver_arrays[] = {&S.usul, &S.ubg, &S.usslt, &S.ucphil, &S.ucphob, &S.ucb, &S.uvolc};
  for (A1* a : pver_arrays) *a = ar_.a1(1, pver);
  S.udst = ar_.a2(1, ndstsz, 1, pver);
  A2* const spint_arrays[] = {&S.rdir, &S.rdif, &S.tdir, &S.tdif, &S.explay, &S.rdirc, &S.rdifc, &S.tdirc, &S.tdifc,
                              &S.explayc};
  for (A2* a : spint_arrays) *a = ar_.a2(1, nspint, 0, pver);
  S.asort = ar_.a1(1, pverp);
  S.wstr = ar_.a2(1, pverp, 1, pverp);
  S.ccon = ar_.i2(0, pverp, 1, nconfgmax);
  S.cstr = ar_.i2(0, pverp, 1, pverp);
  S.icond = ar_.i2(0, pverp, 1, nconfgmax);
  S.iconu = ar_.i2(0, pverp, 1, nconfgmax);
  S.istrtd = ar_.i2(0, pverp, 0, nconfgmax + 1);
  S.istrtu = ar_.i2(0, pverp, 0, nconfgmax + 1);
  S.istr = ar_.i1(1, pverp + 1);
  S.ksort = ar_.i1(1, pverp);
  S.kx1 = ar_.i1(0, pverp);
  S.kx2 = ar_.i1(0, pverp);
  S.nstr = ar_.i1(1, pverp);
  S.nuniqd = ar_.i1(0, pverp);
  S.nuniqu = ar_.i1(0, pverp);
  A2* const config_arrays[] = {&S.exptdn, &S.rdndif, &S.rupdif, &S.rupdir, &S.tdntot};
  for (A2* a : config_arrays) *a = ar_.a2(0, pverp, 1, nconfgmax);
  A1* const pverp0_arrays[] = {&S.exptdnc, &S.rdndifc, &S.rupdifc, &S.rupdirc, &S.tdntotc, &S.fluxup, &S.fluxdn,
                               &S.fswup, &S.fswdn, &S.fswupc, &S.fswdnc};
  for (A1* a : pverp0_arrays) *a = ar_.a1(0, pverp);
  S.totfld = ar_.a1(0, pver);
}

// RC:5514-7331 for one column (pint / pmid: radctl's pnm / pbr in dyn/cm2; h2ommr: q(:,1); aermmr: aerosol;
// pmxrgn / nmxrgn: param_cldoptics_calc's, which radcswmx may reset, RC:6860-6861). Outputs: qrs, fsns, fsnt, fsds,
// sols, soll, solsd, solld, swcf's fsntoa / fsntoac, the fluxes; tauxcl / tauxci. aertau, aerssa, aerasm, aerfwd and
// frc_day (RC:6139-6147, 6319-6548) are outputs nothing reads (radctl's locals): not computed.
CPPMPAS_HD void Column::radcswmx(const CamCall& c) {
  // RC:7-185: the DATA of module_ra_cam (with -fdefault-real-8 every literal a double)
  constexpr double abarl[4] = {real(2.817e-02), real(2.682e-02), real(2.264e-02), real(1.281e-02)};
  constexpr double bbarl[4] = {real(1.305), real(1.346), real(1.454), real(1.641)};
  constexpr double cbarl[4] = {-real(5.62e-08), -real(6.94e-06), real(4.64e-04), real(0.201)};
  constexpr double dbarl[4] = {real(1.63e-07), real(2.35e-05), real(1.24e-03), real(7.56e-03)};
  constexpr double ebarl[4] = {real(0.829), real(0.794), real(0.754), real(0.826)};
  constexpr double fbarl[4] = {real(2.482e-03), real(4.226e-03), real(6.560e-03), real(4.353e-03)};
  constexpr double abari[4] = {real(3.448e-03), real(3.448e-03), real(3.448e-03), real(3.448e-03)};
  constexpr double bbari[4] = {real(2.431), real(2.431), real(2.431), real(2.431)};
  constexpr double cbari[4] = {real(1.00e-05), real(1.10e-04), real(1.861e-02), real(.46658)};
  constexpr double dbari[4] = {real(0.0), real(1.405e-05), real(8.328e-04), real(2.05e-05)};
  constexpr double ebari[4] = {real(0.7661), real(0.7730), real(0.794), real(0.9595)};
  constexpr double fbari[4] = {real(5.851e-04), real(5.665e-04), real(7.267e-04), real(1.076e-04)};
  constexpr double delta = real(0.0014257179260883);
  constexpr double o2mmr = real(.23143);
  constexpr double frcsol[nspint] = {real(.001488), real(.001389), real(.001290), real(.001686), real(.002877), real(.003869), real(.026336),
                                     real(.360739), real(.065392), real(.526861), real(.526861), real(.526861), real(.526861), real(.526861),
                                     real(.526861), real(.526861), real(.006239), real(.001834), real(.001834)};
  constexpr double nirwgt[nspint] = {real(0.0), real(0.0), real(0.0), real(0.0), real(0.0), real(0.0), real(0.0), real(0.0), real(0.320518), real(1.0),
                                     real(1.0), real(1.0), real(1.0), real(1.0), real(1.0), real(1.0), real(1.0), real(1.0), real(1.0)};
  constexpr double wavmin[nspint] = {real(.200), real(.245), real(.265), real(.275), real(.285), real(.295), real(.305), real(.350), real(.640), real(.700),
                                     real(.701), real(.701), real(.701), real(.701), real(.702), real(.702), real(2.630), real(4.160), real(4.160)};
  constexpr double wavmax[nspint] = {real(.245), real(.265), real(.275), real(.285), real(.295), real(.305), real(.350), real(.640), real(.700), real(5.000),
                                     real(5.000), real(5.000), real(5.000), real(5.000), real(5.000), real(5.000), real(2.860), real(4.550), real(4.550)};
  constexpr double v_raytau_35 = real(0.155208), v_raytau_64 = real(0.0392), v_abo3_35 = real(2.4058030e+01), v_abo3_64 = real(2.210e+01);
  constexpr double raytau[nspint] = {real(4.020), real(2.180), real(1.700), real(1.450), real(1.250), real(1.085), real(0.730), v_raytau_35, v_raytau_64,
                                     real(0.02899756), real(0.01356763), real(0.00537341), real(0.00228515), real(0.00105028), real(0.00046631), real(0.00025734),
                                     real(.0001), real(.0001), real(.0001)};
  constexpr double abh2o[nspint] = {real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(0.00256608),
                                    real(0.06310504), real(0.42287445), real(2.45397941), real(11.20070807), real(47.66091389), real(240.19010243),
                                    real(.000), real(.000), real(.000)};
  constexpr double abo3[nspint] = {real(5.370e+04), real(13.080e+04), real(9.292e+04), real(4.530e+04), real(1.616e+04), real(4.441e+03), real(1.775e+02),
                                   v_abo3_35, v_abo3_64, real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000)};
  constexpr double abco2[nspint] = {real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000),
                                    real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.094), real(.196), real(1.963)};
  constexpr double abo2[nspint] = {real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(1.11e-05), real(6.69e-05),
                                   real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000)};
  constexpr double ph2o[nspint] = {real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.505),
                                   real(.210), real(.120), real(.070), real(.048), real(.029), real(.018), real(.000), real(.000), real(.000)};
  constexpr double pco2[nspint] = {real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000),
                                   real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(1.000), real(.640), real(.360)};
  constexpr double po2[nspint] = {real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(1.000), real(1.000),
                                  real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000), real(.000)};
  Sw& S = sw_;
  const double gravit = T.gravit, sslp = T.sslp, rga = T.rga;
  // RC:6096-6149
  fsds = real(0.0);
  double fsnirtoa = real(0.0), fsnrtoac = real(0.0), fsnrtoaq = real(0.0);
  fsns = real(0.0);
  double fsnsc = real(0.0), fsdsc = real(0.0);
  fsnt = real(0.0);
  double fsntc = real(0.0);
  fsntoa_ = real(0.0);
  fsntoac_ = real(0.0);
  solin_ = real(0.0);
  sols = real(0.0);
  soll = real(0.0);
  solsd = real(0.0);
  solld = real(0.0);
  for (int k = 1; k <= pverp; ++k) {
    fsup(k) = real(0.0);
    fsupc(k) = real(0.0);
    fsdn(k) = real(0.0);
    fsdnc(k) = real(0.0);
    tauxcl(k - 1) = real(0.0);
    tauxci(k - 1) = real(0.0);
  }
  for (int k = 1; k <= pver; ++k) qrs(k) = real(0.0);
  if (!(coszrs > real(0.0))) return;  // RC:6155-6165: not a day column
  const A1 pint = this->pnm, pmid = this->pbr;
  auto h2ommr = [&](int k) { return q(k, 1); };
  // RC:6169-6264
  {
    const double tmp1 = real(0.5) / (gravit * sslp);
    const double tmp2 = delta / gravit;
    const double sqrco2 = std::sqrt(c.co2mmr);
    solin_ = c.solcon * coszrs * real(1000.);
    S.pflx(0) = real(0.);
    for (int k = 1; k <= pverp; ++k) S.pflx(k) = pint(k);
    const double ptop = S.pflx(1);
    double ptho2 = o2mmr * ptop / gravit;
    double ptho3 = o3mmr(1) * ptop / gravit;
    double pthco2 = sqrco2 * (ptop / gravit);
    double h2ostr = std::sqrt(real(1.) / h2ommr(1));
    const double zenfac = std::sqrt(coszrs);
    double pthh2o = ptop * ptop * tmp1 + (ptop * rga) * (h2ostr * zenfac * delta);
    S.uh2o(0) = h2ommr(1) * pthh2o;
    S.uco2(0) = zenfac * pthco2;
    S.uo2(0) = zenfac * ptho2;
    S.uo3(0) = ptho3;
    for (int k = 1; k <= pver; ++k) {
      const double pdel = S.pflx(k + 1) - S.pflx(k);
      const double path = pdel / gravit;
      ptho2 = o2mmr * path;
      ptho3 = o3mmr(k) * path;
      pthco2 = sqrco2 * path;
      h2ostr = std::sqrt(real(1.0) / h2ommr(k));
      pthh2o = (S.pflx(k + 1) * S.pflx(k + 1) - S.pflx(k) * S.pflx(k)) * tmp1 + pdel * h2ostr * zenfac * tmp2;
      S.uh2o(k) = h2ommr(k) * pthh2o;
      S.uco2(k) = zenfac * pthco2;
      S.uo2(k) = zenfac * ptho2;
      S.uo3(k) = ptho3;
      S.usul(k) = aerosol(k, T.idxSUL) * path;
      S.ubg(k) = aerosol(k, T.idxBG) * path;
      S.usslt(k) = aerosol(k, T.idxSSLT) * path;
      if (S.usslt(k) < real(0.0)) S.usslt(k) = real(0.0);
      S.ucphil(k) = aerosol(k, T.idxOCPHI) * path;
      S.ucphob(k) = aerosol(k, T.idxOCPHO) * path;
      S.ucb(k) = (aerosol(k, T.idxBCPHO) + aerosol(k, T.idxBCPHI)) * path;
      S.uvolc(k) = aerosol(k, T.idxVOLC);
      for (int ksz = 1; ksz <= ndstsz; ++ksz) S.udst(ksz, k) = aerosol(k, T.idxDUSTfirst - 1 + ksz) * path;
    }
    // uth2o, uto3, utco2, uto2 (RC:6230-6240): read by nothing after
    tauxcl(0) = 0.;
    S.wcl(0) = 0.999999;
    S.gcl(0) = 0.85;
    S.fcl(0) = 0.725;
    tauxci(0) = 0.;
    S.wci(0) = 0.999999;
    S.gci(0) = 0.85;
    S.fci(0) = 0.725;
    S.tauxar(0) = 0.;
    S.wa(0) = 0.925;
    S.ga(0) = 0.850;
    S.fa(0) = 0.7225;
  }
  // RC:6268-6597: the spectral intervals
  constexpr double cldmin = 1.0e-80, cldeps = 0.0, areamin = 0.01;
  double psf[nspint + 1], wavmid[nspint + 1], albdir[nspint + 1], albdif[nspint + 1];
  // indxsl keeps its value from the previous interval when no branch below sets it (RC:6281-6289). In MPAS single the
  // DATA wavmin / wavmax are default REAL constants (RC:110-119), so wavmin(ns) == 0.700_r8, 0.701_r8 or 0.702_r8
  // never holds: intervals 10-16 keep interval 9's indxsl = 1, intervals 17-19 (wavmin > 2.38) take 4
  int indxsl = 0;
  for (int ns = 1; ns <= nspint; ++ns) {
    if (wavmax[ns - 1] <= 0.7) {
      indxsl = 1;
    } else if (wavmin[ns - 1] == 0.700) {
      indxsl = 2;
    } else if (wavmin[ns - 1] == 0.701) {
      indxsl = 3;
    } else if (wavmin[ns - 1] == 0.702 || wavmin[ns - 1] > 2.38) {
      indxsl = 4;
    }
    const double abarli = abarl[indxsl - 1], bbarli = bbarl[indxsl - 1], cbarli = cbarl[indxsl - 1],
                 dbarli = dbarl[indxsl - 1], ebarli = ebarl[indxsl - 1], fbarli = fbarl[indxsl - 1];
    const double abarii = abari[indxsl - 1], bbarii = bbari[indxsl - 1], cbarii = cbari[indxsl - 1],
                 dbarii = dbari[indxsl - 1], ebarii = ebari[indxsl - 1], fbarii = fbari[indxsl - 1];
    psf[ns] = real(1.0);
    if (ph2o[ns - 1] != real(0.)) psf[ns] = psf[ns] * ph2o[ns - 1];
    if (pco2[ns - 1] != real(0.)) psf[ns] = psf[ns] * pco2[ns - 1];
    if (po2[ns - 1] != real(0.)) psf[ns] = psf[ns] * po2[ns - 1];
    for (int k = 1; k <= pver; ++k) {  // RC:6327-6529
      const double tmp1l = abarli + bbarli / rel(k);
      const double tmp2l = real(1.) - cbarli - dbarli * rel(k);
      const double tmp3l = fbarli * rel(k);
      const double tmp1i = abarii + bbarii / rei(k);
      const double tmp2i = real(1.) - cbarii - dbarii * rei(k);
      const double tmp3i = fbarii * rei(k);
      if (cld(k) >= cldmin && cld(k) >= cldeps) {
        tauxcl(k) = cliqwp(k) * tmp1l;
        tauxci(k) = cicewp(k) * tmp1i;
      } else {
        tauxcl(k) = real(0.0);
        tauxci(k) = real(0.0);
      }
      S.wcl(k) = c_min(tmp2l, .999999);
      S.gcl(k) = ebarli + tmp3l;
      S.fcl(k) = S.gcl(k) * S.gcl(k);
      S.wci(k) = c_min(tmp2i, .999999);
      S.gci(k) = ebarii + tmp3i;
      S.fci(k) = S.gci(k) * S.gci(k);
      double rhtrunc = rh(k);
      rhtrunc = c_min(rh(k), real(1.));
      const int krh = detail::i_min(int(std::floor(rhtrunc * nrh)) + 1, nrh - 1);
      const double wrh = rhtrunc * nrh - krh;
      auto tb = [&](const double* a, int r) { return a[std::size_t(r - 1) + std::size_t(nrh) * (ns - 1)]; };
      const double ksuli = tb(T.ksul, krh + 1) * (wrh + 1) - tb(T.ksul, krh) * wrh;
      const double ksslti = tb(T.ksslt, krh + 1) * (wrh + 1) - tb(T.ksslt, krh) * wrh;
      const double kcphili = tb(T.kcphil, krh + 1) * (wrh + 1) - tb(T.kcphil, krh) * wrh;
      const double wsuli = tb(T.wsul, krh + 1) * (wrh + 1) - tb(T.wsul, krh) * wrh;
      const double wsslti = tb(T.wsslt, krh + 1) * (wrh + 1) - tb(T.wsslt, krh) * wrh;
      const double wcphili = tb(T.wcphil, krh + 1) * (wrh + 1) - tb(T.wcphil, krh) * wrh;
      const double gsuli = tb(T.gsul, krh + 1) * (wrh + 1) - tb(T.gsul, krh) * wrh;
      const double gsslti = tb(T.gsslt, krh + 1) * (wrh + 1) - tb(T.gsslt, krh) * wrh;
      const double gcphili = tb(T.gcphil, krh + 1) * (wrh + 1) - tb(T.gcphil, krh) * wrh;
      const int b = ns - 1;
      const double tau_sul = real(1.e4) * ksuli * S.usul(k);
      const double tau_sslt = real(1.e4) * ksslti * S.usslt(k);
      const double tau_cphil = real(1.e4) * kcphili * S.ucphil(k);
      const double tau_cphob = real(1.e4) * T.kcphob[b] * S.ucphob(k);
      const double tau_cb = real(1.e4) * T.kcb[b] * S.ucb(k);
      const double tau_volc = real(1.e3) * T.kvolc[b] * S.uvolc(k);
      double tau_dst[ndstsz], tau_w_dst[ndstsz], tau_w_g_dst[ndstsz], f_dst[ndstsz], tau_w_f_dst[ndstsz];
      for (int s = 0; s < ndstsz; ++s) tau_dst[s] = real(1.e4) * T.kdst[b][s] * S.udst(s + 1, k);
      const double tau_bg = real(1.e4) * T.kbg[b] * S.ubg(k);
      const double tau_w_sul = tau_sul * wsuli;
      const double tau_w_sslt = tau_sslt * wsslti;
      const double tau_w_cphil = tau_cphil * wcphili;
      const double tau_w_cphob = tau_cphob * T.wcphob[b];
      const double tau_w_cb = tau_cb * T.wcb[b];
      const double tau_w_volc = tau_volc * T.wvolc[b];
      for (int s = 0; s < ndstsz; ++s) tau_w_dst[s] = tau_dst[s] * T.wdst[b][s];
      const double tau_w_bg = tau_bg * T.wbg[b];
      const double tau_w_g_sul = tau_w_sul * gsuli;
      const double tau_w_g_sslt = tau_w_sslt * gsslti;
      const double tau_w_g_cphil = tau_w_cphil * gcphili;
      const double tau_w_g_cphob = tau_w_cphob * T.gcphob[b];
      const double tau_w_g_cb = tau_w_cb * T.gcb[b];
      const double tau_w_g_volc = tau_w_volc * T.gvolc[b];
      for (int s = 0; s < ndstsz; ++s) tau_w_g_dst[s] = tau_w_dst[s] * T.gdst[b][s];
      const double tau_w_g_bg = tau_w_bg * T.gbg[b];
      const double f_sul = gsuli * gsuli;
      const double f_sslt = gsslti * gsslti;
      const double f_cphil = gcphili * gcphili;
      const double f_cphob = T.gcphob[b] * T.gcphob[b];
      const double f_cb = T.gcb[b] * T.gcb[b];
      const double f_volc = T.gvolc[b] * T.gvolc[b];
      for (int s = 0; s < ndstsz; ++s) f_dst[s] = T.gdst[b][s] * T.gdst[b][s];
      const double f_bg = T.gbg[b] * T.gbg[b];
      const double tau_w_f_sul = tau_w_sul * f_sul;
      const double tau_w_f_bg = tau_w_bg * f_bg;
      const double tau_w_f_sslt = tau_w_sslt * f_sslt;
      const double tau_w_f_cphil = tau_w_cphil * f_cphil;
      const double tau_w_f_cphob = tau_w_cphob * f_cphob;
      const double tau_w_f_cb = tau_w_cb * f_cb;
      const double tau_w_f_volc = tau_w_volc * f_volc;
      for (int s = 0; s < ndstsz; ++s) tau_w_f_dst[s] = tau_w_dst[s] * f_dst[s];
      // SUM (RC:6430-6433): gfortran's inline sum from +0.0
      double tau_dst_tot = real(0.0), tau_w_dst_tot = real(0.0), tau_w_g_dst_tot = real(0.0), tau_w_f_dst_tot = real(0.0);
      for (int s = 0; s < ndstsz; ++s) tau_dst_tot = tau_dst_tot + tau_dst[s];
      for (int s = 0; s < ndstsz; ++s) tau_w_dst_tot = tau_w_dst_tot + tau_w_dst[s];
      for (int s = 0; s < ndstsz; ++s) tau_w_g_dst_tot = tau_w_g_dst_tot + tau_w_g_dst[s];
      for (int s = 0; s < ndstsz; ++s) tau_w_f_dst_tot = tau_w_f_dst_tot + tau_w_f_dst[s];
      // w_dst_tot, g_dst_tot, f_dst_tot (RC:6435-6447): read by nothing after
      double tau_tot = tau_sul + tau_sslt + tau_cphil + tau_cphob + tau_cb + tau_dst_tot;
      tau_tot = tau_tot + tau_bg + tau_volc;
      double tau_w_tot = tau_w_sul + tau_w_sslt + tau_w_cphil + tau_w_cphob + tau_w_cb + tau_w_dst_tot;
      tau_w_tot = tau_w_tot + tau_w_bg + tau_w_volc;
      double tau_w_g_tot = tau_w_g_sul + tau_w_g_sslt + tau_w_g_cphil + tau_w_g_cphob + tau_w_g_cb + tau_w_g_dst_tot;
      tau_w_g_tot = tau_w_g_tot + tau_w_g_bg + tau_w_g_volc;
      double tau_w_f_tot = tau_w_f_sul + tau_w_f_sslt + tau_w_f_cphil + tau_w_f_cphob + tau_w_f_cb + tau_w_f_dst_tot;
      tau_w_f_tot = tau_w_f_tot + tau_w_f_bg + tau_w_f_volc;
      double w_tot, g_tot, f_tot;
      if (tau_tot > real(0.0)) {
        w_tot = tau_w_tot / tau_tot;
      } else {
        w_tot = real(0.0);
      }
      if (tau_w_tot > real(0.0)) {
        g_tot = tau_w_g_tot / tau_w_tot;
        f_tot = tau_w_f_tot / tau_w_tot;
      } else {
        g_tot = real(0.0);
        f_tot = real(0.0);
      }
      S.tauxar(k) = tau_tot;
      S.wa(k) = c_min(w_tot, 0.999999);
      S.ga(k) = g_tot;  // (RC:6483-6489: messages to unit 6 only)
      S.fa(k) = f_tot;
    }
    wavmid[ns] = real(0.5) * (wavmin[ns - 1] + wavmax[ns - 1]);
    if (wavmid[ns] < 0.7) {
      albdir[ns] = asdir;
      albdif[ns] = asdif;
    } else {
      albdir[ns] = aldir;
      albdif[ns] = aldif;
    }
    const double trayoslp = raytau[ns - 1] / sslp;
    // raddedmx (RC:7333-7607) for this column and interval
    {
      constexpr double wray = real(0.999999), gray = real(0.0), fray = real(0.1);
      auto alpha = [](double w, double uu, double g, double e) {
        return real(.75) * w * uu * ((real(1.) + g * (real(1.) - w)) / (real(1.) - e * e * uu * uu));
      };
      auto gamma = [](double w, double uu, double g, double e) {
        return real(.50) * w * ((real(3.) * g * (real(1.) - w) * uu * uu + real(1.)) / (real(1.) - e * e * uu * uu));
      };
      auto el = [](double w, double g) { return std::sqrt(real(3.) * (real(1.) - w) * (real(1.) - w * g)); };
      auto taus = [](double w, double f, double t) { return (real(1.) - w * f) * t; };
      auto omgs = [](double w, double f) { return (real(1.) - f) * w / (real(1.) - w * f); };
      auto asys = [](double g, double f) { return (g - f) / (real(1.) - f); };
      auto uf = [](double w, double g, double e) { return real(1.5) * (real(1.) - w * g) / e; };
      auto nf = [](double uu, double et) { return ((uu + real(1.)) * (uu + real(1.)) / et) - ((uu - real(1.)) * (uu - real(1.)) * et); };
      for (int k = 0; k <= pver; ++k) {
        const double tauray = trayoslp * (S.pflx(k + 1) - S.pflx(k));
        const double taugab = abh2o[ns - 1] * S.uh2o(k) + abo3[ns - 1] * S.uo3(k) + abco2[ns - 1] * S.uco2(k) +
                              abo2[ns - 1] * S.uo2(k);
        double tautot = tauxcl(k) + tauxci(k) + tauray + taugab + S.tauxar(k);
        double taucsc = tauxcl(k) * S.wcl(k) + tauxci(k) * S.wci(k) + S.tauxar(k) * S.wa(k);
        const double wtau = wray * tauray;
        double wt = wtau + taucsc;
        double wtot = wt / tautot;
        double gtot = (wtau * gray + S.gcl(k) * S.wcl(k) * tauxcl(k) + S.gci(k) * S.wci(k) * tauxci(k) +
                       S.ga(k) * S.wa(k) * S.tauxar(k)) / wt;
        double ftot = (wtau * fray + S.fcl(k) * S.wcl(k) * tauxcl(k) + S.fci(k) * S.wci(k) * tauxci(k) +
                       S.fa(k) * S.wa(k) * S.tauxar(k)) / wt;
        double ts = taus(wtot, ftot, tautot);
        double ws = omgs(wtot, ftot);
        double gs = asys(gtot, ftot);
        double lm = el(ws, gs);
        double alp = alpha(ws, coszrs, gs, lm);
        double gam = gamma(ws, coszrs, gs, lm);
        double ue = uf(ws, gs, lm);
        double arg = c_min(lm * ts, real(25.));
        double extins = libm::exp(-arg);
        double ne = nf(ue, extins);
        S.rdif(ns, k) = (ue + real(1.)) * (ue - real(1.)) * (real(1.) / extins - extins) / ne;
        S.tdif(ns, k) = real(4.) * ue / ne;
        arg = c_min(ts / coszrs, real(25.));
        S.explay(ns, k) = libm::exp(-arg);
        double apg = alp + gam;
        double amg = alp - gam;
        S.rdir(ns, k) = amg * (S.tdif(ns, k) * S.explay(ns, k) - real(1.)) + apg * S.rdif(ns, k);
        S.tdir(ns, k) = apg * S.tdif(ns, k) + (amg * S.rdif(ns, k) - (apg - real(1.))) * S.explay(ns, k);
        S.rdir(ns, k) = c_max(S.rdir(ns, k), real(0.0));
        S.tdir(ns, k) = c_max(S.tdir(ns, k), real(0.0));
        S.rdif(ns, k) = c_max(S.rdif(ns, k), real(0.0));
        S.tdif(ns, k) = c_max(S.tdif(ns, k), real(0.0));
        if (tauxcl(k) == real(0.0) && tauxci(k) == real(0.0)) {
          S.rdirc(ns, k) = S.rdir(ns, k);
          S.tdirc(ns, k) = S.tdir(ns, k);
          S.rdifc(ns, k) = S.rdif(ns, k);
          S.tdifc(ns, k) = S.tdif(ns, k);
          S.explayc(ns, k) = S.explay(ns, k);
        } else {
          tautot = tauray + taugab + S.tauxar(k);
          taucsc = S.tauxar(k) * S.wa(k);
          wt = wtau + taucsc;
          wtot = wt / tautot;
          gtot = (wtau * gray + S.ga(k) * S.wa(k) * S.tauxar(k)) / wt;
          ftot = (wtau * fray + S.fa(k) * S.wa(k) * S.tauxar(k)) / wt;
          ts = taus(wtot, ftot, tautot);
          ws = omgs(wtot, ftot);
          gs = asys(gtot, ftot);
          lm = el(ws, gs);
          alp = alpha(ws, coszrs, gs, lm);
          gam = gamma(ws, coszrs, gs, lm);
          ue = uf(ws, gs, lm);
          arg = c_min(lm * ts, real(25.));
          extins = libm::exp(-arg);
          ne = nf(ue, extins);
          S.rdifc(ns, k) = (ue + real(1.)) * (ue - real(1.)) * (real(1.) / extins - extins) / ne;
          S.tdifc(ns, k) = real(4.) * ue / ne;
          arg = c_min(ts / coszrs, real(25.));
          S.explayc(ns, k) = libm::exp(-arg);
          apg = alp + gam;
          amg = alp - gam;
          S.rdirc(ns, k) = amg * (S.tdifc(ns, k) * S.explayc(ns, k) - real(1.)) + apg * S.rdifc(ns, k);
          S.tdirc(ns, k) = apg * S.tdifc(ns, k) + (amg * S.rdifc(ns, k) - (apg - real(1.))) * S.explayc(ns, k);
          S.rdirc(ns, k) = c_max(S.rdirc(ns, k), real(0.0));
          S.tdirc(ns, k) = c_max(S.tdirc(ns, k), real(0.0));
          S.rdifc(ns, k) = c_max(S.rdifc(ns, k), real(0.0));
          S.tdifc(ns, k) = c_max(S.tdifc(ns, k), real(0.0));
        }
      }
    }
  }

  // RC:6624-6866: the cloud configurations of the maximum-random overlap
  int nconfig = 0;
  double totwgt = real(0.0);
  double wgtv[nconfgmax + 1] = {};
  int ptrc[nconfgmax + 1] = {};
  int npasses = 0;
  for (;;) {
    for (int irgn = 0; irgn <= nmxrgn; ++irgn) S.kx2(irgn) = 0;
    int mrgn = 0;
    for (int irgn = 1; irgn <= nmxrgn; ++irgn) {
      bool region_found = false;
      int k1 = 0, k2 = 0;
      if (S.kx2(irgn - 1) < pver) {
        k1 = S.kx2(irgn - 1) + 1;
        S.kx1(irgn) = k1;
        S.kx2(irgn) = k1 - 1;
        for (k2 = pver; k2 >= k1; --k2) {
          if (pmid(k2) <= pmxrgn(irgn)) {
            S.kx2(irgn) = k2;
            mrgn = mrgn + 1;
            region_found = true;
            break;
          }
        }
      } else {
        break;
      }
      if (region_found) {
        int nxs = 0;
        if (cldeps > 0) {
          kernel_fail("radcswmx: cldeps > 0 is not ported");  // a parameter, 0 (RC:5643)
        } else {
          for (int k = k1; k <= k2; ++k) {
            if (cld(k) >= cldmin) {
              nxs = nxs + 1;
              S.ksort(nxs) = k;
              S.asort(nxs) = real(1.0) - cld(k);
            }
          }
        }
        if (nxs == 2) {
          // asort(2) < asort(1), as a predicate: no device min.f64 / max.f64 of the swap (core/minmax.hpp)
          if (cmp_lt(S.asort(2), S.asort(1))) {
            const int ktmp = S.ksort(1);
            S.ksort(1) = S.ksort(2);
            S.ksort(2) = ktmp;
            const double atmp = S.asort(1);
            S.asort(1) = S.asort(2);
            S.asort(2) = atmp;
          }
        } else if (nxs >= 3) {
          sortarray_sw(nxs, S.asort.p - 1, S.ksort.p - 1);
        }
        for (int k = k1; k <= k2; ++k)
          for (int m = 1; m <= nxs + 1; ++m) S.cstr(k, m) = 0;
        int mstr = 1;
        double cld0 = real(0.0);
        for (int l = 1; l <= nxs; ++l) {
          if (S.asort(l) != cld0) {
            S.wstr(mstr, mrgn) = S.asort(l) - cld0;
            cld0 = S.asort(l);
            mstr = mstr + 1;
          }
          for (int m = mstr; m <= nxs + 1; ++m) S.cstr(S.ksort(l), m) = 1;
        }
        S.nstr(mrgn) = mstr;
        S.wstr(mstr, mrgn) = real(1.0) - cld0;
      }
    }
    const int nrgn = mrgn;
    for (int m = 1; m <= S.nstr(1); ++m) S.cstr(0, m) = 0;
    // product(nstr(1:nrgn)): a 32-bit integer product (wrapping, as the object code's imul)
    std::uint32_t prod = 1;
    for (int m = 1; m <= nrgn; ++m) prod = prod * std::uint32_t(S.nstr(m));
    const int nconfigm = int(std::int32_t(prod));
    for (int m = 1; m <= nrgn; ++m) S.istr(m) = 1;
    nconfig = 0;
    totwgt = real(0.0);
    bool new_term = true;
    int j = 0;
    for (int iconfig = 1; iconfig <= nconfigm; ++iconfig) {
      double xwgt = real(1.0);
      for (mrgn = 1; mrgn <= nrgn; ++mrgn) xwgt = xwgt * S.wstr(S.istr(mrgn), mrgn);
      if (xwgt >= areamin) {
        nconfig = nconfig + 1;
        if (nconfig <= nconfgmax) {
          j = nconfig;
          ptrc[nconfig] = nconfig;
        } else {
          nconfig = nconfgmax;
          if (new_term) j = findvalue(1, nconfig, wgtv, ptrc);
          if (wgtv[j] < xwgt) {
            totwgt = totwgt - wgtv[j];
            new_term = true;
          } else {
            new_term = false;
          }
        }
        if (new_term) {
          wgtv[j] = xwgt;
          totwgt = totwgt + xwgt;
          for (mrgn = 1; mrgn <= nrgn; ++mrgn)
            for (int k = S.kx1(mrgn); k <= S.kx2(mrgn); ++k) S.ccon(k, j) = S.cstr(k, S.istr(mrgn));
        }
      }
      mrgn = nrgn;
      S.istr(mrgn) = S.istr(mrgn) + 1;
      while (S.istr(mrgn) > S.nstr(mrgn) && mrgn > 1) {
        S.istr(mrgn) = 1;
        mrgn = mrgn - 1;
        S.istr(mrgn) = S.istr(mrgn) + 1;
      }
    }
    if (totwgt > real(0.)) break;
    npasses = npasses + 1;
    // (npasses >= 2: a message to unit 6)
    nmxrgn = 1;
    pmxrgn(1) = real(1.0e30);
  }
  // RC:6871-6956: the unique configurations from the top and from the bottom
  for (int jj = 1; jj <= nconfgmax; ++jj) {
    S.ccon(0, jj) = 0;
    S.ccon(pverp, jj) = 0;
  }
  S.nuniqd(0) = 1;
  S.nuniqu(pverp) = 1;
  S.istrtd(0, 1) = 1;
  S.istrtu(pverp, 1) = 1;
  for (int jj = 1; jj <= nconfig; ++jj) {
    S.icond(0, jj) = jj;
    S.iconu(pverp, jj) = jj;
  }
  S.istrtd(0, 2) = nconfig + 1;
  S.istrtu(pverp, 2) = nconfig + 1;
  int ptr0[nconfgmax + 1], ptr1[nconfgmax + 1];
  for (int k = 1; k <= pverp; ++k) {
    const int km1 = k - 1;
    int nuniq = 0;
    S.istrtd(k, 1) = 1;
    for (int l0 = 1; l0 <= S.nuniqd(km1); ++l0) {
      const int is0 = S.istrtd(km1, l0), is1 = S.istrtd(km1, l0 + 1) - 1;
      int n0 = 0, n1 = 0;
      for (int isn = is0; isn <= is1; ++isn) {
        const int jj = S.icond(km1, isn);
        if (S.ccon(k, jj) == 0) ptr0[++n0] = jj;
        if (S.ccon(k, jj) == 1) ptr1[++n1] = jj;
      }
      if (n0 > 0) {
        nuniq = nuniq + 1;
        S.istrtd(k, nuniq + 1) = S.istrtd(k, nuniq) + n0;
        for (int m = 0; m < n0; ++m) S.icond(k, S.istrtd(k, nuniq) + m) = ptr0[m + 1];
      }
      if (n1 > 0) {
        nuniq = nuniq + 1;
        S.istrtd(k, nuniq + 1) = S.istrtd(k, nuniq) + n1;
        for (int m = 0; m < n1; ++m) S.icond(k, S.istrtd(k, nuniq) + m) = ptr1[m + 1];
      }
    }
    S.nuniqd(k) = nuniq;
  }
  for (int k = pver; k >= 0; --k) {
    const int kp1 = k + 1;
    int nuniq = 0;
    S.istrtu(k, 1) = 1;
    for (int l0 = 1; l0 <= S.nuniqu(kp1); ++l0) {
      const int is0 = S.istrtu(kp1, l0), is1 = S.istrtu(kp1, l0 + 1) - 1;
      int n0 = 0, n1 = 0;
      for (int isn = is0; isn <= is1; ++isn) {
        const int jj = S.iconu(kp1, isn);
        if (S.ccon(k, jj) == 0) ptr0[++n0] = jj;
        if (S.ccon(k, jj) == 1) ptr1[++n1] = jj;
      }
      if (n0 > 0) {
        nuniq = nuniq + 1;
        S.istrtu(k, nuniq + 1) = S.istrtu(k, nuniq) + n0;
        for (int m = 0; m < n0; ++m) S.iconu(k, S.istrtu(k, nuniq) + m) = ptr0[m + 1];
      }
      if (n1 > 0) {
        nuniq = nuniq + 1;
        S.istrtu(k, nuniq + 1) = S.istrtu(k, nuniq) + n1;
        for (int m = 0; m < n1; ++m) S.iconu(k, S.istrtu(k, nuniq) + m) = ptr1[m + 1];
      }
    }
    S.nuniqu(k) = nuniq;
  }
  // RC:6969-7303: the fluxes
  for (int k = 0; k <= pver; ++k) {
    S.totfld(k) = real(0.0);
    S.fswup(k) = real(0.0);
    S.fswdn(k) = real(0.0);
    S.fswupc(k) = real(0.0);
    S.fswdnc(k) = real(0.0);
  }
  S.fswup(pverp) = real(0.0);
  S.fswdn(pverp) = real(0.0);
  S.fswupc(pverp) = real(0.0);
  S.fswdnc(pverp) = real(0.0);
  for (int ns = 1; ns <= nspint; ++ns) {
    const double wgtint = nirwgt[ns - 1];
    for (int jj = 1; jj <= nconfig; ++jj) {
      S.rdndif(0, jj) = real(0.0);
      S.exptdn(0, jj) = real(1.0);
      S.tdntot(0, jj) = real(1.0);
    }
    for (int k = 1; k <= pverp; ++k) {  // RC:7006-7065
      const int km1 = k - 1;
      for (int l0 = 1; l0 <= S.nuniqd(km1); ++l0) {
        const int is0 = S.istrtd(km1, l0), is1 = S.istrtd(km1, l0 + 1) - 1;
        int jj = S.icond(km1, is0);
        const double xexpt = S.exptdn(km1, jj);
        const double xrdnd = S.rdndif(km1, jj);
        const double tdnmexp = S.tdntot(km1, jj) - xexpt;
        double zexpt, zrdnd, ztdnt;
        if (S.ccon(km1, jj) == 1) {
          const double ytdnd = S.tdif(ns, km1), yrdnd = S.rdif(ns, km1);
          const double rdenom = real(1.) / (real(1.) - yrdnd * xrdnd);
          const double rdirexp = S.rdir(ns, km1) * xexpt;
          zexpt = xexpt * S.explay(ns, km1);
          zrdnd = yrdnd + xrdnd * (ytdnd * ytdnd) * rdenom;
          ztdnt = xexpt * S.tdir(ns, km1) + ytdnd * (tdnmexp + xrdnd * rdirexp) * rdenom;
        } else {
          const double ytdnd = S.tdifc(ns, km1), yrdnd = S.rdifc(ns, km1);
          const double rdenom = real(1.) / (real(1.) - yrdnd * xrdnd);
          const double rdirexp = S.rdirc(ns, km1) * xexpt;
          zexpt = xexpt * S.explayc(ns, km1);
          zrdnd = yrdnd + xrdnd * (ytdnd * ytdnd) * rdenom;
          ztdnt = xexpt * S.tdirc(ns, km1) + ytdnd * (tdnmexp + xrdnd * rdirexp) * rdenom;
        }
        for (int isn = is0; isn <= is1; ++isn) {
          jj = S.icond(km1, isn);
          S.exptdn(k, jj) = zexpt;
          S.rdndif(k, jj) = zrdnd;
          S.tdntot(k, jj) = ztdnt;
        }
      }
    }
    for (int jj = 1; jj <= nconfig; ++jj) {
      S.rupdir(pverp, jj) = albdir[ns];
      S.rupdif(pverp, jj) = albdif[ns];
    }
    for (int k = pver; k >= 0; --k) {  // RC:7078-7135
      for (int l0 = 1; l0 <= S.nuniqu(k); ++l0) {
        const int is0 = S.istrtu(k, l0), is1 = S.istrtu(k, l0 + 1) - 1;
        int jj = S.iconu(k, is0);
        const double xrupd = S.rupdif(k + 1, jj);
        const double xrups = S.rupdir(k + 1, jj);
        double zrupd, zrups;
        if (S.ccon(k, jj) == 1) {
          const double yexpt = S.explay(ns, k), yrupd = S.rdif(ns, k), ytupd = S.tdif(ns, k);
          const double rdenom = real(1.) / (real(1.) - yrupd * xrupd);
          const double tdnmexp = (S.tdir(ns, k) - yexpt);
          const double rdirexp = xrups * yexpt;
          zrupd = yrupd + xrupd * (ytupd * ytupd) * rdenom;
          zrups = S.rdir(ns, k) + ytupd * (rdirexp + xrupd * tdnmexp) * rdenom;
        } else {
          const double yexpt = S.explayc(ns, k), yrupd = S.rdifc(ns, k), ytupd = S.tdifc(ns, k);
          const double rdenom = real(1.) / (real(1.) - yrupd * xrupd);
          const double tdnmexp = (S.tdirc(ns, k) - yexpt);
          const double rdirexp = xrups * yexpt;
          zrupd = yrupd + xrupd * (ytupd * ytupd) * rdenom;
          zrups = S.rdirc(ns, k) + ytupd * (rdirexp + xrupd * tdnmexp) * rdenom;
        }
        for (int isn = is0; isn <= is1; ++isn) {
          jj = S.iconu(k, isn);
          S.rupdif(k, jj) = zrupd;
          S.rupdir(k, jj) = zrups;
        }
      }
    }
    for (int k = 0; k <= pverp; ++k) {  // RC:7149-7185
      S.fluxup(k) = real(0.0);
      S.fluxdn(k) = real(0.0);
      for (int iconfig = 1; iconfig <= nconfig; ++iconfig) {
        const double xwgt = wgtv[iconfig];
        const double xexpt = S.exptdn(k, iconfig), xtdnt = S.tdntot(k, iconfig), xrdnd = S.rdndif(k, iconfig),
                     xrupd = S.rupdif(k, iconfig), xrups = S.rupdir(k, iconfig);
        const double rdenom = real(1.) / (real(1.) - xrdnd * xrupd);
        S.fluxup(k) = S.fluxup(k) + xwgt * ((xexpt * xrups + (xtdnt - xexpt) * xrupd) * rdenom);
        S.fluxdn(k) = S.fluxdn(k) + xwgt * (xexpt + (xtdnt - xexpt + xexpt * xrups * xrdnd) * rdenom);
      }
      S.fluxup(k) = S.fluxup(k) / totwgt;
      S.fluxdn(k) = S.fluxdn(k) / totwgt;
    }
    double wexptdn = real(0.0);
    for (int iconfig = 1; iconfig <= nconfig; ++iconfig) wexptdn = wexptdn + wgtv[iconfig] * S.exptdn(pverp, iconfig);
    wexptdn = wexptdn / totwgt;
    const double solflx = solin_ * frcsol[ns - 1] * psf[ns];  // RC:7199-7229
    fsnt = fsnt + solflx * (S.fluxdn(1) - S.fluxup(1));
    fsntoa_ = fsntoa_ + solflx * (S.fluxdn(0) - S.fluxup(0));
    fsns = fsns + solflx * (S.fluxdn(pverp) - S.fluxup(pverp));
    S.fswup(0) = S.fswup(0) + solflx * S.fluxup(0);
    S.fswdn(0) = S.fswdn(0) + solflx * S.fluxdn(0);
    if (wavmid[ns] < 0.7) {
      sols = sols + wexptdn * solflx * 0.001;
      solsd = solsd + (S.fluxdn(pverp) - wexptdn) * solflx * 0.001;
    } else {
      soll = soll + wexptdn * solflx * 0.001;
      solld = solld + (S.fluxdn(pverp) - wexptdn) * solflx * 0.001;
      fsnrtoaq = fsnrtoaq + solflx * (S.fluxdn(0) - S.fluxup(0));
    }
    fsnirtoa = fsnirtoa + wgtint * solflx * (S.fluxdn(0) - S.fluxup(0));
    for (int k = 0; k <= pver; ++k) {
      const int kp1 = k + 1;
      const double flxdiv = (S.fluxdn(k) - S.fluxdn(kp1)) + (S.fluxup(kp1) - S.fluxup(k));
      S.totfld(k) = S.totfld(k) + solflx * flxdiv;
      S.fswdn(kp1) = S.fswdn(kp1) + solflx * S.fluxdn(kp1);
      S.fswup(kp1) = S.fswup(kp1) + solflx * S.fluxup(kp1);
    }
    // RC:7233-7295: clear sky
    S.exptdnc(0) = real(1.0);
    S.rdndifc(0) = real(0.0);
    S.tdntotc(0) = real(1.0);
    S.rupdirc(pverp) = albdir[ns];
    S.rupdifc(pverp) = albdif[ns];
    for (int k = 1; k <= pverp; ++k) {
      const int km1 = k - 1;
      const double xexpt = S.exptdnc(km1), xrdnd = S.rdndifc(km1);
      const double yrdnd = S.rdifc(ns, km1), ytdnd = S.tdifc(ns, km1);
      S.exptdnc(k) = xexpt * S.explayc(ns, km1);
      const double rdenom = real(1.) / (real(1.) - yrdnd * xrdnd);
      const double rdirexp = S.rdirc(ns, km1) * xexpt;
      const double tdnmexp = S.tdntotc(km1) - xexpt;
      S.tdntotc(k) = xexpt * S.tdirc(ns, km1) + ytdnd * (tdnmexp + xrdnd * rdirexp) * rdenom;
      S.rdndifc(k) = yrdnd + xrdnd * (ytdnd * ytdnd) * rdenom;
    }
    for (int k = pver; k >= 0; --k) {
      const double xrupd = S.rupdifc(k + 1);
      const double yexpt = S.explayc(ns, k), yrupd = S.rdifc(ns, k), ytupd = S.tdifc(ns, k);
      const double rdenom = real(1.) / (real(1.) - yrupd * xrupd);
      S.rupdirc(k) = S.rdirc(ns, k) + ytupd * (S.rupdirc(k + 1) * yexpt + xrupd * (S.tdirc(ns, k) - yexpt)) * rdenom;
      S.rupdifc(k) = yrupd + xrupd * (ytupd * ytupd) * rdenom;
    }
    for (int k = 0; k <= pverp; ++k) {  // RC:7270-7289 (the two loops k = 0,1 and 2,pverp: the same statements)
      const double rdenom = real(1.) / (real(1.) - S.rdndifc(k) * S.rupdifc(k));
      S.fluxup(k) = (S.exptdnc(k) * S.rupdirc(k) + (S.tdntotc(k) - S.exptdnc(k)) * S.rupdifc(k)) * rdenom;
      S.fluxdn(k) = S.exptdnc(k) + (S.tdntotc(k) - S.exptdnc(k) + S.exptdnc(k) * S.rupdirc(k) * S.rdndifc(k)) * rdenom;
      S.fswupc(k) = S.fswupc(k) + solflx * S.fluxup(k);
      S.fswdnc(k) = S.fswdnc(k) + solflx * S.fluxdn(k);
    }
    fsntc = fsntc + solflx * (S.fluxdn(1) - S.fluxup(1));
    fsntoac_ = fsntoac_ + solflx * (S.fluxdn(0) - S.fluxup(0));
    fsnsc = fsnsc + solflx * (S.fluxdn(pverp) - S.fluxup(pverp));
    fsdsc = fsdsc + solflx * (S.fluxdn(pverp));
    fsnrtoac = fsnrtoac + wgtint * solflx * (S.fluxdn(0) - S.fluxup(0));
  }
  for (int k = 1; k <= pver; ++k) qrs(k) = -real(1.E-4) * gravit * S.totfld(k) / (pint(k) - pint(k + 1));  // RC:7307-7309
  for (int k = 1; k <= pverp; ++k) {
    fsup(k) = S.fswup(k);
    fsupc(k) = S.fswupc(k);
    fsdn(k) = S.fswdn(k);
    fsdnc(k) = S.fswdnc(k);
  }
  fsds = S.fswdn(pverp);
  (void)fsnirtoa;
  (void)fsnrtoac;
  (void)fsnrtoaq;
  (void)fsnsc;
  (void)fsdsc;
  (void)fsntc;
}

}  // namespace cppmpas::phys::cam
