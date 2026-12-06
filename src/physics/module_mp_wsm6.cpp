// SPDX-License-Identifier: GPL-3.0-or-later
// See module_mp_wsm6.hpp. MW = physics/physics_wrf/module_mp_wsm6.F, DRV = physics/mpas_atmphys_driver_microphysics.F.
#include "physics/module_mp_wsm6.hpp"

#include <cmath>

#include "core/backend.hpp"
#include "core/column_work.hpp"

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::phys::module_mp_wsm6 {

phys::wsm6::Wsm6Params<real> mpas_wsm6_params() {
  namespace c = physics_constants;
  phys::wsm6::Wsm6Params<real> w;
  w.init(c::rho_a, c::rho_r, c::rho_s, c::cliq, c::cpv, 0);  // DRV:305-307, hail_opt = 0 (DRV:91)
  // DRV:439-460: the arguments of mp_wsm6_run (MW:148-154)
  w.g = c::gravity;
  w.cpd = c::cp;
  w.cpv = c::cpv;
  w.rd = c::R_d;
  w.rv = c::R_v;
  w.t0c = c::svpt0;
  w.ep1 = c::ep_1;
  w.ep2 = c::ep_2;
  w.qmin = c::epsilon;
  w.xls = c::xls;
  w.xlv0 = c::xlv;
  w.xlf0 = c::xlf;
  w.den0 = c::rho_a;
  w.denr = c::rho_w;
  w.cliq = c::cliq;
  w.cice = c::cice;
  w.psat = c::psat;
  return w;
}

namespace {

// mp_wsm6_effectRad_run (MMM-physics a4baf7f mp_wsm6_effectRad.F90:59-193; MW:212-224 pass t_hv = th*pii, the
// updated qc_hv / qi_hv / qs_hv, den_hv, qmin = epsilon, t0c = svpt0, re_q*_bg and re_q*_max of
// mpas_atmphys_constants.F:78-84) for one cell. CPPWRF b60770c2 src/phys/mp_wsm6/wsm6.hpp:2484-2523
// (Wsm6EffRadKernel), with CPPWRF_STD_MIN / CPPWRF_STD_MAX as sel_min / sel_max (core/minmax.hpp) and the cell's
// values as arguments (SHARED_WITH_CPPWRF.md). The flags has_qc / has_qi / has_qs (:127-147) only skip the loops
// over the cells whose test (:152, 162, 172) fails anyway, so each cell's own test gives the same values. Reference
// object (__mp_wsm6_effectrad_MOD_mp_wsm6_effectrad_run): one scalar pow (lamdac, :153), one scalar exp
// (n0sfac, :174), four sqrtsd, no FMA, no vector libm call.
CPPMPAS_HD inline void effect_rad_cell(const phys::wsm6::Wsm6Params<real>& p, real t, real qc, real qi, real qs,
                                       real rho, real& re_qc, real& re_qi, real& re_qs) {
  namespace c = physics_constants;
  const real R1 = real(1.e-12), R2 = real(1.e-6), obmr = real(1.0) / real(3.0), nc0 = real(3.e8);  // :106-111 (bm_r = 3.0)
  real rc = c::re_qc_bg, ri = c::re_qi_bg, rs = c::re_qs_bg;           // :117-124
  const real rqc = sel_max(R1, qc * rho);                              // :134
  const real rqi = sel_max(R1, qi * rho);                              // :137
  real temp = rho * sel_max(qi, p.qmin);                               // :138-141
  temp = std::sqrt(std::sqrt(temp * temp * temp));
  const real ni = sel_min(sel_max(real(5.38e7) * temp, real(1.e3)), real(1.e6));
  const real rni = sel_max(R2, ni * rho);
  const real rqs = sel_max(R1, qs * rho);  // :144
  if (rqc > R1) {                          // :149-157
    const real lamdac = libm::pow(p.pidnc * nc0 / rqc, obmr);
    rc = sel_max(real(2.51E-6), sel_min(real(1.5) * (real(1.0) / lamdac), c::re_qc_max));
  }
  if (rqi > R1 && rni > R2) {  // :159-167
    const real diai = real(11.9) * std::sqrt(rqi / ni);
    ri = sel_max(real(10.01E-6), sel_min(real(0.75) * real(0.163) * diai, c::re_qi_max));
  }
  if (rqs > R1) {  // :169-179
    const real supcol = p.t0c - t;
    const real n0sfac = sel_max(sel_min(libm::exp(p.alpha * supcol), p.n0smax / p.n0s), real(1.));
    const real lamdas = std::sqrt(std::sqrt(p.pidn0s * n0sfac / rqs));
    rs = sel_max(real(25.E-6), sel_min(real(0.5) * (real(1.) / lamdas), c::re_qs_max));
  }
  re_qc = sel_max(c::re_qc_bg, sel_min(rc, c::re_qc_max));  // :181-188
  re_qi = sel_max(c::re_qi_bg, sel_min(ri, c::re_qi_max));
  re_qs = sel_max(c::re_qs_bg, sel_min(rs, c::re_qs_max));
}

// the column arrays of the wsm6 kernel below (th .. delz): 11 of kMaxLevels; with mp_wsm6_run's, the bytes of a
// column in the column work buffer (InBuffer)
constexpr std::size_t kWsm6Bytes = 11 * column_bytes<real>(phys::wsm6::kMaxLevels) +
                                   phys::wsm6::Wsm6Params<real>::kRunBytes<phys::wsm6::kMaxLevels>;

// one thread per column i: the columns of mp_wsm6_run are independent; the column arrays are the thread's own
// (InBuffer = false) or the column's bytes in the column work buffer (core/column_work.hpp column_store_for)
template <bool InBuffer>
void wsm6_columns(const phys::wsm6::Wsm6Params<real>& pk, real delt, bool do_microp_re, int its, int ite, int nz,
                  const Wsm6Columns& a) {
  column_store_for<InBuffer>(its, ite, kWsm6Bytes, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
    CPPMPAS_COLUMN_SLOTS(work, i)
    const phys::wsm6::Wsm6Params<real>& params = pk;
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, th, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, q, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, qc, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, qr, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, qi, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, qs, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, qg, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, den, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, pii, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, p, phys::wsm6::kMaxLevels)
    CPPMPAS_COLUMN_ARRAY_IN(InBuffer, real, delz, phys::wsm6::kMaxLevels)
    auto at = [&](int ii, int k) { return static_cast<std::size_t>(k - 1) * a.ldi + (ii - 1); };
    // MW:114-145: the inputs of column i (t_hv = th*pii is formed inside the kernel, operator() of mp_wsm6.hpp)
    for (int k = 1; k <= nz; ++k) {
      th[k - 1] = a.th[at(i, k)];
      q[k - 1] = a.q[at(i, k)];
      qc[k - 1] = a.qc[at(i, k)];
      qr[k - 1] = a.qr[at(i, k)];
      qi[k - 1] = a.qi[at(i, k)];
      qs[k - 1] = a.qs[at(i, k)];
      qg[k - 1] = a.qg[at(i, k)];
      den[k - 1] = a.den[at(i, k)];
      pii[k - 1] = a.pii[at(i, k)];
      p[k - 1] = a.p[at(i, k)];
      delz[k - 1] = a.delz[at(i, k)];
    }
    real rain = a.rain[i - 1], snow = a.snow[i - 1], graupel = a.graupel[i - 1];
    real rainncv = 0, snowncv = 0, graupelncv = 0, sr = 0;
    // MW:148-158: mp_wsm6_run over its..ite; column i is iteration i - its of the vectorised i loops
    params.operator()<phys::wsm6::kMaxLevels, InBuffer>(
        nz, delt, th, q, qc, qr, qi, qs, qg, den, pii, p, delz, rain, rainncv, snow, snowncv, graupel, graupelncv, sr,
        i - its, ite - its + 1, cppmpas_cw_);
    // MW:160-188 (th = t_hv/pii in the kernel)
    a.rain[i - 1] = rain;
    a.rainncv[i - 1] = rainncv;
    a.sr[i - 1] = sr;
    for (int k = 1; k <= nz; ++k) {
      a.th[at(i, k)] = th[k - 1];
      a.q[at(i, k)] = q[k - 1];
      a.qc[at(i, k)] = qc[k - 1];
      a.qi[at(i, k)] = qi[k - 1];
      a.qr[at(i, k)] = qr[k - 1];
      a.qs[at(i, k)] = qs[k - 1];
      a.qg[at(i, k)] = qg[k - 1];
    }
    a.snow[i - 1] = snow;
    a.snowncv[i - 1] = snowncv;
    a.graupel[i - 1] = graupel;
    a.graupelncv[i - 1] = graupelncv;
    // MW:208-231: mp_wsm6_effectRad_run, which returns at once with do_microp_re = .false.
    // (mp_wsm6_effectRad.F90:115); t_hv = th*pii of the updated th, qc_hv / qi_hv / qs_hv the updated column,
    // den_hv = den; re_qc_hv .. (the copies of re_cloud ..) are all overwritten with the background values first
    if (do_microp_re) {
      for (int k = 1; k <= nz; ++k) {
        real re_qc, re_qi, re_qs;
        effect_rad_cell(params, th[k - 1] * pii[k - 1], qc[k - 1], qi[k - 1], qs[k - 1], den[k - 1], re_qc, re_qi,
                        re_qs);
        a.re_cloud[at(i, k)] = re_qc;
        a.re_ice[at(i, k)] = re_qi;
        a.re_snow[at(i, k)] = re_qs;
      }
    }
  });
}

}  // namespace

void wsm6(const phys::wsm6::Wsm6Params<real>& params, real delt, int has_reqc, int has_reqi, int has_reqs, int its, int ite,
          int kts, int kte, const Wsm6Columns& a) {
  if (kts != 1) throw Error("wsm6: kts /= 1");
  if (kte > phys::wsm6::kMaxLevels) throw Error("wsm6: more than 128 levels");
  const bool do_microp_re = has_reqc == 1 && has_reqi == 1 && has_reqs == 1;  // MW:209-210
  if (do_microp_re && (a.re_cloud == nullptr || a.re_ice == nullptr || a.re_snow == nullptr))
    throw Error("wsm6: do_microp_re without the re_cloud / re_ice / re_snow arrays");
  const int nz = kte;
  const phys::wsm6::Wsm6Params<real> pk = params;  // the kernel's copy (trivially copyable)
  if (column_store_in_buffer())
    wsm6_columns<true>(pk, delt, do_microp_re, its, ite, nz, a);
  else
    wsm6_columns<false>(pk, delt, do_microp_re, its, ite, nz, a);
}

}  // namespace cppmpas::phys::module_mp_wsm6
