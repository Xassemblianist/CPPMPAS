// SPDX-License-Identifier: GPL-3.0-or-later
// driver_microphysics for config_microp_scheme = 'mp_thompson' and 'mp_thompson_aerosols' (m.aero: nc, nifa, nwfa,
// nifa2d / nwfa2d and their tendencies, mp_gt_driver's aerosol copies and surface emissions; DRV:411-435,
// PI:732-755, 801-813, 1031-1054, 1116-1127, MT:1168-1182, 1209-1221) (see mpas_atmphys_microphysics.hpp). MPAS v8.4.2:
// DRV = physics/mpas_atmphys_driver_microphysics.F, PI = physics/mpas_atmphys_interface.F, MT =
// physics/physics_wrf/module_mp_thompson.F, IM = physics/mpas_atmphys_init_microphysics.F. Statement by statement.
//
// Every loop over the cells is a kernel (core/backend.hpp parallel_for, one thread per cell i with the k loops of MPAS
// inside it, in MPAS's order; the (i, k) statements of these loops are independent, so the loop order MPAS writes,
// k outside i, gives the same values). The column scheme (physics/mp_thompson.hpp) is CPPMPAS_HD. The driver's
// work arrays are WorkArrays and the ThompsonView a KernelCopy (managed memory in the CUDA build), and the tables it
// points to are FStorage (physics/mp_thompson_init.hpp), as for WSM6.
//
// Reference object code: driver_microphysics, precip_from/to_mpas and microphysics_from/to_mpas as for WSM6
// (mpas_atmphys_microphysics.cpp); mp_gt_driver (__module_mp_thompson_MOD_mp_gt_driver: no libm call, no FMA;
// its 22 comisd / 6 divsd / 18 addsd ... are the copies, rho, nc1d = Nt_c/rho, the precipitation sums and th = t1d/pii;
// the standalone build differs from the reference only in the mpas_log_write call set-up, same arithmetic counts).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/par.hpp"
#include "physics/mp_thompson.hpp"
#include "physics/mpas_atmphys_constants.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/mpas_atmphys_microphysics.hpp"

namespace cppmpas::phys {

namespace {
CPPMPAS_HD inline real fmax0(real x) { return sel_gt(x, real(0.0)); }  // max(0._RKIND, x)
}  // namespace

void microp_timestep(const std::string& microp_scheme, real dt_dyn, real& dt_microp, int& n_microp) {
  dt_microp = dt_dyn;  // mpas_atmphys_manager.F:686-694
  n_microp = 1;
  if (microp_scheme == "mp_thompson" || microp_scheme == "mp_thompson_aerosols") {
    dt_microp = real(90.);
    n_microp = static_cast<int>(std::lround(dt_dyn / dt_microp));  // nint
    n_microp = n_microp > 1 ? n_microp : 1;
    dt_microp = dt_dyn / n_microp;
    if (dt_dyn <= dt_microp) dt_microp = dt_dyn;
  }
}

void init_thompson_clouddroplets_forMPAS(int nCellsSolve, FView<const int> landmask, FView<real> nt_c,
                                         FView<real> mu_c) {
  parallel_for(1, nCellsSolve, [=] CPPMPAS_LAMBDA(int iCell) {  // IM:76-83
    if (landmask(iCell) == 1) {
      nt_c(iCell) = real(300.e6);
    } else if (landmask(iCell) == 0) {
      nt_c(iCell) = real(100.e6);
    }
    const real a = real(1000.e6) / nt_c(iCell) + real(2.);
    mu_c(iCell) = CPPMPAS_LT32(real(15.), a) ? real(15.) : a;  // MIN(15., (1000.e6/nt_c(iCell) + 2.))
  });
}

void aerosol_emission_profile_ratio(int nCellsSolve, FView<const real> zgrid, FView<const real> zz,
                                    FView<const real> areaCell, FView<const real> rho_zz, FView<const real> nwfa2d,
                                    double& ratio_min, double& ratio_max) {
  using thompson::naCCN0;
  using thompson::naCCN1;
  // the cold start's nwfa(1) in the build's real, statement by statement as init_thompson_aerosols_forMPAS computes it
  // (IM:166, 184-193: hgt, h_01, niCCN3, the scalar exp of level 2's argument): h_01 jumps at hgt(1) = 2500 m, so
  // hgt(1) is rounded as MPAS rounds it (in MPAS single a float sum can reach 2500 where the double sum stays below)
  const real c = -real(1.0) * libm::log(naCCN1 / naCCN0);
  double mn = 1e300, mx = -1e300;
  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
    const real h1 = real(0.5) * (zgrid(1, iCell) + zgrid(2, iCell));
    const real h2 = real(0.5) * (zgrid(2, iCell) + zgrid(3, iCell));
    real h_01;
    if (h1 <= real(1000.0)) {
      h_01 = real(0.8);
    } else if (h1 >= real(2500.0)) {
      h_01 = real(0.01);
    } else {
      h_01 = real(0.8) * libm::cos(h1 * real(0.001) - real(1.0));
    }
    const real ni3 = c / h_01;
    const real nwfa1 = naCCN1 + naCCN0 * libm::exp(-((h2 - h1) / real(1000.)) * ni3);
    // the airmass of IM:241-242 with the checkpoint's rho_zz in place of the cold start's
    const double airmass = double(rho_zz(1, iCell)) * double(zz(1, iCell)) *
                           (double(zgrid(2, iCell)) - double(zgrid(1, iCell))) * double(areaCell(iCell));
    const double r = double(nwfa2d(iCell)) / (double(nwfa1) * 0.000196 * airmass * 0.5e-10);
    if (!(r == r)) {  // a NaN (nwfa2d NaN, a zero airmass over a zero nwfa2d): outside every bound
      mn = -1e300;
      mx = 1e300;
    }
    mn = std::min(mn, r);
    mx = std::max(mx, r);
  }
  ratio_min = par::comm().min_real(mn);
  ratio_max = par::comm().max_real(mx);
}

bool init_thompson_aerosols_forMPAS(int nCellsSolve, int nVertLevels, FView<const real> zgrid, FView<const real> zz,
                                    FView<const real> areaCell, FView<const real> rho_zz, FView<real> scalars,
                                    int index_nifa, int index_nwfa, FView<real> nwfa2d, FView<real> nifa2d,
                                    std::vector<std::string>& log) {
  using thompson::naCCN0;
  using thompson::naCCN1;
  using thompson::naIN0;
  using thompson::naIN1;
  if (index_nifa <= 0 || index_nwfa <= 0) throw Error("init_thompson_aerosols_forMPAS: nifa or nwfa is not a scalar");
  if (nVertLevels < 2) throw Error("init_thompson_aerosols_forMPAS: nVertLevels < 2");
  std::vector<real> hgt(std::size_t(nVertLevels) * nCellsSolve);  // IM:162-167
  auto H = [&](int k, int iCell) -> real& { return hgt[std::size_t(iCell - 1) * nVertLevels + (k - 1)]; };
  for (int iCell = 1; iCell <= nCellsSolve; ++iCell)
    for (int k = 1; k <= nVertLevels; ++k) H(k, iCell) = real(0.5) * (zgrid(k, iCell) + zgrid(k + 1, iCell));
  // one aerosol: IM:169-199 (nwfa) or IM:200-230 (nifa)
  bool kept = false;
  auto profile = [&](int index, real na0, real na1, const char* name, const char* what) {
    real mn = scalars(index, 1, 1), mx = mn;  // minval / maxval of (1:nVertLevels, 1:nCellsSolve)
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell)
      for (int k = 1; k <= nVertLevels; ++k) {
        const real x = scalars(index, k, iCell);
        if (x < mn) mn = x;
        if (x > mx) mx = x;
      }
    // the minimum and maximum over the ranks of each rank's own (mpas_dmpar_min_real / mpas_dmpar_max_real, IM:176-177,
    // 207-208): every rank takes the same branch below
    mn = par::comm().min_real(mn);
    mx = par::comm().max_real(mx);
    log.push_back(std::string("--- global_") + name + "_min = " + std::to_string(mn));
    log.push_back(std::string("--- global_") + name + "_max = " + std::to_string(mx));
    if (!(mn == real(0.) && mx == real(0.))) {
      log.push_back(std::string("--- initialize ") + name + " using the climatological GOCART data.");
      kept = true;
      return;
    }
    log.push_back(std::string("--- initialize ") + name + " using an exponential distribution of " + what +
                  " as a function of height.");
    // -1.0*ALOG(na1/na0), folded by gfortran (the object's constant; the same as the double log here)
    const real c = -real(1.0) * libm::log(na1 / na0);
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      real h_01;
      if (H(1, iCell) <= real(1000.0)) {
        h_01 = real(0.8);
      } else if (H(1, iCell) >= real(2500.0)) {
        h_01 = real(0.01);
      } else {
        h_01 = real(0.8) * libm::cos(H(1, iCell) * real(0.001) - real(1.0));
      }
      const real ni3 = c / h_01;
      // level 1 with hgt(2) (as MPAS writes it) and level 2: the scalar exp
      const real e12 = libm::exp(-((H(2, iCell) - H(1, iCell)) / real(1000.)) * ni3);
      scalars(index, 1, iCell) = na1 + na0 * e12;
      scalars(index, 2, iCell) = na1 + na0 * e12;
      // k = 3 .. nVertLevels: _ZGVbN2v_exp pairs from k = 3, the odd last scalar; in MPAS single one _ZGVbN4v_expf
      // per four levels from k = 3 and expf@plt for the n mod 4 last (objdump of the mpas-8.4.2-single asset's
      // init_thompson_aerosols_formpas: libm::mvec_lane)
      const int n = nVertLevels - 2;
      for (int k = 3; k <= nVertLevels; ++k) {
        const int i = k - 3;
#if defined(CPPMPAS_SINGLE_PRECISION)
        const bool lane = libm::mvec_lane(i, n);
#else
        const bool lane = n > 1 && !((n & 1) && i == n - 1);
#endif
        const real x = -((H(k, iCell) - H(1, iCell)) / real(1000.)) * ni3;
        scalars(index, k, iCell) = na1 + na0 * (lane ? libm::mvec_exp(x) : libm::exp(x));
      }
    }
  };
  profile(index_nwfa, naCCN0, naCCN1, "nwfa", "CCN");
  profile(index_nifa, naIN0, naIN1, "nifa", "IN");
  const int k = 1;  // IM:239-247
  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
    real airmass = rho_zz(k, iCell) * zz(k, iCell);
    airmass = airmass * (zgrid(k + 1, iCell) - zgrid(k, iCell)) * areaCell(iCell);
    nwfa2d(iCell) = scalars(index_nwfa, k, iCell) * real(0.000196) * airmass * real(0.5e-10);
    nifa2d(iCell) = real(0.);
  }
  return kept;
}

void driver_microphysics_thompson(const thompson::ThompsonView& tv, MicrophysicsPools& mp, int its, int ite) {
  using namespace physics_constants;
  MicrophysicsPools m = mp;  // the kernels capture the pool views by value
  if (m.l_acrain && !m.i_rainnc.p) throw Error("driver_microphysics: l_acrain without i_rainnc");
  if (its != 1) throw Error("driver_microphysics: its /= 1");
  // an inactive constituent has MPAS's index -1 (scalar_index)
  if (m.index_qv <= 0 || m.index_qc <= 0 || m.index_qr <= 0 || m.index_qi <= 0 || m.index_qs <= 0 ||
      m.index_qg <= 0 || m.index_ni <= 0 || m.index_nr <= 0)
    throw Error("driver_microphysics: mp_thompson needs qv, qc, qr, qi, qs, qg, ni and nr");
  const bool aero = m.aero;
  if (aero && (m.index_nc <= 0 || m.index_nifa <= 0 || m.index_nwfa <= 0 || tv.tnccn_act == nullptr ||
               tv.tnc_wev == nullptr))
    throw Error("driver_microphysics: mp_thompson_aerosols needs nc, nifa, nwfa and table_ccnAct's table");
  const int kts = 1, kte = m.nVertLevels;
  if (kte < 3 || kte > thompson::kMaxLevels) throw Error("mp_thompson: nVertLevels outside 3..128");
  if (m.mp_top_level < 1 || m.mp_top_level > kte) throw Error("driver_microphysics: mp_top_level outside 1..nVertLevels");
  if (m.n_microp < 1) throw Error("driver_microphysics: n_microp < 1");

  // allocate_microphysics (DRV:98-176): (ims:ime, kms:kme, jms:jme), ims = its = 1, ime = ite, kme = kte + 1
  const int ldi = ite;
  const std::size_t n3 = static_cast<std::size_t>(ldi) * (kte + 1);
  WorkArray rho_a(n3), th_a(n3), pi_a(n3), pres_a(n3), z_a(n3), dz_a(n3), w_a(n3), qv_a(n3), qc_a(n3),
      qr_a(n3), qi_a(n3), qs_a(n3), qg_a(n3), ni_a(n3), nr_a(n3), rainprod_a(n3), evapprod_a(n3), recloud_a(n3),
      reice_a(n3), resnow_a(n3);
  WorkArray rainnc_a(ldi), rainncv_a(ldi), sr_a(ldi), snownc_a(ldi), snowncv_a(ldi), graupelnc_a(ldi),
      graupelncv_a(ldi), ntc_a(ldi), muc_a(ldi);
  // mp_thompson_aerosols (PI:132-135, 207-210 and allocate_microphysics): nc_p, nifa_p, nwfa_p, nifa2d_p, nwfa2d_p
  WorkArray nc_a(aero ? n3 : 0), nifa_a(aero ? n3 : 0), nwfa_a(aero ? n3 : 0), nifa2d_a(aero ? ldi : 0),
      nwfa2d_a(aero ? ldi : 0);
  real *nc_p = nc_a.data(), *nifa_p = nifa_a.data(), *nwfa_p = nwfa_a.data(), *nifa2d_p = nifa2d_a.data(),
       *nwfa2d_p = nwfa2d_a.data();
  real *rho_p = rho_a.data(), *th_p = th_a.data(), *pi_p = pi_a.data(), *pres_p = pres_a.data(), *z_p = z_a.data(),
       *dz_p = dz_a.data(), *w_p = w_a.data(), *qv_p = qv_a.data(), *qc_p = qc_a.data(), *qr_p = qr_a.data(),
       *qi_p = qi_a.data(), *qs_p = qs_a.data(), *qg_p = qg_a.data(), *ni_p = ni_a.data(), *nr_p = nr_a.data(),
       *rainprod_p = rainprod_a.data(), *evapprod_p = evapprod_a.data(), *recloud_p = recloud_a.data(),
       *reice_p = reice_a.data(), *resnow_p = resnow_a.data();
  real *rainnc_p = rainnc_a.data(), *rainncv_p = rainncv_a.data(), *sr_p = sr_a.data(), *snownc_p = snownc_a.data(),
       *snowncv_p = snowncv_a.data(), *graupelnc_p = graupelnc_a.data(), *graupelncv_p = graupelncv_a.data(),
       *ntc_p = ntc_a.data(), *muc_p = muc_a.data();
  KernelCopy<thompson::ThompsonView> tv_k;
  const thompson::ThompsonView* T = kernel_ptr(tv, tv_k);
#define P(a, i, k) (a)[static_cast<std::size_t>((k) - 1) * ldi + ((i) - 1)]
#define qv(k, i) m.scalars(m.index_qv, k, i)
#define qc(k, i) m.scalars(m.index_qc, k, i)
#define qr(k, i) m.scalars(m.index_qr, k, i)
#define qi(k, i) m.scalars(m.index_qi, k, i)
#define qs(k, i) m.scalars(m.index_qs, k, i)
#define qg(k, i) m.scalars(m.index_qg, k, i)
#define ni(k, i) m.scalars(m.index_ni, k, i)
#define nr(k, i) m.scalars(m.index_nr, k, i)
#define nc(k, i) m.scalars(m.index_nc, k, i)
#define nifa(k, i) m.scalars(m.index_nifa, k, i)
#define nwfa(k, i) m.scalars(m.index_nwfa, k, i)

  // precip_from_MPAS (DRV:530-562)
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
    rainncv_p[i - 1] = real(0.);
    rainnc_p[i - 1] = real(0.);
    m.rainncv(i) = real(0.);
    snowncv_p[i - 1] = real(0.);  // mp_thompson
    graupelncv_p[i - 1] = real(0.);
    snownc_p[i - 1] = real(0.);
    graupelnc_p[i - 1] = real(0.);
    sr_p[i - 1] = real(0.);
    m.snowncv(i) = real(0.);
    m.graupelncv(i) = real(0.);
    m.sr(i) = real(0.);
  });

  // microphysics_from_MPAS (PI:598-823)
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
    for (int k = kts; k <= kte; ++k) {  // PI:656-675
      P(qv_p, i, k) = qv(k, i);
      P(qc_p, i, k) = qc(k, i);
      P(qr_p, i, k) = qr(k, i);
      P(rho_p, i, k) = m.zz(k, i) * m.rho_zz(k, i);
      P(th_p, i, k) = m.theta_m(k, i) / (real(1.) + R_v / R_d * fmax0(P(qv_p, i, k)));
      P(pi_p, i, k) = m.exner(k, i);
      P(pres_p, i, k) = m.pressure_base(k, i) + m.pressure_p(k, i);
      P(z_p, i, k) = m.zgrid(k, i);
      P(dz_p, i, k) = m.zgrid(k + 1, i) - m.zgrid(k, i);
      P(w_p, i, k) = m.w(k, i);
    }
    for (int k = kts; k <= kte; ++k) {  // PI:693-708
      P(qi_p, i, k) = qi(k, i);
      P(qs_p, i, k) = qs(k, i);
      P(qg_p, i, k) = qg(k, i);
      P(rainprod_p, i, k) = m.rainprod(k, i);
      P(evapprod_p, i, k) = m.evapprod(k, i);
      P(recloud_p, i, k) = m.re_cloud(k, i);
      P(reice_p, i, k) = m.re_ice(k, i);
      P(resnow_p, i, k) = m.re_snow(k, i);
    }
    muc_p[i - 1] = m.mu_c(i);  // PI:710-729
    ntc_p[i - 1] = m.nt_c(i);
    for (int k = kts; k <= kte; ++k) {
      P(ni_p, i, k) = ni(k, i);
      P(nr_p, i, k) = nr(k, i);
    }
    if (aero) {  // PI:732-755
      nifa2d_p[i - 1] = m.nifa2d(i);
      nwfa2d_p[i - 1] = m.nwfa2d(i);
      for (int k = kts; k <= kte; ++k) {
        P(nc_p, i, k) = nc(k, i);
        P(nifa_p, i, k) = nifa(k, i);
        P(nwfa_p, i, k) = nwfa(k, i);
      }
    }
    for (int k = kts; k <= kte; ++k) {  // PI:776-786
      m.rthmpten(k, i) = m.theta_m(k, i) / (real(1.) + R_v / R_d * fmax0(qv(k, i)));
      m.rqvmpten(k, i) = qv(k, i);
      m.rqcmpten(k, i) = qc(k, i);
      m.rqrmpten(k, i) = qr(k, i);
      m.rqimpten(k, i) = qi(k, i);
      m.rqsmpten(k, i) = qs(k, i);
      m.rqgmpten(k, i) = qg(k, i);
    }
    for (int k = kts; k <= kte; ++k) {  // PI:792-797
      m.rnimpten(k, i) = ni(k, i);
      m.rnrmpten(k, i) = nr(k, i);
    }
    if (aero)
      for (int k = kts; k <= kte; ++k) {  // PI:801-813
        m.rncmpten(k, i) = nc(k, i);
        m.rnifampten(k, i) = nifa(k, i);
        m.rnwfampten(k, i) = nwfa(k, i);
      }
  });

  // DRV:378-398: n_microp calls of mp_gt_driver (MT:1001-1387) with dt_in = dt_microp
  const real dt_microp = m.dt_microp;
  const bool effect_rad = m.has_reqc != 0 && m.has_reqi != 0 && m.has_reqs != 0;  // MT:1353
  for (int istep = 1; istep <= m.n_microp; ++istep) {
    column_for_levels(its, ite, thompson::kWorkRows, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
      CPPMPAS_COLUMN_SLOTS(work, i)
      constexpr int NK = thompson::kMaxLevels + 2;
      CPPMPAS_COLUMN_LEVELS(real, qv1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qc1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qi1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qr1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qs1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qg1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, ni1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, nr1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, nc1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, nwfa1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, nifa1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, t1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, p1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, w1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, dz1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, rho, NK)
      CPPMPAS_COLUMN_LEVELS(real, rainprod1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, evapprod1d, NK)
      real pptrain = real(0.), pptsnow = real(0.), pptgraul = real(0.), pptice = real(0.);  // MT:1133-1143
      rainncv_p[i - 1] = real(0.);
      snowncv_p[i - 1] = real(0.);
      graupelncv_p[i - 1] = real(0.);
      sr_p[i - 1] = real(0.);
      const real Nt_c = ntc_p[i - 1];  // MT:1144-1147 (mu_c is not read by mp_thompson)
      for (int k = kts; k <= kte; ++k) {
        rainprod1d[k] = real(0.);
        evapprod1d[k] = real(0.);
      }
      for (int k = kts; k <= kte; ++k) {  // MT:1153-1167
        t1d[k] = P(th_p, i, k) * P(pi_p, i, k);
        p1d[k] = P(pres_p, i, k);
        w1d[k] = P(w_p, i, k);
        dz1d[k] = P(dz_p, i, k);
        qv1d[k] = P(qv_p, i, k);
        qc1d[k] = P(qc_p, i, k);
        qi1d[k] = P(qi_p, i, k);
        qr1d[k] = P(qr_p, i, k);
        qs1d[k] = P(qs_p, i, k);
        qg1d[k] = P(qg_p, i, k);
        ni1d[k] = P(ni_p, i, k);
        nr1d[k] = P(nr_p, i, k);
        rho[k] = real(0.622) * p1d[k] / (thompson::R * t1d[k] * (qv1d[k] + real(0.622)));
      }
      if (aero) {  // MT:1168-1174
        for (int k = kts; k <= kte; ++k) {
          nc1d[k] = P(nc_p, i, k);
          nwfa1d[k] = P(nwfa_p, i, k);
          nifa1d[k] = P(nifa_p, i, k);
        }
      } else {  // MT:1175-1182
        for (int k = kts; k <= kte; ++k) {
          nc1d[k] = Nt_c / rho[k];
          nwfa1d[k] = real(11.1E6) / rho[k];
          nifa1d[k] = thompson::naIN1 * real(0.01) / rho[k];
        }
      }

      thompson::mp_thompson(*T, Nt_c, aero, qv1d, qc1d, qi1d, qr1d, qs1d, qg1d, ni1d, nr1d, nc1d, nwfa1d, nifa1d, t1d,
                            p1d, w1d, dz1d, pptrain, pptsnow, pptgraul, pptice, rainprod1d, evapprod1d, kts, kte,
                            dt_microp, cppmpas_cw_);

      rainncv_p[i - 1] = pptrain + pptsnow + pptgraul + pptice;  // MT:1192-1206
      rainnc_p[i - 1] = rainnc_p[i - 1] + pptrain + pptsnow + pptgraul + pptice;
      snowncv_p[i - 1] = pptsnow + pptice;
      snownc_p[i - 1] = snownc_p[i - 1] + pptsnow + pptice;
      graupelncv_p[i - 1] = pptgraul;
      graupelnc_p[i - 1] = graupelnc_p[i - 1] + pptgraul;
      sr_p[i - 1] = (pptsnow + pptgraul + pptice) / (rainncv_p[i - 1] + real(1.e-12));

      if (aero) {  // MT:1209-1221: the surface emissions (number tendencies) of every sub-step, then the copies back
        nwfa1d[kts] = nwfa1d[kts] + nwfa2d_p[i - 1] * dt_microp;
        nifa1d[kts] = nifa1d[kts] + nifa2d_p[i - 1] * dt_microp;
        for (int k = kts; k <= kte; ++k) {
          P(nc_p, i, k) = nc1d[k];
          P(nwfa_p, i, k) = nwfa1d[k];
          P(nifa_p, i, k) = nifa1d[k];
        }
      }

      for (int k = kts; k <= kte; ++k) {  // MT:1226-1353 (the max / min trackers and the log messages are output only)
        P(qv_p, i, k) = qv1d[k];
        P(qc_p, i, k) = qc1d[k];
        P(qi_p, i, k) = qi1d[k];
        P(qr_p, i, k) = qr1d[k];
        P(qs_p, i, k) = qs1d[k];
        P(qg_p, i, k) = qg1d[k];
        P(ni_p, i, k) = ni1d[k];
        P(nr_p, i, k) = nr1d[k];
        P(th_p, i, k) = t1d[k] / P(pi_p, i, k);
        P(rainprod_p, i, k) = rainprod1d[k];
        P(evapprod_p, i, k) = evapprod1d[k];
        if (qv1d[k] < real(0.0)) {  // MT:1325-1333
          if (k < kte - 2 && k > kts + 1) {
            const real a = real(0.5) * (P(qv_p, i, k - 1) + P(qv_p, i, k + 1));
            P(qv_p, i, k) = CPPMPAS_GT32(real(1.E-7), a) ? real(1.E-7) : a;  // MAX(1.E-7, ...)
          } else {
            P(qv_p, i, k) = real(1.E-7);
          }
        }
      }
      if (effect_rad) {  // MT:1353-1366: the radii of every substep, from the column mp_thompson left
        thompson::calc_effectRad(*T, Nt_c, aero, t1d, p1d, qv1d, qc1d, nc1d, qi1d, ni1d, qs1d, kts, kte,
                                 [&](int k, real re_qc1d, real re_qi1d, real re_qs1d) {
                                   P(recloud_p, i, k) = thompson::detail::c_max(real(2.49E-6), thompson::detail::c_min(re_qc1d, real(50.E-6)));
                                   P(reice_p, i, k) = thompson::detail::c_max(real(4.99E-6), thompson::detail::c_min(re_qi1d, real(125.E-6)));
                                   P(resnow_p, i, k) = thompson::detail::c_max(real(9.99E-6), thompson::detail::c_min(re_qs1d, real(999.E-6)));
                                 });
      }
    });
  }

  if (m.l_diags) {  // DRV:467-482
    // compute_radar_reflectivity, mp_thompson (DRV:738-791)
    column_for_levels(its, ite, thompson::kWorkRows, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
      CPPMPAS_COLUMN_SLOTS(work, i)
      constexpr int NK = thompson::kMaxLevels + 2;
      CPPMPAS_COLUMN_LEVELS(real, p1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, t1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qv1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qc1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qr1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qs1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, qg1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, nr1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, dBZ1d, NK)
      CPPMPAS_COLUMN_LEVELS(real, zp, NK)
      for (int k = kts; k <= kte; ++k) {
        p1d[k] = P(pres_p, i, k);
        t1d[k] = P(th_p, i, k) * P(pi_p, i, k);
        qv1d[k] = P(qv_p, i, k);
        qc1d[k] = P(qc_p, i, k);
        qr1d[k] = P(qr_p, i, k);
        qs1d[k] = P(qs_p, i, k);
        qg1d[k] = P(qg_p, i, k);
        nr1d[k] = P(nr_p, i, k);
        dBZ1d[k] = -real(35.);
        zp[k] = P(z_p, i, k) - P(z_p, i, 1) + real(0.5) * P(dz_p, i, k);  // height AGL
      }
      thompson::calc_refl10cm(*T, qv1d, qc1d, qr1d, nr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kts, kte, cppmpas_cw_);
      int kp = 1;
      for (int k = kts; k <= kte; ++k) {
        dBZ1d[k] = CPPMPAS_GT32(-real(35.), dBZ1d[k]) ? -real(35.) : dBZ1d[k];  // max(-35._RKIND, dBZ1d(k))
        m.refl10cm(k, i) = dBZ1d[k];
        if (zp[k] < real(1000.)) kp = k;
      }
      real mx = dBZ1d[1];  // maxval(dBZ1d(:))
      for (int k = kts + 1; k <= kte; ++k)
        if (dBZ1d[k] > mx) mx = dBZ1d[k];
      m.refl10cm_max(i) = mx;
      // DRV:774-776 read zp(kp+1) and dBZ1d(kp+1): with no midpoint at or above 1 km AGL (kp = kte) that is past the
      // arrays MPAS allocated (kts:kte), undefined in MPAS: refused, as WSM6's (mpas_atmphys_microphysics.cpp)
      if (kp >= kte) kernel_fail("refl10cm_1km: no level midpoint at or above 1 km AGL (MPAS reads zp(kte+1))");
      const real w1 = (zp[kp + 1] - real(1000.)) / (zp[kp + 1] - zp[kp]);
      const real w2 = real(1.0) - w1;
      m.refl10cm_1km(i) = w1 * dBZ1d[kp] + w2 * dBZ1d[kp + 1];
      // max(refl10cm_1km_max(i), refl10cm_1km(i)): maxsd keeps the first argument unless the second is greater (a
      // tie of -0.0 / +0.0 and a NaN keep refl10cm_1km_max)
      m.refl10cm_1km_max(i) = m.refl10cm_1km(i) > m.refl10cm_1km_max(i) ? m.refl10cm_1km(i) : m.refl10cm_1km_max(i);
    });
    // compute_relhum (DRV:798-850)
    parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
      for (int k = kts; k <= kte; ++k) m.relhum(k, i) = real(0.);
      for (int k = kts; k <= kte; ++k) {
        const real p1 = P(pres_p, i, k);
        const real t1 = P(th_p, i, k) * P(pi_p, i, k);
        const real tempc = t1 - real(273.16);
        real qvs1 = rslf(p1, t1);
        if (tempc <= real(0.)) qvs1 = rsif(p1, t1);
        const real qv1 = P(qv_p, i, k);
        m.relhum(k, i) = qv1 / qvs1;
        m.relhum(k, i) = m.relhum(k, i) * real(100.);
      }
    });
  }

  // precip_to_MPAS (DRV:567-653)
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
    m.precipw(i) = real(0.);
    for (int k = kts; k <= kte; ++k) {
      const real rho_a = P(rho_p, i, k) / (real(1.) + P(qv_p, i, k));
      m.precipw(i) = m.precipw(i) + P(qv_p, i, k) * rho_a * P(dz_p, i, k);
    }
    m.rainncv(i) = rainnc_p[i - 1];
    m.rainnc(i) = m.rainnc(i) + m.rainncv(i);
    if (m.l_acrain && m.config_bucket_rainnc > real(0.) && m.rainnc(i) > m.config_bucket_rainnc) {  // DRV:625-629
      m.i_rainnc(i) = m.i_rainnc(i) + 1;
      m.rainnc(i) = m.rainnc(i) - m.config_bucket_rainnc;
    }
    m.snowncv(i) = snownc_p[i - 1];  // DRV:636-648
    m.graupelncv(i) = graupelnc_p[i - 1];
    m.sr(i) = (snownc_p[i - 1] + graupelnc_p[i - 1]) / (rainnc_p[i - 1] + real(1.e-12));
    m.snownc(i) = m.snownc(i) + m.snowncv(i);
    m.graupelnc(i) = m.graupelnc(i) + m.graupelncv(i);
  });

  // microphysics_to_MPAS (PI:826-1138)
  const int mp_top_level = m.mp_top_level;
  const real dt_dyn = m.dt_dyn;
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
    for (int k = kts; k <= mp_top_level; ++k) {  // PI:903-934
      m.rt_diabatic_tend(k, i) = m.theta_m(k, i);
      m.dtheta_dt_mp(k, i) = m.theta_m(k, i) / (real(1.) + rvord * qv(k, i));
      qv(k, i) = P(qv_p, i, k);
      qc(k, i) = P(qc_p, i, k);
      qr(k, i) = P(qr_p, i, k);
      m.theta_m(k, i) = P(th_p, i, k) * (real(1.) + rvord * P(qv_p, i, k));
      m.rt_diabatic_tend(k, i) = (m.theta_m(k, i) - m.rt_diabatic_tend(k, i)) / dt_dyn;
      m.dtheta_dt_mp(k, i) = (m.theta_m(k, i) / (real(1.) + rvord * qv(k, i)) - m.dtheta_dt_mp(k, i)) / (dt_dyn);
      m.rtheta_p(k, i) = m.rho_zz(k, i) * m.theta_m(k, i) - m.rtheta_base(k, i);
      m.exner(k, i) = libm::pow(m.zz(k, i) * (R_d / P0) * (m.rtheta_p(k, i) + m.rtheta_base(k, i)), rcv);
      m.pressure_p(k, i) = m.zz(k, i) * R_d * (m.exner(k, i) * m.rtheta_p(k, i)
                         + (m.exner(k, i) - m.exner_base(k, i)) * m.rtheta_base(k, i));
    }
    if (kte > mp_top_level)  // PI:938-946
      for (int k = mp_top_level + 1; k <= kte; ++k) {
        qc(k, i) = real(0.);
        qr(k, i) = real(0.);
        m.rt_diabatic_tend(k, i) = real(0.);
      }
    {  // PI:950-964
      const real tem1 = m.zgrid(2, i) - m.zgrid(1, i);
      const real tem2 = m.zgrid(3, i) - m.zgrid(2, i);
      const real rho1 = m.rho_zz(1, i) * m.zz(1, i) * (real(1.) + P(qv_p, i, 1));
      const real rho2 = m.rho_zz(2, i) * m.zz(2, i) * (real(1.) + P(qv_p, i, 2));
      m.tend_sfc_pressure(i) = m.surface_pressure(i);
      m.surface_pressure(i) = real(0.5) * gravity * (m.zgrid(2, i) - m.zgrid(1, i)) * (rho1 - real(0.5) * (rho2 - rho1) * tem1 / (tem1 + tem2));
      m.surface_pressure(i) = m.surface_pressure(i) + m.pressure_p(1, i) + m.pressure_base(1, i);
      m.tend_sfc_pressure(i) = (m.surface_pressure(i) - m.tend_sfc_pressure(i)) / dt_dyn;
    }
    for (int k = kts; k <= mp_top_level; ++k) {  // PI:983-997
      qi(k, i) = P(qi_p, i, k);
      qs(k, i) = P(qs_p, i, k);
      qg(k, i) = P(qg_p, i, k);
      m.rainprod(k, i) = P(rainprod_p, i, k);
      m.evapprod(k, i) = P(evapprod_p, i, k);
      m.re_cloud(k, i) = P(recloud_p, i, k);
      m.re_ice(k, i) = P(reice_p, i, k);
      m.re_snow(k, i) = P(resnow_p, i, k);
    }
    if (kte > mp_top_level)  // PI:1000-1014
      for (int k = mp_top_level + 1; k <= kte; ++k) {
        qi(k, i) = real(0.);
        qs(k, i) = real(0.);
        qg(k, i) = real(0.);
        m.rainprod(k, i) = real(0.);
        m.evapprod(k, i) = real(0.);
        m.re_cloud(k, i) = re_qc_bg;
        m.re_ice(k, i) = re_qi_bg;
        m.re_snow(k, i) = re_qs_bg;
      }
    for (int k = kts; k <= kte; ++k) {  // PI:1016-1030: ni, nr on every level
      ni(k, i) = P(ni_p, i, k);
      nr(k, i) = P(nr_p, i, k);
    }
    if (aero) {  // PI:1031-1054: nifa2d, nwfa2d, and nc, nifa, nwfa on every level
      m.nifa2d(i) = nifa2d_p[i - 1];
      m.nwfa2d(i) = nwfa2d_p[i - 1];
      for (int k = kts; k <= kte; ++k) {
        nc(k, i) = P(nc_p, i, k);
        nifa(k, i) = P(nifa_p, i, k);
        nwfa(k, i) = P(nwfa_p, i, k);
      }
    }
    for (int k = kts; k <= mp_top_level; ++k) {  // PI:1076-1086
      m.rthmpten(k, i) = (m.theta_m(k, i) / (real(1.) + R_v / R_d * fmax0(qv(k, i))) - m.rthmpten(k, i)) / dt_dyn;
      m.rqvmpten(k, i) = (qv(k, i) - m.rqvmpten(k, i)) / dt_dyn;
      m.rqcmpten(k, i) = (qc(k, i) - m.rqcmpten(k, i)) / dt_dyn;
      m.rqrmpten(k, i) = (qr(k, i) - m.rqrmpten(k, i)) / dt_dyn;
      m.rqimpten(k, i) = (qi(k, i) - m.rqimpten(k, i)) / dt_dyn;
      m.rqsmpten(k, i) = (qs(k, i) - m.rqsmpten(k, i)) / dt_dyn;
      m.rqgmpten(k, i) = (qg(k, i) - m.rqgmpten(k, i)) / dt_dyn;
    }
    if (kte > mp_top_level)  // PI:1089-1101
      for (int k = mp_top_level + 1; k <= kte; ++k) {
        m.rthmpten(k, i) = real(0.);
        m.rqvmpten(k, i) = real(0.);
        m.rqcmpten(k, i) = real(0.);
        m.rqrmpten(k, i) = real(0.);
        m.rqimpten(k, i) = real(0.);
        m.rqsmpten(k, i) = real(0.);
        m.rqgmpten(k, i) = real(0.);
      }
    for (int k = kts; k <= kte; ++k) {  // PI:1104-1113
      m.rnimpten(k, i) = (ni(k, i) - m.rnimpten(k, i)) / dt_dyn;
      m.rnrmpten(k, i) = (nr(k, i) - m.rnrmpten(k, i)) / dt_dyn;
    }
    if (aero)
      for (int k = kts; k <= kte; ++k) {  // PI:1116-1127
        m.rncmpten(k, i) = (nc(k, i) - m.rncmpten(k, i)) / dt_dyn;
        m.rnifampten(k, i) = (nifa(k, i) - m.rnifampten(k, i)) / dt_dyn;
        m.rnwfampten(k, i) = (nwfa(k, i) - m.rnwfampten(k, i)) / dt_dyn;
      }
  });
#undef P
#undef qv
#undef qc
#undef qr
#undef qi
#undef qs
#undef qg
#undef ni
#undef nr
#undef nc
#undef nifa
#undef nwfa
}

}  // namespace cppmpas::phys
