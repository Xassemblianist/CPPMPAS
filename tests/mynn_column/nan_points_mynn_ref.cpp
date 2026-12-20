// SPDX-License-Identifier: GPL-3.0-or-later
// The points of nan_points_mynn.hpp on MPAS's own mym_predict, mynn_tendencies, mym_condensation and DMP_mf (the
// reference objects of build_ref.sh: the reference compiler and flags; DMP_mf and bl_mynn_init through
// nan_points_mynn.F90), each output printed as its bits; run_check.sh compares the lines with
// `test_mynn_column nanpoints_mynn`.
//   c++ -std=c++20 -O1 -ffp-contract=off [-DNAN_POINTS_SINGLE] nan_points_mynn_ref.cpp nan_points_mynn.o
//       bl_mynn.o bl_mynn_subroutines.o mynn_shared.o ccpp_kind_types.o mpas_atmphys_constants.o ... -lgfortran -lm
namespace nan_points_mynn {
#ifdef NAN_POINTS_SINGLE
using R = float;
#else
using R = double;
#endif
}  // namespace nan_points_mynn
#include "nan_points_mynn.hpp"

using namespace nan_points_mynn;

extern "C" {
void npm_init();
void npm_dmp(int kte, R* dt, R* zw, R* dz, R* p, R* rho, int* mom, int* tke, int* scal, R* u, R* v, R* w, R* th,
             R* thl, R* thv, R* tk, R* qt, R* qv, R* qc, R* qke, R* qnc, R* qni, R* qnwfa, R* qnifa, R* qnbca,
             R* exner, R* vt, R* vq, R* sgm, R* ust, R* flt, R* fltv, R* flq, R* flqv, R* pblh, int* kpbl, R* dx,
             R* landsea, R* ts, R* edmf_a, R* edmf_w, R* edmf_qt, R* edmf_thl, R* edmf_ent, R* edmf_qc, R* s_aw,
             R* s_awthl, R* s_awqt, R* s_awqv, R* s_awqc, R* s_awu, R* s_awv, R* s_awqke, R* s_awqnc, R* s_awqni,
             R* s_awqnwfa, R* s_awqnifa, R* s_awqnbca, R* sub_thl, R* sub_sqv, R* sub_u, R* sub_v, R* det_thl,
             R* det_sqv, R* det_sqc, R* det_u, R* det_v, R* qc_bl1d, R* cldfra_bl1d, R* qc_bl1d_old,
             R* cldfra_bl1d_old, R* psig_shcu, R* maxwidth, int* ktop, R* maxmf, R* ztop, R* rstoch);
void __bl_mynn_subroutines_MOD_mym_predict(int*, int*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*,
                                           R*, R*, R*, R*, R*, R*, int*, R*, R*, int*);
void __bl_mynn_subroutines_MOD_mynn_tendencies(
    int*, int*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*,
    R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*,
    R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*,
    R*, R*, R*, int*, int*, int*, int*, int*, int*, int*, int*, int*, R*, int*, int*, int*, int*);
void __bl_mynn_subroutines_MOD_mym_condensation(int*, int*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*,
                                                R*, R*, R*, R*, int*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, int*,
                                                R*);
// a local symbol of the object, made global for this program by run_check.sh (objcopy --globalize-symbol)
void __bl_mynn_subroutines_MOD_mym_length(int*, int*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*, R*,
                                          R*, R*, R*, R*, R*, int*, R*, R*);
}

struct Ref {
  std::vector<R> len(Len l);
  std::vector<R> pred(Pred p) {
    int kts = 1, kte = p.kte;
    Arr wt(N, 0), di(N, 0);
    __bl_mynn_subroutines_MOD_mym_predict(&kts, &kte, &p.closure, &p.delt, &p.dz[1], &p.ust, &p.flt, &p.flq, &p.pmz,
                                          &p.phh, &p.el[1], &p.dfq[1], &p.rho[1], &p.pdk[1], &p.pdt[1], &p.pdq[1],
                                          &p.pdc[1], &p.qke[1], &p.tsq[1], &p.qsq[1], &p.cov[1], &p.s_aw[1],
                                          &p.s_awqke[1], &p.edmf_tke, &wt[1], &di[1], &p.tkebudget);
    std::vector<R> o;
    for (Arr* a : {&p.qke, &p.tsq, &p.qsq, &p.cov, &wt})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
  std::vector<R> tend(Tend t) {
    int kts = 1, kte = t.kte, one = 1, zero = 0;
    Arr du(N, 0), dv(N, 0), dth(N, 0), dqv(N, 0), dqc(N, 0), dqi(N, 0), dqs(N, 0), dqnc(N, 0), dqni(N, 0),
        dqnwfa(N, 0), dqnifa(N, 0), dqnbca(N, 0), doz(N, 0);
#define P(a) &t.a[1]
    __bl_mynn_subroutines_MOD_mynn_tendencies(
        &kts, &kte, &t.delt, P(dz), P(rho), P(u), P(v), P(th), P(tk), P(qv), P(qc), P(qi), P(qs), P(qnc), P(qni),
        &t.psfc, P(p), P(exner), P(thl), P(sqv), P(sqc), P(sqi), P(sqs), P(sqw), P(qnwfa), P(qnifa), P(qnbca),
        P(ozone), &t.ust, &t.flt, &t.flq, &t.flqv, &t.flqc, &t.wspd, &t.uoce, &t.voce, P(tsq), P(qsq), P(cov),
        P(tcd), P(qcd), P(dfm), P(dfh), P(dfq), &du[1], &dv[1], &dth[1], &dqv[1], &dqc[1], &dqi[1], &dqs[1],
        &dqnc[1], &dqni[1], &dqnwfa[1], &dqnifa[1], &dqnbca[1], &doz[1], P(diss_heat), P(s_aw), P(s_awthl),
        P(s_awqt), P(s_awqv), P(s_awqc), P(s_awu), P(s_awv), P(s_awqnc), P(s_awqni), P(s_awqnwfa), P(s_awqnifa),
        P(s_awqnbca), P(sd_aw), P(sd_awthl), P(sd_awqt), P(sd_awqv), P(sd_awqc), P(sd_awu), P(sd_awv), P(sub_thl),
        P(sub_sqv), P(sub_u), P(sub_v), P(det_thl), P(det_sqv), P(det_sqc), P(det_u), P(det_v), &one, &one, &one,
        &one, &one, &one, &one, &zero, &zero, P(cldfra), &t.cloudmix, &t.mixqt, &t.edmf_mom, &t.mixscalars);
#undef P
    std::vector<R> o;
    for (Arr* a : {&du, &dv, &dth, &dqv, &dqc, &dqi, &dqs, &dqnc, &dqni, &dqnwfa, &dqnifa, &t.thl, &t.sqw})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
  std::vector<R> cond(Cond c) {
    Arr qcbl(N, 0), qibl(N, 0), cf(N, 0);
    int kts = 1, kte = c.kte, spp = 0;
    __bl_mynn_subroutines_MOD_mym_condensation(
        &kts, &kte, &c.dx, &c.dz[1], &c.zw[1], &c.xland, &c.thl[1], &c.qw[1], &c.qv[1], &c.qc[1], &c.qi[1],
        &c.qs[1], &c.p[1], &c.exner[1], &c.tsq[1], &c.qsq[1], &c.cov[1], &c.sh[1], &c.el[1], &c.pdf, &qcbl[1],
        &qibl[1], &cf[1], &c.pblh, &c.hfx, &c.vt[1], &c.vq[1], &c.th[1], &c.sgm[1], &c.rmo, &spp, &c.rstoch[1]);
    std::vector<R> o;
    for (Arr* a : {&qcbl, &qibl, &cf, &c.vt, &c.vq, &c.sgm})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
  std::vector<R> mf(Mf m) {
    Arr ea(N, 0), ew(N, 0), eqt(N, 0), ethl(N, 0), eent(N, 0), eqc(N, 0), saw(N, 0), sthl(N, 0), sqt(N, 0),
        sqv(N, 0), sqc(N, 0), su(N, 0), sv(N, 0), sqke(N, 0), sqnc(N, 0), sqni(N, 0), sqnwfa(N, 0), sqnifa(N, 0),
        sqnbca(N, 0), subthl(N, 0), subsqv(N, 0), subu(N, 0), subv(N, 0), dthl(N, 0), dsqv(N, 0), dsqc(N, 0),
        du(N, 0), dv(N, 0), qcold(N, 0), cfold(N, 0);
    R maxwidth = 0, maxmf = 0, ztop = 0;
    int ktop = 0;
    npm_dmp(m.kte, &m.dt, &m.zw[1], &m.dz[1], &m.p[1], &m.rho[1], &m.mom, &m.tke, &m.scal, &m.u[1], &m.v[1],
            &m.w[1], &m.th[1], &m.thl[1], &m.thv[1], &m.tk[1], &m.qt[1], &m.qv[1], &m.qc[1], &m.qke[1], &m.qnc[1],
            &m.qni[1], &m.qnwfa[1], &m.qnifa[1], &m.qnbca[1], &m.exner[1], &m.vt[1], &m.vq[1], &m.sgm[1], &m.ust,
            &m.flt, &m.fltv, &m.flq, &m.flqv, &m.pblh, &m.kpbl, &m.dx, &m.landsea, &m.ts, &ea[1], &ew[1], &eqt[1],
            &ethl[1], &eent[1], &eqc[1], &saw[1], &sthl[1], &sqt[1], &sqv[1], &sqc[1], &su[1], &sv[1], &sqke[1],
            &sqnc[1], &sqni[1], &sqnwfa[1], &sqnifa[1], &sqnbca[1], &subthl[1], &subsqv[1], &subu[1], &subv[1],
            &dthl[1], &dsqv[1], &dsqc[1], &du[1], &dv[1], &m.qc_bl[1], &m.cldfra_bl[1], &qcold[1], &cfold[1],
            &m.psig, &maxwidth, &ktop, &maxmf, &ztop, &m.rstoch[1]);
    std::vector<R> o = {maxmf, R(ktop), ztop, maxwidth};
    const int kte = m.kte;
    for (Arr* a : {&ea, &ew, &eqt, &ethl, &eent, &eqc})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    for (Arr* a : {&saw, &sthl, &sqt, &sqv, &sqc})
      for (int k = 1; k <= kte + 1; ++k) o.push_back((*a)[k]);
    for (Arr* a : {&subthl, &subsqv, &dthl, &dsqv, &dsqc, &m.vt, &m.vq, &m.qc_bl, &m.cldfra_bl})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
};

std::vector<R> Ref::len(Len l) {
  int kts = 1, kte = l.kte;
  Arr el(N, 0), qkw(N, 0);
  __bl_mynn_subroutines_MOD_mym_length(&kts, &kte, &l.xland, &l.dz[1], &l.dx, &l.zw[1], &l.rmo, &l.flt, &l.fltv, &l.flq,
                                       &l.vt[1], &l.vq[1], &l.u1[1], &l.v1[1], &l.qke[1], &l.dtv[1], &el[1], &l.zi,
                                       &l.theta[1], &qkw[1], &l.psig, &l.cldfra[1], &l.mixlength, &l.edmf_w1[1],
                                       &l.edmf_a1[1]);
  std::vector<R> o;
  for (Arr* a : {&el, &qkw})
    for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
  return o;
}
int main() {
  npm_init();
  Ref r;
  mynn_points(r);
  return 0;
}
