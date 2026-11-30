// SPDX-License-Identifier: GPL-3.0-or-later
// See module_cu_kfeta.hpp. KF = src/core_atmosphere/physics/physics_wrf/module_cu_kfeta.F (MPAS v8.4.2).
#include "physics/module_cu_kfeta.hpp"

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/error.hpp"
#include "physics/cu_kf.hpp"

namespace cppmpas::phys {

namespace {
template <int MaxLevels>
void run_columns(const cu_kf::KFKernel<real>& k, int its, int ite) {
  // one thread per column i: KF_eta_PARA's arrays are the thread's own (the column work buffer on the GPU, the
  // launch's columns interleaved: cu_kf.hpp CPPMPAS_KF_ARRAY)
  column_for_levels(its, ite, cu_kf::kColumnRows<real, MaxLevels>, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
    k.template compute<MaxLevels>(i, 1, work);
  });
}
template <class T>
cu_kf::View3<T> v3(const PView& a) { return cu_kf::View3<T>{a.p, a.ldi}; }
cu_kf::View3<const real> c3(const PCView& a) { return cu_kf::View3<const real>{a.p, a.ldi}; }
}  // namespace

void kf_eta_cps(const KfArgs& a, int its, int ite) {
  const int kts = a.kts, kte = a.kte;
  if (kts != 1) throw Error("kf_eta_cps: kts /= 1");
  if (kte > cu_kf::kMaxLevels) throw Error("kf_eta_cps: more than 128 levels");
  if (kte < 2) throw Error("kf_eta_cps: fewer than 2 levels");
  if (its != 1) throw Error("kf_eta_cps: its /= 1");
  if (a.adapt_step_flag) throw Error("kf_eta_cps: adapt_step_flag = .true. has no verified port");
  if (!a.f_qr || !a.f_qi)
    throw Error("kf_eta_cps: f_qr or f_qi = .false. (the Eta-microphysics / warm-rain feedback) has no verified port");
  if (a.stepcu < 1) throw Error("kf_eta_cps: STEPCU < 1");
  if (!a.tables) throw Error("kf_eta_cps: the KF_LUTAB tables are not set");

  cu_kf::KFKernel<real> k{};
  k.nx = ite;
  k.ny = 1;
  k.nz = kte - kts + 1;
  k.dt = a.dt;
  k.dx = 0;  // unused: dx_cell / area_cell (KF:272-277)
  k.cudt = a.cudt;
  k.stepcu = a.stepcu;  // NTST = STEPCU, TST = FLOAT(NTST*2) (KF:186-187)
  k.adapt_step_flag = false;
  k.ktau = a.ktau;
  k.trigger = 1;  // MPAS's KF_eta_PARA has no trigger option (DTRH = 0)
  k.warm_rain = a.warm_rain;
  k.flag_qi = a.f_qi;  // flag_QI, flag_QS of KF:190-194 (the arguments are present)
  k.flag_qs = a.f_qs;
  k.flag_qr = a.f_qr;
  k.xlv0 = a.xlv0;
  k.xlv1 = a.xlv1;
  k.xls0 = a.xls0;
  k.xls1 = a.xls1;
  k.cp = a.cp;
  k.r = a.r;
  k.g = a.g;
  k.ep1 = a.ep1;
  k.ep2 = a.ep2;
  k.svp1 = a.svp1;
  k.svp2 = a.svp2;
  k.svp3 = a.svp3;
  k.svpt0 = a.svpt0;
  k.tables = a.tables;
  k.u = c3(a.u);
  k.v = c3(a.v);
  k.w = c3(a.w);
  k.th = c3(a.th);
  k.t = c3(a.t);
  k.qv = c3(a.qv);
  k.dz8w = c3(a.dz8w);
  k.pcps = c3(a.pcps);
  k.rho = c3(a.rho);
  k.pi = c3(a.pi);
  k.w0avg = v3<real>(a.w0avg);
  k.raincv = cu_kf::View2<real>{a.raincv.p};
  k.pratec = cu_kf::View2<real>{a.pratec.p};
  k.nca = cu_kf::View2<real>{a.nca.p};
  k.cutop = cu_kf::View2<real>{a.cutop.p};
  k.cubot = cu_kf::View2<real>{a.cubot.p};
  k.rthcuten = v3<real>(a.rthcuten);
  k.rqvcuten = v3<real>(a.rqvcuten);
  k.rqccuten = v3<real>(a.rqccuten);
  k.rqrcuten = v3<real>(a.rqrcuten);
  k.rqicuten = v3<real>(a.rqicuten);
  k.rqscuten = v3<real>(a.rqscuten);
  // MPAS parameters (cu_kf.hpp)
  k.dx_cell = cu_kf::View2<const real>{a.dxCell.p};
  k.area_cell = cu_kf::View2<const real>{a.areaCell.p};
  // KF:248-252: CHECK FOR CONVECTIVE INITIATION when MOD(KTAU,NTST) = 0 or KTAU = 1
  k.run_param = (a.ktau % a.stepcu == 0) || a.ktau == 1;
  k.es_lanes4 = true;
  k.mpas_feedback = true;
  k.mpas_bounds = true;
  // CU_ACT_FLAG (KF:258-262, 269) is driver_convection's local, not read after the call

  if (k.nz <= 64)
    run_columns<64>(k, its, ite);
  else
    run_columns<cu_kf::kMaxLevels>(k, its, ite);
}

}  // namespace cppmpas::phys
