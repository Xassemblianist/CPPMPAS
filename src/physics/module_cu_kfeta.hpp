// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's KF_eta_CPS (physics/physics_wrf/module_cu_kfeta.F:18-360, KF, -Dmpas) for the row j = 1 of cells
// its..ite: NTST, TST and the W0AVG factors (KF:186-210), the W0AVG running mean (KF:212-228), run_param
// (KF:236-256), and for each column with NCA < 0.5*DT the initialisations, KF_eta_PARA and the tendencies
// (KF:266-357). The columns are independent: each runs as one kernel thread (cu_kf.hpp KFKernel::compute, the
// kernel shared with CPPWRF) on its own arrays.
//
// MPAS's call (mpas_atmphys_driver_convection.F:516-553): adapt_step_flag = .false., curr_secs = -1 (read only with
// adapt_step_flag), f_qr / f_qi / f_qs of init_physics_flags.
// Refused: kts /= 1, more than cu_kf::kMaxLevels levels, adapt_step_flag (not ported), f_qr = .false. or f_qi =
// .false. (the Eta-microphysics and warm-rain branches: no reference runs them), STEPCU < 1.
#include "core/precision.hpp"
#include "physics/cu_kf_tables.hpp"
#include "physics/mpas_atmphys_interface.hpp"

namespace cppmpas::phys {

// The arguments of KF_eta_CPS (KF:18-34): kernel views of (ims:ime, kms:kme) and (ims:ime, jms:jme) arrays of
// mpas_atmphys_vars (trivially copyable, captured by the column kernel)
struct KfArgs {
  real dt = 0, cudt = 0, curr_secs = -1;
  int ktau = 0, stepcu = 1;
  bool adapt_step_flag = false;
  PCView dxCell, areaCell;
  PCView rho, u, v, th, t, w, dz8w, pcps, pi, qv;
  PView raincv, pratec, nca, w0avg, cutop, cubot;
  real xlv0 = 0, xlv1 = 0, xls0 = 0, xls1 = 0, cp = 0, r = 0, g = 0, ep1 = 0, ep2 = 0;
  real svp1 = 0, svp2 = 0, svp3 = 0, svpt0 = 0;
  bool warm_rain = false, f_qr = true, f_qi = true, f_qs = true;
  PView rthcuten, rqvcuten, rqccuten, rqrcuten, rqicuten, rqscuten;
  const cu_kf::KFTables<real>* tables = nullptr;  // KF_LUTAB's, where the kernel reads them
  int kts = 1, kte = 0;
};

// KF:18-360 on its..ite, j = 1
void kf_eta_cps(const KfArgs& a, int its, int ite);

}  // namespace cppmpas::phys
