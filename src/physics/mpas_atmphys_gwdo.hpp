// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's gravity wave drag over orography for the YSU suite (physics/mpas_atmphys_driver_gwdo.F, GD, and
// physics/physics_wrf/module_bl_gwdo.F, BG), statement by statement, on the arrays of the MPAS pools (Fortran layout,
// 1-based) and the module arrays of mpas_atmphys_interface.hpp. One rank, one thread: its..ite = 1..nCellsSolve,
// kts..kte = 1..nVertLevels, jts = jte = 1.
//
// driver_gwdo = GD:692-834 with config_gwdo_scheme = 'bl_ysu_gwdo': allocate_gwdo (GD:75-177), gwdo_from_MPAS
// (GD:285-552: the static subgrid orography var2d, con, oa1-4, ol1-4 of sfc_input, sina = 0, cosa = 1,
// dx_p = len_disp / meshDensity**0.25, kpbl, dusfcg / dvsfcg, dtaux3d / dtauy3d and the PBL tendencies), the gwdo call
// (GD:757-777, then BG:16-238: the _hv copies of its..ite around bl_gwdo_run, physics/bl_gwdo.hpp, with
// dxmeter = dx_p, deltim = dt_pbl, kme = kte + 1), gwdo_to_MPAS (GD:555-689: dusfcg, dvsfcg, dtaux3d, dtauy3d,
// rubldiff / rvbldiff = the drag, and rublten / rvblten / rthblten). 'bl_ugwp_gwdo': driver_gwdo_ugwp.
//
// Reference object code (bin/atmosphere_model, sha256 524a1cf4...): driver_gwdo (gwdo_from_MPAS and gwdo_to_MPAS
// inlined) has no FMA, no ymm register and no libmvec call; its one libm call is the scalar pow@plt of dx_p (GD:533;
// a -g build maps it). MPAS's file compiled standalone with the reference flags has the reference's arithmetic opcode
// and libm call counts (only the set-up of the stub pool calls differs). module_bl_gwdo.F's gwdo is
// instruction-identical to the standalone build with the reference flags (-Dmpas), no arithmetic.
#include <string>
#include <vector>

#include "core/field.hpp"
#include "core/mesh.hpp"
#include "io/registry_pools.hpp"
#include "core/precision.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/ugwp_ngw.hpp"

namespace cppmpas::phys {

// GwdoArrays is the part a kernel captures (trivially copyable); GwdoPools adds the scheme's name.
struct GwdoArrays {
  int nVertLevels = 0;
  // configs
  bool config_ngw_scheme = false;
  real config_len_disp = 0;
  // mesh
  FView<const real> meshDensity;
  // sfc_input
  FView<const real> var2d, con, oa1, oa2, oa3, oa4, ol1, ol2, ol3, ol4;
  // diag_physics
  FView<const int> kpbl;
  FView<real> dusfcg, dvsfcg, dtaux3d, dtauy3d, rubldiff, rvbldiff;
  // tend_physics
  FView<real> rublten, rvblten, rthblten;
  // mpas_atmphys_vars
  real dt_pbl = 0;  // mpas_atmphys_manager.F:542 (config_pbl_interval = 'none': dt)
  // config_gwdo_scheme = 'bl_ugwp_gwdo' (GD:365-513, 604-662; mpas_atmphys_driver_ugwp.cpp)
  bool config_ugwp_diags = false, convection_off = false, microp_off = false;
  FView<const real> var2dls, conls, oa1ls, oa2ls, oa3ls, oa4ls, ol1ls, ol2ls, ol3ls, ol4ls;  // sfc_input
  FView<const real> var2dss, conss, oa1ss, oa2ss, oa3ss, oa4ss, ol1ss, ol2ss, ol3ss, ol4ss, xland;
  FView<const real> hpbl, br, raincv, rainncv, latCell;  // diag_physics, mesh
  FView<real> dusfc_ls, dvsfc_ls, dusfc_bl, dvsfc_bl, dusfc_ss, dvsfc_ss, dusfc_fd, dvsfc_fd;  // diag_physics
  FView<real> dtaux3d_ls, dtauy3d_ls, dtaux3d_bl, dtauy3d_bl, dtaux3d_ss, dtauy3d_ss, dtaux3d_fd, dtauy3d_fd;
  FView<real> dudt_ngw, dvdt_ngw, dtdt_ngw;
  FView<const int> jindx1_tau, jindx2_tau;  // ngw_input
  FView<const real> ddy_j1tau, ddy_j2tau;
  real curr_julday = 0;  // r_DoY (GD:809)
};
struct GwdoPools : GwdoArrays {
  std::string gwdo_scheme;
  const ugwp_ngw::NgwState* ngw = nullptr;  // bl_ugwp_gwdo with config_ngw_scheme (physics_init's)
  const real* days_limb = nullptr;  // ngw_input DAYS (days) and ABSMF (lat, days)
  const real* tau_limb = nullptr;
  int ntau_d1y = 0, ntau_d2t = 0;
};

// GD:692-834 on cells its..ite (its = 1). v: MPAS_to_physics' arrays.
void driver_gwdo(int itimestep, GwdoPools& m, const PhysicsVars& v, int its, int ite);

// GD:779-822 with config_gwdo_scheme = 'bl_ugwp_gwdo' (mpas_atmphys_driver_ugwp.cpp): gwdo_from_MPAS, gwdo_ugwp
// (module_bl_ugwp_gwdo.F) and gwdo_to_MPAS
void driver_gwdo_ugwp(int itimestep, GwdoPools& m, const PhysicsVars& v, int its, int ite);

// mpas_atmphys_init.F:454-472 (physics_init, also on a restart): the ugwp_oro_data_in stream (oro_file: the 20
// orographic statistics of sfc_input) and, with config_ngw_scheme, the ugwp_ngw_in stream (ngw_file: LATS, DAYS,
// ABSMF of ngw_input, with the dimensions lat and days) and ugwpv1_ngw_init (jindx1_tau, jindx2_tau, ddy_j1tau,
// ddy_j2tau, the module state ngw). dt: config_dt.
void ugwp_physics_init(bool ngw_scheme, real knob_ugwp_tauamp, real dt, const std::string& oro_file,
                       const std::string& ngw_file, const Mesh& m, RegistryPools& p, ugwp_ngw::NgwState& ngw,
                       std::vector<std::string>& log);

}  // namespace cppmpas::phys
