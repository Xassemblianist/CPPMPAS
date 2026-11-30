// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's convection driver for New Tiedtke, Grell-Freitas, Kain-Fritsch and the original Tiedtke
// (physics/mpas_atmphys_driver_convection.F, CV), statement by statement, on the arrays of the MPAS pools (Fortran
// layout, 1-based) and the module arrays of mpas_atmphys_interface.hpp. One rank, one thread: its..ite = 1..nCellsSolve, kts..kte = 1..nVertLevels, jts = jte = 1.
//
// driver_convection = CV:405-621 with config_convection_scheme = 'cu_ntiedtke': allocate_convection (CV:103-265),
// convection_from_MPAS (CV:624-860), initflag (CV:476-478), the cu_ntiedtke_driver call (CV:580-608;
// module_cu_ntiedtke.hpp), convection_to_MPAS (CV:863-988). update_convection_step1 (CV:991-1058) does nothing for
// cu_ntiedtke; update_convection_step2 (CV:1061-1099) accumulates rainc. physics_driver (mpas_atmphys_driver.F:344-369)
// calls update_convection_step1, then driver_convection when l_conv, then update_convection_step2.
// With config_convection_scheme = 'cu_grell_freitas': allocate_convection's GF arrays (CV:146-176), convection_from_MPAS
// (CV:668-679, 683-750), the cu_grell_freitas call (CV:482-514; module_cu_gf.hpp, with dt = dt_dyn and the closures
// config_gfconv_closure_deep / _shallow) and convection_to_MPAS (CV:899-910, 914-947); update_convection_step1 does
// nothing for it either. GF reads the PBL's kpbl, hfx, qfx, rthblten, rqvblten (from bl_mynn in convection_permitting),
// the radiation's gsw, rthratenlw, rthratensw and the dynamics' rthdynten, rqvdynten.
// With config_convection_scheme = 'cu_kain_fritsch': init_convection (CV:369-402: nca = -100 on a cold start, KF_LUTAB),
// update_convection_step1 (CV:1014-1056: nca counts down by dt_dyn and the tendencies, raincv, cuprec, cubot, cutop
// are reset once it is below 0.5 dt_dyn), allocate_convection's KF arrays (CV:178-200), convection_from_MPAS
// (CV:668-679, 752-785), ktau (CV:517-521), the kf_eta_cps call (CV:523-553; module_cu_kfeta.hpp, with dt = dt_dyn,
// cudt = dt_cu / 60 and stepcu = n_cu) and convection_to_MPAS (CV:899-910, 949-971).
// With config_convection_scheme = 'cu_tiedtke': allocate_convection's Tiedtke arrays (CV:204-241), convection_from_MPAS
// (CV:790-813, 817-825: rqvdynblten_p = rqvblten, rqvdynten_p = rqvdynten, which MPAS never computes for cu_tiedtke:
// mpas_atm_time_integration.F:2767-2768), the cu_tiedtke call (CV:557-577; module_cu_tiedtke.hpp, with dt = dt_dyn,
// itimestep = initflag, stepcu = n_cu) and convection_to_MPAS (CV:899-910, 971-983); nothing else acts for it.
// Refused: every other config_convection_scheme, its /= 1, more than 100 levels (128 with cu_kain_fritsch),
// cu_kain_fritsch with n_cu /= 1 (config_conv_interval: no reference).
//
// Reference object code (bin/atmosphere_model, sha256 524a1cf4...): driver_convection (convection_from_MPAS and
// convection_to_MPAS inlined), update_convection_step1 and update_convection_step2 have no FMA and no ymm register;
// MPAS's file compiled standalone with the reference flags has the reference's arithmetic opcode and libm call
// counts (only the set-up of the stub pool calls differs). Its libm calls: dx_p = len_disp / meshDensity**0.25 of
// the Grell-Freitas (CV:718) and Kain-Fritsch (CV:769) branches, scalar pow@plt, and of the cu_ntiedtke branch
// (CV:840): vectorised over i, _ZGVbN2vv_pow for the pairs of i from its, the scalar pow@plt copies for an odd last i
// and a 1-trip loop (a -g build maps the calls; the loop is entered after overlap and stride tests of dx_p and
// meshDensity that MPAS's arrays pass).
#include <string>

#include "core/field.hpp"
#include "core/precision.hpp"
#include "physics/cu_kf_tables.hpp"
#include "physics/mpas_atmphys_interface.hpp"

namespace cppmpas::phys {

// ConvectionArrays is the part a kernel captures (trivially copyable); ConvectionPools adds the scheme's name.
struct ConvectionArrays {
  int nVertLevels = 0;
  // configs
  bool config_do_restart = false;
  real config_len_disp = 0, config_bucket_rainc = 0;
  // mesh
  FView<const real> meshDensity;
  // sfc_input
  FView<const real> xland;
  // diag_physics
  FView<const real> hfx, qfx;
  FView<real> cuprec, raincv, rainc;
  FView<int> i_rainc;
  // tend_physics
  FView<const real> rqvdynten, rqvblten, rthdynten, rthblten, rthratenlw, rthratensw;
  FView<real> rthcuten, rqvcuten, rqccuten, rqicuten, rucuten, rvcuten;
  // Grell-Freitas only (CV:683-750, 914-947): configs, mesh and diag_physics
  int config_gfconv_closure_deep = 0, config_gfconv_closure_shallow = 0;
  FView<const real> areaCell, zgrid, gsw;
  FView<const int> kpbl;
  FView<real> cubot, cutop, xmb_total, xmb_shallow, qc_cu, qi_cu;
  FView<int> k22_shallow, kbcon_shallow, ktop_shallow, ktop_deep;
  // Kain-Fritsch only (CV:752-785, 949-971, 1014-1056): diag_physics nca, w0avg (cubot, cutop and areaCell above) and
  // tend_physics rqrcuten, rqscuten; KF_LUTAB's tables where the kernel reads them (init_convection)
  FView<real> nca, w0avg, rqrcuten, rqscuten;
  const cu_kf::KFTables<real>* kf_tables = nullptr;
  real dt_cu = 0;  // mpas_atmphys_vars.F (dt_cu, mpas_atmphys_manager.F); cudt = dt_cu / 60 (CV:464)
  // mpas_atmphys_vars
  real dt_dyn = 0;               // mpas_atmphys_vars.F:161 (dt); cudt = dt_cu / 60 (CV:464) is Kain-Fritsch's
  int n_cu = 1;                  // mpas_atmphys_manager.F:701-702: nint(dt_cu / dt_dyn), at least 1
  bool f_qc = true, f_qi = true; // mpas_atmphys_init.F
  bool f_qr = true, f_qs = true; // mpas_atmphys_init.F (Kain-Fritsch)
  bool l_acrain = false;         // config_bucket_update /= 'none' (mpas_atmphys_manager.F)
  // config_bucket_rainc above: the bucket of update_convection_step2 (CV:1092-1096)
};
struct ConvectionPools : ConvectionArrays {
  std::string convection_scheme;
};

// CV:369-402 for cu_kain_fritsch: nca = -100 on cells 1..nCells unless config_do_restart; KF_LUTAB into tables
void init_convection(const ConvectionPools& m, int nCells, cu_kf::KFTables<real>& tables);
// CV:991-1058 (cu_kain_fritsch; nothing for cu_ntiedtke and cu_grell_freitas; other schemes are refused)
void update_convection_step1(const ConvectionPools& m, int its, int ite);
// CV:405-621 on cells its..ite (its = 1). v: MPAS_to_physics' arrays.
void driver_convection(int itimestep, ConvectionPools& m, const PhysicsVars& v, int its, int ite);
// CV:1061-1099
void update_convection_step2(ConvectionPools& m, int its, int ite);

}  // namespace cppmpas::phys
