// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's microphysics driver for WSM6 (physics/mpas_atmphys_driver_microphysics.F, DRV) and its
// interface to the dynamics (physics/mpas_atmphys_interface.F, PI), statement by statement, on the arrays of the
// MPAS pools (Fortran layout: (k, iCell), 1-based, k fastest; scalars (index, k, iCell)). One rank, one thread:
// its..ite = 1..nCellsSolve, kts..kte = 1..nVertLevels, jts = jte = 1 (mpas_atmphys_manager.F:653-663;
// dt_dyn, dt_microp: :684-686).
//
// driver_microphysics_wsm6 = DRV:317-500 with config_microp_scheme = 'mp_wsm6': allocate_microphysics
// (DRV:98-176), precip_from_MPAS (DRV:503-564), microphysics_from_MPAS (PI:598-823), wsm6 (DRV:437-461, then
// physics/module_mp_wsm6.hpp), precip_to_MPAS (DRV:567-653), microphysics_to_MPAS (PI:826-1138).
// With l_diags (the step before a diagnostics alarm, physics_timetracker MG:365-372), after wsm6: 
// compute_radar_reflectivity (DRV:656-795, mp_wsm6: refl10cm_wsm6 of physics/mp_wsm6_refl.hpp) and compute_relhum
// (DRV:798-850, with RSLF / RSIF of physics/mpas_atmphys_functions.F:156-217, the functions the reference
// executable calls: __mpas_atmphys_functions_MOD_rslf / _rsif from driver_microphysics), DRV:467-482.
// With l_acrain (config_bucket_update, physics_timetracker MG:342-350) precip_to_MPAS rolls rainnc over
// config_bucket_rainnc into i_rainnc (DRV:625-629). With has_reqc = has_reqi = has_reqs = 1 (config_microp_re) the
// wrapper sets re_cloud / re_ice / re_snow (mp_wsm6_effectRad_run, physics/module_mp_wsm6.hpp).
#include <string>
#include <vector>

#include "core/field.hpp"
#include "core/precision.hpp"
#include "physics/mp_wsm6.hpp"
#include "physics/mp_thompson.hpp"
#include "physics/mp_wsm6_refl.hpp"

namespace cppmpas::phys {

// The pool arrays driver_microphysics reads or writes for WSM6 (Registry names), and the module variables of
// mpas_atmphys_vars it uses.
struct MicrophysicsPools {
  int nVertLevels = 0;
  // mesh
  FView<const real> zgrid, zz;
  // state, time level 2 (mpas_atm_time_integration.F:2806-2817 calls the driver with time_lev = 2)
  FView<real> rho_zz, theta_m, scalars;  // scalars (num_scalars, nVertLevels, nCells+1)
  FView<const real> w;
  int index_qv = 0, index_qc = 0, index_qr = 0, index_qi = 0, index_qs = 0, index_qg = 0;
  // diag
  FView<real> exner, pressure_p, rtheta_p, surface_pressure;
  FView<const real> pressure_base, exner_base, rtheta_base;
  // tend
  FView<real> rt_diabatic_tend, tend_sfc_pressure;
  // diag_physics
  FView<real> dtheta_dt_mp, precipw, rainnc, rainncv, snownc, snowncv, graupelnc, graupelncv, sr;
  FView<real> rainprod, evapprod, re_cloud, re_ice, re_snow;
  // tend_physics
  FView<real> rthmpten, rqvmpten, rqcmpten, rqrmpten, rqimpten, rqsmpten, rqgmpten;
  int mp_top_level = 0;
  // mpas_atmphys_vars
  real dt_dyn = 0, dt_microp = 0;
  int has_reqc = 0, has_reqi = 0, has_reqs = 0;
  bool l_diags = false, l_acrain = false;
  // with l_acrain: diag_physics i_rainnc (nCells+1) and config_bucket_rainnc (DRV:592-593)
  FView<int> i_rainnc;
  real config_bucket_rainnc = 0;
  // with l_diags: diag relhum (nVertLevels, nCells+1), diag_physics refl10cm (nVertLevels, nCells+1),
  // refl10cm_max, refl10cm_1km, refl10cm_1km_max (nCells+1), and mp_wsm6_init's radar tables
  FView<real> relhum, refl10cm, refl10cm_max, refl10cm_1km, refl10cm_1km_max;
  const wsm6::Wsm6Radar* radar = nullptr;
  // mp_thompson: the number concentrations ni, nr (state scalars), diag_physics nt_c / mu_c (nCells+1, set by
  // init_thompson_clouddroplets_forMPAS), tend_physics rnimpten / rnrmpten, n_microp (mpas_atmphys_manager.F:689-694)
  int index_ni = 0, index_nr = 0;
  FView<const real> nt_c, mu_c;
  FView<real> rnimpten, rnrmpten;
  int n_microp = 1;
  // mp_thompson_aerosols: the scalars nc, nifa, nwfa, diag_physics nifa2d / nwfa2d (nCells+1), tend_physics rncmpten,
  // rnifampten, rnwfampten
  bool aero = false;
  int index_nc = 0, index_nifa = 0, index_nwfa = 0;
  FView<real> nifa2d, nwfa2d, rncmpten, rnifampten, rnwfampten;
};

// physics/mpas_atmphys_functions.F:156-186 RSLF and :188-218 RSIF (liquid / ice saturation mixing ratio); the
// object code's MAX(-80., T-273.16) is maxsd (x > -80 ? x : -80) and MIN(ESL, P*0.15) minsd (ESL < P*0.15 ? ESL :
// P*0.15), no FMA
CPPMPAS_HD real rslf(real p, real t);
CPPMPAS_HD real rsif(real p, real t);

// DRV:317-500 for mp_thompson on cells its..ite (physics/mpas_atmphys_microphysics_thompson.cpp): allocate_microphysics
// (DRV:98-176), precip_from_MPAS (DRV:503-564), microphysics_from_MPAS (PI:598-823 with ni, nr, nt_c, mu_c and
// rnimpten / rnrmpten), n_microp calls of mp_gt_driver (DRV:378-398; module_mp_thompson.F:1001-1387), with l_diags
// compute_radar_reflectivity (DRV:738-791, calc_refl10cm) and compute_relhum (DRV:798-850), precip_to_MPAS
// (DRV:567-653), microphysics_to_MPAS (PI:826-1138 with ni, nr and their tendencies). tv: thompson_init's tables
// (physics/mp_thompson_init.hpp). With has_reqc = has_reqi = has_reqs = 1 (config_microp_re) mp_gt_driver sets
// re_cloud / re_ice / re_snow after each substep (thompson::calc_effectRad). With l_acrain precip_to_MPAS rolls rainnc
// over config_bucket_rainnc into i_rainnc (DRV:625-629), as for WSM6.
void driver_microphysics_thompson(const thompson::ThompsonView& tv, MicrophysicsPools& m, int its, int ite);

// physics_run_init's cloud microphysics time step (mpas_atmphys_manager.F:685-694): dt_microp = dt_dyn and
// n_microp = 1, but 90 s sub-steps for mp_thompson / mp_thompson_aerosols: n_microp = max(nint(dt_dyn/90), 1),
// dt_microp = dt_dyn / n_microp, dt_dyn itself when dt_dyn <= dt_microp
void microp_timestep(const std::string& microp_scheme, real dt_dyn, real& dt_microp, int& n_microp);

// init_thompson_clouddroplets_forMPAS (mpas_atmphys_init_microphysics.F:48-89): nt_c and mu_c of cells
// 1..nCellsSolve from the land mask (nt_c keeps its value where landmask is neither 0 nor 1)
void init_thompson_clouddroplets_forMPAS(int nCellsSolve, FView<const int> landmask, FView<real> nt_c, FView<real> mu_c);

// init_thompson_aerosols_forMPAS (mpas_atmphys_init_microphysics.F:95-253) after table_ccnAct (physics/
// mp_thompson_init.hpp), on a cold start: when nwfa (nifa) is 0 on every level of cells 1..nCellsSolve (an init file
// without GOCART aerosols), MPAS's exponential profile of CCN (IN) with height; then nwfa2d from the lowest level's
// nwfa and nifa2d = 0. scalars: the state's time level 1 (mpas_atm_core.F:594, after the time levels were
// initialised). The reference object vectorises the k = 3 .. nVertLevels loops in _ZGVbN2v_exp pairs from k = 3 (the
// odd last level scalar); level 1 takes the scalar exp of level 2's argument (MPAS's code writes hgt(2) there), which
// gfortran evaluates once for levels 1 and 2. Returns true when nwfa or nifa of the init is kept (the "climatological
// GOCART data" branch, IM:178-180, 209-211).
bool init_thompson_aerosols_forMPAS(int nCellsSolve, int nVertLevels, FView<const real> zgrid, FView<const real> zz,
                                    FView<const real> areaCell, FView<const real> rho_zz, FView<real> scalars,
                                    int index_nifa, int index_nwfa, FView<real> nwfa2d, FView<real> nifa2d,
                                    std::vector<std::string>& log);

// A restart cannot tell the GOCART aerosols of the init from MPAS's profiles (init_thompson_aerosols_forMPAS returns at
// do_restart, IM:140-142), but nwfa2d, which the run never changes, keeps the lowest level's nwfa of the cold start
// (IM:239-247: nwfa(1) * 0.000196 * airmass * 0.5e-10). With MPAS's profile, nwfa(1) is a function of the mesh alone
// (zgrid), so nwfa2d over the same expression with the checkpoint's airmass is the ratio of the cold start's airmass
// to the checkpoint's, which stays near 1 (the lowest level's density). Returns that ratio's minimum and maximum over
// cells 1..nCellsSolve of every rank (the profile in double; it only has to tell a profile from a climatology).
void aerosol_emission_profile_ratio(int nCellsSolve, FView<const real> zgrid, FView<const real> zz,
                                    FView<const real> areaCell, FView<const real> rho_zz, FView<const real> nwfa2d,
                                    double& ratio_min, double& ratio_max);

// DRV:317-500 for mp_wsm6 on cells its..ite. params: module_mp_wsm6::mpas_wsm6_params() (init_microphysics).
void driver_microphysics_wsm6(const wsm6::Wsm6Params<real>& params, MicrophysicsPools& m, int its, int ite);

}  // namespace cppmpas::phys
