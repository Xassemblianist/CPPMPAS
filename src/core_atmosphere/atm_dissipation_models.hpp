// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The LES dissipation models of MPAS-Atmosphere v8.4.2: src/core_atmosphere/dynamics/mpas_atm_dissipation_models.F
// (DM) with config_les_model = '3d_smagorinsky' or 'prognostic_1.5_order', and their calls in atm_compute_dyn_tend
// (src/core_atmosphere/dynamics/mpas_atm_time_integration.F, TI:6371-6388, 6582-6601, 6725-6740, 6881-6903).
//
// - les_model_from_string / les_surface_from_string (DM:57-116);
// - calculate_n2 (DM:464-575): the squared Brunt-Vaisala frequency bn2 (dry, or moist after Durran and Klemp 1982
//   where qc >= 1e-5);
// - les_models (DM:208-460): eddy_visc_horz, eddy_visc_vert, the 4th-order filter coefficients, and for
//   prognostic_1.5_order the bound tke >= 0 (in place, state time level 2), prandtl_3d_inv and the tke tendency;
// - the LES parts of the dissipation routines (atm_dissipation.cpp calls them where MPAS has them): the vertical
//   turbulent fluxes of u (DM:888-940), w (DM:1121-1147), theta_m and, with config_mix_scalars, every scalar
//   (DM:1472-1599), and the horizontal scalar mixing of config_mix_scalars (DM:1334-1409).
//
// Verified against MPAS (cppmpas-data SCLES, SCTKE: the supercell with config_physics_suite = 'none' and Kessler;
// check_les_supported names the refusals): '3d_smagorinsky' with config_les_surface = 'none' and
// config_mix_scalars = false; 'prognostic_1.5_order' with config_les_surface = 'specified' (the namelist's heat and
// moisture fluxes and drag coefficient) and config_mix_scalars = true. config_les_surface = 'varying' reads the
// surface layer's ustm, hfx and qfx (TI:5965-5981): refused.
//
// Reference object code (bin/atmosphere_model of the mpas-build asset 153c7206...; gfortran 14.2 -O3, no -march, no
// FMA): calculate_n2 (0x25eff0) calls exp@plt (scalar, once per level of DM:512-526, k loop not vectorised); its
// DM:529-562 loop is 2-lane SSE2 (mulpd, divpd, ...: per element the Fortran operations). les_models (0x260410) calls
// pow@plt for ((config_len_disp**2)*delta_z)**(1./3.) (exponent 0.3333333333333333) and scalars(tke)**(1.5) (1.5),
// sqrt as sqrtsd / sqrtpd, min / max as minsd / maxsd; the bound tke = max(0., tke) is maxsd with tke as the
// destination (0x2618e9: tke > 0 ? tke : 0). gfortran writes shear_production + buoyancy as shear - eddy_visc_v*bn2
// and dissipation as (c_dissipation*tke**1.5)/diss_length subtracted (0x262755-0x26278d), which is the Fortran
// value (IEEE negation is exact); 1.9*c_k and max(0., 0.93 - 1.9*c_k) are folded (0.475, 0.45500000000000007).
// The u, w and scalar routines have no libm call on these paths but sqrt (DM:915). Each loop over cells or edges is a
// kernel (core/backend.hpp), one thread per element with MPAS's k and neighbour loops inside; the per-column work
// arrays (dudx ... d_23, turb_vflux, ...) are the thread's own columns.
#include <string>
#include <vector>

#include "core/mesh.hpp"

namespace cppmpas {

// DM:30-38
inline constexpr int LES_INVALID_OPT = -1;
inline constexpr int LES_MODEL_NONE = 0, LES_MODEL_3D_SMAGORINSKY = 1, LES_MODEL_PROGNOSTIC_15_ORDER = 2;
inline constexpr int LES_SURFACE_NONE = 0, LES_SURFACE_SPECIFIED = 1, LES_SURFACE_VARYING = 2;

// DM:57-78 and DM:95-116 (trim: the namelist reader keeps no trailing blanks)
int les_model_from_string(const std::string& s);
int les_surface_from_string(const std::string& s);

// The LES options of the namelist (Registry.xml:149-172) as atm_compute_dyn_tend reads them (TI:5909-5913).
struct LesConfig {
  std::string config_les_model = "none", config_les_surface = "none";
  real config_surface_heat_flux = 0, config_surface_moisture_flux = 0, config_surface_drag_coefficient = 0;
  int model = LES_MODEL_NONE, surface = LES_SURFACE_NONE;  // TI:6068-6069
};
// Reads the options from effective_namelist's values (key -> normalised value).
LesConfig read_les_config(const std::string& namelist_path);

// Refuses every LES configuration without a verified port (Error naming it). mix_scalars: config_mix_scalars;
// the others are the dycore options the LES path depends on.
struct LesContext {
  bool mix_scalars = false, mix_full = true, split_dynamics_transport = false, kessler = false;
  std::string physics_suite;
};
void check_les_supported(const LesConfig& c, const LesContext& x);

// The diag fields of the LES path (Registry.xml:1996-2006: eddy_visc_vert, prandtl_3d_inv, bn2; eddy_visc_horz is
// the dycore's) and index_tke, allocated by les_allocate at the first LES step.
struct LesFields {
  FArray<real> eddy_visc_vert, prandtl_3d_inv, bn2;
  int index_tke = 0, index_qc = 0;
};
void les_allocate(const Mesh& m, const std::vector<std::string>& scalar_names, LesFields& les);

// TI:6371-6388: calculate_n2 then les_models, cellStart..cellEnd = every cell. theta_m, w, rho_zz, scalars: state
// time level 2 (scalars(index_tke) is bounded in place); u: state time level 2; v, uReconstructZonal /
// Meridional, exner, pressure_base, pressure_p: diag; qtot: atm_time_integration's module array. h_mom_eddy_visc4 and
// h_theta_eddy_visc4 are set (DM:274-275).
void les_eddy_viscosities(const Mesh& m, const LesConfig& c, LesFields& les, int dynamics_substep, real c_s,
                          real config_len_disp, real invDt, real config_visc4_2dsmag, int index_qv,
                          const FArray<real>& theta_m, const FArray<real>& exner, const FArray<real>& pressure_b,
                          const FArray<real>& pp, const FArray<real>& qtot, const FArray<real>& u,
                          const FArray<real>& v, const FArray<real>& uCell, const FArray<real>& vCell,
                          const FArray<real>& w, const FArray<real>& rho_zz, FArray<real>& scalars,
                          FArray<real>& tend_scalars, FArray<real>& eddy_visc_horz, real& h_mom_eddy_visc4,
                          real& h_theta_eddy_visc4);

// What the dissipation routines read on the LES path (atm_dissipation.hpp DissipationArgs::les): the options, the
// LES fields and the arrays MPAS passes them that the non-LES path does not read.
struct LesDissipation {
  int model = LES_MODEL_NONE, surface = LES_SURFACE_NONE;
  real config_surface_drag_coefficient = 0, config_surface_heat_flux = 0, config_surface_moisture_flux = 0;
  bool mix_scalars = false;
  int dynamics_substep = 1, index_qv = 1;
  const LesFields* les = nullptr;
  const FArray<real>* v = nullptr;           // diag v (DM:915)
  const FArray<real>* divergence = nullptr;  // diag divergence (DM:1133)
  const FArray<real>* rho_zz = nullptr;      // state rho_zz, time level 2 (DM:902-905, 1131, 1515-1516)
  const FArray<real>* scalars = nullptr;     // state scalars, time level 2
  FArray<real>* tend_scalars = nullptr;      // tend scalars_tend
};

// DM:888-940: the vertical turbulent flux of u, edgeSolveStart..edgeSolveEnd
void u_dissipation_les(const Mesh& m, const LesDissipation& l, const FArray<real>& u, const FArray<real>& rho_edge,
                       FArray<real>& tend_u_euler);
// DM:1121-1147: the vertical turbulent flux of w, cellSolveStart..cellSolveEnd
void w_dissipation_les(const Mesh& m, const LesDissipation& l, const FArray<real>& w, const FArray<real>& rho_zz,
                       FArray<real>& tend_w_euler);
// DM:1334-1409: horizontal 2nd- and 4th-order mixing of every scalar (config_mix_scalars, dynamics_substep 1);
// delsq_theta is the scratch MPAS reuses
void scalar_mixing_horizontal(const Mesh& m, const LesDissipation& l, real prandtl_inv, real h_theta_eddy_visc4,
                              const FArray<real>& rho_edge, const FArray<real>& eddy_visc_horz,
                              FArray<real>& delsq_theta);
// DM:1472-1599: the vertical turbulent fluxes of theta_m and (config_mix_scalars) of every scalar
void scalar_dissipation_les(const Mesh& m, const LesDissipation& l, real prandtl_inv, const FArray<real>& theta_m,
                            const FArray<real>& rho_zz, FArray<real>& tend_theta_euler);

}  // namespace cppmpas
