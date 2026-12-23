// SPDX-License-Identifier: GPL-3.0-or-later
// atm_srk3 and the routines it calls (src/core_atmosphere/dynamics/mpas_atm_time_integration.F, TI) on the path of
// the mountain-wave and JW baroclinic-wave references; see atm_dycore.hpp. Statement by statement: MPAS's loop order, operation order and
// parenthesisation (Fortran evaluates a*b*c/d as ((a*b)*c)/d, -a*b as -(a*b)), integer powers as multiplies.
// Every loop over cells / edges / vertices is a kernel (core/backend.hpp parallel_for): one thread per element, the k
// loop and the neighbour loops inside the thread in MPAS's order; the work arrays MPAS allocates per routine are the
// thread's own (Column), so the CPU and the GPU build run the same statements on the same values.
//
// Reference object code (objdump -d of bin/atmosphere_model, mpas-build asset 153c7206..., gfortran 14.2 -O3, no
// -march): no FMA and no ymm register in any of these routines; their only libm / libmvec calls are
//  * atm_recover_large_step_variables_work (0x125d40, called through the .constprop.0 clone 0x1271d0, which only
//    drops the unused configs argument): the rk_step 3 k loop is vectorised for nVertLevels >= 2 (0x126d67: cmp $1,
//    je to the scalar loop for nVertLevels = 1 only; explicit-shape arrays, no alias versioning), 2-lane from k = 1
//    with unaligned movupd loads and no alignment peel, levels (1,2), (3,4), ... calling _ZGVbN2vv_pow (0x126ed3);
//    an odd last level (or nVertLevels = 1) calls pow@plt (0x127016). (atm_init_coupled_diagnostics differs: its
//    loop is versioned and vectorised only for nVertLevels >= 3, 0x104120.)
//  * atm_compute_dyn_tend_work (0x109430): the reference_u of TI:6547, in the j loop over edgesOnEdge unrolled by 2
//    (see coriolis_reference below): sincos@plt (0x10b2cf, 0x10b69d, 0x10b905), _ZGVbN2v_cos / _ZGVbN2v_sin
//    (0x10b543-0x10b575).
#include "core_atmosphere/atm_dycore.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <optional>

#include "core/error.hpp"
#include "core/halo.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/par.hpp"
#include "core/timers.hpp"
#include "core_atmosphere/atm_advance_scalars.hpp"
#include "core_atmosphere/atm_dissipation.hpp"
#include "core_atmosphere/atm_init.hpp"
#include "core_atmosphere/atm_iau.hpp"
#include "core_atmosphere/atm_views.hpp"
#include "operators/vector_reconstruct.hpp"

namespace cppmpas {

namespace {

// src/framework/mpas_constants.F:43-56 (folded with one correctly rounded operation per node, as gfortran does)
constexpr real rgas = real(287.0);
constexpr real rv = real(461.6);
constexpr real cp = real(7.0) * rgas / real(2.0);
constexpr real rvord = rv / rgas;
constexpr real gravity = real(9.80616);
constexpr real prandtl = real(1.0);

// flux4 / flux3 statement functions (TI:6303-6308): ua*(...)/12.0 is (ua*(...))/12.0
CPPMPAS_HD inline real flux4(real q_im2, real q_im1, real q_i, real q_ip1, real ua) {
  return ua * (real(7.) * (q_i + q_im1) - (q_ip1 + q_im2)) / real(12.0);
}
CPPMPAS_HD inline real flux3(real q_im2, real q_im1, real q_i, real q_ip1, real ua, real coef3) {
  return flux4(q_im2, q_im1, q_i, q_ip1, ua) + coef3 * std::fabs(ua) * ((q_ip1 - q_im2) - real(3.) * (q_i - q_im1)) / real(12.0);
}

// sign(1.0_RKIND, x) is copysign(1.0, x) in gfortran (-0.0 gives -1.0)
CPPMPAS_HD inline real sign1(real x) { return std::copysign(real(1.0), x); }

}  // namespace

// The dycore options whose values differ between the references (the namelist table accepts each value of each one),
// and the whole set each reference runs with (effective_namelist's spellings). Every physics reference (RG, RGCP and
// their cases) runs RG's set, the Registry defaults (Registry.xml:99-312, 417); MW, JW and SC (with SCLES and SCTKE)
// have their own. A value of one set with the others of another (e.g. MW's 2d_fixed mixing
// with a physics suite, or JW's damping with MW's mixing) has no run that verifies it.
const char* const kDycoreSetOptions[] = {
    "config_split_dynamics_transport", "config_number_of_sub_steps", "config_dynamics_split_steps",
    "config_h_mom_eddy_visc2",         "config_v_mom_eddy_visc2",    "config_h_theta_eddy_visc2",
    "config_v_theta_eddy_visc2",       "config_horiz_mixing",        "config_scalar_advection",
    "config_monotonic",                "config_coef_3rd_order",      "config_mix_full",
    "config_epssm",                    "config_h_scalewithmesh",     "config_zd",
    "config_xnutr",                    "config_print_global_minmax_sca"};
const std::vector<std::pair<std::string, std::vector<std::string>>> kDycoreSets = {
    {"RG", {"true", "4", "3", "0.0", "0.0", "0.0", "0.0", "2d_smagorinsky", "true", "true", "0.25", "true", "0.0",
            "true", "22000.0", "0.2", "false"}},
    {"MW", {"false", "6", "1", "10.0", "10.0", "10.0", "10.0", "2d_fixed", "false", "true", "0.25", "true", "0.1",
            "false", "10500.0", "0.1", "false"}},
    {"JW", {"false", "6", "1", "0.0", "0.0", "0.0", "0.0", "2d_smagorinsky", "false", "false", "1.0", "true", "0.1",
            "true", "22000.0", "0.0", "false"}},
    {"SC", {"false", "6", "1", "500.0", "500.0", "500.0", "500.0", "2d_fixed", "true", "true", "0.25", "false", "0.1",
            "false", "20000.0", "0.0", "true"}}};

// ---------------------------------------------------------------------------------------------------------------
DycoreConfig read_dycore_config(const std::string& namelist_path, const InitConfig& init_cfg) {
  const auto kv = effective_namelist(namelist_path);
  auto get = [&](const char* k) -> const std::string& {
    const auto it = kv.find(k);
    if (it == kv.end()) throw Error(std::string("read_dycore_config: option ") + k + " is not in the Registry table");
    return it->second;
  };
  auto r = [&](const char* k) { return c_strtoreal(get(k)); };  // RKIND options (strtod / strtof)
  auto i = [&](const char* k) { return static_cast<int>(std::strtol(get(k).c_str(), nullptr, 10)); };
  auto l = [&](const char* k) { return get(k) == "true"; };
  DycoreConfig c;
  c.config_time_integration = get("config_time_integration");
  c.config_time_integration_order = i("config_time_integration_order");
  c.config_dt = init_cfg.config_dt;
  c.config_split_dynamics_transport = l("config_split_dynamics_transport");
  c.config_number_of_sub_steps = i("config_number_of_sub_steps");
  c.config_dynamics_split_steps = i("config_dynamics_split_steps");
  c.config_h_mom_eddy_visc2 = r("config_h_mom_eddy_visc2");
  c.config_h_mom_eddy_visc4 = r("config_h_mom_eddy_visc4");
  c.config_v_mom_eddy_visc2 = r("config_v_mom_eddy_visc2");
  c.config_h_theta_eddy_visc2 = r("config_h_theta_eddy_visc2");
  c.config_h_theta_eddy_visc4 = r("config_h_theta_eddy_visc4");
  c.config_v_theta_eddy_visc2 = r("config_v_theta_eddy_visc2");
  c.config_horiz_mixing = get("config_horiz_mixing");
  c.config_les_model = get("config_les_model");
  c.config_len_disp = init_cfg.config_len_disp;  // as atm_core_init left it (mpas_atm_core.F:155-201)
  c.config_visc4_2dsmag = r("config_visc4_2dsmag");
  c.config_mix_scalars = l("config_mix_scalars");
  c.config_del4u_div_factor = r("config_del4u_div_factor");
  c.config_scalar_advection = l("config_scalar_advection");
  c.config_positive_definite = l("config_positive_definite");
  c.config_monotonic = l("config_monotonic");
  c.config_coef_3rd_order = init_cfg.config_coef_3rd_order;
  c.config_smagorinsky_coef = r("config_smagorinsky_coef");
  c.config_mix_full = l("config_mix_full");
  c.config_h_ScaleWithMesh = init_cfg.config_h_ScaleWithMesh;
  c.config_smdiv = r("config_smdiv");
  c.config_apvm_upwinding = init_cfg.config_apvm_upwinding;
  c.config_mpas_cam_coef = r("config_mpas_cam_coef");
  c.config_rayleigh_damp_u = l("config_rayleigh_damp_u");
  c.config_apply_lbcs = l("config_apply_lbcs");
  c.config_relax_zone_divdamp_coef = r("config_relax_zone_divdamp_coef");
  c.config_IAU_option = get("config_iau_option");
  c.config_IAU_window_length_s = r("config_iau_window_length_s");
  c.config_physics_suite = get("config_physics_suite");
  c.config_microp_scheme = get("config_microp_scheme");
  c.config_convection_scheme = get("config_convection_scheme");
  c.config_pbl_scheme = get("config_pbl_scheme");
  c.config_radt_lw_scheme = get("config_radt_lw_scheme");
  c.config_radt_sw_scheme = get("config_radt_sw_scheme");
  c.config_radt_cld_scheme = get("config_radt_cld_scheme");
  c.config_lsm_scheme = get("config_lsm_scheme");
  c.config_sfclayer_scheme = get("config_sfclayer_scheme");
  c.config_gwdo_scheme = get("config_gwdo_scheme");
  c.config_oml1d = l("config_oml1d");
  c.config_urban_physics = l("config_urban_physics");
  c.physics_option_changed = get("config_radt_cld_overlap") != "maximum_random" ||
                             get("config_radt_cld_dcorrlen") != "constant" || r("config_microphysics_top") != real(45000.) ||
                             i("config_n_microp") != 1 || get("config_greeness_update") != "24:00:00";
  c.config_calendar_type = get("config_calendar_type");
  c.config_do_restart = init_cfg.config_do_restart;
  {
    std::vector<std::string> v;
    for (const char* k : kDycoreSetOptions) v.push_back(get(k));
    for (const auto& [name, values] : kDycoreSets)
      if (v == values) c.dycore_option_set = name;
  }
  c.les = read_les_config(namelist_path);  // TI:5909-5913, 6068-6069
  return c;
}

bool fp32_suite_owned_cells_verified(int nranks, bool lbcs, int n_solve) {
  if (n_solve < 18) return false;
  const int tail = n_solve % 4;
  if (nranks == 1) return lbcs ? tail == 1 : tail == 2;
  if (nranks == 2) return !lbcs && tail == 1;
  if (nranks == 4) return lbcs ? (tail == 1 || tail == 2) : (tail == 0 || tail == 1);
  return false;
}

bool fp32_kessler_mesh_verified(int nranks, int n_solve, int nVertLevels) {
  return (nranks == 1 || nranks == 2 || nranks == 4) && n_solve >= 4 && n_solve % 4 == 0 && nVertLevels == 40;
}

void check_dycore_supported(const DycoreConfig& c, const Mesh& m, const State& s) {
  auto no = [](const std::string& what) { throw Error("dycore: " + what + " has no verified port"); };
  if (c.config_time_integration != "SRK3") no("config_time_integration = '" + c.config_time_integration + "'");  // TI:1828
  if (c.config_time_integration_order != 2)  // TI:2066, 2210 (order 3 not verified)
    no("config_time_integration_order = " + std::to_string(c.config_time_integration_order));
  // split dynamics-transport (TI:2054-2061, 2674-2700): RG's dynamics_split_steps = 3
  if (c.config_split_dynamics_transport && c.config_dynamics_split_steps < 1) no("config_dynamics_split_steps < 1");
  if (c.config_scalar_advection) check_advance_scalars_supported(c, m);  // TI:2504-2507 (SC)
  if (c.config_positive_definite) no("config_positive_definite = true");
  if (c.config_horiz_mixing != "2d_fixed" && c.config_horiz_mixing != "2d_smagorinsky")  // TI:6346, 6354
    no("config_horiz_mixing = '" + c.config_horiz_mixing + "'");
  // == 0 tests also refuse a NaN, which the Fortran > 0 tests would let through untested
  if (!(c.config_mpas_cam_coef == real(0.0))) no("config_mpas_cam_coef != 0 (TI:6390)");
  if (c.config_rayleigh_damp_u) no("config_rayleigh_damp_u = true (TI:6608)");
  if (!(c.config_h_mom_eddy_visc4 == real(0.0))) no("config_h_mom_eddy_visc4 != 0 (DM:728, 1073)");
  if (!(c.config_h_theta_eddy_visc4 == real(0.0))) no("config_h_theta_eddy_visc4 != 0 (DM:1306)");
  if (!(c.config_apvm_upwinding > real(0.0))) no("config_apvm_upwinding <= 0 (TI:7372 not taken)");
  for (const real x : {c.config_dt, c.config_len_disp, c.config_smdiv, c.config_coef_3rd_order, c.config_h_theta_eddy_visc2,
                       c.config_v_mom_eddy_visc2, c.config_v_theta_eddy_visc2, c.config_smagorinsky_coef,
                       c.config_visc4_2dsmag, c.config_del4u_div_factor, c.config_apvm_upwinding})
    if (!std::isfinite(x)) no("a namelist real that is not finite");
  // vertical mixing: > 0 (MW, DM:816, 1102, 1414) or 0 (JW, not taken); no reference has a negative value
  if (!(c.config_v_mom_eddy_visc2 >= real(0.0))) no("config_v_mom_eddy_visc2 < 0");
  if (!(c.config_v_theta_eddy_visc2 >= real(0.0))) no("config_v_theta_eddy_visc2 < 0");
  // limited area (TI:2300-2351, 2442-2485, 2592-2609, 2688-2717, 2828-2878; atm_boundaries.hpp): verified with the
  // split transport (RGL); the LBC branches of the coupled transport (TI:2509-2537) are ported but not verified
  if (c.config_apply_lbcs && !c.config_split_dynamics_transport)
    no("config_apply_lbcs = true with config_split_dynamics_transport = false (TI:2509-2537)");
  if (c.config_apply_lbcs && !c.config_scalar_advection)
    no("config_apply_lbcs = true with config_scalar_advection = false");
  // IAU (TI:2166-2174, core_atmosphere/atm_iau.hpp): 'on' as RGIAU verifies it
  check_iau_supported(c.config_IAU_option, c.config_IAU_window_length_s, c.config_physics_suite, c.config_apply_lbcs);
  // the physics suite: 'none' (the schemes the dycore runs itself: Kessler), 'mesoscale_reference' or
  // 'convection_permitting' with every scheme 'suite' (physics/mpas_atmphys_control.hpp check_physics_supported;
  // atm_srk3 needs the physics hooks)
  const auto off = [](const std::string& x) { return x == "suite" || x == "off"; };
  const bool cp = c.config_physics_suite == "convection_permitting";
  const bool suite = c.config_physics_suite == "mesoscale_reference" || cp;
  if (c.config_physics_suite != "none" && !suite) no("config_physics_suite = '" + c.config_physics_suite + "'");
  const bool kessler = !suite && c.config_microp_scheme == "mp_kessler";  // TI:2806 (SC, atm_microphysics.cpp)
#if defined(CPPMPAS_SINGLE_PRECISION)
  // The FP32 build (MPAS PRECISION=single, docs/FP32_PLAN.md) runs only what the single-precision references verify:
  // the dycore without physics and without the LES models, the IAU or the lateral boundaries
  auto no32 = [](const std::string& what) {
    throw Error("dycore: " + what + " has no verified port in the FP32 build (MPAS PRECISION=single)");
  };
  // the single scheme changes of mesoscale_reference the single-precision references verify, one at a time on RG's
  // package: Kain-Fritsch (RGKF, mpas842-sgl-rgkf-002), the original Tiedtke (RGTDK, mpas842-sgl-rgtdk-002), Noah-MP
  // (RGNMP, mpas842-sgl-rgnmp-002), the original MM5 surface layer (RGSFC, mpas842-sgl-rgsfc-002), Thompson's cloud
  // fraction (RGCFT, mpas842-sgl-rgcft-002), the CAM radiation (RGCAM, mpas842-sgl-rgcam-002)
  // convection_permitting (RGCP) with the single changes its single-precision references verify, one at a time on
  // RGCP24's package: Kain-Fritsch, the original and the New Tiedtke (RGCPKF, RGCPTDK: mpas842-sgl-rgcpkftdk-002;
  // RGCPNTK), Noah-MP (RGCPNMP: rgcpntknmp-002), Thompson's cloud fraction and the aerosol-aware Thompson (RGCPCFT,
  // RGCPTHA: rgcpcfttha-002), the CAM radiation (RGCPCAM, rgcpcam-002), the convection, GWDO or cloud fraction 'off'
  // (RGCPOFF, rgcpovoff-002), and the PBL / surface-layer pairs YSU with the revised or the original MM5 surface layer
  // (RGCPYSU, RGCPYSO: mpas842-sgl-rgcpys-002); with mesoscale_reference also MYNN (RGMYNN: rgmynn-002, below)
  auto fp32_single_change = [&c, cp](const std::string* x) {
    if (cp) {
      if (*x == "off")
        return x == &c.config_convection_scheme || x == &c.config_gwdo_scheme || x == &c.config_radt_cld_scheme;
      if (x == &c.config_convection_scheme)
        return *x == "cu_kain_fritsch" || *x == "cu_tiedtke" || *x == "cu_ntiedtke";
      if (x == &c.config_lsm_scheme) return *x == "sf_noahmp";
      if (x == &c.config_radt_cld_scheme) return *x == "cld_fraction_thompson";
      if (x == &c.config_microp_scheme) return *x == "mp_thompson_aerosols";
      if (x == &c.config_radt_lw_scheme) return *x == "cam_lw";
      if (x == &c.config_radt_sw_scheme) return *x == "cam_sw";
      if (x == &c.config_pbl_scheme) return *x == "bl_ysu";  // RGCPYSU, RGCPYSO
      if (x == &c.config_sfclayer_scheme)
        return c.config_pbl_scheme == "bl_ysu" && (*x == "sf_monin_obukhov_rev" || *x == "sf_monin_obukhov");
      return false;
    }
    // the convection, the GWDO or the cloud fraction 'off' (RGOFF, mpas842-sgl-rgoff-002)
    if (*x == "off")
      return x == &c.config_convection_scheme || x == &c.config_gwdo_scheme || x == &c.config_radt_cld_scheme;
    if (x == &c.config_convection_scheme) return *x == "cu_kain_fritsch" || *x == "cu_tiedtke";
    if (x == &c.config_lsm_scheme) return *x == "sf_noahmp";
    if (x == &c.config_sfclayer_scheme) return *x == "sf_monin_obukhov";
    if (x == &c.config_radt_cld_scheme) return *x == "cld_fraction_thompson";
    if (x == &c.config_microp_scheme) return *x == "mp_thompson_aerosols";  // RGTHA (mpas842-sgl-rgtha-002)
    if (x == &c.config_gwdo_scheme) return *x == "bl_ugwp_gwdo";  // RGUGWP, RGNGW (mpas842-sgl-rgugwp-002, rgngw-002)
    if (x == &c.config_pbl_scheme) return *x == "bl_mynn";  // RGMYNN (mpas842-sgl-rgmynn-002), MYNN's surface layer
    // the CAM longwave and shortwave radiation (RGCAM, mpas842-sgl-rgcam-002)
    if (x == &c.config_radt_lw_scheme) return *x == "cam_lw";
    if (x == &c.config_radt_sw_scheme) return *x == "cam_sw";
    return false;
  };
  // mesoscale_reference (RG, mpas842-sgl-rg-002) or convection_permitting (RGCP, mpas842-sgl-rgcp-002) with every
  // scheme 'suite' and the options at their defaults, or either suite with one of the single changes above
  if (suite) {
    for (const std::string* x : {&c.config_microp_scheme, &c.config_convection_scheme, &c.config_pbl_scheme,
                                 &c.config_gwdo_scheme, &c.config_radt_lw_scheme, &c.config_radt_sw_scheme,
                                 &c.config_radt_cld_scheme, &c.config_sfclayer_scheme, &c.config_lsm_scheme})
      if (*x != "suite" && !fp32_single_change(x))
        no32("a scheme other than 'suite' with config_physics_suite = '" + c.config_physics_suite + "'");
    // the 1-d ocean mixed layer (RGOML, mpas842-sgl-rgoml-002) and the urban physics with Noah-MP (RGURB,
    // mpas842-sgl-rgurb-002) are verified
    if (c.physics_option_changed)
      no32("config_radt_cld_overlap, config_radt_cld_dcorrlen, config_microphysics_top, config_n_microp or "
           "config_greeness_update off its default");
  }
  // the LES models: SCLES, SCTKE (mpas842-sgl-scles-002, sctke-002) as check_les_supported below allows them
  // the lateral boundaries and the IAU: refused before any file is read (tools/cppmpas.cpp run)
#endif
  // the LES models (atm_dissipation_models.hpp check_les_supported), config_mix_scalars with them
  check_les_supported(c.les, LesContext{c.config_mix_scalars, c.config_mix_full, c.config_split_dynamics_transport,
                                        kessler, c.config_physics_suite});
  if (suite) {
    for (const std::string* x : {&c.config_microp_scheme, &c.config_pbl_scheme, &c.config_radt_lw_scheme,
                                 &c.config_radt_sw_scheme, &c.config_sfclayer_scheme})
      if (*x != "suite" && !(x == &c.config_sfclayer_scheme && !cp && *x == "sf_monin_obukhov") &&  // RGSFC
          !(x == &c.config_pbl_scheme && *x == (cp ? "bl_ysu" : "bl_mynn")) &&  // RGCPYSU, RGCPYSO; RGMYNN
          !(x == &c.config_sfclayer_scheme && cp && c.config_pbl_scheme == "bl_ysu" &&
            (*x == "sf_monin_obukhov_rev" || *x == "sf_monin_obukhov")) &&  // RGCPYSU, RGCPYSO
          !((x == &c.config_microp_scheme || x == &c.config_radt_lw_scheme) && *x == "off") &&  // RGXMP, RGXLW, RGCPX*
          !(x == &c.config_microp_scheme && *x == "mp_thompson_aerosols") &&                        // RGTHA, RGCPTHA
          !(x == &c.config_radt_lw_scheme && *x == "cam_lw") &&                                     // RGCAM, RGCPCAM
          !(x == &c.config_radt_sw_scheme && *x == "cam_sw"))
        no("a scheme other than 'suite' with config_physics_suite = '" + c.config_physics_suite + "'");
    // either suite with the Noah-MP land surface (RGNMP, RGCPNMP): physics/mpas_atmphys_control.hpp
    // and with the land surface off (RGXLSM, RGCPXLSM)
    if (c.config_lsm_scheme != "suite" && c.config_lsm_scheme != "sf_noahmp" && c.config_lsm_scheme != "off")
      no("a scheme other than 'suite' with config_physics_suite = '" + c.config_physics_suite + "'");
    // either suite with the convection, the GWDO or the cloud fraction 'off' (the canonical spelling of namelist.cpp
    // canonical_physics; RGOFF, RGCPOFF): physics/mpas_atmphys_control.hpp check_physics_supported
    for (const std::string* x : {&c.config_convection_scheme, &c.config_gwdo_scheme, &c.config_radt_cld_scheme})
      if (*x != "suite" && *x != "off" &&
          !(x == &c.config_convection_scheme && (*x == "cu_kain_fritsch" || *x == "cu_tiedtke")) &&  // RGKF, RGTDK, RGCPKF, RGCPTDK
          !(x == &c.config_convection_scheme && cp && *x == "cu_ntiedtke") &&                       // RGCPNTK
          !(x == &c.config_radt_cld_scheme && *x == "cld_fraction_thompson") &&  // RGCFT, RGCPCFT
          !(x == &c.config_gwdo_scheme && !cp && *x == "bl_ugwp_gwdo"))  // RGUGWP, RGNGW
        no("a scheme other than 'suite' with config_physics_suite = '" + c.config_physics_suite + "'");
  } else {
    // mpas_atmphys_control.F:180-190: with the suite 'none', 'suite' is 'off'
    if (!off(c.config_microp_scheme) && !kessler) no("config_microp_scheme = '" + c.config_microp_scheme + "' (TI:2806)");
    if (!off(c.config_convection_scheme)) no("config_convection_scheme = '" + c.config_convection_scheme + "'");
    if (!off(c.config_pbl_scheme)) no("config_pbl_scheme = '" + c.config_pbl_scheme + "'");
    if (!off(c.config_radt_lw_scheme) || !off(c.config_radt_sw_scheme) || !off(c.config_radt_cld_scheme))
      no("radiation schemes");
    // a land-surface or surface-layer scheme makes moist_physics true (mpas_atmphys_control.F:310-318) and runs the
    // physics driver (mpas_atm_core.F:1034-1037); gwdo and oml1d run in it
    if (!off(c.config_lsm_scheme)) no("config_lsm_scheme = '" + c.config_lsm_scheme + "'");
    if (!off(c.config_sfclayer_scheme)) no("config_sfclayer_scheme = '" + c.config_sfclayer_scheme + "'");
    if (!off(c.config_gwdo_scheme)) no("config_gwdo_scheme = '" + c.config_gwdo_scheme + "'");
  }
  // the 1-d ocean mixed layer runs in the physics driver (mpas_atmphys_driver.F:280): with mesoscale_reference only
  // (RGOML; physics/mpas_atmphys_control.hpp check_physics_supported)
  if (c.config_oml1d && (!suite || cp)) no("config_oml1d = true without mesoscale_reference");
  // config_urban_physics = true: read only by Noah-MP's init (RGURB; physics/mpas_atmphys_control.cpp
  // check_physics_supported); without a physics suite no run verifies it
  if (c.config_urban_physics && !suite) no("config_urban_physics = true without a physics suite");
  // the cloud overlap options (RRTMG), config_microphysics_top, config_n_microp and config_greeness_update: with
  // mesoscale_reference only (RGOVL*, RGMPT, RGNMIC, RGGRN; physics/mpas_atmphys_control.cpp check_physics_supported)
  if (c.physics_option_changed && (!suite || cp))
    no("config_radt_cld_overlap, config_radt_cld_dcorrlen, config_microphysics_top, config_n_microp or "
       "config_greeness_update off its default without mesoscale_reference");
  // add_seconds is the gregorian clock (Registry.xml:79-82)
  if (c.config_calendar_type != "gregorian") no("config_calendar_type = '" + c.config_calendar_type + "'");
  // the clock's dt is config_dt through a 9-decimal string (mpas_timekeeping.F:1449-1498): exact for whole seconds
  if (!(c.config_dt > real(0.0)) || c.config_dt != std::floor(c.config_dt) || c.config_dt > real(86400.0))
    no("config_dt that is not a whole number of seconds in 1..86400");
  if (c.config_number_of_sub_steps < 2) no("config_number_of_sub_steps < 2");
  // convection_permitting: Thompson's and MYNN's number concentrations ni, nr (array_group "number") follow the moist
  // group (Registry.xml:1725-1736); either suite with mp_thompson_aerosols (RGTHA, RGCPTHA): ni, nr, nc, nifa, nwfa
  // mesoscale_reference with bl_mynn (RGMYNN): WSM6's scalars and MYNN's ni (the package bl_mynn_in, Registry.xml:
  // 1725-1727)
  const bool tha = suite && c.config_microp_scheme == "mp_thompson_aerosols";
  const bool mynn_mr = suite && !cp && c.config_pbl_scheme == "bl_mynn";
  // either suite with the microphysics off (RGXMP, RGCPXMP): the scalars of the PBL's and the convection's packages,
  // bl_ysu_in / cu_ntiedtke_in qc, qi; bl_mynn_in qc, qi, qs, ni (Registry.xml:1702-1743, core/namelist.cpp
  // active_scalars)
  const bool xmp = suite && c.config_microp_scheme == "off";
  std::vector<std::string> want = xmp     ? (cp ? std::vector<std::string>{"qv", "qc", "qi", "qs", "ni"}
                                                : std::vector<std::string>{"qv", "qc", "qi"})
                                  : tha     ? std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr",
                                                                         "nc", "nifa", "nwfa"}
                                        : cp    ? std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr"}
                                        : mynn_mr ? std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg", "ni"}
                                        : suite ? std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg"}
                                        : kessler ? std::vector<std::string>{"qv", "qc", "qr"}
                                                  : std::vector<std::string>{"qv"};
  if (c.les.model != LES_MODEL_NONE) want.push_back("tke");  // the 'les' package (Registry.xml:1745-1747), group turbulence
  if (s.scalar_names != want)
    no(c.les.model != LES_MODEL_NONE ? std::string("scalars other than qv, qc, qr, tke with Kessler and an LES model") :
       xmp  ? (cp ? "scalars other than qv, qc, qi, qs, ni with convection_permitting and the microphysics off"
                  : "scalars other than qv, qc, qi with mesoscale_reference and the microphysics off")
       : tha  ? "scalars other than qv, qc, qr, qi, qs, qg, ni, nr, nc, nifa, nwfa with mp_thompson_aerosols"
       : cp ? "scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting"
       : mynn_mr ? "scalars other than qv, qc, qr, qi, qs, qg, ni with mesoscale_reference and bl_mynn"
          : suite ? "scalars other than qv, qc, qr, qi, qs, qg with mesoscale_reference"
          : kessler ? "scalars other than qv, qc, qr with Kessler" : "scalars other than qv alone");
  if (s.scalar_names.size() > 1 && !c.config_scalar_advection) no("moist scalars without scalar advection");
  // the microphysics off (RGXMP, RGCPXMP): MPAS points qr, qs and qg at scalars(-1,:,:) (PI:316-332), and for the first
  // level of the first cell scalars(-1,1,1) lies 16 bytes before the array, in glibc's malloc chunk header (the
  // prev_size word: 0 for a chunk glibc maps with mmap; the end of the chunk before it for one from the heap, which
  // glibc picks by the array's size and the allocations before it). The references run x1.10242 with 55 levels on one
  // rank, where MPAS reads 0 there (the port's value, physics/mpas_atmphys_interface.cpp MPAS_to_physics); on another
  // mesh no run shows what MPAS reads
  if (xmp && (m.nCells != 10242 || m.nVertLevels != 55))
    no("config_microp_scheme = 'off' on a mesh other than x1.10242 with 55 levels (nCells = " + std::to_string(m.nCells) +
       ", nVertLevels = " + std::to_string(m.nVertLevels) + "; MPAS reads scalars(-1,1,1) from its allocation's header)");
  // odd nVertLevels: the last level of the rk_step-3 Exner pow is scalar pow@plt (TI:4439), never exercised
  // an odd nVertLevels (RG: 55) takes the scalar pow@plt of the last level of the rk_step-3 Exner pow (TI:4439):
  // verified by RG only
  if (m.nVertLevels < 4) no("nVertLevels = " + std::to_string(m.nVertLevels) + " (< 4)");
  // a physics suite and Kessler run only with the level counts of their references: every reference with a suite has 55
  // levels, SC and its set (Kessler, no suite) 40. No scheme's arrays or loops have been compared at another count. The
  // dycore without physics stays free: MW has 70 levels, JW 26
  if (suite && m.nVertLevels != 55)
    no("config_physics_suite = '" + c.config_physics_suite + "' with nVertLevels = " + std::to_string(m.nVertLevels) +
       " (every reference with a physics suite has 55 levels)");
  if (kessler && m.nVertLevels != 40)
    no("config_microp_scheme = 'mp_kessler' with nVertLevels = " + std::to_string(m.nVertLevels) +
       " (every reference with Kessler has 40 levels)");
  // the reference_u term (TI:6546-6550) calls sincos / libmvec lanes (coriolis_reference below) whose values enter
  // only through u_init, v_init and fEdge: with fEdge = 0 (MW) or u_init = v_init = 0 (JW) the term is +-0 whatever
  // the lanes give; a non-zero term is not verified
  if (s.u_init.rank() != 1 || s.u_init.extent(0) < m.nVertLevels || s.v_init.rank() != 1 ||
      s.v_init.extent(0) < m.nVertLevels || m.fEdge.rank() != 1 || m.fEdge.extent(0) < m.nEdges ||
      m.meshDensity.rank() != 1 || m.meshDensity.extent(0) < m.nCells)
    no("a mesh or state without u_init, v_init, fEdge or meshDensity");
  bool uv_init_zero = true;
  for (int k = 1; k <= m.nVertLevels; ++k)
    if (s.u_init(k) != real(0.0) || s.v_init(k) != real(0.0)) uv_init_zero = false;
  if (!uv_init_zero)
    for (int iEdge = 1; iEdge <= m.nEdges; ++iEdge)
      if (m.fEdge(iEdge) != real(0.0)) no("fEdge != 0 with u_init or v_init != 0 (the reference_u term of TI:6547-6548)");
  if (m.vertexDegree != 3) no("vertexDegree != 3");
  // the mesh scaling of a variable-resolution mesh (config_h_ScaleWithMesh = true with meshDensity other than 1,
  // mpas_atm_core.F:1124-1181) is verified by RGV48 / RGV48L (mpas842-dbl-rgv48-001, rgv48l-001: x5.30210, an even
  // nCells); an odd nCells takes scalar pow@plt for the last cell of meshScalingRegionalCell (atm_init.hpp
  // mesh_scaling_unverified), which no reference has. The single build: the third scalar tail cell (nCells % 4 = 3)
  // and nCells < 4 (atm_init.hpp mesh_scaling_tail_unverified)
  if (c.config_h_ScaleWithMesh && mesh_scaling_tail_unverified(m))
#if defined(CPPMPAS_SINGLE_PRECISION)
    no("config_h_ScaleWithMesh = true with nCells % 4 = 3 or nCells < 4 and meshDensity other than 1 in a scalar tail "
       "cell of meshScalingRegionalCell in the FP32 build");
#else
    no("config_h_ScaleWithMesh = true with an odd nCells and meshDensity(nCells) other than 1");
#endif
#if defined(CPPMPAS_SINGLE_PRECISION)
  {
    auto no32m = [](const std::string& what) {
      throw Error("dycore: " + what + " has no verified port in the FP32 build (MPAS PRECISION=single)");
    };
    // a variable-resolution mesh: RGV48's single references (mpas842-sgl-rgv48-001 AMD, -002 Intel, rgv48l-002:
    // x5.30210, 27095 distinct meshDensity values, mesoscale_reference with RG's dycore set) verify the meshDensity
    // pows of that run: the mesh scaling (atm_compute_mesh_scaling: the edge loops' powf, meshScalingRegionalCell's
    // _ZGVbN4vv_powf lanes and two scalar tail cells), and the dx_p of New Tiedtke (_ZGVbN4vv_powf lanes), the cloud
    // fraction (the same), YSU-GWDO and the revised MM5 surface layer (powf). Without that suite no single reference
    // runs a density other than 1 (the dycore sets of MW, JW, SC, the other suite: phys::check_physics_on_mesh)
    bool varres = false;
    for (int iCell = 1; iCell <= m.nCells; ++iCell)
      if (m.meshDensity(iCell) != real(1.0)) varres = true;
    if (varres && c.config_physics_suite != "mesoscale_reference")
      no32m("a variable-resolution mesh (meshDensity other than 1) without config_physics_suite = "
            "'mesoscale_reference'");
    // the relaxation zones divide by meshScalingRegionalCell / Edge (TI:7971-8198, 8305-8416): RGL runs them with 1
    if (varres && c.config_apply_lbcs)
      no32m("config_apply_lbcs = true on a variable-resolution mesh (meshDensity other than 1)");
    // the physics suites' 4-lane loops over the cells take libm::mvec_lane: every one the single executable has over
    // the cells (or its ite - its + 1 columns) is vectorised for n >= 4 (cmp $0x2 on n - 1, no peeling: the
    // call-site table of docs/FP32_PLAN.md), its lanes the cells 1 .. 4*(n/4) and its scalar tail the last n % 4.
    // So a cell's lane depends on n % 4 and its position only, and the references run n % 4 = 2 (x1.10242
    // RG / RGCP, x1.40962 RGDEF / RGDT, x5.30210 RGV48) and 1 (the 3621 cells of RGL / RGCPL, limited-area).
    // On several ranks n is each rank's owned cells, nCellsSolve (its..ite = cellSolveThreadStart..End,
    // mpas_atmphys_driver.F:272-273; the top-of-model pressure loop of mpas_to_physics, mpas_atmphys_interface.F:
    // 496-505, and CAM's ncol columns too): MPAS's own N-rank runs with rg_partition's sectors (mpas842-sgl-rgp2-001:
    // 5121 + 5121 cells, rgp4-001 and the other x1.10242 4-rank references: 2561, 2561, 2560, 2560, rglp4: 906, 905,
    // 905, 905) run the tails 1 on 2 ranks, 1 and 0 on 4 ranks (ranks 2 and 3 of four: every cell in a vector lane),
    // 2 and 1 on 4 ranks with the lateral boundaries. Each rank's tail is accepted only with the rank count and the
    // lateral boundaries of a reference that runs it (fp32_suite_owned_cells_verified); a tail of 3 cells no reference
    // runs. Over the levels the thresholds differ (e.g. atm_init_coupled_diagnostics' nVertLevels >= 33); the counts
    // other than the references' are refused above, in both builds
    const int n_solve = m.nCellsSolve();
    const int nranks = par::size();
    if (suite && !fp32_suite_owned_cells_verified(nranks, c.config_apply_lbcs, n_solve))
      no32m("a physics suite on a mesh without a single reference's owned cells % 4, nVertLevels (nCellsSolve " +
            std::to_string(n_solve) + ", nVertLevels " + std::to_string(m.nVertLevels) + ", " +
            std::to_string(nranks) + (nranks == 1 ? " rank" : " ranks") +
            (c.config_apply_lbcs ? " with the lateral boundaries" : "") +
            "; the references: nCellsSolve % 4 = 2 on one rank (1 with the lateral boundaries), 1 on 2 ranks, 0 or 1 "
            "on 4 ranks (1 or 2 with the lateral boundaries), at least 18 cells, 55 levels)");
    // Kessler (SC's dycore set, physics suite 'none'): the same 4-lane rule over each rank's owned cells and over the
    // levels (physics/mp_kessler.hpp vm::lane), which SC's single references run with 28080 cells (14040 and 7020 per
    // rank on 2 and 4 ranks) and 40 levels only
    if (kessler && !fp32_kessler_mesh_verified(nranks, n_solve, m.nVertLevels))
      no32m("Kessler (config_microp_scheme = 'mp_kessler') on a mesh without SC's owned cells % 4, nVertLevels "
            "(nCellsSolve " + std::to_string(n_solve) + ", nVertLevels " + std::to_string(m.nVertLevels) + ", " +
            std::to_string(nranks) + (nranks == 1 ? " rank" : " ranks") +
            "; the references: nCellsSolve % 4 = 0 on 1, 2 and 4 ranks, 40 levels)");
  }
#endif
  // the dycore options as a whole set of one reference (kDycoreSets): RG's with a physics suite; without it MW's or
  // JW's (no microphysics) or SC's (Kessler, with or without SCLES's and SCTKE's LES models). JW has no restart run
  // that reads its checkpoint (only the checkpoint's fields are compared, after its forecast)
  {
    const std::string& set = c.dycore_option_set;
    const std::string want = suite ? "RG" : kessler ? "SC" : set == "JW" ? "JW" : "MW";
    if (set != want)
      no("this combination of the dycore options (config_split_dynamics_transport ... "
         "config_print_global_minmax_sca: " +
         (set.empty() ? std::string("no reference's set") : set + "'s set") + ") with config_physics_suite = '" +
         c.config_physics_suite + "'" + (suite ? "" : kessler ? " and Kessler" : " and no microphysics") +
         " (verified: RG's set with a physics suite, MW's or JW's without microphysics, SC's with Kessler)");
    if (set == "JW" && c.config_do_restart) no("config_do_restart = true with JW's dycore options");
  }
  check_mesh_density_on_ranks(m);
}

// Run once before a run (tools/cppmpas.cpp), not per step as check_dycore_supported: a loop over the cells
void check_mesh_density_supported(const DycoreConfig& c, const Mesh& m) {
  auto no = [](const std::string& what) { throw Error("dycore: " + what + " has no verified port"); };
  if (!m.meshDensity.allocated() || m.meshDensity.extent(0) < m.nCells)
    throw Error("check_mesh_density_supported: meshDensity was not read");
  const bool suite = c.config_physics_suite == "mesoscale_reference" || c.config_physics_suite == "convection_permitting";
  // meshDensity enters as pow(meshDensity, 0.25 / 0.75) and dx = len_disp / meshDensity**0.25: a density that is not
  // positive and finite gives no length scale (and a NaN dx passes every dx test)
  bool varres = false;
  for (int iCell = 1; iCell <= m.nCells; ++iCell) {
    if (!(m.meshDensity(iCell) > real(0.0)) || !std::isfinite(m.meshDensity(iCell)))
      no("meshDensity that is not positive and finite");
    if (m.meshDensity(iCell) != real(1.0)) varres = true;
  }
  // the mesh scaling with meshDensity other than 1 (config_h_ScaleWithMesh, mpas_atm_core.F:1124-1181) is verified
  // with RG's dycore set and a physics suite (RGV48) only: JW's Smagorinsky and del4 scaling (meshScalingDel2 / Del4,
  // the dycore without physics) and the relaxation zones of a limited-area run, which divide by
  // meshScalingRegionalCell / Edge (atm_bdy_adjust_dynamics_relaxzone_tend TI:7971-8198, atm_bdy_adjust_scalars_work
  // TI:8305-8416), have run with meshDensity 1 only
  if (varres && c.config_h_ScaleWithMesh && !suite)
    no("config_h_ScaleWithMesh = true on a variable-resolution mesh (meshDensity other than 1) without a physics suite");
  if (varres && c.config_h_ScaleWithMesh && c.config_apply_lbcs)
    no("config_apply_lbcs = true with config_h_ScaleWithMesh on a variable-resolution mesh (meshDensity other than 1)");
  // nor has a limited-area run with a dx of its own in every cell and the scaling off (the limited-area references, RGL and
  // its set, are cut from the quasi-uniform x1.40962)
  if (varres && c.config_apply_lbcs && !c.config_h_ScaleWithMesh)
    no("config_apply_lbcs = true with config_h_ScaleWithMesh = false on a variable-resolution mesh (meshDensity other than 1)");
}

// Run once before a run (tools/cppmpas.cpp), as check_mesh_density_supported: a loop over the cells. The top sets the
// number of layers RRTMG's longwave adds above the model (2 or 3 at 30 km) and the pressures the schemes see there
void check_model_top_supported(const DycoreConfig& c, const Mesh& m) {
  const bool suite = c.config_physics_suite == "mesoscale_reference" || c.config_physics_suite == "convection_permitting";
  if (!suite && c.config_microp_scheme != "mp_kessler") return;
  const real want = suite ? real(30000.0) : real(20000.0);
  if (m.zgrid.rank() != 2 || m.zgrid.extent(0) < m.nVertLevels + 1 || m.zgrid.extent(1) < m.nCells)
    throw Error("check_model_top_supported: zgrid was not read");
  for (int iCell = 1; iCell <= m.nCells; ++iCell) {
    const real top = m.zgrid(m.nVertLevels + 1, iCell);
    if (!(std::abs(top - want) <= real(1.0)))  // a NaN too
      throw Error("dycore: " + (suite ? "config_physics_suite = '" + c.config_physics_suite + "'"
                                      : std::string("config_microp_scheme = 'mp_kessler'")) +
                  " with the model top at " + std::to_string(top) + " m (every reference with " +
                  (suite ? "a physics suite has it at 30000 m" : "Kessler has it at 20000 m") + ") has no verified port");
  }
}

void check_mesh_density_on_ranks(const Mesh& m) {
  if (m.nCellsOwned < 0) return;  // one rank
  if (!m.meshDensity.allocated() || m.meshDensity.extent(0) < m.nCells)
    throw Error("check_mesh_density_on_ranks: meshDensity was not read");
  for (int iCell = 1; iCell <= m.nCells; ++iCell)
    if (m.meshDensity(iCell) != real(1.0))
      throw Error("dycore: a variable-resolution mesh (meshDensity other than 1) on several ranks has no verified port");
}

// ---------------------------------------------------------------------------------------------------------------
void allocate_dycore_fields(const Mesh& m, const State& s, DycoreFields& f) {
  constexpr int kMax = 1 << 30;  // n + 1 never overflows
  if (m.nCells < 1 || m.nEdges < 1 || m.nVertices < 1 || m.nVertLevels < 1 || m.nCells > kMax || m.nEdges > kMax ||
      m.nVertices > kMax || m.nVertLevels > kMax)
    throw Error("allocate_dycore_fields: mesh dimensions outside 1..2^30");
  const int nC = m.nCells + 1, nE = m.nEdges + 1, nV = m.nVertices + 1, nL = m.nVertLevels, nL1 = nL + 1;
  if (s.scalars.rank() != 3 || s.scalars.extent(0) < 1 || s.scalars.extent(1) != nL || s.scalars.extent(2) != nC ||
      static_cast<std::size_t>(s.scalars.extent(0)) != s.scalar_names.size())
    throw Error("allocate_dycore_fields: scalars are not allocated (num_scalars, nVertLevels, nCells+1)");
  const int ns = s.scalars.extent(0);
  f.u2.allocate({nL, nE}, real(0.0));
  f.w2.allocate({nL1, nC}, real(0.0));
  f.theta_m2.allocate({nL, nC}, real(0.0));
  f.rho_zz2.allocate({nL, nC}, real(0.0));
  f.scalars2.allocate({ns, nL, nC}, real(0.0));
  for (auto* a : {&f.ru_save, &f.cqu, &f.ru_p, &f.ruAvg, &f.ruAvg_split, &f.tend_u, &f.tend_u_euler,
                  &f.tend_ru_physics})
    a->allocate({nL, nE}, real(0.0));
  for (auto* a : {&f.rtheta_p_save, &f.rho_p_save, &f.rho_zz_old_split, &f.cqw, &f.cofwr, &f.cofwz, &f.cofwt,
                  &f.a_tri, &f.alpha_tri, &f.gamma_tri, &f.rtheta_pp, &f.rtheta_pp_old, &f.rho_pp, &f.h_divergence,
                  &f.eddy_visc_horz, &f.tend_theta, &f.tend_rho, &f.tend_theta_euler, &f.rt_diabatic_tend,
                  &f.rthdynten, &f.tend_rtheta_physics, &f.tend_rho_physics})
    a->allocate({nL, nC}, real(0.0));
  for (auto* a : {&f.rw_save, &f.coftz, &f.rw_p, &f.wwAvg, &f.wwAvg_split, &f.tend_w, &f.tend_w_euler})
    a->allocate({nL1, nC}, real(0.0));
  f.cofrz.allocate({nL}, real(0.0));
  f.tend_scalars.allocate({ns, nL, nC}, real(0.0));
  // module arrays (TI:2023, 2227-2234): allocated (uninitialised in MPAS, every element read is written first)
  for (auto* a : {&f.qtot, &f.dpdz, &f.delsq_theta, &f.delsq_w, &f.delsq_divergence}) a->allocate({nL, nC}, real(0.0));
  f.delsq_u.allocate({nL, nE}, real(0.0));
  f.delsq_vorticity.allocate({nL, nV}, real(0.0));
  allocate_solve_diag_work(m, f.sdw);
  f.index_qv = 0;
  for (std::size_t k = 0; k < s.scalar_names.size(); ++k)
    if (s.scalar_names[k] == "qv") f.index_qv = static_cast<int>(k) + 1;
  if (f.index_qv == 0) throw Error("allocate_dycore_fields: qv is not an active scalar");
  if (s.Time.rank() != 1 || s.Time.extent(0) != 1) throw Error("allocate_dycore_fields: the state Time was not read");
  f.Time2 = s.Time(1);  // mpas_pool_initialize_time_levels (mpas_atm_core.F:213-218): time level 2 = time level 1
  // moist_start / moist_end: the index range of the active constituents of array_group "moist" (Registry.xml:1702-1707:
  // qv, qc, qr, qi, qs, qg; "number" ni, nr, nc, nifa, nwfa and "turbulence" tke follow), as the registry-generated
  // code numbers them (src/tools/registry/gen_inc.c:1364-1374: index_counter over the active constituents in Registry
  // order, <group>_start at the first of the group, <group>_end at its last)
  static const std::vector<std::string> moist_group = {"qv", "qc", "qr", "qi", "qs", "qg"};
  f.moist_start = 0;
  f.moist_end = -1;
  for (int k = 1; k <= ns; ++k) {
    const bool moist = std::find(moist_group.begin(), moist_group.end(), s.scalar_names[k - 1]) != moist_group.end();
    if (!moist) continue;
    if (f.moist_start == 0) f.moist_start = k;
    else if (k != f.moist_end + 1) throw Error("allocate_dycore_fields: the moist scalars are not contiguous");
    f.moist_end = k;
  }
}

// ---------------------------------------------------------------------------------------------------------------
namespace {

// rank and extents of an array: exactly ext (exact) or at least ext
template <class T> bool has(const FArray<T>& a, std::initializer_list<int> ext, bool exact) {
  if (a.rank() != static_cast<int>(ext.size())) return false;
  int d = 0;
  for (const int e : ext) {
    if (exact ? a.extent(d) != e : a.extent(d) < e) return false;
    ++d;
  }
  return true;
}

// s or d may be null for a routine that reads neither
void check_arrays(const Mesh& m, const State* s, const Diag* d, const DycoreFields& f) {
  auto bad = [](const std::string& what) { throw Error("dycore: " + what); };
  const int nL = m.nVertLevels;
  if (nL < 4) bad("nVertLevels = " + std::to_string(nL) + " (< 4)");
  if (m.nCells < 1 || m.nEdges < 1 || m.nVertices < 1 || m.vertexDegree != 3 || m.maxEdges < 1 || m.maxEdges2 < 1)
    bad("mesh dimensions");
  const int nC = m.nCells + 1, nE = m.nEdges + 1, nV = m.nVertices + 1, mE = m.maxEdges, mE2 = m.maxEdges2;
  const int nCs = m.nCells, nEs = m.nEdges, nVs = m.nVertices;
  auto need = [&](bool ok, const char* name) {
    if (!ok) bad(std::string("array ") + name + " is not allocated with the extents the dycore indexes");
  };
  // mesh (at least 1..n of each horizontal dimension)
  need(has(m.cellsOnEdge, {2, nEs}, false) && has(m.verticesOnEdge, {2, nEs}, false), "cellsOnEdge / verticesOnEdge");
  need(has(m.edgesOnCell, {mE, nCs}, false) && has(m.edgesOnCell_sign, {mE, nCs}, false) &&
           has(m.nEdgesOnCell, {nCs}, false), "edgesOnCell / edgesOnCell_sign / nEdgesOnCell");
  need(has(m.edgesOnEdge, {mE2, nEs}, false) && has(m.weightsOnEdge, {mE2, nEs}, false) &&
           has(m.nEdgesOnEdge, {nEs}, false), "edgesOnEdge / weightsOnEdge / nEdgesOnEdge");
  need(has(m.edgesOnVertex, {3, nVs}, false) && has(m.edgesOnVertex_sign, {3, nVs}, false), "edgesOnVertex(_sign)");
  need(has(m.advCellsForEdge, {1, nEs}, false) && has(m.nAdvCellsForEdge, {nEs}, false) &&
           has(m.adv_coefs, {m.advCellsForEdge.extent(0), nEs}, false) &&
           has(m.adv_coefs_3rd, {m.advCellsForEdge.extent(0), nEs}, false), "advCellsForEdge / adv_coefs(_3rd)");
  for (int iEdge = 1; iEdge <= nEs; ++iEdge)
    if (m.nAdvCellsForEdge(iEdge) < 0 || m.nAdvCellsForEdge(iEdge) > m.advCellsForEdge.extent(0) ||
        m.nEdgesOnEdge(iEdge) < 0 || m.nEdgesOnEdge(iEdge) > mE2)
      bad("nAdvCellsForEdge or nEdgesOnEdge outside the arrays");
  for (int iCell = 1; iCell <= nCs; ++iCell)
    if (m.nEdgesOnCell(iCell) < 0 || m.nEdgesOnCell(iCell) > mE) bad("nEdgesOnCell outside maxEdges");
  for (const auto* a : {&m.dvEdge, &m.dcEdge, &m.angleEdge, &m.fEdge, &m.invDcEdge, &m.invDvEdge, &m.meshScalingDel2,
                        &m.meshScalingDel4, &m.specZoneMaskEdge})
    need(has(*a, {nEs}, false), "edge mesh field");
  for (const auto* a : {&m.invAreaCell, &m.specZoneMaskCell, &m.meshDensity}) need(has(*a, {nCs}, false), "cell mesh field");
  need(has(m.invAreaTriangle, {nVs}, false), "invAreaTriangle");
  need(has(m.bdyMaskCell, {nCs}, false) && has(m.bdyMaskEdge, {nEs}, false), "bdyMaskCell / bdyMaskEdge");
  for (const auto* a : {&m.deformation_coef_c2, &m.deformation_coef_s2, &m.deformation_coef_cs})
    need(has(*a, {mE, nCs}, false), "deformation_coef_*");
  need(has(m.zz, {nL, nCs}, false) && has(m.dss, {nL, nCs}, false) && has(m.zxu, {nL, nEs}, false) &&
           has(m.zgrid, {nL + 1, nCs}, false), "zz / dss / zxu / zgrid");
  need(has(m.zb_cell, {nL + 1, mE, nCs}, false) && has(m.zb3_cell, {nL + 1, mE, nCs}, false), "zb_cell / zb3_cell");
  for (const auto* a : {&m.rdzw, &m.rdzu, &m.fzm, &m.fzp, &m.etp, &m.etm}) need(has(*a, {nL}, false), "vertical mesh field");
  need(has(m.ewp, {nL + 1}, false) && has(m.ewm, {nL + 1}, false), "ewp / ewm");
  need(has(m.cf1, {1}, false) && has(m.cf2, {1}, false) && has(m.cf3, {1}, false), "cf1 / cf2 / cf3");
  // the masks index nothing; the regional branches read them with the garbage element (bdyMaskCell(nCells+1))
  need(has(m.bdyMaskCell, {nC}, true) && has(m.bdyMaskEdge, {nE}, true) && has(m.specZoneMaskCell, {nC}, true) &&
           has(m.specZoneMaskEdge, {nE}, true) && has(m.nearestRelaxationCell, {nC}, true) &&
           has(m.meshScalingRegionalCell, {nC}, true) && has(m.meshScalingRegionalEdge, {nE}, true),
       "bdyMask* / specZoneMask* / nearestRelaxationCell / meshScalingRegional*");
  // state time level 1 and the diag pool
  if (s) {
    const int ns = static_cast<int>(s->scalar_names.size());
    need(has(s->u, {nL, nE}, true) && has(s->w, {nL + 1, nC}, true), "state u / w");
    for (const auto* a : {&s->theta_m, &s->rho_zz, &s->rho_base, &s->theta, &s->rho})
      need(has(*a, {nL, nC}, true), "state theta_m / rho_zz / rho_base / theta / rho");
    need(ns >= 1 && has(s->scalars, {ns, nL, nC}, true), "state scalars");
    need(has(s->u_init, {nL}, false) && has(s->v_init, {nL}, false) && has(s->Time, {1}, true), "u_init / v_init / Time");
  }
  if (d) {
    need(has(d->ru, {nL, nE}, true) && has(d->rw, {nL + 1, nC}, true), "diag ru / rw");
    for (const auto* a : {&d->rho_p, &d->rtheta_p, &d->rtheta_base, &d->exner, &d->exner_base, &d->pressure_p, &d->ke,
                          &d->divergence, &d->uReconstructX, &d->uReconstructY, &d->uReconstructZ,
                          &d->uReconstructZonal, &d->uReconstructMeridional})
      need(has(*a, {nL, nC}, true), "diag cell field");
    for (const auto* a : {&d->v, &d->rho_edge, &d->pv_edge}) need(has(*a, {nL, nE}, true), "diag edge field");
    need(has(d->vorticity, {nL, nV}, true), "diag vorticity");
  }
  // the dycore fields, as allocate_dycore_fields makes them
  const int nsf = f.scalars2.extent(0);
  need(has(f.u2, {nL, nE}, true) && has(f.w2, {nL + 1, nC}, true) && has(f.theta_m2, {nL, nC}, true) &&
           has(f.rho_zz2, {nL, nC}, true) && f.scalars2.rank() == 3 && has(f.scalars2, {nsf, nL, nC}, true) &&
           has(f.tend_scalars, {nsf, nL, nC}, true), "time level 2 of the state");
  if (s) need(nsf == static_cast<int>(s->scalar_names.size()), "time level 2 scalars");
  for (const auto* a : {&f.ru_save, &f.cqu, &f.ru_p, &f.ruAvg, &f.ruAvg_split, &f.tend_u, &f.tend_u_euler,
                        &f.tend_ru_physics, &f.delsq_u})
    need(has(*a, {nL, nE}, true), "dycore edge field");
  for (const auto* a : {&f.rtheta_p_save, &f.rho_p_save, &f.rho_zz_old_split, &f.cqw, &f.cofwr, &f.cofwz, &f.cofwt,
                        &f.a_tri, &f.alpha_tri, &f.gamma_tri, &f.rtheta_pp, &f.rtheta_pp_old, &f.rho_pp, &f.h_divergence,
                        &f.eddy_visc_horz, &f.tend_theta, &f.tend_rho, &f.tend_theta_euler, &f.rt_diabatic_tend,
                        &f.rthdynten, &f.tend_rtheta_physics, &f.tend_rho_physics, &f.qtot, &f.dpdz, &f.delsq_theta,
                        &f.delsq_w, &f.delsq_divergence})
    need(has(*a, {nL, nC}, true), "dycore cell field");
  for (const auto* a : {&f.rw_save, &f.coftz, &f.rw_p, &f.wwAvg, &f.wwAvg_split, &f.tend_w, &f.tend_w_euler})
    need(has(*a, {nL + 1, nC}, true), "dycore w-level field");
  need(has(f.cofrz, {nL}, true) && has(f.delsq_vorticity, {nL, nV}, true), "cofrz / delsq_vorticity");
  need(has(f.sdw.ke_vertex, {nL, nV}, true) && has(f.sdw.ke_edge, {nL, nE}, true), "ke_vertex / ke_edge");
  if (f.index_qv < 1 || f.index_qv > nsf || f.moist_start < 1 || f.moist_end > nsf || f.moist_start > f.moist_end)
    bad("index_qv / moist_start / moist_end outside the scalars");
}

}  // namespace

void check_dycore_arrays(const Mesh& m, const State& s, const Diag& d, const DycoreFields& f) {
  check_arrays(m, &s, &d, f);
}

// TI:3088-3185
void atm_rk_integration_setup(const Mesh& m, State& s, Diag& d, DycoreFields& f) {
  check_arrays(m, &s, &d, f);
  const int nVertLevels = m.nVertLevels, num_scalars = s.scalars.extent(0);
  parallel_for(1, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int k) {
    f.theta_m2(k, m.nCells + 1) = real(0.0);  // :3139
  });
  parallel_for_levels(1, m.nEdges, nVertLevels, [=, s = view(s), d = view(d), f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {  // :3144-3150
    f.ru_save(k, iEdge) = d.ru(k, iEdge);
    f.u2(k, iEdge) = s.u(k, iEdge);
  });
  parallel_for_levels(1, m.nCells, nVertLevels, [=, s = view(s), d = view(d), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {  // :3153-3162
    f.rtheta_p_save(k, iCell) = d.rtheta_p(k, iCell);
    f.rho_p_save(k, iCell) = d.rho_p(k, iCell);
    f.theta_m2(k, iCell) = s.theta_m(k, iCell);
    f.rho_zz2(k, iCell) = s.rho_zz(k, iCell);
    f.rho_zz_old_split(k, iCell) = s.rho_zz(k, iCell);
  });
  parallel_for_levels(1, m.nCells, nVertLevels + 1, [=, s = view(s), d = view(d), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {  // :3165-3171
    f.rw_save(k, iCell) = d.rw(k, iCell);
    f.w2(k, iCell) = s.w(k, iCell);
  });
  parallel_for(1, m.nCells, [=, s = view(s), f = view(f)] CPPMPAS_LAMBDA(int iCell) {  // :3174-3181
    for (int k = 1; k <= nVertLevels; ++k)
      for (int j = 1; j <= num_scalars; ++j) f.scalars2(j, k, iCell) = s.scalars(j, k, iCell);
  });
}

// TI:3188-3283 (scalars of time level 2)
void atm_compute_moist_coefficients(const Mesh& m, DycoreFields& f) {
  check_arrays(m, nullptr, nullptr, f);
  const int nVertLevels = m.nVertLevels;
  const auto scalars = f.scalars2.cview();
  parallel_for(1, m.nCells, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell) {  // :3237-3246
    for (int k = 1; k <= nVertLevels; ++k) {
      f.qtot(k, iCell) = real(0.0);
      for (int iq = f.moist_start; iq <= f.moist_end; ++iq) f.qtot(k, iCell) = f.qtot(k, iCell) + scalars(iq, k, iCell);
    }
  });
  parallel_for(1, m.nCells, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell) {  // :3252-3258
    for (int k = 2; k <= nVertLevels; ++k) {
      const real qtotal = real(0.5) * (f.qtot(k, iCell) + f.qtot(k - 1, iCell));
      f.cqw(k, iCell) = real(1.0) / (real(1.0) + qtotal);
    }
  });
  parallel_for(1, m.nEdges, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int iEdge) {  // :3265-3279
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    if (cell1 <= m.nCellsSolve() || cell2 <= m.nCellsSolve()) {  // :3268 (always true on one rank)
      for (int k = 1; k <= nVertLevels; ++k) {
        real qtotal = real(0.0);
        for (int iq = f.moist_start; iq <= f.moist_end; ++iq)
          qtotal = qtotal + real(0.5) * (scalars(iq, k, cell1) + scalars(iq, k, cell2));
        f.cqu(k, iEdge) = real(1.0) / (real(1.0) + qtotal);
      }
    }
  });
}

// physics_get_tend with every scheme off (src/core_atmosphere/physics/mpas_atmphys_todynamics.F:98-279, work routine
// :304-498): the tendencies are zeroed (:211-216), no scheme block runs, then :489-495 (theta_m and scalars of time
// level 1). R_v/R_d is the folded quotient (mpas_atmphys_constants.F:11, 42: R_d = rgas, R_v = 461.6).
void physics_get_tend(const Mesh& m, const State& s, DycoreFields& f) {
  check_arrays(m, &s, nullptr, f);
  const int nVertLevels = m.nVertLevels;
  constexpr real R_v_R_d = rv / rgas;
  fill_all(f.tend_scalars, real(0.0));         // :213
  fill_all(f.tend_ru_physics, real(0.0));      // :214
  fill_all(f.tend_rtheta_physics, real(0.0));  // :215
  fill_all(f.tend_rho_physics, real(0.0));     // :216
  parallel_for(1, m.nCellsSolve(), [=, s = view(s), f = view(f)] CPPMPAS_LAMBDA(int i) {  // :489-495, tend_th = 0 (:210-211)
    for (int k = 1; k <= nVertLevels; ++k) {
      const real coeff = (real(1.) + R_v_R_d * s.scalars(f.index_qv, k, i));
      real tend_th = real(0.0);
      tend_th = coeff * tend_th + R_v_R_d * s.theta_m(k, i) * f.tend_scalars(f.index_qv, k, i) / coeff;
      f.tend_rtheta_physics(k, i) = f.tend_rtheta_physics(k, i) + tend_th;
    }
  });
}

// TI:3286-3507 (t = theta_m of time level 2, dts = rk_sub_timestep(1))
void atm_compute_vert_imp_coefs(const Mesh& m, const State& s, const Diag& d, DycoreFields& f, real dts) {
  check_arrays(m, &s, &d, f);
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "atm_compute_vert_imp_coefs");
  const auto zz = m.zz.cview(), fzm = m.fzm.cview(), fzp = m.fzp.cview(), rdzu = m.rdzu.cview(), rdzw = m.rdzw.cview();
  const auto etp = m.etp.cview(), ewp = m.ewp.cview();
  const auto p = d.exner.cview(), pb = d.exner_base.cview(), rt = d.rtheta_p.cview(), rtb = d.rtheta_base.cview(),
             rb = s.rho_base.cview();
  const auto t = f.theta_m2.cview();
  auto cofwr = f.cofwr.view(), cofwz = f.cofwz.view(), coftz = f.coftz.view(), cofwt = f.cofwt.view(),
       cofrz = f.cofrz.view();
  auto a_tri = f.a_tri.view(), alpha_tri = f.alpha_tri.view(), gamma_tri = f.gamma_tri.view(), cqw = f.cqw.view();
  constexpr real rcv = rgas / (cp - rgas);  // :3422
  constexpr real c2 = cp * rcv;             // :3423
  parallel_for(1, nVertLevels, [=] CPPMPAS_LAMBDA(int k) {
    cofrz(k) = rdzw(k);  // :3428-3430
  });
  parallel_for(1, m.nCellsSolve(), [=, f = view(f)] CPPMPAS_LAMBDA(int iCell) {    // :3435-3502
    Column<real> b_tri(nVertLevels + 1), c_tri(nVertLevels + 1);
    for (int k = 2; k <= nVertLevels; ++k) cofwr(k, iCell) = real(.5) * gravity * (fzm(k) * zz(k, iCell) + fzp(k) * zz(k - 1, iCell));
    coftz(1, iCell) = real(0.0);
    for (int k = 2; k <= nVertLevels; ++k) {  // :3445-3449
      cofwz(k, iCell) = c2 * (fzm(k) * zz(k, iCell) + fzp(k) * zz(k - 1, iCell)) * rdzu(k) * cqw(k, iCell) *
                        (fzm(k) * p(k, iCell) + fzp(k) * p(k - 1, iCell));
      coftz(k, iCell) = (fzm(k) * t(k, iCell) + fzp(k) * t(k - 1, iCell));
    }
    coftz(nVertLevels + 1, iCell) = real(0.0);
    for (int k = 1; k <= nVertLevels; ++k) {  // :3453-3465
      const real qtotal = f.qtot(k, iCell);
      cofwt(k, iCell) = real(.5) * rcv * zz(k, iCell) * gravity * rb(k, iCell) / (real(1.) + qtotal) * p(k, iCell) /
                        ((rtb(k, iCell) + rt(k, iCell)) * pb(k, iCell));
    }
    a_tri(1, iCell) = real(0.);  // :3467-3471
    b_tri[1] = real(1.);
    c_tri[1] = real(0.);
    gamma_tri(1, iCell) = real(0.);
    alpha_tri(1, iCell) = real(0.);
    for (int k = 2; k <= nVertLevels; ++k) {  // :3475-3493
      a_tri(k, iCell) = -(cofwz(k, iCell) * coftz(k - 1, iCell) * rdzw(k - 1) * zz(k - 1, iCell)) +
                        cofwr(k, iCell) * cofrz(k - 1) - cofwt(k - 1, iCell) * coftz(k - 1, iCell) * rdzw(k - 1);
      a_tri(k, iCell) = a_tri(k, iCell) * etp(k - 1) * ewp(k - 1);
      b_tri[k] = +cofwz(k, iCell) * coftz(k, iCell) *
                     (etp(k) * rdzw(k) * zz(k, iCell) + etp(k - 1) * rdzw(k - 1) * zz(k - 1, iCell)) -
                 coftz(k, iCell) * (etp(k) * cofwt(k, iCell) * rdzw(k) - etp(k - 1) * cofwt(k - 1, iCell) * rdzw(k - 1)) +
                 cofwr(k, iCell) * (etp(k) * cofrz(k) - etp(k - 1) * cofrz(k - 1));
      b_tri[k] = b_tri[k] * ewp(k);
      c_tri[k] = -(cofwz(k, iCell) * coftz(k + 1, iCell) * rdzw(k) * zz(k, iCell)) - cofwr(k, iCell) * cofrz(k) +
                 cofwt(k, iCell) * coftz(k + 1, iCell) * rdzw(k);
      c_tri[k] = c_tri[k] * etp(k) * ewp(k + 1);
    }
    c_tri[nVertLevels] = real(0.0);  // :3494
    for (int k = 2; k <= nVertLevels; ++k) {  // :3497-3500
      alpha_tri(k, iCell) = real(1.) / (real(1.0) + (dts * dts) * (b_tri[k] - a_tri(k, iCell) * gamma_tri(k - 1, iCell)));
      gamma_tri(k, iCell) = (dts * dts) * c_tri[k] * alpha_tri(k, iCell);
    }
  });
}

// ---------------------------------------------------------------------------------------------------------------
namespace {

// reference_u = u_init(k)*cos(angleEdge(eoe)) - v_init(k)*sin(angleEdge(eoe)) (TI:6547) with the sin / cos the
// reference calls. atm_compute_dyn_tend_work's j loop (TI:6542) is unrolled by 2: for nEdgesOnEdge >= 3 the pairs
// (1,2), (3,4), ..., ((n-3)/2*2+1, (n-3)/2*2+2) (loop 0x10b2a0-0x10b80b), then the rest one j at a time
// (0x10b8d7-0x10ba01); nEdgesOnEdge <= 2 takes only the second loop (0x10b1df -> 0x10f218). The first j of a pair
// and every j of the second loop use one sincos@plt per j (0x10b2cf, 0x10b905). The second j of a pair: for
// nVertLevels >= 4 (0x10b2e9) the k loop runs 4 levels per iteration over k = 1 .. 4*(nVertLevels/4) calling
// _ZGVbN2v_cos and _ZGVbN2v_sin with angleEdge(eoe) in both lanes (0x10b543-0x10b575), the remaining levels (and
// all levels for nVertLevels < 4) use one sincos@plt (0x10b69d).
// The single-precision executable (mpas-8.4.2-single atm_compute_dyn_tend_work 0x109630) has the same rule: the
// first j of a pair sincosf@plt (0x10b1d3); the second j _ZGVbN4v_cosf / _ZGVbN4v_sinf (0x10b334, 0x10b346) for
// k = 1 .. 4*(nVertLevels/4) when nVertLevels - 1 > 2 (0x10b1d8: cmpl $0x2 on nVertLevels - 1, jbe), sincosf@plt
// for the remaining levels (0x10b405); the tail j sincosf@plt (0x10b635).
// The sines and cosines the reference_u term takes of angleEdge(e), for every edge e (garbage element included):
// (1, e) sin and (2, e) cos from sincos@plt, (3, e) sin and (4, e) cos from the libmvec lanes. Each value is the call
// of the reference on angleEdge(e) alone (the lanes hold the same angle), so a table of them computed once gives the
// values every call gives. Built at the first call of a run (DycoreFields::coriolis_tab; the mesh does not change).
FView<const real> coriolis_table(const Mesh& m, DycoreFields& f) {
  if (!f.coriolis_tab.allocated() || f.coriolis_tab.extent(1) != m.nEdges + 1) {
    f.coriolis_tab.allocate({4, m.nEdges + 1}, real(0.0));
    const auto t = f.coriolis_tab.view();
    const auto angleEdge = m.angleEdge.cview();
    parallel_for(1, m.nEdges + 1, [=] CPPMPAS_LAMBDA(int e) {
      real s_scalar, c_scalar;
      libm::sincos(angleEdge(e), &s_scalar, &c_scalar);
      t(1, e) = s_scalar;
      t(2, e) = c_scalar;
      t(3, e) = libm::mvec_sin(angleEdge(e));
      t(4, e) = libm::mvec_cos(angleEdge(e));
    });
  }
  return f.coriolis_tab.cview();
}

}  // namespace

void atm_compute_dyn_tend(const DycoreConfig& cfg, const Mesh& m, const State& s, Diag& d, DycoreFields& f,
                          int rk_step, real dt) {
  // the configuration and the arrays, also for a caller other than atm_srk3; rk_step as atm_srk3 passes it (TI:2207)
  check_dycore_supported(cfg, m, s);
  check_arrays(m, &s, &d, f);
  if (rk_step < 1 || rk_step > 3) throw Error("atm_compute_dyn_tend: rk_step outside 1..3");
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "atm_compute_dyn_tend");
  const auto rho_zz = f.rho_zz2.cview(), u = f.u2.cview(), w = f.w2.cview(), theta_m = f.theta_m2.cview();
  const auto theta_m_save = s.theta_m.cview();  // time level 1 (TI:5934)
  const auto rb = s.rho_base.cview(), rr_save = f.rho_p_save.cview(), ru = d.ru.cview(), ru_save = f.ru_save.cview(),
             rw = d.rw.cview();
  const auto rw_save = f.rw_save.cview(), ke = d.ke.cview(), pv_edge = d.pv_edge.cview(), pp = d.pressure_p.cview(),
             rho_edge = d.rho_edge.cview();
  const auto zz = m.zz.cview(), fzm = m.fzm.cview(), fzp = m.fzp.cview(), rdzw = m.rdzw.cview(), rdzu = m.rdzu.cview();
  auto tend_u = f.tend_u.view(), tend_w = f.tend_w.view(), tend_theta = f.tend_theta.view(),
       tend_rho = f.tend_rho.view();
  auto tend_u_euler = f.tend_u_euler.view(), tend_w_euler = f.tend_w_euler.view(),
       tend_theta_euler = f.tend_theta_euler.view();
  auto h_divergence = f.h_divergence.view(), dpdz = f.dpdz.view(), eddy_visc_horz = f.eddy_visc_horz.view();
  const real coef_3rd_order = cfg.config_coef_3rd_order;

  const real prandtl_inv = real(1.0) / prandtl;  // :6322
  const real invDt = real(1.0) / dt;              // :6323 (read by smagorinsky_2d only)
  const real v_mom_eddy_visc2 = cfg.config_v_mom_eddy_visc2;      // :6326
  const real v_theta_eddy_visc2 = cfg.config_v_theta_eddy_visc2;  // :6327
  real h_mom_eddy_visc4 = cfg.config_h_mom_eddy_visc4, h_theta_eddy_visc4 = cfg.config_h_theta_eddy_visc4;

  if (rk_step == 1) {  // :6329-6410
    parallel_for_levels(1, m.nEdges, nVertLevels, [=] CPPMPAS_LAMBDA(int iEdge, int k) { tend_u_euler(k, iEdge) = real(0.0); });
    if (cfg.les.model != LES_MODEL_NONE) {  // :6371-6388 (atm_dissipation_models.hpp)
      // dynamics_substep = 1: check_les_supported refuses the split transport, the only way to more substeps
      les_allocate(m, s.scalar_names, f.les);
      les_eddy_viscosities(m, cfg.les, f.les, 1, cfg.config_smagorinsky_coef, cfg.config_len_disp, invDt,
                           cfg.config_visc4_2dsmag, f.index_qv, f.theta_m2, d.exner, d.pressure_base,
                           d.pressure_p, f.qtot, f.u2, d.v, d.uReconstructZonal, d.uReconstructMeridional, f.w2,
                           f.rho_zz2, f.scalars2, f.tend_scalars, f.eddy_visc_horz, h_mom_eddy_visc4,
                           h_theta_eddy_visc4);
    } else if (cfg.config_horiz_mixing == "2d_smagorinsky") {  // :6346-6352 (v: the diagnostics of the last rk_step 3)
      smagorinsky_2d(m, f.eddy_visc_horz, f.u2, d.v, cfg.config_smagorinsky_coef, cfg.config_len_disp, invDt,
                     cfg.config_visc4_2dsmag, h_mom_eddy_visc4, h_theta_eddy_visc4);
    } else if (cfg.config_horiz_mixing == "2d_fixed") {  // :6354-6367
      parallel_for(1, m.nCells, [=, cfg = view(cfg)] CPPMPAS_LAMBDA(int iCell) {
        for (int k = 1; k <= nVertLevels; ++k) eddy_visc_horz(k, iCell) = cfg.config_h_theta_eddy_visc2;
      });
      h_mom_eddy_visc4 = cfg.config_h_mom_eddy_visc4;
      h_theta_eddy_visc4 = cfg.config_h_theta_eddy_visc4;
    } else {
      throw Error("atm_compute_dyn_tend: config_horiz_mixing = '" + cfg.config_horiz_mixing + "' is not ported");
    }
    if (cfg.config_mpas_cam_coef > real(0.0)) throw Error("atm_compute_dyn_tend: the CAM top filter (TI:6390) is not ported");
  }

  // :6417-6434 then :6441-6447, by level (the levels are independent): the sum in MPAS's edge order, then the scaling
  parallel_for_levels(1, m.nCells, nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell, int k) {
    real hd = real(0.0);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge = m.edgesOnCell(i, iCell);
      const real edge_sign = m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge);
      hd = hd + edge_sign * ru(k, iEdge);
    }
    const real r = m.invAreaCell(iCell);
    h_divergence(k, iCell) = hd * r;
  });

  if (rk_step == 1) {  // :6455-6472
    parallel_for_levels(1, m.nCells, nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      tend_rho(k, iCell) = -h_divergence(k, iCell) - rdzw(k) * (rw(k + 1, iCell) - rw(k, iCell)) +
                           f.tend_rho_physics(k, iCell);
      dpdz(k, iCell) = -(gravity * (rb(k, iCell) * (f.qtot(k, iCell)) + rr_save(k, iCell) * (real(1.) + f.qtot(k, iCell))));
    });
  }

  // :6482-6573 by edge and level: a level reads other levels only of inputs (u, rw: wduz(k) and wduz(k + 1) are
  // computed by the level's thread from them), and the q sum is the level's, in MPAS's edgesOnEdge order. The
  // reference_u term's sines and cosines of angleEdge(eoe) are the mesh's (coriolis_table: the same sincos and
  // libmvec calls on the same angle, once per edge instead of once per edge on edge).
  const auto ctab = coriolis_table(m, f);
  parallel_for_levels(1, m.nEdgesSolve(), nVertLevels, [=, m = view(m), s = view(s), f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    if (rk_step == 1) {  // :6489-6497
      tend_u_euler(k, iEdge) =
          -(f.cqu(k, iEdge) * ((pp(k, cell2) - pp(k, cell1)) * m.invDcEdge(iEdge) / (real(.5) * (zz(k, cell2) + zz(k, cell1))) -
                               real(0.5) * m.zxu(k, iEdge) * (dpdz(k, cell1) + dpdz(k, cell2))));
    }
    auto wduz = [&](int kk) -> real {  // :6501-6512
      if (kk == 1 || kk == nVertLevels + 1) return real(0.);
      if (kk == 2 || kk == nVertLevels)
        return real(0.5) * (rw(kk, cell1) + rw(kk, cell2)) * (fzm(kk) * u(kk, iEdge) + fzp(kk) * u(kk - 1, iEdge));
      return flux3(u(kk - 2, iEdge), u(kk - 1, iEdge), u(kk, iEdge), u(kk + 1, iEdge), real(0.5) * (rw(kk, cell1) + rw(kk, cell2)),
                   real(1.0));
    };
    const real tu = -(rdzw(k) * (wduz(k + 1) - wduz(k)));  // :6516-6518

    real q = real(0.0);  // :6523-6538
    for (int j = 1; j <= m.nEdgesOnEdge(iEdge); ++j) {
      const int eoe = m.edgesOnEdge(j, iEdge);
      const real workpv = real(0.5) * (pv_edge(k, iEdge) + pv_edge(k, eoe));
      q = q + m.weightsOnEdge(j, iEdge) * u(k, eoe) * workpv;
    }
    {  // perturbation_coriolis = .true. (TI:6300), :6540-6552
      const int n = m.nEdgesOnEdge(iEdge);
      const int pairs = n >= 3 ? (n - 3) / 2 + 1 : 0;
      for (int j = 1; j <= n; ++j) {
        const int eoe = m.edgesOnEdge(j, iEdge);
        const bool second_of_pair = j <= 2 * pairs && j % 2 == 0;
        const bool vec = second_of_pair && nVertLevels >= 4 && k <= 4 * (nVertLevels / 4);
        const real cosa = vec ? ctab(4, eoe) : ctab(2, eoe), sina = vec ? ctab(3, eoe) : ctab(1, eoe);
        const real reference_u = s.u_init(k) * cosa - s.v_init(k) * sina;
        q = q - m.weightsOnEdge(j, iEdge) * reference_u * m.fEdge(iEdge);
      }
    }
    // :6556-6571 (CURVATURE is not defined in the reference build)
    tend_u(k, iEdge) = tu + rho_edge(k, iEdge) * (q - (ke(k, cell2) - ke(k, cell1)) * m.invDcEdge(iEdge)) -
                       u(k, iEdge) * real(0.5) * (h_divergence(k, cell1) + h_divergence(k, cell2));
  });

  DissipationArgs da;
  da.config_mix_full = cfg.config_mix_full;
  da.config_del4u_div_factor = cfg.config_del4u_div_factor;
  da.h_mom_eddy_visc4 = h_mom_eddy_visc4;
  da.v_mom_eddy_visc2 = v_mom_eddy_visc2;
  da.h_theta_eddy_visc4 = h_theta_eddy_visc4;
  da.v_theta_eddy_visc2 = v_theta_eddy_visc2;
  da.prandtl_inv = prandtl_inv;
  da.state_init = &s;  // u_init, v_init, t_init (config_mix_full = .false., DM:850-882, 1442-1466)
  LesDissipation les;  // the LES parts of the dissipation routines (TI:6595-6596, 6737, 6894-6898)
  if (cfg.les.model != LES_MODEL_NONE) {
    les.model = cfg.les.model;
    les.surface = cfg.les.surface;
    les.config_surface_drag_coefficient = cfg.les.config_surface_drag_coefficient;
    les.config_surface_heat_flux = cfg.les.config_surface_heat_flux;
    les.config_surface_moisture_flux = cfg.les.config_surface_moisture_flux;
    les.mix_scalars = cfg.config_mix_scalars;
    les.dynamics_substep = 1;  // as above
    les.index_qv = f.index_qv;
    les.les = &f.les;
    les.v = &d.v;
    les.divergence = &d.divergence;
    les.rho_zz = &f.rho_zz2;
    les.scalars = &f.scalars2;
    les.tend_scalars = &f.tend_scalars;
    da.les = &les;
  }
  if (rk_step == 1)  // :6582-6601
    u_dissipation_3d(m, da, f.eddy_visc_horz, f.delsq_u, f.delsq_vorticity, f.delsq_divergence, f.u2, d.divergence,
                     d.vorticity, d.rho_edge, f.tend_u_euler);

  if (cfg.config_rayleigh_damp_u) throw Error("atm_compute_dyn_tend: Rayleigh damping of u (TI:6608) is not ported");
  parallel_for_levels(1, m.nEdgesSolve(), nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {  // :6635-6642
    tend_u(k, iEdge) = tend_u(k, iEdge) + tend_u_euler(k, iEdge) + f.tend_ru_physics(k, iEdge);
  });

  // ----------- rhs for w
  // :6654-6697 by cell and level (levels 1 and nVertLevels + 1 are zeroed only): each level's sum over the edges and
  // their advection cells, in MPAS's order
  parallel_for_levels(1, m.nCellsSolve(), nVertLevels + 1, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell, int k) {
    if (k == 1 || k == nVertLevels + 1) {
      tend_w(k, iCell) = real(0.0);
      return;
    }
    real tw = real(0.0);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge = m.edgesOnCell(i, iCell);
      const real ru_edge_w = fzm(k) * ru(k, iEdge) + fzp(k) * ru(k - 1, iEdge);
      real flux_arr = real(0.0);
      for (int j = 1; j <= m.nAdvCellsForEdge(iEdge); ++j) {
        const int iAdvCell = m.advCellsForEdge(j, iEdge);
        const real scalar_weight = m.adv_coefs(j, iEdge) + sign1(ru_edge_w) * m.adv_coefs_3rd(j, iEdge);
        flux_arr = flux_arr + scalar_weight * w(k, iAdvCell);
      }
      tw = tw - m.edgesOnCell_sign(i, iCell) * ru_edge_w * flux_arr;
    }
    tend_w(k, iCell) = tw;
  });
  if (rk_step == 1)  // :6725-6740
    w_dissipation_3d(m, da, f.delsq_w, f.w2, d.rho_edge, f.rho_zz2, f.eddy_visc_horz, f.tend_w_euler);

  // :6755-6790 and :6797-6803 by cell and level (2..nVertLevels): wdwz(k), wdwz(k + 1) from w and rw, which no level
  // writes; then tend_w_euler (rk_step 1) and tend_w + tend_w_euler, each level reading its own values
  parallel_for_levels(1, m.nCellsSolve(), nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
    if (k < 2) return;
    auto wdwz = [&](int kk) -> real {
      if (kk == 1 || kk == nVertLevels + 1) return real(0.0);
      if (kk == 2 || kk == nVertLevels) return real(0.25) * (rw(kk, iCell) + rw(kk - 1, iCell)) * (w(kk, iCell) + w(kk - 1, iCell));
      return flux3(w(kk - 2, iCell), w(kk - 1, iCell), w(kk, iCell), w(kk + 1, iCell), real(0.5) * (rw(kk, iCell) + rw(kk - 1, iCell)),
                   real(1.0));
    };
    tend_w(k, iCell) = tend_w(k, iCell) * m.invAreaCell(iCell) - rdzu(k) * (wdwz(k + 1) - wdwz(k));
    if (rk_step == 1)
      tend_w_euler(k, iCell) =
          tend_w_euler(k, iCell) - f.cqw(k, iCell) * (rdzu(k) * (pp(k, iCell) - pp(k - 1, iCell)) -
                                                      (fzm(k) * dpdz(k, iCell) + fzp(k) * dpdz(k - 1, iCell)));
    tend_w(k, iCell) = tend_w(k, iCell) + tend_w_euler(k, iCell);  // :6797-6803
  });

  // ----------- rhs for theta
  // :6814-6848, then (rk_step > 1) :6853-6874, by cell and level: the level's sums in MPAS's edge and advection-cell
  // order, the second loop's fluxes subtracted after the first loop's sum as MPAS does
  parallel_for_levels(1, m.nCellsSolve(), nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell, int k) {
    real tt = real(0.0);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge = m.edgesOnCell(i, iCell);
      real flux_arr = real(0.0);
      for (int j = 1; j <= m.nAdvCellsForEdge(iEdge); ++j) {
        const int iAdvCell = m.advCellsForEdge(j, iEdge);
        const real scalar_weight = m.adv_coefs(j, iEdge) + sign1(ru(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);
        flux_arr = flux_arr + scalar_weight * theta_m(k, iAdvCell);
      }
      tt = tt - m.edgesOnCell_sign(i, iCell) * ru(k, iEdge) * flux_arr;
    }
    if (rk_step > 1) {
      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
        const int iEdge = m.edgesOnCell(i, iCell);
        const int cell1 = m.cellsOnEdge(1, iEdge);
        const int cell2 = m.cellsOnEdge(2, iEdge);
        const real flux = m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge) * (ru_save(k, iEdge) - ru(k, iEdge)) * real(0.5) *
                          (theta_m_save(k, cell2) + theta_m_save(k, cell1));
        tt = tt - flux;
      }
    }
    tend_theta(k, iCell) = tt;
  });
  if (rk_step == 1)  // :6881-6903
    scalar_dissipation_3d_les(m, da, f.delsq_theta, f.theta_m2, d.rho_edge, f.rho_zz2, f.eddy_visc_horz,
                              f.tend_theta_euler);

  // :6913-6939 and :6944-6950 by cell and level: wdtz(k), wdtz(k + 1) from theta_m, rw and their saved values,
  // which no level writes
  parallel_for_levels(1, m.nCellsSolve(), nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
    auto wdtz = [&](int kk) -> real {
      if (kk == 1 || kk == nVertLevels + 1) return real(0.0);
      if (kk == nVertLevels) return rw_save(kk, iCell) * (fzm(kk) * theta_m(kk, iCell) + fzp(kk) * theta_m(kk - 1, iCell));
      real v;
      if (kk == 2)
        v = rw(kk, iCell) * (fzm(kk) * theta_m(kk, iCell) + fzp(kk) * theta_m(kk - 1, iCell));
      else
        v = flux3(theta_m(kk - 2, iCell), theta_m(kk - 1, iCell), theta_m(kk, iCell), theta_m(kk + 1, iCell), rw(kk, iCell),
                  coef_3rd_order);
      return v + (rw_save(kk, iCell) - rw(kk, iCell)) * (fzm(kk) * theta_m_save(kk, iCell) + fzp(kk) * theta_m_save(kk - 1, iCell));
    };
    tend_theta(k, iCell) = tend_theta(k, iCell) * m.invAreaCell(iCell) - rdzw(k) * (wdtz(k + 1) - wdtz(k));
    f.rthdynten(k, iCell) = (tend_theta(k, iCell) - tend_rho(k, iCell) * theta_m(k, iCell)) / rho_zz(k, iCell);
    tend_theta(k, iCell) = tend_theta(k, iCell) + rho_zz(k, iCell) * f.rt_diabatic_tend(k, iCell);
    tend_theta(k, iCell) = tend_theta(k, iCell) + tend_theta_euler(k, iCell) + f.tend_rtheta_physics(k, iCell);  // :6944-6950
  });
}

// ---------------------------------------------------------------------------------------------------------------
// TI:3510-3642
void atm_set_smlstep_pert_variables(const Mesh& m, DycoreFields& f) {
  check_arrays(m, nullptr, nullptr, f);
  const int nVertLevels = m.nVertLevels;
  const auto u_tend = f.tend_u.cview();
  auto w_tend = f.tend_w.view();
  // by cell and level (2..nVertLevels): each level's sum over the edges in MPAS's order, then its scaling
  parallel_for_levels(1, m.nCellsSolve(), nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell, int k) {
    if (k < 2) return;
    if (!(m.bdyMaskCell(iCell) <= nRelaxZone)) return;  // :3620 no conversion in the specified zone
    real wt = w_tend(k, iCell);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {  // :3622-3631
      const int iEdge = m.edgesOnCell(i, iCell);
      const real flux = m.edgesOnCell_sign(i, iCell) * (m.fzm(k) * u_tend(k, iEdge) + m.fzp(k) * u_tend(k - 1, iEdge));
      wt = wt - (m.zb_cell(k, i, iCell) + sign1(u_tend(k, iEdge)) * m.zb3_cell(k, i, iCell)) * flux;
    }
    w_tend(k, iCell) = (m.fzm(k) * m.zz(k, iCell) + m.fzp(k) * m.zz(k - 1, iCell)) * wt;  // :3634-3636
  });
}

// TI:3645-4109: rho_zz and w of time level 2, theta_m of time level 1 (TI:3713-3718)
void atm_advance_acoustic_step(const Mesh& m, const State& s, const Diag& d, DycoreFields& f, real dts,
                               int small_step) {
  check_arrays(m, &s, &d, f);
  if (small_step < 1) throw Error("atm_advance_acoustic_step: small_step < 1");
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "atm_advance_acoustic_step");
  const auto rho_zz = f.rho_zz2.cview(), w = f.w2.cview(), theta_m = s.theta_m.cview();
  const auto zz = m.zz.cview(), fzm = m.fzm.cview(), fzp = m.fzp.cview(), rdzw = m.rdzw.cview(), dss = m.dss.cview();
  const auto etp = m.etp.cview(), etm = m.etm.cview(), ewp = m.ewp.cview(), ewm = m.ewm.cview();
  const auto exner = d.exner.cview(), rw = d.rw.cview(), rw_save = f.rw_save.cview();
  const auto cqu = f.cqu.cview(), cofwt = f.cofwt.cview(), coftz = f.coftz.cview(), cofrz = f.cofrz.cview(),
             cofwr = f.cofwr.cview(), cofwz = f.cofwz.cview();
  const auto a_tri = f.a_tri.cview(), alpha_tri = f.alpha_tri.cview(), gamma_tri = f.gamma_tri.cview();
  const auto tend_ru = f.tend_u.cview(), tend_rho = f.tend_rho.cview(), tend_rt = f.tend_theta.cview(),
             tend_rw = f.tend_w.cview();
  auto ru_p = f.ru_p.view(), rw_p = f.rw_p.view(), rtheta_pp = f.rtheta_pp.view(),
       rtheta_pp_old = f.rtheta_pp_old.view();
  auto ruAvg = f.ruAvg.view(), wwAvg = f.wwAvg.view(), rho_pp = f.rho_pp.view();
  constexpr real rcv = rgas / (cp - rgas);  // :3876
  constexpr real c2 = cp * rcv;             // :3877

  if (small_step != 1) {  // :3881-3921
    // the levels are independent: one thread per edge and level (ruAvg(k) reads only ru_p(k) of the same level)
    parallel_for_levels(1, m.nEdges, nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge, int k) {
      const int cell1 = m.cellsOnEdge(1, iEdge);
      const int cell2 = m.cellsOnEdge(2, iEdge);
      if (!(cell1 <= m.nCellsSolve() || cell2 <= m.nCellsSolve())) return;  // :3901 (always true on one rank)
      real pgrad = ((rtheta_pp(k, cell2) - rtheta_pp(k, cell1)) * m.invDcEdge(iEdge)) / (real(.5) * (zz(k, cell2) + zz(k, cell1)));
      pgrad = cqu(k, iEdge) * real(0.5) * c2 * (exner(k, cell1) + exner(k, cell2)) * pgrad;
      pgrad = pgrad + real(0.5) * m.zxu(k, iEdge) * gravity * (rho_pp(k, cell1) + rho_pp(k, cell2));
      ru_p(k, iEdge) = ru_p(k, iEdge) + dts * (tend_ru(k, iEdge) - (real(1.0) - m.specZoneMaskEdge(iEdge)) * pgrad);
      ruAvg(k, iEdge) = ruAvg(k, iEdge) + ru_p(k, iEdge);
    });
  } else {  // :3924-3950
    parallel_for_levels(1, m.nEdges, nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge, int k) {
      const int cell1 = m.cellsOnEdge(1, iEdge);
      const int cell2 = m.cellsOnEdge(2, iEdge);
      if (!(cell1 <= m.nCellsSolve() || cell2 <= m.nCellsSolve())) return;  // :3934 (always true on one rank)
      ru_p(k, iEdge) = dts * tend_ru(k, iEdge);
      ruAvg(k, iEdge) = ru_p(k, iEdge);
    });
  }
  if (small_step == 1) {  // :3954-3972
    parallel_for_levels(1, m.nCells, nVertLevels, [=] CPPMPAS_LAMBDA(int iCell, int k) { rtheta_pp_old(k, iCell) = real(0.0); });
  } else {
    parallel_for_levels(1, m.nCells, nVertLevels,
                        [=] CPPMPAS_LAMBDA(int iCell, int k) { rtheta_pp_old(k, iCell) = rtheta_pp(k, iCell); });
  }

  // :3978-4105 in three kernels, the statements of a cell in MPAS's order. MPAS's rs / ts column arrays are rows of
  // f.acoustic_rs / f.acoustic_ts (each element written once and read by the same cell's later statements).
  //  1. (small_step 1) rho_pp, rtheta_pp, rw_p, wwAvg zeroed, by cell and level;
  //  2. by cell and level: the specified zone's update (:4093-4103, levels independent) or, elsewhere, rs(k) / ts(k)
  //     of :4001-4026 (the edge sums in MPAS's edge order, then the level's update; they read rho_pp, rtheta_pp,
  //     rw_p of the step before, which this kernel does not write in a cell outside the specified zone);
  //  3. by cell (outside the specified zone): :4030-4091, the vertical implicit solve, which carries from level to
  //     level, reading rs / ts.
  if (!f.acoustic_rs.allocated() || f.acoustic_rs.extent(1) != m.nCells + 1) {
    f.acoustic_rs.allocate({nVertLevels + 1, m.nCells + 1}, real(0.0));
    f.acoustic_ts.allocate({nVertLevels + 1, m.nCells + 1}, real(0.0));
  }
  const auto rs = f.acoustic_rs.view(), ts = f.acoustic_ts.view();
  if (small_step == 1) {
    parallel_for_levels(1, m.nCellsSolve(), nVertLevels + 1, [=] CPPMPAS_LAMBDA(int iCell, int k) {
      wwAvg(k, iCell) = real(0.0);
      rw_p(k, iCell) = real(0.0);
      if (k <= nVertLevels) {
        rho_pp(k, iCell) = real(0.0);
        rtheta_pp(k, iCell) = real(0.0);
      }
    });
  }
  parallel_for_levels(1, m.nCellsSolve(), nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell, int k) {
    if (!(m.specZoneMaskCell(iCell) == real(0.0))) {  // :3992, :4093-4103 the specified zone
      rho_pp(k, iCell) = rho_pp(k, iCell) + dts * tend_rho(k, iCell);
      rtheta_pp(k, iCell) = rtheta_pp(k, iCell) + dts * tend_rt(k, iCell);
      rw_p(k, iCell) = rw_p(k, iCell) + dts * tend_rw(k, iCell);
      wwAvg(k, iCell) = wwAvg(k, iCell) + ewp(k) * rw_p(k, iCell);
      return;
    }
    real tsk = real(0.0), rsk = real(0.0);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {  // :4001-4012
      const int iEdge = m.edgesOnCell(i, iCell);
      const int cell1 = m.cellsOnEdge(1, iEdge);
      const int cell2 = m.cellsOnEdge(2, iEdge);
      const real flux = m.edgesOnCell_sign(i, iCell) * dts * m.dvEdge(iEdge) * ru_p(k, iEdge) * m.invAreaCell(iCell);
      rsk = rsk - flux;
      tsk = tsk - flux * real(0.5) * (theta_m(k, cell2) + theta_m(k, cell1));
    }
    // :4020-4026
    rs(k, iCell) = rho_pp(k, iCell) + dts * tend_rho(k, iCell) + rsk -
                   dts * cofrz(k) * (ewm(k + 1) * rw_p(k + 1, iCell) - ewm(k) * rw_p(k, iCell));
    ts(k, iCell) = rtheta_pp(k, iCell) + dts * tend_rt(k, iCell) + tsk -
                   dts * rdzw(k) * (ewm(k + 1) * coftz(k + 1, iCell) * rw_p(k + 1, iCell) - ewm(k) * coftz(k, iCell) * rw_p(k, iCell));
  });
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    if (!(m.specZoneMaskCell(iCell) == real(0.0))) return;  // done in the kernel above
    for (int k = 2; k <= nVertLevels; ++k) wwAvg(k, iCell) = wwAvg(k, iCell) + ewm(k) * rw_p(k, iCell);  // :4030-4032
    for (int k = 2; k <= nVertLevels; ++k) {  // :4036-4047
      rw_p(k, iCell) =
          rw_p(k, iCell) +
          dts * (tend_rw(k, iCell) -
                 cofwz(k, iCell) * ((etp(k) * zz(k, iCell) * ts(k, iCell) - etp(k - 1) * zz(k - 1, iCell) * ts(k - 1, iCell)) +
                                    (etm(k) * zz(k, iCell) * rtheta_pp(k, iCell) - etm(k - 1) * zz(k - 1, iCell) * rtheta_pp(k - 1, iCell))) -
                 cofwr(k, iCell) * ((etp(k) * rs(k, iCell) + etp(k - 1) * rs(k - 1, iCell)) +
                                    (etm(k) * rho_pp(k, iCell) + etm(k - 1) * rho_pp(k - 1, iCell))) +
                 cofwt(k, iCell) * (etp(k) * ts(k, iCell) + etm(k) * rtheta_pp(k, iCell)) +
                 cofwt(k - 1, iCell) * (etp(k - 1) * ts(k - 1, iCell) + etm(k - 1) * rtheta_pp(k - 1, iCell)));
    }
    for (int k = 2; k <= nVertLevels; ++k)  // :4053-4055
      rw_p(k, iCell) = (rw_p(k, iCell) - (dts * dts) * a_tri(k, iCell) * rw_p(k - 1, iCell)) * alpha_tri(k, iCell);
    for (int k = nVertLevels; k >= 1; --k)  // :4059-4061
      rw_p(k, iCell) = rw_p(k, iCell) - gamma_tri(k, iCell) * rw_p(k + 1, iCell);
    for (int k = 2; k <= nVertLevels; ++k) {  // :4067-4073
      rw_p(k, iCell) = (rw_p(k, iCell) + (rw_save(k, iCell) - rw(k, iCell)) -
                        dts * dss(k, iCell) * (fzm(k) * zz(k, iCell) + fzp(k) * zz(k - 1, iCell)) *
                            (fzm(k) * rho_zz(k, iCell) + fzp(k) * rho_zz(k - 1, iCell)) * w(k, iCell)) /
                           (real(1.0) + dts * dss(k, iCell)) -
                       (rw_save(k, iCell) - rw(k, iCell));
    }
    for (int k = 2; k <= nVertLevels; ++k) wwAvg(k, iCell) = wwAvg(k, iCell) + ewp(k) * rw_p(k, iCell);  // :4078-4080
    for (int k = 1; k <= nVertLevels; ++k) {  // :4086-4091
      rho_pp(k, iCell) = rs(k, iCell) - dts * cofrz(k) * (ewp(k + 1) * rw_p(k + 1, iCell) - ewp(k) * rw_p(k, iCell));
      rtheta_pp(k, iCell) = ts(k, iCell) - dts * rdzw(k) * (ewp(k + 1) * coftz(k + 1, iCell) * rw_p(k + 1, iCell) -
                                                            ewp(k) * coftz(k, iCell) * rw_p(k, iCell));
    }
  });
}

// TI:4112-4193 (theta_m of time level 1)
void atm_divergence_damping_3d(const DycoreConfig& cfg, const Mesh& m, const State& s, DycoreFields& f, real dts) {
  check_arrays(m, &s, nullptr, f);
  const int nVertLevels = m.nVertLevels;
  const auto theta_m = s.theta_m.cview();
  const real rdts = real(1.0) / dts;                                                   // :4153
  const real coef_divdamp = real(2.0) * cfg.config_smdiv * cfg.config_len_disp * rdts;  // :4154
  // the levels are independent: one thread per edge and level
  parallel_for_levels(1, m.nEdges, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {  // :4162-4188
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    if (!(cell1 <= m.nCellsSolve() || cell2 <= m.nCellsSolve())) return;  // :4168 (always true on one rank)
    const real divCell1 = -(f.rtheta_pp(k, cell1) - f.rtheta_pp_old(k, cell1));
    const real divCell2 = -(f.rtheta_pp(k, cell2) - f.rtheta_pp_old(k, cell2));
    f.ru_p(k, iEdge) = f.ru_p(k, iEdge) + coef_divdamp * (divCell2 - divCell1) * (real(1.0) - m.specZoneMaskEdge(iEdge)) /
                                              (theta_m(k, cell1) + theta_m(k, cell2));
  });
}

// TI:4196-4527 (state of time level 2)
void atm_recover_large_step_variables(const Mesh& m, State& s, Diag& d, DycoreFields& f, real dt, int ns,
                                      int rk_step) {
  check_arrays(m, &s, &d, f);
  // as atm_srk3 passes them (TI:2427): ns = 0 would make invNs infinite
  if (rk_step < 1 || rk_step > 3 || ns < 1) throw Error("atm_recover_large_step_variables: rk_step outside 1..3 or ns < 1");
  const int nVertLevels = m.nVertLevels;
  auto rho_zz = f.rho_zz2.view(), w = f.w2.view(), theta_m = f.theta_m2.view(), u = f.u2.view();
  auto rw = d.rw.view(), rtheta_p = d.rtheta_p.view(), rho_p = d.rho_p.view(), ru = d.ru.view(),
       exner = d.exner.view(), pressure_p = d.pressure_p.view();
  auto wwAvg = f.wwAvg.view(), ruAvg = f.ruAvg.view();
  const auto zz = m.zz.cview(), fzm = m.fzm.cview(), fzp = m.fzp.cview();
  const auto rtheta_base = d.rtheta_base.cview(), exner_base = d.exner_base.cview(), rho_base = s.rho_base.cview();
  constexpr real rcv = rgas / (cp - rgas);  // :4382
  constexpr real p0 = real(1.0e+05);              // :4383
  constexpr real rgas_p0 = rgas / p0;       // (rgas/p0) of :4439, folded
  const real cf1 = m.cf1(1), cf2 = m.cf2(1), cf3 = m.cf3(1);

  parallel_for(1, nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int k) {
    rho_zz(k, m.nCells + 1) = real(1.0);  // :4389-4391
  });
  const real invNs = 1 / static_cast<real>(ns);                         // :4397

  // the loops below have independent levels: one thread per element and level (w(k) reads zz, not rho_zz)
  parallel_for_levels(1, m.nCells, nVertLevels + 1, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {  // :4401-4427
    if (k <= nVertLevels) {
      rho_p(k, iCell) = f.rho_p_save(k, iCell) + f.rho_pp(k, iCell);
      rho_zz(k, iCell) = rho_p(k, iCell) + rho_base(k, iCell);
    }
    if (k == 1 || k == nVertLevels + 1) {
      rw(k, iCell) = real(0.0);
      w(k, iCell) = real(0.0);
    } else {
      wwAvg(k, iCell) = f.rw_save(k, iCell) + (wwAvg(k, iCell) * invNs);
      rw(k, iCell) = f.rw_save(k, iCell) + f.rw_p(k, iCell);
      w(k, iCell) = rw(k, iCell) / (fzm(k) * zz(k, iCell) + fzp(k) * zz(k - 1, iCell));
    }
  });

  if (rk_step == 3) {  // :4430-4445
    // the k loop in lane pairs (k, k+1) of libmvec pow, an odd last level pow@plt: level k is a lane unless it is
    // the last level of an odd nVertLevels
    parallel_for_levels(1, m.nCells, nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      // FP32 (the single-precision reference, atm_recover_large_step_variables_work +0x1600: _ZGVbN4vv_powf four
      // levels per call over k = 1 .. 4*(nVertLevels/4), the rest powf@plt; nVertLevels <= 3 all powf@plt)
      const bool vector = libm::mvec_lane(k - 1, nVertLevels);
      rtheta_p(k, iCell) = f.rtheta_p_save(k, iCell) + f.rtheta_pp(k, iCell) -
                           dt * rho_zz(k, iCell) * f.rt_diabatic_tend(k, iCell);
      theta_m(k, iCell) = (rtheta_p(k, iCell) + rtheta_base(k, iCell)) / rho_zz(k, iCell);
      const real x = zz(k, iCell) * rgas_p0 * (rtheta_p(k, iCell) + rtheta_base(k, iCell));
      exner(k, iCell) = vector ? libm::mvec_pow(x, rcv) : libm::pow(x, rcv);
      pressure_p(k, iCell) = zz(k, iCell) * rgas *
                             (exner(k, iCell) * rtheta_p(k, iCell) + rtheta_base(k, iCell) * (exner(k, iCell) - exner_base(k, iCell)));
    });
  } else {  // :4447-4456
    parallel_for_levels(1, m.nCells, nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      rtheta_p(k, iCell) = f.rtheta_p_save(k, iCell) + f.rtheta_pp(k, iCell);
      theta_m(k, iCell) = (rtheta_p(k, iCell) + rtheta_base(k, iCell)) / rho_zz(k, iCell);
    });
  }

  parallel_for_levels(1, m.nEdges, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {  // :4467-4479
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    ruAvg(k, iEdge) = f.ru_save(k, iEdge) + (ruAvg(k, iEdge) * invNs);
    ru(k, iEdge) = f.ru_save(k, iEdge) + f.ru_p(k, iEdge);
    u(k, iEdge) = real(2.) * ru(k, iEdge) / (rho_zz(k, cell1) + rho_zz(k, cell2));
  });

  // by cell and level: level 1's flux from ru(1..3), the others' from ru(k-1..k), summed over the edges in MPAS's order
  parallel_for_levels(1, m.nCells, nVertLevels, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell, int k) {  // :4486-4523
    if (!(m.bdyMaskCell(iCell) <= nRelaxZone)) return;  // :4492 no specified-zone update
    real wk = w(k, iCell);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge = m.edgesOnCell(i, iCell);
      const real flux = k == 1 ? (cf1 * ru(1, iEdge) + cf2 * ru(2, iEdge) + cf3 * ru(3, iEdge))
                               : (fzm(k) * ru(k, iEdge) + fzp(k) * ru(k - 1, iEdge));
      wk = wk + m.edgesOnCell_sign(i, iCell) * (m.zb_cell(k, i, iCell) + sign1(flux) * m.zb3_cell(k, i, iCell)) * flux;
    }
    if (k == 1)
      w(1, iCell) = wk / (cf1 * rho_zz(1, iCell) + cf2 * rho_zz(2, iCell) + cf3 * rho_zz(3, iCell));
    else
      w(k, iCell) = wk / (fzm(k) * rho_zz(k, iCell) + fzp(k) * rho_zz(k - 1, iCell));
  });
}

// TI:7668-7832
void atm_rk_dynamics_substep_finish(const Mesh& m, State& s, Diag& d, DycoreFields& f, int dynamics_substep,
                                    int dynamics_split) {
  check_arrays(m, &s, &d, f);
  if (dynamics_split < 1 || dynamics_substep < 1 || dynamics_substep > dynamics_split)
    throw Error("atm_rk_dynamics_substep_finish: dynamics_substep outside 1..dynamics_split");
  const int nVertLevels = m.nVertLevels;
  parallel_for(1, nVertLevels, [=, m = view(m), s = view(s)] CPPMPAS_LAMBDA(int k) {
    s.theta_m(k, m.nCells + 1) = real(0.0);  // :7730
  });
  const real inv_dynamics_split = real(1.0) / static_cast<real>(dynamics_split);  // :7733
  if (dynamics_substep < dynamics_split) {  // :7735-7767
    parallel_for_levels(1, m.nEdges, nVertLevels, [=, s = view(s), d = view(d), f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {
      f.ru_save(k, iEdge) = d.ru(k, iEdge);
      s.u(k, iEdge) = f.u2(k, iEdge);
    });
    parallel_for_levels(1, m.nCells, nVertLevels, [=, s = view(s), d = view(d), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      f.rtheta_p_save(k, iCell) = d.rtheta_p(k, iCell);
      f.rho_p_save(k, iCell) = d.rho_p(k, iCell);
      s.theta_m(k, iCell) = f.theta_m2(k, iCell);
      s.rho_zz(k, iCell) = f.rho_zz2(k, iCell);
    });
    parallel_for_levels(1, m.nCells, nVertLevels + 1, [=, s = view(s), d = view(d), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      f.rw_save(k, iCell) = d.rw(k, iCell);
      s.w(k, iCell) = f.w2(k, iCell);
    });
  }
  if (dynamics_substep == 1) {  // :7769-7785
    parallel_for_levels(1, m.nEdges, nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {
      f.ruAvg_split(k, iEdge) = f.ruAvg(k, iEdge);
    });
    parallel_for_levels(1, m.nCells, nVertLevels + 1, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      f.wwAvg_split(k, iCell) = f.wwAvg(k, iCell);
    });
  } else {  // :7786-7803
    parallel_for_levels(1, m.nEdges, nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {
      f.ruAvg_split(k, iEdge) = f.ruAvg(k, iEdge) + f.ruAvg_split(k, iEdge);
    });
    parallel_for_levels(1, m.nCells, nVertLevels + 1, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      f.wwAvg_split(k, iCell) = f.wwAvg(k, iCell) + f.wwAvg_split(k, iCell);
    });
  }
  if (dynamics_substep == dynamics_split) {  // :7805-7829
    parallel_for_levels(1, m.nEdges, nVertLevels, [=, f = view(f)] CPPMPAS_LAMBDA(int iEdge, int k) {
      f.ruAvg(k, iEdge) = f.ruAvg_split(k, iEdge) * inv_dynamics_split;
    });
    parallel_for_levels(1, m.nCells, nVertLevels + 1, [=, f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      f.wwAvg(k, iCell) = f.wwAvg_split(k, iCell) * inv_dynamics_split;
    });
    parallel_for_levels(1, m.nCells, nVertLevels, [=, s = view(s), f = view(f)] CPPMPAS_LAMBDA(int iCell, int k) {
      s.rho_zz(k, iCell) = f.rho_zz_old_split(k, iCell);
    });
  }
}

// ---------------------------------------------------------------------------------------------------------------
// The limited-area routines of atm_srk3 (TI:7836-8504); cellSolveStart..cellSolveEnd = cellStart..cellEnd = 1..nCells,
// edgeSolveStart..edgeSolveEnd = edgeStart..edgeEnd = 1..nEdges on one rank.

// TI:7836-7898 atm_zero_gradient_w_bdy (w of time level 2)
void atm_zero_gradient_w_bdy(const Mesh& m, DycoreFields& f) {
  const int nVertLevels = m.nVertLevels;
  auto w = f.w2.view();
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    if (m.bdyMaskCell(iCell) > nRelaxZone)
      for (int k = 2; k <= nVertLevels; ++k) w(k, iCell) = real(0.0);  // :7892-7893 (the WCS fix of 20240806)
  });
}

// TI:7902-7966 atm_bdy_adjust_dynamics_speczone_tend
void atm_bdy_adjust_dynamics_speczone_tend(const Mesh& m, DycoreFields& f) {
  const int nVertLevels = m.nVertLevels;
  const auto ru_driving_tend = f.ru_driving_tend.cview(), rt_driving_tend = f.rt_driving_tend.cview(),
             rho_driving_tend = f.rho_driving_tend.cview();
  auto tend_ru = f.tend_u.view(), tend_rho = f.tend_rho.view(), tend_rt = f.tend_theta.view(),
       tend_rw = f.tend_w.view(), rt_diabatic_tend = f.rt_diabatic_tend.view();
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :7941-7953
    if (m.bdyMaskCell(iCell) > nRelaxZone)
      for (int k = 1; k <= nVertLevels; ++k) {
        tend_rho(k, iCell) = rho_driving_tend(k, iCell);
        tend_rt(k, iCell) = rt_driving_tend(k, iCell);
        tend_rw(k, iCell) = real(0.);
        rt_diabatic_tend(k, iCell) = real(0.);
      }
  });
  parallel_for(1, m.nEdgesSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {  // :7956-7964
    if (m.bdyMaskEdge(iEdge) > nRelaxZone)
      for (int k = 1; k <= nVertLevels; ++k) tend_ru(k, iEdge) = ru_driving_tend(k, iEdge);
  });
}

// TI:7970-8207 atm_bdy_adjust_dynamics_relaxzone_tend (ru of the diag pool, theta_m and rho_zz of time level 2; dt
// the time step). (real(mask) - 1.)/real(nRelaxZone)/(50.*dt*scale) is ((mask - 1)/5)/((50*dt)*scale);
// dcEdge**2 is dcEdge*dcEdge.
void atm_bdy_adjust_dynamics_relaxzone_tend(const DycoreConfig& cfg, const Mesh& m, const Diag& d, DycoreFields& f,
                                            real dt) {
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "atm_bdy_adjust_dynamics_relaxzone_tend");
  const real divdamp_coef = cfg.config_relax_zone_divdamp_coef;  // :8044-8049
  const int vertexDegree = m.vertexDegree;
  const auto ru = d.ru.cview(), theta_m = f.theta_m2.cview(), rho_zz = f.rho_zz2.cview();
  const auto ru_driving_values = f.ru_driving_values.cview(), rt_driving_values = f.rt_driving_values.cview(),
             rho_driving_values = f.rho_driving_values.cview();
  auto tend_ru = f.tend_u.view(), tend_rho = f.tend_rho.view(), tend_rt = f.tend_theta.view();
  // First, Rayleigh damping terms for ru, rtheta_m and rho_zz (:8055-8078)
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    if ((m.bdyMaskCell(iCell) > 1) && (m.bdyMaskCell(iCell) <= nRelaxZone)) {
      const real rayleigh_damping_coef = (static_cast<real>(m.bdyMaskCell(iCell)) - real(1.)) / static_cast<real>(nRelaxZone) /
                                         (real(50.) * dt * m.meshScalingRegionalCell(iCell));
      for (int k = 1; k <= nVertLevels; ++k) {
        tend_rho(k, iCell) = tend_rho(k, iCell) - rayleigh_damping_coef * (rho_zz(k, iCell) - rho_driving_values(k, iCell));
        tend_rt(k, iCell) = tend_rt(k, iCell) - rayleigh_damping_coef * (rho_zz(k, iCell) * theta_m(k, iCell) -
                                                                         rt_driving_values(k, iCell));
      }
    }
  });
  parallel_for(1, m.nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {
    if ((m.bdyMaskEdge(iEdge) > 1) && (m.bdyMaskEdge(iEdge) <= nRelaxZone)) {
      const real rayleigh_damping_coef = (static_cast<real>(m.bdyMaskEdge(iEdge)) - real(1.)) / static_cast<real>(nRelaxZone) /
                                         (real(50.) * dt * m.meshScalingRegionalEdge(iEdge));
      for (int k = 1; k <= nVertLevels; ++k)
        tend_ru(k, iEdge) = tend_ru(k, iEdge) - rayleigh_damping_coef * (ru(k, iEdge) - ru_driving_values(k, iEdge));
    }
  });
  // Second, the horizontal filter for rtheta_m and rho_zz (:8080-8110)
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    if ((m.bdyMaskCell(iCell) > 1) && (m.bdyMaskCell(iCell) <= nRelaxZone)) {
      const real laplacian_filter_coef = (static_cast<real>(m.bdyMaskCell(iCell)) - real(1.)) / static_cast<real>(nRelaxZone) /
                                         (real(10.) * dt * m.meshScalingRegionalCell(iCell));
      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
        const int iEdge = m.edgesOnCell(i, iCell);
        const real edge_sign = m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge) * m.invDcEdge(iEdge) * laplacian_filter_coef;
        const int cell1 = m.cellsOnEdge(1, iEdge);
        const int cell2 = m.cellsOnEdge(2, iEdge);
        for (int k = 1; k <= nVertLevels; ++k) {
          tend_rt(k, iCell) = tend_rt(k, iCell) +
                              edge_sign * ((rho_zz(k, cell2) * theta_m(k, cell2) - rt_driving_values(k, cell2)) -
                                           (rho_zz(k, cell1) * theta_m(k, cell1) - rt_driving_values(k, cell1)));
          tend_rho(k, iCell) = tend_rho(k, iCell) + edge_sign * ((rho_zz(k, cell2) - rho_driving_values(k, cell2)) -
                                                                 (rho_zz(k, cell1) - rho_driving_values(k, cell1)));
        }
      }
    }
  });
  // Third (and last), the horizontal filter for ru (:8112-8201)
  parallel_for(1, m.nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {
    if (!((m.bdyMaskEdge(iEdge) > 1) && (m.bdyMaskEdge(iEdge) <= nRelaxZone))) return;
    Column<real> divergence1(nVertLevels + 1), divergence2(nVertLevels + 1), vorticity1(nVertLevels + 1),
        vorticity2(nVertLevels + 1);
    const real laplacian_filter_coef = m.dcEdge(iEdge) * m.dcEdge(iEdge) *
                                       (static_cast<real>(m.bdyMaskEdge(iEdge)) - real(1.)) / static_cast<real>(nRelaxZone) /
                                       (real(10.) * dt * m.meshScalingRegionalEdge(iEdge));
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    const int vertex1 = m.verticesOnEdge(1, iEdge);
    const int vertex2 = m.verticesOnEdge(2, iEdge);
    const real r_dc = m.invDcEdge(iEdge);
    const real r_dv = sel_min(m.invDvEdge(iEdge), 4 * m.invDcEdge(iEdge));  // min(invDvEdge, 4*invDcEdge)
    int iCell = cell1;
    real invArea = m.invAreaCell(iCell);
    for (int k = 1; k <= nVertLevels; ++k) {
      divergence1[k] = real(0.);
      divergence2[k] = real(0.);
      vorticity1[k] = real(0.);
      vorticity2[k] = real(0.);
    }
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge_div = m.edgesOnCell(i, iCell);
      const real edge_sign = invArea * m.dvEdge(iEdge_div) * m.edgesOnCell_sign(i, iCell);
      for (int k = 1; k <= nVertLevels; ++k)
        divergence1[k] = divergence1[k] + edge_sign * (ru(k, iEdge_div) - ru_driving_values(k, iEdge_div));
    }
    iCell = cell2;
    invArea = m.invAreaCell(iCell);
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge_div = m.edgesOnCell(i, iCell);
      const real edge_sign = invArea * m.dvEdge(iEdge_div) * m.edgesOnCell_sign(i, iCell);
      for (int k = 1; k <= nVertLevels; ++k)
        divergence2[k] = divergence2[k] + edge_sign * (ru(k, iEdge_div) - ru_driving_values(k, iEdge_div));
    }
    int iVertex = vertex1;
    for (int i = 1; i <= vertexDegree; ++i) {
      const int iEdge_vort = m.edgesOnVertex(i, iVertex);
      const real edge_sign = m.invAreaTriangle(iVertex) * m.dcEdge(iEdge_vort) * m.edgesOnVertex_sign(i, iVertex);
      for (int k = 1; k <= nVertLevels; ++k)
        vorticity1[k] = vorticity1[k] + edge_sign * (ru(k, iEdge_vort) - ru_driving_values(k, iEdge_vort));
    }
    iVertex = vertex2;
    for (int i = 1; i <= vertexDegree; ++i) {
      const int iEdge_vort = m.edgesOnVertex(i, iVertex);
      const real edge_sign = m.invAreaTriangle(iVertex) * m.dcEdge(iEdge_vort) * m.edgesOnVertex_sign(i, iVertex);
      for (int k = 1; k <= nVertLevels; ++k)
        vorticity2[k] = vorticity2[k] + edge_sign * (ru(k, iEdge_vort) - ru_driving_values(k, iEdge_vort));
    }
    for (int k = 1; k <= nVertLevels; ++k)  // :8193-8197
      tend_ru(k, iEdge) = tend_ru(k, iEdge) + laplacian_filter_coef * (divdamp_coef * (divergence2[k] - divergence1[k]) * r_dc -
                                                                       (vorticity2[k] - vorticity1[k]) * r_dv);
  });
}

// TI:8210-8247 atm_bdy_reset_speczone_values (theta_m of time level 2, rtheta_p and rtheta_base of the diag pool)
void atm_bdy_reset_speczone_values(const Mesh& m, Diag& d, DycoreFields& f) {
  const int nVertLevels = m.nVertLevels;
  const auto rt_driving_values = f.rt_driving_values.cview(), rho_driving_values = f.rho_driving_values.cview();
  const auto rtheta_base = d.rtheta_base.cview();
  auto theta_m = f.theta_m2.view(), rtheta_p = d.rtheta_p.view();
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    if (m.bdyMaskCell(iCell) > nRelaxZone)
      for (int k = 1; k <= nVertLevels; ++k) {
        theta_m(k, iCell) = rt_driving_values(k, iCell) / rho_driving_values(k, iCell);
        rtheta_p(k, iCell) = rt_driving_values(k, iCell) - rtheta_base(k, iCell);
      }
  });
}

// TI:8250-8425 atm_bdy_adjust_scalars (scalars of time level 2; dt the time step, dt_rk the transport substep).
// scalars_tmp(num_scalars, nVertLevels, cellSolveStart:cellSolveEnd) is a scratch array of the whole block here: the
// first loop writes the element of its own cell only, the second (after the barrier) reads it.
void atm_bdy_adjust_scalars(const Mesh& m, DycoreFields& f, real dt, real dt_rk) {
  const int nVertLevels = m.nVertLevels;
  const int num_scalars = f.scalars2.extent(0);
  if (!f.scalars_tmp.allocated() || f.scalars_tmp.extents() != f.scalars2.extents())
    f.scalars_tmp.allocate(f.scalars2.extents(), real(0.0));
  const auto scalars_driving = f.scalars_driving.cview();
  auto scalars_new = f.scalars2.view(), scalars_tmp = f.scalars_tmp.view();
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :8336-8398
    if ((m.bdyMaskCell(iCell) > 1) && (m.bdyMaskCell(iCell) <= nRelaxZone)) {  // relaxation zone
      const real laplacian_filter_coef = dt_rk * (static_cast<real>(m.bdyMaskCell(iCell)) - real(1.)) /
                                         static_cast<real>(nRelaxZone) / (real(10.) * dt * m.meshScalingRegionalCell(iCell));
      const real rayleigh_damping_coef = laplacian_filter_coef / real(5.0);
      for (int k = 1; k <= nVertLevels; ++k)
        for (int iScalar = 1; iScalar <= num_scalars; ++iScalar)
          scalars_tmp(iScalar, k, iCell) = scalars_new(iScalar, k, iCell);
      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {  // the 2nd-order laplacian filter
        const int iEdge = m.edgesOnCell(i, iCell);
        const real edge_sign = m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge) * m.invDcEdge(iEdge) * laplacian_filter_coef;
        const int cell1 = m.cellsOnEdge(1, iEdge);
        const int cell2 = m.cellsOnEdge(2, iEdge);
        for (int k = 1; k <= nVertLevels; ++k)
          for (int iScalar = 1; iScalar <= num_scalars; ++iScalar) {
            const real filter_flux = edge_sign * ((scalars_new(iScalar, k, cell2) - scalars_driving(iScalar, k, cell2)) -
                                                  (scalars_new(iScalar, k, cell1) - scalars_driving(iScalar, k, cell1)));
            scalars_tmp(iScalar, k, iCell) = scalars_tmp(iScalar, k, iCell) + filter_flux;
          }
      }
      for (int k = 1; k <= nVertLevels; ++k)  // the Rayleigh damping component
        for (int iScalar = 1; iScalar <= num_scalars; ++iScalar)
          scalars_tmp(iScalar, k, iCell) =
              scalars_tmp(iScalar, k, iCell) -
              rayleigh_damping_coef * (scalars_new(iScalar, k, iCell) - scalars_driving(iScalar, k, iCell));
    } else if (m.bdyMaskCell(iCell) > nRelaxZone) {  // specified zone
      for (int k = 1; k <= nVertLevels; ++k)
        for (int iScalar = 1; iScalar <= num_scalars; ++iScalar)
          scalars_tmp(iScalar, k, iCell) = scalars_driving(iScalar, k, iCell);
    }
  });
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :8402-8413
    if (m.bdyMaskCell(iCell) > 1)
      for (int k = 1; k <= nVertLevels; ++k)
        for (int iScalar = 1; iScalar <= num_scalars; ++iScalar)
          scalars_new(iScalar, k, iCell) = scalars_tmp(iScalar, k, iCell);
  });
}

// TI:8429-8504 atm_bdy_set_scalars (scalars of time level 2)
void atm_bdy_set_scalars(const Mesh& m, DycoreFields& f) {
  const int nVertLevels = m.nVertLevels;
  const int num_scalars = f.scalars2.extent(0);
  const auto scalars_driving = f.scalars_driving.cview();
  auto scalars_new = f.scalars2.view();
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    if (m.bdyMaskCell(iCell) > nRelaxZone)
      for (int k = 1; k <= nVertLevels; ++k)
        for (int iScalar = 1; iScalar <= num_scalars; ++iScalar)
          scalars_new(iScalar, k, iCell) = scalars_driving(iScalar, k, iCell);
  });
}

// ---------------------------------------------------------------------------------------------------------------
// TI:1855-2882
void atm_srk3(const DycoreConfig& cfg, const Mesh& m, State& s, Diag& d, DycoreFields& f, real dt) {
  check_dycore_supported(cfg, m, s);
  check_arrays(m, &s, &d, f);
  if (cfg.config_physics_suite != "none" && (!f.phys.get_tend || !f.phys.microphysics))
    throw Error("atm_srk3: config_physics_suite = '" + cfg.config_physics_suite + "' without the physics coupling");
  if (cfg.config_apply_lbcs && (!f.lbc || !f.lbc->read_once))
    throw Error("atm_srk3: config_apply_lbcs = true without the lateral boundary conditions (mpas_atm_update_bdy_tend)");
  const LbcFields* lbc = f.lbc;
  const long long now_s = f.now_s;
  const int nVertLevels = m.nVertLevels;
  parallel_for(1, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int k) {
    f.qtot(k, m.nCells + 1) = real(0.0);  // :2023-2028
  });
  // :2031-2047 scratch physics tendencies, garbage column zeroed
  parallel_for(1, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int k) {
    f.tend_rtheta_physics(k, m.nCells + 1) = real(0.0);
    f.tend_rho_physics(k, m.nCells + 1) = real(0.0);
    f.tend_ru_physics(k, m.nEdges + 1) = real(0.0);
  });
  // :2053-2061
  int dynamics_split = cfg.config_dynamics_split_steps;
  real dt_dynamics = dt;
  if (cfg.config_split_dynamics_transport) {
    dt_dynamics = dt / static_cast<real>(dynamics_split);
  } else {
    dynamics_split = 1;
    dt_dynamics = dt;
  }
  const int number_of_sub_steps = cfg.config_number_of_sub_steps;  // :2064
  real rk_timestep[4], rk_sub_timestep[4];
  int number_sub_steps[4];
  // :2080-2092 (config_time_integration_order = 2)
  rk_timestep[1] = dt_dynamics / real(2.);
  rk_timestep[2] = dt_dynamics / real(2.);
  rk_timestep[3] = dt_dynamics;
  rk_sub_timestep[1] = dt_dynamics / static_cast<real>(number_of_sub_steps);
  rk_sub_timestep[2] = dt_dynamics / static_cast<real>(number_of_sub_steps);
  rk_sub_timestep[3] = dt_dynamics / static_cast<real>(number_of_sub_steps);
  number_sub_steps[1] = std::max(1, number_of_sub_steps / 2);
  number_sub_steps[2] = std::max(1, number_of_sub_steps / 2);
  number_sub_steps[3] = number_of_sub_steps;
  // :2105 exchange_halo_group 'dynamics:theta_m,scalars,pressure_p,rtheta_p' (mpas_atm_halos.F:198-206): time level 1,
  // cells, layers 1 and 2 (core/halo.hpp; no-op on one rank)
  halo_exchange(m, s.theta_m, Element::Cell, {1, 2});
  halo_exchange(m, s.scalars, Element::Cell, {1, 2});
  halo_exchange(m, d.pressure_p, Element::Cell, {1, 2});
  halo_exchange(m, d.rtheta_p, Element::Cell, {1, 2});
  {
    timers::Scope t_("atm_rk_integration_setup");
    atm_rk_integration_setup(m, s, d, f);  // :2113
  }
  {
    timers::Scope t_("atm_compute_moist_coefficients");
    atm_compute_moist_coefficients(m, f);  // :2129
  }
  // :2141-2151 (pre/post_physics_get_tend are OpenACC-only): the physics' tendencies (on the host), or none (the
  // suite 'none')
  {
    timers::Scope t_("physics_get_tend");
    if (f.phys.get_tend)
      f.phys.get_tend(s, d, f);
    else
      physics_get_tend(m, s, f);
  }
  // :2166-2174 IAU (core_atmosphere/atm_iau.hpp; pre/post_add_tend_anal_incr are OpenACC-only)
  if (cfg.config_IAU_option != "off") {
    if (!f.iau) throw Error("atm_srk3: config_IAU_option = '" + cfg.config_IAU_option + "' without the 'iau' stream");
    atm_add_tend_anal_incr(*f.iau, m, s, d, f, f.itimestep, dt);
  }
  for (int dynamics_substep = 1; dynamics_substep <= dynamics_split; ++dynamics_substep) {  // :2178
    {
      timers::Scope t_("atm_compute_vert_imp_coefs");
      atm_compute_vert_imp_coefs(m, s, d, f, rk_sub_timestep[1]);  // :2184-2193
    }
    halo_exchange(m, d.exner, Element::Cell, {1, 2});  // :2199 'dynamics:exner' (mpas_atm_halos.F:248)
    for (int rk_step = 1; rk_step <= 3; ++rk_step) {              // :2207
      // :2227-2245 delsq_* and dpdz are re-allocated per rk_step with the garbage column zeroed
      parallel_for(1, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int k) {
        f.delsq_theta(k, m.nCells + 1) = real(0.0);
        f.delsq_w(k, m.nCells + 1) = real(0.0);
        f.delsq_divergence(k, m.nCells + 1) = real(0.0);
        f.delsq_u(k, m.nEdges + 1) = real(0.0);
        f.delsq_vorticity(k, m.nVertices + 1) = real(0.0);
        f.dpdz(k, m.nCells + 1) = real(0.0);
      });
      {
        timers::Scope t_("atm_compute_dyn_tend");
        atm_compute_dyn_tend(cfg, m, s, d, f, rk_step, dt);  // :2250 (dt: the full time step)
      }
      halo_exchange(m, f.tend_u, Element::Edge, {1});  // :2283 'dynamics:tend_u', layer 1 only (mpas_atm_halos.F:252)
      {
        timers::Scope t_("small_step_prep");
        atm_set_smlstep_pert_variables(m, f);  // :2291
      }
      if (cfg.config_apply_lbcs) {  // :2300-2351 the boundary tendencies of the dry dynamics in the specified zone
        mpas_atm_get_bdy_tend(*lbc, LbcField::ru, f.ru_driving_tend);
        mpas_atm_get_bdy_tend(*lbc, LbcField::rtheta_m, f.rt_driving_tend);
        mpas_atm_get_bdy_tend(*lbc, LbcField::rho_zz, f.rho_driving_tend);
        atm_bdy_adjust_dynamics_speczone_tend(m, f);
        // the horizontal filters and Rayleigh damping of the relaxation zone
        const real time_dyn_step = dt_dynamics * static_cast<real>(dynamics_substep - 1) + rk_timestep[rk_step];
        mpas_atm_get_bdy_state(*lbc, now_s, LbcField::ru, time_dyn_step, f.ru_driving_values);
        mpas_atm_get_bdy_state(*lbc, now_s, LbcField::rtheta_m, time_dyn_step, f.rt_driving_values);
        mpas_atm_get_bdy_state(*lbc, now_s, LbcField::rho_zz, time_dyn_step, f.rho_driving_values);
        atm_bdy_adjust_dynamics_relaxzone_tend(cfg, m, d, f, dt);
      }
      for (int small_step = 1; small_step <= number_sub_steps[rk_step]; ++small_step) {  // :2359-2408
        halo_exchange(m, f.rho_pp, Element::Cell, {1});  // :2364 'dynamics:rho_pp', layer 1 (mpas_atm_halos.F:256)
        {
          timers::Scope t_("atm_advance_acoustic_step");
          atm_advance_acoustic_step(m, s, d, f, rk_sub_timestep[rk_step], small_step);  // :2372
        }
        halo_exchange(m, f.rtheta_pp, Element::Cell, {1});  // :2391 'dynamics:rtheta_pp', layer 1 (mpas_atm_halos.F:260)
        {
          timers::Scope t_("atm_divergence_damping_3d");
          atm_divergence_damping_3d(cfg, m, s, f, rk_sub_timestep[rk_step]);  // :2401
        }
      }
      // :2419 'dynamics:rw_p,ru_p,rho_pp,rtheta_pp' (mpas_atm_halos.F:209-217): rw_p layer 1, ru_p layer 2 only, rho_pp
      // layers 1 and 2, rtheta_pp layer 2 only (the comment at :2411 names other layers; the group is what runs)
      halo_exchange(m, f.rw_p, Element::Cell, {1});
      halo_exchange(m, f.ru_p, Element::Edge, {2});
      halo_exchange(m, f.rho_pp, Element::Cell, {1, 2});
      halo_exchange(m, f.rtheta_pp, Element::Cell, {2});
      {
        timers::Scope t_("atm_recover_large_step_variables");
        atm_recover_large_step_variables(m, s, d, f, rk_timestep[rk_step], number_sub_steps[rk_step], rk_step);  // :2427
      }
      if (cfg.config_apply_lbcs) {  // :2442-2485 u (time level 2) and ru in the specified zone
        const real time_dyn_step = dt_dynamics * static_cast<real>(dynamics_substep - 1) + rk_timestep[rk_step];
        mpas_atm_get_bdy_state(*lbc, now_s, LbcField::u, time_dyn_step, f.ru_driving_values);
        {
          const auto drv = f.ru_driving_values.cview();
          auto u = f.u2.view();
          parallel_for(1, m.nEdgesSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {  // :2457-2465
            if (m.bdyMaskEdge(iEdge) > nRelaxZone)
              for (int k = 1; k <= nVertLevels; ++k) u(k, iEdge) = drv(k, iEdge);
          });
        }
        mpas_atm_get_bdy_state(*lbc, now_s, LbcField::ru, time_dyn_step, f.ru_driving_values);
        {
          const auto drv = f.ru_driving_values.cview();
          auto ru = d.ru.view();
          parallel_for(1, m.nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {  // :2472-2480
            if (m.bdyMaskEdge(iEdge) > nRelaxZone)
              for (int k = 1; k <= nVertLevels; ++k) ru(k, iEdge) = drv(k, iEdge);
          });
        }
      }
      // :2492-2497 u of time level 2: 'dynamics:u_123' (layers 1-3) with config_apply_lbcs, else 'dynamics:u_3' (layer 3
      // only: layers 1 and 2 are recovered from ru_p and rho_zz on this rank), mpas_atm_halos.F:264-268
      if (cfg.config_apply_lbcs)
        halo_exchange(m, f.u2, Element::Edge, {1, 2, 3});
      else
        halo_exchange(m, f.u2, Element::Edge, {3});
      if (cfg.config_scalar_advection && !cfg.config_split_dynamics_transport) {  // :2504-2507
        {
          timers::Scope t_(rk_step < 3 ? "atm_advance_scalars" : "atm_advance_scalars_mono");
          advance_scalars(cfg, m, s, f, rk_step, rk_timestep);
        }
        if (cfg.config_apply_lbcs) halo_exchange(m, f.scalars2, Element::Cell, {1, 2});  // :2514 'dynamics:scalars'
      }
      // :2543-2551 ke_vertex / ke_edge re-allocated, garbage column zeroed
      parallel_for(1, nVertLevels, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int k) {
        f.sdw.ke_vertex(k, m.nVertices + 1) = real(0.0);
        f.sdw.ke_edge(k, m.nEdges + 1) = real(0.0);
      });
      {
        timers::Scope t_("atm_compute_solve_diagnostics");
        atm_compute_solve_diagnostics(dt, cfg.config_apvm_upwinding, m, f.rho_zz2, f.u2, d, f.sdw, 1, m.nCells, 1,
                                      m.nVertices, 1, m.nEdges, rk_step);  // :2556
      }
      // :2575-2586 'dynamics:w,pv_edge,rho_edge[,scalars]' (mpas_atm_halos.F:220-234): w and scalars of time level 2,
      // layers 1 and 2; scalars only with coupled scalar transport
      halo_exchange(m, f.w2, Element::Cell, {1, 2});
      halo_exchange(m, d.pv_edge, Element::Edge, {1, 2});
      halo_exchange(m, d.rho_edge, Element::Edge, {1, 2});
      if (cfg.config_scalar_advection && !cfg.config_split_dynamics_transport)
        halo_exchange(m, f.scalars2, Element::Cell, {1, 2});
      if (cfg.config_apply_lbcs) {
        atm_zero_gradient_w_bdy(m, f);                    // :2592-2601
        halo_exchange(m, f.w2, Element::Cell, {1, 2});    // :2605 'dynamics:w'
      }
    }
    // :2612-2624 'dynamics:theta_m,pressure_p,rtheta_p' (mpas_atm_halos.F:237-243) between dynamics substeps: theta_m of
    // time level 2, layers 1 and 2
    if (dynamics_substep < dynamics_split) {
      halo_exchange(m, f.theta_m2, Element::Cell, {1, 2});
      halo_exchange(m, d.pressure_p, Element::Cell, {1, 2});
      halo_exchange(m, d.rtheta_p, Element::Cell, {1, 2});
    }
    {
      timers::Scope t_("atm_rk_dynamics_substep_finish");
      atm_rk_dynamics_substep_finish(m, s, d, f, dynamics_substep, dynamics_split);  // :2645
    }
  }
  if (cfg.config_scalar_advection && cfg.config_split_dynamics_transport) {  // :2674-2700
    rk_timestep[1] = dt / real(3.);
    rk_timestep[2] = dt / real(2.);
    rk_timestep[3] = dt;
    if (cfg.config_time_integration_order == 2) rk_timestep[1] = dt / real(2.);
    for (int rk_step = 1; rk_step <= 3; ++rk_step) {
      {
        timers::Scope t_(rk_step < 3 ? "atm_advance_scalars" : "atm_advance_scalars_mono");
        advance_scalars(cfg, m, s, f, rk_step, rk_timestep);
      }
      if (cfg.config_apply_lbcs) {  // :2688-2717 the scalars driving the boundary, at rk_timestep(rk_step)
        halo_exchange(m, f.scalars2, Element::Cell, {1, 2});  // :2694 'dynamics:scalars'
        mpas_atm_get_bdy_state(*lbc, now_s, LbcField::scalars, rk_timestep[rk_step], f.scalars_driving);
        atm_bdy_adjust_scalars(m, f, dt, rk_timestep[rk_step]);
      }
      if (rk_step < 3) halo_exchange(m, f.scalars2, Element::Cell, {1, 2});  // :2723-2726 'dynamics:scalars'
    }
  }
  // :2744 mpas_reconstruct of u at time level 2
  mpas_reconstruct_2d(m, f.u2, d.uReconstructX, d.uReconstructY, d.uReconstructZ, d.uReconstructZonal,
                      d.uReconstructMeridional);
  // :2758-2788 rqvdynten, rthdynten for cu_grell_freitas / cu_ntiedtke (on the host)
  if (f.phys.dyn_tend_for_convection) f.phys.dyn_tend_for_convection(s, f, dt);
  clamp_negative_scalars(f.scalars2);  // :2799-2800
  // :2806-2817 microphysics (pre_ / post_microphysics are OpenACC-only) on time level 2
  if (f.phys.microphysics) {
    timers::Scope t_("microphysics");
    f.phys.microphysics(s, d, f);  // the physics suite's driver_microphysics (on the host)
  } else if (cfg.config_microp_scheme != "off" && cfg.config_microp_scheme != "suite") {
    if (!f.mp.active) throw Error("atm_srk3: config_microp_scheme = '" + cfg.config_microp_scheme + "' without microphysics_init");
    timers::Scope t_("microphysics");
    driver_microphysics(m, s, f.theta_m2, f.rho_zz2, f.scalars2, d, f.rt_diabatic_tend, f.mp);
  }
  if (cfg.config_apply_lbcs) {
    // :2828-2849 theta_m and rtheta_p of the specified zone after the microphysics, at the end of the time step
    const real time_dyn_step = dt;
    mpas_atm_get_bdy_state(*lbc, now_s, LbcField::rtheta_m, time_dyn_step, f.rt_driving_values);
    mpas_atm_get_bdy_state(*lbc, now_s, LbcField::rho_zz, time_dyn_step, f.rho_driving_values);
    atm_bdy_reset_speczone_values(m, d, f);
    // :2852-2878 the scalars of the specified zone
    halo_exchange(m, f.scalars2, Element::Cell, {1, 2});  // :2857 'dynamics:scalars'
    mpas_atm_get_bdy_state(*lbc, now_s, LbcField::scalars, dt, f.scalars_driving);
    atm_bdy_set_scalars(m, f);
  }
  // :2880 summarize_timestep writes only to the log
}

// TI:2799-2800: where (scalars_2 < 0.0) scalars_2 = 0.0, the whole array (garbage column included); -0.0 is not < 0
void clamp_negative_scalars(FArray<real>& scalars) {
  const auto scalars_2 = scalars.view();
  parallel_for_n(scalars.size(), [=] CPPMPAS_LAMBDA(std::size_t i) {
    if (scalars_2[i] < real(0.0)) scalars_2[i] = real(0.0);
  });
}

void atm_timestep(const DycoreConfig& cfg, const Mesh& m, State& s, Diag& d, DycoreFields& f, real dt,
                  const std::string& xtime_new) {
  if (xtime_new.size() > 64) throw Error("atm_timestep: xtime longer than StrLen = 64");
  {
    // atm_srk3 runs only launches (core/backend.hpp AsyncRegion); a limited-area run reads its boundary files on the
    // host in it (mpas_atm_get_bdy_state) and waits for every launch as before
    std::optional<gpu::AsyncRegion> async;
    if (!cfg.config_apply_lbcs) async.emplace("atm_srk3");
    atm_srk3(cfg, m, s, d, f, dt);  // TI:1829
    if (async) async->end();
  }
  // TI:1836-1842; xtime is character(len=StrLen = 64), blank-padded as the input stream holds it
  f.xtime2 = xtime_new;
  f.xtime2.resize(64, ' ');
  f.Time2 = s.Time(1) + dt;         // TI:1844-1849
}

void shift_time_levels(State& s, DycoreFields& f) {
  std::swap(s.u, f.u2);
  std::swap(s.w, f.w2);
  std::swap(s.theta_m, f.theta_m2);
  std::swap(s.rho_zz, f.rho_zz2);
  std::swap(s.scalars, f.scalars2);
  std::swap(s.xtime, f.xtime2);
  std::swap(s.Time(1), f.Time2);
}

void atm_compute_output_diagnostics(const Mesh& m, State& s, Diag& d) {
  if (m.nVertLevels < 1 || !has(s.theta_m, {m.nVertLevels, m.nCells + 1}, true) ||
      !has(d.pressure_p, {m.nVertLevels, m.nCells + 1}, true) || !has(d.pressure_base, {m.nVertLevels, m.nCells + 1}, true) ||
      !has(s.rho_zz, {m.nVertLevels, m.nCells + 1}, true) || !has(s.theta, {m.nVertLevels, m.nCells + 1}, true) ||
      !has(s.rho, {m.nVertLevels, m.nCells + 1}, true) || !has(m.zz, {m.nVertLevels, m.nCells}, false) ||
      s.scalars.rank() != 3 || s.scalars.extent(1) != m.nVertLevels || s.scalars.extent(2) != m.nCells + 1)
    throw Error("atm_compute_output_diagnostics: arrays not allocated with MPAS's extents");
  int index_qv = 0;
  for (std::size_t k = 0; k < s.scalar_names.size(); ++k)
    if (s.scalar_names[k] == "qv") index_qv = static_cast<int>(k) + 1;
  if (index_qv == 0) throw Error("atm_compute_output_diagnostics: qv is not an active scalar");
  if (!d.pressure.allocated()) d.pressure.allocate({m.nVertLevels, m.nCells + 1}, real(0.0));  // Registry default 0
  parallel_for(1, m.nCells, [=, m = view(m), s = view(s), d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // mpas_atm_core.F:957-963
    for (int k = 1; k <= m.nVertLevels; ++k) {
      s.theta(k, iCell) = s.theta_m(k, iCell) / (real(1.) + rvord * s.scalars(index_qv, k, iCell));
      s.rho(k, iCell) = s.rho_zz(k, iCell) * m.zz(k, iCell);
      d.pressure(k, iCell) = d.pressure_base(k, iCell) + d.pressure_p(k, iCell);
    }
  });
}

}  // namespace cppmpas
