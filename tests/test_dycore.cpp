// SPDX-License-Identifier: GPL-3.0-or-later
// Unit tests of src/core_atmosphere/atm_dycore.cpp that the MW step files cannot show:
//  * check_dycore_supported accepts the MW reference configuration and refuses every configuration whose path is
//    not ported and verified (one option or mesh property changed at a time, each with its own message), including
//    values the namelist reader would already refuse (the dycore check must not rely on it);
//  * add_seconds: the clock's YYYY-MM-DD_hh:mm:ss arithmetic (gregorian, year 0 a leap year), and its refusals; the
//    calendar of core/mpas_timekeeping.hpp (is_leap_year, days_in_month, day_of_year, seconds_between, is_time_stamp);
//  * read_dycore_config takes the options of the namelist file and config_len_disp / config_coef_3rd_order /
//    config_apvm_upwinding / config_dt from the InitConfig that atm_core_init left.
//
// usage: test_dycore <MW init file> <MW namelist.atmosphere> <scratch dir>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "core/error.hpp"
#include "core/namelist.hpp"
#include "core_atmosphere/atm_dycore.hpp"
#include "core_atmosphere/atm_iau.hpp"
#include "core_atmosphere/atm_init.hpp"
#include "io/mpas_reader.hpp"
#include "io/mpas_writer.hpp"

using namespace cppmpas;

static int fails = 0;
static void expect(bool ok, const std::string& what) {
  if (!ok) {
    std::printf("FAIL %s\n", what.c_str());
    ++fails;
  }
}
template <class F> static bool throws_with(F f, const std::string& text) {
  try {
    f();
  } catch (const Error& e) {
    if (std::string(e.what()).find(text) != std::string::npos) return true;
    std::printf("  unexpected error: %s\n", e.what());
    return false;
  }
  return false;
}

// config_les_model and config_les_surface as read_dycore_config reads them (core_atmosphere/atm_dissipation_models.hpp)
static void set_les(DycoreConfig& c, const std::string& model, const std::string& surface = "none") {
  c.config_les_model = c.les.config_les_model = model;
  c.les.config_les_surface = surface;
  c.les.model = les_model_from_string(model);
  c.les.surface = les_surface_from_string(surface);
}

int main(int argc, char** argv) {
  if (argc != 4) {
    std::printf("usage: test_dycore <MW init file> <MW namelist.atmosphere> <scratch dir>\n");
    return 2;
  }
  InitConfig icfg = read_init_config(argv[2]);
  MpasInput in = read_mpas_init(argv[1], {"qv"});
  std::vector<std::string> log;
  atm_core_init(in.mesh, in.state, in.diag, icfg, log);
  const DycoreConfig mw = read_dycore_config(argv[2], icfg);

  // the options as the MW namelist (and the Registry defaults) give them
  expect(mw.config_dt == 6.0 && mw.config_number_of_sub_steps == 6 && mw.config_time_integration == "SRK3" &&
             mw.config_time_integration_order == 2 && !mw.config_split_dynamics_transport &&
             mw.config_horiz_mixing == "2d_fixed" && mw.config_h_theta_eddy_visc2 == 10.0 &&
             mw.config_v_mom_eddy_visc2 == 10.0 && mw.config_v_theta_eddy_visc2 == 10.0 &&
             mw.config_h_mom_eddy_visc4 == 0.0 && !std::signbit(mw.config_h_mom_eddy_visc4) && mw.config_mix_full && !mw.config_scalar_advection &&
             mw.config_smdiv == 0.1 && mw.config_len_disp == 577.35 && mw.config_coef_3rd_order == 0.25 &&
             mw.config_apvm_upwinding == 0.5 && mw.config_IAU_option == "off" && mw.config_physics_suite == "none" &&
             mw.config_les_model == "none" && !mw.config_apply_lbcs && !mw.config_rayleigh_damp_u &&
             mw.config_mpas_cam_coef == 0.0 && !std::signbit(mw.config_mpas_cam_coef) && !mw.config_mix_scalars && mw.config_smagorinsky_coef == 0.125 &&
             mw.config_visc4_2dsmag == 0.05 && mw.config_del4u_div_factor == 10.0,
         "read_dycore_config: MW values");
  {  // config_len_disp comes from the InitConfig atm_core_init updated, not from the file
    InitConfig c2 = icfg;
    c2.config_len_disp = 123.0;
    expect(read_dycore_config(argv[2], c2).config_len_disp == 123.0, "read_dycore_config: len_disp from InitConfig");
  }
  try {
    check_dycore_supported(mw, in.mesh, in.state);
  } catch (const Error& e) {
    expect(false, std::string("MW configuration refused: ") + e.what());
  }
  {  // the dycore option set read_dycore_config finds: MW's namelist "MW"; the Registry defaults (every physics
     // reference's dycore options) "RG"; MW's with JW's damping (config_zd = 22000) none; JW's set accepted (a cold
     // start)
    expect(mw.dycore_option_set == "MW", "read_dycore_config: MW's dycore option set");
    expect(read_dycore_config("", read_init_config("")).dycore_option_set == "RG",
           "read_dycore_config: the Registry defaults are RG's dycore option set");
    std::ifstream in_nml(argv[2]);
    std::stringstream ss;
    ss << in_nml.rdbuf();
    std::string t = ss.str();
    const std::size_t at = t.find("config_zd = 10500.0");
    expect(at != std::string::npos, "test setup: MW's config_zd");
    if (at != std::string::npos) {
      t.replace(at, std::string("config_zd = 10500.0").size(), "config_zd = 22000.0");
      const std::string path = std::string(argv[3]) + "/test_dycore_zd.nml";
      std::ofstream(path) << t;
      expect(read_dycore_config(path, read_init_config(path)).dycore_option_set.empty(),
             "read_dycore_config: MW's options with JW's config_zd are no reference's set");
      std::remove(path.c_str());
    }
    DycoreConfig jw = mw;
    jw.dycore_option_set = "JW";
    try {
      check_dycore_supported(jw, in.mesh, in.state);
    } catch (const Error& e) {
      expect(false, std::string("JW's dycore option set refused: ") + e.what());
    }
  }

  struct Case {
    const char* text;
    std::function<void(DycoreConfig&)> change;
  };
  const std::vector<Case> cases = {
      {"config_time_integration = 'RK4'", [](DycoreConfig& c) { c.config_time_integration = "RK4"; }},
      {"config_time_integration_order = 3", [](DycoreConfig& c) { c.config_time_integration_order = 3; }},
      {"config_dynamics_split_steps < 1", [](DycoreConfig& c) {
         c.config_split_dynamics_transport = true;
         c.config_dynamics_split_steps = 0;
       }},
      {"config_monotonic = false", [](DycoreConfig& c) {
         c.config_scalar_advection = true;
         c.config_monotonic = false;
       }},
      {"config_positive_definite = true", [](DycoreConfig& c) {
         c.config_scalar_advection = true;
         c.config_positive_definite = true;
       }},
      {"config_positive_definite = true", [](DycoreConfig& c) { c.config_positive_definite = true; }},
      {"config_horiz_mixing = '2d_smag'", [](DycoreConfig& c) { c.config_horiz_mixing = "2d_smag"; }},
      {"config_horiz_mixing = '2d_fixed '", [](DycoreConfig& c) { c.config_horiz_mixing = "2d_fixed "; }},
      // the LES models (atm_dissipation_models.hpp check_les_supported): only SCLES's and SCTKE's sets, with Kessler
      // and no physics suite, config_mix_full = false and the coupled transport
      {"config_les_model = 'smagorinsky' has", [](DycoreConfig& c) { set_les(c, "smagorinsky"); }},
      {"config_les_model = '3d_smagorinsky' with config_physics_suite = 'none' or microphysics other than Kessler",
       [](DycoreConfig& c) { set_les(c, "3d_smagorinsky"); }},
      {"config_les_surface = 'varying' has no verified port", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "varying");
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_scalars = true;
       }},
      {"(verified: '3d_smagorinsky' with 'none' and false", [](DycoreConfig& c) {
         set_les(c, "3d_smagorinsky", "specified");
         c.config_microp_scheme = "mp_kessler";
       }},
      {"(verified: '3d_smagorinsky' with 'none' and false", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "specified");
         c.config_microp_scheme = "mp_kessler";
       }},
      {"(verified: '3d_smagorinsky' with 'none' and false", [](DycoreConfig& c) {
         set_les(c, "3d_smagorinsky");
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_scalars = true;
       }},
      {"a config_surface_* value that is not finite", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "specified");
         c.les.config_surface_moisture_flux = std::nan("");
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_scalars = true;
       }},
      {"config_les_model = '3d_smagorinsky' with config_mix_full = true", [](DycoreConfig& c) {
         set_les(c, "3d_smagorinsky");
         c.config_microp_scheme = "mp_kessler";
       }},
      {"config_les_model = 'prognostic_1.5_order' with config_split_dynamics_transport = true", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "specified");
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_scalars = true;
         c.config_mix_full = false;
         c.config_split_dynamics_transport = true;
       }},
      {"config_les_model = 'prognostic_1.5_order' with config_physics_suite = 'mesoscale_reference'", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "specified");
         c.config_physics_suite = "mesoscale_reference";
         c.config_mix_scalars = true;
       }},
      // with Kessler and an LES model the scalars are qv, qc, qr, tke (the MW state holds qv only)
      {"scalars other than qv, qc, qr, tke with Kessler and an LES model", [](DycoreConfig& c) {
         set_les(c, "3d_smagorinsky");
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_full = false;
       }},
      // the LES surface options: at their defaults without an LES model, SCLES's and SCTKE's values with them
      {"config_les_surface or a config_surface_* value other than its default with config_les_model = 'none'",
       [](DycoreConfig& c) { set_les(c, "none", "specified"); }},
      {"config_les_surface or a config_surface_* value other than its default with config_les_model = 'none'",
       [](DycoreConfig& c) { c.les.config_surface_heat_flux = 0.1; }},
      {"(verified: SCLES's 0, 0, 0; SCTKE's 0.1, 0.0001, 0.0013)", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "specified");  // SCTKE's set with the fluxes 0
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_scalars = true;
         c.config_mix_full = false;
       }},
      {"(verified: SCLES's 0, 0, 0; SCTKE's 0.1, 0.0001, 0.0013)", [](DycoreConfig& c) {
         set_les(c, "prognostic_1.5_order", "specified");  // SCTKE's set without its drag coefficient
         c.les.config_surface_heat_flux = 0.1;
         c.les.config_surface_moisture_flux = 0.0001;
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_scalars = true;
         c.config_mix_full = false;
       }},
      {"(verified: SCLES's 0, 0, 0; SCTKE's 0.1, 0.0001, 0.0013)", [](DycoreConfig& c) {
         set_les(c, "3d_smagorinsky");  // SCLES's set with a surface value it does not read
         c.les.config_surface_drag_coefficient = 0.0013;
         c.config_microp_scheme = "mp_kessler";
         c.config_mix_full = false;
       }},
      // the dycore options as one reference's whole set (atm_dycore.cpp kDycoreSets): MW's or JW's without
      // microphysics, SC's with Kessler, RG's with a physics suite; JW's without a restart run
      {"this combination of the dycore options (config_split_dynamics_transport ... config_print_global_minmax_sca: "
       "no reference's set) with config_physics_suite = 'none' and no microphysics",
       [](DycoreConfig& c) { c.dycore_option_set = ""; }},
      {"RG's set) with config_physics_suite = 'none'", [](DycoreConfig& c) { c.dycore_option_set = "RG"; }},
      {"SC's set) with config_physics_suite = 'none' and no microphysics",
       [](DycoreConfig& c) { c.dycore_option_set = "SC"; }},
      {"config_do_restart = true with JW's dycore options", [](DycoreConfig& c) {
         c.dycore_option_set = "JW";
         c.config_do_restart = true;
       }},
      {"config_mpas_cam_coef != 0", [](DycoreConfig& c) { c.config_mpas_cam_coef = 0.2; }},
      {"config_mpas_cam_coef != 0", [](DycoreConfig& c) { c.config_mpas_cam_coef = std::nan(""); }},
      {"config_apvm_upwinding <= 0", [](DycoreConfig& c) { c.config_apvm_upwinding = 0.0; }},
      {"not finite", [](DycoreConfig& c) { c.config_len_disp = std::nan(""); }},
      {"not finite", [](DycoreConfig& c) { c.config_smdiv = HUGE_VAL; }},
      {"not finite", [](DycoreConfig& c) { c.config_visc4_2dsmag = std::nan(""); }},
      {"config_lsm_scheme = 'sf_noah'", [](DycoreConfig& c) { c.config_lsm_scheme = "sf_noah"; }},
      {"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference'", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_microp_scheme = "mp_kessler";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg with mesoscale_reference",
       [](DycoreConfig& c) { c.config_physics_suite = "mesoscale_reference"; }},
      // sf_noahmp with either suite (RGNMP, RGCPNMP): past the scheme check
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_lsm_scheme = "sf_noahmp";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg with mesoscale_reference", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_lsm_scheme = "sf_noahmp";
       }},
      // cld_fraction_thompson with either suite (RGCFT, RGCPCFT): past the scheme check
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_radt_cld_scheme = "cld_fraction_thompson";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg with mesoscale_reference", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_radt_cld_scheme = "cld_fraction_thompson";
       }},
      // sf_monin_obukhov with mesoscale_reference only (RGSFC); with convection_permitting only with bl_ysu (RGCPYSO)
      {"a scheme other than 'suite' with config_physics_suite = 'convection_permitting'", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_sfclayer_scheme = "sf_monin_obukhov";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg with mesoscale_reference", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_sfclayer_scheme = "sf_monin_obukhov";
       }},
      // mp_thompson_aerosols with mesoscale_reference (RGTHA) and convection_permitting (RGCPTHA), and its 11 scalars
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr, nc, nifa, nwfa with mp_thompson_aerosols", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_microp_scheme = "mp_thompson_aerosols";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr, nc, nifa, nwfa with mp_thompson_aerosols", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_microp_scheme = "mp_thompson_aerosols";
       }},
      // cu_tiedtke with either suite (RGTDK, RGCPTDK): past the scheme check
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_convection_scheme = "cu_tiedtke";
       }},
      // convection_permitting with cu_kain_fritsch, cu_ntiedtke and the CAM radiation (RGCPKF, RGCPNTK, RGCPCAM): past
      // the scheme check; cu_ntiedtke is not a scheme change of mesoscale_reference's spelling 'suite' only
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_convection_scheme = "cu_kain_fritsch";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_convection_scheme = "cu_ntiedtke";
       }},
      {"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference'", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_convection_scheme = "cu_ntiedtke";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_radt_lw_scheme = "cam_lw";
         c.config_radt_sw_scheme = "cam_sw";
       }},
      // the PBL / surface-layer pairs (RGCPYSU, RGCPYSO, RGMYNN): past the scheme check; RGMYNN's scalars add MYNN's ni.
      // Each suite's own PBL and the MM5 layers with mesoscale_reference are spelled 'suite' only
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_pbl_scheme = "bl_ysu";
         c.config_sfclayer_scheme = "sf_monin_obukhov_rev";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_pbl_scheme = "bl_ysu";
         c.config_sfclayer_scheme = "sf_monin_obukhov";
       }},
      {"scalars other than qv, qc, qr, qi, qs, qg, ni with mesoscale_reference and bl_mynn", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_pbl_scheme = "bl_mynn";
       }},
      {"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference'", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_pbl_scheme = "bl_ysu";
       }},
      {"a scheme other than 'suite' with config_physics_suite = 'convection_permitting'", [](DycoreConfig& c) {
         c.config_physics_suite = "convection_permitting";
         c.config_pbl_scheme = "bl_mynn";
       }},
      {"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference'", [](DycoreConfig& c) {
         c.config_physics_suite = "mesoscale_reference";
         c.config_sfclayer_scheme = "sf_monin_obukhov_rev";
       }},
      {"config_sfclayer_scheme = 'sf_mynn'", [](DycoreConfig& c) { c.config_sfclayer_scheme = "sf_mynn"; }},
      {"config_gwdo_scheme = 'bl_ysu_gwdo'", [](DycoreConfig& c) { c.config_gwdo_scheme = "bl_ysu_gwdo"; }},
      {"radiation schemes", [](DycoreConfig& c) { c.config_radt_cld_scheme = "cld_fraction"; }},
      {"config_oml1d = true", [](DycoreConfig& c) { c.config_oml1d = true; }},
      {"config_urban_physics = true without a physics suite", [](DycoreConfig& c) { c.config_urban_physics = true; }},
      {"config_greeness_update off its default without mesoscale_reference",
       [](DycoreConfig& c) { c.physics_option_changed = true; }},
      {"config_calendar_type = 'gregorian_noleap'", [](DycoreConfig& c) { c.config_calendar_type = "gregorian_noleap"; }},
      {"config_rayleigh_damp_u = true", [](DycoreConfig& c) { c.config_rayleigh_damp_u = true; }},
      {"config_mix_scalars = true", [](DycoreConfig& c) { c.config_mix_scalars = true; }},
      {"config_h_mom_eddy_visc4 != 0", [](DycoreConfig& c) { c.config_h_mom_eddy_visc4 = 1.0; }},
      {"config_h_mom_eddy_visc4 != 0", [](DycoreConfig& c) { c.config_h_mom_eddy_visc4 = std::nan(""); }},
      {"config_h_theta_eddy_visc4 != 0", [](DycoreConfig& c) { c.config_h_theta_eddy_visc4 = 1.0; }},
      {"config_v_mom_eddy_visc2 < 0", [](DycoreConfig& c) { c.config_v_mom_eddy_visc2 = -1.0; }},
      {"not finite", [](DycoreConfig& c) { c.config_v_mom_eddy_visc2 = std::nan(""); }},
      {"config_v_theta_eddy_visc2 < 0", [](DycoreConfig& c) { c.config_v_theta_eddy_visc2 = -1.0; }},
      {"config_apply_lbcs = true", [](DycoreConfig& c) { c.config_apply_lbcs = true; }},
      // the IAU (atm_iau.hpp): 'on' with RGIAU's window, mesoscale_reference and no LBCs only
      {"config_IAU_option = 'on' with config_physics_suite = 'none'", [](DycoreConfig& c) { c.config_IAU_option = "on"; }},
      {"config_IAU_option = 'ON'", [](DycoreConfig& c) { c.config_IAU_option = "ON"; }},
      {"config_IAU_window_length_s other than 21600", [](DycoreConfig& c) {
         c.config_IAU_option = "on";
         c.config_IAU_window_length_s = 10800.;
       }},
      {"config_physics_suite = 'other'", [](DycoreConfig& c) { c.config_physics_suite = "other"; }},
      {"scalars other than qv, qc, qr, qi, qs, qg, ni, nr with convection_permitting",
       [](DycoreConfig& c) { c.config_physics_suite = "convection_permitting"; }},
      {"config_microp_scheme = 'mp_thompson'", [](DycoreConfig& c) { c.config_microp_scheme = "mp_thompson"; }},
      {"scalars other than qv, qc, qr with Kessler", [](DycoreConfig& c) { c.config_microp_scheme = "mp_kessler"; }},
      {"config_convection_scheme = 'cu_tiedtke'", [](DycoreConfig& c) { c.config_convection_scheme = "cu_tiedtke"; }},
      {"config_pbl_scheme = 'bl_ysu'", [](DycoreConfig& c) { c.config_pbl_scheme = "bl_ysu"; }},
      {"radiation schemes", [](DycoreConfig& c) { c.config_radt_lw_scheme = "rrtmg_lw"; }},
      {"radiation schemes", [](DycoreConfig& c) { c.config_radt_sw_scheme = "rrtmg_sw"; }},
      {"config_dt that is not a whole number", [](DycoreConfig& c) { c.config_dt = 6.5; }},
      {"config_dt that is not a whole number", [](DycoreConfig& c) { c.config_dt = 0.0; }},
      {"config_dt that is not a whole number", [](DycoreConfig& c) { c.config_dt = 86401.0; }},
      {"config_number_of_sub_steps < 2", [](DycoreConfig& c) { c.config_number_of_sub_steps = 1; }},
  };
  {  // the IAU's weight (IAU:32-85) and its checks (atm_iau.hpp)
    const real w = 1.0 / 21600.0;
    expect(atm_iau_coef("on", 21600.0, 1, 600.0) == w && atm_iau_coef("on", 21600.0, 36, 600.0) == w &&
               atm_iau_coef("on", 21600.0, 37, 600.0) == 0.0,
           "atm_iau_coef: 1/window for steps 1..nint(window/dt) = 36, then 0");
    expect(atm_iau_coef("off", 21600.0, 1, 600.0) == 0.0 && atm_iau_coef("ON", 21600.0, 1, 600.0) == 0.0,
           "atm_iau_coef: 0 unless the option is 'on'");
    expect(atm_iau_coef("on", 900.0, 2, 600.0) == 1.0 / 900.0 && atm_iau_coef("on", 900.0, 3, 600.0) == 0.0,
           "atm_iau_coef: nint(1.5) = 2 steps (half away from zero)");
    expect(throws_with([] { check_iau_supported("on", 21600.0, "mesoscale_reference", true); },
                       "config_IAU_option = 'on' with config_apply_lbcs = true"),
           "check_iau_supported refuses the IAU on a limited-area mesh");
    expect(throws_with([] { check_iau_supported("on", 21600.0, "convection_permitting", false); },
                       "config_physics_suite = 'convection_permitting'"),
           "check_iau_supported refuses the IAU with convection_permitting");
    bool ok = true;
    try {
      check_iau_supported("on", 21600.0, "mesoscale_reference", false);
      check_iau_supported("off", 10800.0, "none", true);
    } catch (const Error& e) {
      ok = false;
      std::printf("  unexpected: %s\n", e.what());
    }
    expect(ok, "check_iau_supported accepts RGIAU's configuration and anything with 'off'");
  }
  for (const auto& cs : cases) {
    DycoreConfig c = mw;
    cs.change(c);
    expect(throws_with([&] { check_dycore_supported(c, in.mesh, in.state); }, cs.text), std::string("refuses ") + cs.text);
  }
  // the JW options on the MW mesh: 2d_smagorinsky, no vertical mixing (v_*_eddy_visc2 = 0)
  {
    DycoreConfig c = mw;
    c.config_horiz_mixing = "2d_smagorinsky";
    c.config_v_mom_eddy_visc2 = c.config_v_theta_eddy_visc2 = 0.0;
    try {
      check_dycore_supported(c, in.mesh, in.state);
    } catch (const Error& e) {
      expect(false, std::string("JW mixing options refused: ") + e.what());
    }
  }
  // 'suite' means 'off' with the suite 'none' (mpas_atmphys_control.F:157-165)
  {
    DycoreConfig c = mw;
    c.config_microp_scheme = c.config_convection_scheme = c.config_pbl_scheme = "suite";
    c.config_radt_lw_scheme = c.config_radt_sw_scheme = "off";
    try {
      check_dycore_supported(c, in.mesh, in.state);
    } catch (const Error& e) {
      expect(false, std::string("'suite' / 'off' schemes refused: ") + e.what());
    }
  }
  // mesh and state properties
  {
    Mesh m = in.mesh;
    m.fEdge(17) = 1.0e-4;  // MW's u_init is not 0
    expect(throws_with([&] { check_dycore_supported(mw, m, in.state); }, "fEdge != 0 with u_init or v_init != 0"),
           "refuses fEdge != 0 with u_init != 0");
    {  // u_init = v_init = 0 (JW): the reference_u term is +-0, fEdge != 0 is taken
      State s0 = in.state;
      for (int k = 1; k <= m.nVertLevels; ++k) s0.u_init(k) = s0.v_init(k) = 0.0;
      try {
        check_dycore_supported(mw, m, s0);
      } catch (const Error& e) {
        expect(false, std::string("fEdge != 0 with u_init = v_init = 0 refused: ") + e.what());
      }
      s0.v_init(m.nVertLevels) = 1.0;  // the last level of v_init alone
      expect(throws_with([&] { check_dycore_supported(mw, m, s0); }, "fEdge != 0 with u_init or v_init != 0"),
             "refuses fEdge != 0 with v_init != 0");
    }
    m = in.mesh;
    m.nVertLevels = 2;
    expect(throws_with([&] { check_dycore_supported(mw, m, in.state); }, "nVertLevels = 2"), "refuses nVertLevels < 4");
    m = in.mesh;
    m.vertexDegree = 4;
    expect(throws_with([&] { check_dycore_supported(mw, m, in.state); }, "vertexDegree"), "refuses vertexDegree 4");
    State s = in.state;
    s.scalar_names = {"qv", "qc", "qr"};
    expect(throws_with([&] { check_dycore_supported(mw, in.mesh, s); }, "scalars other than qv"),
           "refuses qv, qc, qr");
    DycoreConfig k = mw;  // qv, qc, qr with Kessler need the scalar transport
    k.config_microp_scheme = "mp_kessler";
    expect(throws_with([&] { check_dycore_supported(k, in.mesh, s); }, "moist scalars without scalar advection"),
           "refuses moist scalars without transport");
    k.config_scalar_advection = true;
    Mesh mk = in.mesh;  // SC's level count: Kessler runs with no other
    mk.nVertLevels = 40;
    expect(throws_with([&] { check_dycore_supported(k, mk, s); }, "MW's set) with config_physics_suite = 'none' "
                                                                       "and Kessler"),
           "refuses Kessler with MW's dycore options (SC's only)");
    k.dycore_option_set = "SC";  // the changed fields above stand for SC's options
    try {
      check_dycore_supported(k, mk, s);
    } catch (const Error& e) {
      expect(false, std::string("Kessler with qv, qc, qr and transport refused: ") + e.what());
    }
    for (int n : {4, 26, 39, 41, 55, 70}) {  // MW's own 70 levels among them
      mk.nVertLevels = n;
      expect(throws_with([&] { check_dycore_supported(k, mk, s); },
                         "config_microp_scheme = 'mp_kessler' with nVertLevels = " + std::to_string(n) + " (every"),
             "refuses Kessler with " + std::to_string(n) + " levels");
    }
    {  // the microphysics off (RGXMP, RGCPXMP): on the references' mesh only, x1.10242 with 55 levels (MPAS reads
       // scalars(-1,1,1) from its allocation's header, which no run shows on another mesh)
      DycoreConfig x = mw;
      x.config_physics_suite = "mesoscale_reference";
      x.config_microp_scheme = "off";
      x.config_scalar_advection = x.config_monotonic = true;
      x.dycore_option_set = "RG";
      State sx = in.state;
      sx.scalar_names = {"qv", "qc", "qi"};
      const std::string text = "config_microp_scheme = 'off' on a mesh other than x1.10242 with 55 levels";
      expect(throws_with([&] { check_dycore_supported(x, in.mesh, sx); }, text),
             "refuses the microphysics off on MW's mesh");
      Mesh g;
      g.nCells = 10242;
      g.nEdges = 3;
      g.nVertices = 1;
      g.nVertLevels = 55;
      g.vertexDegree = 3;
      g.fEdge.allocate({g.nEdges + 1}, 0.0);
      g.meshDensity.allocate({40963}, 1.0);
      State sg;
      sg.u_init.allocate({56}, 0.0);
      sg.v_init.allocate({56}, 0.0);
      sg.scalar_names = sx.scalar_names;
      try {
        check_dycore_supported(x, g, sg);
      } catch (const Error& e) {
        expect(false, std::string("the microphysics off on x1.10242 refused: ") + e.what());
      }
      g.nCells = 40962;  // x1.40962
      expect(throws_with([&] { check_dycore_supported(x, g, sg); }, text), "refuses the microphysics off on x1.40962");
      g.nCells = 10242;
      g.nVertLevels = 41;
      expect(throws_with([&] { check_dycore_supported(x, g, sg); }, text),
             "refuses the microphysics off on x1.10242 with 41 levels");
      // a physics suite: 55 levels only (RG, RGCP and every other reference with one)
      for (bool cp : {false, true}) {
        DycoreConfig y = x;
        y.config_microp_scheme = "suite";
        y.config_physics_suite = cp ? "convection_permitting" : "mesoscale_reference";
        State sy = sg;
        sy.scalar_names = {"qv", "qc", "qr", "qi", "qs", "qg"};
        if (cp) sy.scalar_names.insert(sy.scalar_names.end(), {"ni", "nr"});
        g.nVertLevels = 55;
        try {
          check_dycore_supported(y, g, sy);
        } catch (const Error& e) {
          expect(false, y.config_physics_suite + " with 55 levels refused: " + e.what());
        }
        for (int n : {4, 26, 41, 54}) {
          g.nVertLevels = n;
          expect(throws_with([&] { check_dycore_supported(y, g, sy); },
                             "config_physics_suite = '" + y.config_physics_suite + "' with nVertLevels = " +
                                 std::to_string(n) + " (every"),
                 "refuses " + y.config_physics_suite + " with " + std::to_string(n) + " levels");
        }
        // the model top: within 1 m of 30 km in every cell
        g.nVertLevels = 55;
        g.zgrid.allocate({56, g.nCells + 1}, 30000.0);
        for (double top : {30000.0, 29999.5, 30000.5}) {
          g.zgrid(56, g.nCells) = top;
          try {
            check_model_top_supported(y, g);
          } catch (const Error& e) {
            expect(false, y.config_physics_suite + " with a top within 1 m of 30 km refused: " + e.what());
          }
        }
        for (double top : {20000.0, 29998.0, 30002.0, 45000.0, std::nan("")}) {
          g.zgrid(56, g.nCells) = top;  // the last cell alone
          expect(throws_with([&] { check_model_top_supported(y, g); },
                             "config_physics_suite = '" + y.config_physics_suite + "' with the model top at"),
                 "refuses " + y.config_physics_suite + " with a model top of " + std::to_string(top) + " m");
        }
      }
    }
    {  // Kessler: within 1 m of SC's 20 km
      Mesh g;
      g.nCells = 5;
      g.nVertLevels = 40;
      g.zgrid.allocate({41, g.nCells + 1}, 20000.0);
      for (double top : {20000.0, 19999.5, 20000.5}) {
        g.zgrid(41, g.nCells) = top;
        try {
          check_model_top_supported(k, g);
        } catch (const Error& e) {
          expect(false, std::string("Kessler with a top within 1 m of 20 km refused: ") + e.what());
        }
      }
      for (double top : {19998.0, 20002.0, 30000.0, std::nan("")}) {
        g.zgrid(41, g.nCells) = top;  // the last cell alone
        expect(throws_with([&] { check_model_top_supported(k, g); }, "config_microp_scheme = 'mp_kessler' with the model top at"),
               "refuses Kessler with a model top of " + std::to_string(top) + " m");
      }
    }
    try {
      check_model_top_supported(mw, in.mesh);  // neither: MW's 21 km
    } catch (const Error& e) {
      expect(false, std::string("MW's model top refused: ") + e.what());
    }
    DycoreConfig p = mw;  // mixing of the perturbation from the initial state (SC) is ported
    p.config_mix_full = false;
    try {
      check_dycore_supported(p, in.mesh, in.state);
    } catch (const Error& e) {
      expect(false, std::string("config_mix_full = false refused: ") + e.what());
    }
  }

  // the scalars_2 < 0 clamp (TI:2799-2800): every element, the garbage column included; -0.0 and +0.0 stay
  {
    FArray<real> q({3, 2, 3}, 0.0);  // (num_scalars, nVertLevels, nCells+1) with nCells = 2
    q(1, 1, 1) = -1.0e-300;
    q(2, 2, 2) = -5.0;
    q(3, 1, 3) = -2.0;  // garbage column
    q(1, 2, 1) = -0.0;
    q(2, 1, 1) = 3.5;
    q(3, 2, 3) = -7.0;  // the last element of the array
    q(1, 1, 2) = std::nan("");
    clamp_negative_scalars(q);
    expect(q(1, 1, 1) == 0.0 && !std::signbit(q(1, 1, 1)) && q(2, 2, 2) == 0.0 && !std::signbit(q(2, 2, 2)) &&
               q(3, 1, 3) == 0.0 && !std::signbit(q(3, 1, 3)) && q(3, 2, 3) == 0.0 && !std::signbit(q(3, 2, 3)),
           "clamp: negative values (garbage column included) become +0.0");
    expect(q(1, 2, 1) == 0.0 && std::signbit(q(1, 2, 1)), "clamp: -0.0 is not < 0 and stays -0.0");
    expect(q(2, 1, 1) == 3.5 && std::isnan(q(1, 1, 2)), "clamp: positive values and NaN unchanged");
  }
  // moist_start / moist_end: the active constituents of array_group moist (gen_inc.c:1364-1374)
  {
    auto range = [&](std::vector<std::string> names) {
      State s = in.state;
      s.scalar_names = names;
      s.scalars.allocate({static_cast<int>(names.size()), in.mesh.nVertLevels, in.mesh.nCells + 1}, 0.0);
      DycoreFields f;
      allocate_dycore_fields(in.mesh, s, f);
      return std::pair<int, int>{f.moist_start, f.moist_end};
    };
    expect(range({"qv"}) == std::pair<int, int>{1, 1}, "moist range qv");
    expect(range({"qv", "qc", "qr"}) == std::pair<int, int>{1, 3}, "moist range qv qc qr");
    expect(range({"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr"}) == std::pair<int, int>{1, 6},
           "moist range excludes the number concentrations");
    expect(range({"qv", "tke"}) == std::pair<int, int>{1, 1}, "moist range excludes tke");
  }

  // config_h_ScaleWithMesh with a meshDensity other than 1 (review F4): the mesh scaling pow is not verified
  {
    Mesh m = in.mesh;
    m.meshDensity(5) = 2.0;
    DycoreConfig c = mw;
    expect(!c.config_h_ScaleWithMesh, "MW: config_h_ScaleWithMesh = false");
    try {
      check_dycore_supported(c, m, in.state);
    } catch (const Error& e) {
      expect(false, std::string("meshDensity != 1 without mesh scaling refused: ") + e.what());
    }
    c.config_h_ScaleWithMesh = true;
    try {
      check_dycore_supported(c, m, in.state);  // an even nCells: the scaling of a variable-resolution mesh (RGV48)
    } catch (const Error& e) {
      expect(false, std::string("config_h_ScaleWithMesh with meshDensity != 1, even nCells refused: ") + e.what());
    }
    expect(m.nCells % 2 == 0, "MW: an even nCells");
    m.nCells -= 1;  // odd: the last cell of meshScalingRegionalCell is scalar pow@plt
    m.meshDensity(m.nCells) = 2.0;
    expect(throws_with([&] { check_dycore_supported(c, m, in.state); },
                       "config_h_ScaleWithMesh = true with an odd nCells and meshDensity(nCells) other than 1"),
           "refuses config_h_ScaleWithMesh with an odd nCells and meshDensity(nCells) != 1");
    m.nCells += 1;
    try {
      check_dycore_supported(c, in.mesh, in.state);  // meshDensity = 1: the scaling is 1 (JW)
    } catch (const Error& e) {
      expect(false, std::string("config_h_ScaleWithMesh with meshDensity = 1 refused: ") + e.what());
    }
    // with lateral boundaries: refused with the mesh scaling and without it, with meshDensity = 1 neither
    c.config_physics_suite = "mesoscale_reference";
    c.config_apply_lbcs = true;
    for (bool scale : {true, false}) {
      c.config_h_ScaleWithMesh = scale;
      expect(throws_with([&] { check_mesh_density_supported(c, m); },
                         scale ? "config_apply_lbcs = true with config_h_ScaleWithMesh on a variable-resolution mesh"
                               : "config_apply_lbcs = true with config_h_ScaleWithMesh = false on a variable-resolution mesh"),
             std::string("refuses mesoscale_reference with boundaries on a variable-resolution mesh, config_h_ScaleWithMesh = ") +
                 (scale ? "true" : "false"));
      try {
        check_mesh_density_supported(c, in.mesh);
      } catch (const Error& e) {
        expect(false, std::string("mesoscale_reference with boundaries and meshDensity = 1 refused: ") + e.what());
      }
    }
    State s0 = in.state;
    s0.u_init = FArray<real>();
    expect(throws_with([&] { check_dycore_supported(mw, in.mesh, s0); }, "without u_init"), "refuses a state without u_init");
  }
  // the arrays and arguments of the exported routines (review F6, F17)
  {
    MpasInput t = in;
    DycoreFields tf;
    allocate_dycore_fields(t.mesh, t.state, tf);
    try {
      check_dycore_arrays(t.mesh, t.state, t.diag, tf);
    } catch (const Error& e) {
      expect(false, std::string("MW arrays refused: ") + e.what());
    }
    auto refuses = [&](const std::function<void(MpasInput&, DycoreFields&)>& change, const std::string& text,
                       const std::string& what) {
      MpasInput t2 = t;
      DycoreFields f2 = tf;
      change(t2, f2);
      expect(throws_with([&] { check_dycore_arrays(t2.mesh, t2.state, t2.diag, f2); }, text), "refuses " + what);
    };
    // (nonzero bdyMask* / specZoneMask* are a limited-area mesh, run since RGL: no longer refused)
    refuses([](MpasInput&, DycoreFields& f) { f.cqu.allocate({3, 3}, 0.0); }, "dycore edge field", "a short cqu");
    refuses([](MpasInput&, DycoreFields& f) { f.coftz = FArray<real>(); }, "dycore w-level field", "no coftz");
    refuses([](MpasInput& x, DycoreFields&) { x.diag.ru = FArray<real>(); }, "diag ru / rw", "no ru");
    refuses([](MpasInput& x, DycoreFields&) { x.state.Time = FArray<real>(); }, "u_init / v_init / Time", "no Time");
    refuses([](MpasInput& x, DycoreFields&) { x.mesh.zgrid.allocate({x.mesh.nVertLevels, x.mesh.nCells}, 0.0); },
            "zz / dss / zxu / zgrid", "a zgrid without its top level");
    refuses([](MpasInput& x, DycoreFields&) { x.mesh.nAdvCellsForEdge(9) = 99; }, "nAdvCellsForEdge or nEdgesOnEdge",
            "nAdvCellsForEdge outside advCellsForEdge");
    refuses([](MpasInput& x, DycoreFields&) { x.mesh.nEdgesOnCell(9) = x.mesh.maxEdges + 1; }, "nEdgesOnCell outside",
            "nEdgesOnCell > maxEdges");
    refuses([](MpasInput& x, DycoreFields&) { x.mesh.nVertLevels = 2; }, "nVertLevels = 2", "nVertLevels 2");
    refuses([](MpasInput&, DycoreFields& f) { f.moist_end = 2; }, "moist_end outside", "moist_end beyond the scalars");
    // every exported routine checks before it touches an array
    MpasInput t2 = t;
    DycoreFields f2 = tf;
    f2.ru_p.allocate({2, 2}, 0.0);
    const std::string short_f = "dycore edge field";
    expect(throws_with([&] { atm_rk_integration_setup(t2.mesh, t2.state, t2.diag, f2); }, short_f), "setup checks");
    expect(throws_with([&] { atm_compute_moist_coefficients(t2.mesh, f2); }, short_f), "moist coefficients check");
    expect(throws_with([&] { physics_get_tend(t2.mesh, t2.state, f2); }, short_f), "physics_get_tend checks");
    expect(throws_with([&] { atm_compute_vert_imp_coefs(t2.mesh, t2.state, t2.diag, f2, 1.0); }, short_f),
           "vert_imp_coefs checks");
    expect(throws_with([&] { atm_compute_dyn_tend(mw, t2.mesh, t2.state, t2.diag, f2, 1, 6.0); }, short_f),
           "dyn_tend checks");
    expect(throws_with([&] { atm_set_smlstep_pert_variables(t2.mesh, f2); }, short_f), "smlstep checks");
    expect(throws_with([&] { atm_advance_acoustic_step(t2.mesh, t2.state, t2.diag, f2, 1.0, 1); }, short_f),
           "acoustic step checks");
    expect(throws_with([&] { atm_divergence_damping_3d(mw, t2.mesh, t2.state, f2, 1.0); }, short_f),
           "divergence damping checks");
    expect(throws_with([&] { atm_recover_large_step_variables(t2.mesh, t2.state, t2.diag, f2, 1.0, 3, 1); }, short_f),
           "recover checks");
    expect(throws_with([&] { atm_rk_dynamics_substep_finish(t2.mesh, t2.state, t2.diag, f2, 1, 1); }, short_f),
           "substep_finish checks");
    expect(throws_with([&] { atm_srk3(mw, t2.mesh, t2.state, t2.diag, f2, 6.0); }, short_f), "atm_srk3 checks");
    // arguments as atm_srk3 passes them
    expect(throws_with([&] { atm_compute_dyn_tend(mw, t.mesh, t.state, t.diag, tf, 0, 6.0); }, "rk_step outside 1..3"),
           "dyn_tend rk_step 0");
    expect(throws_with([&] { atm_compute_dyn_tend(mw, t.mesh, t.state, t.diag, tf, 4, 6.0); }, "rk_step outside 1..3"),
           "dyn_tend rk_step 4");
    {
      DycoreConfig c = mw;
      c.config_mix_scalars = true;
      expect(throws_with([&] { atm_compute_dyn_tend(c, t.mesh, t.state, t.diag, tf, 2, 6.0); }, "config_mix_scalars"),
             "dyn_tend checks the configuration at every rk_step");
    }
    expect(throws_with([&] { atm_recover_large_step_variables(t.mesh, t.state, t.diag, tf, 1.0, 0, 1); }, "ns < 1"),
           "recover ns 0");
    expect(throws_with([&] { atm_recover_large_step_variables(t.mesh, t.state, t.diag, tf, 1.0, 3, 0); }, "rk_step outside"),
           "recover rk_step 0");
    expect(throws_with([&] { atm_recover_large_step_variables(t.mesh, t.state, t.diag, tf, 1.0, 3, 4); }, "rk_step outside"),
           "recover rk_step 4");
    expect(throws_with([&] { atm_advance_acoustic_step(t.mesh, t.state, t.diag, tf, 1.0, 0); }, "small_step < 1"),
           "acoustic small_step 0");
    expect(throws_with([&] { atm_rk_dynamics_substep_finish(t.mesh, t.state, t.diag, tf, 1, 0); },
                       "dynamics_substep outside 1..dynamics_split"),
           "substep_finish dynamics_split 0");
    expect(throws_with([&] { atm_rk_dynamics_substep_finish(t.mesh, t.state, t.diag, tf, 3, 2); },
                       "dynamics_substep outside 1..dynamics_split"),
           "substep_finish substep 3 of 2");
    // allocate_dycore_fields: dimensions and scalars
    {
      Mesh m = t.mesh;
      m.nCells = 0;
      DycoreFields f0;
      expect(throws_with([&] { allocate_dycore_fields(m, t.state, f0); }, "mesh dimensions outside"), "allocate nCells 0");
      m = t.mesh;
      m.nVertices = (1 << 30) + 1;
      expect(throws_with([&] { allocate_dycore_fields(m, t.state, f0); }, "mesh dimensions outside"),
             "allocate nVertices 2^30 + 1");
      m = t.mesh;
      m.nVertLevels = (1 << 30) + 1;
      expect(throws_with([&] { allocate_dycore_fields(m, t.state, f0); }, "mesh dimensions outside"),
             "allocate nVertLevels 2^30 + 1");
      State s0 = t.state;
      s0.scalars = FArray<real>();
      expect(throws_with([&] { allocate_dycore_fields(t.mesh, s0, f0); }, "scalars are not allocated"),
             "allocate without scalars");
      // each condition alone: the other extents as MPAS's (num_scalars, nVertLevels, nCells+1)
      const int nL = t.mesh.nVertLevels, nC = t.mesh.nCells + 1;
      s0.scalars.allocate({t.state.scalars.extent(0), nL, nC, 1});
      expect(throws_with([&] { allocate_dycore_fields(t.mesh, s0, f0); }, "scalars are not allocated"),
             "allocate with rank-4 scalars");
      s0.scalars.allocate({0, nL, nC});
      s0.scalar_names.clear();
      expect(throws_with([&] { allocate_dycore_fields(t.mesh, s0, f0); }, "scalars are not allocated"),
             "allocate with no scalar");
    }
    // atm_compute_output_diagnostics
    {
      State s0 = t.state;
      s0.theta = FArray<real>();
      expect(throws_with([&] { atm_compute_output_diagnostics(t.mesh, s0, t.diag); }, "not allocated with MPAS's extents"),
             "output diagnostics without theta");
    }
  }
  // Time (F3 of the dycore review): time level 1 is the Time of the input stream (Registry.xml:615), time level 2
  // starts as its copy (mpas_atm_core.F:213-218), atm_timestep sets Time(2) = Time(1) + dt (TI:1844-1849) and the
  // shift makes it time level 1
  {
    MpasInput t = in;
    t.state.Time(1) = 1800.0;
    DycoreFields tf;
    allocate_dycore_fields(t.mesh, t.state, tf);
    expect(tf.Time2 == 1800.0, "Time: time level 2 starts as time level 1");
    atm_timestep(mw, t.mesh, t.state, t.diag, tf, 6.0, "0000-01-01_00:30:06");
    shift_time_levels(t.state, tf);
    expect(t.state.Time(1) == 1806.0 && tf.Time2 == 1800.0, "Time: 1800 + 6 after one step");
    // xtime of the new time level is character(len=StrLen): the stamp, blank-padded to 64
    expect(t.state.xtime == "0000-01-01_00:30:06" + std::string(45, ' '), "xtime: the new stamp, blank-padded");
    const real u_before = t.state.u(5, 7);
    expect(throws_with([&] { atm_timestep(mw, t.mesh, t.state, t.diag, tf, 6.0, std::string(65, '0')); },
                       "xtime longer than StrLen"),
           "atm_timestep refuses an xtime longer than 64");
    expect(t.state.u(5, 7) == u_before && tf.Time2 == 1800.0, "atm_timestep refuses before it steps");
    State s0 = in.state;
    s0.Time = FArray<real>();
    DycoreFields f0;
    expect(throws_with([&] { allocate_dycore_fields(in.mesh, s0, f0); }, "the state Time was not read"),
           "allocate_dycore_fields refuses a state without Time");
    expect(in.state.Time.rank() == 1 && in.state.Time(1) == 0.0 && !std::signbit(in.state.Time(1)), "Time is read from the MW init file (0)");
  }

  // add_seconds
  expect(add_seconds("0000-01-01_00:00:00", 6) == "0000-01-01_00:00:06", "add_seconds 6");
  expect(add_seconds("0000-01-01_00:00:54", 6) == "0000-01-01_00:01:00", "add_seconds minute");
  expect(add_seconds("0000-01-01_00:59:59", 1) == "0000-01-01_01:00:00", "add_seconds hour");
  expect(add_seconds("0000-01-01_23:59:59", 1) == "0000-01-02_00:00:00", "add_seconds day");
  expect(add_seconds("0000-02-28_23:59:59", 1) == "0000-02-29_00:00:00", "add_seconds year 0 is a leap year");
  expect(add_seconds("1900-02-28_23:59:59", 1) == "1900-03-01_00:00:00", "add_seconds 1900 is not");
  expect(add_seconds("2000-02-28_12:00:00", 86400) == "2000-02-29_12:00:00", "add_seconds 2000 is");
  expect(add_seconds("2001-02-28_23:59:59", 1) == "2001-03-01_00:00:00", "add_seconds 2001 is not");
  expect(add_seconds("2010-10-23_00:00:00", 9 * 86400 + 3600) == "2010-11-01_01:00:00", "add_seconds 31-day month");
  expect(add_seconds("1999-12-31_23:59:59", 1) == "2000-01-01_00:00:00", "add_seconds year");
  expect(add_seconds("2024-04-30_00:00:00", 86400) == "2024-05-01_00:00:00", "add_seconds 30-day month");
  expect(add_seconds("0000-01-01_00:00:00", 0) == "0000-01-01_00:00:00", "add_seconds 0");
  expect(throws_with([] { add_seconds("0000-01-01_00:00", 6); }, "is not YYYY-MM-DD_hh:mm:ss"), "add_seconds short");
  expect(throws_with([] { add_seconds("0000-01-01_00:00:00x", 6); }, "is not YYYY-MM-DD_hh:mm:ss"), "add_seconds long");
  expect(throws_with([] { add_seconds("2001-02-29_00:00:00", 6); }, "is not a valid date"), "add_seconds Feb 29");
  expect(throws_with([] { add_seconds("2001-13-01_00:00:00", 6); }, "is not a valid date"), "add_seconds month 13");
  expect(throws_with([] { add_seconds("2001-01-01_24:00:00", 6); }, "is not a valid date"), "add_seconds hour 24");
  expect(throws_with([] { add_seconds("0000-01-01_00:00:00", -1); }, "negative"), "add_seconds negative");
  // only ASCII digits and the separators (review F8): no blank, sign or NUL
  for (const char* bad : {"  00- 1- 1_ 0: 0: 0", "+000-+1-+1_+0:+0:+0", "0000/01/01_00:00:00", "0000-01-01T00:00:00",
                          "0000-01-01_00-00-00"})
    expect(throws_with([&] { add_seconds(bad, 6); }, "is not YYYY-MM-DD_hh:mm:ss"), std::string("add_seconds ") + bad);
  expect(throws_with([] { add_seconds(std::string("0000-01-01_00:00:0\0", 19), 6); }, "time stamp '"),
         "add_seconds embedded NUL");
  // the year stays within YYYY; the interval is bounded (no overflow, a bounded day loop: review F18)
  expect(add_seconds("9999-12-31_23:59:58", 1) == "9999-12-31_23:59:59", "add_seconds last second of 9999");
  expect(throws_with([] { add_seconds("9999-12-31_23:59:59", 1); }, "after the year 9999"), "add_seconds year 10000");
  expect(throws_with([] { add_seconds("0000-01-01_00:00:00", 9999LL * 366 * 86400 + 1); }, "longer than 9999 years"),
         "add_seconds interval bound");
  // (twice the bound, not LLONG_MAX: without the bound the day loop would take ~1e14 steps, a timeout, which the
  // mutation check does not count as a kill; here it ends in the year check)
  expect(throws_with([] { add_seconds("0000-01-01_00:00:00", 2 * 9999LL * 366 * 86400); }, "longer than 9999 years"),
         "add_seconds twice the interval bound");
  expect(add_seconds("0000-01-01_23:59:59", 86400LL * 365 + 1) == "0001-01-01_00:00:00", "add_seconds a year (0 leap)");
  // the rest of the clock's calendar (core/mpas_timekeeping.hpp): the gregorian leap-year rule, month lengths, the
  // day of the year (MPAS's DoY, the physics' julian day) and differences across February 29 and year ends
  for (int y : {0, 4, 400, 1600, 2000, 2024, 2400}) expect(is_leap_year(y), "is_leap_year " + std::to_string(y));
  for (int y : {1, 100, 1700, 1800, 1900, 2023, 2100, 2200, 2300, 2026})
    expect(!is_leap_year(y), "not is_leap_year " + std::to_string(y));
  expect(days_in_month(2024, 2) == 29 && days_in_month(2023, 2) == 28 && days_in_month(1900, 2) == 28 &&
             days_in_month(2000, 2) == 29 && days_in_month(2024, 1) == 31 && days_in_month(2024, 4) == 30 &&
             days_in_month(2024, 12) == 31,
         "days_in_month");
  expect(throws_with([] { (void)days_in_month(2024, 13); }, "month out of range"), "days_in_month 13");
  expect(day_of_year("2024-01-01_00:00:00") == 1 && day_of_year("2024-02-29_06:10:00") == 60 &&
             day_of_year("2024-03-01_00:00:00") == 61 && day_of_year("2023-03-01_00:00:00") == 60 &&
             day_of_year("2024-12-31_23:59:59") == 366 && day_of_year("2023-12-31_00:00:00") == 365 &&
             day_of_year("1900-03-01_00:00:00") == 60 && day_of_year("2000-03-01_00:00:00") == 61,
         "day_of_year");
  expect(throws_with([] { (void)day_of_year("2023-02-29_00:00:00"); }, "is not a valid date"), "day_of_year Feb 29 2023");
  expect(add_seconds("2024-02-28_18:00:00", 86400) == "2024-02-29_18:00:00", "add_seconds RGLY's forecast");
  expect(add_seconds("2024-02-29_06:10:00", 75600) == "2024-03-01_03:10:00", "add_seconds RGLY's restart run");
  expect(seconds_between("2024-02-28_18:00:00", "2024-02-29_18:00:00") == 86400 &&
             seconds_between("2024-02-29_06:10:00", "2024-03-01_03:10:00") == 75600 &&
             seconds_between("2023-02-28_00:00:00", "2023-03-01_00:00:00") == 86400 &&
             seconds_between("2100-02-28_00:00:00", "2100-03-01_00:00:00") == 86400 &&
             seconds_between("2024-01-01_00:00:00", "2025-01-01_00:00:00") == 366LL * 86400 &&
             seconds_between("2023-01-01_00:00:00", "2024-01-01_00:00:00") == 365LL * 86400 &&
             seconds_between("2024-03-01_03:10:00", "2024-02-29_06:10:00") == -75600,
         "seconds_between across February 29 and year ends");
  expect(throws_with([] { (void)seconds_between("2024-02-29_00:00:00", "2023-02-29_00:00:00"); }, "is not a valid date"),
         "seconds_between Feb 29 2023");
  for (const char* t : {"2024-02-29_00:00:00", "0000-02-29_00:00:00", "9999-12-31_23:59:59"})
    expect(is_time_stamp(t), std::string("is_time_stamp ") + t);
  for (const char* t : {"2023-02-29_00:00:00", "2024-02-30_00:00:00", "2024-02-29 00:00:00", "2024-02-29_00:00:00.0",
                        "file", "none", ""})
    expect(!is_time_stamp(t), std::string("not is_time_stamp ") + t);
  // write_history: a Time without initial_time is refused before the file is created (review F8)
  {
    const std::string path = std::string(argv[3]) + "/keep.nc";
    { std::FILE* fp = std::fopen(path.c_str(), "w"); std::fputs("keep", fp); std::fclose(fp); }
    MpasInput t = in;
    t.state.initial_time = std::string(64, ' ');
    expect(throws_with([&] { write_history(t, path, {"Time"}, HistoryOptions{}); }, "initial_time was not read"),
           "write_history refuses Time without initial_time");
    char buf[8] = {0};
    std::FILE* fp = std::fopen(path.c_str(), "r");
    const bool kept = fp && std::fread(buf, 1, 4, fp) == 4 && std::string(buf) == "keep";
    if (fp) std::fclose(fp);
    expect(kept, "write_history leaves the existing file untouched");
    std::remove(path.c_str());
  }

  std::printf("%s (%d failures)\n", fails ? "FAILED" : "OK", fails);
  return fails ? 1 : 0;
}
