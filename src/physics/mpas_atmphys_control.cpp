// SPDX-License-Identifier: GPL-3.0-or-later
#include "physics/mpas_atmphys_control.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/namelist.hpp"
#include "core/error.hpp"
#include "io/mpas_streams.hpp"

namespace cppmpas::phys {

PhysicsConfig read_physics_config(const std::string& namelist_path, const InitConfig& init_cfg,
                                  std::vector<std::string>& log) {
  const auto kv = effective_namelist(namelist_path);
  auto get = [&](const char* k) -> const std::string& {
    const auto it = kv.find(k);
    if (it == kv.end()) throw Error(std::string("read_physics_config: option ") + k + " is not in the Registry table");
    return it->second;
  };
  // a namelist real as MPAS's RKIND holds it: one rounding, strtod / strtof (core/namelist.cpp c_strtoreal)
  auto r = [&](const char* k) { return c_strtoreal(get(k)); };
  auto i = [&](const char* k) { return static_cast<int>(std::strtol(get(k).c_str(), nullptr, 10)); };
  auto l = [&](const char* k) { return get(k) == "true"; };
  PhysicsConfig c;
  c.config_dt = init_cfg.config_dt;
  c.config_len_disp = init_cfg.config_len_disp;
  c.config_do_restart = init_cfg.config_do_restart;
  c.config_start_time = init_cfg.config_start_time;
  c.config_les_model = get("config_les_model");
  c.input_soil_data = get("input_soil_data");
  c.input_soil_temperature_lag = i("input_soil_temperature_lag");
  c.num_soil_layers = i("num_soil_layers");
  c.months = i("months");
  c.noznlev = i("noznlev");
  c.naerlev = i("naerlev");
  c.camdim1 = i("camdim1");
  c.config_frac_seaice = l("config_frac_seaice");
  c.config_sfc_albedo = l("config_sfc_albedo");
  c.config_sfc_snowalbedo = l("config_sfc_snowalbedo");
  c.config_sst_update = l("config_sst_update");
  c.config_sstdiurn_update = l("config_sstdiurn_update");
  c.config_deepsoiltemp_update = l("config_deepsoiltemp_update");
  c.config_o3climatology = l("config_o3climatology");
  c.config_microp_re = l("config_microp_re");
  c.config_ysu_pblmix = l("config_ysu_pblmix");
  c.config_urban_physics = l("config_urban_physics");
  c.config_n_microp = i("config_n_microp");
  c.config_microphysics_top = r("config_microphysics_top");
  c.config_radtlw_interval = get("config_radtlw_interval");
  c.config_radtsw_interval = get("config_radtsw_interval");
  c.config_conv_interval = get("config_conv_interval");
  c.config_pbl_interval = get("config_pbl_interval");
  c.config_camrad_abs_update = get("config_camrad_abs_update");
  c.config_greeness_update = get("config_greeness_update");
  c.config_bucket_update = get("config_bucket_update");
  c.config_physics_suite = get("config_physics_suite");
  c.config_microp_scheme = get("config_microp_scheme");
  c.config_convection_scheme = get("config_convection_scheme");
  c.config_lsm_scheme = get("config_lsm_scheme");
  c.config_pbl_scheme = get("config_pbl_scheme");
  c.config_gwdo_scheme = get("config_gwdo_scheme");
  c.config_radt_cld_scheme = get("config_radt_cld_scheme");
  c.config_radt_lw_scheme = get("config_radt_lw_scheme");
  c.config_radt_sw_scheme = get("config_radt_sw_scheme");
  c.config_sfclayer_scheme = get("config_sfclayer_scheme");
  c.config_radt_cld_overlap = get("config_radt_cld_overlap");
  c.config_radt_cld_dcorrlen = get("config_radt_cld_dcorrlen");
  c.config_ngw_scheme = l("config_ngw_scheme");
  c.config_ugwp_diags = l("config_ugwp_diags");
  c.config_knob_ugwp_tauamp = r("config_knob_ugwp_tauamp");
  c.config_oml1d = l("config_oml1d");
  c.config_oml_hml0 = r("config_oml_hml0");
  c.config_oml_gamma = r("config_oml_gamma");
  c.config_oml_relaxation_time = r("config_oml_relaxation_time");
  c.config_bucket_radt = r("config_bucket_radt");
  c.config_bucket_rainc = r("config_bucket_rainc");
  c.config_bucket_rainnc = r("config_bucket_rainnc");
  c.config_sounding_interval = get("config_sounding_interval");
  c.config_IAU_option = get("config_iau_option");
  c.config_gfconv_closure_deep = i("config_gfconv_closure_deep");
  c.config_gfconv_closure_shallow = i("config_gfconv_closure_shallow");
  c.config_do_DAcycling = l("config_do_dacycling");
  c.config_mynn_tkeadvect = l("config_mynn_tkeadvect");
  c.config_mynn_tkebudget = i("config_mynn_tkebudget");
  c.config_mynn_closure = r("config_mynn_closure");
  c.config_mynn_cloudpdf = i("config_mynn_cloudpdf");
  c.config_mynn_mixlength = i("config_mynn_mixlength");
  c.config_mynn_stfunc = i("config_mynn_stfunc");
  c.config_mynn_topdown = i("config_mynn_topdown");
  c.config_mynn_scaleaware = i("config_mynn_scaleaware");
  c.config_mynn_dheat_opt = i("config_mynn_dheat_opt");
  c.config_mynn_edmf = i("config_mynn_edmf");
  c.config_mynn_edmf_dd = i("config_mynn_edmf_dd");
  c.config_mynn_edmf_mom = i("config_mynn_edmf_mom");
  c.config_mynn_edmf_tke = i("config_mynn_edmf_tke");
  c.config_mynn_edmf_output = i("config_mynn_edmf_output");
  c.config_mynn_mixscalars = i("config_mynn_mixscalars");
  c.config_mynn_mixclouds = i("config_mynn_mixclouds");
  c.config_mynn_mixqt = i("config_mynn_mixqt");
  c.noahmp.dveg = i("config_noahmp_iopt_dveg");
  c.noahmp.crs = i("config_noahmp_iopt_crs");
  c.noahmp.btr = i("config_noahmp_iopt_btr");
  c.noahmp.runsrf = i("config_noahmp_iopt_runsrf");
  c.noahmp.runsub = i("config_noahmp_iopt_runsub");
  c.noahmp.sfc = i("config_noahmp_iopt_sfc");
  c.noahmp.frz = i("config_noahmp_iopt_frz");
  c.noahmp.inf = i("config_noahmp_iopt_inf");
  c.noahmp.rad = i("config_noahmp_iopt_rad");
  c.noahmp.alb = i("config_noahmp_iopt_alb");
  c.noahmp.snf = i("config_noahmp_iopt_snf");
  c.noahmp.tksno = i("config_noahmp_iopt_tksno");
  c.noahmp.tbot = i("config_noahmp_iopt_tbot");
  c.noahmp.stc = i("config_noahmp_iopt_stc");
  c.noahmp.gla = i("config_noahmp_iopt_gla");
  c.noahmp.rsf = i("config_noahmp_iopt_rsf");
  c.noahmp.soil = i("config_noahmp_iopt_soil");
  c.noahmp.pedo = i("config_noahmp_iopt_pedo");
  c.noahmp.crop = i("config_noahmp_iopt_crop");
  c.noahmp.irr = i("config_noahmp_iopt_irr");
  c.noahmp.irrm = i("config_noahmp_iopt_irrm");
  c.noahmp.infdv = i("config_noahmp_iopt_infdv");
  c.noahmp.tdrn = i("config_noahmp_iopt_tdrn");
  c.config_sfclayer_scheme_namelist = c.config_sfclayer_scheme;
  physics_namelist_check(c, log);
  return c;
}

// mpas_atmphys_control.F:92-332
void physics_namelist_check(PhysicsConfig& c, std::vector<std::string>& log) {
  log.push_back("----- Setting up physics suite '" + c.config_physics_suite + "' -----");
  auto suite = [](std::string& x, const char* v) {
    if (x == "suite") x = v;
  };
  if (c.config_physics_suite == "mesoscale_reference") {  // :157-166
    suite(c.config_microp_scheme, "mp_wsm6");
    suite(c.config_convection_scheme, "cu_ntiedtke");
    suite(c.config_pbl_scheme, "bl_ysu");
    suite(c.config_gwdo_scheme, "bl_ysu_gwdo");
    suite(c.config_radt_lw_scheme, "rrtmg_lw");
    suite(c.config_radt_sw_scheme, "rrtmg_sw");
    suite(c.config_radt_cld_scheme, "cld_fraction");
    suite(c.config_sfclayer_scheme, "sf_monin_obukhov_rev");
    suite(c.config_lsm_scheme, "sf_noah");
  } else if (c.config_physics_suite == "convection_permitting") {  // :168-178
    suite(c.config_microp_scheme, "mp_thompson");
    suite(c.config_convection_scheme, "cu_grell_freitas");
    suite(c.config_pbl_scheme, "bl_mynn");
    suite(c.config_gwdo_scheme, "bl_ysu_gwdo");
    suite(c.config_radt_lw_scheme, "rrtmg_lw");
    suite(c.config_radt_sw_scheme, "rrtmg_sw");
    suite(c.config_radt_cld_scheme, "cld_fraction");
    suite(c.config_sfclayer_scheme, "sf_mynn");
    suite(c.config_lsm_scheme, "sf_noah");
  } else if (c.config_physics_suite == "none") {  // :180-190
    for (std::string* x : {&c.config_microp_scheme, &c.config_convection_scheme, &c.config_pbl_scheme,
                           &c.config_gwdo_scheme, &c.config_radt_lw_scheme, &c.config_radt_sw_scheme,
                           &c.config_radt_cld_scheme, &c.config_sfclayer_scheme, &c.config_lsm_scheme})
      suite(*x, "off");
  } else {
    throw Error("Unrecognized choice of physics suite: config_physics_suite = '" + c.config_physics_suite + "'");
  }
  auto one_of = [](const std::string& x, std::initializer_list<const char*> v) {
    for (const char* s : v)
      if (x == s) return true;
    return false;
  };
  if (!one_of(c.config_microp_scheme, {"off", "mp_kessler", "mp_thompson", "mp_thompson_aerosols", "mp_wsm6"}))
    throw Error("illegal value for config_microp_scheme: " + c.config_microp_scheme);  // :200-209
  if (!one_of(c.config_convection_scheme, {"off", "cu_grell_freitas", "cu_kain_fritsch", "cu_tiedtke", "cu_ntiedtke"}))
    throw Error("illegal value for config_convection_scheme: " + c.config_convection_scheme);  // :212-222
  if (!one_of(c.config_pbl_scheme, {"off", "bl_mynn", "bl_ysu"}))
    throw Error("illegal value for pbl_scheme: " + c.config_pbl_scheme);  // :225-233
  if (!one_of(c.config_gwdo_scheme, {"off", "bl_ysu_gwdo", "bl_ugwp_gwdo"}))
    throw Error("illegal value for gwdo_scheme: " + c.config_gwdo_scheme);  // :236-244
  if (!one_of(c.config_radt_lw_scheme, {"off", "cam_lw", "rrtmg_lw"}))
    throw Error("illegal value for longwave radiation scheme: " + c.config_radt_lw_scheme);  // :247-255
  if (!one_of(c.config_radt_sw_scheme, {"off", "cam_sw", "rrtmg_sw"}))
    throw Error("illegal value for shortwave radiation _scheme: " + c.config_radt_sw_scheme);  // :258-266
  if (!one_of(c.config_radt_cld_scheme, {"off", "cld_incidence", "cld_fraction", "cld_fraction_thompson"}))
    throw Error("illegal value for calculation of cloud fraction: " + c.config_radt_cld_scheme);  // :269-278
  if ((c.config_radt_lw_scheme != "off" && c.config_radt_cld_scheme == "off") ||
      (c.config_radt_sw_scheme != "off" && c.config_radt_cld_scheme == "off")) {  // :279-289
    log.push_back("    config_radt_cld_scheme is not set for radiation calculation");
    log.push_back("    switch calculation of cloud fraction to config_radt_cld_scheme = cld_incidence");
    c.config_radt_cld_scheme = "cld_incidence";
  }
  if (!one_of(c.config_sfclayer_scheme, {"off", "sf_mynn", "sf_monin_obukhov", "sf_monin_obukhov_rev"})) {  // :292-310
    throw Error("illegal value for surface layer scheme: " + c.config_sfclayer_scheme);
  } else {
    if (c.config_pbl_scheme == "bl_mynn") {
      c.config_sfclayer_scheme = "sf_mynn";
    } else if (c.config_pbl_scheme == "bl_ysu") {
      if (c.config_sfclayer_scheme != "sf_monin_obukhov" && c.config_sfclayer_scheme != "sf_monin_obukhov_rev")
        throw Error("wrong choice for surface layer scheme with YSU PBL: " + c.config_sfclayer_scheme);
    }
  }
  if (c.config_lsm_scheme != "off" && c.config_sfclayer_scheme == "off")  // :313-321 ('off ' compares as 'off')
    throw Error("land surface scheme: set config_sfclayer_scheme different than off");
  else if (!one_of(c.config_lsm_scheme, {"off", "sf_noah", "sf_noahmp"}))
    throw Error("illegal value for land surface scheme: " + c.config_lsm_scheme);
  c.moist_physics = true;  // :324-331
  if (c.config_microp_scheme == "off" && c.config_convection_scheme == "off" && c.config_lsm_scheme == "off" &&
      c.config_pbl_scheme == "off" && c.config_radt_lw_scheme == "off" && c.config_radt_sw_scheme == "off" &&
      c.config_sfclayer_scheme == "off")
    c.moist_physics = false;
  log.push_back("    config_microp_scheme       = " + c.config_microp_scheme);
  log.push_back("    config_convection_scheme   = " + c.config_convection_scheme);
  log.push_back("    config_pbl_scheme          = " + c.config_pbl_scheme);
  log.push_back("    config_gwdo_scheme         = " + c.config_gwdo_scheme);
  log.push_back("    config_radt_cld_scheme     = " + c.config_radt_cld_scheme);
  log.push_back("    config_radt_lw_scheme      = " + c.config_radt_lw_scheme);
  log.push_back("    config_radt_sw_scheme      = " + c.config_radt_sw_scheme);
  log.push_back("    config_sfclayer_scheme     = " + c.config_sfclayer_scheme);
  log.push_back("    config_lsm_scheme          = " + c.config_lsm_scheme);
}

ActivePackages physics_packages(const PhysicsConfig& c) {
  ActivePackages p;
  // mpas_atmphys_packages.F:84-176 (after physics_namelist_check)
  if (c.config_microp_scheme == "mp_kessler") p.on.insert("mp_kessler_in");
  if (c.config_microp_scheme == "mp_thompson") p.on.insert("mp_thompson_in");
  if (c.config_microp_scheme == "mp_thompson_aerosols") p.on.insert("mp_thompson_aers_in");
  if (c.config_microp_scheme == "mp_wsm6") p.on.insert("mp_wsm6_in");
  if (c.config_convection_scheme == "cu_grell_freitas") p.on.insert("cu_grell_freitas_in");
  if (c.config_convection_scheme == "cu_kain_fritsch") p.on.insert("cu_kain_fritsch_in");
  if (c.config_convection_scheme == "cu_tiedtke" || c.config_convection_scheme == "cu_ntiedtke")
    p.on.insert("cu_ntiedtke_in");
  if (c.config_pbl_scheme == "bl_mynn") p.on.insert("bl_mynn_in");
  if (c.config_pbl_scheme == "bl_ysu") p.on.insert("bl_ysu_in");
  if (c.config_lsm_scheme == "sf_noahmp") p.on.insert("sf_noahmp_in");
  // Registry.xml:485-490 (active_when, evaluated before physics_namelist_check, on the namelist's value)
  if (c.config_les_model != "none") p.on.insert("les");
  const std::string& sl = c.config_sfclayer_scheme_namelist;
  if ((c.config_physics_suite != "none" && sl == "suite") || sl == "sf_monin_obukhov" ||
      sl == "sf_monin_obukhov_rev" || sl == "sf_mynn")
    p.on.insert("sfclayer");
  // mpas_atm_core_interface.F:145-155: iau with config_IAU_option /= 'off' (core_atmosphere/atm_iau.hpp)
  if (c.config_IAU_option != "off") p.on.insert("iau");
  // mpas_atm_core_interface.F:156-255: limited_area, jedi_da off; no_invariant_stream (no invariant stream with
  // input_interval initial_only in the run's streams)
  p.on.insert("no_invariant_stream");
  // mpas_atm_core_interface.F:224-257: ugwp_orog_stream with config_gwdo_scheme = 'bl_ugwp_gwdo', ugwp_ngw_stream =
  // config_ngw_scheme, ugwp_diags_stream = config_ugwp_diags
  if (c.config_gwdo_scheme == "bl_ugwp_gwdo") p.on.insert("ugwp_orog_stream");
  if (c.config_ngw_scheme) p.on.insert("ugwp_ngw_stream");
  if (c.config_ugwp_diags) p.on.insert("ugwp_diags_stream");
  return p;
}

namespace {
// the non-default config_mynn_* values of c ("" when MYNN runs with MPAS's defaults), each "name = value"
std::vector<std::string> mynn_changes(const PhysicsConfig& c) {
  std::vector<std::string> v;
  auto i = [&](const char* n, int x, int def) {
    if (x != def) v.push_back(std::string(n) + " = " + std::to_string(x));
  };
  if (c.config_mynn_tkeadvect) v.push_back("config_mynn_tkeadvect = true");
  i("config_mynn_tkebudget", c.config_mynn_tkebudget, 0);
  if (c.config_mynn_closure != real(2.5))
    v.push_back(c.config_mynn_closure == real(3.0)   ? "config_mynn_closure = 3.0"
                : c.config_mynn_closure == real(2.0) ? "config_mynn_closure = 2.0"
                                                     : "config_mynn_closure not 2.0, 2.5 or 3.0");
  i("config_mynn_cloudpdf", c.config_mynn_cloudpdf, 2);
  i("config_mynn_mixlength", c.config_mynn_mixlength, 2);
  i("config_mynn_stfunc", c.config_mynn_stfunc, 1);
  i("config_mynn_topdown", c.config_mynn_topdown, 0);
  i("config_mynn_scaleaware", c.config_mynn_scaleaware, 1);
  i("config_mynn_dheat_opt", c.config_mynn_dheat_opt, 1);
  i("config_mynn_edmf", c.config_mynn_edmf, 1);
  i("config_mynn_edmf_dd", c.config_mynn_edmf_dd, 0);
  i("config_mynn_edmf_mom", c.config_mynn_edmf_mom, 0);
  i("config_mynn_edmf_tke", c.config_mynn_edmf_tke, 0);
  i("config_mynn_edmf_output", c.config_mynn_edmf_output, 0);
  i("config_mynn_mixscalars", c.config_mynn_mixscalars, 1);
  i("config_mynn_mixclouds", c.config_mynn_mixclouds, 1);
  i("config_mynn_mixqt", c.config_mynn_mixqt, 0);
  return v;
}
// the MYNN option sets the references verify (RGMYL .. RGMYT, ci/rgmy/README.md of cppmpas-data; RGMY2, closure 2.0,
// ci/rgoffsw/README.md)
const std::vector<std::vector<std::string>>& mynn_sets() {
  static const std::vector<std::vector<std::string>> s = {
      {"config_mynn_closure = 3.0"},                                // RGMYL
      {"config_mynn_cloudpdf = 0", "config_mynn_scaleaware = 0", "config_mynn_dheat_opt = 0",
       "config_mynn_mixscalars = 0"},                                  // RGMYP
      {"config_mynn_mixlength = 0", "config_mynn_stfunc = 0"},     // RGMYM
      {"config_mynn_tkebudget = 1", "config_mynn_cloudpdf = 1", "config_mynn_mixlength = 1",
       "config_mynn_topdown = 1", "config_mynn_edmf_mom = 1", "config_mynn_edmf_tke = 1",
       "config_mynn_edmf_output = 1", "config_mynn_mixqt = 1"},  // RGMYB
      {"config_mynn_edmf = 0", "config_mynn_mixclouds = 0"},     // RGMYC
      {"config_mynn_tkeadvect = true"},                          // RGMYT
      {"config_mynn_closure = 2.0"}};                            // RGMY2
  return s;
}
// "" when the config_mynn_* values are MPAS's defaults or exactly one verified set; else why not. A set counts only
// whole, as its reference ran it: one value of a set alone, a part of a set or values of two sets have no run that
// verifies them (RGMYL, RGMYT and RGMY2 are sets of one value)
std::string mynn_options_refused(const PhysicsConfig& c) {
  const std::vector<std::string> v = mynn_changes(c);
  if (v.empty()) return "";
  bool known = true;
  for (const std::string& x : v) {
    bool in = false;
    for (const auto& set : mynn_sets())
      for (const std::string& y : set) in = in || x == y;
    known = known && in;
  }
  bool whole = false;
  for (const auto& set : mynn_sets())
    whole = whole || (set.size() == v.size() && std::is_permutation(set.begin(), set.end(), v.begin()));
  std::string all;
  for (const std::string& x : v) all += (all.empty() ? "" : ", ") + x;
  if (!known || !whole)
    return "the MYNN options " + all + " (verified: exactly one whole set of RGMYL .. RGMYT or RGMY2)";
  if (c.config_do_restart && !(v.size() == 1 && v[0] == "config_mynn_tkeadvect = true"))
    return "config_do_restart = true with " + all + " (only RGMYT's tkeadvect has a verified restart)";
  if (c.config_microp_re || c.config_sst_update || c.config_sstdiurn_update || c.config_deepsoiltemp_update ||
      c.config_radtlw_interval != "00:30:00" || c.config_radtsw_interval != "00:30:00" ||
      c.config_bucket_update != "none" || c.config_conv_interval != "none" || c.config_pbl_interval != "none" ||
      c.config_convection_scheme == "off" || c.config_gwdo_scheme == "off" || c.config_radt_cld_scheme == "cld_incidence" ||
      !c.config_sfc_albedo || !c.config_sfc_snowalbedo || c.config_sounding_interval != "none")
    return all + " with another change to convection_permitting (config_microp_re, an override or soundings)";
  // the aerosol-aware Thompson scheme (RGCPTHA) with any of these sets: no reference runs the pair. In MPAS the options
  // reach the nc / nwfa / nifa mixing through bl_mynn_cloudmix (config_mynn_mixclouds, module_bl_mynn.F:322) and
  // bl_mynn_mixscalars: the three solvers (bl_mynn_subroutines.F90:3653-3656, 3693-3695, 3735-3737), Dqnc inside the
  // cloudmix branch (:3915), Dqnwfa / Dqnifa on mixscalars alone (:4018-4021), the copies out (bl_mynn.F90:1097-1116),
  // their plume fluxes in DMP_mf on mixscalars (:5410-5417), and every option through khdz and s_aw. The port follows
  // these conditions (physics/bl_mynn.hpp; tests/mynn_column's aerosol cases with the sets L, P, M, B, C, T), but the
  // model run stays unverified
  if (c.config_microp_scheme == "mp_thompson_aerosols")
    return all + " with config_microp_scheme = 'mp_thompson_aerosols' (RGCPTHA has MYNN's defaults only)";
  return "";
}
}  // namespace
// The config_noahmp_iopt_* values of a Noah-MP run with no verified port, or "" (check_physics_supported).
// Verified: the Registry defaults (RGNMP, mpas842-dbl-rgnmp-001) and every other value MPAS's code has, set
// several at a time where their code is independent (RGNMA ... RGNMH, cppmpas-data ci/rgnm/README.md: every dveg
// 1-9, crs 2, btr 2-3, runsrf 1-7, runsub 1-4 and 6-8, sfc 2, frz 2, inf 2, rad 1-2, alb 2, snf 2-5, tksno 2-5, tbot 1,
// stc 2-3, gla 2, rsf 1-3, soil 2-3), each with its restart from 12:00. Each set only whole, as its reference ran it:
// one value of a set alone, a part of a set or values of two sets have no run that verifies them. Refused:
//  * soil 4, crop, irr, irrm, tdrn > 0: MPAS stops (mpas_atmphys_lsm_noahmpinit.F:208-212);
//  * runsrf 8 (and so infdv /= 1, read only there, RunoffSurfaceDynamicVicMod.F90:102-106): the dynamic VIC runoff
//    reads its local DepthYTmp before setting it when the infiltration capacity is below the water input
//    (RunoffSurfaceDynamicVicMod.F90), so MPAS's result is not defined;
//  * runsub 5: the MMF groundwater needs NoahmpGroundwaterInitMain and its fields (fdepth, eqzwt, rivercond, smoiseq),
//    which MPAS never calls or reads (they stay undefined_real, drivers/mpas/NoahmpIOVarInitMod.F90:657-668);
//  * pedo /= 1: read only with soil 3 (drivers/mpas/WaterVarInTransferMod.F90:230), and no run has another value;
//  * values outside the branches of the code (e.g. dveg 10: PhenologyMainMod.F90:141-143 stops; crs 3 computes no
//    stomatal resistance).
// the Registry defaults of the 23 config_noahmp_iopt_* options (NoahmpIopt's initialisers, RGNMP's)
bool noahmp_iopt_defaults(const NoahmpIopt& o) {
  const NoahmpIopt d;
  return o.dveg == d.dveg && o.crs == d.crs && o.btr == d.btr && o.runsrf == d.runsrf && o.runsub == d.runsub &&
         o.sfc == d.sfc && o.frz == d.frz && o.inf == d.inf && o.rad == d.rad && o.alb == d.alb && o.snf == d.snf &&
         o.tksno == d.tksno && o.tbot == d.tbot && o.stc == d.stc && o.gla == d.gla && o.rsf == d.rsf &&
         o.soil == d.soil && o.pedo == d.pedo && o.crop == d.crop && o.irr == d.irr && o.irrm == d.irrm &&
         o.infdv == d.infdv && o.tdrn == d.tdrn;
}
std::string noahmp_options_refused(const NoahmpIopt& o) {
  if (o.soil == 4) return "config_noahmp_iopt_soil = 4 (MPAS: \"NOAHmp: iopt_soil = 4 is not an available option\")";
  if (o.crop > 0) return "config_noahmp_iopt_crop > 0 (MPAS: \"NOAHmp: crop model is not an available option\")";
  if (o.irr > 0) return "config_noahmp_iopt_irr > 0 (MPAS: \"NOAHmp: irrigation is not an available option\")";
  if (o.irrm > 0) return "config_noahmp_iopt_irrm > 0 (MPAS: \"NOAHmp: irrigation is not an available option\")";
  if (o.tdrn > 0) return "config_noahmp_iopt_tdrn > 0 (MPAS: \"NOAHmp: drainage is not an available option\")";
  if (o.runsrf == 8) return "config_noahmp_iopt_runsrf = 8 (the dynamic VIC runoff reads an unset local in MPAS)";
  if (o.runsub == 5) return "config_noahmp_iopt_runsub = 5 (MPAS never initialises the MMF groundwater)";
  const auto in = [](int v, int lo, int hi) { return v >= lo && v <= hi; };
  const struct {
    const char* name;
    bool ok;
  } opts[] = {{"dveg", in(o.dveg, 1, 9)},     {"crs", in(o.crs, 1, 2)},     {"btr", in(o.btr, 1, 3)},
              {"runsrf", in(o.runsrf, 1, 7)}, {"runsub", in(o.runsub, 1, 8)}, {"sfc", in(o.sfc, 1, 2)},
              {"frz", in(o.frz, 1, 2)},       {"inf", in(o.inf, 1, 2)},     {"rad", in(o.rad, 1, 3)},
              {"alb", in(o.alb, 1, 2)},       {"snf", in(o.snf, 1, 5)},     {"tksno", in(o.tksno, 1, 5)},
              {"tbot", in(o.tbot, 1, 2)},     {"stc", in(o.stc, 1, 3)},     {"gla", in(o.gla, 1, 2)},
              {"rsf", in(o.rsf, 1, 4)},       {"soil", in(o.soil, 1, 3)},   {"pedo", o.pedo == 1},
              {"crop", o.crop == 0},          {"irr", o.irr == 0},          {"irrm", o.irrm == 0},
              {"infdv", o.infdv == 1},        {"tdrn", o.tdrn == 0}};
  for (const auto& x : opts)
    if (!x.ok) return std::string("this value of config_noahmp_iopt_") + x.name;
  // the combinations: RGNMA ... RGNMH each verify one set of values together (cppmpas-data ci/rgnm/README.md, the
  // namelists in tests/namelists/RGNM*); only a whole set is accepted: a value alone, a part of a set or values of two
  // sets together have no run that verifies them
  static const int sets[8][17] = {
      // dveg crs btr runsrf runsub sfc frz inf rad alb snf tksno tbot stc gla rsf soil
      {1, 2, 2, 1, 1, 2, 2, 2, 1, 2, 2, 2, 1, 2, 2, 1, 2},  // RGNMA
      {2, 1, 3, 2, 2, 1, 1, 1, 2, 1, 3, 3, 2, 3, 1, 2, 3},  // RGNMB
      {3, 2, 1, 4, 4, 2, 2, 1, 3, 2, 4, 4, 1, 1, 2, 3, 1},  // RGNMC
      {5, 1, 2, 5, 3, 1, 1, 2, 1, 1, 5, 5, 2, 2, 1, 4, 2},  // RGNMD
      {6, 2, 3, 6, 6, 1, 2, 1, 2, 2, 2, 2, 1, 3, 2, 1, 3},  // RGNME
      {7, 1, 1, 7, 7, 2, 1, 2, 1, 1, 3, 3, 2, 1, 1, 2, 1},  // RGNMF
      {8, 2, 2, 3, 8, 1, 2, 2, 2, 2, 4, 4, 1, 2, 2, 3, 2},  // RGNMG
      {9, 1, 3, 1, 1, 2, 1, 1, 1, 1, 5, 5, 2, 3, 1, 1, 3}};  // RGNMH
  const NoahmpIopt d;
  const int have[17] = {o.dveg, o.crs, o.btr, o.runsrf, o.runsub, o.sfc, o.frz,   o.inf, o.rad,
                        o.alb,  o.snf, o.tksno, o.tbot, o.stc,    o.gla, o.rsf, o.soil};
  const int def[17] = {d.dveg, d.crs, d.btr, d.runsrf, d.runsub, d.sfc, d.frz,   d.inf, d.rad,
                       d.alb,  d.snf, d.tksno, d.tbot, d.stc,    d.gla, d.rsf, d.soil};
  int changed = 0;
  for (int k = 0; k < 17; ++k) changed += have[k] != def[k];
  if (changed == 0) return "";  // the Registry defaults (RGNMP)
  for (const auto& s : sets) {
    bool same = true;
    for (int k = 0; k < 17; ++k) same = same && have[k] == s[k];
    if (same) return "";
  }
  return "this combination of config_noahmp_iopt_* values (verified: exactly one whole set of RGNMA ... RGNMH)";
}

// The soundings only read the state (SD:228-330), but a run with them counts only in a configuration a sounding run
// verifies: RGSND (mpas842-dbl-rgsnd-001: RG24, mesoscale_reference), RGKFSND (mpas842-dbl-rgkfsnd-001: RGKF,
// mesoscale_reference with cu_kain_fritsch) and RGCPSND (mpas842-dbl-rgcpsnd-001: RGCP24, convection_permitting),
// each with the suite's own schemes and every other physics option at its Registry default, as those runs have it.
// A scheme change, an override set, CAM, the effective radii, OML, the IAU or any other option value with the
// soundings has no run that verifies it.
// On several ranks (nranks > 1, from check_physics_supported_on_ranks): RGSND and RGCPSND only, whose runs on 4 ranks
// are verified (mpas842-dbl-rgsndp4-001, mpas842-dbl-rgcpsndp4-001); RGKFSND has a one-rank run only.
namespace {
// The options of the RG / RGCP family of references (the soundings' RGSND, RGKFSND and RGCPSND, the N-rank runs on 2
// ranks and on the GPU): the suite's own schemes (mesoscale_reference with cu_kain_fritsch too when kf) and every
// other physics option at its Registry default; w ends the refusal's message
void check_suite_defaults(const PhysicsConfig& c, const std::string& w, bool kf) {
  auto no = [&](const std::string& what) { throw Error("physics: " + what + w + " has no verified port"); };
  const bool cp = c.config_physics_suite == "convection_permitting";
  if (!cp && c.config_physics_suite != "mesoscale_reference")
    no("config_physics_suite = '" + c.config_physics_suite + "'");
  auto scheme = [&](const std::string& v, const char* name, std::initializer_list<const char*> values) {
    for (const char* x : values)
      if (v == x) return;
    no(std::string(name) + " = '" + v + "'");
  };
  if (cp) {  // RGCPSND
    scheme(c.config_microp_scheme, "config_microp_scheme", {"mp_thompson"});
    scheme(c.config_convection_scheme, "config_convection_scheme", {"cu_grell_freitas"});
    scheme(c.config_pbl_scheme, "config_pbl_scheme", {"bl_mynn"});
    scheme(c.config_sfclayer_scheme, "config_sfclayer_scheme", {"sf_mynn"});
  } else {  // RGSND; RGKFSND
    scheme(c.config_microp_scheme, "config_microp_scheme", {"mp_wsm6"});
    scheme(c.config_convection_scheme, "config_convection_scheme", {"cu_ntiedtke", "cu_kain_fritsch"});
    if (!kf && c.config_convection_scheme == "cu_kain_fritsch") no("config_convection_scheme = 'cu_kain_fritsch'");
    scheme(c.config_pbl_scheme, "config_pbl_scheme", {"bl_ysu"});
    scheme(c.config_sfclayer_scheme, "config_sfclayer_scheme", {"sf_monin_obukhov_rev"});
  }
  scheme(c.config_gwdo_scheme, "config_gwdo_scheme", {"bl_ysu_gwdo"});
  scheme(c.config_radt_lw_scheme, "config_radt_lw_scheme", {"rrtmg_lw"});
  scheme(c.config_radt_sw_scheme, "config_radt_sw_scheme", {"rrtmg_sw"});
  scheme(c.config_radt_cld_scheme, "config_radt_cld_scheme", {"cld_fraction"});
  scheme(c.config_lsm_scheme, "config_lsm_scheme", {"sf_noah"});
  // the other &physics options (Registry.xml:2200-2551) and the IAU, at the values of the three runs
  auto str = [&](const std::string& v, const char* name, const char* value) {
    if (v != value) no(std::string(name) + " = '" + v + "'");
  };
  str(c.config_radtlw_interval, "config_radtlw_interval", "00:30:00");
  str(c.config_radtsw_interval, "config_radtsw_interval", "00:30:00");
  str(c.config_conv_interval, "config_conv_interval", "none");
  str(c.config_pbl_interval, "config_pbl_interval", "none");
  str(c.config_bucket_update, "config_bucket_update", "none");
  str(c.config_greeness_update, "config_greeness_update", "24:00:00");
  str(c.config_camrad_abs_update, "config_camrad_abs_update", "06:00:00");
  str(c.config_radt_cld_overlap, "config_radt_cld_overlap", "maximum_random");
  str(c.config_radt_cld_dcorrlen, "config_radt_cld_dcorrlen", "constant");
  str(c.config_IAU_option, "config_IAU_option", "off");
  auto flag = [&](bool v, const char* name, bool value) {
    if (v != value) no(std::string(name) + (v ? " = true" : " = false"));
  };
  flag(c.config_sst_update, "config_sst_update", false);
  flag(c.config_sstdiurn_update, "config_sstdiurn_update", false);
  flag(c.config_deepsoiltemp_update, "config_deepsoiltemp_update", false);
  flag(c.config_sfc_albedo, "config_sfc_albedo", true);
  flag(c.config_sfc_snowalbedo, "config_sfc_snowalbedo", true);
  flag(c.config_ysu_pblmix, "config_ysu_pblmix", false);
  flag(c.config_o3climatology, "config_o3climatology", true);
  flag(c.config_microp_re, "config_microp_re", false);
  flag(c.config_oml1d, "config_oml1d", false);
  flag(c.config_ngw_scheme, "config_ngw_scheme", false);
  flag(c.config_ugwp_diags, "config_ugwp_diags", false);
  flag(c.config_do_DAcycling, "config_do_DAcycling", false);
  flag(c.config_mynn_tkeadvect, "config_mynn_tkeadvect", false);
  auto num = [&](double v, const char* name, double value) {
    if (v == value) return;
    std::ostringstream o;
    o << value;
    no(std::string(name) + " /= " + o.str());
  };
  num(c.config_n_microp, "config_n_microp", 1);
  num(c.config_microphysics_top, "config_microphysics_top", 45000.0);
  num(c.config_bucket_radt, "config_bucket_radt", 1.0e9);
  num(c.config_bucket_rainc, "config_bucket_rainc", 100.0);
  num(c.config_bucket_rainnc, "config_bucket_rainnc", 100.0);
  num(c.config_gfconv_closure_deep, "config_gfconv_closure_deep", 0);
  num(c.config_gfconv_closure_shallow, "config_gfconv_closure_shallow", 8);
  num(c.config_mynn_tkebudget, "config_mynn_tkebudget", 0);
  num(c.config_mynn_closure, "config_mynn_closure", 2.5);
  num(c.config_mynn_cloudpdf, "config_mynn_cloudpdf", 2);
  num(c.config_mynn_mixlength, "config_mynn_mixlength", 2);
  num(c.config_mynn_stfunc, "config_mynn_stfunc", 1);
  num(c.config_mynn_topdown, "config_mynn_topdown", 0);
  num(c.config_mynn_scaleaware, "config_mynn_scaleaware", 1);
  num(c.config_mynn_dheat_opt, "config_mynn_dheat_opt", 1);
  num(c.config_mynn_edmf, "config_mynn_edmf", 1);
  num(c.config_mynn_edmf_dd, "config_mynn_edmf_dd", 0);
  num(c.config_mynn_edmf_mom, "config_mynn_edmf_mom", 0);
  num(c.config_mynn_edmf_tke, "config_mynn_edmf_tke", 0);
  num(c.config_mynn_edmf_output, "config_mynn_edmf_output", 0);
  num(c.config_mynn_mixscalars, "config_mynn_mixscalars", 1);
  num(c.config_mynn_mixclouds, "config_mynn_mixclouds", 1);
  num(c.config_mynn_mixqt, "config_mynn_mixqt", 0);
}
}  // namespace

void check_soundings_configuration(const PhysicsConfig& c, int nranks) {
  const std::string w = " with config_sounding_interval = '" + c.config_sounding_interval + "'";
  check_suite_defaults(c, w, true);
  if (nranks > 1 && c.config_convection_scheme == "cu_kain_fritsch")
    throw Error("physics: config_convection_scheme = 'cu_kain_fritsch'" + w + " on " + std::to_string(nranks) +
                " ranks has no verified port");
}

namespace {
// config_physics_suite = 'none' (MW, JW, SC and their LES cases; the dycore's own checks refuse any scheme it does not
// run): MPAS reads the other &physics and &physics_lsm_noahmp options only in the physics' init and drivers, which do
// not run, and every one of those references has them at the Registry defaults but config_o3climatology = .false.
// (MPAS's idealized namelists). Any other value has no run that verifies it, though MPAS would ignore it. The
// soundings (cppmpas run), the IAU (atm_iau.hpp check_iau_supported) and config_sst_update (cppmpas run) are refused
// by their own checks.
void check_physics_options_without_suite(const PhysicsConfig& c) {
  // the Registry defaults (Registry.xml:2200-2551, Registry_noahmp.xml:52-166)
  const struct {
    const char* name;
    bool changed;
  } opts[] = {{"config_o3climatology = true", c.config_o3climatology},
              {"config_frac_seaice", !c.config_frac_seaice},
              {"config_sfc_albedo", !c.config_sfc_albedo},
              {"config_sfc_snowalbedo", !c.config_sfc_snowalbedo},
              {"config_sst_update", c.config_sst_update},
              {"config_sstdiurn_update", c.config_sstdiurn_update},
              {"config_deepsoiltemp_update", c.config_deepsoiltemp_update},
              {"config_microp_re", c.config_microp_re},
              {"config_ysu_pblmix", c.config_ysu_pblmix},
              {"config_urban_physics", c.config_urban_physics},
              {"config_n_microp", c.config_n_microp != 1},
              {"config_microphysics_top", c.config_microphysics_top != 45000.0},
              {"config_radtlw_interval", c.config_radtlw_interval != "00:30:00"},
              {"config_radtsw_interval", c.config_radtsw_interval != "00:30:00"},
              {"config_conv_interval", c.config_conv_interval != "none"},
              {"config_pbl_interval", c.config_pbl_interval != "none"},
              {"config_camrad_abs_update", c.config_camrad_abs_update != "06:00:00"},
              {"config_greeness_update", c.config_greeness_update != "24:00:00"},
              {"config_bucket_update", c.config_bucket_update != "none"},
              {"config_radt_cld_overlap", c.config_radt_cld_overlap != "maximum_random"},
              {"config_radt_cld_dcorrlen", c.config_radt_cld_dcorrlen != "constant"},
              {"config_ngw_scheme", c.config_ngw_scheme},
              {"config_ugwp_diags", c.config_ugwp_diags},
              {"config_knob_ugwp_tauamp", c.config_knob_ugwp_tauamp != real(0.13e-3)},
              {"config_oml1d", c.config_oml1d},
              {"config_oml_hml0", c.config_oml_hml0 != 30.0},
              {"config_oml_gamma", c.config_oml_gamma != real(0.14)},
              {"config_oml_relaxation_time", c.config_oml_relaxation_time != 864000.},
              {"config_bucket_radt", c.config_bucket_radt != 1.0e9},
              {"config_bucket_rainc", c.config_bucket_rainc != 100.0},
              {"config_bucket_rainnc", c.config_bucket_rainnc != 100.0},
              {"config_gfconv_closure_deep", c.config_gfconv_closure_deep != 0},
              {"config_gfconv_closure_shallow", c.config_gfconv_closure_shallow != 8},
              {"config_do_DAcycling", c.config_do_DAcycling},
              {"a config_mynn_* option", !mynn_changes(c).empty()},
              {"a config_noahmp_iopt_* option", !noahmp_iopt_defaults(c.noahmp)}};
  for (const auto& o : opts)
    if (o.changed)
      throw Error(std::string("physics: ") + o.name +
                  " other than MW's, JW's and SC's value with config_physics_suite = 'none' has no verified port");
}
}  // namespace

// config_sst_update, config_sstdiurn_update and config_deepsoiltemp_update (mpas_atmphys_manager.F:241-254; the
// sfcbdy alarm of config_sst_update, :556-565): RGSST and RGCPSST (mpas842-dbl-rgsst-001, rgcpsst-001) run all three;
// RGSU* and RGCPSU* (cppmpas-data ci/rgsu: mpas842-dbl-rgsu{s,d,t,sd,st,dt}-001, rgcpsu{s,d,t,sd,st,dt}-001; the
// letters name the updates that are on: S config_sst_update, D config_sstdiurn_update, T config_deepsoiltemp_update)
// run one or two of them with the others false, on RGSST's package: steps 0-10, the 48 h forecast and the restart run
// from 24:00. Without config_sst_update their 'surface' stream has the generated input_interval 'none' (MPAS reads an
// input stream at its own alarm whatever config_sst_update is, mpas_atm_core.F:785-812; io/mpas_streams.cpp
// make_stream_manager refuses the stream's periodic read without config_sst_update)
std::string surface_set(const PhysicsConfig& c) {
  static const struct {
    const char* name;
    bool sst, diurn, deepsoil;
  } sets[] = {
      {"", false, false, false},     {"RGSST", true, true, true},   {"RGSUS", true, false, false},
      {"RGSUD", false, true, false}, {"RGSUT", false, false, true}, {"RGSUSD", true, true, false},
      {"RGSUST", true, false, true}, {"RGSUDT", false, true, true},
  };
  for (const auto& s : sets)
    if (c.config_sst_update == s.sst && c.config_sstdiurn_update == s.diurn &&
        c.config_deepsoiltemp_update == s.deepsoil)
      return s.name;
  return "?";
}

std::string surface_changes(const PhysicsConfig& c) {
  std::string out;
  // (a named array: nvcc 12 deduces no type for a braced list of pairs in the loop)
  const std::pair<const char*, bool> updates[] = {{"config_sst_update", c.config_sst_update},
                                                  {"config_sstdiurn_update", c.config_sstdiurn_update},
                                                  {"config_deepsoiltemp_update", c.config_deepsoiltemp_update}};
  for (const auto& [name, on] : updates)
    if (on) out += std::string(out.empty() ? "" : ", ") + name + " = true";
  return out;
}

void check_physics_supported(const PhysicsConfig& c) {
  auto no = [](const std::string& what) { throw Error("physics: " + what + " has no verified port"); };
  if (c.config_physics_suite == "none") {
    check_physics_options_without_suite(c);
    return;
  }
  const bool cp = c.config_physics_suite == "convection_permitting";
  if (c.config_physics_suite != "mesoscale_reference" && !cp)
    no("config_physics_suite = '" + c.config_physics_suite + "'");
  const char* suite = cp ? "convection_permitting" : "mesoscale_reference";
#if defined(CPPMPAS_SINGLE_PRECISION)
  // The FP32 build: the options the single-precision references run (RG, RGR, RG24 and the option sets: the SST /
  // skin / deep-soil updates RGSST, mpas842-sgl-rgsst-002; config_microp_re RGRE, rgre-002; the buckets and the
  // convection / PBL intervals RGOV, rgov-002; config_sfc_albedo, config_sfc_snowalbedo and config_ysu_pblmix RGOFF,
  // rgoff-002, and each of RGOFF's switches alone RGOS*, RGCPOS*, rgos{a,b,c}-001, rgcpos{a,b,c}-001). The
  // soundings, the sea-ice fraction off, the ozone climatology off and the DA cycling run code no single-precision
  // reference verifies.
  if (c.config_sounding_interval != "none" || !c.config_frac_seaice || !c.config_o3climatology || c.config_do_DAcycling)
    throw Error("physics: config_sounding_interval, config_frac_seaice, config_o3climatology or config_do_DAcycling "
                "off RG's value has no verified port in the FP32 build");
  // the config_mynn_* options: MPAS's defaults (RGCP, mpas842-sgl-rgcp-002) or exactly one whole option set of the
  // single-precision references RGMYL, RGMYP (mpas842-sgl-rgmylp-002), RGMYM, RGMYB (rgmymb-002), RGMYC
  // (rgmycd-002), RGMYT and RGMY2 (closure 2.0; rgmyt2-002); a single value of a set alone is no reference's run (the
  // FP64 build refuses it too, mynn_options_refused, with its own message)
  if (const std::vector<std::string> v = mynn_changes(c); !v.empty()) {
    bool whole = false;
    for (const auto& set : mynn_sets())
      whole = whole || (set.size() == v.size() && std::is_permutation(set.begin(), set.end(), v.begin()));
    if (!whole)
      throw Error("physics: the MYNN option " + v[0] + " (a config_mynn_* value off MPAS's default) has no verified port "
                  "in the FP32 build");
  }
#endif
  auto want = [&](const std::string& v, const char* name, const char* value) {
    if (v != value) no(std::string(name) + " = '" + v + "' (" + suite + ": '" + value + "')");
  };
  // single schemes off (RGOFF, mpas842-dbl-rgoff-001, with mesoscale_reference; RGCPOFF, mpas842-dbl-rgcpoff-001,
  // with convection_permitting): the convection and the GWDO 'off', and config_radt_cld_scheme 'off', which
  // physics_namelist_check turns into 'cld_incidence' for the radiation (CT:279-289); each one is a gate of its own
  // (DR:319-341, DR:308-316, CL:202-232)
  auto want_or_off = [&](const std::string& v, const char* name, const char* value, const char* off) {
    if (v == off) return;
    want(v, name, value);
  };
  // one scheme switched off (RGXLW, RGXMP, RGXLSM with mesoscale_reference; RGCPXLW, RGCPXMP, RGCPXLSM with
  // convection_permitting; cppmpas-data ci/rgoffsw/README.md): the longwave radiation (MG:257-270: l_radtlw never
  // rings; DR:217-233, TD:469-477), the microphysics (TI:2805-2817: no microphysics call; IN:194-198; the packages keep
  // only the PBL's and the convection's scalars, Registry.xml:1702-1743) or the land surface (DR:262-294: neither Noah
  // nor the sea ice nor atmphys_sfc_diagnostics; IN:337-345), each one alone and on a cold start: below. MPAS 8.4.2
  // itself stops with a segmentation fault in the first physics step (runs of cppmpas-data ci/rgoffsw) with:
  //  * config_radt_sw_scheme = 'off' (RGXSW, RGCPXSW): rrtmg_lwrad gets xlat = xlat_p (RL:871), which only
  //    allocate_radiation_sw (RS:125) and the cam_lw branch of allocate_radiation_lw (RL:162) allocate;
  //  * config_pbl_scheme = 'off' (RGXPBL, RGCPXPBL): driver_gwdo copies kpbl (mpas_atmphys_driver_gwdo.F:520-534),
  //    which only the PBL writes, and the GWDO indexes its columns with it;
  //  * config_sfclayer_scheme = 'off' with bl_mynn (RGCPXSFC): physics_namelist_check runs sf_mynn
  //    (mpas_atmphys_control.F:280-281), but the sfclayer package, active from the namelist's value
  //    (Registry.xml:488-490), leaves hfx, ust, ... unallocated and sfclayer_from_MPAS reads them (core/namelist.cpp
  //    canonical_physics refuses the package off).
  // These stay refused (want below)
  const bool x_lw = c.config_radt_lw_scheme == "off", x_mp = c.config_microp_scheme == "off";
  const bool x_lsm = c.config_lsm_scheme == "off";
  const int n_x = int(x_lw) + int(x_mp) + int(x_lsm);
  if (n_x > 1)
    no("two of config_radt_lw_scheme, config_microp_scheme and config_lsm_scheme 'off' together (each is verified "
       "alone: RGX*, RGCPX*)");
  // mp_thompson_aerosols: RGTHA with mesoscale_reference (physics/mp_thompson.hpp aero, ra_rrtmg_sw_aerosols.hpp);
  // RGCPTHA with convection_permitting (mpas842-dbl-rgcptha-001, with its restart from the 12:10 checkpoint: MYNN
  // mixes nc, nifa and nwfa, physics/bl_mynn.hpp mynn_tendencies, mpas_atmphys_todynamics.F:414-422)
  if (c.config_microp_scheme != "mp_thompson_aerosols")
    want(c.config_microp_scheme == "off" ? std::string(cp ? "mp_thompson" : "mp_wsm6") : c.config_microp_scheme,
         "config_microp_scheme", cp ? "mp_thompson" : "mp_wsm6");  // 'off': RGXMP, RGCPXMP
  // mesoscale_reference with cu_kain_fritsch: RGKF (physics/cu_kf.hpp); with cu_tiedtke: RGTDK (physics/cu_tiedtke.hpp)
  // convection_permitting with cu_kain_fritsch, cu_tiedtke or cu_ntiedtke in place of Grell-Freitas: RGCPKF, RGCPTDK,
  // RGCPNTK (mpas842-dbl-rgcpkf-001, -rgcptdk-001, -rgcpntk-001, each with its restart from the 12:10 checkpoint;
  // the scheme reads MYNN's rthblten / rqvblten and the MYNN surface layer's hfx / qfx, mpas_atmphys_driver_convection.F)
  const bool cu_other = c.config_convection_scheme == "cu_kain_fritsch" || c.config_convection_scheme == "cu_tiedtke" ||
                        (cp && c.config_convection_scheme == "cu_ntiedtke");
  if (!cu_other)
    want_or_off(c.config_convection_scheme, "config_convection_scheme", cp ? "cu_grell_freitas" : "cu_ntiedtke", "off");
  // the PBL / surface-layer pairs no suite runs (cppmpas-data ci/rgpbl/README.md; MPAS ties the surface layer to the
  // PBL, mpas_atmphys_control.F:292-310): convection_permitting with the YSU PBL and the revised (RGCPYSU,
  // mpas842-dbl-rgcpysu-001) or the original (RGCPYSO, mpas842-dbl-rgcpyso-001) MM5 surface layer, and
  // mesoscale_reference with the MYNN PBL, which takes the MYNN surface layer (RGMYNN, mpas842-dbl-rgmynn-001; the
  // package bl_mynn_in adds ni to WSM6's scalars, Registry.xml:1725-1727), each with its restart from the 12:10
  // checkpoint. Grell-Freitas reads YSU's kpbl, rthblten, rqvblten and the MM5 layer's hfx / qfx, the New Tiedtke
  // MYNN's and the MYNN layer's (mpas_atmphys_driver_convection.F:695-725, 803-846). Each pair alone (below)
  const bool ysu_cp = cp && c.config_pbl_scheme == "bl_ysu", mynn_mr = !cp && c.config_pbl_scheme == "bl_mynn";
  if (!ysu_cp && !mynn_mr) want(c.config_pbl_scheme, "config_pbl_scheme", cp ? "bl_mynn" : "bl_ysu");
  // mesoscale_reference with the NOAA-GSL UGWP drag (RGUGWP, RGNGW; physics/mpas_atmphys_driver_ugwp.cpp)
  if (cp || c.config_gwdo_scheme != "bl_ugwp_gwdo")
    want_or_off(c.config_gwdo_scheme, "config_gwdo_scheme", "bl_ysu_gwdo", "off");
  // mesoscale_reference with the CAM longwave and shortwave radiation together: RGCAM (physics/mpas_atmphys_radiation_cam.hpp);
  // convection_permitting with them: RGCPCAM (mpas842-dbl-rgcpcam-001, with its restart from 12:00; CAM reads Thompson's
  // qc, qi, qs and qg through the same f_q* flags as WSM6's, mpas_atmphys_driver_radiation_lw.F:925-928)
  const bool cam = c.config_radt_lw_scheme == "cam_lw" && c.config_radt_sw_scheme == "cam_sw";
  if (!cam) {
    want_or_off(c.config_radt_lw_scheme, "config_radt_lw_scheme", "rrtmg_lw", "off");
    want(c.config_radt_sw_scheme, "config_radt_sw_scheme", "rrtmg_sw");
  }
  // mesoscale_reference with cld_fraction_thompson: RGCFT (physics/mp_thompson_cldfra3.hpp); convection_permitting with
  // it: RGCPCFT (mpas842-dbl-rgcpcft-001, with its restart from 12:10; cal_cldfra3 on Thompson's qc, qi, qs,
  // mpas_atmphys_driver_cloudiness.F:213-224)
  if (c.config_radt_cld_scheme != "cld_fraction_thompson")
    want_or_off(c.config_radt_cld_scheme, "config_radt_cld_scheme", "cld_fraction", "cld_incidence");
  // mesoscale_reference with the original MM5 surface layer: RGSFC (physics/sf_sfclay.hpp)
  if (ysu_cp) {  // RGCPYSU, RGCPYSO (physics_namelist_check stops on any other surface layer with YSU, CT:300-307)
    if (c.config_sfclayer_scheme != "sf_monin_obukhov")
      want(c.config_sfclayer_scheme, "config_sfclayer_scheme", "sf_monin_obukhov_rev");
  } else if (mynn_mr) {  // RGMYNN: sf_mynn whatever the namelist says (CT:298-299), with the sfclayer package on
    want(c.config_sfclayer_scheme, "config_sfclayer_scheme", "sf_mynn");
    if (c.config_sfclayer_scheme_namelist == "off")
      no("config_sfclayer_scheme = 'off' with config_pbl_scheme = 'bl_mynn' (sf_mynn without the sfclayer package)");
  } else if (cp || c.config_sfclayer_scheme != "sf_monin_obukhov") {
    want(c.config_sfclayer_scheme, "config_sfclayer_scheme", cp ? "sf_mynn" : "sf_monin_obukhov_rev");
  }
  // mesoscale_reference with config_lsm_scheme = 'sf_noahmp' (RGNMP, mpas842-dbl-rgnmp-001): Noah-MP with the
  // Registry defaults of the config_noahmp_iopt_* options (physics/mpas_atmphys_driver_lsm_noahmp.hpp) and the
  // other values of RGNMA ... RGNMH (noahmp_options_refused); convection_permitting with it: RGCPNMP
  // (mpas842-dbl-rgcpnmp-001, with its restart from 12:10; Noah-MP after the MYNN surface layer,
  // mpas_atmphys_driver.F:283-318)
  if (c.config_lsm_scheme != "sf_noahmp") want_or_off(c.config_lsm_scheme, "config_lsm_scheme", "sf_noah", "off");
  if (c.config_lsm_scheme == "sf_noahmp")
    if (const std::string r = noahmp_options_refused(c.noahmp); !r.empty()) no(r);
  if (cp) {  // RGCP's values (the Registry defaults): the ones the column checks and the RGCP runs verify
    if (c.config_gfconv_closure_deep != 0) no("config_gfconv_closure_deep /= 0 in the model run");
    if (c.config_gfconv_closure_shallow != 8) no("config_gfconv_closure_shallow /= 8 in the model run");
    // the MYNN options (physics/bl_mynn.hpp, MPAS's bl_mynn.F90 / bl_mynn_subroutines.F90): RGMYL (closure 3.0,
    // a 2 h forecast: MPAS's own stops near 03:00), RGMYP (cloudpdf 0, scaleaware 0, dheat_opt 0, mixscalars 0),
    // RGMYM (mixlength 0, stfunc 0), RGMYB (cloudpdf 1, mixlength 1, topdown 1, edmf_mom 1, edmf_tke 1, edmf_output
    // 1, mixqt 1, tkebudget 1), RGMYC (edmf 0, mixclouds 0) and RGMYT (tkeadvect, with its restart) prove each set
    // whole, and only whole: a value of a set alone or a part of a set has no run (mynn_options_refused).
    // edmf_dd = 1 is refused: DDMF_JPL's stratocumulus branch, which runs from the first step in RGMYD
    // (mpas842-dbl-rgmyd-002: 57067 "qstar=" lines in its forecast's output), starts condensation_edmf from QCn before
    // QCn is set (BS:6166), a value MPAS's own code does not define. Any other combination, value or restart (but
    // RGMYT's) has no run that verifies it. closure 2.0 (RGMY2, mpas842-dbl-rgmy2-001): MPAS compares the closure only with 2.5 and 3.0
    // (BS:1857 >= 3.0, 2353 > 2.5, 2402 >= 3.0; physics/bl_mynn.hpp mym_turbulence, mym_predict), so 2.0 takes 2.5's
    // branches; verified alone like the other sets
    if (const std::string r = mynn_options_refused(c); !r.empty()) no(r);
    if (c.config_do_DAcycling) no("config_do_DAcycling = true in the model run");
    // a restart run (config_do_restart = true) is proven with RGCP24's options: RGCPR (mpas842-dbl-rgcpr-001), the
    // restart of RGCP24 from its 12:10 checkpoint; and with each set of overrides below: the restart runs of RGCPSST,
    // RGCPOV and RGCPOFF
  }
  if (c.config_les_model != "none") no("config_les_model = '" + c.config_les_model + "'");
  // config_o3climatology = false (o3input = 0: RRTMG's own ozone profile instead of OZONE_DAT.TBL, mpas_atmphys_init.F:
  // 397, mpas_atmphys_driver_radiation_lw.F:847-848, _sw.F:901-902): every physics reference runs with true
  if (!c.config_o3climatology) no("config_o3climatology = false with a physics suite");
  // the time-dependent surface updates (physics/mpas_atmphys_update_surface.hpp): proven by RGSST
  // (mesoscale_reference) and RGCPSST (convection_permitting, mpas842-dbl-rgcpsst-001). The physics cadences and the
  // bucket rollover (MG:467-546, 593-613, 342-361; DR:250-257; CV:1089-1097; DRV:625-629, Thompson's too): proven by
  // RGOV and RGCPOV (mpas842-dbl-rgcpov-001; Grell-Freitas runs when l_conv rings, DR:351-361, and has no stepcu),
  // and RGOV's cadences one part at a time by RGCD* and RGCPCD* (cadence_set). Each set is accepted only whole (RGOV's
  // also in RGCD*'s parts) and alone (below)
  // config_oml1d = true (the 1-d ocean mixed layer, physics/mpas_atmphys_driver_oml.hpp): proven by RGOML
  // (mpas842-dbl-rgoml-001), RG24 with config_oml1d = true and its restart from the 12:10 checkpoint, with the
  // Registry defaults of config_oml_hml0, config_oml_gamma and config_oml_relaxation_time, as the single change to
  // mesoscale_reference: not with convection_permitting, another single change, an override or the soundings
  if (c.config_oml1d) {
    if (cp) no("config_oml1d = true with convection_permitting");
    if (c.config_oml_hml0 != real(30.0)) no("config_oml_hml0 /= 30 with config_oml1d = true");
    if (c.config_oml_gamma != real(0.14)) no("config_oml_gamma /= 0.14 with config_oml1d = true");
    if (c.config_oml_relaxation_time != real(864000.)) no("config_oml_relaxation_time /= 864000 with config_oml1d = true");
    if (c.config_microp_scheme == "mp_thompson_aerosols" || c.config_convection_scheme == "cu_kain_fritsch" ||
        c.config_convection_scheme == "cu_tiedtke" || c.config_radt_cld_scheme == "cld_fraction_thompson" ||
        c.config_sfclayer_scheme == "sf_monin_obukhov" || c.config_lsm_scheme == "sf_noahmp" || c.config_microp_re)
      no("config_oml1d = true with another single change");
    if (c.config_sounding_interval != "none") no("config_oml1d = true with config_sounding_interval set");
  }
  // UGWP (mesoscale_reference): the orographic drag alone (RGUGWP, mpas842-dbl-rgugwp-001) and with both the
  // non-stationary drag and the diagnostics (RGNGW, mpas842-dbl-rgngw-001), each with RG24's options only (its
  // restart included), config_knob_ugwp_tauamp at its default
  {
    const bool ugwp = c.config_gwdo_scheme == "bl_ugwp_gwdo";
    if (c.config_ngw_scheme && !ugwp) no("config_ngw_scheme = true without config_gwdo_scheme = 'bl_ugwp_gwdo'");
    if (c.config_ugwp_diags && !ugwp) no("config_ugwp_diags = true without config_gwdo_scheme = 'bl_ugwp_gwdo'");
    if (ugwp && c.config_ngw_scheme != c.config_ugwp_diags)
      no(std::string("bl_ugwp_gwdo with config_ngw_scheme = ") + (c.config_ngw_scheme ? "true" : "false") +
         " and config_ugwp_diags = " + (c.config_ugwp_diags ? "true" : "false") +
         " (verified: both false, RGUGWP; both true, RGNGW)");
    if (c.config_knob_ugwp_tauamp != real(0.13e-3)) no("config_knob_ugwp_tauamp /= 0.13e-3");
    if (ugwp && (c.config_microp_scheme != "mp_wsm6" || c.config_convection_scheme != "cu_ntiedtke" ||
                 c.config_radt_cld_scheme != "cld_fraction" || c.config_lsm_scheme != "sf_noah" ||
                 c.config_sfclayer_scheme != "sf_monin_obukhov_rev" || c.config_oml1d || c.config_sst_update ||
                 c.config_sstdiurn_update || c.config_deepsoiltemp_update || c.config_microp_re ||
                 c.config_sounding_interval != "none" || c.config_conv_interval != "none" ||
                 c.config_pbl_interval != "none" || c.config_bucket_update != "none" ||
                 c.config_radtlw_interval != "00:30:00" || c.config_radtsw_interval != "00:30:00" ||
                 !c.config_sfc_albedo || !c.config_sfc_snowalbedo || c.config_ysu_pblmix || c.config_do_DAcycling))
      no("bl_ugwp_gwdo with another scheme or option than RG24's (RGUGWP, RGNGW)");
    // the single changes main accepts beside RG24's schemes and options, each verified without UGWP only: the CAM
    // radiation (RGCAM), the IAU (RGIAU), the cloud overlap and decorrelation length (RGOVL*), config_microphysics_top
    // (RGMPT), config_n_microp (RGNMIC), the greenness cadence (RGGRN) and the config_mynn_* options (RGMYL .. RGMYT).
    // (Noah-MP, and so urban physics, the GOCART init's mp_thompson_aerosols, OML, config_microp_re, the soundings and
    // the override sets are refused above; convection_permitting by want_or_off; a limited-area mesh by
    // check_lbc_physics_supported; several ranks by check_physics_supported_on_ranks)
    if (ugwp) {
      const std::string w = " with config_gwdo_scheme = 'bl_ugwp_gwdo'";
      if (c.config_radt_lw_scheme != "rrtmg_lw" || c.config_radt_sw_scheme != "rrtmg_sw")
        no("config_radt_lw_scheme = '" + c.config_radt_lw_scheme + "', config_radt_sw_scheme = '" +
           c.config_radt_sw_scheme + "'" + w);
      if (c.config_IAU_option != "off") no("config_IAU_option = '" + c.config_IAU_option + "'" + w);
      if (c.config_radt_cld_overlap != "maximum_random" || c.config_radt_cld_dcorrlen != "constant" ||
          c.config_microphysics_top != 45000. || c.config_n_microp != 1 || c.config_greeness_update != "24:00:00")
        no("a cloud overlap, config_microphysics_top, config_n_microp or config_greeness_update change" + w);
      if (const std::vector<std::string> v = mynn_changes(c); !v.empty()) no("the MYNN option " + v[0] + w);
    }
  }
  // config_urban_physics = true: MPAS reads it only in Noah-MP's init (mpas_atmphys_lsm_noahmpinit.F:281-286; no urban
  // canopy model runs, physics/mpas_atmphys_driver_lsm_noahmp.hpp). Proven by RGURB (mpas842-dbl-rgurb-001, RGNMP's
  // change with the Registry defaults of config_noahmp_iopt_* on x1.40962, which has urban cells; its restart from
  // 12:00). With Noah MPAS ignores it (sf_urban_physics = 0 is a parameter, mpas_atmphys_driver_lsm.F:37-38), but no
  // run verifies that; nor urban cells with the other Noah-MP options, nor with convection_permitting's Noah-MP
  // (RGCPNMP runs without it)
  if (c.config_urban_physics) {
    if (c.config_lsm_scheme != "sf_noahmp") no("config_urban_physics = true without config_lsm_scheme = 'sf_noahmp'");
    if (!noahmp_iopt_defaults(c.noahmp)) no("config_urban_physics = true with non-default config_noahmp_iopt_* values");
    if (cp) no("config_urban_physics = true with convection_permitting");
  }
  // config_n_microp: below, with the single-option cases
  // false (xice_threshold 0.5, MG:740-744): MPAS 8.4.2 stops with a segmentation fault in the first step on a mesh
  // with sea ice (RG's x1.10242, 2026-10-12): seaice_to_MPAS blends every cell with 0.5 <= xice <= 1 with the
  // open-water arrays cpm_sea, chs_sea, ... of the surface layer (mpas_atmphys_driver_seaice.F:387-405), which
  // allocate_sfclayer allocates only when config_frac_seaice is true (mpas_atmphys_driver_sfclayer.F:150-185). There
  // is no reference to port it against; namelist_table.inc refuses it too
  if (!c.config_frac_seaice) no("config_frac_seaice = false (MPAS 8.4.2 itself fails on it with Noah and sea ice)");
  // false: the table background albedo and Noah's table snow albedo (mpas_atmphys_landuse.F:273-283,
  // mpas_atmphys_lsm_noahinit.F:146, USEMONALB in module_sf_noahlsm.F:451-490): proven by RGOFF and RGCPOFF
  // (mpas842-dbl-rgcpoff-001), each only within its whole set (below)
  // Noah-MP (RGNMP), Kain-Fritsch (RGKF), the original Tiedtke (RGTDK), the Thompson cloud fraction (RGCFT), the
  // MM5 surface layer (RGSFC) and the aerosol-aware Thompson microphysics (RGTHA) are each proven only as the single
  // change to mesoscale_reference: no run verifies two of them together, nor one with the overrides of RGSST, RGOV
  // and RGOFF. The aerosol-aware Thompson microphysics is proven as the single change to convection_permitting too
  // (RGCPTHA), not with RGCPSST's, RGCPOV's or RGCPOFF's set nor with the soundings
  const bool nmp = c.config_lsm_scheme == "sf_noahmp", kf = c.config_convection_scheme == "cu_kain_fritsch";
  const bool tdk = c.config_convection_scheme == "cu_tiedtke";
  const bool tha = c.config_microp_scheme == "mp_thompson_aerosols";
  if (nmp && kf) no("config_lsm_scheme = 'sf_noahmp' with config_convection_scheme = 'cu_kain_fritsch'");
  if (nmp && tdk) no("config_lsm_scheme = 'sf_noahmp' with config_convection_scheme = 'cu_tiedtke'");
  if (tdk) {
    if (c.config_radt_cld_scheme == "cld_fraction_thompson")
      no("config_radt_cld_scheme = 'cld_fraction_thompson' with config_convection_scheme = 'cu_tiedtke'");
    if (c.config_sfclayer_scheme == "sf_monin_obukhov")
      no("config_sfclayer_scheme = 'sf_monin_obukhov' with config_convection_scheme = 'cu_tiedtke'");
  }
  const bool cft = c.config_radt_cld_scheme == "cld_fraction_thompson";
  if (cft && (nmp || kf)) no("config_radt_cld_scheme = 'cld_fraction_thompson' with another single change");
  // (mesoscale_reference's RGSFC; with convection_permitting the original MM5 layer comes only with YSU, RGCPYSO, whose
  // own check is below)
  const bool sfc = !cp && c.config_sfclayer_scheme == "sf_monin_obukhov";
  if (sfc && (nmp || kf || cft)) no("config_sfclayer_scheme = 'sf_monin_obukhov' with another single change");
  if (tha && (nmp || kf || tdk || cft || sfc))
    no("config_microp_scheme = 'mp_thompson_aerosols' with another single change");
  auto overrides = [&](const std::string& w) {  // the overrides of RGSST, RGOV and RGOFF with a single change w
    if (c.config_sst_update) no("config_sst_update = true" + w);
    if (c.config_sstdiurn_update) no("config_sstdiurn_update = true" + w);
    if (c.config_deepsoiltemp_update) no("config_deepsoiltemp_update = true" + w);
    if (c.config_bucket_update != "none") no("config_bucket_update = '" + c.config_bucket_update + "'" + w);
    if (c.config_conv_interval != "none") no("config_conv_interval = '" + c.config_conv_interval + "'" + w);
    if (c.config_pbl_interval != "none") no("config_pbl_interval = '" + c.config_pbl_interval + "'" + w);
    if (c.config_radtlw_interval != "00:30:00" || c.config_radtsw_interval != "00:30:00")
      no("radiation intervals other than '00:30:00'" + w);
    if (!c.config_sfc_albedo) no("config_sfc_albedo = false" + w);
    if (!c.config_sfc_snowalbedo) no("config_sfc_snowalbedo = false" + w);
    if (c.config_ysu_pblmix) no("config_ysu_pblmix = true" + w);
    if (c.config_gwdo_scheme == "off" || c.config_radt_cld_scheme == "cld_incidence") no("a scheme switched off" + w);
    if (!kf && c.config_convection_scheme == "off") no("config_convection_scheme = 'off'" + w);
  };
  if (nmp || kf || tdk || cft || sfc) {
    const std::string w = nmp   ? " with config_lsm_scheme = 'sf_noahmp'"
                          : kf  ? " with config_convection_scheme = 'cu_kain_fritsch'"
                          : tdk ? " with config_convection_scheme = 'cu_tiedtke'"
                          : cft ? " with config_radt_cld_scheme = 'cld_fraction_thompson'"
                                : " with config_sfclayer_scheme = 'sf_monin_obukhov'";
    overrides(w);
  }
  if (tha) overrides(" with config_microp_scheme = 'mp_thompson_aerosols'");
  if (tha && cp && c.config_sounding_interval != "none")  // RGCPSND and RGCPTHA each alone
    no("config_microp_scheme = 'mp_thompson_aerosols' with convection_permitting and config_sounding_interval set");
  // the single scheme changes of convection_permitting (RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM; cppmpas-data
  // ci/rgcpsc/README.md: RGCP24 with one scheme option and the restart run to 24:00), each alone: not two of them
  // together or with mp_thompson_aerosols, nor with an override set, config_microp_re, the soundings or a config_mynn_*
  // option, nor Noah-MP (RGCPNMP: the Registry defaults) with RGNMA ... RGNMH's config_noahmp_iopt_* values (no run
  // verifies the pairs)
  if (cp) {
    const bool ntk = c.config_convection_scheme == "cu_ntiedtke";
    const int n = int(kf) + int(tdk) + int(ntk) + int(nmp) + int(cft) + int(cam);
    if (n + int(tha) > 1) no("two scheme changes of convection_permitting together");
    if (n == 1) {
      const std::string w = kf    ? " with convection_permitting and cu_kain_fritsch"
                            : tdk ? " with convection_permitting and cu_tiedtke"
                            : ntk ? " with convection_permitting and cu_ntiedtke"
                            : nmp ? " with convection_permitting and sf_noahmp"
                            : cft ? " with convection_permitting and cld_fraction_thompson"
                                  : " with convection_permitting and cam_lw / cam_sw";
      overrides(w);
      if (c.config_microp_re) no("config_microp_re = true" + w);
      if (c.config_sounding_interval != "none") no("config_sounding_interval = '" + c.config_sounding_interval + "'" + w);
      if (!mynn_changes(c).empty()) no("the MYNN option " + mynn_changes(c)[0] + w);
      if (nmp && !noahmp_iopt_defaults(c.noahmp)) no("a config_noahmp_iopt_* value other than the Registry default" + w);
    }
  }
  // the PBL / surface-layer pairs (RGCPYSU, RGCPYSO, RGMYNN), each alone: the suite's other schemes and RGCP24's or
  // RG24's options. Not with another scheme change, an override set, config_microp_re, OML, the IAU, the soundings, a
  // config_mynn_* option, config_ysu_pblmix = true (overrides: read only with YSU, mpas_atmphys_driver_pbl.F:381-393),
  // the cloud overlap, config_microphysics_top, config_n_microp, the greenness cadence or DA cycling (no run verifies them)
  if (ysu_cp || mynn_mr) {
    const std::string w = ysu_cp ? " with convection_permitting and config_pbl_scheme = 'bl_ysu'"
                                 : " with mesoscale_reference and config_pbl_scheme = 'bl_mynn'";
    if (c.config_microp_scheme != (cp ? "mp_thompson" : "mp_wsm6") ||
        c.config_convection_scheme != (cp ? "cu_grell_freitas" : "cu_ntiedtke") ||
        c.config_gwdo_scheme != "bl_ysu_gwdo" || c.config_radt_lw_scheme != "rrtmg_lw" ||
        c.config_radt_sw_scheme != "rrtmg_sw" || c.config_radt_cld_scheme != "cld_fraction" ||
        c.config_lsm_scheme != "sf_noah")
      no("another scheme change" + w);
    overrides(w);  // the sets of RGSST, RGOV and RGOFF (config_ysu_pblmix included)
    if (c.config_microp_re) no("config_microp_re = true" + w);
    if (c.config_oml1d) no(std::string("config_oml1d = true") + w);
    if (c.config_IAU_option != "off") no("config_IAU_option = '" + c.config_IAU_option + "'" + w);
    if (c.config_sounding_interval != "none") no("config_sounding_interval = '" + c.config_sounding_interval + "'" + w);
    if (!mynn_changes(c).empty()) no("the MYNN option " + mynn_changes(c)[0] + w);
    if (c.config_radt_cld_overlap != "maximum_random" || c.config_radt_cld_dcorrlen != "constant" ||
        c.config_microphysics_top != 45000. || c.config_n_microp != 1 || c.config_greeness_update != "24:00:00")
      no("a cloud overlap, config_microphysics_top, config_n_microp or config_greeness_update change" + w);
    if (c.config_do_DAcycling) no("config_do_DAcycling = true" + w);
  }
  // the CAM radiation (cam_lw with cam_sw): proven as the single change to mesoscale_reference with RG24's set-up
  // (RGCAM, mpas842-dbl-rgcam-001, with its restart from 12:00), with Registry's camdim1 = 4 and
  // config_camrad_abs_update = '06:00:00'; not with another single change, an override or config_microp_re
  if (cam) {
    if (nmp || kf || tdk || cft || sfc || tha) no("cam_lw / cam_sw with another single change");
    if (c.config_microp_re) no("cam_lw / cam_sw with config_microp_re = true");
    if (c.config_oml1d) no("cam_lw / cam_sw with config_oml1d = true");  // RGCAM and RGOML each alone
    if (c.camdim1 != 4) no("camdim1 /= 4");
    if (c.config_camrad_abs_update != "06:00:00") no("config_camrad_abs_update /= '06:00:00'");
    overrides(" with cam_lw / cam_sw");
  }
  if (c.config_oml1d) overrides(" with config_oml1d = true");  // RGOML: mesoscale_reference's own settings
  // config_microp_re = true (the microphysics' effective radii in RRTMG): proven as the single change to
  // mesoscale_reference (RGRE: WSM6, mpas842-dbl-rgre-001, with its restart) and to convection_permitting (RGCPRE:
  // Thompson, mpas842-dbl-rgcpre-001, a forecast; RGCPRRE, mpas842-dbl-rgcprre-001, its restart from the 12:10
  // checkpoint: re_cloud / re_ice / re_snow are restart-stream fields, Registry.xml:696-698, which the first radiation
  // step after the restart reads, RL:416-428, RS:497-509), not together with another single change or an override
  if (c.config_microp_re) {
    if (nmp || kf || tdk || cft || sfc || tha) no("config_microp_re = true with another single change");
    overrides(" with config_microp_re = true");
  }
  // RGSST, RGOV and RGOFF each prove one set of overrides of mesoscale_reference, and RGCPSST, RGCPOV and RGCPOFF the
  // same sets with convection_permitting, all of it at once: a part of a set (e.g. the convection and the GWDO off) or two
  // sets together have no run that verifies them, but for the parts of RGOV's set that RGCD* and RGCPCD* run and each
  // of RGOFF's switches alone (RGOS*, RGCPOS*). RGCPOFF has no config_ysu_pblmix, which MPAS reads only for YSU
  // (mpas_atmphys_driver_pbl.F:382-393): with convection_permitting its set is the other five switches. (With YSU and
  // convection_permitting, RGCPYSU and RGCPYSO, config_ysu_pblmix and every override set are refused by the pairs'
  // own check above: no run verifies them)
  {
    // RGSST's three surface updates: all three (RGSST, RGCPSST) or any one or two of them (RGSU*, RGCPSU*: surface_set)
    const std::string su = surface_set(c);
    if (su == "?") no("the surface updates " + surface_changes(c) + " (no reference runs them)");
    const bool sst = !su.empty();
    // RGOV's cadences and bucket sizes: the Registry defaults, RGOV's whole set (RGOV, RGCPOV) or one of its parts at
    // RGOV's values (RGCD*, RGCPCD*), each exactly as its reference ran it (cadence_set); any other value or
    // combination has no run that verifies it. The bucket sizes count only with the bucket alarm (MPAS reads them only
    // when it rings, l_acradt / l_acrain: mpas_atmphys_update.F:181-252, mpas_atmphys_driver_convection.F:1082-1097,
    // mpas_atmphys_driver_microphysics.F:625-629), and only RGOV's sizes with RGOV's alarm
    const std::string cad = cadence_set(c);
    if (cad == "?")
      no("the physics cadences and bucket sizes " + cadence_changes(c) +
         " (verified: RGOV's whole set and its parts RGCDLW, RGCDRAD, RGCDCU, RGCDPBL and RGCDBS, each at RGOV's "
         "values with every other option of the set at its Registry default; the bucket alarm only with RGOV's bucket "
         "sizes)");
    const bool ov = !cad.empty();
    // every one of these references (RGOV, RGCPOV, RGCD*, RGCPCD*) runs config_dt = 720 s: at another time step the
    // alarms ring at other steps against the intervals (an interval that is not a whole number of steps rings at the
    // first step past it, MPAS's mpas_in_ringing_envelope) and dt_cu, dt_pbl and the bucket steps change, with no run
    // that verifies it (their mesh, x1.10242, is quasi-uniform: check_physics_on_mesh refuses them on a
    // variable-resolution mesh)
    if (ov && c.config_dt != 720.)
      no("the physics cadences and bucket sizes of " + cad + " with a config_dt other than 720 (RGOV, RGCPOV, RGCD* and "
         "RGCPCD* run config_dt = 720)");
    const bool f1 = c.config_convection_scheme == "off", f2 = c.config_gwdo_scheme == "off",
               f3 = c.config_radt_cld_scheme == "cld_incidence", f4 = !c.config_sfc_albedo,
               f5 = !c.config_sfc_snowalbedo, f6 = cp || c.config_ysu_pblmix;
    const bool off = f1 || f2 || f3 || f4 || f5 || (!cp && f6);
    // and each switch alone, the others at the suite's schemes and the Registry defaults (RGOS*, RGCPOS*: cppmpas-data
    // ci/rgos; mpas842-dbl/sgl-rgos{a,b,c}-001, rgcpos{a,b,c}-001, with steps 0-10, the 24 h forecast and the
    // restart run from 12:00). Each switch is a gate of its own in MPAS: the convection (mpas_atmphys_driver.F:
    // 343-370), the GWDO (:333-342), the cloud fraction (mpas_atmphys_driver_cloudiness.F:202-232), the albedos
    // (mpas_atmphys_landuse.F:273-283, mpas_atmphys_lsm_noahinit.F:146) and YSU's top-down mixing
    // (mpas_atmphys_driver_pbl.F:381-393). Two to five of them together have no run that verifies them
    const int n_off = int(f1) + int(f2) + int(f3) + int(f4) + int(f5) + int(!cp && f6);
    if (off && n_off != 1 && !(f1 && f2 && f3 && f4 && f5 && f6))
      no(cp ? "a part of RGCPOFF's switches (the convection, the GWDO and the cloud fraction off, config_sfc_albedo and "
              "config_sfc_snowalbedo false are proven together with convection_permitting, or each one alone)"
            : "a part of RGOFF's switches (the convection, the GWDO and the cloud fraction off, config_sfc_albedo and "
              "config_sfc_snowalbedo false, config_ysu_pblmix true are proven together, or each one alone)");
    if (int(sst) + int(ov) + int(off) > 1) no("the overrides of RGSST, RGOV and RGOFF together");
  }
  // the incremental analysis update (core_atmosphere/atm_iau.hpp; RGIAU, mpas842-dbl-rgiau-001): proven on
  // mesoscale_reference with its own schemes and options only (its forecast and its restart run inside the window);
  // with convection_permitting, a single scheme change, an override set, config_microp_re or soundings no run
  // verifies it (the option's value and window: atm_iau.hpp check_iau_supported)
  if (c.config_IAU_option != "off") {
    const std::string w = " with config_IAU_option = '" + c.config_IAU_option + "'";
    if (cp) no("config_physics_suite = 'convection_permitting'" + w);
    if (nmp || kf || tdk || cft || sfc || tha) no("a single scheme change of mesoscale_reference" + w);
    if (cam) no("cam_lw / cam_sw" + w);  // RGCAM and RGIAU each alone
    if (c.config_oml1d) no("config_oml1d = true" + w);  // RGOML and RGIAU each alone
    overrides(w);
    if (c.config_microp_re) no("config_microp_re = true" + w);
    if (c.config_sounding_interval != "none") no("config_sounding_interval = '" + c.config_sounding_interval + "'" + w);
  }
  // the single-option cases of mesoscale_reference (RG24's set-up): the RRTMG cloud overlap and decorrelation length
  // (RL:850-861, RS:904-915; physics/module_ra_rrtmg.cpp mcica_subcol): 'none', 'random', 'maximum', 'exponential'
  // and 'exponential_random' (RGOVLN, RGOVLR, RGOVLM, RGOVLX: mpas842-dbl-rgovl-001; RGOVLE: mpas842-dbl-rgove-001),
  // config_radt_cld_dcorrlen = 'latitude_varying' with the two exponential overlaps (RGOVLEL, RGOVLXL:
  // mpas842-dbl-rgove-001; MPAS reads it only with them); config_microphysics_top = 15000 (RGMPT: mp_top_level below
  // the model top, IN:275-284, PI:936-1101); config_n_microp = 3 (RGNMIC: MPAS 8.4.2 reads the option nowhere,
  // n_microp is the scheme's, MG:686-694); config_greeness_update = '05:00:00' (RGGRN, with its restart from 15:10:
  // the alarm anchored at the clock's start, MG:231-236, 549-555; mpas842-dbl-rgmpg-001). Each value alone, on a cold
  // start (RGGRN's also on a restart), not with convection_permitting, another single change or option, an override
  // set, OML, IAU, config_microp_re or soundings. Other values (config_greeness_update = 'none' stops MPAS: its
  // interval string's seconds are read as an integer, mpas_timekeeping.F:1562) have no reference
  {
    const std::string& ovl = c.config_radt_cld_overlap;
    const bool o = ovl != "maximum_random", d = c.config_radt_cld_dcorrlen != "constant";
    const bool expo = ovl == "exponential" || ovl == "exponential_random";
    if (o && !expo && ovl != "none" && ovl != "random" && ovl != "maximum")
      no("config_radt_cld_overlap = '" + ovl + "'");
    if (d && (c.config_radt_cld_dcorrlen != "latitude_varying" || !expo))
      no("config_radt_cld_dcorrlen = '" + c.config_radt_cld_dcorrlen + "' with config_radt_cld_overlap = '" + ovl + "'");
    const bool mpt = c.config_microphysics_top != 45000., nmi = c.config_n_microp != 1;
    const bool grn = c.config_greeness_update != "24:00:00";
    if (mpt && c.config_microphysics_top != 15000.) no("config_microphysics_top /= 45000 or 15000");
    if (nmi && c.config_n_microp != 3) no("config_n_microp /= 1 or 3");
    if (grn && c.config_greeness_update != "05:00:00")
      no("config_greeness_update = '" + c.config_greeness_update + "'");
    if (int(o || d) + int(mpt) + int(nmi) + int(grn) > 1)
      no("two of the cloud overlap, config_microphysics_top, config_n_microp and config_greeness_update changes "
         "together");
    if (o || d || mpt || nmi || grn) {
      const std::string wo = o || d ? " with config_radt_cld_overlap = '" + ovl + "'"
                             : mpt  ? std::string(" with config_microphysics_top /= 45000")
                             : nmi  ? std::string(" with config_n_microp /= 1")
                                    : " with config_greeness_update = '" + c.config_greeness_update + "'";
      if (cp) no("config_physics_suite = 'convection_permitting'" + wo);
      if (nmp || kf || tdk || cft || sfc || tha) no("a single scheme change of mesoscale_reference" + wo);
      if (cam) no("cam_lw / cam_sw" + wo);
      if (c.config_oml1d) no("config_oml1d = true" + wo);
      if (c.config_IAU_option != "off") no("config_IAU_option = '" + c.config_IAU_option + "'" + wo);
      if (c.config_microp_re) no("config_microp_re = true" + wo);
      if (c.config_sounding_interval != "none") no("config_sounding_interval = '" + c.config_sounding_interval + "'" + wo);
      overrides(wo);
      if (c.config_do_restart && !grn) no("config_do_restart = true" + wo);
    }
  }
  // one scheme 'off' (RGX*, RGCPX*: a 6 h forecast each from the init file): not with any other scheme change, an
  // override set, config_microp_re, OML, the IAU, a single-option value, a config_mynn_* value, DA cycling or the
  // soundings, nor in a restart run (no run verifies those; several ranks and the limited-area mesh are refused by
  // check_physics_supported_on_ranks and check_lbc_physics_supported)
  if (n_x == 1) {
    const std::string w = x_lw   ? " with config_radt_lw_scheme = 'off'"
                          : x_mp ? " with config_microp_scheme = 'off'"
                                 : " with config_lsm_scheme = 'off'";
    if (c.config_do_restart) no("config_do_restart = true" + w);
    if (cu_other || cam || nmp || cft || sfc || tha || ysu_cp || mynn_mr || c.config_gwdo_scheme == "bl_ugwp_gwdo")
      no(std::string("another scheme change") + w);  // (the PBL / surface-layer pairs: RGCPYSU, RGCPYSO, RGMYNN)
    if (c.config_microp_re) no("config_microp_re = true" + w);
    overrides(w);
    if (c.config_oml1d) no(std::string("config_oml1d = true") + w);
    if (c.config_IAU_option != "off") no("config_IAU_option = '" + c.config_IAU_option + "'" + w);
    if (c.config_radt_cld_overlap != "maximum_random" || c.config_radt_cld_dcorrlen != "constant" ||
        c.config_microphysics_top != 45000. || c.config_n_microp != 1 || c.config_greeness_update != "24:00:00")
      no("a cloud overlap, config_microphysics_top, config_n_microp or config_greeness_update change" + w);
    if (const std::vector<std::string> v = mynn_changes(c); !v.empty()) no("the MYNN option " + v[0] + w);
    if (c.config_do_DAcycling) no("config_do_DAcycling = true" + w);
    if (c.config_sounding_interval != "none") no("config_sounding_interval = '" + c.config_sounding_interval + "'" + w);
  }
  // the soundings (mpas_soundings.F, RGSND: mpas842-dbl-rgsnd-001) on a cold start, with an interval of whole time
  // steps, so that the alarm rings exactly at the start and every interval after it (SD:130-132); a restart (the
  // alarm and the first soundings at the restart time) and an alarm that rings at the first step past its time have
  // no reference
  if (c.config_sounding_interval != "none") {
    const std::string what = "config_sounding_interval = '" + c.config_sounding_interval + "'";
    if (c.config_do_restart) no(what + " with config_do_restart = true");
    const long long s = interval_seconds(c.config_sounding_interval);
    if (!(c.config_dt > 0) || c.config_dt != std::floor(c.config_dt) ||
        s % static_cast<long long>(c.config_dt) != 0)
      no(what + " (not a whole number of time steps of config_dt)");
    check_soundings_configuration(c);
  }
  // options MPAS reads only for a scheme the run does not use (no reference runs them at another value there, though
  // MPAS ignores them): the config_mynn_* options without the MYNN PBL (read in driver_pbl's bl_mynn case only,
  // mpas_atmphys_driver_pbl.F:854-870), the config_noahmp_iopt_* options without Noah-MP (noahmp_read_namelist,
  // mpas_atmphys_lsm_noahmpinit.F:142-216, called from Noah-MP's init only, :62) and config_ysu_pblmix without YSU
  // (read in driver_pbl's bl_ysu case only, mpas_atmphys_driver_pbl.F:381-393; RGCPOFF's convection_permitting set
  // runs without it)
  if (c.config_pbl_scheme != "bl_mynn")
    if (const std::vector<std::string> v = mynn_changes(c); !v.empty())
      no(v[0] + " with config_pbl_scheme = '" + c.config_pbl_scheme + "'");
  if (c.config_lsm_scheme != "sf_noahmp" && !noahmp_iopt_defaults(c.noahmp))
    no("a config_noahmp_iopt_* value other than the Registry default with config_lsm_scheme = '" + c.config_lsm_scheme +
       "'");
  if (c.config_ysu_pblmix && c.config_pbl_scheme != "bl_ysu")
    no("config_ysu_pblmix = true with config_pbl_scheme = '" + c.config_pbl_scheme + "'");
}

void check_physics_supported_on_ranks(const PhysicsConfig& c, int nranks, bool lbcs, bool gpu) {
  if (nranks <= 1) return;
  const std::string where = " on " + std::to_string(nranks) + " ranks";
  auto no = [&](const std::string& what) { throw Error("physics: " + what + where + " has no verified port"); };
  // without the physics suite: MW, JW and SC (mpas842-dbl-{mw,jw,sc}p{2,4}-001) from their init files and MW's restart
  // from MPAS's N-rank checkpoint (mwp{2,4}). The LES models (SCLES, SCTKE: the tke scalar, its dissipation and the
  // LES fluxes, core_atmosphere/atm_dissipation_models.cpp) and SC's restart (Kessler's rainnc read from the
  // checkpoint, mpas_atm_core.F:565-597) have one-rank runs only
  if (c.config_les_model != "none") no("an LES model (config_les_model = '" + c.config_les_model + "')");
  if (c.config_physics_suite == "none") {
    if (c.config_do_restart && c.config_microp_scheme == "mp_kessler")
      no("config_do_restart = true with config_microp_scheme = 'mp_kessler'");
    // cppmpas_mpi_gpu: MW's, JW's and SC's runs from their init files only (tests/mpi_gpu.cmake; the restart from
    // MPAS's N-rank checkpoint runs on the CPU build alone, tests/mpi.cmake)
    if (gpu && c.config_do_restart)
      throw Error("physics: config_do_restart = true without the physics suite" + where +
                  " of the GPU build has no verified port");
    return;
  }
  // runs after check_physics_supported, which refuses every configuration that has no verified port on one rank; here
  // the scheme values whose N-rank runs are verified against MPAS's own 4-rank runs (rg_partition's sectors: ranks 0
  // and 1 own an odd number of cells, so every libmvec pair over its..ite ends in a scalar tail there):
  //   mesoscale_reference: RG (mpas842-dbl-rgp{2,4}-001, rgr24p{2,4}-001), RGKFP4, RGNMPP4, RGCFTP4, RGSFCP4, RGTDKP4,
  //     RGTHAP4 (the aerosols' minimum and maximum over the ranks, mpas_atmphys_init_microphysics.F:176-177, 207-208),
  //     RGCAMP4 (mxaerl the maximum over the ranks, mpas_atmphys_camrad_init.F:479-480), RGOMLP4, RGIAUP4, RGSNDP4,
  //     RGREP4, RGSSTP4 (the 'surface' stream read per block element), RGOVP4, RGOFFP4, RGLP4, RGLRP4
  //   convection_permitting: RGCPP4, RGCPRP4 (RGCP24 and its restart), RGCPREP4, RGCPRREP4, RGCPSSTP4, RGCPOVP4,
  //     RGCPOFFP4, RGCPSNDP4
  // each one with its steps, forecast and restart run (the soundings from an init file only, as on one rank). An
  // option that another check accepts on one rank and is not listed here needs its own N-rank run before it is
  // accepted on several ranks.
  const bool cp = c.config_physics_suite == "convection_permitting";
  if (c.config_physics_suite != "mesoscale_reference" && !cp)
    no("config_physics_suite = '" + c.config_physics_suite + "'");
  auto want = [&](const std::string& v, const char* name, std::initializer_list<const char*> values) {
    for (const char* x : values)
      if (v == x) return;
    no(std::string(name) + " = '" + v + "'");
  };
  if (cp) {
    want(c.config_microp_scheme, "config_microp_scheme", {"mp_thompson"});
    want(c.config_convection_scheme, "config_convection_scheme", {"cu_grell_freitas", "off"});
    want(c.config_pbl_scheme, "config_pbl_scheme", {"bl_mynn"});
    want(c.config_radt_cld_scheme, "config_radt_cld_scheme", {"cld_fraction", "cld_incidence"});
    want(c.config_sfclayer_scheme, "config_sfclayer_scheme", {"sf_mynn"});
    want(c.config_lsm_scheme, "config_lsm_scheme", {"sf_noah"});
  } else {
    want(c.config_microp_scheme, "config_microp_scheme", {"mp_wsm6", "mp_thompson_aerosols"});
    want(c.config_convection_scheme, "config_convection_scheme", {"cu_ntiedtke", "cu_kain_fritsch", "cu_tiedtke", "off"});
    want(c.config_pbl_scheme, "config_pbl_scheme", {"bl_ysu"});
    want(c.config_radt_cld_scheme, "config_radt_cld_scheme", {"cld_fraction", "cld_fraction_thompson", "cld_incidence"});
    want(c.config_sfclayer_scheme, "config_sfclayer_scheme", {"sf_monin_obukhov_rev", "sf_monin_obukhov"});
    want(c.config_lsm_scheme, "config_lsm_scheme", {"sf_noah", "sf_noahmp"});
  }
  want(c.config_gwdo_scheme, "config_gwdo_scheme", {"bl_ysu_gwdo", "off"});
  const bool cam = c.config_radt_lw_scheme == "cam_lw" && c.config_radt_sw_scheme == "cam_sw";
  // the CAM radiation with convection_permitting (RGCPCAM) has a one-rank run only (as the other single scheme changes
  // of convection_permitting, which the scheme values above refuse)
  if (cp && cam) no("config_radt_lw_scheme = 'cam_lw' with convection_permitting");
  if (!cam) {
    want(c.config_radt_lw_scheme, "config_radt_lw_scheme", {"rrtmg_lw"});
    want(c.config_radt_sw_scheme, "config_radt_sw_scheme", {"rrtmg_sw"});
  }
  // the parts of RGSST's surface updates (RGSU*, RGCPSU*): one-rank runs only (RGSSTP4 and RGCPSSTP4 run all three)
  if (const std::string su = surface_set(c); !su.empty() && su != "RGSST")
    no("the surface updates " + surface_changes(c) + " (" + (cp ? "RGCP" + su.substr(2) : su) + "'s part of RGSST's)");
  // the options check_physics_supported accepts on one rank and no N-rank run covers: the config_mynn_* sets (RGMYL ..
  // RGMYT; MYNN's column loops run over its..ite, but with options no N-rank run has verified them), the cloud
  // overlap and decorrelation length (RGOVL*), config_microphysics_top (RGMPT), config_n_microp (RGNMIC) and the
  // greenness cadence (RGGRN). (mp_thompson_aerosols with convection_permitting, RGCPTHA, is refused by the scheme
  // values above)
  if (const std::vector<std::string> v = mynn_changes(c); !v.empty()) no("the MYNN option " + v[0]);
  // RGOFF's switches one at a time (RGOS*, RGCPOS*): one-rank runs only (RGOFFP4 and RGCPOFFP4 run the whole set)
  {
    const int n_off = int(c.config_convection_scheme == "off") + int(c.config_gwdo_scheme == "off") +
                      int(c.config_radt_cld_scheme == "cld_incidence") + int(!c.config_sfc_albedo) +
                      int(!c.config_sfc_snowalbedo) + int(!cp && c.config_ysu_pblmix);
    if (n_off == 1) no("one of RGOFF's switches alone (the convection, the GWDO or the cloud fraction off, an albedo "
                       "switch false or config_ysu_pblmix true)");
  }
  if (c.config_radt_cld_overlap != "maximum_random")
    no("config_radt_cld_overlap = '" + c.config_radt_cld_overlap + "'");
  if (c.config_radt_cld_dcorrlen != "constant") no("config_radt_cld_dcorrlen = '" + c.config_radt_cld_dcorrlen + "'");
  if (c.config_microphysics_top != real(45000.0)) no("config_microphysics_top /= 45000");
  if (c.config_n_microp != 1) no("config_n_microp = " + std::to_string(c.config_n_microp));
  if (c.config_greeness_update != "24:00:00") no("config_greeness_update = '" + c.config_greeness_update + "'");
  // the parts of RGOV's cadences (RGCD*, RGCPCD*): one-rank runs only (RGOVP4 and RGCPOVP4 run the whole set)
  if (const std::string cad = cadence_set(c); !cad.empty() && cad != "RGOV")
    no("the physics cadences and bucket sizes " + cadence_changes(c) + " (" + cad + "'s part of RGOV's set)");
  // the config_noahmp_iopt_* options (Registry_noahmp.xml:52-166, every option of &physics_lsm_noahmp) other than the
  // Registry defaults: RGNMA ... RGNMH verify them on one rank only (RGNMPP4 runs Noah-MP with the defaults on 4 ranks;
  // soil 2 and 3 read soilcl1-4 / soilcomp, which no N-rank run reads). Refused whatever config_lsm_scheme says
  {
    const NoahmpIopt d{};
    const NoahmpIopt& o = c.noahmp;
    const struct {
      const char* name;
      int v, def;
    } opts[] = {{"dveg", o.dveg, d.dveg},       {"crs", o.crs, d.crs},       {"btr", o.btr, d.btr},
                {"runsrf", o.runsrf, d.runsrf}, {"runsub", o.runsub, d.runsub}, {"sfc", o.sfc, d.sfc},
                {"frz", o.frz, d.frz},          {"inf", o.inf, d.inf},       {"rad", o.rad, d.rad},
                {"alb", o.alb, d.alb},          {"snf", o.snf, d.snf},       {"tksno", o.tksno, d.tksno},
                {"tbot", o.tbot, d.tbot},       {"stc", o.stc, d.stc},       {"gla", o.gla, d.gla},
                {"rsf", o.rsf, d.rsf},          {"soil", o.soil, d.soil},    {"pedo", o.pedo, d.pedo},
                {"crop", o.crop, d.crop},       {"irr", o.irr, d.irr},       {"irrm", o.irrm, d.irrm},
                {"infdv", o.infdv, d.infdv},    {"tdrn", o.tdrn, d.tdrn}};
    for (const auto& x : opts)
      if (x.v != x.def) no(std::string("config_noahmp_iopt_") + x.name + " = " + std::to_string(x.v));
  }
  // config_urban_physics = true: RGURB (x1.40962's urban cells) has a one-rank run only (RGNMPP4 runs Noah-MP without
  // it)
  if (c.config_urban_physics) no("config_urban_physics = true");
  // the soundings: the one-rank check again with the rank count (RGSNDP4, RGCPSNDP4; not RGKFSND's Kain-Fritsch)
  if (c.config_sounding_interval != "none") check_soundings_configuration(c, nranks);
  // the limited-area runs on several ranks: RGL's and RGLR's mesoscale_reference with RG's options (an apply_lbcs
  // run with convection_permitting, a scheme change, an override set, config_microp_re, CAM or OML has no N-rank run)
  if (lbcs) {
    const std::string w = "config_apply_lbcs = true with ";
    if (cp) no(w + "convection_permitting");
    if (c.config_microp_scheme != "mp_wsm6" || c.config_convection_scheme != "cu_ntiedtke" ||
        c.config_gwdo_scheme != "bl_ysu_gwdo" || c.config_radt_cld_scheme != "cld_fraction" ||
        c.config_sfclayer_scheme != "sf_monin_obukhov_rev" || c.config_lsm_scheme != "sf_noah" || cam)
      no(w + "a scheme change");
    if (c.config_sst_update || c.config_sstdiurn_update || c.config_deepsoiltemp_update ||
        c.config_radtlw_interval != "00:30:00" || c.config_radtsw_interval != "00:30:00" ||
        c.config_bucket_update != "none" || c.config_conv_interval != "none" || c.config_pbl_interval != "none" ||
        !c.config_sfc_albedo || !c.config_sfc_snowalbedo || c.config_ysu_pblmix)
      no(w + "an override set");
    if (c.config_microp_re) no(w + "config_microp_re = true");
    if (c.config_oml1d) no(w + "config_oml1d = true");
  }
  // 2 ranks: MPAS's own runs on 2 ranks are MW's, JW's, SC's, RG's and RGR24's (mpas842-dbl-{mw,jw,sc,rg,rgr24}p2-001);
  // every other N-rank reference is on 4 ranks, and the partition decides each rank's its..ite (the scalar tails of
  // the libmvec pairs), the reductions' operands and the soundings' owner ranks. So on 2 ranks only RG's options
  // (RG24's 24 h forecast and RGR24's restart from its 12:10 checkpoint included)
  if (nranks == 2) {
    if (cp) no("config_physics_suite = 'convection_permitting'");
    check_suite_defaults(c, where, false);
    if (c.config_sounding_interval != "none") no("config_sounding_interval = '" + c.config_sounding_interval + "'");
    if (lbcs) no("config_apply_lbcs = true");
  }
  // cppmpas_mpi_gpu: only what tests/mpi_gpu.cmake runs on several ranks: RG's options from an init or a restart file
  // (RGP2/4's steps and forecast, RG24P2/4, RGR24P2/4) and RGCP's on 4 ranks from an init file (RGCPP4's steps and
  // forecast); the device halo packing and the reductions of every other configuration have no N-rank GPU run
  if (gpu) {
    const std::string g = where + " of the GPU build";
    auto no_gpu = [&](const std::string& what) { throw Error("physics: " + what + g + " has no verified port"); };
    if (cp && nranks != 4) no_gpu("config_physics_suite = 'convection_permitting'");
    if (cp && c.config_do_restart) no_gpu("config_do_restart = true with convection_permitting");
    check_suite_defaults(c, g, false);
    if (c.config_sounding_interval != "none") no_gpu("config_sounding_interval = '" + c.config_sounding_interval + "'");
    if (lbcs) no_gpu("config_apply_lbcs = true");
  }
}

void check_physics_on_mesh(const PhysicsConfig& c, bool variable_resolution, real min_dx) {
  auto no = [](const std::string& what) { throw Error("physics: " + what + " has no verified port"); };
  // dx_p = len_disp / meshDensity**0.25, whose scalar pow@plt / libmvec lane choice each driver's loop makes
  // (CV:718, CV:769, CV:840, PB:452, CL:124, the GWDO's and the surface layer's SL:425): on a mesh with meshDensity 1
  // everywhere both give 1, so only RGV48 / RGV48L (x5.30210, mesoscale_reference) have run the choice with
  // meshDensity /= 1: New Tiedtke's, YSU-GWDO's and the surface layer's site with the revised MM5 scheme. The other
  // sites, and the schemes whose columns read dx (Grell-Freitas's and MYNN's scale awareness, Kain-Fritsch, the
  // Thompson cloud fraction, UGWP, the MM5 and MYNN surface layers' subgrid wind), have no variable-resolution run
  // (the old Tiedtke scheme, the cloud incidence, the microphysics, the radiation and the land surface read no dx)
  if (variable_resolution) {
    const std::string w = " on a variable-resolution mesh (meshDensity other than 1)";
    if (c.config_physics_suite == "convection_permitting") no("config_physics_suite = 'convection_permitting'" + w);
    auto refuse = [&](const std::string& v, const char* name, std::initializer_list<const char*> values) {
      for (const char* x : values)
        if (v == x) no(std::string(name) + " = '" + v + "'" + w);
    };
    refuse(c.config_convection_scheme, "config_convection_scheme", {"cu_grell_freitas", "cu_kain_fritsch"});
    refuse(c.config_pbl_scheme, "config_pbl_scheme", {"bl_mynn"});
    refuse(c.config_sfclayer_scheme, "config_sfclayer_scheme", {"sf_mynn", "sf_monin_obukhov"});
    refuse(c.config_radt_cld_scheme, "config_radt_cld_scheme", {"cld_fraction_thompson"});
    refuse(c.config_gwdo_scheme, "config_gwdo_scheme", {"bl_ugwp_gwdo"});
    // RGOV's cadences and bucket sizes, whole or a part (cadence_set): every reference of them runs x1.10242
    if (const std::string cad = cadence_set(c); !cad.empty())
      no("the physics cadences and bucket sizes of " + cad + w + " (RGOV, RGCPOV, RGCD* and RGCPCD* run x1.10242)");
  }
  // UGWP's tapered drag for dx_p < 13 km (bl_ugwp_run, UG:286-297; mpas_atmphys_driver_ugwp.cpp refuses it in its
  // column loop): no UGWP reference has a cell that fine (RGUGWP and RGNGW run x1.10242, 240 km). UGWP is refused on a
  // variable-resolution mesh above, so dx_p is config_len_disp in every cell
  if (c.config_gwdo_scheme == "bl_ugwp_gwdo" && min_dx < 13000.0)
    no("config_gwdo_scheme = 'bl_ugwp_gwdo' with a cell whose dx (config_len_disp / meshDensity**0.25) is below 13 km "
       "(the tapered drag of bl_ugwp_run, UG:286-297)");
  // New Tiedtke's scale factor for dx < dxref = 15 km (MMM-physics cu_ntiedtke.F90:232-234: the log, the cube and
  // scale_fac**0.5, physics/cu_ntiedtke.hpp): no reference has a cell that fine (x5.30210's finest is 48 km). The
  // margin (1e-6: about 16 float steps at 15 km in the FP32 build, where 1e-9 was below one) keeps a cell within
  // rounding of 15 km out as well
  if (c.config_convection_scheme == "cu_ntiedtke" && min_dx < 15000.0 * (1.0 + 1.e-6))
    no("config_convection_scheme = 'cu_ntiedtke' with a cell whose dx (config_len_disp / meshDensity**0.25) is below "
       "15 km (the dxref branch of cu_ntiedtke.F90:232-234)");
  // the other schemes' fine-grid branches, which no reference reaches (its finest physics cell is 48 km): the
  // surface layers' subgrid wind vsgd = 0.32 * max(dx / 5000 - 1, 0)**0.33 (MM5, revised MM5 and MYNN surface layers;
  // physics/sf_sfclay.hpp, sf_sfclayrev.hpp, sf_mynn.hpp) is 0 from 5 km down; Grell-Freitas caps the plume's area
  // fraction frh = 3.14 * radius**2 / dx**2 at 0.7 below about 6.05 km (GF:752-768, physics/cu_gf.hpp); MYNN's
  // mass flux scales its pressure term by dxsa below 12 km (BS:5130) and caps the plume width at dx * 1.2 below 833 m
  // (BS:4963). The margins keep a dx within rounding of a threshold out as well
  if (c.config_sfclayer_scheme != "off" && min_dx <= 5000.0 * (1.0 + 1.e-6))
    no("config_sfclayer_scheme = '" + c.config_sfclayer_scheme + "' with a cell whose dx (config_len_disp / "
       "meshDensity**0.25) is 5 km or below (the subgrid wind's max(dx / 5000 - 1, 0))");
  if (c.config_convection_scheme == "cu_grell_freitas" && min_dx < 6100.0)
    no("config_convection_scheme = 'cu_grell_freitas' with a cell whose dx (config_len_disp / meshDensity**0.25) is "
       "below 6.1 km (the plume's area fraction cap, GF:752-768)");
  if (c.config_pbl_scheme == "bl_mynn" && min_dx < 12000.0 * (1.0 + 1.e-6))
    no("config_pbl_scheme = 'bl_mynn' with a cell whose dx (config_len_disp / meshDensity**0.25) is below 12 km (the "
       "scale-aware mass flux's dxsa, BS:5130)");
  // Kain-Fritsch's dx enters its trigger's vertical velocity and its mass (module_cu_kfeta.F:753, 834, 1660) without a
  // threshold, but not its closure time: TIMEC = DX / VCONV is cut to 1800 .. 3600 s (KF:1319-1322; VCONV the mean wind of
  // the LCL and of the level near half the surface pressure), and where DX / VCONV is shorter than TIMEC the feedback lasts
  // only that long (KF:2247). Its references (RGKF, RGCPKF and the others: 240 km) leave the 3600 s only above 66.7 m/s;
  // at 120 km 33 m/s are enough, at 48 km 13 m/s: values of TIMEC and a branch no run took. So nothing finer than 240 km
  // (a dx within rounding of it is 240 km)
  if (c.config_convection_scheme == "cu_kain_fritsch" && min_dx < 240000.0 * (1.0 - 1.e-6))
    no("config_convection_scheme = 'cu_kain_fritsch' with a cell whose dx (config_len_disp / meshDensity**0.25) is "
       "below 240 km (the closure time dx / wind, module_cu_kfeta.F:1319-1322)");
}

// The configurations the year-end references run (cppmpas-data ci/rgye, ci/rgsstye: RG's package from 2024-12-30
// across December 31 into January 1 2025, a restart run across the year end): mesoscale_reference (RGYE), with the
// CAM radiation (RGCAMYE) or with RGSST's surface updates (RGSSTYE), convection_permitting (RGCPYE) and with Noah-MP's
// Registry defaults (RGCPNMPYE), each with every other physics option at its default; RGOVLELYE (ci/rgovlelye: the
// 'exponential' overlap with the latitude-varying decorrelation length from 2025-01-01, January only). The case's
// name, or "" for any other configuration
// RGOV's eight options (config_radtlw_interval, config_radtsw_interval, config_bucket_update, config_conv_interval,
// config_pbl_interval, config_bucket_radt, config_bucket_rainc, config_bucket_rainnc), the intervals compared as the
// namelist spells them: RGOV / RGCPOV (mpas842-dbl-rgov-001, rgcpov-001) run all eight; RGCD* and RGCPCD*
// (cppmpas-data ci/rgcd: mpas842-dbl-rgcd{a,b,c,d}-001, rgcpcd{a,b,c,d}-001) run one part of them at RGOV's values,
// the others at the Registry defaults, each with steps 0-10, the 24 h forecast and the restart run from 12:00. Not
// RGCDSW (config_radtsw_interval '00:20:00' alone): MPAS 8.4.2 itself stops with a segmentation fault at the first
// step where the LW alarm rings and the SW alarm does not (00:36 with dt 720 s; cppmpas-data runs 50496441327,
// 50505902633): rrtmg_lwrad gets xlat = xlat_p (mpas_atmphys_driver_radiation_lw.F:871), which for rrtmg only
// allocate_radiation_sw allocates (mpas_atmphys_driver_radiation_sw.F:125, called only when l_radtsw,
// mpas_atmphys_driver.F:226-235), and deallocate_radiation_sw frees after every step (:264). So every LW step must be
// an SW step, as in RGOV (LW 1 h, SW 20 min) and RGCDLW (LW 1 h, SW 30 min). Not RGCDBK / RGCPCDBK either
// (config_bucket_update '00:50:00' with the Registry bucket sizes): no bucket reaches its size in their runs (rainc and
// rainnc below 100 mm, the radiation sums below 1.0e9), so the same run without the bucket alarm writes the same files
// (mutant 1505 of tests/mutation_check.py survived both suites' 24 h forecasts, runs 50691029696): the alarm is not
// verified with these sizes. RGCDBS and RGOV verify it with RGOV's sizes
std::string cadence_set(const PhysicsConfig& c) {
  static const struct {
    const char* name;
    const char *lw, *sw, *bucket, *conv, *pbl;
    double radt, rainc, rainnc;
  } sets[] = {
      {"", "00:30:00", "00:30:00", "none", "none", "none", 1.0e9, 100.0, 100.0},
      {"RGOV", "01:00:00", "00:20:00", "00:50:00", "00:30:00", "00:24:00", 5.0e6, 2.0, 2.0},
      {"RGCDLW", "01:00:00", "00:30:00", "none", "none", "none", 1.0e9, 100.0, 100.0},
      {"RGCDRAD", "01:00:00", "00:20:00", "none", "none", "none", 1.0e9, 100.0, 100.0},
      {"RGCDCU", "00:30:00", "00:30:00", "none", "00:30:00", "none", 1.0e9, 100.0, 100.0},
      {"RGCDPBL", "00:30:00", "00:30:00", "none", "none", "00:24:00", 1.0e9, 100.0, 100.0},
      {"RGCDBS", "00:30:00", "00:30:00", "00:50:00", "none", "none", 5.0e6, 2.0, 2.0},
  };
  for (const auto& s : sets)
    if (c.config_radtlw_interval == s.lw && c.config_radtsw_interval == s.sw && c.config_bucket_update == s.bucket &&
        c.config_conv_interval == s.conv && c.config_pbl_interval == s.pbl && c.config_bucket_radt == s.radt &&
        c.config_bucket_rainc == s.rainc && c.config_bucket_rainnc == s.rainnc)
      return s.name;
  return "?";
}

std::string cadence_changes(const PhysicsConfig& c) {
  std::string out;
  auto add = [&](const std::string& x) { out += (out.empty() ? "" : ", ") + x; };
  auto num = [](double v) {
    std::ostringstream o;
    o << v;
    return o.str();
  };
  if (c.config_radtlw_interval != "00:30:00") add("config_radtlw_interval = '" + c.config_radtlw_interval + "'");
  if (c.config_radtsw_interval != "00:30:00") add("config_radtsw_interval = '" + c.config_radtsw_interval + "'");
  if (c.config_bucket_update != "none") add("config_bucket_update = '" + c.config_bucket_update + "'");
  if (c.config_conv_interval != "none") add("config_conv_interval = '" + c.config_conv_interval + "'");
  if (c.config_pbl_interval != "none") add("config_pbl_interval = '" + c.config_pbl_interval + "'");
  if (c.config_bucket_radt != 1.0e9) add("config_bucket_radt = " + num(c.config_bucket_radt));
  if (c.config_bucket_rainc != 100.0) add("config_bucket_rainc = " + num(c.config_bucket_rainc));
  if (c.config_bucket_rainnc != 100.0) add("config_bucket_rainnc = " + num(c.config_bucket_rainnc));
  return out;
}

std::string year_end_set(const PhysicsConfig& c) {
  const bool mr = c.config_physics_suite == "mesoscale_reference", cp = c.config_physics_suite == "convection_permitting";
  if (!mr && !cp) return "";
  const bool rrtmg = c.config_radt_lw_scheme == "rrtmg_lw" && c.config_radt_sw_scheme == "rrtmg_sw";
  const bool cam = c.config_radt_lw_scheme == "cam_lw" && c.config_radt_sw_scheme == "cam_sw";
  const bool noah = c.config_lsm_scheme == "sf_noah";
  const bool nmp = c.config_lsm_scheme == "sf_noahmp" && noahmp_iopt_defaults(c.noahmp) && !c.config_urban_physics;
  const bool s1 = c.config_sst_update, s2 = c.config_sstdiurn_update, s3 = c.config_deepsoiltemp_update;
  const bool sst = s1 && s2 && s3, nosst = !s1 && !s2 && !s3;
  const bool schemes = mr ? c.config_microp_scheme == "mp_wsm6" && c.config_convection_scheme == "cu_ntiedtke" &&
                                c.config_pbl_scheme == "bl_ysu" && c.config_sfclayer_scheme == "sf_monin_obukhov_rev"
                          : c.config_microp_scheme == "mp_thompson" && c.config_convection_scheme == "cu_grell_freitas" &&
                                c.config_pbl_scheme == "bl_mynn" && c.config_sfclayer_scheme == "sf_mynn";
  const bool options =
      schemes && c.config_gwdo_scheme == "bl_ysu_gwdo" && c.config_radt_cld_scheme == "cld_fraction" &&
      !c.config_ngw_scheme && !c.config_ugwp_diags && !c.config_oml1d && !c.config_microp_re && c.config_o3climatology &&
      c.config_frac_seaice && c.config_sfc_albedo && c.config_sfc_snowalbedo && !c.config_ysu_pblmix &&
      c.config_IAU_option == "off" && c.config_sounding_interval == "none" && !c.config_do_DAcycling &&
      c.config_conv_interval == "none" && c.config_pbl_interval == "none" && c.config_bucket_update == "none" &&
      c.config_radtlw_interval == "00:30:00" && c.config_radtsw_interval == "00:30:00" &&
      c.config_bucket_radt == 1.0e9 && c.config_bucket_rainc == 100.0 && c.config_bucket_rainnc == 100.0 &&
      c.config_microphysics_top == 45000. && c.config_n_microp == 1 && c.config_greeness_update == "24:00:00" &&
      c.config_camrad_abs_update == "06:00:00" && c.config_gfconv_closure_deep == 0 &&
      c.config_gfconv_closure_shallow == 8 && mynn_changes(c).empty() && !c.config_mynn_tkeadvect;
  if (!options) return "";
  const bool ovl = c.config_radt_cld_overlap != "maximum_random" || c.config_radt_cld_dcorrlen != "constant";
  if (ovl) {  // RGOVLELYE: the exponential overlap with the latitude-varying length, a cold start on January 1
    const bool el = c.config_radt_cld_overlap == "exponential" && c.config_radt_cld_dcorrlen == "latitude_varying";
    return el && mr && rrtmg && noah && nosst ? "RGOVLELYE" : "";
  }
  if (mr && rrtmg && noah && nosst) return "RGYE";
  if (mr && cam && noah && nosst) return "RGCAMYE";
  if (mr && rrtmg && noah && sst) return "RGSSTYE";
  if (cp && rrtmg && noah && nosst) return "RGCPYE";
  if (cp && rrtmg && nmp && nosst) return "RGCPNMPYE";
  return "";
}

}  // namespace cppmpas::phys
