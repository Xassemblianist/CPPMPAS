// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's physics configuration: the namelist options of the &physics record the physics reads
// (Registry.xml:2200-2380), physics_namelist_check (physics/mpas_atmphys_control.F:92-332: the schemes of
// config_physics_suite, the checks, moist_physics), the physics packages (physics/mpas_atmphys_packages.F:84-176, and
// the 'sfclayer' package of Registry.xml:488-490) and the refusal of every configuration whose path is not ported.
#include <string>
#include <vector>

#include "core/namelist.hpp"
#include "core/precision.hpp"
#include "io/registry_pools.hpp"

namespace cppmpas::phys {

// &physics_lsm_noahmp: the 23 config_noahmp_iopt_* options (Registry_noahmp.xml:52-165, their Registry defaults),
// as noahmp_read_namelist reads them into mpas_noahmp (mpas_atmphys_lsm_noahmpinit.F:144-206)
struct NoahmpIopt {
  int dveg = 4, crs = 1, btr = 1, runsrf = 3, runsub = 3, sfc = 1, frz = 1, inf = 1, rad = 3, alb = 1, snf = 1,
      tksno = 1, tbot = 2, stc = 1, gla = 1, rsf = 4, soil = 1, pedo = 1, crop = 0, irr = 0, irrm = 0, infdv = 1,
      tdrn = 0;
};

struct PhysicsConfig {
  // &nhyd_model / &restart / &decomposition values the physics reads
  real config_dt = 0, config_len_disp = 0;
  bool config_do_restart = false;
  std::string config_start_time;
  std::string config_les_model;
  // &physics
  std::string input_soil_data;
  int input_soil_temperature_lag = 0, num_soil_layers = 0, months = 0, noznlev = 0, naerlev = 0, camdim1 = 0;
  bool config_frac_seaice = true, config_sfc_albedo = true, config_sfc_snowalbedo = true;
  bool config_sst_update = false, config_sstdiurn_update = false, config_deepsoiltemp_update = false;
  bool config_o3climatology = true, config_microp_re = false, config_ysu_pblmix = false, config_urban_physics = false;
  int config_n_microp = 1;
  real config_microphysics_top = 45000.0;
  std::string config_radtlw_interval, config_radtsw_interval, config_conv_interval, config_pbl_interval;
  std::string config_camrad_abs_update, config_bucket_update;
  std::string config_greeness_update = "24:00:00";  // Registry.xml:2341 (check_physics_supported)
  std::string config_physics_suite, config_microp_scheme, config_convection_scheme, config_lsm_scheme,
      config_pbl_scheme, config_gwdo_scheme, config_radt_cld_scheme, config_radt_lw_scheme, config_radt_sw_scheme,
      config_sfclayer_scheme;
  // Registry.xml:2416-2423 (the values a run may take: check_physics_supported)
  std::string config_radt_cld_overlap = "maximum_random", config_radt_cld_dcorrlen = "constant";
  bool config_ngw_scheme = false, config_ugwp_diags = false, config_oml1d = false;
  // the 1-d ocean mixed layer's options (Registry.xml:2538-2551; their defaults)
  real config_oml_hml0 = 30.0, config_oml_gamma = 0.14, config_oml_relaxation_time = 864000.;
  real config_knob_ugwp_tauamp = 0.13e-3;  // Registry.xml:2386-2389
  // the Registry defaults (Registry.xml:2518-2531; read_physics_config sets the namelist's values)
  real config_bucket_radt = 1.0e9, config_bucket_rainc = 100.0, config_bucket_rainnc = 100.0;
  std::string config_sounding_interval;
  std::string config_IAU_option = "off";  // Registry.xml:424 (the IAU's checks: check_physics_supported)
  // &physics: the Grell-Freitas closures and the MYNN options (Registry.xml:2424-2517), &restart config_do_DAcycling
  int config_gfconv_closure_deep = 0, config_gfconv_closure_shallow = 8;
  bool config_mynn_tkeadvect = false, config_do_DAcycling = false;
  int config_mynn_tkebudget = 0, config_mynn_cloudpdf = 2, config_mynn_mixlength = 2, config_mynn_stfunc = 1,
      config_mynn_topdown = 0, config_mynn_scaleaware = 1, config_mynn_dheat_opt = 1, config_mynn_edmf = 1,
      config_mynn_edmf_dd = 0, config_mynn_edmf_mom = 0, config_mynn_edmf_tke = 0, config_mynn_edmf_output = 0,
      config_mynn_mixscalars = 1, config_mynn_mixclouds = 1, config_mynn_mixqt = 0;
  real config_mynn_closure = 2.5;
  NoahmpIopt noahmp;  // read only with config_lsm_scheme = 'sf_noahmp' (mpas_atmphys_lsm_noahmpinit.F:52)
  // set by physics_namelist_check; the namelist's config_sfclayer_scheme before it (the 'sfclayer' package)
  bool moist_physics = false;
  std::string config_sfclayer_scheme_namelist;
};

// The options above from namelist.atmosphere (effective_namelist: every value already checked against the verified
// references), config_len_disp as atm_core_init left it, then physics_namelist_check. log: MPAS's log lines.
PhysicsConfig read_physics_config(const std::string& namelist_path, const InitConfig& init_cfg,
                                  std::vector<std::string>& log);
// mpas_atmphys_control.F:92-332
void physics_namelist_check(PhysicsConfig& c, std::vector<std::string>& log);
// mpas_atm_core_interface.F:atm_setup_packages for the physics and the packages of the run
ActivePackages physics_packages(const PhysicsConfig& c);
// Refuses (Error naming the option) every physics configuration whose path is not ported and verified: CPPMPAS
// runs config_physics_suite = 'none' (no physics driver), 'mesoscale_reference' with RG's options and
// 'convection_permitting' with RGCP's (the suite's schemes, the Registry's Grell-Freitas closures and MYNN options).
// mesoscale_reference also with the convection, the GWDO or the cloud fraction 'off' (RGOFF), the background and
// snow albedo switches false (RGOFF), and the convection and PBL intervals and the bucket rollover (RGOV).
// convection_permitting also with one scheme change alone (RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM, RGCPTHA).
// The PBL / surface-layer pairs no suite runs, each alone: convection_permitting with bl_ysu and sf_monin_obukhov_rev
// (RGCPYSU) or sf_monin_obukhov (RGCPYSO), mesoscale_reference with bl_mynn (RGMYNN, the surface layer sf_mynn).
void check_physics_supported(const PhysicsConfig& c);
// On several MPI ranks (nranks > 1): only the configurations whose N-rank runs are verified against MPAS's own runs on
// as many ranks (docs/REFERENCES.md, the *p2 / *p4 references): mesoscale_reference with RG's options, each of its
// single scheme changes (RGKF, RGNMP, RGCFT, RGSFC, RGTDK, RGTHA), CAM, OML, IAU, the soundings, config_microp_re and
// the override sets of RGSST, RGOV and RGOFF; convection_permitting with RGCP's options, config_microp_re, the three
// sets and the soundings; each from an init file and (but the soundings) from a restart file. lbcs
// (config_apply_lbcs = true): the limited-area runs, verified with RG's own options only (RGLP4, RGLRP4). Refused on
// several ranks although accepted on one: the config_mynn_* options, the cloud overlap and decorrelation length,
// config_microphysics_top, config_n_microp, the greenness cadence, the config_noahmp_iopt_* options other than the
// Registry defaults (RGNMA ... RGNMH) and RGKFSND's soundings (no N-rank run); without the physics suite an
// LES model and the restart with Kessler (SC's). On 2 ranks (the *p2 references: MW, JW, SC, RG and RGR24) the
// physics suite only with RG's options (mesoscale_reference, its own schemes, every other option at its Registry
// default, no soundings, no limited area), from an init or a restart file. gpu (cppmpas_mpi_gpu, tests/mpi_gpu.cmake):
// only the runs its tests make: without the physics suite MW, JW and SC from an init file (no restart); RG's options
// from an init or a restart file (RGP2/4, RG24P2/4, RGR24P2/4); RGCP's options on 4 ranks from an init file (RGCPP4).
// The driver (tools/cppmpas.cpp) refuses any rank count but 2 and 4 before.
void check_physics_supported_on_ranks(const PhysicsConfig& c, int nranks, bool lbcs = false, bool gpu = false);
// The mesh's part (tools/cppmpas.cpp, after atm_core_init: config_len_disp as it leaves it): on a variable-resolution
// mesh (some meshDensity other than 1) only the schemes whose dx sites RGV48 / RGV48L run (mesoscale_reference with
// New Tiedtke, YSU, YSU-GWDO, the revised MM5 surface layer, cld_fraction; each also 'off'); and New Tiedtke only when
// every cell's dx = config_len_disp / meshDensity**0.25 is at least 15 km (min_dx: the smallest).
void check_physics_on_mesh(const PhysicsConfig& c, bool variable_resolution, real min_dx);
// The drivers' refusals of a column length (nVertLevels outside a scheme's bounds), of more than 64 ozone levels with
// RRTMG's ozone climatology and of an unordered OZONE_PLEV.TBL (pin, nOznLevels values; nullptr: not read), and the
// GPU build's convective diagnostics past 255 levels: asked before a run starts (mpas_atmphys_levels.cpp)
void check_physics_levels(const PhysicsConfig& c, int nVertLevels, int nOznLevels, const real* pin, bool gpu);
// The column heights where the drivers read outside their arrays in MPAS (refused before the run): max_bottom_dz, the
// largest lowest-layer thickness zgrid(2) - zgrid(1), and min_h_ktem2, the smallest height of interface
// nVertLevels - 2 above the ground, over every rank's owned cells
void check_physics_column_heights(const PhysicsConfig& c, double max_bottom_dz, double min_h_ktem2);
// RRTMG LW's per-column layer count (module_ra_rrtmg.cpp lw_nlayers: kte + max(nint(p8w_top / 400), 1) <= 128):
// refused before the run when the initial state's top interface pressure (MPAS_to_physics, PI:494-506) gives a column
// more than 128 layers: the first radiation call would stop (MPAS allocates the column, the port's arrays hold 128)
void check_rrtmg_lw_layers(const PhysicsConfig& c, int max_lw_layers);
// The CAM radiation's co2 table (1869 .. 2101, the year and the next): a run in another year is refused before it
// starts. A later year of a run leaves 1869 .. 2100 only through 2100, refused by tools/cppmpas.cpp's century rule
void check_cam_co2_year(const PhysicsConfig& c, int year);
// RGSST's surface updates (config_sst_update, config_sstdiurn_update, config_deepsoiltemp_update): "" when all three
// are false, "RGSST" for all three, the RGSU* case whose part of them is on (RGSUS, RGSUD, RGSUT, RGSUSD, RGSUST,
// RGSUDT; RGCPSU* with convection_permitting), or "?" for a combination no reference runs
std::string surface_set(const PhysicsConfig& c);
// The surface updates that are on, as "config_sst_update = true, ..." for the refusals
std::string surface_changes(const PhysicsConfig& c);
// The config_noahmp_iopt_* values of a Noah-MP run that have no verified port (why), or ""
std::string noahmp_options_refused(const NoahmpIopt& o);
// With config_sounding_interval set (check_physics_supported calls it): refuses every configuration but those of the
// sounding references RGSND, RGKFSND (mesoscale_reference, its own schemes or cu_kain_fritsch) and RGCPSND
// (convection_permitting), the suite's schemes and every other physics option at its Registry default. On several
// ranks (check_physics_supported_on_ranks calls it with nranks > 1) only RGSND and RGCPSND (their 4-rank references).
void check_soundings_configuration(const PhysicsConfig& c, int nranks = 1);
// true when every config_noahmp_iopt_* option has its Registry default
bool noahmp_iopt_defaults(const NoahmpIopt& o);
// RGOV's physics cadences and bucket sizes: "" at the Registry defaults, "RGOV" for its whole set, the RGCD* case
// whose part of the set they are at RGOV's values, or "?" for any other value or combination (no verified run)
std::string cadence_set(const PhysicsConfig& c);
// RGOV's options off their Registry defaults, as "name = value, ..." for the refusals
std::string cadence_changes(const PhysicsConfig& c);
// The year-end reference whose physics configuration c is (RGYE, RGCAMYE, RGSSTYE, RGCPYE, RGCPNMPYE, RGOVLELYE), or "" (the
// run refuses the other configurations on dates the year-end references cover: tools/cppmpas.cpp)
std::string year_end_set(const PhysicsConfig& c);

}  // namespace cppmpas::phys
