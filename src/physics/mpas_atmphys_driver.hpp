// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's physics in the model run, statement by statement:
//  * mpas_atm_core.F:565-597 (atm_core_init: physics_tables_init, physics_registry_init, physics_run_init,
//    physics_init) and :1031-1037 (atm_do_timestep: physics_timetracker, physics_driver);
//  * physics/mpas_atmphys_control.F:335-390 (physics_registry_init);
//  * physics/mpas_atmphys_manager.F (MG): physics_run_init (MG:378-766) with the clock alarms of the radiation, the
//    greenness update, the SST update and the physics diagnostics, and physics_timetracker (MG:137-375) with the
//    SST, skin-SST and deep-soil updates (physics/mpas_atmphys_update_surface.hpp);
//  * physics/mpas_atmphys_init.F (IN): physics_init (IN:83-481), init_dirs_forphys (IN:556-580), r3_normalize
//    (IN:583-596), init_physics_flags (IN:484-545);
//  * physics/mpas_atmphys_driver.F (DR): physics_driver (DR:91-399);
//  * the coupling of mpas_atm_time_integration.F (TI): physics_get_tend at TI:2141-2151, the dynamics tendencies of
//    the convection (TI:2758-2788) and the microphysics at TI:2806-2817 (driver_microphysics, DRV:317-500).
// One rank, one block, one thread: its..ite = 1..nCellsSolve, the halo exchanges are no-ops.
//
// Ported for config_physics_suite = 'mesoscale_reference' with RG's options (physics/mpas_atmphys_control.hpp
// check_physics_supported): WSM6, New Tiedtke, YSU with GWDO, the revised MM5 surface layer, Noah with the sea-ice
// driver and the surface diagnostics, RRTMG LW and SW with 'cld_fraction' and the ozone climatology. In the step
// before a diagnostics alarm (l_diags) the WSM6 driver computes the radar reflectivity and relhum (DRV:467-482).
// And for 'convection_permitting' with RGCP's options: Thompson (n_microp sub-steps of driver_microphysics, its
// tables read by thompson_init from the run directory's MP_THOMPSON_*_DATA.DBL, nt_c / mu_c from
// init_thompson_clouddroplets_forMPAS), Grell-Freitas, MYNN PBL (init_pbl: bl_mynn_init) with YSU's GWDO, the MYNN
// surface layer feeding Noah, and the same radiation, cloud fraction and surface diagnostics.
// mesoscale_reference also with its convection, GWDO or cloud fraction 'off' (cld_incidence), the convection alarm
// (config_conv_interval: l_conv, n_cu), dt_pbl from config_pbl_interval, and the bucket alarms with the rollover of
// rainc, rainnc and the radiation accumulators (config_bucket_update; mpas_atmphys_update.F).
#include <functional>
#include <string>
#include <vector>

#include "core/mesh.hpp"
#include "io/registry_pools.hpp"
#include "physics/mpas_atmphys_control.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/mpas_atmphys_radiation.hpp"
#include "physics/mpas_atmphys_sfclayer.hpp"
#include "physics/bl_mynn_common.hpp"
#include "physics/cu_kf_tables.hpp"
#include "physics/mp_thompson_init.hpp"
#include "physics/ugwp_ngw.hpp"
#include "physics/mp_wsm6.hpp"
#include "physics/mp_wsm6_refl.hpp"
#include "physics/mpas_atmphys_driver_lsm_noahmp.hpp"
#include "physics/mpas_atmphys_radiation_cam.hpp"
#include "physics/sf_noah.hpp"

namespace cppmpas::phys {

// A recurring alarm of the MPAS clock (mpas_timekeeping.F mpas_add_clock_alarm / mpas_is_alarm_ringing /
// mpas_reset_clock_alarm), in whole seconds since the start time: it rings once the clock reaches its ring time and a
// reset moves the ring time past the clock by whole intervals.
struct ClockAlarm {
  bool defined = false;
  long long ring = 0, interval = 0;
  bool ringing(long long now) const { return defined && now >= ring; }
  void reset(long long now) {
    while (ring <= now) ring += interval;
  }
};

struct PhysicsRun {
  PhysicsConfig cfg;
  std::string table_dir;  // LANDUSE.TBL, VEGPARM.TBL, SOILPARM.TBL, GENPARM.TBL, OZONE_*.TBL
  std::string rrtmg_lw_tables, rrtmg_sw_tables;  // the RRTMG table images (physics/mpas_atmphys_radiation.hpp)
  // tables of the schemes
  sfclayrev::SFClayRevTables<real> sfclayrev_tables;
  sfclay::SFClayTables sfclay_tables;  // sf_monin_obukhov: sfclayinit's (physics/sf_sfclay.hpp)
  noah::NoahTables noah_tables;
  NoahmpIoState noahmp_io;  // sf_noahmp: mpas_noahmp (mpas_atmphys_vars) and NoahmpTable.TBL
  RrtmgTables rrtmg;
  wsm6::Wsm6Params<real> wsm6;
  wsm6::Wsm6Radar wsm6_radar;  // mp_wsm6_init's radar_init (MW6:174-184), for the l_diags reflectivity
  std::string thompson_dir;     // the run directory of MP_THOMPSON_{QRacrQG,QRacrQS,freezeH2O,QIautQS}_DATA.DBL
  // config_gwdo_scheme = 'bl_ugwp_gwdo': the files of the ugwp_oro_data_in and ugwp_ngw_in streams (set by the caller
  // from the streams file) and ugwpv1_ngw_init's module state (IN:454-472)
  std::string ugwp_oro_file, ugwp_ngw_file;
  ugwp_ngw::NgwState ngw;
  thompson::ThompsonTables thompson;  // thompson_init's (DRV:294-295)
  mynn::Const mynn_const{};           // bl_mynn_common after init_pbl (PB:744-747)
  KernelCopy<cu_kf::KFTables<real>> kf_tables;  // KF_LUTAB's (init_convection, CV:396), where kernels read them
  // mpas_atmphys_vars / mpas_atmphys_manager
  real dt_dyn = 0, dt_microp = 0, dt_cu = 0, dt_pbl = 0, xice_threshold = 0;
  int month = 0, day = 0;  // MG:205 (mpas_atmphys_manager month, day: driver_lsm_noahmp)
  int n_cu = 1, n_microp = 1, mp_top_level = 0, isurban = 0;
  // isice_lu(1) as physics_core_init leaves it (with a land surface scheme): read there, outside physics_driver's
  // AsyncRegion, where the host would read it while launches run (and, the first time, before its fill kernel ran)
  int isice = 0;
  int has_reqc = 0, has_reqi = 0, has_reqs = 0;
  // mp_thompson_aerosols on a cold start: the init's nwfa or nifa kept (init_thompson_aerosols_forMPAS, the same on
  // every rank); the run checks it against RGTHAG's configuration (tools/cppmpas.cpp)
  bool gocart_aerosols = false;
  bool l_radtlw = false, l_radtsw = false, l_conv = false, l_diags = false, l_acrain = false, l_acradt = false;
  bool f_qc = false, f_qr = false, f_qi = false, f_qs = false, f_qg = false;
  bool f_nc = false, f_ni = false, f_nifa = false, f_nwfa = false;  // IN:518-533 (f_qoz, f_nbca: false)
  int index_qv = 0, index_qc = 0, index_qr = 0, index_qi = 0, index_qs = 0, index_qg = 0;
  int index_ni = 0, index_nr = 0, index_nc = 0, index_nifa = 0, index_nwfa = 0;
  RadiationVars rad;
  CamRad cam;            // the CAM radiation's tables and module arrays (cam_lw / cam_sw)
  ClockAlarm cam_alarm;  // MG:567-574 (config_camrad_abs_update, from the start)
  ClockAlarm radtlw_alarm, radtsw_alarm, green_alarm, diag_alarm;
  ClockAlarm sfcbdy_alarm;  // MG:556-565 (config_sst_update)
  ClockAlarm conv_alarm, pbl_alarm;  // MG:515-546 (config_conv_interval, config_pbl_interval /= 'none')
  // MG:593-613 (config_bucket_update /= 'none'): first ringing one interval after the start; MPAS tests and resets
  // them with the interval argument dt (acrainTimeStep, acradtTimeStep: MG:337-357)
  ClockAlarm acrain_alarm, acradt_alarm;
  // the 'surface' input stream's input_interval (MPAS_STREAM_PROPERTY_RECORD_INTV, MG:558-559), set by the caller from
  // the streams file before physics_core_init when config_sst_update = true
  std::string surface_input_interval;
  std::string start_time;  // YYYY-MM-DD_hh:mm:ss of the clock's start
};

// The arrays of the dycore the physics reads or writes besides the pools (core_atmosphere/atm_dycore.hpp
// DycoreFields): they are MPAS's tend_physics / tend / diag fields of the same names.
struct DycorePhysicsArrays {
  FArray<real>* rthdynten = nullptr;  // tend_physics (written by atm_compute_dyn_tend, TI:6912)
  FArray<real>* tend_ru_physics = nullptr;
  FArray<real>* tend_rtheta_physics = nullptr;
  FArray<real>* tend_rho_physics = nullptr;
  FArray<real>* tend_scalars = nullptr;  // tend 'scalars_tend'
  FArray<real>* rt_diabatic_tend = nullptr;
};

// atm_core_init's physics (mpas_atm_core.F:565-597) for a cold start: mminlu, physics_registry_init (dzs),
// physics_run_init and physics_init. clock_now: the clock's current (= start) time stamp. log: MPAS's messages.
void physics_core_init(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p,
                       const std::string& clock_now, std::vector<std::string>& log);

// physics_timetracker (MG:137-375) at the clock time now_stamp, now_s seconds after the start; dt the time step.
void physics_timetracker(PhysicsRun& r, const Mesh& m, RegistryPools& p, const std::string& now_stamp,
                         long long now_s, real dt, std::vector<std::string>& log);

// physics_driver (DR:91-399) on time level 1 of the state.
void physics_driver(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p, int itimestep,
                    real xtime_s, const DycorePhysicsArrays& a);

// TI:2141-2151: physics_get_tend (TD:98-279) with rk_step = 1, dynamics_substep = 1; rho_zz2: rho_zz of time level 2
void physics_get_tend_for_dynamics(PhysicsRun& r, const Mesh& m, const State& s, Diag& d, RegistryPools& p,
                                   const FArray<real>& rho_zz2, const DycorePhysicsArrays& a);

// TI:2758-2788: rqvdynten and rthdynten for cu_ntiedtke and cu_grell_freitas from the scalars of both time levels and theta_m of level 2
void dynamics_tendencies_for_convection(PhysicsRun& r, const Mesh& m, const State& s, RegistryPools& p,
                                        const FArray<real>& scalars2, const FArray<real>& theta_m2, real dt,
                                        bool config_monotonic, const DycorePhysicsArrays& a);

// TI:2806-2817: driver_microphysics (DRV:317-500, mp_wsm6 or mp_thompson) on time level 2
void microphysics_for_dynamics(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p,
                               FArray<real>& theta_m2, FArray<real>& rho_zz2, FArray<real>& scalars2,
                               const FArray<real>& w2, int itimestep, const DycorePhysicsArrays& a);

// CT:459-533 (mpas_atm_core.F:1597-1603): YSU GWDO needs the subgrid orography fields
void physics_compatibility_check(const PhysicsConfig& c, const Mesh& m, RegistryPools& p);

}  // namespace cppmpas::phys
