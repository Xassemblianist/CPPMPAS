// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's CAM radiation drivers (config_radt_lw_scheme = 'cam_lw', config_radt_sw_scheme = 'cam_sw'),
// statement by statement, on the MPAS pools and mpas_atmphys_vars (one rank, one thread: its..ite = 1..nCellsSolve):
//  * physics/mpas_atmphys_camrad_init.F (CI): camradinit (CI:70-153) with radini, radaeini, esinti, oznini (CI:739-878,
//    the ozone of the pools pin / ozmixm, pin in Pa) and aerosol_init (CI:393-554: m_hybi, m_ps, the aerosols of the
//    state, mxaerl from pressure_base) with aer_optics_initialize; physics_init calls it once (IN:428-449);
//  * physics/mpas_atmphys_driver_radiation_lw.F (RL): the cam_lw parts of allocate_radiation_lw (RL:161-205),
//    radiation_lw_from_MPAS (RL:516-605), driver_radiation_lw (RL:888-950) and radiation_lw_to_MPAS (RL:613-650);
//  * physics/mpas_atmphys_driver_radiation_sw.F (RS): the same for cam_sw (RS:180-230, 622-711, 947-996, 714-794);
//  * physics_wrf/module_ra_cam.F (RC): camrad (RC:197-787) over the columns (physics/cam/cam_column.hpp);
//  * physics/mpas_atmphys_manager.F (MG): the CAM alarm (MG:567-574) and doabsems (MG:318-328, MG:713-728).
// abstot / absnxt / emstot: camrad's module arrays abstot_p / absnxt_p / emstot_p, kept between the radiation calls,
// zeroed by a call with xtime_s < 1e-12 (RL:545-570, RS:651-674): the first of a run and, as xtime_s is the seconds
// since the start modulo one day (mpas_atm_core.F:1027-1029), each one a whole number of days after it (RGCAMYE's
// 49 h forecast makes those calls at 24:00 and 48:00, where the 06:00:00 CAM alarm sets doabsems and the arrays are
// recomputed on that step; cppmpas run refuses CAM past one day with a config_dt that is not whole minutes). MPAS's
// registry fields of the same names
// are not in the restart stream and radiation_camlw_to_MPAS (RL:721-765) is never called: a restart run starts them
// from zero again (and its CAM alarm, anchored at the restart time, rings at its first step).
// The CUDA build runs camrad's columns as a kernel, one thread per column (mpas_atmphys_radiation_cam.cpp
// CamColumnKernel): the tables in managed memory (dev_tables, store), abstot / absnxt / emstot managed arrays.
#include <string>
#include <vector>

#include "core/field.hpp"
#include "core/precision.hpp"
#include "physics/cam/cam_tables.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/mpas_atmphys_radiation.hpp"

namespace cppmpas::phys {

struct CamRad {
  cam::CamTables tables;                  // camradinit's (host)
  cam::CamTableStore store;               // the large tables tables / dev_tables point into
  FStorage<cam::CamTables> dev_tables;    // one copy of tables for the column kernel (managed in the CUDA build)
  int cam_abs_dim1 = 0, cam_abs_dim2 = 0;  // MG:720-721
  int num_aerosols = 0, num_aerlevels = 0;  // MG:730-731
  bool doabsems = false;                    // MG:719, MG:323-327
  // abstot_p (pverp, pverp), absnxt_p (pver, cam_abs_dim1), emstot_p (pverp) of every column 1..nCellsSolve
  // (managed memory in the CUDA build: the column kernel reads and writes them, the host reads abstot(1,1) of the
  // first column, RC:436-446)
  FStorage<double> abstot, absnxt, emstot;
  // FP32: camrad's r8 copies pin(k) = pin0(k), m_hybi(k) = m_hybi0(k) of the REAL pool arrays (RC:429-435), read by
  // the column kernel (managed memory in the CUDA build: a std::vector's host block made every FP32 CAM run on the
  // GPU fault in radozn's first pin read)
  FStorage<double> pin8, hybi8;
};

// The CAM views of the pools (besides RadiationPools)
struct CamPools {
  std::vector<FView<real>> aerosols;  // the state's aerosols var_array, index 1..num_aerosols: (nAerLevels, nCells)
  FView<real> m_hybi, m_ps;           // diag_physics
  FView<const real> pressure_base;    // diag (aerosol_init's mxaerl)
};

// camradinit (CI:70-153): the tables from dir (CAM_ABS_DATA.DBL, CAM_AEROPT_DATA.DBL, OZONE_*.TBL), the pools' pin /
// ozmixm (oznini) and aerosols / m_hybi / m_ps on cells 1..nCells, mxaerl over 1..nCellsSolve
void camradinit(const std::string& dir, RadiationPools& m, CamPools& cp, CamRad& cam, int nCells, int nCellsSolve,
                int nVertLevels, int camdim1, std::vector<std::string>& log);

// driver_radiation_sw (cam_sw) and driver_radiation_lw (cam_lw): camrad with dosw / dolw on its..ite. flags: f_qc,
// f_qr, f_qi, f_qs of mpas_atmphys_vars (IN:484-545)
struct CamFlags {
  bool f_qc = false, f_qr = false, f_qi = false, f_qs = false;
  real dt_dyn = 0;
};
void driver_radiation_sw_cam(real xtime_s, RadiationPools& m, CamPools& cp, const PhysicsVars& v, RadiationVars& r,
                             CamRad& cam, const CamFlags& f, int its, int ite);
void driver_radiation_lw_cam(real xtime_s, RadiationPools& m, CamPools& cp, const PhysicsVars& v, RadiationVars& r,
                             CamRad& cam, const CamFlags& f, int its, int ite);

}  // namespace cppmpas::phys
