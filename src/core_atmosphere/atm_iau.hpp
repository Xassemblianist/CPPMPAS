// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's incremental analysis update (IAU): src/core_atmosphere/dynamics/mpas_atm_iau.F (tag IAU below),
// called by atm_srk3 after physics_get_tend (mpas_atm_time_integration.F:2166-2174), with the 'iau' input stream that
// atm_core_init reads (mpas_atm_core.F:222-233; Registry.xml:423-431 the &IAU options, :478 the package, :1173-1183
// the stream, :3972-4009 the var_struct tend_iau).
//
// config_IAU_option /= 'off' activates the package 'iau' (mpas_atm_core_interface.F:145-155): the tend_iau fields are
// allocated and the 'iau' stream is read once, in atm_core_init, after the initial state (or the restart state), with
// whence MPAS_STREAM_NEAREST at the clock's current time, i.e. the start time (on a restart run the restart time, where
// the stream's one-time input alarm, set at the clock's start, rings again: mpas_stream_manager.F:6254-6268). With
// filename_interval 'none' the file name is the stream's template expanded at that time (mpas_stream_manager.F:
// 3688-3695). Every step, atm_add_tend_anal_incr adds wgt_iau times the increments to the physics tendencies of
// atm_srk3 (tend_ru_physics, tend_rtheta_physics, tend_rho_physics) and to tend's scalars_tend, where wgt_iau =
// 1 / config_IAU_window_length_s for the steps whose counter itimestep is at most nint(window / dt) and 0 after them
// (atm_iau_coef). itimestep is atm_core_run's step counter, which starts at 1 in every run, a restart run included
// (mpas_atm_core.F:753): a restart inside the window applies the increments for a whole window again.
//
// Verified (RGIAU, mpas842-dbl-rgiau-001): 'on' with the default window (21600 s) on RG's mesoscale_reference package,
// steps 1-10, the 12 h forecast and the restart run from 03:10, inside the window. Refused (check_iau_supported and
// the dycore's check): any other config_IAU_option value (MPAS accepts any string: a value other than 'off' and 'on'
// reads the file and adds nothing), another window, the physics suite 'none' or 'convection_permitting', a single
// scheme change or an override of mesoscale_reference, a limited-area mesh, soundings, and an increment file that is
// not exactly what RGIAU's is (one record; every field present, double precision).
#include <string>
#include <vector>

#include "core/mesh.hpp"
#include "io/registry_pools.hpp"

namespace cppmpas {

struct DycoreFields;

// The var_struct tend_iau (Registry.xml:3972-4009, time level 1) as read from the 'iau' stream.
struct IauFields {
  std::string option = "off";  // config_IAU_option (Registry.xml:424)
  double window = 21600.0;      // config_IAU_window_length_s (Registry.xml:428)
  FArray<real> u, rho, theta;   // u_amb (nVertLevels, nEdges+1), rho_amb and theta_amb (nVertLevels, nCells+1)
  // scalars_amb (nScalarsAmb, nVertLevels, nCells+1): the active constituents qv_amb ... qg_amb, all in the moist group
  FArray<real> scalars;
  std::vector<std::string> scalar_names;
};

// IAU:32-85 atm_iau_coef: 1 / time_window_sec for itimestep <= nint(time_window_sec / dt) with iau_opt 'on', else 0.
real atm_iau_coef(const std::string& iau_opt, real time_window_sec, int itimestep, real dt);

// IAU:151-284 atm_add_tend_anal_incr (one rank: nEdgesSolve = nEdges, nCellsSolve = nCells). time level 1 of the
// state (theta_m, scalars), rho_zz of time level 2 (f.rho_zz2), diag's rho_edge; adds to f.tend_ru_physics,
// f.tend_rtheta_physics, f.tend_rho_physics and f.tend_scalars (moist_start:moist_end).
void atm_add_tend_anal_incr(const IauFields& iau, const Mesh& m, const State& s, const Diag& d, DycoreFields& f,
                            int itimestep, real dt);

// The configurations whose IAU path is verified (see above); with option 'off' nothing is checked.
void check_iau_supported(const std::string& option, double window, const std::string& physics_suite,
                         bool apply_lbcs);

// The 'iau' stream of streams_path (its definition must be MPAS's immutable one: input, initial_only, filename_interval
// 'none', packages 'iau'); its file is read from dir (default: the directory of streams_path, MPAS's run directory),
// named after now_stamp ("YYYY-MM-DD_hh:mm:ss", the clock's time when atm_core_init reads it). scalar_names: the
// state's constituents (the moist group of scalars_amb follows them). MPAS logs nothing for this read.
void read_iau_stream(const std::string& streams_path, const std::string& dir, const Mesh& m,
                     const ActivePackages& packages, const std::vector<std::string>& scalar_names,
                     const std::string& now_stamp, IauFields& iau);

}  // namespace cppmpas
