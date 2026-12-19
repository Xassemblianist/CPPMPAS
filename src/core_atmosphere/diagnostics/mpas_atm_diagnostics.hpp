// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's diagnostics framework (src/core_atmosphere/diagnostics/), statement by statement:
//  * the manager, mpas_atm_diagnostics_manager.F (MG): mpas_atm_diag_setup (MG:31-62), mpas_atm_diag_update
//    (MG:75-87), mpas_atm_diag_compute (MG:100-121), mpas_atm_diag_reset (MG:134-146);
//  * mpas_atm_diagnostics_utils.F: MPAS_field_will_be_written (UT:79-121) and mpas_stream_inclusion_count
//    (UT:130-213), answered by the caller's stream manager (DiagnosticsContext);
//  * the diagnostics the manager calls: diagnostic_template (no-ops), mpas_isobaric_diagnostics.F,
//    mpas_cloud_diagnostics.F, mpas_convective_diagnostics.F, mpas_pv_diagnostics.F, mpas_soundings.F.
// The diagnostics read and write MPAS's state / diag pools: the arrays CPPMPAS holds in State and Diag (core/mesh.hpp)
// and every other diag field in the Registry pools (io/registry_pools.hpp; mslp, cape, relhum, ...).
// Ported: isobaric and convective diagnostics and the soundings (mpas_soundings.hpp). Cloud and PV diagnostics have no
// verified port: a run in which one of their fields would be written is an error.
#include <functional>
#include <string>
#include <vector>

#include "core/mesh.hpp"
#include "core_atmosphere/diagnostics/mpas_soundings.hpp"
#include "io/registry_pools.hpp"

namespace cppmpas::diag {

struct DiagnosticsContext {
  const Mesh* mesh = nullptr;
  State* state = nullptr;  // time level 1 (the state after the time-level shift, as atm_core_run computes them)
  Diag* diag = nullptr;
  RegistryPools* pools = nullptr;
  // UT:79-121 MPAS_field_will_be_written: the field is active in an active output stream whose output alarm rings
  std::function<bool(const std::string&)> field_will_be_written;
  // UT:130-213 mpas_stream_inclusion_count(name, direction=MPAS_STREAM_OUTPUT): the active output streams with an
  // output interval other than 'none' that hold the field
  std::function<int(const std::string&)> output_stream_inclusion_count;
  // module variables of mpas_convective_diagnostics.F (CV:41-43), set by convective_diagnostics_setup
  bool is_needed_updraft_helicity = false, is_needed_w_max = false, is_needed_lml_wsp_max = false;
  // CV:175-181's vertex-to-cell sums by cell (convective_diagnostics_update): for cell c (1..nCells+1), the pairs
  // (vertex, j) with cellsOnVertex(j, vertex) = c, in MPAS's loop order (vertex, then j), are entries
  // uh_first(c) .. uh_first(c + 1) - 1 of uh_vertex / uh_j. Built once from the mesh.
  FArray<int> uh_first, uh_vertex, uh_j;
  bool uh_built = false;
  // mpas_soundings.F: what soundings_setup and soundings_compute take from MPAS's run. sounding_dir: the directory
  // of sounding_locations.txt (MPAS's working directory, SD:121); output_dir: where the .snd files go (the same,
  // SD:277); start_time and *clock_s: the clock (YYYY-MM-DD_hh:mm:ss, seconds after it); log: MPAS's log lines.
  std::string sounding_dir, output_dir, start_time;
  const long long* clock_s = nullptr;
  std::vector<std::string>* log = nullptr;
  // the module variables (SD:24-31) and the soundingAlarm (interval and prevRingTime, seconds after the start)
  bool soundings_on = false;
  long long sounding_interval = 0, sounding_prev_ring = 0;
  std::vector<snd::Station> stations;
  std::vector<int> station_cells;
  std::vector<bool> station_owned;
};

// MG:31-62 (diagnostic_template_setup ... soundings_setup); config_sounding_interval from the namelist
void mpas_atm_diag_setup(DiagnosticsContext& c, const std::string& config_sounding_interval);
void mpas_atm_diag_update(DiagnosticsContext& c);   // MG:75-87
void mpas_atm_diag_compute(DiagnosticsContext& c);  // MG:100-121
void mpas_atm_diag_reset(DiagnosticsContext& c);    // MG:134-146

// The fields of the diagnostics without a port (mpas_cloud_diagnostics.F, mpas_pv_diagnostics.F), dtheta_dt_mp (whose
// writing makes MPAS run the PV budget) and tend_u_phys (which that budget changes in place; no reference writes it):
// why writing the field has no verified port, or nullptr for any other field. The run refuses them before step 0
// (io/mpas_reader.hpp check_field_writable); mpas_atm_diag_compute refuses the first two groups again.
const char* unported_diagnostic_field(const std::string& name);

// The fields whose output MPAS's diagnostics ask the stream manager about: MPAS_field_will_be_written (UT:79-121) in
// isobaric_diagnostics_compute (IS:62-306), convective_diagnostics_compute / _reset (CV:227-487, 501-525),
// cloud_diagnostics_compute and pv_diagnostics_compute, and mpas_stream_inclusion_count (UT:130-213) in
// convective_diagnostics_setup (CV:53-85). Both look at a stream's own 'active' property and its alarms only, not at
// its packages (UT:107-110, 192-209), so a stream whose packages are all inactive still makes the diagnostic run;
// io/mpas_streams.cpp make_stream_manager refuses such a stream when it lists one of these fields.
bool queried_by_diagnostics(const std::string& name);

// mpas_isobaric_diagnostics.F isobaric_diagnostics_compute (IS:62-...)
void isobaric_diagnostics_compute(DiagnosticsContext& c);

// t_isobaric / meanT_500_300 written (field_will_be_written) at a time when no temperature_*hPa, relhum_*hPa,
// dewpoint_*hPa or mslp field is: IS:973-990 then reads the temperature array that only IS:702-716 fill for those
// fields (uninitialised in MPAS); no port. isobaric_diagnostics_compute refuses it, and the run before it starts for
// every write time it will have (tools/cppmpas.cpp)
bool isobaric_reads_unset_temperature(const std::function<bool(const std::string&)>& field_will_be_written);

// mpas_convective_diagnostics.F (CV)
void convective_diagnostics_setup(DiagnosticsContext& c);    // CV:53-85
void convective_diagnostics_update(DiagnosticsContext& c);   // CV:99-198
void convective_diagnostics_compute(DiagnosticsContext& c);  // CV:227-487
void convective_diagnostics_reset(DiagnosticsContext& c);    // CV:501-525

// mpas_soundings.F
void soundings_setup(DiagnosticsContext& c, const std::string& config_sounding_interval);  // SD:51-213
void soundings_compute(DiagnosticsContext& c);                                            // SD:228-330

}  // namespace cppmpas::diag
