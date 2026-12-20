// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Lateral boundary conditions of a limited-area run: MPAS-Atmosphere's mpas_atm_boundaries module
// (src/core_atmosphere/dynamics/mpas_atm_boundaries.F, BD below) and its 'lbc_in' stream (Registry.xml:1185-1200,
// the 'lbc' var_struct with two time levels, Registry.xml:2124-2200), on one rank:
//  * mpas_atm_update_bdy_tend (BD:78-339): reads the lbc_in file of the latest time at or before the clock (first call)
//    or of the earliest time strictly after it into time level 2 (after shifting the time levels), derives lbc_rho_zz,
//    lbc_rho_edge, lbc_ru, lbc_rtheta_m from it and, after the first call, the tendencies into time level 1;
//  * mpas_atm_get_bdy_tend (BD:375-426) and mpas_atm_get_bdy_state (BD:462-642): the tendency of time level 1, and the
//    state delta_t after the clock time, state(2) - (LBC_intv_end - now - delta_t) * tend(1).
// The stream: filename_template with filename_interval = input_interval (one file per interval, at the stream's
// reference time and every input_interval after it), files read from the directory of the streams file, as MPAS reads
// them from its run directory. Every other stream setup is refused.
// The reference time (reference_time, by default 'initial_time': the clock's start time, xml_stream_parser.c:
// 1291-1296, mpas_stream_manager.F:385-392) is the origin of the stream's input alarm (stream_mgr_add_alarm_c,
// mpas_stream_manager.F:6254-6280, mpas_adjust_alarm_to_reference_time, mpas_timekeeping.F:992-1062) and of its file
// names (mpas_build_stream_filename, mpas_stream_manager.F:4136-4199). On a restart run (config_do_restart) the clock
// starts at the restart time, and the restart stream holds no 'lbc' field (Registry.xml restart stream): the boundary
// state and tendencies are read again from the lbc_in files at the restart time, as at a cold start
// (mpas_atm_core.F:735-781). A restart between two boundary records needs reference_time at a record time (RGLR: the
// forecast's start), else MPAS looks for a file at the restart time.
#include <string>
#include <utility>
#include <vector>

#include "core/mesh.hpp"
#include "core/mpas_timekeeping.hpp"

namespace cppmpas {

// nSpecZone, nRelaxZone, nBdyZone (BD:36-38)
inline constexpr int nSpecZone = 2;
inline constexpr int nRelaxZone = 5;
inline constexpr int nBdyZone = nSpecZone + nRelaxZone;

// The 'lbc' pool: index 1 and 2 are MPAS's time levels (mpas_pool_shift_time_levels swaps them); index 0 is scratch
// (check_lbc_reads), empty during the run.
struct LbcFields {
  FArray<real> u[3], ru[3], rho_edge[3], w[3], theta[3], rtheta_m[3], rho_zz[3], rho[3], scalars[3];
  std::vector<std::string> scalar_names;  // the constituents of lbc_scalars, as the state's (qv, qc, ...)
  int index_qv = 1;
  // the lbc_in stream (streams.atmosphere): files in dir, one every interval seconds after the clock start
  std::string dir, filename_template, start;
  std::string reference;  // the stream's reference time (YYYY-MM-DD_hh:mm:ss): the start unless reference_time is set
  long long ref_off = 0;  // seconds from the reference time to the clock start (>= 0, a multiple of dt)
  long long interval = 0;
  long long intv_end = 0;  // LBC_intv_end (BD:55), seconds after the clock start (< 0 before it); valid if read_once
  bool read_once = false;
};

// The lbc_in stream of a streams file (its directory holds the files): checks what MPAS's limited-area run needs
// (filename_interval = input_interval, an input interval other than 'none', BD:852-868, that is a whole multiple of
// dt: the lbc_in alarm then rings at step starts only). reference_time: a time stamp at or before the start, a whole
// multiple of dt before it; on a cold start (do_restart false) only the start itself (the other cases have no
// verified port).
void setup_lbc_stream(LbcFields& lbc, const std::string& streams_path, const std::string& start, long long dt_s,
                      bool do_restart);

// The limited-area restart is proven with RGL's options (RGLR, mpas842-dbl-rglr-001: the mesoscale_reference suite)
// and with RGCPL's (RGCPLR, mpas842-dbl-rgcplr-001: convection_permitting); a restart with config_apply_lbcs and no
// physics ('none') has no verified port.
void check_lbc_restart_supported(bool do_restart, const std::string& physics_suite);

// seconds_between, the clock's date arithmetic: core/mpas_timekeeping.hpp
// The physics of a limited-area run (forecast or restart): config_physics_suite 'mesoscale_reference' (RGL,
// mpas842-dbl-rgl-001; RGLR) or 'convection_permitting' (RGCPL, mpas842-dbl-rgcpl-001; RGCPLR), each with the
// suite's own schemes (mpas_atmphys_control.F:157-178; schemes: the nine scheme options as physics_namelist_check
// resolved them, name and value) and so the suite's scalars (scalar_names, the state's constituents: the lbc_scalars of
// the lbc_in stream, Registry.xml:2149-2198, are the same list in the same order for these two). 'none' and any scheme
// override have no verified limited-area port.
void check_lbc_physics_supported(const std::string& physics_suite,
                                 const std::vector<std::pair<std::string, std::string>>& schemes,
                                 const std::vector<std::string>& scalar_names);

// The options outside the suite's schemes that change a limited-area run (config_oml1d, config_microp_re, RGSST's
// surface updates, RGOV's cadences and buckets): RGL, RGLR, RGCPL and RGCPLR verify none of them, so each one set
// (name, true when it differs from the suite's default) is refused
void check_lbc_options_supported(const std::vector<std::pair<std::string, bool>>& changed);

// the xtime of an lbc_in record against the time the stream reads (YYYY-MM-DD_hh:mm:ss): the same 19 characters and
// only blank or NUL padding after them
void check_lbc_record_time(const std::string& xtime, const std::string& stamp, const std::string& path);

// Every read of the lbc_in stream a run of steps time steps of dt_s seconds makes (the first one at the start and
// those of the steps whose alarm rings), read once into the scratch level 0 and discarded: a file the run would fail
// to read is refused before the run writes anything. No field of the run changes
void check_lbc_reads(const Mesh& m, LbcFields& l, long long steps, long long dt_s);

// The lbc_in input alarm at the step start now_s (seconds after the clock start), as atm_core_run checks it
// (mpas_atm_core.F:735-781) after mpas_adjust_alarm_to_reference_time: it rings at the start (its previous ring time
// is set an interval or more before it) and, after each reset (mpas_reset_clock_alarm, mpas_timekeeping.F:925-985),
// at the next reference time + k * interval.
bool lbc_alarm_ringing(const LbcFields& lbc, long long now_s);

// The time (seconds after the clock start) of the lbc_in record mpas_atm_update_bdy_tend reads at now_s: the first
// call MPAS_STREAM_LATEST_BEFORE (BD:144-151), the record of the file of the latest reference time + k * interval at
// or before now; later calls MPAS_STREAM_EARLIEST_STRICTLY_AFTER (BD:153-160): the next file's (the file of now holds
// no later record, so MPAS_stream_mgr_read retests the file of now + filename_interval, mpas_stream_manager.F:
// 3787-3818).
long long lbc_read_time(const LbcFields& lbc, long long now_s, bool firstCall);

// Allocates the pool with MPAS's extents (garbage element) and the Registry default 0; the constituents are the
// state's (the lbc_scalars of the active packages are the same list in the same order for the supported suites).
void allocate_lbc_fields(const Mesh& m, const std::vector<std::string>& scalar_names, LbcFields& lbc);

// BD:78-339 at the clock time now_s (seconds after the start). Sets zz(k, nCells+1) = 1.0 (BD:205-209), as MPAS does
// in the mesh pool. log: MPAS's log lines (BD:317-322).
void mpas_atm_update_bdy_tend(Mesh& m, LbcFields& lbc, long long now_s, bool firstCall, std::vector<std::string>& log);

// The lbc fields mpas_atm_get_bdy_tend / mpas_atm_get_bdy_state take by name
enum class LbcField { u, ru, rho_edge, w, theta, rtheta_m, rho_zz, rho, scalars };

// BD:375-426: the tendency (time level 1); return_tend has the field's extents
void mpas_atm_get_bdy_tend(const LbcFields& lbc, LbcField field, FArray<real>& return_tend);
// BD:462-553 / 587-642: return_state = state - dt * tend with dt = (LBC_intv_end - now) - delta_t, over all of the
// field's elements, garbage element included (return_state is allocated with the field's extents on first use)
void mpas_atm_get_bdy_state(const LbcFields& lbc, long long now_s, LbcField field, real delta_t,
                            FArray<real>& return_state);

}  // namespace cppmpas
