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
// The stream: filename_template with filename_interval = input_interval (one file per interval, at the clock start and
// every input_interval after it, the stream's reference time being the start time), files read from the directory
// of the streams file, as MPAS reads them from its run directory. Every other stream setup is refused.
#include <string>
#include <vector>

#include "core/mesh.hpp"

namespace cppmpas {

// nSpecZone, nRelaxZone, nBdyZone (BD:36-38)
inline constexpr int nSpecZone = 2;
inline constexpr int nRelaxZone = 5;
inline constexpr int nBdyZone = nSpecZone + nRelaxZone;

// The 'lbc' pool: index 1 and 2 are MPAS's time levels (mpas_pool_shift_time_levels swaps them).
struct LbcFields {
  FArray<real> u[3], ru[3], rho_edge[3], w[3], theta[3], rtheta_m[3], rho_zz[3], rho[3], scalars[3];
  std::vector<std::string> scalar_names;  // the constituents of lbc_scalars, as the state's (qv, qc, ...)
  int index_qv = 1;
  // the lbc_in stream (streams.atmosphere): files in dir, one every interval seconds after the clock start
  std::string dir, filename_template, start;
  long long interval = 0;
  long long intv_end = -1;  // LBC_intv_end (BD:55), seconds after the clock start; -1: not yet read
  bool read_once = false;
};

// The lbc_in stream of a streams file (its directory holds the files): checks what MPAS's limited-area run needs
// (filename_interval = input_interval, an input interval other than 'none', BD:852-868, that is a whole multiple of
// dt: the lbc_in alarm then rings at step starts only).
void setup_lbc_stream(LbcFields& lbc, const std::string& streams_path, const std::string& start, long long dt_s);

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
