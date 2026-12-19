// SPDX-License-Identifier: GPL-3.0-or-later
// mpas_atm_boundaries (src/core_atmosphere/dynamics/mpas_atm_boundaries.F, BD) on one rank; see atm_boundaries.hpp.
// Every loop over cells / edges is a kernel (core/backend.hpp parallel_for), its k loop in MPAS's order.
#include "core_atmosphere/atm_boundaries.hpp"

#include <algorithm>
#include <cstdio>

#include "core/error.hpp"
#include "core/views.hpp"
#include "core_atmosphere/atm_dycore.hpp"
#include "io/mpas_reader.hpp"
#include "io/mpas_streams.hpp"
#include "io/netcdf_file.hpp"
#include "io/registry.hpp"

namespace cppmpas {

void check_lbc_record_time(const std::string& xt, const std::string& stamp, const std::string& path) {
  if (xt.substr(0, 19) != stamp)
    throw Error(path + ": its record is '" + xt.substr(0, 19) + "', the lbc_in stream reads " + stamp);
  // MPAS takes the record's whole xtime as the read time, a fraction of a second included (actualWhen and
  // mpas_set_time, mpas_atm_boundaries.F:155-167, mpas_timekeeping.F:1176-1186), and the interval's S_n / S_d enter
  // the tendencies (mpas_atm_boundaries.F:266-269), which CPPMPAS takes as 0: only blank or NUL padding may follow
  // the 19 characters
  if (xt.find_first_not_of(std::string(" \0", 2), 19) != std::string::npos)
    throw Error(path + ": its record's xtime '" + xt.substr(0, xt.find_last_not_of(std::string(" \0", 2)) + 1) +
                "' goes on after the seconds (a fraction of a second has no verified port)");
}

namespace {

// src/framework/mpas_constants.F:47-48, rvord = rv / rgas folded (one correctly rounded division, as gfortran)
constexpr real kRgas = real(287.0);
constexpr real kRv = real(461.6);
constexpr real kRvord = kRv / kRgas;

FArray<real>& level(LbcFields& l, LbcField f, int t) {
  switch (f) {
    case LbcField::u: return l.u[t];
    case LbcField::ru: return l.ru[t];
    case LbcField::rho_edge: return l.rho_edge[t];
    case LbcField::w: return l.w[t];
    case LbcField::theta: return l.theta[t];
    case LbcField::rtheta_m: return l.rtheta_m[t];
    case LbcField::rho_zz: return l.rho_zz[t];
    case LbcField::rho: return l.rho[t];
    case LbcField::scalars: return l.scalars[t];
  }
  throw Error("lbc: bad field");
}
const FArray<real>& level(const LbcFields& l, LbcField f, int t) { return level(const_cast<LbcFields&>(l), f, t); }

// the stamp of a time s seconds after the clock start that is at or after the reference time
std::string stamp_at(const LbcFields& l, long long s) {
  if (s + l.ref_off < 0) throw Error("lbc: a time before the lbc_in stream's reference time");
  return add_seconds(l.reference, s + l.ref_off);
}

// read the 'lbc_in' fields of the file of time t_s into time level 2 (MPAS_stream_mgr_read, timeLevel=2). The file
// holds the record of that time (its xtime); the fields of the stream are lbc_u, lbc_w, lbc_rho, lbc_theta and the
// active constituents of lbc_scalars (Registry.xml:1194-1198). Values 1..n are the file's; the garbage element keeps
// the Registry default 0, which is what MPAS's memory holds there (every write to it below is 0).
void read_lbc(const Mesh& m, LbcFields& l, long long t_s, std::vector<std::string>& warnings, int level = 2) {
  const std::string stamp = stamp_at(l, t_s);
  const std::string path = stream_file_path(l.dir, expand_filename(l.filename_template, stamp));
  const NcFile f = NcFile::open_read(path);
  {
    const std::vector<char> x = f.get_char("xtime", 0);
    check_lbc_record_time(std::string(x.begin(), x.end()), stamp, path);
  }
  read_registry_field(f, m, "lbc_u", l.u[level]);
  read_registry_field(f, m, "lbc_w", l.w[level]);
  read_registry_field(f, m, "lbc_rho", l.rho[level]);
  read_registry_field(f, m, "lbc_theta", l.theta[level]);
  const int ns = static_cast<int>(l.scalar_names.size());
  const int nL = m.nVertLevels;
  auto sc = l.scalars[level].view();
  for (int j = 1; j <= ns; ++j) {
    const std::string name = "lbc_" + l.scalar_names[j - 1];
    // a constituent the file lacks (case 9 writes lbc_qv, lbc_qc, lbc_qr from the GFS first guess) is not read, with
    // MPAS's warning (mpas_io_streams.F): time level 2 keeps its memory, which after the shift is the old time level 1.
    // That is 0 for such a constituent at every read (0 at allocation; each tendency (0 - 0) * dt), as here.
    if (!f.has_var(name)) {
      warnings.push_back("Variable " + name + " not in input file.");
      continue;
    }
    FArray<real> tmp;
    read_registry_field(f, m, name, tmp);
    const auto t = tmp.cview();
    parallel_for(1, m.nCells + 1, [=] CPPMPAS_LAMBDA(int iCell) {
      for (int k = 1; k <= nL; ++k) sc(j, k, iCell) = t(k, iCell);
    });
  }
}

}  // namespace

void check_lbc_restart_supported(bool do_restart, const std::string& physics_suite) {
  const bool verified = physics_suite == "mesoscale_reference" || physics_suite == "convection_permitting";
  if (do_restart && !verified)
    throw Error("run: config_apply_lbcs = true with config_do_restart = true and config_physics_suite = '" +
                physics_suite + "' has no verified port (mesoscale_reference has: RGLR; convection_permitting: RGCPLR)");
}

void check_lbc_options_supported(const std::vector<std::pair<std::string, bool>>& changed) {
  for (const auto& [name, set] : changed)
    if (set) throw Error("run: config_apply_lbcs = true with " + name + " has no verified port (RGL, RGLR, RGCPL and RGCPLR use the suite's defaults)");
}

void check_lbc_physics_supported(const std::string& physics_suite,
                                 const std::vector<std::pair<std::string, std::string>>& schemes,
                                 const std::vector<std::string>& scalar_names) {
  struct Suite {
    const char* name;
    std::vector<std::pair<std::string, std::string>> schemes;  // mpas_atmphys_control.F:157-178
    std::vector<std::string> scalars;                          // Registry.xml:1701-1748 for these schemes
  };
  static const Suite suites[] = {
      {"mesoscale_reference",  // RGL, RGLR
       {{"config_microp_scheme", "mp_wsm6"},
        {"config_convection_scheme", "cu_ntiedtke"},
        {"config_pbl_scheme", "bl_ysu"},
        {"config_gwdo_scheme", "bl_ysu_gwdo"},
        {"config_radt_lw_scheme", "rrtmg_lw"},
        {"config_radt_sw_scheme", "rrtmg_sw"},
        {"config_radt_cld_scheme", "cld_fraction"},
        {"config_sfclayer_scheme", "sf_monin_obukhov_rev"},
        {"config_lsm_scheme", "sf_noah"}},
       {"qv", "qc", "qr", "qi", "qs", "qg"}},
      {"convection_permitting",  // RGCPL, RGCPLR
       {{"config_microp_scheme", "mp_thompson"},
        {"config_convection_scheme", "cu_grell_freitas"},
        {"config_pbl_scheme", "bl_mynn"},
        {"config_gwdo_scheme", "bl_ysu_gwdo"},
        {"config_radt_lw_scheme", "rrtmg_lw"},
        {"config_radt_sw_scheme", "rrtmg_sw"},
        {"config_radt_cld_scheme", "cld_fraction"},
        {"config_sfclayer_scheme", "sf_mynn"},
        {"config_lsm_scheme", "sf_noah"}},
       {"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr"}},
  };
  const Suite* s = nullptr;
  for (const Suite& x : suites)
    if (physics_suite == x.name) s = &x;
  if (!s)
    throw Error("run: config_apply_lbcs = true with config_physics_suite = '" + physics_suite +
                "' has no verified port (mesoscale_reference has: RGL; convection_permitting: RGCPL)");
  for (const auto& [name, value] : s->schemes) {
    std::string got = "(not given)";
    for (const auto& [n, v] : schemes)
      if (n == name) got = v;
    if (got != value)
      throw Error("run: config_apply_lbcs = true with " + name + " = '" + got + "' has no verified port (" +
                  physics_suite + " with '" + value + "' has)");
  }
  if (scalar_names != s->scalars)
    throw Error("run: config_apply_lbcs = true with other scalars than " + physics_suite + "'s has no verified port");
}

void check_lbc_reads(const Mesh& m, LbcFields& l, long long steps, long long dt_s) {
  // the reads of the run (tools/cppmpas.cpp: the first at the start, mpas_atm_core.F:735-748, then one at the start
  // of every step whose lbc_in alarm rings, :765-781), each into the scratch time level 0 (MPAS's pool has levels 1
  // and 2 only; level 0 is no field of the run): a file that is missing, holds another time or a field without a
  // verified read is refused here, before step 0 is written, not at the step that reads it
  if (l.interval <= 0) throw Error("check_lbc_reads: the lbc_in stream is not set up");
  if (!l.scalars[0].allocated()) {
    const FArray<real>& sc = l.scalars[1];
    l.scalars[0].allocate({sc.extent(0), sc.extent(1), sc.extent(2)}, real(0.0));
  }
  std::vector<long long> reads = {lbc_read_time(l, 0, true)};
  for (long long n = 1; n <= steps; ++n) {
    const long long now_s = (n - 1) * dt_s;
    if (lbc_alarm_ringing(l, now_s)) reads.push_back(lbc_read_time(l, now_s, false));
  }
  std::vector<std::string> warnings;
  for (long long t : reads) read_lbc(m, l, t, warnings, 0);
  for (FArray<real>* a : {l.u, l.w, l.rho, l.theta, l.scalars}) a[0] = FArray<real>();
}

bool lbc_alarm_ringing(const LbcFields& l, long long now_s) {
  return now_s == 0 || (now_s > 0 && (now_s + l.ref_off) % l.interval == 0);
}

long long lbc_read_time(const LbcFields& l, long long now_s, bool firstCall) {
  if (l.interval <= 0) throw Error("lbc_read_time: the lbc_in stream is not set up");
  const long long t = now_s + l.ref_off;
  if (t < 0) throw Error("lbc_read_time: the clock is before the lbc_in stream's reference time");
  return (firstCall ? t / l.interval * l.interval : (t / l.interval + 1) * l.interval) - l.ref_off;
}

void setup_lbc_stream(LbcFields& l, const std::string& streams_path, const std::string& start, long long dt_s,
                      bool do_restart) {
  const auto specs = read_streams_file(streams_path, "lbc_in");
  const StreamSpec* s = nullptr;
  for (const auto& x : specs)
    if (x.name == "lbc_in") s = &x;
  // BD:852-856: 'Unable to retrieve input interval for the ''lbc_in'' stream.'
  if (!s) throw Error("Unable to retrieve input interval for the 'lbc_in' stream (" + streams_path + ")");
  if (!s->input || s->output) throw Error("streams: the 'lbc_in' stream must be an input stream");
  // BD:860-866
  if (s->input_interval == "none")
    throw Error("Input interval for the 'lbc_in' stream must be a valid interval when config_apply_lbcs = true.");
  if (s->input_interval == "initial_only")
    throw Error("streams: the 'lbc_in' stream at 'initial_only' has no verified port");
  if (s->filename_interval != "input_interval")
    throw Error("streams: the 'lbc_in' stream with filename_interval '" + s->filename_interval +
                "' has no verified port (input_interval is)");
  if (s->packages != "limited_area")
    throw Error("streams: the 'lbc_in' stream with packages '" + s->packages + "' has no verified port");
  l.interval = interval_seconds(s->input_interval);
  // the alarm rings at the start and every interval after it; MPAS checks it at step starts (mpas_atm_core.F:765),
  // so an interval that is not a multiple of dt would read at the first step start after each ring time
  if (l.interval <= 0 || dt_s <= 0 || l.interval % dt_s != 0)
    throw Error("streams: an lbc_in input_interval that is not a whole multiple of config_dt has no verified port");
  l.filename_template = s->filename_template;
  if (l.filename_template.empty()) throw Error("streams: the 'lbc_in' stream has no filename_template");
  l.dir = streams_path.find('/') == std::string::npos ? "." : streams_path.substr(0, streams_path.rfind('/'));
  l.start = start;
  // the reference time: 'initial_time' (the clock's start) unless the stream sets reference_time
  l.reference = s->reference_time.empty() ? start : s->reference_time;
  l.ref_off = seconds_between(l.reference, start);
  if (l.ref_off < 0)
    throw Error("streams: an lbc_in reference_time after the start time has no verified port");
  if (l.ref_off % dt_s != 0)
    throw Error("streams: an lbc_in reference_time that is not a whole multiple of config_dt before the start time has "
                "no verified port");
  if (!do_restart && l.ref_off != 0)
    throw Error("streams: an lbc_in reference_time other than the start time of a cold start has no verified port");
}

void allocate_lbc_fields(const Mesh& m, const std::vector<std::string>& scalar_names, LbcFields& l) {
  const int nC = m.nCells + 1, nE = m.nEdges + 1, nL = m.nVertLevels;
  const int ns = static_cast<int>(scalar_names.size());
  l.scalar_names = scalar_names;
  l.index_qv = 0;
  for (int j = 1; j <= ns; ++j)
    if (scalar_names[j - 1] == "qv") l.index_qv = j;
  if (l.index_qv == 0) throw Error("allocate_lbc_fields: qv is not a constituent");
  for (int t = 1; t <= 2; ++t) {
    for (auto* a : {&l.u[t], &l.ru[t], &l.rho_edge[t]}) a->allocate({nL, nE}, real(0.0));
    l.w[t].allocate({nL + 1, nC}, real(0.0));
    for (auto* a : {&l.theta[t], &l.rtheta_m[t], &l.rho_zz[t], &l.rho[t]}) a->allocate({nL, nC}, real(0.0));
    l.scalars[t].allocate({ns, nL, nC}, real(0.0));
  }
}

// BD:78-339
void mpas_atm_update_bdy_tend(Mesh& m, LbcFields& l, long long now_s, bool firstCall, std::vector<std::string>& log) {
  if (l.interval <= 0) throw Error("mpas_atm_update_bdy_tend: the lbc_in stream is not set up");
  // BD:144-151: MPAS_STREAM_LATEST_BEFORE, the latest file time at or before now; BD:153-160: shift the time levels,
  // then MPAS_STREAM_EARLIEST_STRICTLY_AFTER (file times: the reference time + k * interval, lbc_read_time)
  const long long read_s = lbc_read_time(l, now_s, firstCall);
  if (!firstCall)
    for (FArray<real>* a : {l.u, l.ru, l.rho_edge, l.w, l.theta, l.rtheta_m, l.rho_zz, l.rho, l.scalars})
      std::swap(a[1], a[2]);
  std::vector<std::string> warnings;
  read_lbc(m, l, read_s, warnings);  // currTime = read_time (BD:166)
  for (const auto& w : warnings) log.push_back("WARNING: " + w);

  const int nCells = m.nCells, nEdges = m.nEdges, nVertLevels = m.nVertLevels;
  const int nScalars = static_cast<int>(l.scalar_names.size()), index_qv = l.index_qv;
  auto u = l.u[2].view(), ru = l.ru[2].view(), rho_edge = l.rho_edge[2].view(), w = l.w[2].view(),
       theta = l.theta[2].view(), rtheta_m = l.rtheta_m[2].view(), rho_zz = l.rho_zz[2].view(), rho = l.rho[2].view(),
       scalars = l.scalars[2].view();
  auto zz = m.zz.view();
  const auto cellsOnEdge = m.cellsOnEdge.cview();

  parallel_for(1, nVertLevels, [=] CPPMPAS_LAMBDA(int k) {
    zz(k, nCells + 1) = real(1.0);  // BD:205-209, in the mesh pool
  });
  parallel_for(1, nCells + 1, [=] CPPMPAS_LAMBDA(int iCell) {  // BD:211-218
    for (int k = 1; k <= nVertLevels; ++k) rho_zz(k, iCell) = rho(k, iCell) / zz(k, iCell);
  });
  parallel_for(1, nEdges, [=] CPPMPAS_LAMBDA(int iEdge) {  // BD:221-233 (a missing cell is nCells+1 > 0: always)
    const int cell1 = cellsOnEdge(1, iEdge);
    const int cell2 = cellsOnEdge(2, iEdge);
    if (cell1 > 0 && cell2 > 0)
      for (int k = 1; k <= nVertLevels; ++k) rho_edge(k, iEdge) = real(0.5) * (rho_zz(k, cell1) + rho_zz(k, cell2));
  });
  parallel_for(1, nEdges + 1, [=] CPPMPAS_LAMBDA(int iEdge) {  // BD:235-241
    for (int k = 1; k <= nVertLevels; ++k) ru(k, iEdge) = u(k, iEdge) * rho_edge(k, iEdge);
  });
  parallel_for(1, nCells + 1, [=] CPPMPAS_LAMBDA(int iCell) {  // BD:243-249
    for (int k = 1; k <= nVertLevels; ++k)
      rtheta_m(k, iCell) = theta(k, iCell) * rho_zz(k, iCell) * (real(1.0) + kRvord * scalars(index_qv, k, iCell));
  });

  if (!firstCall) {
    // BD:253-257: lbc_interval = currTime - LBC_intv_end, 86400*DD + S + S_n/S_d with S_n = 0 (whole seconds); then
    // dt = 1/dt
    const long long secs = read_s - l.intv_end;
    const long long dd = secs / 86400, s = secs % 86400;
    real dt = real(86400.0) * static_cast<real>(dd) + static_cast<real>(s) + (real(0.0) / real(1.0));
    dt = real(1.0) / dt;
    auto tu = l.u[1].view(), tru = l.ru[1].view(), trho_edge = l.rho_edge[1].view(), tw = l.w[1].view(),
         ttheta = l.theta[1].view(), trtheta_m = l.rtheta_m[1].view(), trho_zz = l.rho_zz[1].view(),
         trho = l.rho[1].view(), tscalars = l.scalars[1].view();
    parallel_for(1, nEdges + 1, [=] CPPMPAS_LAMBDA(int iEdge) {  // BD:261-268
      for (int k = 1; k <= nVertLevels; ++k) {
        tu(k, iEdge) = (u(k, iEdge) - tu(k, iEdge)) * dt;
        tru(k, iEdge) = (ru(k, iEdge) - tru(k, iEdge)) * dt;
        trho_edge(k, iEdge) = (rho_edge(k, iEdge) - trho_edge(k, iEdge)) * dt;
      }
    });
    parallel_for(1, nCells + 1, [=] CPPMPAS_LAMBDA(int iCell) {  // BD:270-275
      for (int k = 1; k <= nVertLevels + 1; ++k) tw(k, iCell) = (w(k, iCell) - tw(k, iCell)) * dt;
    });
    parallel_for(1, nCells + 1, [=] CPPMPAS_LAMBDA(int iCell) {  // BD:277-285
      for (int k = 1; k <= nVertLevels; ++k) {
        ttheta(k, iCell) = (theta(k, iCell) - ttheta(k, iCell)) * dt;
        trtheta_m(k, iCell) = (rtheta_m(k, iCell) - trtheta_m(k, iCell)) * dt;
        trho_zz(k, iCell) = (rho_zz(k, iCell) - trho_zz(k, iCell)) * dt;
        trho(k, iCell) = (rho(k, iCell) - trho(k, iCell)) * dt;
      }
    });
    parallel_for(1, nCells + 1, [=] CPPMPAS_LAMBDA(int iCell) {  // BD:287-295
      for (int k = 1; k <= nVertLevels; ++k)
        for (int j = 1; j <= nScalars; ++j)
          tscalars(j, k, iCell) = (scalars(j, k, iCell) - tscalars(j, k, iCell)) * dt;
    });
    // BD:303-308
    log.push_back("----------------------------------------------------------------------");
    log.push_back("Updated lateral boundary conditions. LBCs are now valid");
    log.push_back("from " + stamp_at(l, l.intv_end) + " to " + stamp_at(l, read_s));
    log.push_back("----------------------------------------------------------------------");
  }
  l.intv_end = read_s;  // BD:337
  l.read_once = true;
}

// BD:375-426
void mpas_atm_get_bdy_tend(const LbcFields& l, LbcField field, FArray<real>& out) {
  const FArray<real>& tend = level(l, field, 1);
  if (!out.allocated() || out.extents() != tend.extents()) out.allocate(tend.extents(), real(0.0));
  const auto t = tend.cview();
  auto o = out.view();
  parallel_for_n(tend.size(), [=] CPPMPAS_LAMBDA(std::size_t i) { o[i] = t[i]; });
}

// BD:462-553, 587-642
void mpas_atm_get_bdy_state(const LbcFields& l, long long now_s, LbcField field, real delta_t, FArray<real>& out) {
  if (!l.read_once || now_s > l.intv_end) throw Error("mpas_atm_get_bdy_state: no LBC interval holds the clock time");
  // lbc_interval = LBC_intv_end - currTime: 86400*DD + S + S_n/S_d (S_n = 0), then dt = dt - delta_t
  const long long secs = l.intv_end - now_s;
  const long long dd = secs / 86400, s = secs % 86400;
  real dt = real(86400.0) * static_cast<real>(dd) + static_cast<real>(s) + (real(0.0) / real(1.0));
  dt = dt - delta_t;
  const FArray<real>& tend = level(l, field, 1);
  const FArray<real>& state = level(l, field, 2);
  if (!out.allocated() || out.extents() != state.extents()) out.allocate(state.extents(), real(0.0));
  const auto t = tend.cview(), st = state.cview();
  auto o = out.view();
  parallel_for_n(state.size(), [=] CPPMPAS_LAMBDA(std::size_t i) { o[i] = st[i] - dt * t[i]; });
}

}  // namespace cppmpas
