// SPDX-License-Identifier: GPL-3.0-or-later
// cppmpas: command-line access to CPPMPAS's mesh / I-O layer.
//   cppmpas info      <file> [--init] [--scalars qv,qc,qr]
//   cppmpas roundtrip <in> <out> [--init] [--scalars ...] [--fields a,b,...]
//   cppmpas history   <init> <out> --fields a,b,... [--scalars ...] [--file-id ID]
//   cppmpas dump      <in> <out.nc> [--init] [--scalars ...]
//   cppmpas init      <init> <out> --fields a,b,... [--namelist namelist.atmosphere] [--scalars ...] [--file-id ID]
//                     [--unverified]
//   cppmpas run       <init> <outdir> --namelist namelist.atmosphere --steps N [--scalars ...] [--file-id ID]
//                     [--every K] [--write-at N1,N2,... --write-fields a,b,...] [--tables DIR --rrtmg DIR]
//                     [--thompson DIR] [--streams streams.atmosphere] [--lbc-streams streams.atmosphere]
//                     [--lbc-dir DIR] [--sfc-streams streams.atmosphere] [--sfc-dir DIR] [--restart-timestamp FILE]
//                     [--iau-streams streams.atmosphere] [--iau-dir DIR] [--partition FILE]
//                     [--ugwp-streams streams.atmosphere] [--ugwp-oro-dir DIR] [--ugwp-ngw-dir DIR]
// With config_physics_suite = 'mesoscale_reference', run reads the input stream's physics fields and runs MPAS's
// physics (physics/mpas_atmphys_driver.hpp): --tables names the directory with LANDUSE.TBL, VEGPARM.TBL, SOILPARM.TBL,
// GENPARM.TBL and OZONE_*.TBL (the reference build's tables), --rrtmg the one with rrtmg_lw_tables.bin and
// rrtmg_sw_tables.bin (the RRTMG tables MPAS's initialisation computes, physics/mpas_atmphys_radiation.hpp).
// GPU builds run the physics drivers and schemes as device kernels. For either Thompson scheme, --thompson names
// the directory with MP_THOMPSON_QRacrQG_DATA.DBL, MP_THOMPSON_QRacrQS_DATA.DBL, MP_THOMPSON_freezeH2O_DATA.DBL and
// MP_THOMPSON_QIautQS_DATA.DBL (the tables build_tables wrote for the reference run, which thompson_init reads from
// MPAS's run directory).
//   cppmpas device    (the backend: "cpu", or the CUDA device and a check that kernels run on it)
//   cppmpas namelist  <namelist.atmosphere>  (every option's value as the run uses it, "run <option> = <value>",
//                     and as the global attributes write it, "att <option> = <value>", in Registry order)
// The CUDA build of this file is cppmpas_gpu: the same commands with every kernel on the GPU (core/backend.hpp); it
// exits with status 77 (CTest's skip code) and a SKIP message only when the machine has no CUDA device; any other
// CUDA error (a driver older than the runtime, an initialisation error, no memory) is an ERROR with exit status 1.
// init runs what atm_core_init does to the fields of a cold start (core_atmosphere/atm_init.hpp: len_disp, the
// compatibility checks, atm_mpas_init_block, xtime) on an init file and writes the
// given fields as MPAS writes them to a history / restart file (global order, Registry layout).
// With config_do_restart = true in the namelist, run's <init> is a restart file, read as MPAS reads its restart stream
// at config_start_time (io/mpas_restart.hpp), and the run continues from it. With the physics suite the restart
// stream's physics fields are read too (io/mpas_reader.hpp read_restart_pools), physics_init takes its restart
// branches, and every clock alarm (radiation, greenness, physics diagnostics, the output streams) starts at the
// restart time; history and diagnostics are not written at the start (mpas_atm_core.F:669-673).
// run integrates N time steps of the dycore (core_atmosphere/atm_dycore.hpp: atm_core_init, then per step
// atm_timestep, the time-level shift and atm_compute_output_diagnostics, as atm_core_run does) and writes, at the
// start and after every step, the fields of the references' "bisection" stream (xtime, Time, u, w, rho_zz, theta_m,
// rho, theta, pressure_p, scalars) to <outdir>/step.$Y-$M-$D_$h.$m.$s.nc, as MPAS names them, with the namelist
// options as global attributes as MPAS writes them in every stream (mpas_subdriver.F:532-557); --every K writes
// them at the start and after every K-th step only (0: never). --write-at writes, after each listed step, the
// --write-fields to <outdir>/state.$Y-$M-$D_$h.$m.$s.nc (to compare with MPAS's history / restart streams).
// --streams streams.atmosphere (with the physics suite) writes MPAS's output streams instead, as atm_core_run does
// (io/mpas_streams.hpp: every active output stream whose alarm rings, its fields, file names and the namelist options
// as global attributes; the physics diagnostics alarm from the output / diagnostics intervals, MG:615-645; the
// diagnostics manager; atm_reset_diagnostics; restart_timestamp). The run lasts config_run_duration, or with
// config_run_duration = 'none' runs to config_stop_time (atm_simulation_clock_init; --steps may be left out).
// config_start_time = 'file' takes the start time from the restart_timestamp file in the namelist's directory (MPAS's
// run directory), or from the file --restart-timestamp FILE names. Without --streams a --write-at file stands for a ringing output stream of the diagnostics manager.
// With config_apply_lbcs = true (a limited-area mesh), run reads the lateral boundary conditions of the 'lbc_in' stream
// (core_atmosphere/atm_boundaries.hpp) as atm_core_run does (mpas_atm_core.F:735-781): its definition comes from
// --streams, or from --lbc-streams when no other stream is written, and its files from that streams file's directory
// (MPAS's run directory) or from --lbc-dir. A restart run (config_do_restart) reads the boundary records again at the
// restart time, from the lbc_in stream's reference time on (its reference_time, by default the restart time).
// With config_sst_update = true, run reads the periodic 'surface' stream (sst, xice; io/mpas_streams.hpp SurfaceStream)
// as atm_core_run does (mpas_atm_core.F:785-812) and the physics updates the SST and sea ice when MPAS's sfcbdy alarm
// rings (physics/mpas_atmphys_update_surface.hpp): the stream's definition comes from --streams, or from --sfc-streams
// when no other stream is written, and its file from that streams file's directory or from --sfc-dir.
// With config_IAU_option = 'on', run reads the increments of the 'iau' stream once, at the start (on a restart run at the
// restart time), as atm_core_init does (mpas_atm_core.F:222-233), and adds them to the tendencies of every step of the
// window (core_atmosphere/atm_iau.hpp): the stream's definition comes from --streams, or from --iau-streams when no
// other stream is written, and its file from that streams file's directory or from --iau-dir.
// With config_sounding_interval other than 'none' (the physics suite), run writes MPAS's soundings
// (core_atmosphere/diagnostics/mpas_soundings.hpp): the stations of sounding_locations.txt in the namelist's directory
// (MPAS's run directory), one <name>.YYYYMMDDhhmm.snd file per station in <outdir> each time the alarm rings.
// cppmpas_mpi (CMake option CPPMPAS_MPI, tools/par_mpi.cpp) is the same program on MPI_COMM_WORLD: started by mpiexec on
// N > 1 ranks, run decomposes the mesh as MPAS does (core/decomp.hpp, core/halo.hpp) from the partition file
// --partition, whose name must be the namelist's config_block_decomp_file_prefix followed by N (MPAS reads that file
// in its run directory, mpas_block_decomp.F:107-124), exchanges the halos where atm_srk3 and atm_core_init do, and
// rank 0 writes every file with the owned elements of all ranks (io/mpas_writer.hpp). cppmpas_mpi_gpu (CPPMPAS_MPI with
// the CUDA backend) is the same on the GPU, with the same checks: each rank runs its block's kernels on a device of its
// node (ranks may share one), the halo exchanges pack and unpack on the device and pass host buffers (core/halo.hpp).
// Ported on several ranks: run of
// the dycore (physics suite 'none', SC's Kessler microphysics) from an init or a restart file, with the step files and
// --write-at; the physics suites with RG's and RGCP's options, the single scheme changes, CAM, OML, config_microp_re,
// the override sets and the soundings (phys::check_physics_supported_on_ranks: the physics on the owned cells, the
// exchange groups 'physics:blten' and 'physics:cuten', the reductions of physics_compatibility_check, CAM's mxaerl and
// the Thompson aerosols' initial range), from an init or a restart file, with --streams or --sfc-streams; with the
// physics suite and RG's options also the limited-area runs (the lbc_in stream), and the IAU. LBCs without the
// physics suite and every other command are errors.
// dump writes every array as MPAS holds it in memory on one rank: local order, local 1-based indices, the garbage
// element included (dimensions <dim>_mem); compare with MPAS memory dumps after nothing more than a type change.
// The var_array scalars is written whole, as "scalars" (num_scalars, nVertLevels, nCells+1) with the attribute
// constituents; character fields as their StrLen characters.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/libm.hpp"
#include "core/namelist.hpp"
#include "core/par.hpp"
#include "core/timers.hpp"
#include "core/views.hpp"
#include "core_atmosphere/atm_boundaries.hpp"
#include "core_atmosphere/atm_dycore.hpp"
#include "core_atmosphere/atm_iau.hpp"
#include "core_atmosphere/atm_init.hpp"
#include "io/mpas_reader.hpp"
#include "io/mpas_restart.hpp"
#include "io/mpas_streams.hpp"
#include "io/mpas_writer.hpp"
#include "io/netcdf_file.hpp"
#include "io/registry.hpp"
#include "physics/mpas_atmphys_driver.hpp"
#include "physics/mpas_atmphys_microphysics.hpp"
#include "physics/mpas_atmphys_update_surface.hpp"
#include "physics/mpas_atmphys_control.hpp"
#include "core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp"

using namespace cppmpas;

namespace {

// the CUDA build (cppmpas_gpu, cppmpas_mpi_gpu): phys::check_physics_supported_on_ranks accepts on several ranks only
// what tests/mpi_gpu.cmake runs
#if defined(CPPMPAS_USE_CUDA)
constexpr bool kGpuBuild = true;
#else
constexpr bool kGpuBuild = false;
#endif

std::vector<std::string> split(const std::string& s) {
  std::vector<std::string> v;
  std::stringstream ss(s);
  std::string x;
  while (std::getline(ss, x, ',')) {
    if (x.empty()) throw Error("empty name in the list '" + s + "'");
    v.push_back(x);
  }
  if (v.empty() || s.back() == ',') throw Error("empty name in the list '" + s + "'");
  return v;
}

long whole(const std::string& opt, const std::string& v) {
  std::size_t used = 0;
  long n = -1;
  try {
    n = std::stol(v, &used);
  } catch (const std::exception&) {
    used = 0;
  }
  if (used != v.size() || n < 0 || n > 1000000) throw Error(opt + " needs a whole number 0..1000000, not '" + v + "'");
  return n;
}

struct Args {
  std::vector<std::string> pos;
  bool init = false, unverified = false;
  std::vector<std::string> scalars{"qv"}, fields;
  std::string file_id, namelist, tables, rrtmg, streams, thompson, lbc_streams, lbc_dir, sfc_streams, sfc_dir,
      restart_timestamp, iau_streams, iau_dir, ugwp_streams, ugwp_oro_dir, ugwp_ngw_dir;
  std::string partition;
  long steps = -1, every = 1;
  std::vector<long> write_at;
  std::vector<std::string> write_fields;
};

Args parse(int argc, char** argv) {
  Args a;
  for (int i = 2; i < argc; ++i) {
    const std::string s = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw Error("option " + s + " needs a value");
      return argv[++i];
    };
    if (s == "--init") a.init = true;
    else if (s == "--unverified") a.unverified = true;
    else if (s == "--scalars") a.scalars = split(next());
    else if (s == "--fields") a.fields = split(next());
    else if (s == "--file-id") a.file_id = next();
    else if (s == "--namelist") a.namelist = next();
    else if (s == "--tables") a.tables = next();
    else if (s == "--rrtmg") a.rrtmg = next();
    else if (s == "--streams") a.streams = next();
    else if (s == "--thompson") a.thompson = next();
    else if (s == "--lbc-streams") a.lbc_streams = next();
    else if (s == "--lbc-dir") a.lbc_dir = next();
    else if (s == "--sfc-streams") a.sfc_streams = next();
    else if (s == "--sfc-dir") a.sfc_dir = next();
    else if (s == "--iau-streams") a.iau_streams = next();
    else if (s == "--iau-dir") a.iau_dir = next();
    else if (s == "--ugwp-streams") a.ugwp_streams = next();
    else if (s == "--ugwp-oro-dir") a.ugwp_oro_dir = next();
    else if (s == "--ugwp-ngw-dir") a.ugwp_ngw_dir = next();
    else if (s == "--restart-timestamp") a.restart_timestamp = next();
    else if (s == "--partition") a.partition = next();
    else if (s == "--steps") {
      a.steps = whole(s, next());
    } else if (s == "--every") {
      a.every = whole(s, next());
    } else if (s == "--write-at") {
      for (const auto& x : split(next())) a.write_at.push_back(whole(s, x));
    } else if (s == "--write-fields") {
      a.write_fields = split(next());
    }
    else if (s.rfind("--", 0) == 0) throw Error("unknown option " + s);
    else a.pos.push_back(s);
  }
  return a;
}

MpasInput load(const Args& a, const std::string& path) {
  MpasInput in = a.init ? read_mpas_init(path, a.scalars) : read_mpas_grid(path);
  for (const auto& w : in.warnings) std::cerr << "MPAS warning: " << w << "\n";
  return in;
}

void dump(MpasInput& in, const std::string& out) {
  NcFile f = NcFile::create(out, NC_64BIT_DATA);
  const Mesh& m = in.mesh;
  std::vector<std::string> names = in.source.vars_read;
  std::vector<std::string> defined;
  auto mem_dim = [&](const std::string& d) -> std::pair<std::string, std::size_t> {
    if (d == "nCells") return {"nCells_mem", static_cast<std::size_t>(m.nCells) + 1};
    if (d == "nEdges") return {"nEdges_mem", static_cast<std::size_t>(m.nEdges) + 1};
    if (d == "nVertices") return {"nVertices_mem", static_cast<std::size_t>(m.nVertices) + 1};
    return {d + "_mem", 0};
  };
  struct Item { std::string name; FieldRef ref; };
  std::vector<Item> items;
  for (const auto& n : names) {
    FieldRef r = field_ref(in, n);
    if (r.scalar_slot > 0) continue;  // written once below, as the whole var_array
    if (r.c) {
      if (std::find(defined.begin(), defined.end(), "StrLen") == defined.end()) {
        f.def_dim("StrLen", 64);
        defined.push_back("StrLen");
      }
      f.def_var(n, NC_CHAR, {"StrLen"});
      items.push_back({n, r});
      continue;
    }
    const FArray<real>* ra = r.r;
    const FArray<int>* ia = r.i;
    const std::vector<int>& ext = ra ? ra->extents() : ia->extents();
    const RegistryVar& rv = registry_var(n);
    std::vector<std::string> sp = rv.space_dims();
    if (sp.empty()) sp.push_back("ONE");
    std::vector<std::string> dims;
    for (std::size_t k = sp.size(); k-- > 0;) {
      auto [dn, len] = mem_dim(sp[k]);
      if (len == 0) len = static_cast<std::size_t>(ext[k]);
      if (std::find(defined.begin(), defined.end(), dn) == defined.end()) {
        f.def_dim(dn, len);
        defined.push_back(dn);
      }
      dims.push_back(dn);
    }
    f.def_var(n, ra ? NC_DOUBLE : NC_INT, dims);
    items.push_back({n, r});
  }
  const FArray<real>& sc = in.state.scalars;
  if (sc.allocated()) {
    f.def_dim("num_scalars_mem", static_cast<std::size_t>(sc.extent(0)));
    if (std::find(defined.begin(), defined.end(), "nVertLevels_mem") == defined.end())
      f.def_dim("nVertLevels_mem", static_cast<std::size_t>(sc.extent(1)));
    if (std::find(defined.begin(), defined.end(), "nCells_mem") == defined.end())
      f.def_dim("nCells_mem", static_cast<std::size_t>(sc.extent(2)));
    f.def_var("scalars", NC_DOUBLE, {"nCells_mem", "nVertLevels_mem", "num_scalars_mem"});
    std::string names_att;
    for (const auto& s : in.state.scalar_names) names_att += (names_att.empty() ? "" : " ") + s;
    f.put_att_text("scalars", "constituents", names_att);
  }
  f.enddef();
  if (sc.allocated()) f.put_double("scalars", std::vector<double>(sc.data(), sc.data() + sc.size()));
  for (const auto& it : items) {
    if (it.ref.c) {
      std::vector<char> v(it.ref.c->begin(), it.ref.c->end());
      v.resize(64, ' ');
      f.put_char(it.name, v);
    } else if (it.ref.r)
      f.put_double(it.name, std::vector<double>(it.ref.r->data(), it.ref.r->data() + it.ref.r->size()));
    else
      f.put_int(it.name, std::vector<int>(it.ref.i->data(), it.ref.i->data() + it.ref.i->size()));
  }
  f.close();
}

int run(int argc, char** argv) {
  if (argc < 2) throw Error("usage: cppmpas info|roundtrip|history|init|run|dump ...");
  const std::string cmd = argv[1];
  Args a = parse(argc, argv);
  if (par::size() > 1 && cmd != "run")
    throw Error("cppmpas " + cmd + " on " + std::to_string(par::size()) + " ranks: only run is ported on several ranks");
  if (!a.partition.empty() && cmd != "run") throw Error("--partition goes with run");
  if (cmd == "info") {
    if (a.pos.size() != 1) throw Error("usage: cppmpas info <file> [--init] [--scalars ...]");
    MpasInput in = load(a, a.pos[0]);
    const Mesh& m = in.mesh;
    std::cout << "file " << in.source.path << " (" << NcFile::format_name(in.source.format) << ")\n"
              << "nCells " << m.nCells << " nEdges " << m.nEdges << " nVertices " << m.nVertices << " maxEdges "
              << m.maxEdges << " maxEdges2 " << m.maxEdges2 << " vertexDegree " << m.vertexDegree << " nVertLevels "
              << m.nVertLevels << "\n"
              << "on_a_sphere " << m.on_a_sphere << " sphere_radius " << m.sphere_radius << " is_periodic "
              << m.is_periodic << "\n";
    // explicit element type: nvcc 12 cannot deduce a braced list of std::pair
    using Order = std::pair<const char*, decltype(&m.cell_order)>;
    for (auto [label, o] : std::initializer_list<Order>{{"cells", &m.cell_order}, {"edges", &m.edge_order},
                                                        {"vertices", &m.vertex_order}}) {
      std::cout << label << " local order " << (o->identity() ? "= file order" : "!= file order") << ", first:";
      for (int i = 1; i <= std::min(12, o->n()); ++i) std::cout << " " << o->local_to_file[i];
      std::cout << "\n";
    }
    std::cout << "fields read " << in.source.vars_read.size() << "\n";
  } else if (cmd == "roundtrip") {
    if (a.pos.size() != 2) throw Error("usage: cppmpas roundtrip <in> <out> [--init] [--scalars ...] [--fields ...]");
    MpasInput in = load(a, a.pos[0]);
    write_round_trip(in, a.pos[1], a.fields);
  } else if (cmd == "history") {
    if (a.pos.size() != 2 || a.fields.empty())
      throw Error("usage: cppmpas history <init> <out> --fields a,b,... [--scalars ...] [--file-id ID]");
    a.init = true;
    MpasInput in = load(a, a.pos[0]);
    HistoryOptions opt;
    opt.file_id = a.file_id;
    write_history(in, a.pos[1], a.fields, opt);
    std::cerr << "NOTE: the namelist options MPAS writes as global attributes (mpas_subdriver.F:532-557) are not "
                 "written yet\n";
  } else if (cmd == "init") {
    if (a.pos.size() != 2 || a.fields.empty())
      throw Error("usage: cppmpas init <init> <out> --fields a,b,... [--namelist file] [--scalars ...] [--file-id ID] "
                  "[--unverified]");
    a.init = true;
    InitConfig cfg = read_init_config(a.namelist);
    if (cfg.config_do_restart)
      throw Error("config_do_restart = true: init reads an input-stream file (a cold start); a restart run is "
                  "'cppmpas run' on the restart file");
    // the scalars MPAS allocates are those the namelist's packages activate (Registry.xml:1701-1748)
    const std::vector<std::string> want = active_scalars(cfg);
    if (a.scalars != want) {
      std::string w;
      for (const auto& x : want) w += (w.empty() ? "" : ",") + x;
      throw Error("--scalars must be " + w + ": the scalars the namelist activates (MPAS allocates exactly those)");
    }
    MpasInput in = load(a, a.pos[0]);
    // an array this port computes that is not yet proven against MPAS needs --unverified (CONSTITUTION.md rule 2)
    const auto& computed = init_block_computed_fields();
    const auto verified = init_block_verified_fields(in.mesh.nVertLevels, mesh_scaling_unverified(in.mesh, cfg));
    for (const auto& f : a.fields) {
      const bool is_computed = std::find(computed.begin(), computed.end(), f) != computed.end();
      if (is_computed && !a.unverified && std::find(verified.begin(), verified.end(), f) == verified.end())
        throw Error("field " + f + " is computed by a port not yet verified against MPAS output; --unverified "
                    "writes it anyway");
    }
    std::vector<std::string> log;
    atm_core_init(in.mesh, in.state, in.diag, cfg, log);
    for (const auto& l : log) std::cerr << "MPAS log: " << l << "\n";
    HistoryOptions opt;
    opt.file_id = a.file_id;
    write_history(in, a.pos[1], a.fields, opt);
  } else if (cmd == "run") {
    if (a.pos.size() != 2 || (a.steps < 0 && a.streams.empty()) || a.namelist.empty() || !a.fields.empty())
      throw Error("usage: cppmpas run <init> <outdir> --namelist file --steps N [--scalars ...] [--file-id ID] "
                  "[--every K] [--write-at N1,... --write-fields a,...]");
    // CPPMPAS_TIMERS: MPAS's timer table (core/timers.hpp), printed to stderr at the end of the run
    std::optional<timers::Scope> t_total(std::in_place, "total time");
    std::optional<timers::Scope> t_init(std::in_place, "initialize");
    a.init = true;
    // several ranks: the namelist MPAS reads on rank 0 and broadcasts must be the same on every rank before any rank
    // reads it (par::check_same_on_ranks; the other such inputs once the partition file is known)
    if (par::size() > 1) par::check_same_on_ranks(a.namelist, "the namelist " + a.namelist);
    InitConfig cfg = read_init_config(a.namelist);
    // config_start_time = 'file' reads restart_timestamp in MPAS's run directory (mpas_atm_core.F:329-334): by
    // default the namelist's directory, or the file --restart-timestamp names
    if (!a.restart_timestamp.empty()) {
      if (cfg.config_start_time != "file") throw Error("run: --restart-timestamp goes with config_start_time = 'file'");
      cfg.restart_timestamp_path = a.restart_timestamp;
    }
    // atm_simulation_clock_init (mpas_atm_core.F:341-357): the run lasts config_run_duration, or without one runs to
    // config_stop_time; without either MPAS stops with this error
    const auto clock_nml = effective_namelist(a.namelist);
    if (clock_nml.at("config_run_duration") == "none" && clock_nml.at("config_stop_time") == "none")
      throw Error("Neither config_run_duration nor config_stop_time were specified.");
    if (a.streams.empty() && clock_nml.at("config_stop_time") != "none")
      throw Error("run: config_stop_time without --streams has no verified port (--steps gives the run's length)");
#if defined(CPPMPAS_SINGLE_PRECISION)
    // the FP32 build (MPAS PRECISION=single): the lateral boundaries (RGL, RGLR: mpas842-sgl-rgl-002, rglr-002) and
    // the IAU (RGIAU, mpas842-sgl-rgiau-002) as the FP64 build's checks below allow them
#endif
    const std::vector<std::string> want = active_scalars(cfg);
    if (a.scalars != want) throw Error("--scalars must be the scalars the namelist activates");
    // several ranks: the partition file MPAS would read, config_block_decomp_file_prefix + N in the run directory
    // (mpas_block_decomp.F:107-124), and the paths ported on several ranks
    if (par::size() == 1 && !a.partition.empty())
      throw Error("run: --partition on one rank (MPAS reads no partition file with one block, mpas_block_decomp.F:304)");
    if (par::size() > 1) {
      // the rank counts of MPAS's own N-rank runs: 2 and 4 (ci/data.tsv: mpas842-dbl-*p2-001, *p4-001). The partition
      // decides each rank's its..ite (the scalar tails of the libmvec pairs), the operands of the reductions over the
      // ranks and the owner ranks of the soundings, so another count has no verified port (beyond 9 MPAS also writes
      // the partition file name and the history attribute with I2..I6, mpas_block_decomp.F:109-128,
      // mpas_subdriver.F:499-511, which write_history does not); refused here, before anything is read
      if (par::size() != 2 && par::size() != 4)
        throw Error("run on " + std::to_string(par::size()) + " ranks: only 2 and 4 ranks have a verified port");
      if (a.partition.empty())
        throw Error("run on " + std::to_string(par::size()) + " ranks: --partition FILE (config_block_decomp_file_prefix + " +
                    std::to_string(par::size()) + ") is required");
      const std::string prefix = effective_namelist(a.namelist).at("config_block_decomp_file_prefix");
      // a prefix with a directory (MPAS opens it relative to the run directory, mpas_block_decomp.F:128): no reference
      // uses one, and --partition is checked by its file name alone
      if (prefix.find('/') != std::string::npos)
        throw Error("run: config_block_decomp_file_prefix = '" + prefix + "' with a directory has no verified port");
      const std::string want_name = prefix + std::to_string(par::size());
      const std::string base = a.partition.substr(a.partition.find_last_of('/') + 1);
      if (base != want_name)
        throw Error("run: --partition " + a.partition + ": MPAS on " + std::to_string(par::size()) + " ranks reads " +
                    want_name + " (config_block_decomp_file_prefix + N)");
      par::set_partition_file(a.partition);
      // the inputs MPAS reads on rank 0 and broadcasts: the same on every rank (par::check_same_on_ranks)
      par::check_same_on_ranks(a.partition, "the partition file " + a.partition);
      for (const std::string* sp : {&a.streams, &a.lbc_streams, &a.sfc_streams, &a.iau_streams, &a.ugwp_streams})
        if (!sp->empty()) par::check_same_on_ranks(*sp, "the streams file " + *sp);
      if (effective_namelist(a.namelist).at("config_sounding_interval") != "none") {
        const std::size_t sl = a.namelist.find_last_of('/');
        const std::string sf =
            (sl == std::string::npos ? std::string(".") : a.namelist.substr(0, sl)) + "/sounding_locations.txt";
        par::check_same_on_ranks(sf, "the sounding file " + sf);
      }
      const std::pair<const char*, const std::string*> dirs[] = {{"--tables", &a.tables},
                                                                 {"--rrtmg", &a.rrtmg}, {"--thompson", &a.thompson}};
      for (const auto& [opt, dir] : dirs)
        if (!dir->empty()) par::check_same_on_ranks(*dir, std::string("the table directory ") + opt + " " + *dir);
      std::vector<std::string> unused_log;
      const phys::PhysicsConfig pcfg = phys::read_physics_config(a.namelist, cfg, unused_log);
      const std::string& suite = pcfg.config_physics_suite;
      const auto refuse = [&](const std::string& what) {
        throw Error("run on " + std::to_string(par::size()) + " ranks: " + what +
                    " is not ported on several ranks (one rank only)");
      };
      // the physics suite on several ranks: the configurations of phys::check_physics_supported_on_ranks, from an init
      // or a restart file, with --streams or (RGSSTP4's steps) --sfc-streams (the 'surface' stream's fields of each block
      // element from their global record, as the input stream's); the limited-area runs (RGLP4, RGLRP4:
      // mpas842-dbl-rgl{,r}p4-001; the lbc_in fields of each block element from its global record, the zones over the
      // owned cells, mpas_atm_time_integration.F:7836-8504) with RG's options and the IAU (RGIAUP4) with the physics
      // suite; the dycore runs (suite 'none') from an init file and from a restart file (MW's checkpoint at 00:30:06
      // that MPAS wrote on 2 and 4 ranks, mpas842-dbl-mwp{2,4}-001: the restart stream's fields of each block element
      // from their global record, mpas_atm_core.F:129-149), with the step files (--streams without the physics suite
      // has no verified port on one rank either)
      if (cfg.config_apply_lbcs && suite == "none") refuse("a limited-area run (config_apply_lbcs = true) without the physics suite");
      // without the physics suite: an LES model and the Kessler restart (SC's) have one-rank runs only (with the suite
      // the same function runs after check_physics_supported, below)
      if (suite == "none") phys::check_physics_supported_on_ranks(pcfg, par::size(), cfg.config_apply_lbcs, kGpuBuild);
    }
    // config_do_restart: <init> is the restart file, read as the restart stream (io/mpas_restart.hpp)
    RestartInput rst;
    if (cfg.config_do_restart) {
      // the physics suite (physics_namelist_check, atm_setup_packages) decides who reads the pool fields
      std::vector<std::string> unused_log;  // the messages come from the call below (pr.cfg)
      const bool with_physics =
          phys::read_physics_config(a.namelist, cfg, unused_log).config_physics_suite != "none";
      rst = read_mpas_restart(a.pos[0], a.scalars, atm_start_time_stamp(cfg), with_physics);
      for (const auto& w : rst.in.warnings) std::cerr << "MPAS warning: " << w << "\n";
    } else {
      rst.in = load(a, a.pos[0]);
    }
    MpasInput& in = rst.in;
    const std::string xtime_read = in.state.xtime;
    std::vector<std::string> log;
    // the physics configuration: physics_namelist_check runs in atm_setup_packages, before the fields are read
    phys::PhysicsRun pr;
    pr.cfg = phys::read_physics_config(a.namelist, cfg, log);
    const bool physics = pr.cfg.config_physics_suite != "none";
    // a planar mesh (on_a_sphere = NO): the dycore takes its planar branches (the deformation weights, the vector
    // operators), while the physics reads latCell / lonCell as a sphere's (init_dirs_forphys, the radiation's
    // latitudes, the soundings' nearest cell). Every physics reference runs on a sphere; MW and SC verify the planar
    // dycore without physics
    if (physics && !in.mesh.on_a_sphere)
      throw Error("run: config_physics_suite = '" + pr.cfg.config_physics_suite +
                  "' on a planar mesh (on_a_sphere = NO) has no verified port");
    // a rank with fewer than 18 owned cells: the physics' column loops over its..ite take other vectorisation
    // branches there (MPAS_to_physics' ni_p takes the scalar maxsd tail only from 18 cells, physics/
    // mpas_atmphys_interface.cpp; a rank of one cell runs no libmvec pair). MPAS's N-rank references own hundreds
    // of cells on every rank (rg_partition's sectors, the limited-area mesh's)
    if (physics && par::size() > 1 && par::comm().min_int(in.mesh.nCellsSolve()) < 18)
      throw Error("run on " + std::to_string(par::size()) + " ranks: a rank with fewer than 18 owned cells has no " +
                  "verified port with the physics suite");
    // the soundings (mpas_soundings.F) run in the diagnostics manager, which this driver calls with the physics suite
    // only; on a limited-area mesh the nearest-cell search meets the cells' missing neighbours (SD:393), a branch no
    // reference has taken
    if (pr.cfg.config_sounding_interval != "none") {
      if (!physics)
        throw Error("run: config_sounding_interval = '" + pr.cfg.config_sounding_interval +
                    "' without the physics suite has no verified port");
      if (cfg.config_apply_lbcs)
        throw Error("run: config_sounding_interval = '" + pr.cfg.config_sounding_interval +
                    "' with config_apply_lbcs = true has no verified port");
    }
    if (physics) {
      if (a.tables.empty() || a.rrtmg.empty()) throw Error("run: the physics suite needs --tables and --rrtmg");
      phys::check_physics_supported(pr.cfg);
      phys::check_physics_supported_on_ranks(pr.cfg, par::size(), cfg.config_apply_lbcs, kGpuBuild);
      if (pr.cfg.config_microp_scheme == "mp_thompson" || pr.cfg.config_microp_scheme == "mp_thompson_aerosols") {
        if (a.thompson.empty())
          throw Error("run: " + pr.cfg.config_microp_scheme + " needs --thompson DIR (its MP_THOMPSON_*_DATA.DBL tables)");
        pr.thompson_dir = a.thompson;
      } else if (!a.thompson.empty()) {
        throw Error("run: --thompson without mp_thompson or mp_thompson_aerosols");
      }
      const std::map<std::string, int> dims = {{"nLags", pr.cfg.input_soil_temperature_lag},
                                               {"nOznLevels", pr.cfg.noznlev},
                                               {"nAerLevels", pr.cfg.naerlev},
                                               {"cam_dim1", pr.cfg.camdim1},
                                               {"nMonths", pr.cfg.months},
                                               {"nSoilLevels", pr.cfg.num_soil_layers},
                                               {"nIsoLevelsT", 5},    // Registry_isobaric.xml:6-10
                                               {"nIsoLevelsZ", 13},
                                               // Registry_noahmp.xml:7-20 (nzSnowLevels = nSoilLevels+nSnowLevels)
                                               {"FIVE", 5},
                                               {"SIXTY", 60},
                                               {"nSoilComps", 8},
                                               {"nSnowLevels", 3},
                                               {"nzSnowLevels", pr.cfg.num_soil_layers + 3}};
      // a restart run reads the restart stream's pool fields instead (mpas_atm_core.F:129-149); ru_p, rw_p,
      // rt_diabatic_tend and rthdynten are the dycore's own arrays (restart_dycore_fields)
      if (cfg.config_do_restart)
        read_restart_pools(a.pos[0], in, phys::physics_packages(pr.cfg), dims,
                           {"ru_p", "rw_p", "rt_diabatic_tend", "rthdynten"});
      else
        read_input_pools(a.pos[0], in, phys::physics_packages(pr.cfg), dims);
      for (const auto& w : in.warnings) std::cerr << "MPAS warning: " << w << "\n";
      pr.table_dir = a.tables;
      // the UGWP input streams (mpas_atmphys_init.F:454-472): their files from the streams file's directory (MPAS's
      // run directory) or from --ugwp-oro-dir / --ugwp-ngw-dir
      if (pr.cfg.config_gwdo_scheme == "bl_ugwp_gwdo") {
        if (!a.streams.empty() && !a.ugwp_streams.empty()) throw Error("run: --ugwp-streams goes without --streams");
        const std::string& us = !a.streams.empty() ? a.streams : a.ugwp_streams;
        if (us.empty())
          throw Error("run: config_gwdo_scheme = 'bl_ugwp_gwdo' needs its ugwp_oro_data_in stream (--streams or --ugwp-streams)");
        const std::string sdir = us.find('/') == std::string::npos ? "." : us.substr(0, us.rfind('/'));
        auto file_of = [&](const char* name, const std::string& dir) {
          for (const auto& x : read_streams_file(us, name))
            if (x.name == name) {
              if (x.filename_template.empty() || x.filename_template.find('$') != std::string::npos)
                throw Error(std::string("run: the ") + name + " stream's filename_template has no verified port");
              return stream_file_path(dir.empty() ? sdir : dir, untimed_file_name(x.filename_template));
            }
          throw Error(std::string("run: ") + us + " has no " + name + " stream");
        };
        pr.ugwp_oro_file = file_of("ugwp_oro_data_in", a.ugwp_oro_dir);
        if (pr.cfg.config_ngw_scheme) pr.ugwp_ngw_file = file_of("ugwp_ngw_in", a.ugwp_ngw_dir);
        else if (!a.ugwp_ngw_dir.empty()) throw Error("run: --ugwp-ngw-dir without config_ngw_scheme = true");
      } else if (!a.ugwp_streams.empty() || !a.ugwp_oro_dir.empty() || !a.ugwp_ngw_dir.empty()) {
        throw Error("run: --ugwp-streams / --ugwp-oro-dir / --ugwp-ngw-dir without config_gwdo_scheme = 'bl_ugwp_gwdo'");
      }
#if defined(CPPMPAS_SINGLE_PRECISION)
      // MPAS single reads RRTMG_LW_DATA / RRTMG_SW_DATA and reduces them in single precision: CPPWRF's real*4 images
      pr.rrtmg_lw_tables = a.rrtmg + "/rrtmg_lw_tables_r4.bin";
      pr.rrtmg_sw_tables = a.rrtmg + "/rrtmg_sw_tables_r4.bin";
#else
      pr.rrtmg_lw_tables = a.rrtmg + "/rrtmg_lw_tables.bin";
      pr.rrtmg_sw_tables = a.rrtmg + "/rrtmg_sw_tables.bin";
#endif
    }
    // the lbc_in stream (mpas_atm_bdy_checks, mpas_atm_boundaries.F:852-868, runs in atm_core_init: the stream's
    // interval is checked here, before it)
    LbcFields lbc;
    if (cfg.config_apply_lbcs) {
      // a restart re-reads the boundary records at the restart time (core_atmosphere/atm_boundaries.hpp)
      check_lbc_restart_supported(cfg.config_do_restart, pr.cfg.config_physics_suite);
      check_lbc_physics_supported(pr.cfg.config_physics_suite,
                                  {{"config_microp_scheme", pr.cfg.config_microp_scheme},
                                   {"config_convection_scheme", pr.cfg.config_convection_scheme},
                                   {"config_pbl_scheme", pr.cfg.config_pbl_scheme},
                                   {"config_gwdo_scheme", pr.cfg.config_gwdo_scheme},
                                   {"config_radt_lw_scheme", pr.cfg.config_radt_lw_scheme},
                                   {"config_radt_sw_scheme", pr.cfg.config_radt_sw_scheme},
                                   {"config_radt_cld_scheme", pr.cfg.config_radt_cld_scheme},
                                   {"config_sfclayer_scheme", pr.cfg.config_sfclayer_scheme},
                                   {"config_lsm_scheme", pr.cfg.config_lsm_scheme}},
                                  in.state.scalar_names);
      check_lbc_options_supported({{"config_oml1d = true", pr.cfg.config_oml1d},
                                   {"config_microp_re = true", pr.cfg.config_microp_re},
                                   {"config_sst_update = true", pr.cfg.config_sst_update},
                                   {"config_sstdiurn_update = true", pr.cfg.config_sstdiurn_update},
                                   {"config_deepsoiltemp_update = true", pr.cfg.config_deepsoiltemp_update},
                                   {"config_radtlw_interval /= '00:30:00'", pr.cfg.config_radtlw_interval != "00:30:00"},
                                   {"config_radtsw_interval /= '00:30:00'", pr.cfg.config_radtsw_interval != "00:30:00"},
                                   {"config_bucket_update /= 'none'", pr.cfg.config_bucket_update != "none"},
                                   {"config_conv_interval /= 'none'", pr.cfg.config_conv_interval != "none"},
                                   {"config_pbl_interval /= 'none'", pr.cfg.config_pbl_interval != "none"},
                                   {"config_sfc_albedo = false", !pr.cfg.config_sfc_albedo},
                                   {"config_sfc_snowalbedo = false", !pr.cfg.config_sfc_snowalbedo},
                                   {"config_ysu_pblmix = true", pr.cfg.config_ysu_pblmix},
                                   {"config_radt_cld_overlap /= 'maximum_random'",
                                    pr.cfg.config_radt_cld_overlap != "maximum_random"},
                                   {"config_radt_cld_dcorrlen /= 'constant'", pr.cfg.config_radt_cld_dcorrlen != "constant"},
                                   {"config_microphysics_top /= 45000", pr.cfg.config_microphysics_top != 45000.0},
                                   {"config_n_microp /= 1", pr.cfg.config_n_microp != 1},
                                   {"config_greeness_update /= '24:00:00'", pr.cfg.config_greeness_update != "24:00:00"},
                                   {"a config_mynn_* option other than its default",
                                    pr.cfg.config_mynn_tkeadvect || pr.cfg.config_mynn_closure != 2.5 ||
                                        pr.cfg.config_mynn_tkebudget != 0 || pr.cfg.config_mynn_cloudpdf != 2 ||
                                        pr.cfg.config_mynn_mixlength != 2 || pr.cfg.config_mynn_stfunc != 1 ||
                                        pr.cfg.config_mynn_topdown != 0 || pr.cfg.config_mynn_scaleaware != 1 ||
                                        pr.cfg.config_mynn_dheat_opt != 1 || pr.cfg.config_mynn_edmf != 1 ||
                                        pr.cfg.config_mynn_edmf_dd != 0 || pr.cfg.config_mynn_edmf_mom != 0 ||
                                        pr.cfg.config_mynn_edmf_tke != 0 || pr.cfg.config_mynn_edmf_output != 0 ||
                                        pr.cfg.config_mynn_mixscalars != 1 || pr.cfg.config_mynn_mixclouds != 1 ||
                                        pr.cfg.config_mynn_mixqt != 0}});
      const std::string& ls = !a.streams.empty() ? a.streams : a.lbc_streams;
      if (!a.streams.empty() && !a.lbc_streams.empty()) throw Error("run: --lbc-streams goes without --streams");
      if (ls.empty()) throw Error("run: config_apply_lbcs = true needs the lbc_in stream (--streams or --lbc-streams)");
      const real dt0 = cfg.config_dt;
      if (!(dt0 > 0.0) || dt0 != static_cast<real>(static_cast<long long>(dt0)))
        throw Error("run: config_apply_lbcs = true needs a whole-second config_dt");
      setup_lbc_stream(lbc, ls, in.state.xtime.substr(0, 19), static_cast<long long>(dt0), cfg.config_do_restart);
      if (!a.lbc_dir.empty()) lbc.dir = a.lbc_dir;
      in.pools.packages.on.insert("limited_area");  // mpas_atm_core_interface.F:160-168
    } else if (!a.lbc_streams.empty() || !a.lbc_dir.empty()) {
      throw Error("run: --lbc-streams / --lbc-dir without config_apply_lbcs = true");
    }
    // without the physics suite: the physics options it leaves unread at MW's, JW's and SC's values only (after the
    // limited-area checks, which refuse an LBC run without the suite first)
    if (!physics) phys::check_physics_supported(pr.cfg);
    // the periodic 'surface' stream of config_sst_update (its input_interval defines the physics' sfcbdy alarm,
    // MG:556-565, in physics_run_init)
    SurfaceStream surf;
    const bool sst_update = physics && pr.cfg.config_sst_update;
    if (pr.cfg.config_sst_update && !physics)
      throw Error("run: config_sst_update = true without the physics suite has no verified port");
    if (sst_update) {
      if (!a.streams.empty() && !a.sfc_streams.empty()) throw Error("run: --sfc-streams goes without --streams");
      const std::string& ss = !a.streams.empty() ? a.streams : a.sfc_streams;
      if (ss.empty()) throw Error("run: config_sst_update = true needs the 'surface' stream (--streams or --sfc-streams)");
      const real dt0 = cfg.config_dt;
      if (!(dt0 > 0.0) || dt0 != static_cast<real>(static_cast<long long>(dt0)))
        throw Error("run: config_sst_update = true needs a whole-second config_dt");
      surf = make_surface_stream(ss, a.sfc_dir, in.pools.packages, static_cast<long long>(dt0));
      pr.surface_input_interval = surf.spec.input_interval;
    } else if (!a.sfc_streams.empty() || !a.sfc_dir.empty()) {
      throw Error("run: --sfc-streams / --sfc-dir without config_sst_update = true");
    }
    // config_IAU_option /= 'off': the package 'iau' (mpas_atm_core_interface.F:145-155) and the 'iau' stream, read in
    // atm_core_init before atm_mpas_init_block at the clock's current time (mpas_atm_core.F:222-233; atm_iau.hpp)
    IauFields iau;
    iau.option = clock_nml.at("config_iau_option");
    iau.window = std::strtod(clock_nml.at("config_iau_window_length_s").c_str(), nullptr);
    if (iau.option != "off") {
      check_iau_supported(iau.option, iau.window, pr.cfg.config_physics_suite, cfg.config_apply_lbcs);
      if (!a.streams.empty() && !a.iau_streams.empty()) throw Error("run: --iau-streams goes without --streams");
      const std::string& is = !a.streams.empty() ? a.streams : a.iau_streams;
      if (is.empty()) throw Error("run: config_IAU_option = '" + iau.option + "' needs the 'iau' stream (--streams or "
                                  "--iau-streams)");
      if (!in.pools.packages.on.count("iau")) throw Error("run: the package 'iau' is not active");  // physics_packages
      read_iau_stream(is, a.iau_dir, in.mesh, in.pools.packages, in.state.scalar_names, in.state.xtime.substr(0, 19),
                      iau);
    } else if (!a.iau_streams.empty() || !a.iau_dir.empty()) {
      throw Error("run: --iau-streams / --iau-dir without config_IAU_option = 'on'");
    }
    // the dycore's refusals before atm_core_init runs its geometry on the mesh (a vertexDegree, an nVertLevels or a
    // dycore option set they refuse must not reach atm_init's code first); again below with config_len_disp as
    // atm_core_init leaves it (the check reads it only for being finite)
    check_mesh_density_supported(read_dycore_config(a.namelist, cfg), in.mesh);
    check_dycore_supported(read_dycore_config(a.namelist, cfg), in.mesh, in.state);
    check_model_top_supported(read_dycore_config(a.namelist, cfg), in.mesh);
    atm_core_init(in.mesh, in.state, in.diag, cfg, log);
    if (cfg.config_apply_lbcs)
      log.push_back(" - Input interval for 'lbc_in' stream = '" + std::to_string(lbc.interval) + " s'");
    pr.cfg.config_len_disp = cfg.config_len_disp;  // as atm_core_init left it (mpas_atm_core.F:155-201)
    const DycoreConfig dcfg = read_dycore_config(a.namelist, cfg);
    check_dycore_supported(dcfg, in.mesh, in.state);  // before any file is written
    if (physics) {
      // the physics drivers' dx_p = len_disp / meshDensity**0.25 over every rank's owned cells: a variable-resolution
      // mesh and New Tiedtke's 15 km (phys::check_physics_on_mesh; the scalar pow decides only a refusal)
      int varres = 0;
      real min_dx = std::numeric_limits<real>::infinity();
      for (int iCell = 1; iCell <= in.mesh.nCellsSolve(); ++iCell) {
        if (in.mesh.meshDensity(iCell) != 1.0) varres = 1;
#if defined(CPPMPAS_SINGLE_PRECISION)
        // the drivers' own float dx_p: the scalar powf (convection's other schemes, PBL, GWDO, surface layer, UGWP)
        // or the 4-lane _ZGVbN4vv_powf of driver_convection and the cloud fraction, whichever is smaller. A dx in
        // double rounded to float can be one float above 15 km where the lane gives one below (len_disp 240037.5,
        // meshDensity 65576.9609: 15000.001 against 14999.999), New Tiedtke's dx < dxref branch no reference runs
        const real d = in.mesh.meshDensity(iCell);
        min_dx = std::min({min_dx, cfg.config_len_disp / libm::pow(d, real(0.25)),
                           cfg.config_len_disp / libm::mvec_pow(d, real(0.25))});
#else
        min_dx = std::min(min_dx, real(cfg.config_len_disp / libm::pow(in.mesh.meshDensity(iCell), 0.25)));
#endif
      }
      phys::check_physics_on_mesh(pr.cfg, par::comm().max_int(varres) != 0, par::comm().min_real(min_dx));
    }
    // the input stream, too, is read at the start time (the restart reader checks its own)
    if (!cfg.config_do_restart) check_stream_time(a.pos[0], xtime_read, atm_start_time_stamp(cfg));
    DycoreFields f;
    allocate_dycore_fields(in.mesh, in.state, f);
    if (cfg.config_apply_lbcs) {
      allocate_lbc_fields(in.mesh, in.state.scalar_names, lbc);
      f.lbc = &lbc;
    }
    if (iau.option != "off") f.iau = &iau;
    if (cfg.config_do_restart) restart_dycore_fields(rst, f);
    const std::string start = in.state.xtime.substr(0, 19);
    int itimestep = 1;
    phys::DycorePhysicsArrays pa;
    if (physics) {
      phys::physics_compatibility_check(pr.cfg, in.mesh, in.pools);  // mpas_atm_core.F:1597-1603
      phys::physics_core_init(pr, in.mesh, in.state, in.diag, in.pools, start, log);  // mpas_atm_core.F:565-597
      // the drivers' column-length and ozone-table refusals and CAM's co2 years, before step 0 is written (the
      // drivers would stop at their first call, after it): OZONE_PLEV.TBL's pin is read by physics_core_init
      {
        const auto pin = in.pools.r.find("pin");
        const real* pin_v = pin != in.pools.r.end() && pin->second.allocated() ? pin->second.data() : nullptr;
        const int noz = in.pools.dims.count("nOznLevels") ? in.pools.dims.at("nOznLevels") : 0;
        phys::check_physics_levels(pr.cfg, in.mesh.nVertLevels, noz, pin_v, kGpuBuild);
        if (pr.cfg.config_radt_lw_scheme == "rrtmg_lw") {
          // MPAS_to_physics (PI:494-506) top interface pressure and module_ra_rrtmg.cpp lw_nlayers (LW 11822)
          const int kte = in.mesh.nVertLevels, n = in.mesh.nCellsSolve();
          int max_nl = kte + 1;
          for (int i = 1; i <= n; ++i) {
            const real z0 = in.mesh.zgrid(kte + 1, i);
            const real z1 = real(0.5) * (in.mesh.zgrid(kte + 1, i) + in.mesh.zgrid(kte, i));
            const real z2 = real(0.5) * (in.mesh.zgrid(kte, i) + in.mesh.zgrid(kte - 1, i));
            const real w1 = (z0 - z2) / (z1 - z2), w2 = real(1.) - w1;
            const real p1 = in.diag.pressure_p(kte, i) + in.diag.pressure_base(kte, i);
            const real p2 = in.diag.pressure_p(kte - 1, i) + in.diag.pressure_base(kte - 1, i);
            if (!(p1 > real(0.)) || !(p2 > real(0.))) continue;
            const real ptop = libm::mvec_lane(i - 1, n)
                                  ? libm::mvec_exp(w1 * libm::mvec_log(p1) + w2 * libm::mvec_log(p2))
                                  : libm::exp(w1 * libm::log(p1) + w2 * libm::log(p2));
            const real r = (ptop / real(100.)) / real(4.);
            const int add = !std::isfinite(r) || r > real(128.) ? 129 : std::max(static_cast<int>(std::lround(r)), 1);
            max_nl = std::max(max_nl, kte + add);
          }
          phys::check_rrtmg_lw_layers(pr.cfg, par::comm().max_int(max_nl));
        }
        phys::check_cam_co2_year(pr.cfg, std::stoi(start.substr(0, 4)));
        // after the drivers' own level refusals: the column heights the drivers read past their arrays at
        // (phys::check_physics_column_heights)
        double max_bottom_dz = 0., min_h_ktem2 = std::numeric_limits<double>::infinity();
        const int kz = in.mesh.nVertLevels - 2;
        for (int iCell = 1; iCell <= in.mesh.nCellsSolve(); ++iCell) {
          const double z1 = in.mesh.zgrid(1, iCell);
          max_bottom_dz = std::max(max_bottom_dz, double(in.mesh.zgrid(2, iCell)) - z1);
          if (kz >= 1) min_h_ktem2 = std::min(min_h_ktem2, double(in.mesh.zgrid(kz, iCell)) - z1);
        }
        phys::check_physics_column_heights(pr.cfg, par::comm().max_real(max_bottom_dz),
                                           par::comm().min_real(min_h_ktem2));
      }
      pa.rthdynten = &f.rthdynten;
      pa.tend_ru_physics = &f.tend_ru_physics;
      pa.tend_rtheta_physics = &f.tend_rtheta_physics;
      pa.tend_rho_physics = &f.tend_rho_physics;
      pa.tend_scalars = &f.tend_scalars;
      pa.rt_diabatic_tend = &f.rt_diabatic_tend;
      Mesh& mesh = in.mesh;
      RegistryPools& pools = in.pools;
      f.phys.get_tend = [&](const State& s, Diag& d, DycoreFields& ff) {
        phys::physics_get_tend_for_dynamics(pr, mesh, s, d, pools, ff.rho_zz2, pa);
      };
      f.phys.dyn_tend_for_convection = [&](const State& s, DycoreFields& ff, real dt) {
        phys::dynamics_tendencies_for_convection(pr, mesh, s, pools, ff.scalars2, ff.theta_m2, dt,
                                                 dcfg.config_monotonic, pa);
      };
      f.phys.microphysics = [&](State& s, Diag& d, DycoreFields& ff) {
        phys::microphysics_for_dynamics(pr, mesh, s, d, pools, ff.theta_m2, ff.rho_zz2, ff.scalars2, ff.w2, itimestep,
                                        pa);
      };
    } else {
      microphysics_init(a.namelist, in.mesh, dcfg.config_dt, f.mp);  // mpas_atm_core.F:565-597 (SC: Kessler)
      // a restart: the restart stream's rainnc (diag_physics, package mp_kessler_in; Registry.xml:714, 2616-2618),
      // the accumulation Kessler continues
      if (cfg.config_do_restart && f.mp.active)
        read_registry_field(NcFile::open_read(a.pos[0]), in.mesh, "rainnc", f.mp.rainnc);
    }
    for (const auto& l : log) std::cerr << "MPAS log: " << l << "\n";
    log.clear();
    // the init's GOCART aerosols (nwfa or nifa not zero, kept by init_thompson_aerosols_forMPAS): verified with
    // mesoscale_reference on one rank (RGTHAG) and on 4 ranks (RGTHAGP4) and with convection_permitting (RGCPTHAG),
    // each also restarted from its own checkpoint. A restart run cannot tell the GOCART aerosols from MPAS's profiles
    // (init_thompson_aerosols_forMPAS returns before its test, mpas_atmphys_init_microphysics.F:140-142), so the
    // configurations a restart accepts are those of both. On 2 ranks, on another rank count and with
    // convection_permitting on several ranks mp_thompson_aerosols is refused before (check_physics_supported_on_ranks).
    // The FP32 build has a single-precision reference with the GOCART aerosols on 4 ranks only (RGTHAGP4,
    // mpas842-sgl-rgthagp4-001; on one rank only RGTHA / RGCPTHA's profiles, mpas842-sgl-rgtha-002, rgcpcfttha-002):
    // on one rank they are refused. The GPU build has no GPU run of RGCPTHAG
    if (physics && pr.gocart_aerosols) {
#if defined(CPPMPAS_SINGLE_PRECISION)
      if (par::size() == 1)
        throw Error("run: mp_thompson_aerosols with the init's GOCART aerosols (nwfa or nifa not zero) on one rank has "
                    "no verified port in the FP32 build (MPAS PRECISION=single)");
#endif
      if (kGpuBuild && pr.cfg.config_physics_suite == "convection_permitting")
        throw Error("run: mp_thompson_aerosols with the init's GOCART aerosols and convection_permitting (RGCPTHAG) has "
                    "no verified port in the GPU build (no GPU run)");
    }
    // a restart in those two configurations from a checkpoint of a GOCART cold start (made where it is accepted): the
    // checkpoint's nwfa2d is not the profile's (phys::aerosol_emission_profile_ratio; a profile's checkpoint gives the
    // ratio of two densities of the lowest level, a climatology a ratio of aerosol numbers). The bounds 1/2 .. 2 only
    // tell the two apart: RGTHA's and RGCPTHA's profile checkpoints restart in them
    {
#if defined(CPPMPAS_SINGLE_PRECISION)
      const bool fp32_one_rank = par::size() == 1;
#else
      const bool fp32_one_rank = false;
#endif
      if (physics && cfg.config_do_restart && pr.cfg.config_microp_scheme == "mp_thompson_aerosols" &&
          (fp32_one_rank || (kGpuBuild && pr.cfg.config_physics_suite == "convection_permitting"))) {
        double rmin = 0., rmax = 0.;
        phys::aerosol_emission_profile_ratio(in.mesh.nCellsSolve(), in.mesh.zgrid.cview(), in.mesh.zz.cview(),
                                             in.mesh.areaCell.cview(), in.state.rho_zz.cview(),
                                             in.pools.R("nwfa2d").cview(), rmin, rmax);
        if (!(rmin >= 0.5 && rmax <= 2.))
          throw Error("run: a restart with mp_thompson_aerosols from a checkpoint whose nwfa2d is not that of MPAS's "
                      "aerosol profiles (the init's GOCART aerosols: nwfa2d over the profile's is " +
                      std::to_string(rmin) + " .. " + std::to_string(rmax) + ") has no verified port in this build " +
                      "and rank count (as the GOCART cold start)");
      }
    }
    // the microphysics top below the model top (mp_top_level < nVertLevels, physics_init IN:202-212: a model top
    // above config_microphysics_top): the Thompson drivers' levels above mp_top_level (PI:938-946, 1000-1014,
    // 1089-1101; mpas_atmphys_microphysics_thompson.cpp) have no run; RGMPT verifies the branch with WSM6 only
    if (physics &&
        (pr.cfg.config_microp_scheme == "mp_thompson" || pr.cfg.config_microp_scheme == "mp_thompson_aerosols") &&
        pr.mp_top_level < in.mesh.nVertLevels)
      throw Error("run: " + pr.cfg.config_microp_scheme + " with mp_top_level " + std::to_string(pr.mp_top_level) +
                  " below nVertLevels " + std::to_string(in.mesh.nVertLevels) +
                  " (config_microphysics_top below the model top) has no verified port");
    std::vector<std::string> fields = {"xtime", "Time", "u", "w", "rho_zz", "theta_m", "rho", "theta", "pressure_p"};
    for (const auto& sn : in.state.scalar_names) fields.push_back(sn);
    if (a.write_at.empty() != a.write_fields.empty()) throw Error("--write-at and --write-fields go together");
    for (long n : a.write_at)
      if (n > a.steps) throw Error("--write-at " + std::to_string(n) + " is after the last step");
    // the dycore's arrays of the diag / tend / tend_physics pools (Registry names)
    in.held = {{"ru_p", &f.ru_p}, {"rw_p", &f.rw_p}, {"rt_diabatic_tend", &f.rt_diabatic_tend},
               {"rthdynten", &f.rthdynten}, {"rtheta_pp", &f.rtheta_pp}, {"rho_pp", &f.rho_pp}};
    if (!physics && f.mp.active) in.held["rainnc"] = &f.mp.rainnc;  // Kessler's (atm_microphysics.hpp)
    // the --write-at files' refusals before the run (io/mpas_writer.hpp check_history_request: a field without a
    // port, a field named twice, an input-file attribute without a verified port, ...), not at the first --write-at
    // step after the start; and t_isobaric / meanT_500_300 without a field that fills the temperature array they
    // read (IS:973-990, isobaric_diagnostics_compute's refusal at a write)
    HistoryOptions write_opt;
    write_opt.nprocs = par::size();
    if (!a.write_fields.empty()) check_history_request(in, a.write_fields, write_opt);
    if (physics && !a.write_at.empty() &&
        diag::isobaric_reads_unset_temperature([&](const std::string& n) {
          return std::find(a.write_fields.begin(), a.write_fields.end(), n) != a.write_fields.end();
        }))
      throw Error("run: --write-fields with t_isobaric / meanT_500_300 but no temperature_*hPa, relhum_*hPa, "
                  "dewpoint_*hPa or mslp field: MPAS's isobaric diagnostics read their uninitialised temperature array "
                  "(IS:973-990); no verified port");
    // --streams: MPAS's output streams (io/mpas_streams.hpp) written as atm_core_run writes them
    // (mpas_atm_core.F:625-919), with the namelist options as global attributes (mpas_subdriver.F:532-557)
    const bool streams_mode = !a.streams.empty();
    // a --write-at file stands for an output stream that rings when no --streams run writes (the diagnostics manager
    // below asks --write-fields alone); with --streams the diagnostics would be computed for the streams' fields only
    if (streams_mode && !a.write_at.empty())
      throw Error("run: --write-at with --streams has no verified port (the diagnostics are computed for the streams' "
                  "fields only)");
    // without --streams no diagnostics alarm is defined (physics_run_init's, from the output and diagnostics streams'
    // intervals, MG:615-645), so l_diags never rings: the WSM6 / Thompson drivers' compute_relhum and radar
    // reflectivity (DRV:467-482) never run, and relhum, relhum_*hPa (interpolated from it) and refl10cm* would be
    // written as the input's or as zeros after the start. MPAS computes them before every diagnostics write
    if (physics && !streams_mode)
      for (long n : a.write_at)
        if (n > 0)
          for (const auto& w : a.write_fields)
            if (w == "relhum" || w.rfind("relhum_", 0) == 0 || w.rfind("refl10cm", 0) == 0)
              throw Error("run: --write-fields " + w + " at --write-at " + std::to_string(n) +
                          " (after the start) without --streams has no verified port (it is computed when the "
                          "diagnostics alarm rings, l_diags, which only a --streams run defines)");
    StreamManager sm;
    // every stream MPAS writes, the reference's step ("bisection") stream included, carries the namelist options as
    // global attributes after mesh_spec (add_stream_attributes, mpas_subdriver.F:532-557)
    std::vector<std::pair<std::string, std::pair<std::string, std::string>>> config_atts;
    for (const auto& na : namelist_attributes(a.namelist)) {
      std::string v = na.value;
      // physics_namelist_check (atm_setup_packages) runs before add_stream_attributes: the resolved schemes ('off'
      // for config_physics_suite = 'none', mpas_atmphys_control.F:180-190)
      const std::map<std::string, const std::string*> resolved = {
          {"config_microp_scheme", &pr.cfg.config_microp_scheme},
          {"config_convection_scheme", &pr.cfg.config_convection_scheme},
          {"config_lsm_scheme", &pr.cfg.config_lsm_scheme},
          {"config_pbl_scheme", &pr.cfg.config_pbl_scheme},
          {"config_gwdo_scheme", &pr.cfg.config_gwdo_scheme},
          {"config_radt_cld_scheme", &pr.cfg.config_radt_cld_scheme},
          {"config_radt_lw_scheme", &pr.cfg.config_radt_lw_scheme},
          {"config_radt_sw_scheme", &pr.cfg.config_radt_sw_scheme},
          {"config_sfclayer_scheme", &pr.cfg.config_sfclayer_scheme}};
      if (auto it = resolved.find(na.name); it != resolved.end()) v = *it->second;
      config_atts.push_back({na.name, {na.type, v}});
    }
    HistoryOptions stream_opt;
    stream_opt.file_id = a.file_id;
    stream_opt.nprocs = par::size();
    stream_opt.config_atts = config_atts;
    if (streams_mode) {
      if (!physics) throw Error("run --streams: only the physics suite's runs have a verified port of the streams");
      sm = make_stream_manager(read_streams_file(a.streams), in.pools.packages, in.state.scalar_names,
                               cfg.config_do_restart, sst_update);
      // MG:615-645: the physics diagnostics alarm from the 'output' and 'diagnostics' streams' output intervals
      const OutputStream* out = sm.find("output");
      const OutputStream* dia = sm.find("diagnostics");
      if (!out) throw Error("run --streams: MPAS's physics_run_init reads the 'output' stream's interval (MG:615)");
      long long step = 0;
      if (out->spec.output_interval != "none") {
        step = interval_seconds(out->spec.output_interval);
        if (dia && dia->spec.output_interval != "none")
          step = std::min(step, interval_seconds(dia->spec.output_interval));
      } else if (dia && dia->spec.output_interval != "none") {
        step = interval_seconds(dia->spec.output_interval);
      }
      if (step > 0) {
        pr.diag_alarm.defined = true;
        pr.diag_alarm.ring = 0;
        pr.diag_alarm.interval = step;
      }
      // the clock runs from the start to the stop time (atm_simulation_clock_init, mpas_atm_core.F:338-357) and
      // atm_core_run steps until mpas_is_clock_stop_time (:723; mpas_timekeeping.F:280-302: currTime >= stopTime)
      const std::string& run_duration = clock_nml.at("config_run_duration");
      const std::string& stop_time = clock_nml.at("config_stop_time");
      long long dur = 0;
      if (run_duration != "none") {  // :341-350: the clock takes the duration
        dur = interval_seconds(run_duration);
        // :345-350: a stop time that disagrees is only a warning, and MPAS keeps the duration; verified (RGLY's
        // restart run) only when the two agree
        if (stop_time != "none" && seconds_between(start, stop_time) != dur)
          throw Error("run --streams: config_run_duration and config_stop_time are inconsistent (MPAS warns and uses "
                      "config_run_duration; that case has no verified port)");
      } else {  // :351-353: the clock with the stop time (RGLY's forecast)
        dur = seconds_between(start, stop_time);
        if (dur <= 0)
          throw Error("run --streams: config_stop_time is not after the start time (a clock that runs no step or "
                      "backwards has no verified port)");
      }
      const long long dts = static_cast<long long>(dcfg.config_dt);
      if (static_cast<real>(dts) != dcfg.config_dt || dur % dts != 0)
        throw Error(run_duration != "none"
                        ? "run --streams: config_run_duration is not a whole number of time steps"
                        : "run --streams: config_stop_time is not a whole number of time steps after the start "
                          "(MPAS's last step past it has no verified port)");
      if (a.steps >= 0 && a.steps != dur / dts)
        throw Error("run --streams: --steps differs from config_run_duration / config_dt");
      a.steps = dur / dts;
      // the file names of every write of the run (the alarms as write_step rings and resets them): a name that a
      // stream gives twice (a template without the time, or coarser than the output interval) is the file MPAS has
      // open, and it writes the next record there (mpas_stream_manager.F:3268 false, :3346 nRecords + 1); a name
      // another stream gave first exists, and the default clobber_mode never_modify leaves it (:3268-3315). Neither
      // has a verified port: refused before anything is written
      {
        std::vector<OutputStream> sim = sm.outputs;
        std::map<std::string, std::string> given;  // file name -> the stream that writes it first
        std::set<std::string> checked;              // the streams whose fields were checked
        for (long long n = 0; n <= a.steps; ++n) {
          const long long c = n * dts;
          for (const auto& o : sim) {
            if (!o.ringing(c)) continue;
            // the fields of a stream that writes in this run: a field without a port, a pool field outside MPAS's
            // default streams that no port holds, a persistence="scratch" field (io/mpas_reader.hpp
            // check_field_writable)
            // (and the other refusals of its file's write, io/mpas_writer.hpp check_history_request): a stream that
            // writes no field (every field of an inactive package, skipped by make_stream_manager) is refused by name
            if (checked.insert(o.spec.name).second) {
              if (o.fields.empty())
                throw Error("run --streams: stream '" + o.spec.name + "' writes at " + add_seconds(start, c) +
                            " but none of its fields is active in this run (every one belongs to an inactive package): "
                            "a file without fields has no verified port");
              check_history_request(in, o.fields, stream_opt);
            }
            const std::string name =
                expand_filename(o.spec.filename_template, add_seconds(start, c / o.interval * o.interval));
            if (const auto [it, fresh] = given.emplace(name, o.spec.name); !fresh)
              throw Error("run --streams: stream '" + o.spec.name + "' writes " + name + " at " + add_seconds(start, c) +
                          ", a file " + (it->second == o.spec.name ? "it" : "stream '" + it->second + "'") +
                          " wrote before in this run (MPAS appends a record or leaves the file): no verified port");
          }
          // the isobaric diagnostics of this write (mpas_atm_diag_compute asks field_will_be_written of the ringing
          // streams): t_isobaric / meanT_500_300 without a field that fills the temperature array they read
          if (diag::isobaric_reads_unset_temperature([&](const std::string& f) {
                for (const auto& o : sim)
                  if (o.ringing(c) && std::find(o.fields.begin(), o.fields.end(), f) != o.fields.end()) return true;
                return false;
              }))
            throw Error("run --streams: the streams written at " + add_seconds(start, c) +
                        " have t_isobaric / meanT_500_300 but no temperature_*hPa, relhum_*hPa, dewpoint_*hPa or mslp "
                        "field: MPAS's isobaric diagnostics read their uninitialised temperature array (IS:973-990); "
                        "no verified port");
          for (auto& o : sim)
            if (o.ringing(c)) o.reset(c);
        }
      }
    }
    // The calendar as the physics reads it (core/mpas_timekeeping.hpp, physics_timetracker MG:199-213). The year-end
    // references (cppmpas-data ci/rgye, ci/rgsstye, ci/rgovlelye: RGYE, RGCPYE, RGCPNMPYE, RGCAMYE and RGSSTYE from
    // 2024-12-30 into 2025, RGOVLELYE from 2025-01-01) take the date branches of December and January: the monthly
    // climatologies' months 12 and 1 (DT:152-225), the ozone climatologies' year wrap and leap day (OZ:279-312 with
    // getfactors CS:2528-2611; CAM's RC:917-986, 1043-1103), CAM's CO2 pair of the next year and xtime_s modulo one
    // day (RL:549-570, RS:651-674: forecasts past 24:00 and 48:00), Noah-MP's year length and phenology months
    // (DM:107-117, PhenologyMainMod.F90:70-91), the deep-soil end of the year (US:554-561), the surface file across
    // the year, the McICA decorrelation length's juldat <= 181 (RL:858-862). The julian day of a physics step
    // (MG:205-212 with s_n / s_d = 0: whole-second dt)
    const long long step_s = static_cast<long long>(dcfg.config_dt);
    auto curr_julday = [](const std::string& ts) {
      const real utc_h = real(std::stoi(ts.substr(11, 2))) + real(std::stoi(ts.substr(14, 2))) / real(60.0) +
                         real(std::stoi(ts.substr(17, 2))) / real(3600.0);
      return real(day_of_year(ts) - 1) + utc_h / real(24.0);
    };
    // Without a reference: a year divisible by 100 (the calendar's century rule, mpas_timekeeping.F:2187-2205, in
    // the day of the year, the radiation's julian day and the deep-soil year; Noah-MP's own year length, DM:107-117),
    // and a common year from its February 16 after a leap year in the same run: get_julgmt's mmd is a saved variable
    // (DT:61-62, data statement), so once monthly_interp_to_date has seen a leap year the middles of March ..
    // December of a later year are a day late (the interval of February and March from February 16). The run's
    // times from the start to the last physics step, sampled once a day
    const std::string ye_set = physics ? phys::year_end_set(pr.cfg) : "";
    const bool cam_rad = physics && (pr.cfg.config_radt_lw_scheme == "cam_lw" || pr.cfg.config_radt_sw_scheme == "cam_sw");
    if (physics) {
      const long long last = std::max<long long>(a.steps - 1, 0) * step_s;
      bool leap_seen = false;
      for (long long t = 0;; t = std::min(t + 86400, last)) {
        const std::string ts = add_seconds(start, t);
        const int year = std::stoi(ts.substr(0, 4)), month = std::stoi(ts.substr(5, 2)), day = std::stoi(ts.substr(8, 2));
        if (year % 100 == 0)
          throw Error("run: a physics run that reaches " + ts +
                      " (a year divisible by 100: the calendar's century rule) has no verified port");
        if (is_leap_year(year))
          leap_seen = true;
        else if (leap_seen && (month > 2 || (month == 2 && day >= 16)))
          throw Error("run: a physics run that reaches " + ts +
                      " after a leap year (get_julgmt's saved February in monthly_interp_to_date) has no verified port");
        // December 14 .. January 17 (the climatologies' December-January interpolation and year wrap; the window of
        // 1.1): only the configurations a year-end reference runs, on one rank without lateral boundaries
        // (phys::year_end_set: RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE; their restarts included)
        if (((month == 12 && day >= 14) || (month == 1 && day <= 17)) &&
            (ye_set.empty() || (ye_set == "RGOVLELYE" && month == 12) || par::size() != 1 || cfg.config_apply_lbcs))
          throw Error("run: a physics run that reaches " + ts + " (December 14 .. January 17) in a configuration no "
                      "year-end reference runs (RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE: one rank, global mesh) "
                      "has no verified port");
        // Noah-MP's phenology south of the equator wraps its months 12 and 1 from June 16 to July 17
        // (PhenologyMainMod.F90:73-87: dveg 1, 3, 4); RGCPNMPYE takes the wrap in the north only
        if (pr.cfg.config_lsm_scheme == "sf_noahmp" &&
            (pr.cfg.noahmp.dveg == 1 || pr.cfg.noahmp.dveg == 3 || pr.cfg.noahmp.dveg == 4) &&
            ((month == 6 && day >= 16) || (month == 7 && day <= 17)))
          throw Error("run: config_lsm_scheme = 'sf_noahmp' in a run that reaches " + ts +
                      " (June 16 .. July 17: the southern phenology's months 12 and 1) has no verified port");
        // the latitude-varying decorrelation length's juldat <= 181 (RL:858-862, RS:912-916): RGOVLELYE runs it with
        // the 'exponential' overlap only (January 1 2025)
        if (pr.cfg.config_radt_cld_dcorrlen == "latitude_varying" && pr.cfg.config_radt_cld_overlap != "exponential" &&
            day_of_year(ts) <= 181)
          throw Error("run: config_radt_cld_dcorrlen = 'latitude_varying' with config_radt_cld_overlap = '" +
                      pr.cfg.config_radt_cld_overlap + "' in a run that reaches " + ts +
                      " (day of the year <= 181) has no verified port");
        // CAM's CO2 of the year and the next (RC:418-427): phys::check_cam_co2_year at the start; a later year of the
        // run reaches 2100 (refused above) before it leaves 1869 .. 2100
        if (t == last) break;
      }
    }
    // CAM past one day: xtime_s is the seconds since the start modulo one day (mpas_atm_core.F:1027-1029). RGCAMYE
    // runs CAM to 49 h with dt = 600 s: the hour angle's xtime (xtime_s / 60, whole minutes for a dt of whole
    // minutes) gives the same fmod(xtime + radt / 2, 1440) with and without the modulo, and the absorptivities zeroed
    // at 24:00 and 48:00 (RL:549-570, RS:651-674) are recomputed on that step (config_camrad_abs_update = '06:00:00',
    // an alarm at the start: doabsems). With a dt that is not whole minutes no CAM reference runs past one day
    if (cam_rad && (a.steps - 1) * step_s >= 86400 && step_s % 60 != 0)
      throw Error("run: the CAM radiation with a step one day or more after the start and a config_dt that is not a "
                  "whole number of minutes has no verified port");
    // the deep-soil end of the year divides tyear_accum by ndays_accum (US:554-561): 0 / 0 when no end of a day came
    // before it since a cold start (ndays_accum = 0, mpas_atmphys_init.F:383-394) or since a checkpoint with
    // ndays_accum = 0 in a cell (MPAS writes NaN; RGSSTYE reaches it with two days accumulated, in the forecast and
    // in the restart run). Every physics step of the run, as physics_update_deepsoiltemp decides
    if (physics && pr.cfg.config_deepsoiltemp_update && a.steps >= 1) {
      bool zero = !cfg.config_do_restart;
      if (!zero) {
        const auto it = in.pools.r.find("ndays_accum");
        if (it == in.pools.r.end() || it->second.size() < static_cast<std::size_t>(in.mesh.nCellsSolve())) {
          zero = true;
        } else {
          for (int i = 0; i < in.mesh.nCellsSolve(); ++i)
            if (it->second.data()[i] == real(0.0)) zero = true;
        }
      }
      zero = par::comm().max_int(zero ? 1 : 0) != 0;
      for (long long n = 1; n <= a.steps; ++n) {
        const std::string ts = add_seconds(start, (n - 1) * step_s);
        const int kind = phys::deepsoiltemp_update_kind(is_leap_year(std::stoi(ts.substr(0, 4))),
                                                        static_cast<real>(dcfg.config_dt), curr_julday(ts));
        if (kind == 2 && zero)
          throw Error("run: config_deepsoiltemp_update = true with the end of the year at " + ts +
                      " before any end of a day since a cold start or a checkpoint with ndays_accum = 0 (tyear_accum / "
                      "ndays_accum: 0 / 0) has no verified port");
        // the end of a common year (yrday = 365, US:510-514): RGSSTYE's is the end of the leap year 2024
        if (kind == 2 && !is_leap_year(std::stoi(ts.substr(0, 4))))
          throw Error("run: config_deepsoiltemp_update = true with the end of the year at " + ts +
                      " in a common year (yrday = 365) has no verified port");
        if (kind != 0) zero = kind == 2;
      }
    }
    // the non-stationary gravity-wave drag's day of year (tau_amf_interp, CT:81-101): the julian day of every physics
    // step (physics_timetracker, MG:205-212) must lie in DAYS(1) .. DAYS(ndays) of ugwp_limb_tau.nc (before DAYS(1)
    // MPAS divides 0 by 0, after the last DAYS it leaves it2 undefined). Across a year end the julian day falls back
    // to 0: the least and the largest julian day of the run's steps decide
    if (physics && pr.cfg.config_gwdo_scheme == "bl_ugwp_gwdo" && pr.cfg.config_ngw_scheme && a.steps >= 1) {
      const auto it = in.pools.r.find("DAYS");
      const int ndays = in.pools.dim("days", false);
      if (it == in.pools.r.end() || ndays < 1 || it->second.size() < static_cast<std::size_t>(ndays))
        throw Error("run: ugwp_ngw_in's DAYS was not read");
      const real d_first = it->second.data()[0], d_last = it->second.data()[ndays - 1];
      real j_min = curr_julday(start), j_max = j_min;
      for (long long n = 2; n <= a.steps; ++n) {
        const real j = curr_julday(add_seconds(start, (n - 1) * step_s));
        j_min = std::min(j_min, j);
        j_max = std::max(j_max, j);
      }
      if (!(j_min >= d_first) || !(j_max < d_last))
        throw Error("run: config_ngw_scheme = true with a julian day outside DAYS(1) .. DAYS(ndays) of the ugwp_ngw_in "
                    "file (tau_amf_interp, CT:81-101) has no verified port");
    }
    // the diagnostics manager (core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp). Without --streams a --write-at
    // file stands for an output stream whose alarm rings, its --write-fields for the stream's fields.
    diag::DiagnosticsContext dc;
    bool writing_state = false;
    long long clock_s = 0;  // the clock's time, seconds after the start
    dc.mesh = &in.mesh;
    dc.state = &in.state;
    dc.diag = &in.diag;
    dc.pools = &in.pools;
    dc.field_will_be_written = [&](const std::string& n) {
      if (streams_mode) return sm.field_will_be_written(n, clock_s);
      return writing_state && std::find(a.write_fields.begin(), a.write_fields.end(), n) != a.write_fields.end();
    };
    dc.output_stream_inclusion_count = [&](const std::string& n) {
      if (streams_mode) return sm.output_inclusion_count(n);
      return static_cast<int>(std::find(a.write_fields.begin(), a.write_fields.end(), n) != a.write_fields.end());
    };
    // the soundings: sounding_locations.txt in MPAS's run directory, the namelist's; the .snd files in <outdir>
    {
      const auto slash = a.namelist.find_last_of('/');
      dc.sounding_dir = slash == std::string::npos ? std::string(".") : a.namelist.substr(0, slash);
    }
    dc.output_dir = a.pos[1];
    dc.start_time = start;
    dc.clock_s = &clock_s;
    dc.log = &log;
    if (physics) diag::mpas_atm_diag_setup(dc, pr.cfg.config_sounding_interval);
    for (const auto& l : log) std::cerr << "MPAS log: " << l << "\n";
    log.clear();
    const long long dt_s = static_cast<long long>(dcfg.config_dt);
    auto write_step = [&](long n) {
      clock_s = n * dt_s;
      const bool step_file = a.every > 0 && n % a.every == 0;
      const bool state_file = std::find(a.write_at.begin(), a.write_at.end(), n) != a.write_at.end();
      const bool ringing = streams_mode && sm.any_ringing(clock_s);
      writing_state = state_file;
      // mpas_atm_core.F:686 (t = 0) and :848: only when an output stream writes
      {
        timers::Scope t_("diagnostic_fields");
        if (step_file || state_file || ringing) atm_compute_output_diagnostics(in.mesh, in.state, in.diag);
        if (physics) {  // mpas_atm_core.F:692-694 (t = 0: reset first) and :855-856
          if (n == 0) diag::mpas_atm_diag_reset(dc);
          diag::mpas_atm_diag_update(dc);
          diag::mpas_atm_diag_compute(dc);
        }
      }
      timers::Scope t_out("stream_output");
      std::string ts = in.state.xtime.substr(0, 19);
      const std::string stamp = ts;
      for (auto& c : ts)
        if (c == ':') c = '.';
      HistoryOptions opt;
      opt.file_id = a.file_id;
      opt.nprocs = par::size();  // the global attribute history, 'mpirun -n N ./atmosphere_model'
      HistoryOptions step_opt = opt;  // the reference's step stream: with the namelist options
      step_opt.config_atts = config_atts;
      if (step_file) write_history(in, a.pos[1] + "/step." + ts + ".nc", fields, step_opt);
      if (state_file) write_history(in, a.pos[1] + "/state." + ts + ".nc", a.write_fields, opt);
      if (ringing) {
        // mpas_stream_mgr_write (mpas_atm_core.F:701, 862): every active output stream whose alarm rings
        // the file name is the start of the filename interval that holds the write time (mpas_stream_manager.F:
        // 3185-3187, mpas_build_stream_filename :4136-4199): reference_time (the clock's start time,
        // xml_stream_parser.c:1291-1296) plus whole filename intervals, and an output stream's filename_interval is
        // its output_interval (xml_stream_parser.c:1146-1166). A write that is not at a multiple of the interval
        // (RGDT: dt 480 s, diagnostics every 3 h, written at 12:04) goes to the file named after the interval's start
        // (diag.2026-10-12_12.00.00.nc) and holds xtime 12:04.
        for (const auto& o : sm.outputs)
          if (o.ringing(clock_s)) {
            const std::string name =
                expand_filename(o.spec.filename_template, add_seconds(start, clock_s / o.interval * o.interval));
            const std::string path = a.pos[1] + "/" + name;
            // a file that exists before its first write (an earlier run's; a second write of one name in this run is
            // refused at the start): the default clobber_mode never_modify (xml_stream_parser.c:1205-1208, the
            // attribute itself is refused) makes MPAS_createStream fail, write_stream logs it and returns
            // MPAS_STREAM_MGR_ERR_CLOBBER_FILE (mpas_stream_manager.F:3209-3227, 3297-3314), which atm_core_run lets
            // pass (mpas_atm_core.F:704-706, 865-867): the file stays as it was. Rank 0 looks (the IO node,
            // mpas_dmpar_bcast_logical)
            if (par::comm().max_int(par::root() && std::filesystem::exists(path) ? 1 : 0) != 0) {
              if (par::root())
                std::cerr << "MPAS error: Writing to stream '" << o.spec.name << "' would clobber file '" << name
                          << "',\nMPAS error:     but clobber_mode is set to 'never_modify'.\n";
              continue;
            }
            write_history(in, path, o.fields, stream_opt);
          }
        if (n > 0) {
          // mpas_atm_core.F:884-895 atm_reset_diagnostics (DO_PHYSICS): refl10cm_1km_max(:) = 0 when allocated
          const OutputStream* dia = sm.find("diagnostics");
          const RegistryVar& rv = registry_var("refl10cm_1km_max");
          if (dia && dia->ringing(clock_s) && in.pools.packages.active(rv)) {
            auto& r = in.pools.R("refl10cm_1km_max");
            for (std::size_t k = 0; k < r.size(); ++k) r.data()[k] = 0.;
          }
          // mpas_atm_core.F:899-908: the restart_timestamp file after a restart write (list-directed: a blank first)
          const OutputStream* rs = sm.find("restart");
          if (rs && rs->ringing(clock_s) && par::root()) {  // :896: my_proc_id == 0 writes it
            std::FILE* tf = std::fopen((a.pos[1] + "/restart_timestamp").c_str(), "w");
            if (!tf) throw Error("run: cannot write restart_timestamp");
            std::fprintf(tf, " %s\n", stamp.c_str());
            std::fclose(tf);
          }
        }
      }
      if (physics) diag::mpas_atm_diag_reset(dc);  // mpas_atm_core.F:717, 914
      if (ringing)  // mpas_atm_core.F:719, 917
        for (auto& o : sm.outputs)
          if (o.ringing(clock_s)) o.reset(clock_s);
    };
    // every lbc_in read of the run, before step 0 is written (a missing or wrong file is refused here, not at the
    // step that reads it); the reads below repeat them into the run's time levels
    if (cfg.config_apply_lbcs) check_lbc_reads(in.mesh, lbc, a.steps, dt_s);
    if (sst_update) check_surface_reads(surf, in.mesh, in.pools, start, a.steps, dt_s);
    advise_mesh_read_mostly(in.mesh);
    t_init.reset();
    write_step(0);
    // mpas_atm_core.F:735-748: the initial boundary state (the lbc_in alarm rings at the start time)
    if (cfg.config_apply_lbcs) {
      if (!lbc_alarm_ringing(lbc, 0)) throw Error("run: the lbc_in alarm does not ring at the start");
      mpas_atm_update_bdy_tend(in.mesh, lbc, 0, true, log);
      for (const auto& l : log) std::cerr << "MPAS log: " << l << "\n";
      log.clear();
    }
    for (long n = 1; n <= a.steps; ++n) {
      std::optional<timers::Scope> t_ti(std::in_place, "time integration");
      itimestep = static_cast<int>(n);  // atm_core_run's itimestep (mpas_atm_core.F:722, 832)
      f.itimestep = itimestep;          // atm_srk3's, for the IAU (TI:2170)
      if (cfg.config_apply_lbcs) {
        // mpas_atm_core.F:765-781: the next boundary state and the tendencies when the lbc_in alarm rings (at the
        // start, not reset by the first read, and at every reference time + k * input interval after it); the alarm
        // is then reset
        const long long now_s = (n - 1) * dt_s;
        if (lbc_alarm_ringing(lbc, now_s)) mpas_atm_update_bdy_tend(in.mesh, lbc, now_s, false, log);
        f.now_s = now_s;  // MPAS_NOW in atm_srk3
        for (const auto& l : log) std::cerr << "MPAS log: " << l << "\n";
        log.clear();
      }
      if (sst_update) {  // mpas_atm_core.F:785-812: the 'surface' stream when its input alarm rings, then its reset
        const long long now_s = (n - 1) * dt_s;
        if (surf.ringing(now_s)) {
          read_surface_stream(surf, in.mesh, in.pools, add_seconds(start, now_s), log);
          surf.reset(now_s);
        }
      }
      if (physics) {  // mpas_atm_core.F:1031-1037 (xtime_s = s + s_n / s_d of now - start)
        const long long now_s = (n - 1) * dt_s;
        const std::string now = add_seconds(start, now_s);
        phys::physics_timetracker(pr, in.mesh, in.pools, now, now_s, dcfg.config_dt, log);
        // xtime_s: mpas_get_timeInterval(S=) of now - start is the seconds of the day only: it asks ESMF for the days
        // as well (mpas_timekeeping.F:1633) and adds them back for DD, H and M alone (:1657-1682), and
        // ESMF_TimeIntervalGet then returns S = mod(seconds, SECONDS_PER_DAY) (ESMF_TimeIntervalMod.F90:501-504);
        // s_n / s_d is 0 (whole-second dt). The start is the run's own (a restart's: its restart time)
        const long long xtime_s = now_s % 86400;
        {
          gpu::AsyncRegion async("physics_driver");  // launches only (core/backend.hpp)
          phys::physics_driver(pr, in.mesh, in.state, in.diag, in.pools, itimestep, static_cast<real>(xtime_s), pa);
          async.end();
        }
        for (const auto& l : log) std::cerr << "MPAS log: " << l << "\n";
        log.clear();
      }
      atm_timestep(dcfg, in.mesh, in.state, in.diag, f, dcfg.config_dt, add_seconds(start, n * dt_s));
      shift_time_levels(in.state, f);  // mpas_atm_core.F:823
      t_ti.reset();
      write_step(n);
    }
    t_total.reset();
    timers::report(std::cerr);
    // the column work buffer and the device memory of a rank that shares its device or runs under a column budget
    // (core/column_work.hpp column_store_in_buffer; tests/check_column_budget.py reads it)
    if (column_store_in_buffer()) {
#if defined(CPPMPAS_USE_CUDA)
      std::cerr << "cppmpas: " << gpu::memory_report() << "\n";
#else
      std::cerr << "cppmpas: " << column_report() << "\n";
#endif
    }
  } else if (cmd == "namelist") {
    if (a.pos.size() != 1) throw Error("usage: cppmpas namelist <namelist.atmosphere>");
    const auto run_values = effective_namelist(a.pos[0]);
    for (const auto& na : namelist_attributes(a.pos[0])) {
      std::string key = na.name;
      for (auto& c : key) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      std::cout << "run " << na.name << " = " << run_values.at(key) << "\n";
    }
    for (const auto& na : namelist_attributes(a.pos[0])) std::cout << "att " << na.name << " = " << na.value << "\n";
  } else if (cmd == "device") {
    if (!a.pos.empty()) throw Error("usage: cppmpas device");
#if defined(CPPMPAS_USE_CUDA)
    std::cout << "backend cuda: " << gpu::describe() << "\n";
#else
    std::cout << "backend cpu\n";
#endif
    std::cout << "precision " << precision_name << "\n";  // real: float32 (cppmpas_fp32, cppmpas_fp32_gpu) or float64
    // a kernel writes the architecture it was compiled for (0 for the host): the backend that runs the kernels
    FArray<int> arch({64}, -1);
    const auto av = arch.view();
    parallel_for(1, 64, [=] CPPMPAS_LAMBDA(int i) {
#if defined(__CUDA_ARCH__)
      av(i) = __CUDA_ARCH__;
#else
      av(i) = 0;
#endif
    });
    for (int i = 1; i <= 64; ++i)
      if (arch(i) != arch(1)) throw Error("device check: the kernel's threads disagree");
    if (arch(1) < 0) throw Error("device check: the kernel did not run");
    std::cout << "kernels run on " << (arch(1) > 0 ? "the GPU, sm_" + std::to_string(arch(1) / 10) : std::string("the CPU"))
              << "\n";
  } else if (cmd == "dump") {
    if (a.pos.size() != 2) throw Error("usage: cppmpas dump <in> <out.nc> [--init] [--scalars ...]");
    MpasInput in = load(a, a.pos[0]);
    dump(in, a.pos[1]);
  } else {
    throw Error("unknown command " + cmd);
  }
  return 0;
}

}  // namespace

#if defined(CPPMPAS_WITH_MPI)
namespace cppmpas::par {
void init_mpi(int* argc, char*** argv);  // tools/par_mpi.cpp
void finalize_mpi();
void abort_mpi(int code);
}  // namespace cppmpas::par
#endif

int main(int argc, char** argv) {
#if defined(CPPMPAS_WITH_MPI)
  // cppmpas_mpi: MPI_COMM_WORLD; an error on any rank ends every rank (MPI_Abort), as MPAS_LOG_CRIT does
  try {
    par::init_mpi(&argc, &argv);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << "\n";
    return 1;
  }
  try {
#if defined(CPPMPAS_USE_CUDA)
    // cppmpas_mpi_gpu: the device after MPI_Init, as the rank's number on its node chooses it (core/backend.hpp)
    std::string why;
    if (!gpu::init(why)) {  // false only without a device; another CUDA error throws (core/gpu_probe.hpp)
      std::cerr << "cppmpas_mpi_gpu: SKIP: no usable CUDA device (" << why << ")\n";
      par::finalize_mpi();
      return int{gpu::kNoDeviceExit};
    }
#endif
    const int rc = run(argc, argv);
    par::finalize_mpi();
    return rc;
  } catch (const std::exception& e) {
    // one write of the whole line: std::cerr is unbuffered, and with a write per piece another rank's output (rank
    // 0's log lines) can land between "ERROR: rank N: " and the message
    const std::string line =
        "ERROR: " + (par::size() > 1 ? "rank " + std::to_string(par::rank()) + ": " : std::string()) + e.what() + "\n";
    std::cerr.write(line.data(), std::streamsize(line.size()));
    std::cerr.flush();
    if (par::size() > 1) par::abort_mpi(1);
    par::finalize_mpi();
    return 1;
  }
#else
  try {
#if defined(CPPMPAS_USE_CUDA)
    std::string why;
    if (!gpu::init(why)) {  // false only without a device; another CUDA error throws (core/gpu_probe.hpp)
      std::cerr << "cppmpas_gpu: SKIP: no usable CUDA device (" << why << ")\n";
      return gpu::kNoDeviceExit;
    }
#endif
    return run(argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << "\n";
    return 1;
  }
#endif
}
