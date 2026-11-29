// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the Kain-Fritsch column check: test_kf_column <in.bin> <out.bin> runs init_convection, then per
// step MPAS_to_physics, update_convection_step1, driver_convection (cu_kain_fritsch), update_convection_step2 and
// physics_get_tend (src/physics) on the columns of in.bin in the order harness.F90 runs MPAS's own code, and writes
// the same records (tests/gf_column/columns.py). After tests/gf_column/test_gf_column.cpp.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/field.hpp"
#include "physics/cu_kf_tables.hpp"
#include "physics/module_cu_kfeta.hpp"
#include "physics/mpas_atmphys_convection.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/mpas_atmphys_todynamics.hpp"

using cppmpas::FView;
using cppmpas::real;
namespace ph = cppmpas::phys;

namespace {

struct Rec {
  std::string name;
  std::int32_t kind = 0, nd = 0, dims[4] = {1, 1, 1, 1};
  std::vector<double> r;
  std::vector<std::int32_t> iv;
  std::size_t n() const {
    std::size_t s = 1;
    for (int d = 0; d < nd; ++d) s *= static_cast<std::size_t>(dims[d]);
    return s;
  }
};
std::vector<Rec> recs;
std::map<std::string, std::size_t> by_name;

Rec& rec(const std::string& n) {
  auto it = by_name.find(n);
  if (it == by_name.end()) throw cppmpas::Error("in.bin has no record " + n);
  return recs[it->second];
}
FView<real> R(const std::string& n) {
  Rec& r = rec(n);
  return FView<real>{r.r.data(), r.dims[0], r.nd > 1 ? r.dims[1] : 1, r.nd > 2 ? r.dims[2] : 1};
}
FView<const real> C(const std::string& n) {
  FView<real> v = R(n);
  return FView<const real>{v.p, v.e0, v.e1, v.e2};
}
FView<int> RI(const std::string& n) {
  Rec& r = rec(n);
  return FView<int>{r.iv.data(), r.dims[0], r.nd > 1 ? r.dims[1] : 1, 1};
}

bool write_ok = true;
void wr(const void* p, std::size_t sz, std::size_t n, std::FILE* o) { write_ok = write_ok && std::fwrite(p, sz, n, o) == n; }

void write_header(std::FILE* o, const std::string& name, std::int32_t kind, std::int32_t nd, const std::int32_t* dims) {
  char nm[32];
  std::memset(nm, ' ', 32);
  std::memcpy(nm, name.data(), name.size());
  wr(nm, 1, 32, o);
  std::int32_t meta[6] = {kind, nd, dims[0], dims[1], dims[2], dims[3]};
  wr(meta, 4, 6, o);
}
void marker(std::FILE* o, const char* name, int step) {
  const std::int32_t dims[4] = {1, 1, 1, 1};
  write_header(o, name, 1, 1, dims);
  const std::int32_t s = step;
  wr(&s, 4, 1, o);
}
void dump_all(std::FILE* o) {
  for (const Rec& r : recs) {
    if (r.name == "hdr" || r.name == "dtl") continue;
    write_header(o, r.name, r.kind, r.nd, r.dims);
    if (r.kind == 0)
      wr(r.r.data(), 8, r.r.size(), o);
    else
      wr(r.iv.data(), 4, r.iv.size(), o);
  }
}

}  // namespace

// test_kf_column guards: the hard errors of the cu_kain_fritsch path. Each must throw an Error naming the reason.
int guards() {
  int fails = 0;
  auto expect_error = [&](const char* what, const char* needle, auto run) {
    bool ok = false;
    try {
      run();
    } catch (const cppmpas::Error& e) {
      ok = std::strstr(e.what(), needle) != nullptr;
      if (!ok) std::printf("%s: unexpected error: %s\n", what, e.what());
    }
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what);
    fails += !ok;
  };
  static cppmpas::phys::cu_kf::KFTables<real> tables;
  static std::vector<real> nca(1, 0.), cube(1, 0.), w0(56, 0.);
  auto pools = [&] {
    ph::ConvectionPools q;
    q.convection_scheme = "cu_kain_fritsch";
    q.nVertLevels = 55;
    q.areaCell = FView<const real>{w0.data(), 1, 1, 1};
    q.cubot = q.cutop = q.nca = FView<real>{nca.data(), 1, 1, 1};
    q.w0avg = q.rqrcuten = q.rqscuten = FView<real>{w0.data(), 55, 1, 1};
    q.kf_tables = &tables;
    return q;
  };
  // config_conv_interval: KF's run_param cadence with n_cu /= 1 has no reference
  expect_error("driver_convection cu_kain_fritsch with n_cu = 2", "n_cu /= 1", [&] {
    ph::ConvectionPools q = pools();
    q.n_cu = 2;
    ph::PhysicsVars v;
    v.ime = 1;
    v.kme = 56;
    ph::driver_convection(1, q, v, 1, 1);
  });
  // the cu_kain_fritsch_in package arrays not set
  expect_error("driver_convection without the KF package arrays", "package arrays", [&] {
    ph::ConvectionPools q = pools();
    q.nca = FView<real>{};
    ph::PhysicsVars v;
    v.ime = 1;
    v.kme = 56;
    ph::driver_convection(1, q, v, 1, 1);
  });
  expect_error("driver_convection without init_convection's tables", "KF_LUTAB", [&] {
    ph::ConvectionPools q = pools();
    q.kf_tables = nullptr;
    ph::PhysicsVars v;
    v.ime = 1;
    v.kme = 56;
    ph::driver_convection(1, q, v, 1, 1);
  });
  // KF_eta_CPS's adaptive time step (ADAPT_STEP_FLAG, module_cu_kfeta.F:199-203, 236-246) is not ported
  expect_error("kf_eta_cps with adapt_step_flag", "adapt_step_flag", [&] {
    ph::KfArgs a;
    a.kte = 55;
    a.adapt_step_flag = true;
    a.tables = &tables;
    ph::kf_eta_cps(a, 1, 1);
  });
  // the Eta-microphysics / warm-rain feedback without qr or qi
  expect_error("kf_eta_cps with f_qi = .false.", "f_qi", [&] {
    ph::KfArgs a;
    a.kte = 55;
    a.f_qi = false;
    a.tables = &tables;
    ph::kf_eta_cps(a, 1, 1);
  });
  return fails ? 1 : 0;
}

int main(int argc, char** argv) {
  if (argc == 2 && std::strcmp(argv[1], "guards") == 0) return guards();
  if (argc != 3) {
    std::fprintf(stderr, "usage: test_kf_column <in.bin> <out.bin> | guards\n");
    return 2;
  }
  try {
    std::FILE* in = std::fopen(argv[1], "rb");
    if (!in) return 2;
    for (;;) {
      char nm[32];
      if (std::fread(nm, 1, 32, in) != 32) break;
      Rec r;
      r.name.assign(nm, 32);
      r.name.erase(r.name.find_last_not_of(' ') + 1);
      std::int32_t meta[6];
      if (std::fread(meta, 4, 6, in) != 6) throw cppmpas::Error("short in.bin");
      r.kind = meta[0];
      r.nd = meta[1];
      for (int d = 0; d < 4; ++d) r.dims[d] = meta[2 + d];
      if (r.kind == 0) {
        r.r.resize(r.n());
        if (std::fread(r.r.data(), 8, r.r.size(), in) != r.r.size()) throw cppmpas::Error("short in.bin");
      } else {
        r.iv.resize(r.n());
        if (std::fread(r.iv.data(), 4, r.iv.size(), in) != r.iv.size()) throw cppmpas::Error("short in.bin");
      }
      by_name[r.name] = recs.size();
      recs.push_back(std::move(r));
    }
    std::fclose(in);
    const auto& hdr = rec("hdr").iv;
    const int nC = hdr[0], nCt = hdr[1], nEs = hdr[2], nE = hdr[3], nV = hdr[4], nsteps = hdr[5];
    const bool acrain = hdr[6] == 1, do_restart = hdr[7] == 1;
    const real dt = rec("dtl").r[0], len_disp = rec("dtl").r[1], bucket_rainc = rec("dtl").r[2];
    const std::string microp = "mp_wsm6", pbl = "bl_ysu";

    ph::ToPhysicsPools tp;
    tp.nVertLevels = nV;
    tp.microp_scheme = microp;
    tp.pbl_scheme = pbl;
    tp.zgrid = C("zgrid");
    tp.zz = C("zz");
    tp.rho_zz = C("rho_zz");
    tp.theta_m = C("theta_m");
    tp.w = C("w");
    tp.scalars = C("scalars");
    tp.index_qv = 1; tp.index_qc = 2; tp.index_qr = 3; tp.index_qi = 4; tp.index_qs = 5; tp.index_qg = 6;
    tp.surface_pressure = R("surface_pressure");
    tp.exner = C("exner");
    tp.pressure_base = C("pressure_base");
    tp.pressure_p = C("pressure_p");
    tp.uReconstructZonal = C("uReconstructZonal");
    tp.uReconstructMeridional = C("uReconstructMeridional");
    tp.plrad = R("plrad");

    ph::ConvectionPools cv;
    cv.nVertLevels = nV;
    cv.convection_scheme = "cu_kain_fritsch";
    cv.config_do_restart = do_restart;
    cv.config_len_disp = len_disp;
    cv.config_bucket_rainc = bucket_rainc;
    cv.meshDensity = C("meshDensity");
    cv.xland = C("xland");
    cv.hfx = C("hfx"); cv.qfx = C("qfx");
    cv.cuprec = R("cuprec"); cv.raincv = R("raincv"); cv.rainc = R("rainc");
    cv.i_rainc = RI("i_rainc");
    cv.rqvblten = C("rqvblten"); cv.rthdynten = C("rthdynten");
    cv.rthblten = C("rthblten"); cv.rthratenlw = C("rthratenlw"); cv.rthratensw = C("rthratensw");
    cv.rthcuten = R("rthcuten"); cv.rqvcuten = R("rqvcuten"); cv.rqccuten = R("rqccuten");
    cv.rqicuten = R("rqicuten");
    cv.areaCell = C("areaCell");
    cv.cubot = R("cubot"); cv.cutop = R("cutop"); cv.nca = R("nca"); cv.w0avg = R("w0avg");
    cv.rqrcuten = R("rqrcuten"); cv.rqscuten = R("rqscuten");
    cv.dt_dyn = dt;
    cv.dt_cu = dt;  // the harness's dt_cu = dt_dyn, n_cu = 1
    cv.n_cu = 1;
    cv.f_qc = true;
    cv.f_qi = true;
    cv.f_qr = true;
    cv.f_qs = true;
    static cppmpas::phys::cu_kf::KFTables<real> tables;
    cv.kf_tables = &tables;
    ph::init_convection(cv, nCt, tables);  // physics_init's (harness.F90)
    cv.l_acrain = acrain;

    ph::GetTendPools gp;
    gp.nCells = nCt; gp.nEdges = nE; gp.nCellsSolve = nC; gp.nEdgesSolve = nEs; gp.nVertLevels = nV;
    gp.pbl_scheme = pbl; gp.convection_scheme = "cu_kain_fritsch"; gp.microp_scheme = microp;
    gp.radt_lw_scheme = "rrtmg_lw"; gp.radt_sw_scheme = "rrtmg_sw";
    {
      FView<int> coe = RI("cellsOnEdge");
      gp.cellsOnEdge = FView<const int>{coe.p, coe.e0, coe.e1, coe.e2};
    }
    gp.edgeNormalVectors = C("edgeNormalVectors"); gp.east = C("east"); gp.north = C("north");
    gp.theta_m = C("theta_m"); gp.scalars = C("scalars"); gp.mass = C("rho_zz"); gp.mass_edge = C("rho_edge");
    gp.index_qv = 1; gp.index_qc = 2; gp.index_qr = 3; gp.index_qi = 4; gp.index_qs = 5;
    gp.tend_u_phys = R("tend_u_phys");
    gp.rublten = C("rublten"); gp.rvblten = C("rvblten"); gp.rthblten = C("rthblten"); gp.rqvblten = C("rqvblten");
    gp.rqcblten = C("rqcblten"); gp.rqiblten = C("rqiblten");
    gp.rucuten = C("rucuten"); gp.rvcuten = C("rvcuten"); gp.rthcuten = C("rthcuten"); gp.rqvcuten = C("rqvcuten");
    gp.rqccuten = C("rqccuten"); gp.rqrcuten = C("rqrcuten"); gp.rqicuten = C("rqicuten"); gp.rqscuten = C("rqscuten");
    gp.rthratenlw = C("rthratenlw"); gp.rthratensw = C("rthratensw");
    gp.rublten_Edge = R("rublten_Edge"); gp.rucuten_Edge = R("rucuten_Edge");
    gp.tend_scalars = R("scalars_tend");

    std::FILE* out = std::fopen(argv[2], "wb");
    if (!out) return 2;
    for (int step = 1; step <= nsteps; ++step) {
      ph::PhysicsVars v;
      v.allocate_forall_physics(microp, pbl, nC, nV + 1);
      ph::MPAS_to_physics(tp, v, 1, nC);
      marker(out, "#A", step);
      dump_all(out);
      ph::update_convection_step1(cv, 1, nC);
      ph::driver_convection(step, cv, v, 1, nC);  // l_conv: config_conv_interval = 'none'
      ph::update_convection_step2(cv, 1, nC);
      marker(out, "#C", step);
      dump_all(out);
      for (int rk = 1; rk <= 2; ++rk) {
        ph::physics_get_tend(gp, rk, 1, R("tend_ru_physics"), R("tend_rtheta_physics"), R("tend_rho_physics"),
                             [](const char*) {});  // one rank: the halo cells hold what in.bin gives them
        marker(out, rk == 1 ? "#D" : "#E", step);
        dump_all(out);
      }
    }
    if (std::fclose(out) != 0 || !write_ok) throw cppmpas::Error(std::string("write error on ") + argv[2]);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
  return 0;
}
