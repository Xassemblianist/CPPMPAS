// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the MYNN PBL column check: test_mynn_column <in.bin> <out.bin> runs MPAS_to_physics,
// mynn_init_pbl, driver_pbl (bl_mynn) and physics_get_tend (src/physics) on the columns of in.bin in the order
// harness.F90 runs MPAS's own code, and writes the same records (tests/mynn_column/columns.py).
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/field.hpp"
#include "physics/bl_mynn.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/mpas_atmphys_pbl.hpp"
#include "physics/mpas_atmphys_todynamics.hpp"

using cppmpas::FView;
using cppmpas::real;
namespace ph = cppmpas::phys;
namespace nan_points_mynn {
using R = cppmpas::real;  // the working precision of nan_points_mynn.hpp
}
#include "nan_points_mynn.hpp"

namespace {

struct Rec {
  std::string name;
  std::int32_t kind = 0, nd = 0, dims[4] = {1, 1, 1, 1};
  std::vector<real> r;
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

void write_header(std::FILE* o, const std::string& name, std::int32_t kind, std::int32_t nd, const std::int32_t* dims) {
  char nm[32];
  std::memset(nm, ' ', 32);
  std::memcpy(nm, name.data(), name.size());
  std::fwrite(nm, 1, 32, o);
  std::int32_t meta[6] = {kind, nd, dims[0], dims[1], dims[2], dims[3]};
  std::fwrite(meta, 4, 6, o);
}
void put_r(std::FILE* o, const std::string& name, std::int32_t nd, std::vector<std::int32_t> dims, const real* a,
           std::size_t n) {
  dims.resize(4, 1);
  write_header(o, name, 0, nd, dims.data());
  std::fwrite(a, sizeof(real), n, o);
}
void marker(std::FILE* o, const char* name, int step) {
  const std::int32_t dims[4] = {1, 1, 1, 1};
  write_header(o, name, 1, 1, dims);
  const std::int32_t s = step;
  std::fwrite(&s, 4, 1, o);
}
void dump_all(std::FILE* o) {
  for (const Rec& r : recs) {
    if (r.name == "hdr" || r.name == "dtl" || r.name == "aers") continue;
    write_header(o, r.name, r.kind, r.nd, r.dims);
    if (r.kind == 0)
      std::fwrite(r.r.data(), sizeof(real), r.r.size(), o);
    else
      std::fwrite(r.iv.data(), 4, r.iv.size(), o);
  }
}

}  // namespace

// test_mynn_column guards: the hard errors of the bl_mynn path. Each must throw an Error naming the reason. The first
// two have no MPAS counterpart: MPAS's DO WHILE loops of get_pblh (BS:4519) and mym_length (BS:1094) read past kte
// on a column whose top is that low.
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
  namespace my = cppmpas::phys::mynn;
  const int kte = 4;
  static real zw[my::KM + 1], dz[my::KM + 1], th[my::KM + 1], qke[my::KM + 1], zero[my::KM + 1], el[my::KM + 1],
      qkw[my::KM + 1];
  auto column = [&](real dzk) {
    for (int k = 0; k <= my::KM; ++k) {
      dz[k] = dzk;
      th[k] = 300. + 0.01 * k;
      qke[k] = 0.1;
      zero[k] = 0.;
      el[k] = 0.;
      qkw[k] = 0.;
    }
    zw[1] = 0.;
    for (int k = 1; k <= kte; ++k) zw[k + 1] = zw[k] + dz[k];
    for (int k = kte + 2; k <= my::KM; ++k) zw[k] = 1.e9;  // past the column: ends the loops without the guards
  };
  expect_error("get_pblh with the model top at 120 m", "get_pblh", [&] {
    column(30.);
    real zi = 0.;
    int kzi = 0;
    my::get_pblh(kte, zi, th, qke, zw, dz, 1., kzi);
  });
  for (int ml : {2, 1, 0})  // the DO WHILE of each mixing length (BS:1094, 997, 908)
    expect_error(("mym_length " + std::to_string(ml) + " with the PBL top above a 320 m column").c_str(),
                 "mym_length", [&] {
      column(80.);
      const my::Const C = ph::mynn_init_pbl();
      my::mym_length(C, kte, 1., dz, 240000., zw, 100., 0.01, 0.01, 1e-5, zero, zero, zero, zero, qke, zero, el, 1000.,
                     th, qkw, 1., zero, ml, zero, zero, cppmpas::ColumnSlots());
    });
  expect_error("ddmf_jpl at a stratocumulus top (MPAS reads an unset first guess)", "ddmf_jpl", [&] {
    static real qc[my::KM + 1], cf[my::KM + 1], sd[8][my::KM + 1];
    for (int k = 0; k <= my::KM; ++k) {
      qc[k] = k == 3 ? 1.e-4 : 0.;
      cf[k] = k == 3 ? 0.9 : 0.;
    }
    my::ddmf_jpl(10, qc, cf, 2, sd[0], sd[1], sd[2], sd[3], sd[4], sd[5], sd[6], sd[7]);
  });
  expect_error("physics_get_tend with an inactive ni (index -1)", "needs the scalars qs and ni", [] {
    ph::GetTendPools g;
    g.pbl_scheme = "bl_mynn";
    g.convection_scheme = "off";
    g.microp_scheme = "mp_thompson";
    g.index_qs = 5;
    g.index_ni = -1;
    ph::physics_get_tend(g, 1, 1, {}, {}, {}, [](const char*) {});
  });
  expect_error("physics_get_tend without rqsblten / rniblten", "are not set", [] {
    ph::GetTendPools g;
    g.pbl_scheme = "bl_mynn";
    g.convection_scheme = "off";
    g.microp_scheme = "mp_thompson";
    g.index_qs = 5;
    g.index_ni = 7;
    ph::physics_get_tend(g, 1, 1, {}, {}, {}, [](const char*) {});
  });
  expect_error("physics_get_tend with mp_thompson_aerosols and an inactive nc", "needs the scalars nc, nifa and nwfa", [] {
    ph::GetTendPools g;
    g.pbl_scheme = "bl_mynn";
    g.convection_scheme = "off";
    g.microp_scheme = "mp_thompson_aerosols";
    g.index_qs = 5;
    g.index_ni = 7;
    g.index_nc = -1;
    g.index_nifa = 10;
    g.index_nwfa = 11;
    ph::physics_get_tend(g, 1, 1, {}, {}, {}, [](const char*) {});
  });
  expect_error("physics_get_tend with mp_thompson_aerosols without rncblten", "rnwfablten (tend_physics", [] {
    ph::GetTendPools g;
    g.pbl_scheme = "bl_mynn";
    g.convection_scheme = "off";
    g.microp_scheme = "mp_thompson_aerosols";
    g.index_qs = 5;
    g.index_ni = 7;
    g.index_nc = 9;
    g.index_nifa = 10;
    g.index_nwfa = 11;
    ph::physics_get_tend(g, 1, 1, {}, {}, {}, [](const char*) {});
  });
  expect_error("driver_pbl with nc but not nifa / nwfa", "only a part of nc, nifa and nwfa", [] {
    ph::PblPools b;
    b.pbl_scheme = "bl_mynn";
    b.nVertLevels = 55;
    b.mynn_const = ph::mynn_init_pbl();
    b.f_nc = true;
    ph::PhysicsVars v;
    ph::driver_pbl(1, b, v, 1, 1);
  });
  expect_error("MPAS_to_physics with nc, nifa, nwfa and an inactive nc", "needs index_nc", [] {
    ph::ToPhysicsPools t;
    t.pbl_scheme = "bl_mynn";
    t.microp_scheme = "mp_thompson";
    t.f_nc = t.f_nifa = t.f_nwfa = true;
    t.index_nc = -1;
    t.index_nifa = 10;
    t.index_nwfa = 11;
    ph::PhysicsVars v;
    ph::MPAS_to_physics(t, v, 1, 1);
  });
  expect_error("driver_pbl without init_pbl", "without init_pbl", [] {
    ph::PblPools b;
    b.pbl_scheme = "bl_mynn";
    b.nVertLevels = 55;
    ph::PhysicsVars v;
    ph::driver_pbl(1, b, v, 1, 1);
  });
  expect_error("driver_pbl without its pool arrays", "pool arrays are not all set", [] {
    ph::PblPools b;
    b.pbl_scheme = "bl_mynn";
    b.nVertLevels = 55;
    b.mynn_const = ph::mynn_init_pbl();
    ph::PhysicsVars v;
    ph::driver_pbl(1, b, v, 1, 1);
  });
  return fails ? 1 : 0;
}

// test_mynn_column nanpoints: phim, phih, scale_aware and get_pblh on the points of nan_points.c (the same order and
// format: each result's bits), which run_check.sh compares with MPAS's own routines. NaN inputs pin the operand MPAS's
// object code returns from each MIN / MAX on a NaN and the sign of the NaNs (BS:4560, 4591, 6301, 6375, 6427).
int nanpoints() {
  namespace my = cppmpas::phys::mynn;
  auto put = [](const char* name, int i, real x) {
    std::uint64_t u8 = 0;
    std::uint32_t u4 = 0;
    if (sizeof(real) == 8) {
      std::memcpy(&u8, &x, sizeof x);
      std::printf("%s %d %016llx\n", name, i, static_cast<unsigned long long>(u8));
    } else {
      std::memcpy(&u4, &x, sizeof x);
      std::printf("%s %d %08x\n", name, i, u4);
    }
  };
  auto qnan = [](bool neg) {  // the quiet NaN of either sign
    const std::uint64_t u8 = neg ? 0xfff8000000000000ull : 0x7ff8000000000000ull;
    const std::uint32_t u4 = neg ? 0xffc00000u : 0x7fc00000u;
    real r;
    if (sizeof(real) == 8)
      std::memcpy(&r, &u8, sizeof r);
    else
      std::memcpy(&r, &u4, sizeof r);
    return r;
  };
  constexpr int kte = 12;
  const double ZW[kte + 1] = {0., 40., 100., 180., 280., 400., 550., 750., 1000., 1300., 1700., 2200., 2800.};
  const double THV[kte] = {300.0, 299.9, 299.95, 300.0, 300.1, 300.3, 300.8, 301.5, 302.2, 303.0, 304.0, 305.0};
  const double QKE[kte] = {1.2, 1.1, 1.0, 0.9, 0.7, 0.5, 0.3, 0.1, 0.05, 0.02, 0.01, 0.01};
  const double zets[] = {0, 1, -0.7, 0.4};
  for (int i = 0; i < 4; ++i) {
    put("phim", i, my::phim(i < 2 ? qnan(i) : real(zets[i])));
    put("phih", i, my::phih(i < 2 ? qnan(i) : real(zets[i])));
  }
  const double pbls[] = {0, 1, 800., 3200.};
  for (int i = 0; i < 4; ++i) {
    real bl, sh;
    my::scale_aware(real(3000.), i < 2 ? qnan(i) : real(pbls[i]), bl, sh);
    put("psig_bl", i, bl);
    put("psig_shcu", i, sh);
  }
  for (int i = 0; i < 14; ++i) {
    static real thv[my::KM + 1], qke[my::KM + 1], dz[my::KM + 1], zw[my::KM + 1];  // 1-based
    for (int k = 0; k <= my::KM; ++k) thv[k] = qke[k] = dz[k] = zw[k] = real(1.e9);
    for (int k = 1; k <= kte; ++k) {
      thv[k] = real(THV[k - 1]);
      qke[k] = real(QKE[k - 1]);
      dz[k] = real(ZW[k] - ZW[k - 1]);
    }
    for (int k = 1; k <= kte + 1; ++k) zw[k] = real(ZW[k - 1]);
    const int c = i / 2;
    if (c == 1 || c == 2) qke[1] = qnan(c == 2);
    if (c == 3 || c == 4) thv[1] = qke[1] = dz[1] = qnan(c == 4);
    if (c == 5 || c == 6) dz[7] = qnan(c == 6);
    real zi = 0.;
    int kzi = -1;
    my::get_pblh(kte, zi, thv, qke, zw, dz, real(i % 2 ? 2.0 : 1.0), kzi);
    put("pblh_zi", i, zi);
    std::printf("pblh_kzi %d %d\n", i, kzi);
  }
  return 0;
}

// test_mynn_column nanpoints_mynn: the points of nan_points_mynn.hpp on CPPMPAS's mym_predict, mynn_tendencies,
// mym_condensation and dmp_mf (the constants of init_pbl), in the format of nan_points_mynn_ref.cpp (MPAS's own)
struct PortPoints {
  cppmpas::phys::mynn::Const C = ph::mynn_init_pbl();
  std::vector<real> len(nan_points_mynn::Len l);
  using Arr = nan_points_mynn::Arr;
  static constexpr int N = nan_points_mynn::N;
  std::vector<real> pred(nan_points_mynn::Pred p) {
    namespace my = cppmpas::phys::mynn;
    const int kte = p.kte;
    Arr wt(N, 0), di(N, 0);
    my::mym_predict(C, kte, p.closure, p.delt, p.dz.data(), p.ust, p.flt, p.flq, p.pmz, p.phh, p.el.data(),
                    p.dfq.data(), p.rho.data(), p.pdk.data(), p.pdt.data(), p.pdq.data(), p.pdc.data(), p.qke.data(),
                    p.tsq.data(), p.qsq.data(), p.cov.data(), p.s_aw.data(), p.s_awqke.data(), p.edmf_tke != 0,
                    wt.data(), di.data(), p.tkebudget != 0, cppmpas::ColumnSlots());
    std::vector<real> o;
    for (Arr* a : {&p.qke, &p.tsq, &p.qsq, &p.cov, &wt})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
  std::vector<real> tend(nan_points_mynn::Tend t) {
    namespace my = cppmpas::phys::mynn;
    const int kte = t.kte;
    Arr du(N, 0), dv(N, 0), dth(N, 0), dqv(N, 0), dqc(N, 0), dqi(N, 0), dqs(N, 0), dqnc(N, 0), dqni(N, 0),
        dqnwfa(N, 0), dqnifa(N, 0), dqnbca(N, 0), doz(N, 0);
    my::TendIn I{};
    I.dz = t.dz.data(); I.rho = t.rho.data(); I.u = t.u.data(); I.v = t.v.data(); I.th = t.th.data();
    I.tk = t.tk.data(); I.qv = t.qv.data(); I.qc = t.qc.data(); I.qi = t.qi.data(); I.qs = t.qs.data();
    I.qnc = t.qnc.data(); I.qni = t.qni.data(); I.p = t.p.data(); I.exner = t.exner.data();
    I.sqv = t.sqv.data(); I.sqc = t.sqc.data(); I.sqi = t.sqi.data(); I.sqs = t.sqs.data();
    I.qnwfa = t.qnwfa.data(); I.qnifa = t.qnifa.data(); I.qnbca = t.qnbca.data(); I.ozone = t.ozone.data();
    I.tcd = t.tcd.data(); I.qcd = t.qcd.data(); I.dfm = t.dfm.data(); I.dfh = t.dfh.data();
    I.diss_heat = t.diss_heat.data();
    I.s_aw = t.s_aw.data(); I.s_awthl = t.s_awthl.data(); I.s_awqt = t.s_awqt.data(); I.s_awqv = t.s_awqv.data();
    I.s_awqc = t.s_awqc.data(); I.s_awu = t.s_awu.data(); I.s_awv = t.s_awv.data(); I.s_awqnc = t.s_awqnc.data();
    I.s_awqni = t.s_awqni.data(); I.s_awqnwfa = t.s_awqnwfa.data(); I.s_awqnifa = t.s_awqnifa.data();
    I.s_awqnbca = t.s_awqnbca.data();
    I.sd_aw = t.sd_aw.data(); I.sd_awthl = t.sd_awthl.data(); I.sd_awqt = t.sd_awqt.data();
    I.sd_awqv = t.sd_awqv.data(); I.sd_awqc = t.sd_awqc.data(); I.sd_awu = t.sd_awu.data();
    I.sd_awv = t.sd_awv.data();
    I.sub_thl = t.sub_thl.data(); I.sub_sqv = t.sub_sqv.data(); I.sub_u = t.sub_u.data(); I.sub_v = t.sub_v.data();
    I.det_thl = t.det_thl.data(); I.det_sqv = t.det_sqv.data(); I.det_sqc = t.det_sqc.data();
    I.det_u = t.det_u.data(); I.det_v = t.det_v.data();
    I.delt = t.delt; I.psfc = t.psfc; I.ust = t.ust; I.flt = t.flt; I.flq = t.flq; I.flqv = t.flqv;
    I.flqc = t.flqc; I.wspd = t.wspd; I.uoce = t.uoce; I.voce = t.voce;
    I.FLAG_QC = I.FLAG_QI = I.FLAG_QNI = I.FLAG_QS = I.FLAG_QNC = I.FLAG_QNWFA = I.FLAG_QNIFA = true;
    I.bl_mynn_edmf_mom = t.edmf_mom; I.bl_mynn_mixscalars = t.mixscalars; I.bl_mynn_cloudmix = t.cloudmix;
    I.bl_mynn_mixqt = t.mixqt;
    my::TendOut O{};
    O.thl = t.thl.data(); O.sqw = t.sqw.data();
    O.du = du.data(); O.dv = dv.data(); O.dth = dth.data(); O.dqv = dqv.data(); O.dqc = dqc.data();
    O.dqi = dqi.data(); O.dqs = dqs.data(); O.dqni = dqni.data(); O.dqnc = dqnc.data(); O.dqnwfa = dqnwfa.data();
    O.dqnifa = dqnifa.data(); O.dqnbca = dqnbca.data(); O.dozone = doz.data();
    my::mynn_tendencies(C, kte, I, O, cppmpas::ColumnSlots());
    std::vector<real> o;
    for (Arr* a : {&du, &dv, &dth, &dqv, &dqc, &dqi, &dqs, &dqnc, &dqni, &dqnwfa, &dqnifa, &t.thl, &t.sqw})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
  std::vector<real> cond(nan_points_mynn::Cond c) {
    namespace my = cppmpas::phys::mynn;
    const int kte = c.kte;
    Arr qcbl(N, 0), qibl(N, 0), cf(N, 0);
    my::mym_condensation(C, kte, c.dx, c.dz.data(), c.zw.data(), c.xland, c.thl.data(), c.qw.data(), c.qv.data(),
                         c.qc.data(), c.qi.data(), c.qs.data(), c.p.data(), c.exner.data(), c.tsq.data(),
                         c.qsq.data(), c.cov.data(), c.sh.data(), c.el.data(), qcbl.data(), qibl.data(), cf.data(),
                         c.pblh, c.hfx, c.vt.data(), c.vq.data(), c.th.data(), c.sgm.data(), c.rmo, 0,
                         c.rstoch.data(), c.pdf, cppmpas::ColumnSlots());
    std::vector<real> o;
    for (Arr* a : {&qcbl, &qibl, &cf, &c.vt, &c.vq, &c.sgm})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
  std::vector<real> mf(nan_points_mynn::Mf m) {
    namespace my = cppmpas::phys::mynn;
    const int kte = m.kte;
    Arr ea(N, 0), ew(N, 0), eqt(N, 0), ethl(N, 0), eent(N, 0), eqc(N, 0), saw(N, 0), sthl(N, 0), sqt(N, 0),
        sqv(N, 0), sqc(N, 0), su(N, 0), sv(N, 0), sqke(N, 0), sqnc(N, 0), sqni(N, 0), sqnwfa(N, 0), sqnifa(N, 0),
        sqnbca(N, 0), subthl(N, 0), subsqv(N, 0), subu(N, 0), subv(N, 0), dthl(N, 0), dsqv(N, 0), dsqc(N, 0),
        du(N, 0), dv(N, 0);
    real maxwidth = 0, maxmf = 0, ztop = 0;
    int ktop = 0;
    my::MfIn mi{m.zw.data(), m.dz.data(), m.p.data(), m.rho.data(), m.u.data(), m.v.data(), m.w.data(),
                m.th.data(), m.thl.data(), m.thv.data(), m.tk.data(), m.qt.data(), m.qv.data(), m.qc.data(),
                m.qke.data(), m.qnc.data(), m.qni.data(), m.qnwfa.data(), m.qnifa.data(), m.qnbca.data(),
                m.exner.data(), m.dt, m.ust, m.flt, m.fltv, m.flq, m.flqv, m.pblh, m.dx, m.landsea, m.ts, m.psig,
                m.kpbl, m.scal != 0, m.rstoch.data(), m.mom != 0, m.tke != 0};
    my::MfOut mo{m.vt.data(), m.vq.data(), m.sgm.data(), ea.data(), ew.data(), eqt.data(), ethl.data(),
                 eent.data(), eqc.data(), saw.data(), sthl.data(), sqt.data(), sqv.data(), sqc.data(), su.data(),
                 sv.data(), sqke.data(), sqnc.data(), sqni.data(), sqnwfa.data(), sqnifa.data(), sqnbca.data(),
                 subthl.data(), subsqv.data(), subu.data(), subv.data(), dthl.data(), dsqv.data(), dsqc.data(),
                 du.data(), dv.data(), m.qc_bl.data(), m.cldfra_bl.data(), &maxwidth, &maxmf, &ztop, &ktop};
    my::dmp_mf(C, kte, mi, mo, cppmpas::ColumnSlots());
    std::vector<real> o = {maxmf, real(ktop), ztop, maxwidth};
    for (Arr* a : {&ea, &ew, &eqt, &ethl, &eent, &eqc})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    for (Arr* a : {&saw, &sthl, &sqt, &sqv, &sqc})
      for (int k = 1; k <= kte + 1; ++k) o.push_back((*a)[k]);
    for (Arr* a : {&subthl, &subsqv, &dthl, &dsqv, &dsqc, &m.vt, &m.vq, &m.qc_bl, &m.cldfra_bl})
      for (int k = 1; k <= kte; ++k) o.push_back((*a)[k]);
    return o;
  }
};
std::vector<real> PortPoints::len(nan_points_mynn::Len l) {
  namespace my = cppmpas::phys::mynn;
  Arr el(N, 0), qkw(N, 0);
  my::mym_length(C, l.kte, l.xland, l.dz.data(), l.dx, l.zw.data(), l.rmo, l.flt, l.fltv, l.flq, l.vt.data(),
                 l.vq.data(), l.u1.data(), l.v1.data(), l.qke.data(), l.dtv.data(), el.data(), l.zi, l.theta.data(),
                 qkw.data(), l.psig, l.cldfra.data(), l.mixlength, l.edmf_w1.data(), l.edmf_a1.data(),
                 cppmpas::ColumnSlots());
  std::vector<real> o;
  for (Arr* a : {&el, &qkw})
    for (int k = 1; k <= l.kte; ++k) o.push_back((*a)[k]);
  return o;
}
int nanpoints_mynn() {
  PortPoints pp;
  nan_points_mynn::mynn_points(pp);
  return 0;
}

int main(int argc, char** argv) {
  if (argc == 2 && std::strcmp(argv[1], "guards") == 0) return guards();
  if (argc == 2 && std::strcmp(argv[1], "nanpoints") == 0) return nanpoints();
  if (argc == 2 && std::strcmp(argv[1], "nanpoints_mynn") == 0) return nanpoints_mynn();
  if (argc != 3) {
    std::fprintf(stderr, "usage: test_mynn_column <in.bin> <out.bin> | guards | nanpoints | nanpoints_mynn\n");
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
        if (std::fread(r.r.data(), sizeof(real), r.r.size(), in) != r.r.size()) throw cppmpas::Error("short in.bin");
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
    const bool do_restart = hdr[6] == 1, dacycling = hdr[7] == 1;
    const char* cu_names[] = {"off", "cu_grell_freitas", "cu_kain_fritsch"};
    const std::string convection = cu_names[hdr[8]];
    const std::string radt_lw = hdr[9] == 1 ? "rrtmg_lw" : "off", radt_sw = hdr[9] == 1 ? "rrtmg_sw" : "off";
    const real dt = rec("dtl").r[0], len_disp = rec("dtl").r[1];
    // mp_thompson_aerosols when in.bin has the record "aers" (columns.py): nc, nifa, nwfa after nr
    const bool aers = by_name.count("aers") != 0;
    const std::string microp = aers ? "mp_thompson_aerosols" : "mp_thompson", pbl = "bl_mynn";
    const int iqv = 1, iqc = 2, iqr = 3, iqi = 4, iqs = 5, iqg = 6, ini = 7;
    const int inc = aers ? 9 : -1, inifa = aers ? 10 : -1, inwfa = aers ? 11 : -1;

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
    tp.index_qv = iqv; tp.index_qc = iqc; tp.index_qr = iqr; tp.index_qi = iqi; tp.index_qs = iqs; tp.index_qg = iqg;
    tp.index_ni = ini;
    tp.f_ni = true;  // init_physics_flags: index_ni > -1 (ni with bl_mynn); nc, nifa, nwfa with aers
    tp.index_nc = inc; tp.index_nifa = inifa; tp.index_nwfa = inwfa;
    tp.f_nc = tp.f_nifa = tp.f_nwfa = aers;
    tp.surface_pressure = R("surface_pressure");
    tp.exner = C("exner");
    tp.pressure_base = C("pressure_base");
    tp.pressure_p = C("pressure_p");
    tp.uReconstructZonal = C("uReconstructZonal");
    tp.uReconstructMeridional = C("uReconstructMeridional");
    tp.plrad = R("plrad");

    ph::PblPools bp;
    bp.nVertLevels = nV;
    bp.pbl_scheme = pbl;
    bp.xland = C("xland");
    bp.hfx = C("hfx"); bp.qfx = C("qfx"); bp.ust = C("ust"); bp.wspd = C("wspd"); bp.znt = C("znt");
    bp.hpbl = R("hpbl"); bp.delta = R("delta"); bp.wstar = R("wstar"); bp.kzh = R("kzh"); bp.kzm = R("kzm");
    bp.kzq = R("kzq"); bp.exch_h = R("exch_h");
    bp.kpbl = RI("kpbl");
    bp.rthratenlw = C("rthratenlw"); bp.rthratensw = C("rthratensw");
    bp.rublten = R("rublten"); bp.rvblten = R("rvblten"); bp.rthblten = R("rthblten");
    bp.rqvblten = R("rqvblten"); bp.rqcblten = R("rqcblten"); bp.rqiblten = R("rqiblten");
    bp.rqsblten = R("rqsblten"); bp.rniblten = R("rniblten");
    bp.dt_pbl = dt;
    bp.f_qc = bp.f_qi = bp.f_qs = bp.f_ni = true;
    bp.f_nc = bp.f_nifa = bp.f_nwfa = aers;
    bp.rncblten = R("rncblten"); bp.rnifablten = R("rnifablten"); bp.rnwfablten = R("rnwfablten");
    bp.config_do_restart = do_restart;
    bp.config_len_disp = len_disp;
    bp.mynn.do_DAcycling = dacycling;
    bp.mynn.scaleaware = hdr[10];
    bp.mynn.dheat_opt = hdr[11];
    bp.mynn.tkeadvect = hdr[12] == 1;  // columns.py MYNN_INT
    bp.mynn.tkebudget = hdr[13];
    bp.mynn.cloudpdf = hdr[14];
    bp.mynn.mixlength = hdr[15];
    bp.mynn.stfunc = hdr[16];
    bp.mynn.topdown = hdr[17];
    bp.mynn.edmf = hdr[18];
    bp.mynn.edmf_dd = hdr[19];
    bp.mynn.edmf_mom = hdr[20];
    bp.mynn.edmf_tke = hdr[21];
    bp.mynn.output = hdr[22];
    bp.mynn.mixscalars = hdr[23];
    bp.mynn.cloudmix = hdr[24];
    bp.mynn.mixqt = hdr[25];
    bp.mynn.closure = rec("dtl").r[2];
    bp.meshDensity = C("meshDensity"); bp.skintemp = C("skintemp"); bp.ch = C("ch"); bp.qsfc = C("qsfc");
    bp.rmol = C("rmol");
    bp.el_pbl = R("el_pbl"); bp.cov = R("cov"); bp.qke = R("qke"); bp.qke_adv = R("qke_adv"); bp.qsq = R("qsq");
    bp.tsq = R("tsq"); bp.tke_pbl = R("tke_pbl"); bp.sh3d = R("sh3d"); bp.sm3d = R("sm3d");
    bp.cldfrac_bl = R("cldfrac_bl"); bp.qc_bl = R("qc_bl"); bp.qi_bl = R("qi_bl"); bp.edmf_a = R("edmf_a");
    bp.edmf_ent = R("edmf_ent"); bp.edmf_qc = R("edmf_qc"); bp.edmf_qt = R("edmf_qt"); bp.edmf_thl = R("edmf_thl");
    bp.edmf_w = R("edmf_w"); bp.sub_thl = R("sub_thl"); bp.sub_qv = R("sub_qv"); bp.det_thl = R("det_thl");
    bp.det_qv = R("det_qv"); bp.dqke = R("dqke"); bp.qbuoy = R("qbuoy"); bp.qdiss = R("qdiss");
    bp.qshear = R("qshear"); bp.qwt = R("qwt");
    std::vector<real> maxwidthbl(nC), maxmfbl(nC), zbl_plume(nC);
    std::vector<int> kbl_plume(nC);
    bp.diag_maxwidthbl = FView<real>{maxwidthbl.data(), nC, 1, 1};
    bp.diag_maxmfbl = FView<real>{maxmfbl.data(), nC, 1, 1};
    bp.diag_zbl_plume = FView<real>{zbl_plume.data(), nC, 1, 1};
    bp.diag_kbl_plume = FView<int>{kbl_plume.data(), nC, 1, 1};
    bp.mynn_const = ph::mynn_init_pbl();  // init_pbl

    ph::GetTendPools gp;
    gp.nCells = nCt; gp.nEdges = nE; gp.nCellsSolve = nC; gp.nEdgesSolve = nEs; gp.nVertLevels = nV;
    gp.pbl_scheme = pbl; gp.convection_scheme = convection; gp.microp_scheme = microp;
    gp.radt_lw_scheme = radt_lw; gp.radt_sw_scheme = radt_sw;
    {
      FView<int> coe = RI("cellsOnEdge");
      gp.cellsOnEdge = FView<const int>{coe.p, coe.e0, coe.e1, coe.e2};
    }
    gp.edgeNormalVectors = C("edgeNormalVectors"); gp.east = C("east"); gp.north = C("north");
    gp.theta_m = C("theta_m"); gp.scalars = C("scalars"); gp.mass = C("rho_zz"); gp.mass_edge = C("rho_edge");
    gp.index_qv = iqv; gp.index_qc = iqc; gp.index_qr = iqr; gp.index_qi = iqi; gp.index_qs = iqs;
    gp.index_ni = ini;
    gp.index_nc = inc; gp.index_nifa = inifa; gp.index_nwfa = inwfa;
    gp.tend_u_phys = R("tend_u_phys");
    gp.rublten = C("rublten"); gp.rvblten = C("rvblten"); gp.rthblten = C("rthblten"); gp.rqvblten = C("rqvblten");
    gp.rqcblten = C("rqcblten"); gp.rqiblten = C("rqiblten"); gp.rqsblten = C("rqsblten");
    gp.rniblten = C("rniblten");
    gp.rncblten = C("rncblten"); gp.rnifablten = C("rnifablten"); gp.rnwfablten = C("rnwfablten");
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
      auto dumpv = [&](const char* name, const ph::PArray& a, int k0, int k1) {
        std::vector<real> buf;
        for (int k = k0; k <= k1; ++k)
          for (int i = 1; i <= nC; ++i) buf.push_back(a(i, k));
        put_r(out, name, 2, {nC, k1 - k0 + 1}, buf.data(), buf.size());
      };
      dumpv("@qv_p", v.qv_p, 1, nV); dumpv("@qc_p", v.qc_p, 1, nV); dumpv("@qr_p", v.qr_p, 1, nV);
      dumpv("@qi_p", v.qi_p, 1, nV); dumpv("@qs_p", v.qs_p, 1, nV); dumpv("@qg_p", v.qg_p, 1, nV);
      dumpv("@nc_p", v.nc_p, 1, nV); dumpv("@ni_p", v.ni_p, 1, nV);
      dumpv("@nifa_p", v.nifa_p, 1, nV); dumpv("@nwfa_p", v.nwfa_p, 1, nV);
      dumpv("@u_p", v.u_p, 1, nV); dumpv("@v_p", v.v_p, 1, nV);
      dumpv("@rho_p", v.rho_p, 1, nV); dumpv("@th_p", v.th_p, 1, nV); dumpv("@t_p", v.t_p, 1, nV);
      dumpv("@pi_p", v.pi_p, 1, nV); dumpv("@dz_p", v.dz_p, 1, nV);
      dumpv("@w_p", v.w_p, 1, nV + 1);
      dumpv("@pres_hyd_p", v.pres_hyd_p, 1, nV);
      put_r(out, "@psfc_p", 1, {nC}, v.psfc_p.data(), nC);
      ph::driver_pbl(step, bp, v, 1, nC);
      marker(out, "#C", step);
      put_r(out, "@maxwidthbl_p", 1, {nC}, maxwidthbl.data(), nC);
      put_r(out, "@maxmfbl_p", 1, {nC}, maxmfbl.data(), nC);
      put_r(out, "@zbl_plume_p", 1, {nC}, zbl_plume.data(), nC);
      {
        std::vector<real> kb(kbl_plume.begin(), kbl_plume.end());
        put_r(out, "@kbl_plume_p", 1, {nC}, kb.data(), nC);
      }
      dump_all(out);
      for (int rk = 1; rk <= 2; ++rk) {
        ph::physics_get_tend(gp, rk, 1, R("tend_ru_physics"), R("tend_rtheta_physics"), R("tend_rho_physics"),
                             [](const char*) {});  // one rank: the halo cells hold what in.bin gives them
        marker(out, rk == 1 ? "#D" : "#E", step);
        dump_all(out);
      }
    }
    // a short write (a full disk) is a failed run, never an output that looks complete
    const bool write_error = std::ferror(out) != 0;
    if (std::fclose(out) != 0 || write_error) {
      std::fprintf(stderr, "cannot write %s\n", argv[2]);
      return 1;
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
  return 0;
}
