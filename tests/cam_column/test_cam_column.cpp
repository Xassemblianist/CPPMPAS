// SPDX-License-Identifier: GPL-3.0-or-later
// The C++ side of the CAM radiation column check: test_cam_column <in.bin> <out.bin> <tables dir> runs
// init_o3climatology and camradinit (OZONE_*.TBL, CAM_ABS_DATA.DBL, CAM_AEROPT_DATA.DBL of <tables dir>), then per
// step the CAM alarm's doabsems, driver_cloudiness, driver_radiation_sw_cam and driver_radiation_lw_cam (src/physics)
// on the columns of in.bin in the order harness_cam.F90 runs MPAS's own code, and writes the same records
// (tests/cam_column/columns_cam.py). The aerosols var_array record (12, nAerLevels, nCells + 1) is held as the
// model's twelve constituent arrays (nAerLevels, nCells + 1) and written back for each snapshot.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/field.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/mpas_atmphys_radiation.hpp"
#include "physics/mpas_atmphys_radiation_cam.hpp"
#include "physics/cam/cam_tables.hpp"

using cppmpas::FView;
using cppmpas::real;
namespace ph = cppmpas::phys;

namespace {

struct Rec {
  std::string name;
  std::int32_t kind = 0, nd = 0, dims[4] = {1, 1, 1, 1};
  cppmpas::FStorage<real> r;  // managed memory in the CUDA build: the kernels read the views of it
  cppmpas::FStorage<std::int32_t> iv;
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

void write_header(std::FILE* o, const std::string& name, std::int32_t kind, std::int32_t nd, const std::int32_t* dims) {
  char nm[32];
  std::memset(nm, ' ', 32);
  std::memcpy(nm, name.data(), name.size());
  std::fwrite(nm, 1, 32, o);
  std::int32_t meta[6] = {kind, nd, dims[0], dims[1], dims[2], dims[3]};
  std::fwrite(meta, 4, 6, o);
}
void marker(std::FILE* o, const char* name, int step) {
  const std::int32_t dims[4] = {1, 1, 1, 1};
  write_header(o, name, 1, 1, dims);
  const std::int32_t s = step;
  std::fwrite(&s, 4, 1, o);
}
void dump_all(std::FILE* o) {
  for (const Rec& r : recs) {
    if (r.name == "hdr" || r.name == "dtl" || r.name == "time" || r.name[0] == '@') continue;
    write_header(o, r.name, r.kind, r.nd, r.dims);
    if (r.kind == 0)
      std::fwrite(r.r.data(), sizeof(real), r.r.size(), o);
    else
      std::fwrite(r.iv.data(), 4, r.iv.size(), o);
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stderr, "usage: test_cam_column <in.bin> <out.bin> <tables dir>\n");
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
    const int nC = hdr[0], nV = hdr[1], nsteps = hdr[2];
    if (hdr[8] != 1) throw cppmpas::Error("in.bin is not a CAM case (hdr(9) /= 1)");
    ph::RadiationPools m;
    m.nVertLevels = nV;
    m.nOznLevels = hdr[3];
    m.nMonths = hdr[4];
    m.radt_lw_scheme = "cam_lw";
    m.radt_sw_scheme = "cam_sw";
    m.radt_cld_scheme = "cld_fraction";
    m.radt_cld_overlap = "maximum_random";
    m.radt_cld_dcorrlen = "constant";
    m.microp_scheme = "mp_wsm6";
    m.config_o3climatology = hdr[7] == 1;
    m.config_microp_re = false;
    m.latCell = C("latCell"); m.lonCell = C("lonCell");
    m.skintemp = C("skintemp"); m.snow = C("snow"); m.xice = C("xice"); m.xland = C("xland");
    m.pin = R("pin"); m.ozmixm = R("ozmixm");
    m.sfc_albedo = C("sfc_albedo"); m.sfc_emiss = C("sfc_emiss");
    m.cldfrac = R("cldfrac"); m.o3clim = R("o3clim"); m.o3vmr = R("o3vmr");
    m.rre_cloud = R("rre_cloud"); m.rre_ice = R("rre_ice"); m.rre_snow = R("rre_snow");
    m.glw = R("glw"); m.lwcf = R("lwcf"); m.lwdnb = R("lwdnb"); m.lwdnbc = R("lwdnbc"); m.lwdnt = R("lwdnt");
    m.lwdntc = R("lwdntc"); m.lwupb = R("lwupb"); m.lwupbc = R("lwupbc"); m.lwupt = R("lwupt");
    m.lwuptc = R("lwuptc"); m.olrtoa = R("olrtoa");
    m.coszr = R("coszr"); m.gsw = R("gsw"); m.swcf = R("swcf"); m.swdnb = R("swdnb"); m.swdnbc = R("swdnbc");
    m.swdnt = R("swdnt"); m.swdntc = R("swdntc"); m.swupb = R("swupb"); m.swupbc = R("swupbc");
    m.swupt = R("swupt"); m.swuptc = R("swuptc"); m.swddir = R("swddir"); m.swddni = R("swddni");
    m.swddif = R("swddif");
    m.rthratenlw = R("rthratenlw"); m.rthratensw = R("rthratensw");
    // the aerosols var_array as the model's constituent arrays (index 1..12)
    Rec& aer = rec("aerosols");
    const int naer = aer.dims[0], naerlev = aer.dims[1], ncell = aer.dims[2];
    std::vector<cppmpas::FStorage<real>> constituents(std::size_t(naer) + 1);
    ph::CamPools cp;
    cp.aerosols.resize(1);
    for (int n = 1; n <= naer; ++n) {
      constituents[n].assign(std::size_t(naerlev) * ncell, real(0));
      cp.aerosols.push_back(FView<real>{constituents[n].data(), naerlev, ncell, 1});
    }
    auto aerosols_back = [&]() {
      for (int n = 1; n <= naer; ++n)
        for (int i = 1; i <= ncell; ++i)
          for (int k = 1; k <= naerlev; ++k)
            aer.r[std::size_t(n - 1) + std::size_t(naer) * (std::size_t(k - 1) + std::size_t(naerlev) * (i - 1))] =
                cp.aerosols[n](k, i);
    };
    cp.m_hybi = R("m_hybi");
    cp.m_ps = R("m_ps");
    cp.pressure_base = C("pressure_base");
    // MPAS_to_physics' arrays (the "@" records)
    ph::PhysicsVars v;
    v.ime = nC;
    v.kme = nV + 1;
    auto setv = [&](ph::PArray& a, const char* name, int nk) {
      a.allocate(nC, nV + 1);
      const Rec& r = rec(name);
      for (int k = 1; k <= nk; ++k)
        for (int i = 1; i <= nC; ++i) a(i, k) = r.r[static_cast<std::size_t>(i - 1) + std::size_t(nC) * (k - 1)];
    };
    setv(v.pres_hyd_p, "@pres_hyd_p", nV); setv(v.pres2_hyd_p, "@pres2_hyd_p", nV + 1);
    setv(v.pi_p, "@pi_p", nV); setv(v.t_p, "@t_p", nV); setv(v.t2_p, "@t2_p", nV + 1);
    setv(v.dz_p, "@dz_p", nV); setv(v.pres_p, "@pres_p", nV);
    setv(v.qv_p, "@qv_p", nV); setv(v.qc_p, "@qc_p", nV); setv(v.qi_p, "@qi_p", nV); setv(v.qs_p, "@qs_p", nV);
    setv(v.qr_p, "@qr_p", nV); setv(v.qg_p, "@qg_p", nV); setv(v.zmid_p, "@zmid_p", nV); setv(v.rho_p, "@rho_p", nV);
    ph::RadiationVars r;
    r.dt_radtsw = rec("dtl").r[0];
    r.dt_radtlw = rec("dtl").r[1];
    ph::CamRad cam;
    cam.num_aerosols = naer;
    cam.num_aerlevels = naerlev;
    ph::CamFlags f;
    f.f_qc = f.f_qr = f.f_qi = f.f_qs = true;
    f.dt_dyn = 600.;
    std::vector<std::string> log;
    if (m.config_o3climatology) ph::init_o3climatology(argv[3], m, nC + 1);
    ph::camradinit(argv[3], m, cp, cam, nC + 1, nC, nV, 4, log);
    std::FILE* o = std::fopen(argv[2], "wb");
    if (!o) return 2;
    {  // the module tables camradinit leaves (harness_cam.F90's #T records: CAM's r8, kind 2 in the FP32 build)
      const auto& T = cam.tables;
      auto put = [&](const char* name, const std::vector<double>& a) {
        const std::int32_t dims[4] = {static_cast<std::int32_t>(a.size()), 1, 1, 1};
        write_header(o, name, sizeof(real) == 8 ? 0 : 2, 1, dims);
        std::fwrite(a.data(), 8, a.size(), o);
      };
      auto arr = [](const double* p, std::size_t n) { return std::vector<double>(p, p + n); };
      auto sum = [](const std::vector<double>& a) {  // gfortran's SUM: sequential from +0.0
        double s = 0.0;
        for (double x : a) s = s + x;
        return s;
      };
      marker(o, "#T", 0);
      put("t_estbl", arr(T.estbl, ph::cam::plenest));
      put("t_estblh2o", arr(T.estblh2o, ph::cam::ntemp + 1));
      put("t_pcf", arr(T.pcf, 6));
      put("t_scalars", {T.tmin, T.tmax, T.epsqs, T.tmelt, T.gravit, T.rga, T.gravmks, T.cpair, T.epsilo, T.sslp,
                        T.stebol, T.rgsslp, T.dpfo3, T.dpfco2, T.cplos, T.cplol, T.mwdry, T.mwco2, T.amd, T.amco2, T.p0,
                        T.c16, T.c17, T.c26, T.c27, double(T.mxaerl)});
      const std::size_t no = ph::cam::n_opt, nh = ph::cam::n_h2o;
      put("t_ksul", arr(T.ksul, no)); put("t_wsul", arr(T.wsul, no)); put("t_gsul", arr(T.gsul, no));
      put("t_ksslt", arr(T.ksslt, no)); put("t_wsslt", arr(T.wsslt, no)); put("t_gsslt", arr(T.gsslt, no));
      put("t_kcphil", arr(T.kcphil, no)); put("t_wcphil", arr(T.wcphil, no)); put("t_gcphil", arr(T.gcphil, no));
      std::vector<double> o19;
      for (const double* p : {T.kbg, T.wbg, T.gbg, T.kcphob, T.wcphob, T.gcphob, T.kcb, T.wcb, T.gcb, T.kvolc, T.wvolc,
                              T.gvolc})
        o19.insert(o19.end(), p, p + ph::cam::nspint);
      put("t_opt19", o19);
      std::vector<double> dst;
      for (const auto* p : {&T.kdst, &T.wdst, &T.gdst}) dst.insert(dst.end(), &(*p)[0][0], &(*p)[0][0] + 4 * ph::cam::nspint);
      put("t_dst", dst);
      put("t_h2o", {sum(arr(T.ah2onw, nh)), sum(arr(T.eh2onw, nh)), sum(arr(T.ah2ow, nh)), sum(arr(T.cn_ah2ow, nh)),
                    sum(arr(T.cn_eh2ow, nh)), sum(arr(T.ln_ah2ow, nh)), sum(arr(T.ln_eh2ow, nh)),
                    T.ah2onw[ph::cam::CamTables::ix5(3, 4, 5, 6, 7)],
                    T.eh2onw[ph::cam::CamTables::ix5(10, 10, 25, 21, 7)],
                    T.ln_eh2ow[ph::cam::CamTables::ix5(1, 1, 1, 1, 1)]});
    }
    aerosols_back();
    marker(o, "#I", 0);
    dump_all(o);
    const auto& tm = rec("time").r;
    for (int step = 1; step <= nsteps; ++step) {
      const real xtime_s = tm[std::size_t(5 * (step - 1))];
      r.julday = static_cast<int>(std::lround(tm[std::size_t(5 * (step - 1) + 1)]));
      r.curr_julday = tm[std::size_t(5 * (step - 1) + 2)];
      r.gmt = tm[std::size_t(5 * (step - 1) + 3)];
      r.year = 2026;
      cam.doabsems = tm[std::size_t(5 * (step - 1) + 4)] == 1.0;
      r.sw_ran = false;
      ph::driver_cloudiness(m, v, r, 1, nC);
      ph::driver_radiation_sw_cam(xtime_s, m, cp, v, r, cam, f, 1, nC);
      ph::driver_radiation_lw_cam(xtime_s, m, cp, v, r, cam, f, 1, nC);
      aerosols_back();
      marker(o, "#S", step);
      dump_all(o);
    }
    // a short write (a full disk) is a failed run, never an output that looks complete
    const bool write_error = std::ferror(o) != 0;
    if (std::fclose(o) != 0 || write_error) {
      std::fprintf(stderr, "cannot write %s\n", argv[2]);
      return 1;
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "test_cam_column: %s\n", e.what());
    return 1;
  }
  return 0;
}
