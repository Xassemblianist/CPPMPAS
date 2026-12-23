// SPDX-License-Identifier: GPL-3.0-or-later
// See mpas_atmphys_driver.hpp. CORE = mpas_atm_core.F, CT = physics/mpas_atmphys_control.F, MG =
// physics/mpas_atmphys_manager.F, IN = physics/mpas_atmphys_init.F, DR = physics/mpas_atmphys_driver.F,
// TI = dynamics/mpas_atm_time_integration.F (MPAS v8.4.2).
#include "physics/mpas_atmphys_driver.hpp"

#include <cmath>
#include <cstdlib>
#include <limits>

#include "core/error.hpp"
#include "core/halo.hpp"
#include "core/libm.hpp"
#include "core/mpas_timekeeping.hpp"
#include "core/par.hpp"
#include "core/timers.hpp"
#include "io/mpas_streams.hpp"
#include "physics/module_mp_wsm6.hpp"
#include "physics/mpas_atmphys_constants.hpp"
#include "physics/mpas_atmphys_convection.hpp"
#include "physics/mpas_atmphys_driver_lsm.hpp"
#include "physics/mpas_atmphys_driver_lsm_noahmp.hpp"
#include "physics/mpas_atmphys_driver_oml.hpp"
#include "physics/mpas_atmphys_gwdo.hpp"
#include "physics/mpas_atmphys_landuse.hpp"
#include "physics/mpas_atmphys_update_surface.hpp"
#include "physics/mpas_atmphys_microphysics.hpp"
#include "physics/mpas_atmphys_pbl.hpp"
#include "physics/mpas_atmphys_todynamics.hpp"

namespace cppmpas::phys {

namespace {

template <class T> FView<const T> cv(const FArray<T>& a) { return a.view(); }

// A time interval string of the namelist ("DD_hh:mm:ss", "hh:mm:ss", "mm:ss" or "ss"; mpas_set_timeInterval) in
// whole seconds. Fractions are refused.
long long interval_seconds(const std::string& t) {
  // the streams' reader of the same MPAS routine (io/mpas_streams.cpp, mpas_set_timeInterval's forms: blanks around a
  // part, a '+', the parts' list-directed reads), so that the 'surface' stream's input_interval it accepted there is
  // the same interval here (MG:557-562 sets the sfcbdy alarm from it)
  const long long sec = ::cppmpas::interval_seconds(t);
  if (sec <= 0) throw Error("time interval '" + t + "' is not positive");
  return sec;
}

int num(const std::string& ts, std::size_t p, std::size_t n) { return std::atoi(ts.substr(p, n).c_str()); }

int scalar_index(const State& s, const char* n) {
  for (std::size_t k = 0; k < s.scalar_names.size(); ++k)
    if (s.scalar_names[k] == n) return static_cast<int>(k) + 1;
  return -1;  // MPAS's index of an inactive constituent (mpas_atm_core_interface.F)
}

RadiationPools radiation_pools(PhysicsRun& r, const Mesh& m, RegistryPools& p) {
  RadiationPools q;
  q.nVertLevels = m.nVertLevels;
  q.nOznLevels = p.dim("nOznLevels", false);
  q.nMonths = p.dim("nMonths", false);
  q.radt_lw_scheme = r.cfg.config_radt_lw_scheme;
  q.radt_sw_scheme = r.cfg.config_radt_sw_scheme;
  q.radt_cld_scheme = r.cfg.config_radt_cld_scheme;
  q.radt_cld_overlap = r.cfg.config_radt_cld_overlap;
  q.radt_cld_dcorrlen = r.cfg.config_radt_cld_dcorrlen;
  q.microp_scheme = r.cfg.config_microp_scheme;
  q.config_o3climatology = r.cfg.config_o3climatology;
  q.config_microp_re = r.cfg.config_microp_re;
  if (q.config_microp_re && (q.microp_scheme == "mp_thompson" || q.microp_scheme == "mp_thompson_aerosols" ||
                             q.microp_scheme == "mp_wsm6")) {  // RL:417-420, RS:499-501
    q.re_cloud = cv(p.R("re_cloud"));
    q.re_ice = cv(p.R("re_ice"));
    q.re_snow = cv(p.R("re_snow"));
  }
  q.f_qc = r.f_qc;
  q.f_qi = r.f_qi;
  q.latCell = cv(m.latCell);
  q.lonCell = cv(m.lonCell);
  q.meshDensity = cv(m.meshDensity);
  q.config_len_disp = r.cfg.config_len_disp;
  q.skintemp = cv(p.R("skintemp"));
  q.snow = cv(p.R("snow"));
  q.xice = cv(p.R("xice"));
  q.xland = cv(p.R("xland"));
  q.pin = p.v("pin");
  q.ozmixm = p.v("ozmixm");
  q.sfc_albedo = cv(p.R("sfc_albedo"));
  q.sfc_emiss = cv(p.R("sfc_emiss"));
#define CPPMPAS_P(x) q.x = p.v(#x);
  CPPMPAS_P(cldfrac) CPPMPAS_P(o3clim) CPPMPAS_P(o3vmr) CPPMPAS_P(rre_cloud) CPPMPAS_P(rre_ice) CPPMPAS_P(rre_snow)
  CPPMPAS_P(glw) CPPMPAS_P(lwcf) CPPMPAS_P(lwdnb) CPPMPAS_P(lwdnbc) CPPMPAS_P(lwdnt) CPPMPAS_P(lwdntc)
  CPPMPAS_P(lwupb) CPPMPAS_P(lwupbc) CPPMPAS_P(lwupt) CPPMPAS_P(lwuptc) CPPMPAS_P(olrtoa)
  CPPMPAS_P(coszr) CPPMPAS_P(gsw) CPPMPAS_P(swcf) CPPMPAS_P(swdnb) CPPMPAS_P(swdnbc) CPPMPAS_P(swdnt)
  CPPMPAS_P(swdntc) CPPMPAS_P(swupb) CPPMPAS_P(swupbc) CPPMPAS_P(swupt) CPPMPAS_P(swuptc) CPPMPAS_P(swddir)
  CPPMPAS_P(swddni) CPPMPAS_P(swddif) CPPMPAS_P(rthratenlw) CPPMPAS_P(rthratensw)
#undef CPPMPAS_P
  if (q.microp_scheme == "mp_thompson_aerosols") {  // RS:533-535
    q.taod5502d = p.v("taod5502d");
    q.taod5503d = p.v("taod5503d");
  }
  return q;
}

// the CAM radiation's pools (mpas_atmphys_radiation_cam.hpp): the aerosols var_array (Registry.xml:1752-1790, index
// order), m_hybi, m_ps and pressure_base
CamPools cam_pools(PhysicsRun& r, Diag& d, RegistryPools& p) {
  (void)r;
  CamPools q;
  q.aerosols.resize(1);
  for (const char* n : {"sul", "sslt", "dust1", "dust2", "dust3", "dust4", "ocpho", "bcpho", "ocphi", "bcphi", "bg", "volc"})
    q.aerosols.push_back(p.v(n));
  q.m_hybi = p.v("m_hybi");
  q.m_ps = p.v("m_ps");
  q.pressure_base = cv(d.pressure_base);
  return q;
}
CamFlags cam_flags(const PhysicsRun& r) {
  CamFlags f;
  f.f_qc = r.f_qc;
  f.f_qr = r.f_qr;
  f.f_qi = r.f_qi;
  f.f_qs = r.f_qs;
  f.dt_dyn = r.dt_dyn;
  return f;
}

LsmConfig lsm_config(const PhysicsRun& r) {
  LsmConfig c;
  c.config_lsm_scheme = r.cfg.config_lsm_scheme;
  c.config_microp_scheme = r.cfg.config_microp_scheme;
  c.config_convection_scheme = r.cfg.config_convection_scheme;
  c.input_soil_data = r.cfg.input_soil_data;
  c.config_sfc_albedo = r.cfg.config_sfc_albedo;
  c.config_sfc_snowalbedo = r.cfg.config_sfc_snowalbedo;
  c.config_do_restart = r.cfg.config_do_restart;
  return c;
}

// isice: isice_lu(1), which the caller read outside any AsyncRegion (PhysicsRun::isice)
LsmPools lsm_pools(const Mesh& m, State& s, RegistryPools& p, bool convection, int isice) {
  LsmPools q;
  q.nCells = m.nCells;
  q.nCellsSolve = m.nCellsSolve();
  q.nSoilLevels = p.dim("nSoilLevels", false);
  std::string lu = p.C("mminlu");
  while (!lu.empty() && lu.back() == ' ') lu.pop_back();
  q.mminlu = lu;
  q.isice = isice;
  q.isltyp = p.vi("isltyp");
  q.ivgtyp = p.vi("ivgtyp");
#define CPPMPAS_P(x) q.x = p.v(#x);
  CPPMPAS_P(shdmin) CPPMPAS_P(shdmax) CPPMPAS_P(snoalb) CPPMPAS_P(sfc_albbck) CPPMPAS_P(snow) CPPMPAS_P(snowc)
  CPPMPAS_P(snowh) CPPMPAS_P(tmn) CPPMPAS_P(skintemp) CPPMPAS_P(vegfra) CPPMPAS_P(xice) CPPMPAS_P(xland)
  CPPMPAS_P(dzs) CPPMPAS_P(sh2o) CPPMPAS_P(smcrel) CPPMPAS_P(smois) CPPMPAS_P(tslb)
  CPPMPAS_P(acsnom) CPPMPAS_P(acsnow) CPPMPAS_P(canwat) CPPMPAS_P(chs) CPPMPAS_P(chs2) CPPMPAS_P(chklowq)
  CPPMPAS_P(cpm) CPPMPAS_P(cqs2) CPPMPAS_P(glw) CPPMPAS_P(grdflx) CPPMPAS_P(gsw) CPPMPAS_P(hfx) CPPMPAS_P(lai)
  CPPMPAS_P(lh) CPPMPAS_P(noahres) CPPMPAS_P(potevp) CPPMPAS_P(qfx) CPPMPAS_P(qgh) CPPMPAS_P(qsfc) CPPMPAS_P(br)
  CPPMPAS_P(sfc_albedo) CPPMPAS_P(sfc_emibck) CPPMPAS_P(sfc_emiss) CPPMPAS_P(sfcrunoff) CPPMPAS_P(smstav)
  CPPMPAS_P(smstot) CPPMPAS_P(snotime) CPPMPAS_P(snopcx) CPPMPAS_P(swddif) CPPMPAS_P(swddir) CPPMPAS_P(udrunoff)
  CPPMPAS_P(z0) CPPMPAS_P(znt) CPPMPAS_P(sr) CPPMPAS_P(q2) CPPMPAS_P(t2m)
  CPPMPAS_P(th2m)
#undef CPPMPAS_P
  // rainncv is a field of the microphysics packages (Registry.xml:2604-2606): lsm_to_MPAS gets its pointer always
  // (mpas_atmphys_driver_lsm.F:533), but the land surface and the sea ice read it only with a microphysics scheme
  // (:449-459, mpas_atmphys_driver_seaice.F:297-304); with config_microp_scheme = 'off' (RGXMP, RGCPXMP) it is not
  // allocated
  if (p.packages.on.count("mp_kessler_in") || p.packages.on.count("mp_thompson_in") ||
      p.packages.on.count("mp_thompson_aers_in") || p.packages.on.count("mp_wsm6_in"))
    q.rainncv = p.v("rainncv");
  // raincv is a field of the convection packages (Registry.xml:2687-2689): the land surface and the sea ice read it
  // only with a convection scheme (mpas_atmphys_driver_lsm.F:460-467, mpas_atmphys_driver_seaice.F:305-310)
  if (convection) q.raincv = p.v("raincv");
  q.surface_pressure = s.surface_pressure.view();  // diag surface_pressure (State in CPPMPAS)
  if (p.packages.on.count("sf_noahmp_in")) {
    q.t2mxy = p.v("t2mxy");
    q.q2mxy = p.v("q2mxy");
  }
  return q;
}

// The pool arrays of the Noah-MP path (physics/mpas_atmphys_driver_lsm_noahmp.hpp); time level 1 of the state
NoahmpPools noahmp_pools(const PhysicsRun& r, const Mesh& m, const State& s, const Diag& d, RegistryPools& p) {
  const PhysicsConfig& c = r.cfg;
  NoahmpPools q;
  q.nCellsSolve = m.nCellsSolve();
  q.nSoilLevels = p.dim("nSoilLevels", false);
  q.nSnowLevels = p.dim("nSnowLevels", false);
  q.nVertLevels = m.nVertLevels;
  q.microp = c.config_microp_scheme != "off";
  q.convection = c.config_convection_scheme != "off";
#define CPPMPAS_X(x) q.x = p.v(#x);
  CPPMPAS_NOAHMP_POOL_SOIL(CPPMPAS_X) CPPMPAS_NOAHMP_POOL_SNOW(CPPMPAS_X)
#undef CPPMPAS_X
#define CPPMPAS_X(x) \
  if (std::string(#x) != "rainncv" && std::string(#x) != "snowncv" && std::string(#x) != "graupelncv") q.x = p.v(#x);
  CPPMPAS_NOAHMP_POOL_REAL(CPPMPAS_X)
#undef CPPMPAS_X
#define CPPMPAS_X(x) q.x = p.vi(#x);
  CPPMPAS_NOAHMP_POOL_INT(CPPMPAS_X)
#undef CPPMPAS_X
  // DL:94-118: rainncv, snowncv, graupelncv (microphysics packages) and raincv (convection) are read only with
  // their schemes
  if (q.microp) {
    q.rainncv = p.v("rainncv");
    q.snowncv = p.v("snowncv");
    q.graupelncv = p.v("graupelncv");
  }
  if (q.convection) q.raincv = p.v("raincv");
  q.iopt = c.noahmp;
  q.sf_urban_physics = c.config_urban_physics ? 1 : 0;  // LI:281-286
  if (q.iopt.soil > 1) {  // LI:309-320
    q.soilcl1 = cv(p.R("soilcl1"));
    q.soilcl2 = cv(p.R("soilcl2"));
    q.soilcl3 = cv(p.R("soilcl3"));
    q.soilcl4 = cv(p.R("soilcl4"));
    q.soilcomp = cv(p.R("soilcomp"));
  }
  q.latCell = cv(m.latCell);
  q.zgrid = cv(m.zgrid);
  q.theta_m = cv(s.theta_m);
  q.scalars = cv(s.scalars);
  q.index_qv = r.index_qv;
  q.exner = cv(d.exner);
  q.pressure_base = cv(d.pressure_base);
  q.pressure_p = cv(d.pressure_p);
  q.uReconstructZonal = cv(d.uReconstructZonal);
  q.uReconstructMeridional = cv(d.uReconstructMeridional);
  return q;
}

FView<const real> pv(const PArray& a, int kme) { return FView<const real>{a.data(), a.ldi, kme, 1}; }
FView<const real> sv(const WorkArray& a) {
  return FView<const real>{a.data(), static_cast<int>(a.size()), 1, 1};
}

ConvectionPools convection_pools(PhysicsRun& r, const Mesh& m, RegistryPools& p) {
  ConvectionPools q;
  q.nVertLevels = m.nVertLevels;
  q.convection_scheme = r.cfg.config_convection_scheme;
  q.config_do_restart = r.cfg.config_do_restart;
  q.config_len_disp = r.cfg.config_len_disp;
  q.config_bucket_rainc = r.cfg.config_bucket_rainc;
  q.meshDensity = cv(m.meshDensity);
  q.xland = cv(p.R("xland"));
  q.hfx = cv(p.R("hfx"));
  q.qfx = cv(p.R("qfx"));
  q.cuprec = p.v("cuprec");
  q.raincv = p.v("raincv");
  q.rainc = p.v("rainc");
  q.i_rainc = p.vi("i_rainc");
  const bool kf = r.cfg.config_convection_scheme == "cu_kain_fritsch";
  // rqvdynten, rucuten, rvcuten: cu_grell_freitas_in / cu_ntiedtke_in (Registry.xml), not Kain-Fritsch's
  if (!kf) q.rqvdynten = cv(p.R("rqvdynten"));
  q.rqvblten = cv(p.R("rqvblten"));
  q.rthblten = cv(p.R("rthblten"));
  q.rthratenlw = cv(p.R("rthratenlw"));
  q.rthratensw = cv(p.R("rthratensw"));
  q.rthcuten = p.v("rthcuten");
  q.rqvcuten = p.v("rqvcuten");
  q.rqccuten = p.v("rqccuten");
  q.rqicuten = p.v("rqicuten");
  if (!kf) {
    q.rucuten = p.v("rucuten");
    q.rvcuten = p.v("rvcuten");
  }
  q.dt_dyn = r.dt_dyn;
  q.dt_cu = r.dt_cu;
  q.n_cu = r.n_cu;
  q.f_qc = r.f_qc;
  q.f_qi = r.f_qi;
  q.f_qr = r.f_qr;
  q.f_qs = r.f_qs;
  q.l_acrain = r.l_acrain;
  if (kf) {  // CV:752-785, 949-971, 1014-1056: cu_kain_fritsch_in
    q.areaCell = cv(m.areaCell);
#define CPPMPAS_P(x) q.x = p.v(#x);
    CPPMPAS_P(cubot) CPPMPAS_P(cutop) CPPMPAS_P(nca) CPPMPAS_P(w0avg) CPPMPAS_P(rqrcuten) CPPMPAS_P(rqscuten)
#undef CPPMPAS_P
    if (!r.kf_tables.s.empty()) q.kf_tables = r.kf_tables.get();
  }
  if (r.cfg.config_convection_scheme == "cu_grell_freitas") {  // CV:427-433, 655-720: cu_grell_freitas_in
    q.config_gfconv_closure_deep = r.cfg.config_gfconv_closure_deep;
    q.config_gfconv_closure_shallow = r.cfg.config_gfconv_closure_shallow;
    q.areaCell = cv(m.areaCell);
    q.zgrid = cv(m.zgrid);
    q.gsw = cv(p.R("gsw"));
    q.kpbl = cv(p.I("kpbl"));
#define CPPMPAS_P(x) q.x = p.v(#x);
    CPPMPAS_P(cubot) CPPMPAS_P(cutop) CPPMPAS_P(xmb_total) CPPMPAS_P(xmb_shallow) CPPMPAS_P(qc_cu) CPPMPAS_P(qi_cu)
#undef CPPMPAS_P
    q.k22_shallow = p.vi("k22_shallow");
    q.kbcon_shallow = p.vi("kbcon_shallow");
    q.ktop_shallow = p.vi("ktop_shallow");
    q.ktop_deep = p.vi("ktop_deep");
  }
  return q;
}

// mynn::Options of the namelist (PB:854-870: mynn_bl_driver's bl_mynn_* arguments) and config_do_DAcycling (PB:813)
mynn::Options mynn_options(const PhysicsConfig& c) {
  mynn::Options o;
  o.tkeadvect = c.config_mynn_tkeadvect;
  o.tkebudget = c.config_mynn_tkebudget;
  o.cloudpdf = c.config_mynn_cloudpdf;
  o.mixlength = c.config_mynn_mixlength;
  o.stfunc = c.config_mynn_stfunc;
  o.topdown = c.config_mynn_topdown;
  o.scaleaware = c.config_mynn_scaleaware;
  o.dheat_opt = c.config_mynn_dheat_opt;
  o.edmf = c.config_mynn_edmf;
  o.edmf_dd = c.config_mynn_edmf_dd;
  o.edmf_mom = c.config_mynn_edmf_mom;
  o.edmf_tke = c.config_mynn_edmf_tke;
  o.output = c.config_mynn_edmf_output;
  o.mixscalars = c.config_mynn_mixscalars;
  o.cloudmix = c.config_mynn_mixclouds;
  o.mixqt = c.config_mynn_mixqt;
  o.closure = c.config_mynn_closure;
  o.do_DAcycling = c.config_do_DAcycling;
  return o;  // icloud_bl = spp_pbl = 0 (mpas_atmphys_vars.F:418-419)
}

// physics/mpas_atmphys_update.F:72-254 update_radiation_diagnostics: the 16 radiation accumulators gain the fluxes
// of the last radiation call times dt_dyn every step; when l_acradt, each one above bucket_radt rolls over once
// (its i_ counter + 1, bucket_radt subtracted). The fields in MPAS's order: swdnb, swdnbc, swdnt, swdntc, swupb,
// swupbc, swupt, swuptc, then the same of lw.
struct RadiationBuckets {
  FView<const real> flux[16];
  FView<real> acc[16];
  FView<int> count[16];
};
void update_radiation_diagnostics(RegistryPools& p, real bucket_radt, real dt_dyn, bool l_acradt, int its, int ite) {
  static const char* const names[16] = {"swdnb", "swdnbc", "swdnt", "swdntc", "swupb", "swupbc", "swupt", "swuptc",
                                        "lwdnb", "lwdnbc", "lwdnt", "lwdntc", "lwupb", "lwupbc", "lwupt", "lwuptc"};
  RadiationBuckets b;
  for (int n = 0; n < 16; ++n) {
    b.flux[n] = cv(p.R(names[n]));
    b.acc[n] = p.v(std::string("ac") + names[n]);
    b.count[n] = p.vi(std::string("i_ac") + names[n]);
  }
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int iCell) {  // :160-179
    for (int n = 0; n < 16; ++n) b.acc[n](iCell) = b.acc[n](iCell) + b.flux[n](iCell) * dt_dyn;
  });
  if (l_acradt && bucket_radt > real(0.))  // :181-252
    parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int iCell) {
      for (int n = 0; n < 16; ++n)
        if (b.acc[n](iCell) > bucket_radt) {
          b.count[n](iCell) = b.count[n](iCell) + 1;
          b.acc[n](iCell) = b.acc[n](iCell) - bucket_radt;
        }
    });
}

void to_physics_pool_views(RegistryPools& p, ToPhysicsPools& tp) { tp.plrad = p.v("plrad"); }

void sfclayer_pool_views(const PhysicsConfig& c, RegistryPools& p, SfclayerPools& q) {
  q.skintemp = cv(p.R("skintemp"));
  q.xland = cv(p.R("xland"));
  q.sst = cv(p.R("sst"));
  q.xice = cv(p.R("xice"));
  q.hpbl = cv(p.R("hpbl"));
  q.mavail = cv(p.R("mavail"));
#define CPPMPAS_P(x) q.x = p.v(#x);
  CPPMPAS_P(br) CPPMPAS_P(cpm) CPPMPAS_P(chs) CPPMPAS_P(chs2) CPPMPAS_P(cqs2) CPPMPAS_P(flhc) CPPMPAS_P(flqc)
  CPPMPAS_P(gz1oz0) CPPMPAS_P(hfx) CPPMPAS_P(qfx) CPPMPAS_P(qgh) CPPMPAS_P(qsfc) CPPMPAS_P(lh) CPPMPAS_P(mol)
  CPPMPAS_P(psim) CPPMPAS_P(psih) CPPMPAS_P(regime) CPPMPAS_P(rmol) CPPMPAS_P(ust) CPPMPAS_P(ustm) CPPMPAS_P(wspd)
  CPPMPAS_P(znt) CPPMPAS_P(zol) CPPMPAS_P(q2) CPPMPAS_P(t2m) CPPMPAS_P(th2m) CPPMPAS_P(u10) CPPMPAS_P(v10)
  CPPMPAS_P(cd) CPPMPAS_P(cda) CPPMPAS_P(ck) CPPMPAS_P(cka) CPPMPAS_P(fh) CPPMPAS_P(fm)
#undef CPPMPAS_P
  if (c.config_sfclayer_scheme == "sf_mynn") {  // SL:568-587, 773-790
    q.qcg = cv(p.R("qcg"));
    q.snowh = cv(p.R("snowh"));
    q.ch = p.v("ch");
  }
}

void pbl_pool_views(const PhysicsConfig& c, RegistryPools& p, PblPools& q) {
  q.xland = cv(p.R("xland"));
#define CPPMPAS_C(x) q.x = cv(p.R(#x));
#define CPPMPAS_P(x) q.x = p.v(#x);
  CPPMPAS_C(hfx) CPPMPAS_C(qfx) CPPMPAS_C(ust) CPPMPAS_C(wspd) CPPMPAS_C(znt) CPPMPAS_C(br) CPPMPAS_C(fm)
  CPPMPAS_C(fh) CPPMPAS_C(u10) CPPMPAS_C(v10)
  CPPMPAS_P(hpbl) CPPMPAS_P(kzh) CPPMPAS_P(kzm) CPPMPAS_P(kzq)
  if (c.config_pbl_scheme == "bl_ysu") {  // delta, wstar, exch_h: bl_ysu_in (Registry.xml), YSU's (PB:316-338)
    CPPMPAS_P(delta) CPPMPAS_P(wstar) CPPMPAS_P(exch_h)
  }
  CPPMPAS_C(rthratenlw) CPPMPAS_C(rthratensw)
  CPPMPAS_P(rublten) CPPMPAS_P(rvblten) CPPMPAS_P(rthblten) CPPMPAS_P(rqvblten) CPPMPAS_P(rqcblten)
  CPPMPAS_P(rqiblten)
  q.kpbl = p.vi("kpbl");
  if (c.config_pbl_scheme == "bl_mynn") {  // PB:316-338, 423-506, 551-562, 627-706
    CPPMPAS_C(skintemp) CPPMPAS_C(ch) CPPMPAS_C(qsfc) CPPMPAS_C(rmol)
    CPPMPAS_P(el_pbl) CPPMPAS_P(cov) CPPMPAS_P(qke) CPPMPAS_P(qke_adv) CPPMPAS_P(qsq) CPPMPAS_P(tsq) CPPMPAS_P(tke_pbl)
    CPPMPAS_P(sh3d) CPPMPAS_P(sm3d) CPPMPAS_P(cldfrac_bl) CPPMPAS_P(qc_bl) CPPMPAS_P(qi_bl) CPPMPAS_P(edmf_a)
    CPPMPAS_P(edmf_ent) CPPMPAS_P(edmf_qc) CPPMPAS_P(edmf_qt) CPPMPAS_P(edmf_thl) CPPMPAS_P(edmf_w) CPPMPAS_P(sub_thl)
    CPPMPAS_P(sub_qv) CPPMPAS_P(det_thl) CPPMPAS_P(det_qv) CPPMPAS_P(dqke) CPPMPAS_P(qbuoy) CPPMPAS_P(qdiss)
    CPPMPAS_P(qshear) CPPMPAS_P(qwt) CPPMPAS_P(rqsblten) CPPMPAS_P(rniblten)
    CPPMPAS_P(rncblten) CPPMPAS_P(rnifablten) CPPMPAS_P(rnwfablten)  // PB:705-718 (bl_mynn_in)
  }
#undef CPPMPAS_C
#undef CPPMPAS_P
}

void gwdo_pool_views(const PhysicsConfig& c, RegistryPools& p, GwdoPools& q) {
#define CPPMPAS_C(x) q.x = cv(p.R(#x));
#define CPPMPAS_P(x) q.x = p.v(#x);
  CPPMPAS_C(var2d) CPPMPAS_C(con) CPPMPAS_C(oa1) CPPMPAS_C(oa2) CPPMPAS_C(oa3) CPPMPAS_C(oa4) CPPMPAS_C(ol1)
  CPPMPAS_C(ol2) CPPMPAS_C(ol3) CPPMPAS_C(ol4)
  CPPMPAS_P(dusfcg) CPPMPAS_P(dvsfcg) CPPMPAS_P(dtaux3d) CPPMPAS_P(dtauy3d) CPPMPAS_P(rubldiff) CPPMPAS_P(rvbldiff)
  CPPMPAS_P(rublten) CPPMPAS_P(rvblten) CPPMPAS_P(rthblten)
  q.kpbl = cv(p.I("kpbl"));
  if (c.config_gwdo_scheme == "bl_ugwp_gwdo") {
    CPPMPAS_C(var2dls) CPPMPAS_C(conls) CPPMPAS_C(oa1ls) CPPMPAS_C(oa2ls) CPPMPAS_C(oa3ls) CPPMPAS_C(oa4ls)
    CPPMPAS_C(ol1ls) CPPMPAS_C(ol2ls) CPPMPAS_C(ol3ls) CPPMPAS_C(ol4ls) CPPMPAS_C(var2dss) CPPMPAS_C(conss)
    CPPMPAS_C(oa1ss) CPPMPAS_C(oa2ss) CPPMPAS_C(oa3ss) CPPMPAS_C(oa4ss) CPPMPAS_C(ol1ss) CPPMPAS_C(ol2ss)
    CPPMPAS_C(ol3ss) CPPMPAS_C(ol4ss) CPPMPAS_C(xland) CPPMPAS_C(hpbl) CPPMPAS_C(br)
    if (c.config_ugwp_diags) {
      CPPMPAS_P(dusfc_ls) CPPMPAS_P(dvsfc_ls) CPPMPAS_P(dusfc_bl) CPPMPAS_P(dvsfc_bl) CPPMPAS_P(dusfc_ss)
      CPPMPAS_P(dvsfc_ss) CPPMPAS_P(dusfc_fd) CPPMPAS_P(dvsfc_fd) CPPMPAS_P(dtaux3d_ls) CPPMPAS_P(dtauy3d_ls)
      CPPMPAS_P(dtaux3d_bl) CPPMPAS_P(dtauy3d_bl) CPPMPAS_P(dtaux3d_ss) CPPMPAS_P(dtauy3d_ss)
      CPPMPAS_P(dtaux3d_fd) CPPMPAS_P(dtauy3d_fd)
    }
    if (c.config_ngw_scheme) {
      if (c.config_ugwp_diags) {
        CPPMPAS_P(dudt_ngw) CPPMPAS_P(dvdt_ngw) CPPMPAS_P(dtdt_ngw)
      }
      if (c.config_convection_scheme != "off") CPPMPAS_C(raincv)
      if (c.config_microp_scheme != "off") CPPMPAS_C(rainncv)
      q.jindx1_tau = cv(p.I("jindx1_tau"));
      q.jindx2_tau = cv(p.I("jindx2_tau"));
      CPPMPAS_C(ddy_j1tau) CPPMPAS_C(ddy_j2tau)
      q.days_limb = p.R("DAYS").data();  // GD:738-749
      q.tau_limb = p.R("ABSMF").data();
      q.ntau_d1y = p.dim("lat", false);
      q.ntau_d2t = p.dim("days", false);
    }
  }
#undef CPPMPAS_C
#undef CPPMPAS_P
}

void get_tend_pool_views(const PhysicsConfig& c, RegistryPools& p, GetTendPools& q) {
  q.east = cv(p.R("east"));
  q.north = cv(p.R("north"));
  q.tend_u_phys = p.v("tend_u_phys");
  if (c.config_pbl_scheme != "off") {
#define CPPMPAS_C(x) q.x = cv(p.R(#x));
    CPPMPAS_C(rublten) CPPMPAS_C(rvblten) CPPMPAS_C(rthblten) CPPMPAS_C(rqvblten) CPPMPAS_C(rqcblten) CPPMPAS_C(rqiblten)
    q.rublten_Edge = p.v("rublten_Edge");
    if (c.config_pbl_scheme == "bl_mynn") {  // TD:405-412
      CPPMPAS_C(rqsblten) CPPMPAS_C(rniblten)
      if (c.config_microp_scheme == "mp_thompson_aerosols") {  // TD:414-422
        CPPMPAS_C(rncblten) CPPMPAS_C(rnifablten) CPPMPAS_C(rnwfablten)
      }
    }
  }
  if (c.config_convection_scheme != "off") {
    CPPMPAS_C(rthcuten) CPPMPAS_C(rqvcuten) CPPMPAS_C(rqccuten) CPPMPAS_C(rqicuten)
    if (c.config_convection_scheme == "cu_kain_fritsch") {  // TD:441-447 (rucuten, rvcuten: not cu_kain_fritsch_in)
      CPPMPAS_C(rqrcuten) CPPMPAS_C(rqscuten)
    } else {
      CPPMPAS_C(rucuten) CPPMPAS_C(rvcuten)
      q.rucuten_Edge = p.v("rucuten_Edge");
    }
  }
  if (c.config_radt_lw_scheme != "off") CPPMPAS_C(rthratenlw)
  if (c.config_radt_sw_scheme != "off") CPPMPAS_C(rthratensw)
#undef CPPMPAS_C
}

// microphysics_for_dynamics' pool fields; l_diags, l_acrain: the alarms' fields (relhum, refl10cm*; i_rainnc)
void microphysics_pool_views(const PhysicsConfig& c, RegistryPools& p, MicrophysicsPools& q, bool l_diags,
                             bool l_acrain) {
  const bool aero = c.config_microp_scheme == "mp_thompson_aerosols";
  const bool thompson = c.config_microp_scheme == "mp_thompson" || aero;
  q.tend_sfc_pressure = p.v("tend_sfc_pressure");
#define CPPMPAS_P(x) q.x = p.v(#x);
  CPPMPAS_P(dtheta_dt_mp) CPPMPAS_P(precipw) CPPMPAS_P(rainnc) CPPMPAS_P(rainncv) CPPMPAS_P(snownc)
  CPPMPAS_P(snowncv) CPPMPAS_P(graupelnc) CPPMPAS_P(graupelncv) CPPMPAS_P(sr) CPPMPAS_P(rainprod) CPPMPAS_P(evapprod)
  CPPMPAS_P(re_cloud) CPPMPAS_P(re_ice) CPPMPAS_P(re_snow) CPPMPAS_P(rthmpten) CPPMPAS_P(rqvmpten) CPPMPAS_P(rqcmpten)
  CPPMPAS_P(rqrmpten) CPPMPAS_P(rqimpten) CPPMPAS_P(rqsmpten) CPPMPAS_P(rqgmpten)
#undef CPPMPAS_P
  if (l_diags) {  // DRV:467-482
    q.relhum = p.v("relhum");
    q.refl10cm = p.v("refl10cm");
    q.refl10cm_max = p.v("refl10cm_max");
    q.refl10cm_1km = p.v("refl10cm_1km");
    q.refl10cm_1km_max = p.v("refl10cm_1km_max");
  }
  if (l_acrain) q.i_rainnc = p.vi("i_rainnc");
  if (thompson) {  // DRV:378-398
    q.nt_c = cv(p.R("nt_c"));
    q.mu_c = cv(p.R("mu_c"));
    q.rnimpten = p.v("rnimpten");
    q.rnrmpten = p.v("rnrmpten");
    if (aero) {  // DRV:411-435
      q.nifa2d = p.v("nifa2d");
      q.nwfa2d = p.v("nwfa2d");
      q.rncmpten = p.v("rncmpten");
      q.rnifampten = p.v("rnifampten");
      q.rnwfampten = p.v("rnwfampten");
    }
  }
}

// The pool fields of every routine the run calls at each step, allocated with their Registry defaults (as MPAS
// allocates every field of an active package before the run, mpas_block_creator.F:1634-1680) by the same pool
// accessors the routines use. After this the pools hold every field a physics port reads or writes, so the run's
// pre-run check of the output fields (io/mpas_reader.hpp check_field_writable) asks the pools themselves which of the
// fields outside MPAS's default streams a port holds. The conditions are those under which the routines below reach
// their accessors (physics_driver: DR:170-176 and its scheme branches; physics_get_tend_for_dynamics;
// microphysics_for_dynamics with the diagnostics and the accumulation alarms' fields)
void physics_register_pool_fields(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p) {
  const PhysicsConfig& c = r.cfg;
  p.one_rank_output.clear();
  if (par::size() > 1) {
    if (c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw") p.one_rank_output.insert({"m_hybi", "m_ps"});
    if (c.config_microp_scheme == "mp_thompson_aerosols") p.one_rank_output.insert({"taod5502d", "taod5503d"});
    if (c.config_pbl_scheme == "bl_mynn") p.one_rank_output.insert({"kzh", "kzm", "kzq"});
    if (c.config_microp_re) p.one_rank_output.insert({"rre_cloud", "rre_ice", "rre_snow"});
  }
  const bool driver = !(c.config_convection_scheme == "off" && c.config_lsm_scheme == "off" &&
                        c.config_pbl_scheme == "off" && c.config_radt_lw_scheme == "off" &&
                        c.config_radt_sw_scheme == "off" && c.config_sfclayer_scheme == "off");
  if (driver) {
    ToPhysicsPools tp;
    to_physics_pool_views(p, tp);
    if (c.config_radt_lw_scheme != "off" || c.config_radt_sw_scheme != "off") {
      (void)radiation_pools(r, m, p);
      if (c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw") (void)cam_pools(r, d, p);
    }
    if (c.config_sfclayer_scheme != "off") {
      SfclayerPools q;
      sfclayer_pool_views(c, p, q);
    }
    if (c.config_oml1d) (void)oml_pools(p, d.uReconstructZonal, d.uReconstructMeridional, m.latCell);
    if (c.config_lsm_scheme != "off") {
      (void)lsm_pools(m, s, p, c.config_convection_scheme != "off", r.isice);
      if (c.config_lsm_scheme == "sf_noahmp") (void)noahmp_pools(r, m, s, d, p);
    }
    if (c.config_pbl_scheme != "off" && c.config_sfclayer_scheme != "off") {
      PblPools q;
      pbl_pool_views(c, p, q);
    }
    if (c.config_gwdo_scheme != "off") {
      GwdoPools q;
      gwdo_pool_views(c, p, q);
    }
    if (c.config_convection_scheme != "off") (void)convection_pools(r, m, p);
  }
  {
    GetTendPools q;
    get_tend_pool_views(c, p, q);
  }
  if (c.config_microp_scheme != "off") {
    MicrophysicsPools q;
    microphysics_pool_views(c, p, q, true, true);
  }
}
}  // namespace

// ---------------------------------------------------------------------------------------------------------------
void physics_core_init(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p,
                       const std::string& clock_now, std::vector<std::string>& log) {
  (void)d;
  const PhysicsConfig& c = r.cfg;
  check_physics_supported(c);
  if (!c.moist_physics) return;  // CORE:581 (the suite 'none': no physics at all)
  {  // CORE:569-578
    std::string& mminlu = p.C("mminlu");
    if (mminlu.find_first_not_of(' ') == std::string::npos) {
      log.push_back("No information on land use dataset is available.");
      log.push_back("Assume that we are using 'USGS'.");
      mminlu = "USGS";
      mminlu.resize(64, ' ');
    }
    // every reference's land use is MODIFIED_IGBP_MODIS_NOAH: another dataset (USGS, a blank one taken as USGS, ...)
    // selects other LANDUSE.TBL / VEGPARM.TBL / SOILPARM.TBL sections and category numbers no run has read
    std::string lu = mminlu;
    while (!lu.empty() && (lu.back() == ' ' || lu.back() == '\0')) lu.pop_back();
    if (lu != "MODIFIED_IGBP_MODIS_NOAH")
      throw Error("physics: the land-use dataset mminlu = '" + lu + "' (not MODIFIED_IGBP_MODIS_NOAH) has no verified port");
  }
  // the monthly fields' 12 months (monthly_interp_to_date's dimension(12, npoints), DT:148-154; the ozone
  // climatology's date_oz(12), OZ:256-257; CAM's oznint, RC:957-971): the drivers stopped at the first step
  if (p.dim("nMonths", false) != 12)
    throw Error("physics_core_init: nMonths = " + std::to_string(p.dim("nMonths", false)) +
                " != 12 (monthly_interp_to_date's dimension(12, npoints) and oznint's 12 months)");
  {  // Registry.xml:3837 (xland: 1 = land including sea-ice, 2 = ocean); an absent xland defaults to 0, which
     // radiation_sw_from_MPAS refuses after step 0 (RS:541-545) and Noah treats as land over ocean cells
    const auto& xland = p.R("xland");
    for (int iCell = 1; iCell <= m.nCellsSolve(); ++iCell)
      if (xland(iCell) != real(1.) && xland(iCell) != real(2.))
        throw Error("physics: xland = " + std::to_string(xland(iCell)) +
                    " (neither 1 nor 2; missing from the input file or outside Registry.xml's land-ocean mask, "
                    "RS:541-545) has no verified port");
  }
  // CT:393-440 physics_tables_init: its test (/= mp_thompson .or. /= mp_thompson_aerosols) returns at once
  // CT:335-390 physics_registry_init
  if (!c.config_do_restart && (c.config_lsm_scheme == "sf_noah" || c.config_lsm_scheme == "sf_noahmp")) {
    auto& dzs = p.R("dzs");
    if (dzs.extent(0) < 4) throw Error("physics_registry_init: nSoilLevels < 4");
    for (int iCell = 1; iCell <= m.nCells; ++iCell) {
      dzs(1, iCell) = real(0.10);
      dzs(2, iCell) = real(0.30);
      dzs(3, iCell) = real(0.60);
      dzs(4, iCell) = real(1.00);
    }
  }
  // ---- MG:378-766 physics_run_init
  const real dt = c.config_dt;  // the clock's time step
  // MG:455-461: the clock's start time (mpas_get_clock_time MPAS_START_TIME), which is clock_now here: the start
  // time stamp, or the time read from restart_timestamp for config_start_time = 'file' (mpas_atm_core.F:329-334)
  r.start_time = clock_now.substr(0, 19);
  {
    const std::string& st = r.start_time;
    physics_radiation_time_init(r.rad, num(st, 0, 4), day_of_year(st), num(st, 11, 2), num(st, 14, 2),
                                num(st, 17, 2), 0, 1);  // MG:455-461
  }
  auto alarm = [&](const std::string& interval, ClockAlarm& al, real& dt_out) {  // MG:467-546
    if (interval != "none") {
      al.defined = true;
      al.ring = 0;  // alarmStartTime = startTime
      al.interval = interval_seconds(interval);
      dt_out = static_cast<real>(al.interval);
    } else {
      dt_out = dt;
    }
  };
  alarm(c.config_radtlw_interval, r.radtlw_alarm, r.rad.dt_radtlw);
  alarm(c.config_radtsw_interval, r.radtsw_alarm, r.rad.dt_radtsw);
  // the pbl alarm is created and never tested (MPAS has no l_pbl): config_pbl_interval only sets dt_pbl, the time
  // step the PBL, GWDO, Noah and sea-ice drivers take while still running every step (DR:249-316)
  alarm(c.config_conv_interval, r.conv_alarm, r.dt_cu);
  alarm(c.config_pbl_interval, r.pbl_alarm, r.dt_pbl);
  r.green_alarm.defined = true;  // MG:549-555
  r.green_alarm.ring = 0;
  r.green_alarm.interval = interval_seconds(c.config_greeness_update);
  if (c.config_sst_update) {  // MG:556-565: the sfcbdy alarm, every input interval of the 'surface' stream
    const std::string& si = r.surface_input_interval;
    if (si.empty() || si == "none" || si == "initial_only")
      throw Error("physics_run_init: config_sst_update = true needs the 'surface' stream with an input_interval "
                  "(it is '" + si + "'); MPAS's alarm sfcbdy has no other verified definition");
    r.sfcbdy_alarm.defined = true;
    r.sfcbdy_alarm.ring = 0;  // alarmStartTime = startTime
    r.sfcbdy_alarm.interval = interval_seconds(si);
    if (r.sfcbdy_alarm.interval <= 0) throw Error("physics_run_init: the 'surface' stream's input_interval is not positive");
  }
  if (c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw") {  // MG:567-574
    r.cam_alarm.defined = true;
    r.cam_alarm.ring = 0;  // alarmStartTime = startTime
    r.cam_alarm.interval = interval_seconds(c.config_camrad_abs_update);
    if (r.cam_alarm.interval <= 0) throw Error("physics_run_init: config_camrad_abs_update is not a positive interval");
  }
  if (c.config_bucket_update != "none") {  // MG:593-613: alarmStartTime = startTime + alarmTimeStep
    for (ClockAlarm* al : {&r.acrain_alarm, &r.acradt_alarm}) {
      al->defined = true;
      al->interval = interval_seconds(c.config_bucket_update);
      al->ring = al->interval;
    }
  }
  // MG:620-645 the diagnostics alarm: defined by the caller from the output streams (r.diag_alarm)
  log.push_back("DT_RADTLW = " + std::to_string(r.rad.dt_radtlw));
  log.push_back("DT_RADTSW = " + std::to_string(r.rad.dt_radtsw));
  log.push_back("DT_CU     = " + std::to_string(r.dt_cu));
  log.push_back("DT_PBL    = " + std::to_string(r.dt_pbl));
  r.dt_dyn = dt;  // MG:680-694
  microp_timestep(c.config_microp_scheme, r.dt_dyn, r.dt_microp, r.n_microp);
  r.n_cu = std::max(static_cast<int>(std::lround(r.dt_cu / r.dt_dyn)), 1);  // MG:701-702 (nint)
  r.l_conv = r.l_radtlw = r.l_radtsw = r.l_diags = r.l_acrain = r.l_acradt = false;
  r.xice_threshold = c.config_frac_seaice ? real(0.02) : real(0.5);  // MG:740-744
  r.has_reqc = r.has_reqi = r.has_reqs = 0;  // MG:746-760
  if (c.config_microp_re) {
    if (c.config_microp_scheme == "mp_thompson" || c.config_microp_scheme == "mp_thompson_aerosols" ||
        c.config_microp_scheme == "mp_wsm6") {
      if (c.config_radt_lw_scheme == "rrtmg_lw" && c.config_radt_sw_scheme == "rrtmg_sw") {
        r.has_reqc = 1;
        r.has_reqi = 1;
        r.has_reqs = 1;
      }
    }
  }
  r.rad.has_reqc = r.has_reqc;  // the radiation drivers' copy of the module variables
  r.rad.has_reqi = r.has_reqi;
  r.rad.has_reqs = r.has_reqs;
  log.push_back("--- has_reqc  = " + std::to_string(r.has_reqc));  // MG:761-764
  log.push_back("--- has_reqi  = " + std::to_string(r.has_reqi));
  log.push_back("--- has_reqs  = " + std::to_string(r.has_reqs));
  log.push_back(" ");

  // ---- IN:83-481 physics_init
  const int julday = day_of_year(clock_now);  // IN:180-181
  {  // IN:556-596 init_dirs_forphys
    auto &east = p.R("east"), &north = p.R("north");
    for (int iCell = 1; iCell <= m.nCells; ++iCell) {
      const real lon = m.lonCell(iCell), lat = m.latCell(iCell);
      east(1, iCell) = -libm::sin(lon);
      east(2, iCell) = libm::cos(lon);
      east(3, iCell) = real(0.0);
      {  // r3_normalize: mi = 1.0 / sqrt(ax**2 + ay**2 + az**2)
        const real mi = real(1.0) / std::sqrt(east(1, iCell) * east(1, iCell) + east(2, iCell) * east(2, iCell) +
                                         east(3, iCell) * east(3, iCell));
        east(1, iCell) = east(1, iCell) * mi;
        east(2, iCell) = east(2, iCell) * mi;
        east(3, iCell) = east(3, iCell) * mi;
      }
      north(1, iCell) = -(libm::cos(lon) * libm::sin(lat));
      north(2, iCell) = -(libm::sin(lon) * libm::sin(lat));
      north(3, iCell) = libm::cos(lat);
      {
        const real mi = real(1.0) / std::sqrt(north(1, iCell) * north(1, iCell) + north(2, iCell) * north(2, iCell) +
                                         north(3, iCell) * north(3, iCell));
        north(1, iCell) = north(1, iCell) * mi;
        north(2, iCell) = north(2, iCell) * mi;
        north(3, iCell) = north(3, iCell) * mi;
      }
    }
  }
  // IN:484-545 init_physics_flags
  r.index_qv = scalar_index(s, "qv");
  r.index_qc = scalar_index(s, "qc");
  r.index_qr = scalar_index(s, "qr");
  r.index_qi = scalar_index(s, "qi");
  r.index_qs = scalar_index(s, "qs");
  r.index_qg = scalar_index(s, "qg");
  r.f_qc = r.index_qc > -1;
  r.f_qr = r.index_qr > -1;
  r.f_qi = r.index_qi > -1;
  r.f_qs = r.index_qs > -1;
  r.f_qg = r.index_qg > -1;
  r.index_nc = scalar_index(s, "nc");
  r.index_ni = scalar_index(s, "ni");
  r.index_nifa = scalar_index(s, "nifa");
  r.index_nwfa = scalar_index(s, "nwfa");
  r.index_nr = scalar_index(s, "nr");  // the state's index_nr (Thompson's microphysics_from_MPAS, PI:710-714)
  r.f_nc = r.index_nc > -1;
  r.f_ni = r.index_ni > -1;
  r.f_nifa = r.index_nifa > -1;
  r.f_nwfa = r.index_nwfa > -1;
  const int nCellsSolve = m.nCellsSolve();
  if (!c.config_do_restart && c.config_convection_scheme != "off") {  // IN:189-193
    auto& i_rainc = p.I("i_rainc");
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) i_rainc(iCell) = 0;
  }
  if (!c.config_do_restart && c.config_microp_scheme != "off") {  // IN:194-198
    auto& i_rainnc = p.I("i_rainnc");
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) i_rainnc(iCell) = 0;
  }
  {  // IN:202-212 mp_top_level
    r.mp_top_level = 0;
    real layer_height = real(0.5) / m.rdzw(1);
    if (layer_height <= c.config_microphysics_top) r.mp_top_level = 1;
    for (int k = 2; k <= m.nVertLevels; ++k) {
      layer_height = layer_height + m.dzu(k);
      if (layer_height <= c.config_microphysics_top) r.mp_top_level = k;
    }
    log.push_back("physics init: config_microphysics_top and level " + std::to_string(c.config_microphysics_top) +
                  " " + std::to_string(r.mp_top_level));
  }
  if (!c.config_do_restart) {  // IN:216-251
    for (const char* n : {"i_acswdnb", "i_acswdnbc", "i_acswdnt", "i_acswdntc", "i_acswupb", "i_acswupbc", "i_acswupt",
                          "i_acswuptc", "i_aclwdnb", "i_aclwdnbc", "i_aclwdnt", "i_aclwdntc", "i_aclwupb",
                          "i_aclwupbc", "i_aclwupt", "i_aclwuptc"}) {
      auto& a = p.I(n);
      for (int iCell = 1; iCell <= nCellsSolve; ++iCell) a(iCell) = 0;
    }
    for (const char* n : {"acswdnb", "acswdnbc", "acswdnt", "acswdntc", "acswupb", "acswupbc", "acswupt", "acswuptc",
                          "aclwdnb", "aclwdnbc", "aclwdnt", "aclwdntc", "aclwupb", "aclwupbc", "aclwupt",
                          "aclwuptc"}) {
      auto& a = p.R(n);
      for (int iCell = 1; iCell <= nCellsSolve; ++iCell) a(iCell) = real(0.);
    }
  }
  if (!c.config_do_restart) {  // IN:253-262
    auto &xicem = p.R("xicem"), &xice = p.R("xice"), &sstsk = p.R("sstsk"), &sst = p.R("sst");
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) xicem(iCell) = xice(iCell);
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) sstsk(iCell) = sst(iCell);
  }
  if (c.config_oml1d) physics_init_oml1d(c.config_do_restart, c.config_oml_hml0, nCellsSolve, p);  // IN:346-380
  if (!c.config_do_restart) {  // IN:301-314
    auto &nsteps_accum = p.R("nsteps_accum"), &ndays_accum = p.R("ndays_accum"), &tday_accum = p.R("tday_accum");
    auto &tyear_accum = p.R("tyear_accum"), &tyear_mean = p.R("tyear_mean"), &tmn = p.R("tmn");
    auto& tlag = p.R("tlag");
    const int nLags = p.dim("nLags", false);
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      nsteps_accum(iCell) = real(0.);
      ndays_accum(iCell) = real(0.);
      tday_accum(iCell) = real(0.);
      tyear_accum(iCell) = real(0.);
      tyear_mean(iCell) = tmn(iCell);
      for (int iLag = 1; iLag <= nLags; ++iLag) tlag(iLag, iCell) = tmn(iCell);
    }
  }
  if (c.config_o3climatology) {  // IN:317
    RadiationPools q = radiation_pools(r, m, p);
    init_o3climatology(r.table_dir, q, m.nCells);
  }
  {  // IN:320
    LanduseConfig lc;
    lc.config_do_restart = c.config_do_restart;
    lc.config_frac_seaice = c.config_frac_seaice;
    lc.config_sfc_albedo = c.config_sfc_albedo;
    lc.xice_threshold = r.xice_threshold;
    r.isurban = landuse_init_forMPAS(r.table_dir, julday, lc, m, p, log);
  }
  // lsm_pools' isice (PhysicsRun::isice): read here, before any AsyncRegion
  if (c.config_lsm_scheme != "off") r.isice = p.I("isice_lu")(1);
  // IN:323-324 init_convection: nothing for cu_ntiedtke and cu_grell_freitas (CV:387-400: Kain-Fritsch only)
  if (c.config_convection_scheme == "cu_kain_fritsch") {
    r.kf_tables.s.resize(1);  // managed memory in the CUDA build (the kernel reads the tables there)
    ConvectionPools q;
    q.nVertLevels = m.nVertLevels;
    q.convection_scheme = c.config_convection_scheme;
    q.config_do_restart = c.config_do_restart;
    q.nca = p.v("nca");
    init_convection(q, m.nCells, r.kf_tables.s[0]);
  }
  // IN:327-328 init_microphysics (DRV:260-314)
  if (c.config_microp_scheme == "mp_wsm6") {  // mp_wsm6_init MW6:174-184 (denr = rho_r, dens = rho_s, DRV:305)
    r.wsm6 = module_mp_wsm6::mpas_wsm6_params();
    r.wsm6_radar = wsm6::wsm6_radar_init(r.wsm6.pi, physics_constants::rho_r, physics_constants::rho_s, r.wsm6.deng,
                                         r.wsm6.n0g);
  } else if (c.config_microp_scheme == "mp_thompson" || c.config_microp_scheme == "mp_thompson_aerosols") {  // DRV:294-303
    if (r.thompson_dir.empty()) throw Error("physics_init: mp_thompson needs the directory of its MP_THOMPSON_*_DATA.DBL tables");
    thompson::thompson_init(r.thompson_dir, r.thompson);  // l_mp_tables = .true.: the tables are read
    init_thompson_clouddroplets_forMPAS(nCellsSolve, cv(p.I("landmask")), p.v("nt_c"), p.v("mu_c"));
    if (c.config_microp_scheme == "mp_thompson_aerosols") {  // DRV:299-300 init_thompson_aerosols_forMPAS
      // IM:133-137: is_aerosol_aware = .true., table_ccnAct (CCN_ACTIVATE_DATA in MPAS's run directory: the
      // reference build's tables/, --tables)
      thompson::table_ccnAct(r.table_dir, r.thompson);
      log.push_back("--- end read table_ccnAct:");
      if (!c.config_do_restart)  // IM:142
        r.gocart_aerosols = init_thompson_aerosols_forMPAS(nCellsSolve, m.nVertLevels, cv(m.zgrid), cv(m.zz),
                                                           cv(m.areaCell), cv(s.rho_zz), s.scalars.view(), r.index_nifa,
                                                           r.index_nwfa, p.v("nwfa2d"), p.v("nifa2d"), log);
    }
  } else if (c.config_microp_scheme != "off") {
    throw Error("physics_init: config_microp_scheme = '" + c.config_microp_scheme + "' has no verified port");
  }
  // IN:331 init_pbl (PB:727-754): nothing for bl_ysu; bl_mynn_init for bl_mynn
  if (c.config_pbl_scheme == "bl_mynn") r.mynn_const = mynn_init_pbl();
  if (c.config_sfclayer_scheme != "off") init_sfclayer(c.config_sfclayer_scheme, r.sfclayrev_tables, &r.sfclay_tables);  // IN:334
  if (c.config_lsm_scheme == "sf_noah") {  // IN:337-345
    log.push_back("--- initialize NOAH LSM tables");
    LsmConfig lc = lsm_config(r);
    LsmPools lp = lsm_pools(m, s, p, c.config_convection_scheme != "off", r.isice);
    init_lsm(lc, lp, r.table_dir, r.noah_tables);
    log.push_back("--- end initialize NOAH LSM tables");
  } else if (c.config_lsm_scheme == "sf_noahmp") {  // IN:421-422 init_lsm_noahmp
    NoahmpPools q = noahmp_pools(r, m, s, d, p);
    std::string lu = p.C("mminlu");
    while (!lu.empty() && lu.back() == ' ') lu.pop_back();
    init_lsm_noahmp(c.config_do_restart, lu, r.table_dir, c.config_dt, q, r.noahmp_io);
  }
  // IN:353-380 init_radiation_sw / init_radiation_lw: rrtmg_initsw_forMPAS / rrtmg_initlw_forMPAS, or camradinit
  // once for cam_sw and cam_lw (IN:428-449)
  if (c.config_radt_sw_scheme == "rrtmg_sw" || c.config_radt_lw_scheme == "rrtmg_lw")
    init_radiation_rrtmg(r.rrtmg_lw_tables, r.rrtmg_sw_tables, r.rrtmg);
  if (c.config_radt_sw_scheme == "cam_sw" || c.config_radt_lw_scheme == "cam_lw") {
    RadiationPools q = radiation_pools(r, m, p);
    CamPools cq = cam_pools(r, d, p);
    r.cam.num_aerosols = static_cast<int>(cq.aerosols.size()) - 1;  // MG:453, 730-731
    r.cam.num_aerlevels = p.dim("nAerLevels", false);
    camradinit(r.table_dir, q, cq, r.cam, m.nCells, m.nCellsSolve(), m.nVertLevels, c.camdim1, log);
  }
  // IN:454-472: the UGWP streams and the NGW initialisation (mpas_atmphys_driver_ugwp.cpp)
  if (c.config_gwdo_scheme == "bl_ugwp_gwdo")
    ugwp_physics_init(c.config_ngw_scheme, c.config_knob_ugwp_tauamp, c.config_dt, r.ugwp_oro_file, r.ugwp_ngw_file,
                      m, p, r.ngw, log);
  physics_register_pool_fields(r, m, s, d, p);
}

// ---------------------------------------------------------------------------------------------------------------
void physics_timetracker(PhysicsRun& r, const Mesh& m, RegistryPools& p, const std::string& now_stamp,
                         long long now_s, real dt, std::vector<std::string>& log) {
  const PhysicsConfig& c = r.cfg;
  // MG:199-206
  physics_radiation_time_update(r.rad, num(now_stamp, 0, 4), day_of_year(now_stamp), num(now_stamp, 11, 2),
                                num(now_stamp, 14, 2), num(now_stamp, 17, 2), 0, 1);
  r.month = num(now_stamp, 5, 2);
  r.day = num(now_stamp, 8, 2);
  if (r.green_alarm.ringing(now_s)) {  // MG:216-220
    r.green_alarm.reset(now_s);
    log.push_back("--- time to update background surface albedo, greeness fraction.");
    physics_update_surface(now_stamp, c.config_sfc_albedo, m.nCellsSolve(), p);
  }
  if (r.sfcbdy_alarm.ringing(now_s)) {  // MG:239-245
    r.sfcbdy_alarm.reset(now_s);
    if (c.config_sst_update) physics_update_sst(c.config_frac_seaice, r.xice_threshold, m.nCellsSolve(), p);
  }
  if (c.config_sstdiurn_update) physics_update_sstskin(r.dt_dyn, m.nCellsSolve(), p);  // MG:247-249
  if (c.config_deepsoiltemp_update) {  // MG:251-254 (LeapYear = isLeapYear(year), MG:213; mpas_timekeeping.F:2187-2205)
    physics_update_deepsoiltemp(is_leap_year(r.rad.year), r.dt_dyn, r.rad.curr_julday, m.nCellsSolve(), p);
  }
  auto radt = [&](const std::string& scheme, const std::string& interval, ClockAlarm& al, bool& l, const char* what) {
    if (scheme == "off") return;  // MG:257-283 (the LW and SW radiation and the convection)
    l = false;
    if (interval != "none") {
      if (al.ringing(now_s)) {
        al.reset(now_s);
        l = true;
      }
    } else {
      l = true;
    }
    log.push_back(std::string("--- time to run the ") + what + (l ? "T" : "F"));
  };
  radt(c.config_radt_lw_scheme, c.config_radtlw_interval, r.radtlw_alarm, r.l_radtlw, "LW radiation scheme L_RADLW = ");
  radt(c.config_radt_sw_scheme, c.config_radtsw_interval, r.radtsw_alarm, r.l_radtsw, "SW radiation scheme L_RADSW = ");
  radt(c.config_convection_scheme, c.config_conv_interval, r.conv_alarm, r.l_conv, "convection scheme L_CONV    = ");
  if (c.config_o3climatology) {  // MG:286-296
    if ((r.l_radtlw && c.config_radt_lw_scheme == "rrtmg_lw") || (r.l_radtsw && c.config_radt_sw_scheme == "rrtmg_sw")) {
      RadiationPools q = radiation_pools(r, m, p);
      o3climatology_from_MPAS(r.rad.curr_julday, q, m.nCellsSolve());
      log.push_back("--- time to update the ozone climatology for RRTMG radiation codes");
    }
  }
  if (c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw") {  // MG:318-328
    r.cam.doabsems = false;
    if (r.cam_alarm.ringing(now_s)) {
      r.cam_alarm.reset(now_s);
      r.cam.doabsems = true;
    }
    log.push_back(std::string("--- time to update CAM absorptivity and emissivity arrays DOABSEMS =") +
                  (r.cam.doabsems ? "T" : "F"));
  }
  // MG:342-361: the bucket alarms with the interval dt (an alarm that is not created, config_bucket_update = 'none',
  // never rings). With config_convection_scheme = 'off' l_acrain keeps physics_run_init's .false. (MG:709): the
  // microphysics rain bucket rainnc then never rolls over (DRV:625-629)
  const long long dt_s = static_cast<long long>(dt);
  if (c.config_convection_scheme != "off") {
    r.l_acrain = false;
    if (r.acrain_alarm.ringing(now_s + dt_s)) {
      r.acrain_alarm.reset(now_s + dt_s);
      r.l_acrain = true;
    }
    log.push_back(std::string("--- time to apply limit to accumulated rainc and rainnc L_ACRAIN   = ") +
                  (r.l_acrain ? "T" : "F"));
  }
  if (c.config_radt_lw_scheme != "off" || c.config_radt_sw_scheme != "off") {
    r.l_acradt = false;
    if (r.acradt_alarm.ringing(now_s + dt_s)) {
      r.acradt_alarm.reset(now_s + dt_s);
      r.l_acradt = true;
    }
    log.push_back(std::string("--- time to apply limit to accumulated radiation diags. L_ACRADT   = ") +
                  (r.l_acradt ? "T" : "F"));
  }
  // MG:356-371
  r.l_diags = false;
  if (r.diag_alarm.ringing(now_s)) r.diag_alarm.reset(now_s);
  if (r.diag_alarm.defined && now_s + dt_s >= r.diag_alarm.ring) r.l_diags = true;
  log.push_back(std::string("--- time to calculate additional physics_diagnostics               = ") +
                (r.l_diags ? "T" : "F"));
}

// ---------------------------------------------------------------------------------------------------------------
void physics_driver(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p, int itimestep,
                    real xtime_s, const DycorePhysicsArrays& a) {
  const PhysicsConfig& c = r.cfg;
  if (c.config_convection_scheme == "off" && c.config_lsm_scheme == "off" && c.config_pbl_scheme == "off" &&
      c.config_radt_lw_scheme == "off" && c.config_radt_sw_scheme == "off" && c.config_sfclayer_scheme == "off")
    return;  // DR:170-176
  timers::Scope t_driver_("physics driver");
  const int its = 1, ite = m.nCellsSolve(), nV = m.nVertLevels;
  // DR:200 allocate_forall_physics, DR:203-207 MPAS_to_physics (time_lev = 1)
  PhysicsVars v;
  v.allocate_forall_physics(c.config_microp_scheme, c.config_pbl_scheme, ite, nV + 1);
  {
    ToPhysicsPools tp;
    tp.nVertLevels = nV;
    tp.microp_scheme = c.config_microp_scheme;
    tp.pbl_scheme = c.config_pbl_scheme;
    tp.zgrid = cv(m.zgrid);
    tp.zz = cv(m.zz);
    tp.rho_zz = cv(s.rho_zz);
    tp.theta_m = cv(s.theta_m);
    tp.w = cv(s.w);
    tp.scalars = cv(s.scalars);
    tp.index_qv = r.index_qv;
    tp.index_qc = r.index_qc;
    tp.index_qr = r.index_qr;
    tp.index_qi = r.index_qi;
    tp.index_qs = r.index_qs;
    tp.index_qg = r.index_qg;
    tp.index_ni = r.index_ni;  // bl_mynn (PI:390-397)
    tp.index_nc = r.index_nc;  // bl_mynn with mp_thompson_aerosols (PI:408-410)
    tp.index_nifa = r.index_nifa;  // mp_thompson_aerosols (PI:357-375)
    tp.index_nwfa = r.index_nwfa;
    tp.f_ni = r.f_ni;
    tp.f_nc = r.f_nc;
    tp.f_nifa = r.f_nifa;
    tp.f_nwfa = r.f_nwfa;
    tp.surface_pressure = s.surface_pressure.view();
    tp.exner = cv(d.exner);
    tp.pressure_base = cv(d.pressure_base);
    tp.pressure_p = cv(d.pressure_p);
    tp.uReconstructZonal = cv(d.uReconstructZonal);
    tp.uReconstructMeridional = cv(d.uReconstructMeridional);
    to_physics_pool_views(p, tp);
    MPAS_to_physics(tp, v, its, ite);
  }
  if (r.l_radtlw || r.l_radtsw) {  // DR:210-246
    // in the CUDA build the cloudiness and the RRTMG drivers run as kernels on the arrays MPAS_to_physics wrote and
    // return synchronised (GPU_RADIATION_INTERFACE: physics/mpas_atmphys_radiation.hpp)
    RadiationPools q = radiation_pools(r, m, p);
    r.rad.sw_ran = false;
    {
      timers::Scope t_("calc_cldfraction");
      driver_cloudiness(q, v, r.rad, its, ite);
    }
    if (r.l_radtsw) {
      timers::Scope t_("rrtmg_swrad");
      if (c.config_radt_sw_scheme == "cam_sw") {  // RS:947-996
        CamPools cq = cam_pools(r, d, p);
        driver_radiation_sw_cam(xtime_s, q, cq, v, r.rad, r.cam, cam_flags(r), its, ite);
      } else {
        driver_radiation_sw(itimestep, q, v, r.rad, r.rrtmg, xtime_s, its, ite);
      }
    }
    if (r.l_radtlw) {
      timers::Scope t_("rrtmg_lwrad");
      if (c.config_radt_lw_scheme == "cam_lw") {  // RL:888-950
        CamPools cq = cam_pools(r, d, p);
        driver_radiation_lw_cam(xtime_s, q, cq, v, r.rad, r.cam, cam_flags(r), its, ite);
      } else {
        driver_radiation_lw(xtime_s, q, v, r.rad, r.rrtmg, its, ite);
      }
    }
  }
  if (c.config_bucket_update != "none" && c.config_bucket_radt > real(0.))  // DR:251-258
    update_radiation_diagnostics(p, c.config_bucket_radt, r.dt_dyn, r.l_acradt, its, ite);
  SfclayerSeaArrays sea;
  if (c.config_sfclayer_scheme != "off") {  // DR:249-256
    SfclayerPools q;
    q.sfclayer_scheme = c.config_sfclayer_scheme;
    q.sfclay_tables = &r.sfclay_tables;
    q.config_frac_seaice = c.config_frac_seaice;
    q.config_do_restart = c.config_do_restart;
    q.config_len_disp = c.config_len_disp;
    q.meshDensity = cv(m.meshDensity);
    q.areaCell = cv(m.areaCell);
    sfclayer_pool_views(c, p, q);
    q.xice_threshold = r.xice_threshold;
    timers::Scope t_(c.config_sfclayer_scheme == "sf_mynn" ? "sf_mynn" : "sf_monin_obukhov_rev");
    driver_sfclayer(itimestep, r.sfclayrev_tables, q, v, its, ite, &sea);
  }
  if (c.config_oml1d) {  // mpas_atmphys_driver.F:279-280: the 1-d ocean mixed layer after the surface layer
    driver_oml1d(oml_pools(p, d.uReconstructZonal, d.uReconstructMeridional, m.latCell), m.nCellsSolve(), r.dt_pbl,
                 c.config_oml_gamma, c.config_oml_relaxation_time);
  }
  if (c.config_lsm_scheme != "off") {  // DR:262-294
    LsmConfig lc = lsm_config(r);
    LsmPools lp = lsm_pools(m, s, p, c.config_convection_scheme != "off", r.isice);
    LsmVars lv;
    lv.ims = 1;
    lv.ime = ite;
    lv.kms = 1;
    lv.kme = nV + 1;
    lv.num_soils = p.dim("nSoilLevels", false);
    lv.isurban = r.isurban;
    lv.dt_pbl = r.dt_pbl;
    lv.xice_threshold = r.xice_threshold;
    lv.dz_p = pv(v.dz_p, nV + 1);
    lv.pres2_hyd_p = pv(v.pres2_hyd_p, nV + 1);
    lv.t_p = pv(v.t_p, nV + 1);
    lv.qv_p = pv(v.qv_p, nV + 1);
    if (c.config_frac_seaice) {
      lv.cpm_sea = sv(sea.cpm);
      lv.chs_sea = sv(sea.chs);
      lv.chs2_sea = sv(sea.chs2);
      lv.cqs2_sea = sv(sea.cqs2);
      lv.hfx_sea = sv(sea.hfx);
      lv.qfx_sea = sv(sea.qfx);
      lv.qgh_sea = sv(sea.qgh);
      lv.qsfc_sea = sv(sea.qsfc);
      lv.lh_sea = sv(sea.lh);
    }
    if (c.config_lsm_scheme == "sf_noah") {  // DR:284-292
      timers::Scope t_("sf_noah");  // physics/mpas_atmphys_driver_lsm.F:704
      driver_lsm(itimestep, lc, r.noah_tables, lp, lv, its, ite);
    } else if (c.config_lsm_scheme == "sf_noahmp") {  // DR:294-299 (MPAS times no Noah-MP region)
      NoahmpPools q = noahmp_pools(r, m, s, d, p);
      driver_lsm_noahmp(itimestep, r.rad.year, r.month, r.day, r.rad.curr_julday, r.xice_threshold, q, r.noahmp_io,
                        its, ite);
    } else {
      throw Error("physics_driver: config_lsm_scheme = '" + c.config_lsm_scheme + "'");
    }
    driver_seaice(lc, lp, lv, its, ite);
    atmphys_sfc_diagnostics(lc, lp, r.xice_threshold, its, ite);
  }
  if (c.config_pbl_scheme != "off" && c.config_sfclayer_scheme != "off") {  // DR:297-305
    PblPools q;
    q.nVertLevels = nV;
    q.pbl_scheme = c.config_pbl_scheme;
    q.config_do_restart = c.config_do_restart;  // PB:814, 821, 935 (initflag and do_restart: MYNN's only)
    q.config_ysu_pblmix = c.config_ysu_pblmix;
    pbl_pool_views(c, p, q);
    q.dt_pbl = r.dt_pbl;
    q.f_qc = r.f_qc;
    q.f_qi = r.f_qi;
    if (c.config_pbl_scheme == "bl_mynn") {  // PB:316-338, 423-506, 551-562, 627-706
      q.config_len_disp = c.config_len_disp;
      q.mynn = mynn_options(c);
      q.mynn_const = r.mynn_const;
      q.f_qs = r.f_qs;
      q.f_qoz = false;  // IN:505: qoz is not in the Registry
      q.f_nc = r.f_nc;
      q.f_ni = r.f_ni;
      q.f_nifa = r.f_nifa;
      q.f_nwfa = r.f_nwfa;
      q.f_nbca = false;  // IN:524: nbca is not in the Registry
      q.meshDensity = cv(m.meshDensity);
    }
    timers::Scope t_(c.config_pbl_scheme == "bl_mynn" ? "bl_mynn" : "bl_ysu");
    driver_pbl(itimestep, q, v, its, ite);
  }
  if (c.config_gwdo_scheme != "off") {  // DR:308-316
    GwdoPools q;
    q.nVertLevels = nV;
    q.gwdo_scheme = c.config_gwdo_scheme;
    q.config_ngw_scheme = c.config_ngw_scheme;
    q.config_len_disp = c.config_len_disp;
    q.meshDensity = cv(m.meshDensity);
    gwdo_pool_views(c, p, q);
    q.dt_pbl = r.dt_pbl;
    if (c.config_gwdo_scheme == "bl_ugwp_gwdo") {  // GD:365-513 (packages ugwp_orog_stream, ugwp_ngw_stream,
      // ugwp_diags_stream: mpas_atm_core_interface.F:224-257)
      q.config_ugwp_diags = c.config_ugwp_diags;
      q.convection_off = c.config_convection_scheme == "off";
      q.microp_off = c.config_microp_scheme == "off";
      if (c.config_ngw_scheme) {
        q.latCell = cv(m.latCell);
        q.curr_julday = r.rad.curr_julday;  // r_DoY = curr_julday (GD:809)
        q.ngw = &r.ngw;
      }
    }
    timers::Scope t_(c.config_gwdo_scheme == "bl_ugwp_gwdo" ? "bl_ugwp_gwdo" : "bl_gwdo");
    driver_gwdo(itimestep, q, v, its, ite);
  }
  if (c.config_convection_scheme != "off") {  // DR:319-341
    ConvectionPools q = convection_pools(r, m, p);
    q.rthdynten = cv(*a.rthdynten);
    update_convection_step1(q, its, ite);
    if (r.l_conv) {
      // MPAS's timer names: physics/mpas_atmphys_driver_convection.F:483, 523, 581
      timers::Scope t_(c.config_convection_scheme == "cu_grell_freitas"  ? "Grell-Freitas"
                       : c.config_convection_scheme == "cu_kain_fritsch" ? "Kain-Fritsch"
                                                                          : c.config_convection_scheme.c_str());
      driver_convection(itimestep, q, v, its, ite);
    }
    update_convection_step2(q, its, ite);
  }
}

// ---------------------------------------------------------------------------------------------------------------
void physics_get_tend_for_dynamics(PhysicsRun& r, const Mesh& m, const State& s, Diag& d, RegistryPools& p,
                                   const FArray<real>& rho_zz2, const DycorePhysicsArrays& a) {
  const PhysicsConfig& c = r.cfg;
  GetTendPools q;
  q.nCells = m.nCells;
  q.nEdges = m.nEdges;
  q.nCellsSolve = m.nCellsSolve();
  q.nEdgesSolve = m.nEdgesSolve();
  q.nVertLevels = m.nVertLevels;
  q.pbl_scheme = c.config_pbl_scheme;
  q.convection_scheme = c.config_convection_scheme;
  q.microp_scheme = c.config_microp_scheme;
  q.radt_lw_scheme = c.config_radt_lw_scheme;
  q.radt_sw_scheme = c.config_radt_sw_scheme;
  q.cellsOnEdge = cv(m.cellsOnEdge);
  q.edgeNormalVectors = cv(m.edgeNormalVectors);
  q.theta_m = cv(s.theta_m);  // TD:163-166: theta_m, scalars of time level 1, rho_zz of time level 2
  q.scalars = cv(s.scalars);
  q.mass = cv(rho_zz2);
  q.mass_edge = cv(d.rho_edge);
  q.index_qv = r.index_qv;
  q.index_qc = r.index_qc;
  q.index_qr = r.index_qr;
  q.index_qi = r.index_qi;
  q.index_qs = r.index_qs;
  q.index_ni = r.index_ni;
  q.index_nc = r.index_nc;  // TD:414-422 (bl_mynn with mp_thompson_aerosols)
  q.index_nifa = r.index_nifa;
  q.index_nwfa = r.index_nwfa;
  get_tend_pool_views(c, p, q);
  q.tend_scalars = a.tend_scalars->view();
  // the exchange groups 'physics:blten' and 'physics:cuten' (mpas_atm_halos.F:160-166): rublten / rvblten and rucuten /
  // rvcuten, cells, halo layers 1 and 2 (core/halo.hpp; no-ops on one rank)
  const auto exchange = [&](const char* group) {
    const std::string g = group;
    if (g == "physics:blten") {
      halo_exchange(m, p.R("rublten"), Element::Cell, {1, 2});
      halo_exchange(m, p.R("rvblten"), Element::Cell, {1, 2});
    } else if (g == "physics:cuten") {
      halo_exchange(m, p.R("rucuten"), Element::Cell, {1, 2});
      halo_exchange(m, p.R("rvcuten"), Element::Cell, {1, 2});
    } else {
      throw Error("physics_get_tend: no exchange group '" + g + "'");
    }
  };
  physics_get_tend(q, 1, 1, a.tend_ru_physics->view(), a.tend_rtheta_physics->view(), a.tend_rho_physics->view(),
                   exchange);
}

// ---------------------------------------------------------------------------------------------------------------
void dynamics_tendencies_for_convection(PhysicsRun& r, const Mesh& m, const State& s, RegistryPools& p,
                                        const FArray<real>& scalars2, const FArray<real>& theta_m2, real dt,
                                        bool config_monotonic, const DycorePhysicsArrays& a) {
  const PhysicsConfig& c = r.cfg;
  if (c.config_convection_scheme != "cu_grell_freitas" && c.config_convection_scheme != "cu_ntiedtke") return;
  using physics_constants::rgas;
  using physics_constants::rv;
  const auto rqvdynten = p.v("rqvdynten");
  const auto rthdynten = a.rthdynten->view();
  const auto scalars2_v = scalars2.cview(), scalars1_v = s.scalars.cview(), theta_m2_v = theta_m2.cview();
  const int qv = r.index_qv, nV = m.nVertLevels;
  // TI:2769-2773: whole arrays (the garbage column included); one thread per cell, the k loop inside
  parallel_for(1, m.nCells + 1, [=] CPPMPAS_LAMBDA(int i) {
    const auto& scalars2 = scalars2_v;
    for (int k = 1; k <= nV; ++k)
      rqvdynten(k, i) = config_monotonic ? (scalars2(qv, k, i) - scalars1_v(qv, k, i)) / dt : real(0.);
  });
  parallel_for(1, m.nCellsSolve(), [=] CPPMPAS_LAMBDA(int iCell) {  // TI:2777-2783
    const auto& scalars2 = scalars2_v;
    const auto& theta_m2 = theta_m2_v;
    for (int k = 1; k <= nV; ++k) {
      const real fac_m = real(1.) / (real(1.) + rv / rgas * scalars2(qv, k, iCell));
      const real theta_local = theta_m2(k, iCell) * fac_m;
      rthdynten(k, iCell) = fac_m * (rthdynten(k, iCell) - theta_local * rv / rgas * rqvdynten(k, iCell));
    }
  });
}

// ---------------------------------------------------------------------------------------------------------------
void microphysics_for_dynamics(PhysicsRun& r, const Mesh& m, State& s, Diag& d, RegistryPools& p,
                               FArray<real>& theta_m2, FArray<real>& rho_zz2, FArray<real>& scalars2,
                               const FArray<real>& w2, int itimestep, const DycorePhysicsArrays& a) {
  (void)itimestep;
  const PhysicsConfig& c = r.cfg;
  if (c.config_microp_scheme == "off") return;
  if (c.config_microp_scheme != "mp_wsm6" && c.config_microp_scheme != "mp_thompson" &&
      c.config_microp_scheme != "mp_thompson_aerosols")
    throw Error("microphysics: config_microp_scheme = '" + c.config_microp_scheme + "' with the physics suite");
  const bool aero = c.config_microp_scheme == "mp_thompson_aerosols";
  const bool thompson = c.config_microp_scheme == "mp_thompson" || aero;
  MicrophysicsPools q;
  q.nVertLevels = m.nVertLevels;
  q.zgrid = cv(m.zgrid);
  q.zz = cv(m.zz);
  q.rho_zz = rho_zz2.view();
  q.theta_m = theta_m2.view();
  q.scalars = scalars2.view();
  q.w = cv(w2);
  q.index_qv = r.index_qv;
  q.index_qc = r.index_qc;
  q.index_qr = r.index_qr;
  q.index_qi = r.index_qi;
  q.index_qs = r.index_qs;
  q.index_qg = r.index_qg;
  q.exner = d.exner.view();
  q.pressure_p = d.pressure_p.view();
  q.rtheta_p = d.rtheta_p.view();
  q.surface_pressure = s.surface_pressure.view();
  q.pressure_base = cv(d.pressure_base);
  q.exner_base = cv(d.exner_base);
  q.rtheta_base = cv(d.rtheta_base);
  q.rt_diabatic_tend = a.rt_diabatic_tend->view();
  microphysics_pool_views(c, p, q, r.l_diags, r.l_acrain);
  q.mp_top_level = r.mp_top_level;
  q.dt_dyn = r.dt_dyn;
  q.dt_microp = r.dt_microp;
  q.has_reqc = r.has_reqc;
  q.has_reqi = r.has_reqi;
  q.has_reqs = r.has_reqs;
  q.l_diags = r.l_diags;
  if (r.l_diags) {  // DRV:467-482: compute_radar_reflectivity (diag_physics) and compute_relhum (diag)
    if (!thompson) q.radar = &r.wsm6_radar;
  }
  q.l_acrain = r.l_acrain;
  q.config_bucket_rainnc = c.config_bucket_rainnc;
  if (thompson) {  // DRV:378-398: ni, nr, nt_c, mu_c, rnimpten, rnrmpten and n_microp sub-steps
    q.index_ni = r.index_ni;
    q.index_nr = r.index_nr;
    q.n_microp = r.n_microp;
    if (aero) {  // DRV:411-435: nc, nifa, nwfa, nifa2d, nwfa2d and their tendencies
      q.aero = true;
      q.index_nc = r.index_nc;
      q.index_nifa = r.index_nifa;
      q.index_nwfa = r.index_nwfa;
    }
    timers::Scope t_(aero ? "mp_thompson_aerosols" : "mp_thompson");
    driver_microphysics_thompson(r.thompson.v, q, 1, m.nCellsSolve());
  } else {
    timers::Scope t_("mp_wsm6");
    driver_microphysics_wsm6(r.wsm6, q, 1, m.nCellsSolve());
  }
}

// ---------------------------------------------------------------------------------------------------------------
// CT:459-533 physics_compatibility_check
void physics_compatibility_check(const PhysicsConfig& c, const Mesh& m, RegistryPools& p) {
  if (c.config_gwdo_scheme != "bl_ysu_gwdo") return;
  const auto& var2d = p.R("var2d");
  real maxvar2d = -std::numeric_limits<real>::max();
  for (int iCell = 1; iCell <= m.nCellsSolve(); ++iCell) maxvar2d = std::max(maxvar2d, var2d(iCell));
  maxvar2d = par::comm().max_real(maxvar2d);  // CT:498 mpas_dmpar_max_real over the ranks
  const int iswater = p.I("iswater_lu")(1);
  const auto& ivgtyp = p.I("ivgtyp");
  int all_water = 1;
  for (int iCell = 1; iCell <= m.nCellsSolve(); ++iCell)
    if (ivgtyp(iCell) != iswater) all_water = 0;
  all_water = par::comm().min_int(all_water);  // CT:513 mpas_dmpar_min_int over the ranks
  if (maxvar2d <= real(0.0) && all_water != 1)
    throw Error("The YSU GWDO scheme requires valid var2d, con, oa{1,2,3,4}, and ol{1,2,3,4} fields, but these fields "
                "appear to be zero everywhere in the model input.");
}

}  // namespace cppmpas::phys
