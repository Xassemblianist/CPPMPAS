// SPDX-License-Identifier: GPL-3.0-or-later
// MPAS-Atmosphere's NOAA-GSL UGWP drag (config_gwdo_scheme = 'bl_ugwp_gwdo'), statement by statement:
// physics/mpas_atmphys_driver_gwdo.F (GD) branches GD:116-171 (allocate_gwdo), GD:365-513 (gwdo_from_MPAS),
// GD:604-662 (gwdo_to_MPAS) and GD:737-822 (driver_gwdo); physics/physics_wrf/module_bl_ugwp_gwdo.F (BU:16-467,
// gwdo_ugwp); physics/mpas_atmphys_init.F:454-472 (IN, physics_init). The schemes: physics/bl_ugwp.hpp (bl_ugwp_run)
// and physics/ugwp_ngw.hpp (ugwpv1_ngw_init, ugwpv1_ngw_run). MPAS v8.4.2.
//
// BU calls bl_ugwp_run and then ugwpv1_ngw_run on the columns its..ite (j = 1); both are loops over independent
// columns, so this port runs one thread per column, bl_ugwp_run in one kernel and ugwpv1_ngw_run (NG:162-237) in a
// second one, as BU's order on each column. Reference object code: driver_gwdo has the scalar pow@plt of dx_p
// (GD:533) and no other libm call; gwdo_ugwp has none.
#include "physics/mpas_atmphys_gwdo.hpp"

#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "io/netcdf_file.hpp"
#include "physics/bl_ugwp.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::phys {

void ugwp_physics_init(bool ngw_scheme, real knob_ugwp_tauamp, real dt, const std::string& oro_file,
                       const std::string& ngw_file, const Mesh& m, RegistryPools& p, ugwp_ngw::NgwState& ngw,
                       std::vector<std::string>& log) {
#if defined(CPPMPAS_SINGLE_PRECISION)
  throw Error("ugwp_physics_init: the FP32 build has no verified port of the NOAA-GSL UGWP drag (docs/FP32_PLAN.md)");
#else
  // IN:456-457: MPAS_stream_mgr_read(ugwp_oro_data_in, whence = NEAREST): the file's one record
  {
    const NcFile f = NcFile::open_read(oro_file);
    if (!f.has_dim("nCells") || static_cast<int>(f.dim_len("nCells")) != m.nCells)
      throw Error(oro_file + ": the ugwp_oro_data_in stream's file has another nCells than the mesh");
    for (const char* name : {"var2dls", "conls", "oa1ls", "oa2ls", "oa3ls", "oa4ls", "ol1ls", "ol2ls", "ol3ls",
                             "ol4ls", "var2dss", "conss", "oa1ss", "oa2ss", "oa3ss", "oa4ss", "ol1ss", "ol2ss",
                             "ol3ss", "ol4ss"}) {
      if (!f.has_var(name)) throw Error(oro_file + ": the ugwp_oro_data_in stream's field " + name + " is missing");
      const auto vi = f.var(name);
      if (vi.dims.size() != 1 || vi.dims[0] != "nCells")
        throw Error(oro_file + ": " + name + " is not (nCells): its layout has no verified port");
      const std::vector<double> v = f.get_double(name);
      FArray<real>& dst = p.R(name);
      for (int iCell = 1; iCell <= m.nCells; ++iCell) dst(iCell) = v[iCell - 1];
    }
  }
  if (!ngw_scheme) return;
  // IN:458-472
  log.push_back("Initializing non-stationary GWD scheme");
  const NcFile f = NcFile::open_read(ngw_file);
  if (!f.has_dim("lat") || !f.has_dim("days")) throw Error(ngw_file + ": the ugwp_ngw_in stream's file lacks lat or days");
  const int nlat = static_cast<int>(f.dim_len("lat")), ndays = static_cast<int>(f.dim_len("days"));
  if (nlat < 1 || ndays < 1) throw Error(ngw_file + ": an empty lat or days dimension");
  p.dims["lat"] = nlat;  // the dimensions MPAS reads from the stream's file (mpas_bootstrapping.F:520-546)
  p.dims["days"] = ndays;
  struct Want {
    const char* name;
    std::vector<std::string> dims;
  };
  for (const Want& w : {Want{"LATS", {"lat"}}, Want{"DAYS", {"days"}}, Want{"ABSMF", {"days", "lat"}}}) {
    if (!f.has_var(w.name)) throw Error(ngw_file + ": the ugwp_ngw_in stream's field " + w.name + " is missing");
    if (f.var(w.name).dims != w.dims) throw Error(ngw_file + ": " + w.name + " has a layout with no verified port");
    const std::vector<double> v = f.get_double(w.name);  // NetCDF float to the double field
    FArray<real>& dst = p.R(w.name);
    if (dst.size() != v.size()) throw Error(ngw_file + ": " + w.name + " has another size than its pool field");
    for (std::size_t n = 0; n < v.size(); ++n) dst.data()[n] = v[n];  // ABSMF(days, lat) = Fortran (lat, days)
  }
  log.push_back("--- Initializing UGWP non-stationary GWD parameters ---");
  // IN:471-472: ugwpv1_ngw_init(latCell, nVertLevels, config_dt, rdzw, dzu, ...)
  FArray<int>& j1 = p.I("jindx1_tau");
  FArray<int>& j2 = p.I("jindx2_tau");
  FArray<real>& d1 = p.R("ddy_j1tau");
  FArray<real>& d2 = p.R("ddy_j2tau");
  ugwp_ngw::ugwpv1_ngw_init(m.latCell.data(), m.nCells, m.nVertLevels, dt, m.rdzw.data(), m.dzu.data(), nlat,
                            knob_ugwp_tauamp, p.R("LATS").data(), j1.data(), j2.data(), d1.data(), d2.data(), ngw);
  log.push_back("cires_ugwpv1 klev_ngw = " + std::to_string(ngw.launch_level));
  log.push_back("--- UGWP non-stationary GWD parameters initialized ---");
#endif
}

void driver_gwdo_ugwp(int itimestep, GwdoPools& mp, const PhysicsVars& vp, int its, int ite) {
#if defined(CPPMPAS_SINGLE_PRECISION)
  throw Error("driver_gwdo_ugwp: the FP32 build has no verified port of the NOAA-GSL UGWP drag (docs/FP32_PLAN.md)");
#else
  using namespace physics_constants;
  (void)itimestep;  // kdt: only ugwpv1_ngw_solv2's log lines at kdt = 1 read it (CS:998-1015)
  if (its != 1) throw Error("driver_gwdo: its /= 1");
  const int kts = 1, kte = mp.nVertLevels;
  if (kte > bl_ugwp::kMaxLevels) throw Error("driver_gwdo: more than 128 levels");
  if (kte < 4) throw Error("driver_gwdo: fewer than 4 levels (bl_ugwp_run and the NGW launch level)");
  if (vp.ime < ite || vp.kme != kte + 1) throw Error("driver_gwdo: MPAS_to_physics has not filled its..ite");
  const bool ngw_on = mp.config_ngw_scheme;
  if (ngw_on && (!mp.ngw || !mp.days_limb || !mp.tau_limb))
    throw Error("driver_gwdo: config_ngw_scheme without ugwpv1_ngw_init's state");
  const GwdoArrays m = mp;
  const PhysicsVarsView v = vp.view();
  const int n = ite, kme = kte + 1;
  const bool diags = m.config_ugwp_diags;

  // allocate_gwdo (GD:89-100, 116-171): the arrays this port reads
  PArray cosa_a, sina_a, dx_a, dusfcg_a, dvsfcg_a;
  for (PArray* a : {&cosa_a, &sina_a, &dx_a, &dusfcg_a, &dvsfcg_a}) a->allocate(n, 1);
  WorkArrayInt kpbl_a(n);
  PArray dtaux3d_a, dtauy3d_a, rublten_a, rvblten_a, rthblten_a;
  for (PArray* a : {&dtaux3d_a, &dtauy3d_a, &rublten_a, &rvblten_a, &rthblten_a}) a->allocate(n, kme);
  PArray dsfc_a, dtau3d_a;  // the eight dusfc_* (n, 8) and dtau*3d_* (n, kme * 8) of the diagnostics
  if (diags) {
    dsfc_a.allocate(n, 8);
    dtau3d_a.allocate(n, kme * 8);
  }
  PArray ngw3d_a;  // dudt_ngw_p, dvdt_ngw_p, dtdt_ngw_p (n, kme * 3)
  if (diags && ngw_on) ngw3d_a.allocate(n, kme * 3);
  const PView cosa_p = cosa_a.view(), sina_p = sina_a.view(), dx_p = dx_a.view(), dusfcg_p = dusfcg_a.view(),
              dvsfcg_p = dvsfcg_a.view(), dtaux3d_p = dtaux3d_a.view(), dtauy3d_p = dtauy3d_a.view(),
              rublten_p = rublten_a.view(), rvblten_p = rvblten_a.view(), rthblten_p = rthblten_a.view(),
              dsfc_p = dsfc_a.view(), dtau3d_p = dtau3d_a.view(), ngw3d_p = ngw3d_a.view();
  int* kpbl_p = kpbl_a.data();

  // gwdo_from_MPAS (GD:529-550; the UGWP inputs GD:389-415 and the NGW inputs GD:474-511 are read in the kernels
  // below directly from the pools: the _p copies are exact)
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // GD:529-538 (scalar pow@plt, GD:533)
    sina_p(i) = 0.;
    cosa_p(i) = 1.;
    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), 0.25);
    kpbl_p[i - 1] = m.kpbl(i);
    dusfcg_p(i) = m.dusfcg(i);
    dvsfcg_p(i) = m.dvsfcg(i);
  });
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // GD:540-550
    for (int k = kts; k <= kte; ++k) {
      dtaux3d_p(i, k) = m.dtaux3d(k, i);
      dtauy3d_p(i, k) = m.dtauy3d(k, i);
      rublten_p(i, k) = m.rublten(k, i);
      rvblten_p(i, k) = m.rvblten(k, i);
      rthblten_p(i, k) = m.rthblten(k, i);
    }
  });

  // GD:779-817 -> BU:212-355: bl_ugwp_run on each column (sina = 0, cosa = 1, dxmeter = dx_p, deltim = dt_pbl,
  // g_ = gravity, cp_ = cp, rd_ = R_d, fv_ = ep_1, pi_ = pii; rv_ is not read)
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
    // the tapered branch (dx_p < 13 km, UG:286-297) has no reference
    if (dx_p(i) < 13000.) kernel_fail("bl_ugwp_run: dx_p < 13000 m (the tapered UGWP drag has no verified port)");
    bl_ugwp::UgwpColumn<real> c;
    for (int k = kts; k <= kte + 1; ++k) c.prsi[k] = v.pres2_hydd_p(i, k);  // p3di
    for (int k = kts; k <= kte; ++k) {
      c.rublten[k] = rublten_p(i, k);
      c.rvblten[k] = rvblten_p(i, k);
      c.uproj[k] = v.u_p(i, k);
      c.vproj[k] = v.v_p(i, k);
      c.t1[k] = v.t_p(i, k);
      c.q1[k] = v.qv_p(i, k);
      c.prsl[k] = v.pres_hydd_p(i, k);  // p3d
      c.prslk[k] = v.pi_p(i, k);
      c.zl[k] = v.zmid_p(i, k);  // z = zmid_p
      c.dz[k] = v.dz_p(i, k);
    }
    c.dxmeter = dx_p(i);
    c.sina = sina_p(i);
    c.cosa = cosa_p(i);
    c.hpbl = m.hpbl(i);
    c.br1 = m.br(i);
    c.kpbl = kpbl_p[i - 1];
    c.xland1 = m.xland(i);
    c.var = m.var2dls(i);
    c.oc1 = m.conls(i);
    c.oa2d1 = m.oa1ls(i);
    c.oa2d2 = m.oa2ls(i);
    c.oa2d3 = m.oa3ls(i);
    c.oa2d4 = m.oa4ls(i);
    c.ol2d1 = m.ol1ls(i);
    c.ol2d2 = m.ol2ls(i);
    c.ol2d3 = m.ol3ls(i);
    c.ol2d4 = m.ol4ls(i);
    c.varss = m.var2dss(i);
    c.oc1ss = m.conss(i);
    c.oa2d1ss = m.oa1ss(i);
    c.oa2d2ss = m.oa2ss(i);
    c.oa2d3ss = m.oa3ss(i);
    c.oa2d4ss = m.oa4ss(i);
    c.ol2d1ss = m.ol1ss(i);
    c.ol2d2ss = m.ol2ss(i);
    c.ol2d3ss = m.ol3ss(i);
    c.ol2d4ss = m.ol4ss(i);
    bl_ugwp::bl_ugwp_run<real>(c, diags, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl);
    for (int k = kts; k <= kte; ++k) {  // BU:380-388 (rthblten unchanged by bl_ugwp_run)
      rublten_p(i, k) = c.rublten[k];
      rvblten_p(i, k) = c.rvblten[k];
      dtaux3d_p(i, k) = c.dtaux3d[k];
      dtauy3d_p(i, k) = c.dtauy3d[k];
    }
    dusfcg_p(i) = c.dusfcg;  // BU:414-417
    dvsfcg_p(i) = c.dvsfcg;
    if (diags) {  // BU:389-402, 418-429
      const real* d3[8] = {c.dtaux3d_ls, c.dtauy3d_ls, c.dtaux3d_bl, c.dtauy3d_bl,
                           c.dtaux3d_ss, c.dtauy3d_ss, c.dtaux3d_fd, c.dtauy3d_fd};
      for (int q = 0; q < 8; ++q)
        for (int k = kts; k <= kte; ++k) dtau3d_p(i, q * kme + k) = d3[q][k];
      const real d2[8] = {c.dusfc_ls, c.dvsfc_ls, c.dusfc_bl, c.dvsfc_bl,
                          c.dusfc_ss, c.dvsfc_ss, c.dusfc_fd, c.dvsfc_fd};
      for (int q = 0; q < 8; ++q) dsfc_p(i, q + 1) = d2[q];
    }
  });

  // BU:360-373 -> NG:162-237 ugwpv1_ngw_run on each column, after bl_ugwp_run's tendencies
  if (ngw_on) {
    const ugwp_ngw::NgwState s = *mp.ngw;
    const ugwp_ngw::TauTime tt = ugwp_ngw::tau_amf_time(m.curr_julday, mp.ntau_d2t, mp.days_limb);  // CT:81-101
    const real* tau_limb = mp.tau_limb;
    const int ntau_d1y = mp.ntau_d1y;
    const real rad2deg = 180. / 3.1415926;  // GD:303
    const int im = ite - its + 1;
    const real dtp = m.dt_pbl;
    if (s.levs != kte) throw Error("driver_gwdo: ugwpv1_ngw_init ran on another number of levels");
    parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
      ugwp_ngw::NgwColumn c;
      // GD:486, 494-511 (raincv_p, rainncv_p = 0 with the scheme off)
      const real xlatd = m.latCell(i) * rad2deg;
      const real raincv = m.convection_off ? real(0.) : m.raincv(i);
      const real rainncv = m.microp_off ? real(0.) : m.rainncv(i);
      // NG:202-215
      const real rain = (raincv + rainncv) * 0.001;
      const real tau_amf = ugwp_ngw::tau_amf_column(tt, m.jindx1_tau(i), m.jindx2_tau(i), m.ddy_j1tau(i),
                                                    m.ddy_j2tau(i), tau_limb, ntau_d1y);
      real tau_ngw = ugwp_ngw::slat_geos5_2020(s.tamp_mpa, xlatd);
      tau_ngw = ugwp_ngw::ngwflux_update(tau_amf, xlatd, rain, tau_ngw);
      c.tau_ngw = tau_ngw;
      for (int k = kts; k <= kte; ++k) {  // BU:365-367: ugrs = u3d, vgrs = v3d, tgrs = t3d, q1, prsl = p3d, prslk, zl
        c.um[k] = v.u_p(i, k);
        c.vm[k] = v.v_p(i, k);
        c.tm[k] = v.t_p(i, k);
        c.qm[k] = v.qv_p(i, k);
        c.prsl[k] = v.pres_hydd_p(i, k);
        c.prslk[k] = v.pi_p(i, k);
        c.zmet[k] = v.zmid_p(i, k);
      }
      for (int k = kts; k <= kte + 1; ++k) {  // prsi = p3di, zi = z_p
        c.prsi[k] = v.pres2_hydd_p(i, k);
        c.zmeti[k] = v.z_p(i, k);
      }
      ugwp_ngw::ngw_solv2_column(s, c, xlatd, i - its + 1, im, dtp);
      for (int k = kts; k <= kte; ++k)  // NG:222-224
        rthblten_p(i, k) = rthblten_p(i, k) + c.pdtdt[k] / c.prslk[k];
      for (int k = kts; k <= kte; ++k) {  // NG:225-228
        rublten_p(i, k) = rublten_p(i, k) + c.pdudt[k];
        rvblten_p(i, k) = rvblten_p(i, k) + c.pdvdt[k];
      }
      if (diags) {  // NG:229-233, BU:403-411
        for (int k = kts; k <= kte; ++k) {
          ngw3d_p(i, k) = c.pdudt[k];
          ngw3d_p(i, kme + k) = c.pdvdt[k];
          ngw3d_p(i, 2 * kme + k) = c.pdtdt[k];
        }
      }
    });
  }

  // gwdo_to_MPAS (GD:604-687)
  if (diags) {
    parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // GD:622-647
      m.dusfc_ls(i) = dsfc_p(i, 1);
      m.dvsfc_ls(i) = dsfc_p(i, 2);
      m.dusfc_bl(i) = dsfc_p(i, 3);
      m.dvsfc_bl(i) = dsfc_p(i, 4);
      m.dusfc_ss(i) = dsfc_p(i, 5);
      m.dvsfc_ss(i) = dsfc_p(i, 6);
      m.dusfc_fd(i) = dsfc_p(i, 7);
      m.dvsfc_fd(i) = dsfc_p(i, 8);
      for (int k = kts; k <= kte; ++k) {
        m.dtaux3d_ls(k, i) = dtau3d_p(i, 0 * kme + k);
        m.dtauy3d_ls(k, i) = dtau3d_p(i, 1 * kme + k);
        m.dtaux3d_bl(k, i) = dtau3d_p(i, 2 * kme + k);
        m.dtauy3d_bl(k, i) = dtau3d_p(i, 3 * kme + k);
        m.dtaux3d_ss(k, i) = dtau3d_p(i, 4 * kme + k);
        m.dtauy3d_ss(k, i) = dtau3d_p(i, 5 * kme + k);
        m.dtaux3d_fd(k, i) = dtau3d_p(i, 6 * kme + k);
        m.dtauy3d_fd(k, i) = dtau3d_p(i, 7 * kme + k);
      }
    });
    if (ngw_on) {
      parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // GD:648-661
        for (int k = kts; k <= kte; ++k) {
          m.dudt_ngw(k, i) = ngw3d_p(i, k);
          m.dvdt_ngw(k, i) = ngw3d_p(i, kme + k);
          m.dtdt_ngw(k, i) = ngw3d_p(i, 2 * kme + k);
        }
      });
    }
  }
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // GD:668-673
    m.dusfcg(i) = dusfcg_p(i);
    m.dvsfcg(i) = dvsfcg_p(i);
  });
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // GD:675-687
    for (int k = kts; k <= kte; ++k) {
      m.dtaux3d(k, i) = dtaux3d_p(i, k);
      m.dtauy3d(k, i) = dtauy3d_p(i, k);
      m.rubldiff(k, i) = rublten_p(i, k) - m.rublten(k, i);
      m.rvbldiff(k, i) = rvblten_p(i, k) - m.rvblten(k, i);
      m.rublten(k, i) = rublten_p(i, k);
      m.rvblten(k, i) = rvblten_p(i, k);
      m.rthblten(k, i) = rthblten_p(i, k);
    }
  });
#endif
}

}  // namespace cppmpas::phys
