// SPDX-License-Identifier: GPL-3.0-or-later
// See mpas_atmphys_radiation_cam.hpp. CI = physics/mpas_atmphys_camrad_init.F, RL / RS =
// mpas_atmphys_driver_radiation_lw.F / _sw.F, RC = physics_wrf/module_ra_cam.F, CS = module_ra_cam_support.F
// (MPAS v8.4.2). Host code: the CUDA build refuses the CAM schemes before any of it runs.
#include "physics/mpas_atmphys_radiation_cam.hpp"

#include <cmath>
#include <memory>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/cam/cam_column.hpp"
#include "physics/cam/cam_lw_detail.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::phys {

namespace {

// mpas_atmphys_constants.F:89-90
constexpr real degrad = 3.1415926 / 180.;
constexpr real dpd = 360. / 365.;

// the aerosols var_array (Registry.xml:1752-1790): index_sul .. index_volc are the positions 1..12
constexpr int idx_sul = 1, idx_sslt = 2, idx_dust1 = 3, idx_ocpho = 7, idx_bcpho = 8, idx_ocphi = 9, idx_bcphi = 10,
              idx_bg = 11, idx_volc = 12;

// CPPWRF's lane rule (as cldfra_lane in mpas_atmphys_radiation.cpp): a loop gfortran vectorises in pairs from its
// first iteration, the last iteration of an odd count scalar
inline bool lane(int i0, int n) { return n > 1 && !((n & 1) && i0 == n - 1); }

// getfactors (CS:2528-2611; the bad-value messages go to unit 6 only)
void getfactors(bool cycflag, int np1, double cdayminus, double cdayplus, double cday, double& fact1, double& fact2) {
  constexpr double daysperyear = 365.;
  if (cycflag && np1 == 1) {
    const double deltat = cdayplus + daysperyear - cdayminus;
    if (cday > cdayplus) {
      fact1 = (cdayplus + daysperyear - cday) / deltat;
      fact2 = (cday - cdayminus) / deltat;
    } else {
      fact1 = (cdayplus - cday) / deltat;
      fact2 = (cday + daysperyear - cdayminus) / deltat;
    }
  } else {
    const double deltat = cdayplus - cdayminus;
    fact1 = (cdayplus - cday) / deltat;
    fact2 = (cday - cdayminus) / deltat;
  }
}

// camrad (RC:197-787) on its..ite with dolw / dosw; radt in minutes
void camrad(bool dolw, bool dosw, real xtime_s, real radt, RadiationPools& m, CamPools& cp, const PhysicsVars& v,
            RadiationVars& r, CamRad& cam, const CamFlags& f, int its, int ite) {
  const cam::CamTables& T = cam.tables;
  const int kts = 1, kte = m.nVertLevels;
  const int ncol = ite - its + 1, pver = kte - kts + 1, pverp = pver + 1;
  const int levsiz = m.nOznLevels, num_months = m.nMonths, paerlev = cam.num_aerlevels, naer_c = cam.num_aerosols;
  if (naer_c != cam::naer_all) throw Error("camrad: naer_c-1 ne naer_all");  // RC:398-403
  if (cam.cam_abs_dim1 != 4) throw Error("camrad: cam_abs_dim1 /= 4 (camdim1): radabs writes absnxt(:,:,1:4)");
  // allocate_radiation_lw / _sw: abstot_p, absnxt_p, emstot_p on the first step of a run (RL:196-201, RS:221-228),
  // zeroed by radiation_lw_from_MPAS / _sw (RL:549-570, RS:651-674)
  const std::size_t nabs = std::size_t(pverp) * pverp, nnxt = std::size_t(pver) * cam.cam_abs_dim1;
  if (xtime_s < 1.e-12) {
    cam.abstot.assign(nabs * ncol, 0.0);
    cam.absnxt.assign(nnxt * ncol, 0.0);
    cam.emstot.assign(std::size_t(pverp) * ncol, 0.0);
  }
  if (cam.abstot.size() != nabs * ncol) throw Error("camrad: abstot_p is not allocated (no first step in this run)");
  // radconst (RL:892-896 / RS:880-883)
  real declin = 0, solcon = 0;
  radconst(declin, solcon, r.curr_julday, degrad, dpd);
  r.declin = declin;
  r.solcon = solcon;
  cam::CamCall c;
  c.dolw = dolw;
  c.dosw = dosw;
  c.ncol = ncol;
  // RC:418-427: co2 of the year
  {
    const int yr = r.year;
    const int nyrm = yr - cam::yrdata[0] + 1, nyrp = nyrm + 1;
    if (nyrm < 1 || nyrp > cam::cyr) throw Error("camrad: the year is outside the co2 data (1869-2101)");
    const double doymodel = yr * 365. + r.curr_julday;
    const double doydatam = cam::yrdata[nyrm - 1] * 365. + 1.;
    const double doydatap = cam::yrdata[nyrp - 1] * 365. + 1.;
    const double deltat = doydatap - doydatam;
    const double fact1 = (doydatap - doymodel) / deltat;
    const double fact2 = (doymodel - doydatam) / deltat;
    c.co2vmr = (cam::co2_ppmv[nyrm - 1] * fact1 + cam::co2_ppmv[nyrp - 1] * fact2) * 1.e-06;
    c.co2mmr = c.co2vmr * T.mwco2 / T.mwdry;
  }
  // RC:436-446: the restart test on the first column (its, kts, kts)
  if (cam.abstot[0] == 0.0 && !cam.doabsems && dolw) cam.doabsems = true;
  c.doabsems = cam.doabsems;
  // oznint (RC:917-986): the months and factors, the same for every column
  {
    real f1 = 0, f2 = 0;
    o3climatology_months(r.curr_julday, num_months, c.oz_nm, c.oz_np, f1, f2);
    c.oz_fact1 = f1;
    c.oz_fact2 = f2;
  }
  // get_aerosol (RC:1050-1079): the months and factors
  {
    static constexpr double Mid[12] = {16.5, 46.0, 75.5, 106.0, 136.5, 167.0, 197.5, 228.5, 259.0, 289.5, 320.0, 350.5};
    double intJULIAN = r.curr_julday + 1.0;
    int IJUL = int(intJULIAN);
    intJULIAN = intJULIAN - double(IJUL);
    IJUL = IJUL % 365;
    if (IJUL == 0) IJUL = 365;
    const double caldayloc = intJULIAN + IJUL;
    int mo_prv = 0, mo_nxt = 0;
    if (caldayloc < Mid[0]) {
      mo_prv = 12;
      mo_nxt = 1;
    } else if (caldayloc >= Mid[11]) {
      mo_prv = 12;
      mo_nxt = 1;
    } else {
      for (int i = 2; i <= 12; ++i) {
        if (caldayloc < Mid[i - 1]) {
          mo_prv = i - 1;
          mo_nxt = i;
          break;
        }
      }
    }
    getfactors(true, mo_nxt, Mid[mo_prv - 1], Mid[mo_nxt - 1], caldayloc, c.aer_fact1, c.aer_fact2);
  }
  c.solcon = solcon;
  c.eccf = 1.;
  const double xtime = xtime_s / 60.;
  const double gmt = r.gmt;
  double sindec, cosdec;  // SIN(DECLIN), COS(DECLIN): one sincos call before the loop (RC:496-508's object code)
  libm::sincos(declin, &sindec, &cosdec);
  const double xt24 = std::fmod(xtime + radt * 0.5, 1440.);  // MOD (x87 fprem: exact, as fmod)

  cam::Column col(T, pver, levsiz, num_months, paerlev);
  const FView<const real> latCell = m.latCell, lonCell = m.lonCell, sfc_albedo = m.sfc_albedo,
                          sfc_emiss = m.sfc_emiss, skintemp = m.skintemp, snow = m.snow, xice = m.xice, xland = m.xland;
  const FView<real> cldfrac = m.cldfrac, pin = m.pin, ozmixm = m.ozmixm;
  col.pin = pin.p;
  col.m_hybi = cp.m_hybi.p;  // m_hybi(:,1) (RL:587-589)
  for (int i = its; i <= ite; ++i) {
    const int ii = i - its + 1;
    col.lv = lane(ii - 1, ncol);
    // RC:496-508
    {
      const double xlat = latCell(i) / degrad, xlong = lonCell(i) / degrad;  // RL:518-519 / RS:419-420
      const double TLOCTM = gmt + xt24 / 60. + xlong / 15.;
      const double HRANG = 15. * (TLOCTM - 12.) * degrad;
      const double XXLAT = xlat * degrad;
      col.clat = XXLAT;
      double s, cx, ch;
      if (col.lv) {
        s = libm::mvec_sin(XXLAT);
        cx = libm::mvec_cos(XXLAT);
        ch = libm::mvec_cos(HRANG);
      } else {
        libm::sincos(XXLAT, &s, &cx);
        ch = libm::cos(HRANG);
      }
      col.coszrs = s * sindec + cx * cosdec * ch;
    }
    // RC:510-546
    for (int k = kts; k <= kte; ++k) {
      const int kk = kte - k + kts;
      const double qv = v.qv_p(i, k), qc = v.qc_p(i, k);
      col.q(kk, 1) = cam::detail::c_max(1.e-10, qv / (1. + qv));
      if (f.f_qi && f.f_qc && f.f_qs) {
        col.q(kk, T.ixcldliq) = cam::detail::c_max(0., qc / (1. + qv));
        col.q(kk, T.ixcldice) = cam::detail::c_max(0., (v.qi_p(i, k) + v.qs_p(i, k)) / (1. + qv));
      } else if (f.f_qc && f.f_qr) {
        col.q(kk, T.ixcldliq) = 0.;
        col.q(kk, T.ixcldice) = 0.;
        if (v.t_p(i, k) > 273.15) col.q(kk, T.ixcldliq) = cam::detail::c_max(0., qc / (1. + qv));
        if (v.t_p(i, k) <= 273.15) col.q(kk, T.ixcldice) = cam::detail::c_max(0., qc / (1. + qv));
      } else if (f.f_qc && f.f_qs) {  // f_ice_phy = f_rain_phy = 0 (RL:375-382)
        col.q(kk, T.ixcldice) = cam::detail::c_max(0., qc / (1. + qv) * 0.);
        col.q(kk, T.ixcldliq) = cam::detail::c_max(0., qc / (1. + qv) * (1. - 0.) * (1. - 0.));
      } else {
        col.q(kk, T.ixcldliq) = 0.;
        col.q(kk, T.ixcldice) = 0.;
      }
      col.cld(kk) = cldfrac(k, i);  // cldfrac_p (RL:373-378)
    }
    col.landfrac = 2. - xland(i);
    col.landm = col.landfrac;
    col.snowh = 0.001 * snow(i);
    col.icefrac = xice(i);
    for (int mm = 1; mm <= num_months; ++mm)
      for (int k = 1; k <= levsiz; ++k) col.ozmixmj(k, mm) = ozmixm(mm, k, i);
    col.m_psjp = cp.m_ps(i);
    col.m_psjn = cp.m_ps(i);
    for (int n = 1; n <= naer_c; ++n)
      for (int k = 1; k <= paerlev; ++k) {
        col.aerosoljp(k, n) = cp.aerosols[n](k, i);
        col.aerosoljn(k, n) = cp.aerosols[n](k, i);
      }
    {
      const double tsk = skintemp(i);
      const double t2 = tsk * tsk;
      col.lwups = T.stebol * sfc_emiss(i) * (t2 * t2);  // TSK**4
    }
    for (int k = kts; k <= kte + 1; ++k) {  // RC:592-600
      const int kk = kte - k + kts + 1;
      col.pint(kk) = v.pres2_hyd_p(i, k);
      if (k == kts) col.ps = col.pint(kk);
      col.lnpint(kk) = cam::detail::vlog(col.lv, col.pint(kk));
    }
    // the column's abstot_3d / absnxt_3d / emstot_3d (RC:603-626 copies them in, RC:683-704 out)
    col.abstot = cam::A2{cam.abstot.data() + nabs * (ii - 1), 1, pverp, 1};
    col.absnxt = cam::A2{cam.absnxt.data() + nnxt * (ii - 1), 1, pver, 1};
    col.emstot = cam::A1{cam.emstot.data() + std::size_t(pverp) * (ii - 1), 1};
    for (int k = kts; k <= kte; ++k) {  // RC:627-638
      const int kk = kte - k + kts;
      col.pmid(kk) = v.pres_hyd_p(i, k);
      col.lnpmid(kk) = cam::detail::vlog(col.lv, col.pmid(kk));
      col.lnpint(kk) = cam::detail::vlog(col.lv, col.pint(kk));
      col.pdel(kk) = col.pint(kk + 1) - col.pint(kk);
      col.t(kk) = v.t_p(i, k);
      col.zm(kk) = v.zmid_p(i, k);
    }
    col.param_cldoptics_calc();
    col.asdir = sfc_albedo(i);
    col.asdif = sfc_albedo(i);
    col.aldir = sfc_albedo(i);
    col.aldif = sfc_albedo(i);
    col.radctl(c);
    // RC:666-681 and radiation_lw_to_MPAS / radiation_sw_to_MPAS (RL:613-650, RS:714-794): cemiss, taucldc, taucldi
    // (camrad's cemiss_p, taucldc_p, taucldi_p) are copied to no pool
    for (int k = kts; k <= kte; ++k) {
      const int kk = kte - k + kts;
      if (dolw) m.rthratenlw(k, i) = 1.e4 * col.qrl(kk) / (T.cpair * v.pi_p(i, k));
      if (dosw) m.rthratensw(k, i) = 1.e4 * col.qrs(kk) / (T.cpair * v.pi_p(i, k));
    }
    if (dosw) {  // RC:706-733 (k = kte+1: kk = 1, the top; k = kts: kk = pverp, the surface)
      m.swupt(i) = col.fsup(1);
      m.swuptc(i) = col.fsupc(1);
      m.swdnt(i) = col.fsdn(1);
      m.swdntc(i) = col.fsdnc(1);
      m.swupb(i) = col.fsup(pverp);
      m.swupbc(i) = col.fsupc(pverp);
      m.swdnb(i) = col.fsdn(pverp);
      m.swdnbc(i) = col.fsdnc(pverp);
    }
    if (dolw) {  // RC:735-760
      m.lwupt(i) = col.flup(1);
      m.lwuptc(i) = col.flupc(1);
      m.lwdnt(i) = col.fldn(1);
      m.lwdntc(i) = col.fldnc(1);
      m.lwupb(i) = col.flup(pverp);
      m.lwupbc(i) = col.flupc(pverp);
      m.lwdnb(i) = col.fldn(pverp);
      m.lwdnbc(i) = col.fldnc(pverp);
    }
    if (dolw) {  // RC:762-775
      m.glw(i) = col.flwds;
      m.lwcf(i) = col.lwcf;
      m.olrtoa(i) = col.flut;
    }
    if (dosw) {
      m.gsw(i) = col.fsns;
      m.swcf(i) = col.swcf;
      m.coszr(i) = col.coszrs;
    }
  }
}

}  // namespace

void camradinit(const std::string& dir, RadiationPools& m, CamPools& cp, CamRad& cam, int nCells, int nCellsSolve,
                int nVertLevels, int camdim1, std::vector<std::string>& log) {
  cam::camradinit_tables(dir, cam.tables);
  // oznini (CI:739-878): init_o3climatology's reading and latitude interpolation, with pin in Pa (CI:822-823)
  init_o3climatology(dir, m, nCells);
  for (int k = 1; k <= m.nOznLevels; ++k) m.pin(k) = m.pin(k) * 100.;
  // aerosol_init (CI:393-554)
  static constexpr double hybi[29] = {0, 0.0065700002014637, 0.0138600002974272, 0.023089999333024,
                                      0.0346900001168251, 0.0491999983787537, 0.0672300010919571, 0.0894500017166138,
                                      0.116539999842644, 0.149159997701645, 0.187830001115799, 0.232859998941422,
                                      0.284209996461868, 0.341369986534119, 0.403340011835098, 0.468600004911423,
                                      0.535290002822876, 0.601350009441376, 0.66482001543045, 0.724009990692139,
                                      0.777729988098145, 0.825269997119904, 0.866419970989227, 0.901350021362305,
                                      0.930540025234222, 0.954590022563934, 0.974179983139038, 0.990000009536743, 1};
  const int nAerLevels = cam.num_aerlevels;
  if (nAerLevels != 29) throw Error("aerosol_init: nAerLevels (naerlev) /= 29: hybi has 29 levels");
  for (int k = 1; k <= nAerLevels; ++k)
    for (int iCell = 1; iCell <= nCells; ++iCell) cp.m_hybi(k, iCell) = hybi[k - 1];
  const double psurf = 1.e05;
  for (int iCell = 1; iCell <= nCells; ++iCell) cp.m_ps(iCell) = psurf;
  int max_mxaerl = 0;
  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
    int n = 0;
    for (int k = 1; k <= nVertLevels; ++k)
      if (cp.pressure_base(k, iCell) >= 9.e04) n = n + 1;
    max_mxaerl = std::max(max_mxaerl, n);
  }
  cam.tables.mxaerl = max_mxaerl;  // mpas_dmpar_max_int over the ranks: one rank
  log.push_back("--- AEROSOLS:mxaerl on node = " + std::to_string(max_mxaerl));
  log.push_back("    AEROSOLS:Background aerosol limited to bottom " + std::to_string(cam.tables.mxaerl) +
                " model interfaces");
  cam::CamTables& t = cam.tables;
  t.idxSUL = idx_sul;
  t.idxSSLT = idx_sslt;
  t.idxDUSTfirst = idx_dust1;
  t.idxOCPHO = idx_ocpho;
  t.idxCARBONfirst = idx_ocpho;
  t.idxBCPHO = idx_bcpho;
  t.idxOCPHI = idx_ocphi;
  t.idxBCPHI = idx_bcphi;
  t.idxBG = idx_bg;
  t.idxVOLC = idx_volc;
  for (int iCell = 1; iCell <= nCells; ++iCell) {
    for (int k = 1; k <= nAerLevels; ++k) {
      const double h = 1. - hybi[k - 1];
      cp.aerosols[t.idxSUL](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxSSLT](k, iCell) = 1.e-22 * h;
      cp.aerosols[t.idxDUSTfirst](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxDUSTfirst + 1](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxDUSTfirst + 2](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxDUSTfirst + 3](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxOCPHO](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxBCPHO](k, iCell) = 1.e-9 * h;
      cp.aerosols[t.idxOCPHI](k, iCell) = 1.e-7 * h;
      cp.aerosols[t.idxBCPHI](k, iCell) = 1.e-8 * h;
    }
  }
  cam.cam_abs_dim1 = camdim1;  // MG:713-731
  cam.cam_abs_dim2 = nVertLevels + 1;
  cam.doabsems = false;
}

void driver_radiation_sw_cam(real xtime_s, RadiationPools& m, CamPools& cp, const PhysicsVars& v, RadiationVars& r,
                             CamRad& cam, const CamFlags& f, int its, int ite) {
  if (its != 1) throw Error("driver_radiation_sw: its /= 1");
  if (r.cldfrac_p.ldi != ite) throw Error("driver_radiation_sw: driver_cloudiness has not run");
  camrad(false, true, xtime_s, r.dt_radtsw / 60., m, cp, v, r, cam, f, its, ite);  // RS:895, RS:947-996
}

void driver_radiation_lw_cam(real xtime_s, RadiationPools& m, CamPools& cp, const PhysicsVars& v, RadiationVars& r,
                             CamRad& cam, const CamFlags& f, int its, int ite) {
  if (its != 1) throw Error("driver_radiation_lw: its /= 1");
  if (r.cldfrac_p.ldi != ite) throw Error("driver_radiation_lw: driver_cloudiness has not run");
  camrad(true, false, xtime_s, r.dt_radtlw / 60., m, cp, v, r, cam, f, its, ite);  // RL:897-950
}

}  // namespace cppmpas::phys
