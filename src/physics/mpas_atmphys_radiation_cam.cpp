// SPDX-License-Identifier: GPL-3.0-or-later
// See mpas_atmphys_radiation_cam.hpp. CI = physics/mpas_atmphys_camrad_init.F, RL / RS =
// mpas_atmphys_driver_radiation_lw.F / _sw.F, RC = physics_wrf/module_ra_cam.F, CS = module_ra_cam_support.F
// (MPAS v8.4.2). camradinit and camrad's values of the call are host code; camrad's columns run in CamColumnKernel
// (a kernel in the CUDA build).
#include "physics/mpas_atmphys_radiation_cam.hpp"

#include <cmath>
#include <vector>

#include "core/column_work.hpp"
#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/par.hpp"
#include "physics/cam/cam_column.hpp"
#include "physics/cam/cam_lw_detail.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::phys {

namespace {

// mpas_atmphys_constants.F:89-90
constexpr real degrad = real(3.1415926) / real(180.);
constexpr real dpd = real(360.) / real(365.);

// the aerosols var_array (Registry.xml:1752-1790): index_sul .. index_volc are the positions 1..12
constexpr int idx_sul = 1, idx_sslt = 2, idx_dust1 = 3, idx_ocpho = 7, idx_bcpho = 8, idx_ocphi = 9, idx_bcphi = 10,
              idx_bg = 11, idx_volc = 12;

// CPPWRF's lane rule (as cldfra_lane in mpas_atmphys_radiation.cpp): a loop gfortran vectorises in pairs from its
// first iteration, the last iteration of an odd count scalar
CPPMPAS_HD inline bool lane(int i0, int n) { return n > 1 && !((n & 1) && i0 == n - 1); }

// getfactors (CS:2528-2611; the bad-value messages go to unit 6 only)
void getfactors(bool cycflag, int np1, double cdayminus, double cdayplus, double cday, double& fact1, double& fact2) {
  constexpr double daysperyear = real(365.);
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

// oznint (RC:917-986): the months nm, np and the factors of the ozone interpolation, in r8 (intJULIAN = JULIAN +
// 1.0_r8, getfactors' r8 arithmetic); JULIAN is REAL
void oznint_factors(real julian, int& nm, int& np, double& fact1, double& fact2) {
  static constexpr int date_oz[12] = {16, 45, 75, 105, 136, 166, 197, 228, 258, 289, 319, 350};
  double intJULIAN = julian + 1.0;
  int IJUL = int(intJULIAN);
  intJULIAN = intJULIAN - double(real(IJUL));  // FLOAT(IJUL)
  IJUL = IJUL % 365;
  if (IJUL == 0) IJUL = 365;
  intJULIAN = intJULIAN + IJUL;
  int np1 = 1;
  bool finddate = false;
  for (int m = 1; m <= 12; ++m) {
    if (date_oz[m - 1] > intJULIAN && !finddate) {
      np1 = m;
      finddate = true;
    }
  }
  const double cdayozp = date_oz[np1 - 1];
  double cdayozm;
  if (np1 > 1) {
    cdayozm = date_oz[np1 - 2];
    np = np1;
    nm = np - 1;
  } else {
    cdayozm = date_oz[11];
    np = np1;
    nm = 12;
  }
  getfactors(true, np1, cdayozm, cdayozp, intJULIAN, fact1, fact2);  // ozncyc = .true. (CI:116)
}

}  // namespace

namespace cam_detail {

// camrad's column part (RC:428-779) for column i of its..ite: the inputs from the pools, param_cldoptics_calc,
// radctl, the outputs to the pools. One call per column, in the column's block of bytes (cam::Column::make): the CPU
// build calls it for i = its..ite in order, the CUDA build from a kernel, one thread per column.
struct CamColumnKernel {
  const cam::CamTables* T;
  cam::CamCall c;
  int its, ncol, kts, kte, pver, pverp, levsiz, num_months, paerlev, naer_c;
  bool dolw, dosw;
  bool f_qc, f_qr, f_qi, f_qs;
  real gmt, xt24, sindec, cosdec;  // REAL (RC:250-251, 353)
  std::size_t nabs, nnxt;
  double *abstot, *absnxt, *emstot;
  const double *pin8, *hybi8;  // FP32: the r8 copies of pin and m_hybi(:,1)
  FView<const real> latCell, lonCell, sfc_albedo, sfc_emiss, skintemp, snow, xice, xland;
  FView<real> cldfrac, pin, ozmixm, m_hybi, m_ps;
  FView<real> aerosols[cam::naer_all + 1];  // index 1..naer_c
  PCView qv_p, qc_p, qi_p, qs_p, t_p, pres2_hyd_p, pres_hyd_p, zmid_p, pi_p;
  FView<real> rthratenlw, rthratensw, swupt, swuptc, swdnt, swdntc, swupb, swupbc, swdnb, swdnbc, lwupt, lwuptc, lwdnt,
      lwdntc, lwupb, lwupbc, lwdnb, lwdnbc, glw, lwcf, olrtoa, gsw, swcf, coszr;

  CPPMPAS_HD void operator()(int i, char* block, std::size_t bytes) const {
    const cam::CamTables& TT = *T;
    cam::Column& col = *cam::Column::make(block, bytes, TT, pver, levsiz, num_months, paerlev);
#if defined(CPPMPAS_SINGLE_PRECISION)
    // FP32: camrad's r8 copies of the REAL pin0 / m_hybi0 (RC:429-435), made once per call by camrad below
    col.pin = pin8;
    col.m_hybi = hybi8;
#else
    col.pin = pin.p;
    col.m_hybi = m_hybi.p;  // m_hybi(:,1) (RL:587-589)
#endif
    const int ii = i - its + 1;
    col.lv = lane(ii - 1, ncol);
    // camrad's own pressure loops (RC:592-600, RC:627-638) log pint / pmid in r8, but p8w and p_phy are REAL: in the
    // single build (PRECISION=single) gfortran vectorises them four columns at a time (movups of four REAL, cvtps2pd,
    // two _ZGVbN2v_log per four columns; camrad +0x2f60 cmpl $0x2 on ite-its, +0x3b79) and the last ncol % 4 columns
    // call log@plt, while the r8 routines radctl calls keep the pairs of col.lv. libm::mvec_lane is that rule (and the
    // pairs of lane() in the double build)
    const bool plv = libm::mvec_lane(ii - 1, ncol);
    // RC:496-508: xlat_p / xlong_p (RL:518-519 / RS:419-420) and camrad's XT24, TLOCTM, HRANG, XXLAT are REAL
    // (RC:353), so coszrs is computed in REAL and stored in r8
    {
      const real xlat = latCell(i) / degrad, xlong = lonCell(i) / degrad;
      const real TLOCTM = gmt + xt24 / real(60.) + xlong / real(15.);
      const real HRANG = real(15.) * (TLOCTM - real(12.)) * degrad;
      const real XXLAT = xlat * degrad;
      col.clat = XXLAT;
      real s, cx, ch;
#if defined(CPPMPAS_SINGLE_PRECISION)
      // MPAS single's object code: the loop takes _ZGVbN4v_sinf / _ZGVbN4v_cosf for the first 4*(n/4) columns when
      // n >= 4 and sincosf / cosf for the n % 4 last ones (the DECLIN sincosf hoisted before the loop)
      const bool vl = libm::mvec_lane(ii - 1, ncol);
#else
      const bool vl = col.lv;
#endif
      if (vl) {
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
      const real qv = qv_p(i, k), qc = qc_p(i, k);  // q is computed in REAL (qv3d, qc3d, the literals), stored in r8
      col.q(kk, 1) = cam::detail::c_max(real(1.e-10), qv / (real(1.) + qv));
      if (f_qi && f_qc && f_qs) {
        col.q(kk, TT.ixcldliq) = cam::detail::c_max(real(0.), qc / (real(1.) + qv));
        col.q(kk, TT.ixcldice) = cam::detail::c_max(real(0.), (qi_p(i, k) + qs_p(i, k)) / (real(1.) + qv));
      } else if (f_qc && f_qr) {
        col.q(kk, TT.ixcldliq) = real(0.);
        col.q(kk, TT.ixcldice) = real(0.);
        if (t_p(i, k) > real(273.15)) col.q(kk, TT.ixcldliq) = cam::detail::c_max(real(0.), qc / (real(1.) + qv));
        if (t_p(i, k) <= real(273.15)) col.q(kk, TT.ixcldice) = cam::detail::c_max(real(0.), qc / (real(1.) + qv));
      } else if (f_qc && f_qs) {  // f_ice_phy = f_rain_phy = 0 (RL:375-382)
        col.q(kk, TT.ixcldice) = cam::detail::c_max(real(0.), qc / (real(1.) + qv) * real(0.));
        col.q(kk, TT.ixcldliq) = cam::detail::c_max(real(0.), qc / (real(1.) + qv) * (real(1.) - real(0.)) * (real(1.) - real(0.)));
      } else {
        col.q(kk, TT.ixcldliq) = real(0.);
        col.q(kk, TT.ixcldice) = real(0.);
      }
      col.cld(kk) = cldfrac(k, i);  // cldfrac_p (RL:373-378)
    }
    col.landfrac = real(2.) - xland(i);
    col.landm = col.landfrac;
    col.snowh = real(0.001) * snow(i);
    col.icefrac = xice(i);
    for (int mm = 1; mm <= num_months; ++mm)
      for (int k = 1; k <= levsiz; ++k) col.ozmixmj(k, mm) = ozmixm(mm, k, i);
    col.m_psjp = m_ps(i);
    col.m_psjn = m_ps(i);
    for (int n = 1; n <= naer_c; ++n)
      for (int k = 1; k <= paerlev; ++k) {
        col.aerosoljp(k, n) = aerosols[n](k, i);
        col.aerosoljn(k, n) = aerosols[n](k, i);
      }
    {
      const real tsk = skintemp(i);
      const real t2 = tsk * tsk;
      col.lwups = TT.stebol * sfc_emiss(i) * (t2 * t2);  // stebol*EMISS*TSK**4: TSK**4 in REAL
    }
    for (int k = kts; k <= kte + 1; ++k) {  // RC:592-600
      const int kk = kte - k + kts + 1;
      col.pint(kk) = pres2_hyd_p(i, k);
      if (k == kts) col.ps = col.pint(kk);
      col.lnpint(kk) = cam::detail::vlog(plv, col.pint(kk));
    }
    // the column's abstot_3d / absnxt_3d / emstot_3d (RC:603-626 copies them in, RC:683-704 out)
    col.abstot = cam::A2{abstot + nabs * (ii - 1), 1, pverp, 1};
    col.absnxt = cam::A2{absnxt + nnxt * (ii - 1), 1, pver, 1};
    col.emstot = cam::A1{emstot + std::size_t(pverp) * (ii - 1), 1};
    for (int k = kts; k <= kte; ++k) {  // RC:627-638
      const int kk = kte - k + kts;
      col.pmid(kk) = pres_hyd_p(i, k);
      col.lnpmid(kk) = cam::detail::vlog(plv, col.pmid(kk));
      col.lnpint(kk) = cam::detail::vlog(plv, col.pint(kk));
      col.pdel(kk) = col.pint(kk + 1) - col.pint(kk);
      col.t(kk) = t_p(i, k);
      col.zm(kk) = zmid_p(i, k);
    }
    col.param_cldoptics_calc();
    col.asdir = sfc_albedo(i);
    col.asdif = sfc_albedo(i);
    col.aldir = sfc_albedo(i);
    col.aldif = sfc_albedo(i);
    col.radctl(c);
#if defined(CPPMPAS_SINGLE_PRECISION)
    // abstot_3d, absnxt_3d and emstot_3d are REAL (RC:300-305): camrad stores radctl's r8 values in them (RC:683-704)
    // and later calls read them back (RC:603-626), so what persists is each value rounded to binary32; this call's
    // radclwmx has used the r8 values
    if (c.doabsems && dolw) {
      for (std::size_t e = 0; e < nabs; ++e) col.abstot.p[e] = double(real(col.abstot.p[e]));
      for (std::size_t e = 0; e < nnxt; ++e) col.absnxt.p[e] = double(real(col.absnxt.p[e]));
      for (int e = 0; e < pverp; ++e) col.emstot.p[e] = double(real(col.emstot.p[e]));
    }
#endif
    // RC:666-681 and radiation_lw_to_MPAS / radiation_sw_to_MPAS (RL:613-650, RS:714-794): cemiss, taucldc, taucldi
    // (camrad's cemiss_p, taucldc_p, taucldi_p) are copied to no pool
    for (int k = kts; k <= kte; ++k) {
      const int kk = kte - k + kts;
      if (dolw) rthratenlw(k, i) = real(1.e4) * col.qrl(kk) / (TT.cpair * pi_p(i, k));
      if (dosw) rthratensw(k, i) = real(1.e4) * col.qrs(kk) / (TT.cpair * pi_p(i, k));
    }
    if (dosw) {  // RC:706-733 (k = kte+1: kk = 1, the top; k = kts: kk = pverp, the surface)
      swupt(i) = col.fsup(1);
      swuptc(i) = col.fsupc(1);
      swdnt(i) = col.fsdn(1);
      swdntc(i) = col.fsdnc(1);
      swupb(i) = col.fsup(pverp);
      swupbc(i) = col.fsupc(pverp);
      swdnb(i) = col.fsdn(pverp);
      swdnbc(i) = col.fsdnc(pverp);
    }
    if (dolw) {  // RC:735-760
      lwupt(i) = col.flup(1);
      lwuptc(i) = col.flupc(1);
      lwdnt(i) = col.fldn(1);
      lwdntc(i) = col.fldnc(1);
      lwupb(i) = col.flup(pverp);
      lwupbc(i) = col.flupc(pverp);
      lwdnb(i) = col.fldn(pverp);
      lwdnbc(i) = col.fldnc(pverp);
    }
    if (dolw) {  // RC:762-775
      glw(i) = col.flwds;
      lwcf(i) = col.lwcf;
      olrtoa(i) = col.flut;
    }
    if (dosw) {
      gsw(i) = col.fsns;
      swcf(i) = col.swcf;
      coszr(i) = col.coszrs;
    }
  }
};

#if defined(CPPMPAS_USE_CUDA)
// The host's check, before each launch, that every array the column kernel reads or writes through a pointer is
// managed or device memory (core/backend.hpp require_device_visible): the tables (dev_tables and the store the
// CamTables pointers point into), abstot / absnxt / emstot, the ozone and aerosol levels (FP32: the r8 copies pin8 /
// hybi8; FP64: the pools' pin / m_hybi) and every pool view the kernel was given (a null view, one a run without that
// field never reads, is skipped). An array left in host memory is then an Error naming it, not an invalid read in
// the kernel (the FP32 pin8 / hybi8 were std::vectors: radozn's pin read faulted on the GPU).
void check_device_arrays(const CamColumnKernel& K, const cam::CamTables& T) {
  auto req = [](const void* p, const char* what) { gpu::require_device_visible(p, what); };
  auto opt = [](const void* p, const char* what) {
    if (p) gpu::require_device_visible(p, what);
  };
  req(K.T, "camrad: the CAM tables (dev_tables)");
  req(T.ah2onw, "camrad: ah2onw"); req(T.eh2onw, "camrad: eh2onw"); req(T.ah2ow, "camrad: ah2ow");
  req(T.cn_ah2ow, "camrad: cn_ah2ow"); req(T.cn_eh2ow, "camrad: cn_eh2ow"); req(T.ln_ah2ow, "camrad: ln_ah2ow");
  req(T.ln_eh2ow, "camrad: ln_eh2ow");
  req(T.ksul, "camrad: ksul"); req(T.wsul, "camrad: wsul"); req(T.gsul, "camrad: gsul");
  req(T.ksslt, "camrad: ksslt"); req(T.wsslt, "camrad: wsslt"); req(T.gsslt, "camrad: gsslt");
  req(T.kcphil, "camrad: kcphil"); req(T.wcphil, "camrad: wcphil"); req(T.gcphil, "camrad: gcphil");
  req(K.abstot, "camrad: abstot"); req(K.absnxt, "camrad: absnxt"); req(K.emstot, "camrad: emstot");
#if defined(CPPMPAS_SINGLE_PRECISION)
  req(K.pin8, "camrad: pin8 (the r8 pin)");
  req(K.hybi8, "camrad: hybi8 (the r8 m_hybi(:,1))");
#else
  req(K.pin.p, "camrad: pin");
  req(K.m_hybi.p, "camrad: m_hybi");
#endif
  req(K.ozmixm.p, "camrad: ozmixm");
  for (int n = 1; n <= K.naer_c; ++n) req(K.aerosols[n].p, "camrad: aerosols");
  req(K.m_ps.p, "camrad: m_ps");
  opt(K.latCell.p, "camrad: latCell"); opt(K.lonCell.p, "camrad: lonCell"); opt(K.sfc_albedo.p, "camrad: sfc_albedo");
  opt(K.sfc_emiss.p, "camrad: sfc_emiss"); opt(K.skintemp.p, "camrad: skintemp"); opt(K.snow.p, "camrad: snow");
  opt(K.xice.p, "camrad: xice"); opt(K.xland.p, "camrad: xland"); opt(K.cldfrac.p, "camrad: cldfrac");
  opt(K.qv_p.p, "camrad: qv_p"); opt(K.qc_p.p, "camrad: qc_p"); opt(K.qi_p.p, "camrad: qi_p");
  opt(K.qs_p.p, "camrad: qs_p"); opt(K.t_p.p, "camrad: t_p"); opt(K.pres2_hyd_p.p, "camrad: pres2_hyd_p");
  opt(K.pres_hyd_p.p, "camrad: pres_hyd_p"); opt(K.zmid_p.p, "camrad: zmid_p"); opt(K.pi_p.p, "camrad: pi_p");
  for (const auto* v : {&K.rthratenlw, &K.rthratensw, &K.swupt, &K.swuptc, &K.swdnt, &K.swdntc, &K.swupb, &K.swupbc,
                        &K.swdnb, &K.swdnbc, &K.lwupt, &K.lwuptc, &K.lwdnt, &K.lwdntc, &K.lwupb, &K.lwupbc, &K.lwdnb,
                        &K.lwdnbc, &K.glw, &K.lwcf, &K.olrtoa, &K.gsw, &K.swcf, &K.coszr})
    opt(v->p, "camrad: an output pool field");
}
#endif

// camrad (RC:197-787) on its..ite with dolw / dosw; radt in minutes. The values of the call on the host, the columns
// in CamColumnKernel.
void camrad(bool dolw, bool dosw, real xtime_s, real radt, RadiationPools& m, CamPools& cp, const PhysicsVars& v,
            RadiationVars& r, CamRad& cam, const CamFlags& f, int its, int ite) {
  const cam::CamTables& T = cam.tables;
  const int kts = 1, kte = m.nVertLevels;
  const int ncol = ite - its + 1, pver = kte - kts + 1, pverp = pver + 1;
  const int levsiz = m.nOznLevels, num_months = m.nMonths, paerlev = cam.num_aerlevels, naer_c = cam.num_aerosols;
  if (naer_c != cam::naer_all) throw Error("camrad: naer_c-1 ne naer_all");  // RC:398-403
  if (cam.cam_abs_dim1 != 4) throw Error("camrad: cam_abs_dim1 /= 4 (camdim1): radabs writes absnxt(:,:,1:4)");
  if (cam.dev_tables.size() != 1) throw Error("camrad: camradinit has not run");
  if (static_cast<int>(cp.aerosols.size()) != naer_c + 1)
    throw Error("camrad: the aerosols var_array is not 1..naer_c");
  // allocate_radiation_lw / _sw: abstot_p, absnxt_p, emstot_p on the first step of a run (RL:196-201, RS:221-228),
  // zeroed by radiation_lw_from_MPAS / _sw (RL:549-570, RS:651-674)
  const std::size_t nabs = std::size_t(pverp) * pverp, nnxt = std::size_t(pver) * cam.cam_abs_dim1;
  if (xtime_s < real(1.e-12)) {
    cam.abstot.assign(nabs * ncol, real(0.0));
    cam.absnxt.assign(nnxt * ncol, real(0.0));
    cam.emstot.assign(std::size_t(pverp) * ncol, real(0.0));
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
    if (nyrm < 1 || nyrp > cam::cyr) throw Error("camrad: the year is outside 1869-2100 (the co2 data of 1869-2101 hold the year and the next)");
    const double doymodel = yr * real(365.) + r.curr_julday;
    const double doydatam = cam::yrdata[nyrm - 1] * real(365.) + real(1.);
    const double doydatap = cam::yrdata[nyrp - 1] * real(365.) + real(1.);
    const double deltat = doydatap - doydatam;
    const double fact1 = (doydatap - doymodel) / deltat;
    const double fact2 = (doymodel - doydatam) / deltat;
    c.co2vmr = (cam::co2_ppmv[nyrm - 1] * fact1 + cam::co2_ppmv[nyrp - 1] * fact2) * real(1.e-06);
    c.co2mmr = c.co2vmr * T.mwco2 / T.mwdry;
  }
  // RC:436-446: the restart test on the first column (its, kts, kts), abstot_3d(its,kts,kts) == 0 .and. .not.
  // doabsems .and. dolw (the host reads abstot, which the kernels of the earlier calls wrote: physics_driver runs in an
  // AsyncRegion, core/backend.hpp)
  if (dolw && !cam.doabsems) {
#if defined(CPPMPAS_USE_CUDA)
    gpu::synchronize("camrad abstot");
#endif
    if (cam.abstot[0] == real(0.0)) cam.doabsems = true;
  }
  c.doabsems = cam.doabsems;
  // oznint (RC:917-986): the months and factors, the same for every column
  if (num_months != 12) throw Error("camrad: num_months /= 12 (oznint's date_oz has 12 months)");
  oznint_factors(r.curr_julday, c.oz_nm, c.oz_np, c.oz_fact1, c.oz_fact2);
  // get_aerosol (RC:1050-1079): the months and factors
  {
    static constexpr double Mid[12] = {real(16.5), real(46.0), real(75.5), real(106.0), real(136.5), real(167.0), real(197.5), real(228.5), real(259.0), real(289.5), real(320.0), real(350.5)};
    double intJULIAN = r.curr_julday + 1.0;  // JULIAN + 1.0_r8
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
  c.eccf = real(1.);
  const real xtime = xtime_s / real(60.);  // xtime_m (RL / RS): REAL
  real sindec, cosdec;  // SIN(DECLIN), COS(DECLIN): one sincos call before the loop (RC:496-508's object code)
  libm::sincos(declin, &sindec, &cosdec);

  CamColumnKernel K{};
  K.T = cam.dev_tables.data();
  K.c = c;
  K.its = its;
  K.ncol = ncol;
  K.kts = kts;
  K.kte = kte;
  K.pver = pver;
  K.pverp = pverp;
  K.levsiz = levsiz;
  K.num_months = num_months;
  K.paerlev = paerlev;
  K.naer_c = naer_c;
  K.dolw = dolw;
  K.dosw = dosw;
  K.f_qc = f.f_qc;
  K.f_qr = f.f_qr;
  K.f_qi = f.f_qi;
  K.f_qs = f.f_qs;
  K.gmt = r.gmt;
  K.xt24 = std::fmod(xtime + radt * real(0.5), real(1440.));  // MOD (x87 fprem: exact, as fmod)
  K.sindec = sindec;
  K.cosdec = cosdec;
  K.nabs = nabs;
  K.nnxt = nnxt;
  K.abstot = cam.abstot.data();
  K.absnxt = cam.absnxt.data();
  K.emstot = cam.emstot.data();
  K.latCell = m.latCell; K.lonCell = m.lonCell; K.sfc_albedo = m.sfc_albedo; K.sfc_emiss = m.sfc_emiss;
  K.skintemp = m.skintemp; K.snow = m.snow; K.xice = m.xice; K.xland = m.xland;
  K.cldfrac = m.cldfrac; K.pin = m.pin; K.ozmixm = m.ozmixm; K.m_hybi = cp.m_hybi; K.m_ps = cp.m_ps;
  for (int n = 1; n <= naer_c; ++n) K.aerosols[n] = cp.aerosols[n];
#if defined(CPPMPAS_SINGLE_PRECISION)
  {
    // the kernel reads them: FStorage (managed memory in the CUDA build), filled on the host through the iterator
    // constructor, whose block no launch still queued in physics_driver's AsyncRegion uses (core/field.hpp; assign
    // with a fill value would queue a device fill the host writes could precede)
    std::vector<double> p8(static_cast<std::size_t>(levsiz)), h8(static_cast<std::size_t>(paerlev));
    for (int k = 1; k <= levsiz; ++k) p8[std::size_t(k - 1)] = m.pin(k);
    for (int k = 1; k <= paerlev; ++k) h8[std::size_t(k - 1)] = cp.m_hybi(k, 1);
    cam.pin8 = FStorage<double>(p8.begin(), p8.end());
    cam.hybi8 = FStorage<double>(h8.begin(), h8.end());
  }
  K.pin8 = cam.pin8.data();
  K.hybi8 = cam.hybi8.data();
#else
  K.pin8 = K.hybi8 = nullptr;
#endif
  K.qv_p = v.qv_p.cview(); K.qc_p = v.qc_p.cview(); K.qi_p = v.qi_p.cview(); K.qs_p = v.qs_p.cview();
  K.t_p = v.t_p.cview(); K.pres2_hyd_p = v.pres2_hyd_p.cview(); K.pres_hyd_p = v.pres_hyd_p.cview();
  K.zmid_p = v.zmid_p.cview(); K.pi_p = v.pi_p.cview();
  K.rthratenlw = m.rthratenlw; K.rthratensw = m.rthratensw;
  K.swupt = m.swupt; K.swuptc = m.swuptc; K.swdnt = m.swdnt; K.swdntc = m.swdntc;
  K.swupb = m.swupb; K.swupbc = m.swupbc; K.swdnb = m.swdnb; K.swdnbc = m.swdnbc;
  K.lwupt = m.lwupt; K.lwuptc = m.lwuptc; K.lwdnt = m.lwdnt; K.lwdntc = m.lwdntc;
  K.lwupb = m.lwupb; K.lwupbc = m.lwupbc; K.lwdnb = m.lwdnb; K.lwdnbc = m.lwdnbc;
  K.glw = m.glw; K.lwcf = m.lwcf; K.olrtoa = m.olrtoa; K.gsw = m.gsw; K.swcf = m.swcf; K.coszr = m.coszr;
  // the bytes of one column (the Column and its arrays, about 0.3 MB at 55 levels)
  const std::size_t bpc = cam::Column::block_bytes(T, pver, levsiz, num_months, paerlev);
#if defined(CPPMPAS_USE_CUDA)
  check_device_arrays(K, T);
  // one thread per column, each in its bpc bytes of the column work buffer (in chunks of columns when the buffer
  // does not hold every column: core/column_work.hpp)
  column_for(its, ite, bpc, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& w) {
    K(i, w.base + std::size_t(i - w.first) * w.bpc, w.bpc);
  });
#else
  std::vector<double> block((bpc + 7) / 8);
  for (int i = its; i <= ite; ++i) K(i, reinterpret_cast<char*>(block.data()), block.size() * sizeof(double));
#endif
}

}  // namespace cam_detail

void camradinit(const std::string& dir, RadiationPools& m, CamPools& cp, CamRad& cam, int nCells, int nCellsSolve,
                int nVertLevels, int camdim1, std::vector<std::string>& log) {
  cam::camradinit_tables(dir, cam.tables, cam.store);
  // oznini (CI:739-878): init_o3climatology's reading and latitude interpolation, with pin in Pa (CI:822-823)
  init_o3climatology(dir, m, nCells);
  for (int k = 1; k <= m.nOznLevels; ++k) m.pin(k) = m.pin(k) * real(100.);
  // aerosol_init (CI:393-554)
  static constexpr double hybi[29] = {0, real(0.0065700002014637), real(0.0138600002974272), real(0.023089999333024),
                                      real(0.0346900001168251), real(0.0491999983787537), real(0.0672300010919571), real(0.0894500017166138),
                                      real(0.116539999842644), real(0.149159997701645), real(0.187830001115799), real(0.232859998941422),
                                      real(0.284209996461868), real(0.341369986534119), real(0.403340011835098), real(0.468600004911423),
                                      real(0.535290002822876), real(0.601350009441376), real(0.66482001543045), real(0.724009990692139),
                                      real(0.777729988098145), real(0.825269997119904), real(0.866419970989227), real(0.901350021362305),
                                      real(0.930540025234222), real(0.954590022563934), real(0.974179983139038), real(0.990000009536743), 1};
  const int nAerLevels = cam.num_aerlevels;
  if (nAerLevels != 29) throw Error("aerosol_init: nAerLevels (naerlev) /= 29: hybi has 29 levels");
  for (int k = 1; k <= nAerLevels; ++k)
    for (int iCell = 1; iCell <= nCells; ++iCell) cp.m_hybi(k, iCell) = hybi[k - 1];
  const double psurf = real(1.e05);
  for (int iCell = 1; iCell <= nCells; ++iCell) cp.m_ps(iCell) = psurf;
  int max_mxaerl = 0;
  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
    int n = 0;
    for (int k = 1; k <= nVertLevels; ++k)
      if (cp.pressure_base(k, iCell) >= real(9.e04)) n = n + 1;
    max_mxaerl = std::max(max_mxaerl, n);
  }
  // CI:479-480: the maximum over the ranks (mpas_dmpar_max_int); the log line names this rank's own maximum
  cam.tables.mxaerl = par::comm().max_int(max_mxaerl);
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
      const real h = real(1.) - real(hybi[k - 1]);  // 1.-hybi(k): REAL (CI:419, 520-541)
      cp.aerosols[t.idxSUL](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxSSLT](k, iCell) = real(1.e-22) * h;
      cp.aerosols[t.idxDUSTfirst](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxDUSTfirst + 1](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxDUSTfirst + 2](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxDUSTfirst + 3](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxOCPHO](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxBCPHO](k, iCell) = real(1.e-9) * h;
      cp.aerosols[t.idxOCPHI](k, iCell) = real(1.e-7) * h;
      cp.aerosols[t.idxBCPHI](k, iCell) = real(1.e-8) * h;
    }
  }
  cam.cam_abs_dim1 = camdim1;  // MG:713-731
  cam.cam_abs_dim2 = nVertLevels + 1;
  cam.doabsems = false;
  cam.dev_tables.assign(1, cam.tables);  // the column kernel's copy (managed memory in the CUDA build)
}

void driver_radiation_sw_cam(real xtime_s, RadiationPools& m, CamPools& cp, const PhysicsVars& v, RadiationVars& r,
                             CamRad& cam, const CamFlags& f, int its, int ite) {
  if (its != 1) throw Error("driver_radiation_sw: its /= 1");
  if (r.cldfrac_p.ldi != ite) throw Error("driver_radiation_sw: driver_cloudiness has not run");
  cam_detail::camrad(false, true, xtime_s, r.dt_radtsw / real(60.), m, cp, v, r, cam, f, its, ite);  // RS:895, RS:947-996
}

void driver_radiation_lw_cam(real xtime_s, RadiationPools& m, CamPools& cp, const PhysicsVars& v, RadiationVars& r,
                             CamRad& cam, const CamFlags& f, int its, int ite) {
  if (its != 1) throw Error("driver_radiation_lw: its /= 1");
  if (r.cldfrac_p.ldi != ite) throw Error("driver_radiation_lw: driver_cloudiness has not run");
  cam_detail::camrad(true, false, xtime_s, r.dt_radtlw / real(60.), m, cp, v, r, cam, f, its, ite);  // RL:897-950
}

}  // namespace cppmpas::phys
