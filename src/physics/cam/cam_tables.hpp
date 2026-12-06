// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The module variables of MPAS-Atmosphere v8.4.2's CAM radiation (physics_wrf/module_ra_cam_support.F, CS; and the
// DATA of physics_wrf/module_ra_cam.F, RC) after camradinit (physics/mpas_atmphys_camrad_init.F, CI): the constants
// of radini (CI:156-249), radaeini (CI:252-390: CAM_ABS_DATA.DBL and the saturation table estblh2o), esinti / gestbl
// (CS:2780-2962: estbl), aerosol_init (CI:393-554: mxaerl and the aerosol indices) and aer_optics_initialize
// (CI:557-736: CAM_AEROPT_DATA.DBL and the optics tables on the 1000-point humidity grid).
// r8 = R8KIND = 8: every CAM variable is a double, whatever MPAS's RKIND.
// CamTables is trivially copyable: the large tables are pointers into a CamTableStore (managed memory in the CUDA
// build), so the CUDA build keeps one copy of the struct in managed memory for the column kernel (CamRad::dev_tables).
#include <cstddef>
#include <string>

#include "core/backend.hpp"
#include "core/field.hpp"
#include "core/precision.hpp"

namespace cppmpas::phys::cam {

// CS:57-100, 165-176, 244-253
inline constexpr int nbands = 2;
inline constexpr int naer_all = 12;
inline constexpr int naer = 10;
inline constexpr int bnd_nbr_LW = 7;
inline constexpr int ndstsz = 4;
inline constexpr int numDUST = 4;
inline constexpr int numCARBON = 4;
inline constexpr int n_u = 25, n_p = 10, n_tp = 10, n_te = 21, n_rh = 7;
inline constexpr int ntemp = 192;
inline constexpr int plenest = 250;
inline constexpr int idxVIS = 8;
inline constexpr int nrh = 1000;
inline constexpr int nspint = 19;
inline constexpr double min_tp_h2o = real(160.0), max_tp_h2o = real(349.999999), dtp_h2o = real(21.111111111111);
inline constexpr double min_te_h2o = -real(120.0), max_te_h2o = real(79.999999), dte_h2o = real(10.0);
inline constexpr double min_rh_h2o = real(0.0), max_rh_h2o = real(1.19999999), drh_h2o = real(0.2);
inline constexpr double min_lu_h2o = -real(8.0), min_u_h2o = real(1.0e-8), max_lu_h2o = real(3.9999999), dlu_h2o = real(0.5);
inline constexpr double min_lp_h2o = -real(3.0), min_p_h2o = real(1.0e-3), max_lp_h2o = -real(0.0000001), dlp_h2o = real(0.3333333333333);
// CS:116-121 (abs_cff_mss_aer, used only with strat_volcanic, which is .false.)
// CS:194-209 coefh(2,4), coefj(3,2), coefk(3,2) in Fortran order
inline constexpr double coefh[4][2] = {{real(5.46557e+01), -real(7.30387e-02)}, {real(1.09311e+02), -real(1.46077e-01)},
                                       {real(5.11479e+01), -real(6.82615e-02)}, {real(1.02296e+02), -real(1.36523e-01)}};
inline constexpr double coefj[2][3] = {{real(2.82096e-02), real(2.47836e-04), real(1.16904e-06)}, {real(9.27379e-02), real(8.04454e-04), real(6.88844e-06)}};
inline constexpr double coefk[2][3] = {{real(2.48852e-01), real(2.09667e-03), real(2.60377e-06)}, {real(1.03594e+00), real(6.58620e-03), real(4.04456e-06)}};
// CS:224-235 fat(o_fa,nbands), fet(o_fe,nbands)
inline constexpr double fat[2][6] = {
    {-real(1.06665373E-01), real(2.90617375E-02), -real(2.70642049E-04), real(1.07595511E-06), -real(1.97419681E-09), real(1.37763374E-12)},
    {real(1.10666537E+00), -real(2.90617375E-02), real(2.70642049E-04), -real(1.07595511E-06), real(1.97419681E-09), -real(1.37763374E-12)}};
inline constexpr double fet[2][6] = {
    {real(3.46148163E-01), real(1.51240299E-02), -real(1.21846479E-04), real(4.04970123E-07), -real(6.15368936E-10), real(3.52415071E-13)},
    {real(6.53851837E-01), -real(1.51240299E-02), real(1.21846479E-04), -real(4.04970123E-07), real(6.15368936E-10), -real(3.52415071E-13)}};
// CS:303-307 (the trace gas volume mixing ratios; co2vmr is overwritten by every camrad call, RC:426-427)
inline constexpr double n2ovmr = real(0.311e-6), ch4vmr = real(1.714e-6), f11vmr = real(0.280e-9), f12vmr = real(0.503e-9);
// CS:310-344: yrdata and co2 (ppmv) for 1869..2101
inline constexpr int cyr = 233;
extern const int yrdata[cyr];
extern const double co2_ppmv[cyr];
// CS:364-383: retab (reitab)
extern const double retab[95];

// The tables and scalars camradinit leaves in the modules, read by every camrad call.
struct CamTables {
  // radini (CI:156-249)
  double gravit = 0, rga = 0, gravmks = 0, cpair = 0, epsilo = 0, sslp = 0, stebol = 0, rgsslp = 0, dpfo3 = 0,
         dpfco2 = 0, dayspy = 0, pie = 0, cplos = 0, cplol = 0;
  int ntoplw = 1;
  // camradinit (CI:70-153)
  double mwdry = 0, mwco2 = 0, mwh2o = 0, mwch4 = 0, mwn2o = 0, mwf11 = 0, mwf12 = 0, cappa = 0, rair = 0,
         r_universal = 0, latvap = 0, latice = 0, zvir = 0;
  int ixcldliq = 2, ixcldice = 3;
  // radaeini (CI:252-390)
  double p0 = 0, amd = 0, amco2 = 0, c16 = 0, c17 = 0, c26 = 0, c27 = 0, c28 = 0, c29 = 0, c30 = 0, c31 = 0;
  double fwcoef = 0, fwc1 = 0, fwc2 = 0, fc1 = 0;
  // ah2onw, eh2onw, ah2ow, cn_ah2ow, cn_eh2ow, ln_ah2ow, ln_eh2ow (n_p, n_tp, n_u, n_te, n_rh), Fortran order
  // (CamTableStore::h2o)
  const double *ah2onw = nullptr, *eh2onw = nullptr, *ah2ow = nullptr, *cn_ah2ow = nullptr, *cn_eh2ow = nullptr,
               *ln_ah2ow = nullptr, *ln_eh2ow = nullptr;
  double estblh2o[ntemp + 1] = {};  // estblh2o(0:ntemp): module array, 0 where radaeini does not set it
  // gestbl (CS:2831-2962)
  double tmin = 0, tmax = 0, epsqs = 0, tmelt = 0;
  double estbl[plenest] = {};
  double pcf[6] = {};
  // aerosol_init (CI:393-554)
  int mxaerl = 0;
  int idxSUL = 0, idxSSLT = 0, idxDUSTfirst = 0, idxCARBONfirst = 0, idxOCPHO = 0, idxBCPHO = 0, idxOCPHI = 0,
      idxBCPHI = 0, idxBG = 0, idxVOLC = 0;
  // aer_optics_initialize (CI:557-736): (nrh, nspint) tables in Fortran order (CamTableStore::opt), the (nspint)
  // and (ndstsz, nspint) ones
  const double *ksul = nullptr, *wsul = nullptr, *gsul = nullptr, *ksslt = nullptr, *wsslt = nullptr, *gsslt = nullptr,
               *kcphil = nullptr, *wcphil = nullptr, *gcphil = nullptr;
  double kbg[nspint] = {}, wbg[nspint] = {}, gbg[nspint] = {};
  double kcphob[nspint] = {}, wcphob[nspint] = {}, gcphob[nspint] = {};
  double kcb[nspint] = {}, wcb[nspint] = {}, gcb[nspint] = {};
  double kvolc[nspint] = {}, wvolc[nspint] = {}, gvolc[nspint] = {};
  double kdst[nspint][ndstsz] = {}, wdst[nspint][ndstsz] = {}, gdst[nspint][ndstsz] = {};
  // retab (CS:364-383) for reitab: the module DATA, copied here for the device
  double retab[95] = {};

  // ah2onw(ip, itp, iu, ite, irh) and its kin, 1-based
  static CPPMPAS_HD std::size_t ix5(int ip, int itp, int iu, int ite, int irh) {
    return std::size_t(ip - 1) +
           std::size_t(n_p) * (std::size_t(itp - 1) +
                               std::size_t(n_tp) * (std::size_t(iu - 1) +
                                                    std::size_t(n_u) * (std::size_t(ite - 1) + std::size_t(n_te) * (irh - 1))));
  }
  CPPMPAS_HD double estblf(double td) const;  // CS:3091-3107
};

// The storage of CamTables' large tables: h2o = the seven (n_p, n_tp, n_u, n_te, n_rh) tables one after another,
// opt = the nine (nrh, nspint) ones
struct CamTableStore {
  FStorage<double> h2o, opt;
};
inline constexpr std::size_t n_h2o = std::size_t(n_p) * n_tp * n_u * n_te * n_rh;
inline constexpr std::size_t n_opt = std::size_t(nrh) * nspint;

// camradinit's tables (CI:70-153 without oznini and the pool fields of aerosol_init): reads CAM_ABS_DATA.DBL and
// CAM_AEROPT_DATA.DBL from dir into store, t's pointers into it; mxaerl and the aerosol indices are set by
// cam_aerosol_init.
void camradinit_tables(const std::string& dir, CamTables& t, CamTableStore& store);

// gffgch (CS:2964-3089): the saturation vapour pressure over water (itype = 0) or ice (itype = 1, or < 0: the
// transition range -itype); tmelt as the module's
void gffgch(double t, double& es, int& itype, double tmelt);

// the aerosol optics' interpolations of CS:2391-2481 on a grid x(1:n)
double exp_interpol(const double* x, const double* f, double y, int n);
double lin_interpol(const double* x, const double* f, double y, int n);

}  // namespace cppmpas::phys::cam
