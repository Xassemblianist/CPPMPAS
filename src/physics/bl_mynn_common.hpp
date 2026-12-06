// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The MYNN PBL's module constants (MMM-physics a4baf7f bl_mynn_subroutines.F90:2-72, module bl_mynn_common, BS), the
// parameters of bl_mynn_subroutines (BS:360-404), bl_mynn_init (bl_mynn.F90:24-122, BM) and the bl_mynn_* options of
// MPAS's mynn_bl_driver (physics_wrf/module_bl_mynn.F, MB). The scheme is physics/bl_mynn.hpp.
#include "core/precision.hpp"

namespace cppmpas::phys::mynn {

// bl_mynn_common (BS:2-72): the host constants bl_mynn_init sets (BM:24-122) and the derived ones
struct Const {
  real cp, cpv, cice, cliq, ep_1, ep_2, grav, karman, p1000mb, r_d, r_v, rvovrd, svp1, svp2, svp3, svpt0, xlf, xls,
      xlv;
  real ep_3, gtr, p608, rcp, t0c, tv0, xlscp, xlvcp;
};
// parameters of bl_mynn_common (BS:53-70)
inline constexpr real tice = real(240.0), tkmin = real(253.0), tref = real(300.0), onethird = real(1.) / real(3.), twothirds = real(2.) / real(3.);
inline constexpr real b1 = real(24.0), b2 = real(15.0), cphh_st = real(5.0), cphm_st = real(5.0), cphh_unst = real(16.0), cphm_unst = real(16.0);
// parameters of bl_mynn_subroutines (BS:360-404); gfortran folds them one correctly rounded operation per node
inline constexpr real pr = real(0.74), g1 = real(0.235), c2 = real(0.729), c3 = real(0.340), c4 = real(0.0), c5 = real(0.2);
inline constexpr real a1 = b1 * (real(1.0) - real(3.0) * g1) / real(6.0);
inline constexpr real c1 = g1 - real(1.0) / (real(3.0) * a1 * real(2.88449914061481660));
inline constexpr real a2 = a1 * (g1 - c1) / (g1 * pr);
inline constexpr real g2 = b2 / b1 * (real(1.0) - c3) + real(2.0) * a1 / b1 * (real(3.0) - real(2.0) * c2);
inline constexpr real cc2 = real(1.0) - c2, cc3 = real(1.0) - c3;
inline constexpr real e1c = real(3.0) * a2 * b2 * cc3, e2c = real(9.0) * a1 * a2 * cc2, e3c = real(9.0) * a2 * a2 * cc2 * (real(1.0) - c5);
inline constexpr real e4c = real(12.0) * a1 * a2 * cc2, e5c = real(6.0) * a1 * a1;
inline constexpr real qmin = real(0.0), zmax = real(1.0), Sqfac = real(3.0);
inline constexpr real gpw = real(5.) / real(3.), qcgmin = real(1.e-8), qkemin = real(1.e-12);
inline constexpr real tliq = real(269.);
inline constexpr real rr2 = real(0.7071068), rrp = real(0.3989423);
inline constexpr real CKmod = real(1.);

// BM:24-122 bl_mynn_init (MPAS passes mpas_atmphys_constants: mpas_atmphys_driver_pbl.F:746-747)
inline Const bl_mynn_init(real con_cp, real con_cpv, real con_cice, real con_cliq, real con_ep1, real con_ep2,
                          real con_grav, real con_karman, real con_p0, real con_rd, real con_rv, real con_svp1,
                          real con_svp2, real con_svp3, real con_svpt0, real con_xlf, real con_xls, real con_xlv) {
  Const c{};
  c.cp = con_cp;  // BM:93-111
  c.cpv = con_cpv;
  c.cliq = con_cliq;
  c.cice = con_cice;
  c.ep_1 = con_ep1;
  c.ep_2 = con_ep2;
  c.grav = con_grav;
  c.karman = con_karman;
  c.p1000mb = con_p0;
  c.r_d = con_rd;
  c.r_v = con_rv;
  c.rvovrd = c.r_v / c.r_d;
  c.svp1 = con_svp1;
  c.svp2 = con_svp2;
  c.svp3 = con_svp3;
  c.svpt0 = con_svpt0;
  c.xlf = con_xlf;
  c.xls = con_xls;
  c.xlv = con_xlv;
  c.ep_3 = real(1.) - c.ep_2;  // BM:114-121
  c.gtr = c.grav / tref;
  c.p608 = c.ep_1;
  c.rcp = c.r_d / c.cp;
  c.t0c = c.svpt0;
  c.tv0 = c.p608 * tref;
  c.xlscp = (c.xlv + c.xlf) / c.cp;
  c.xlvcp = c.xlv / c.cp;
  return c;
}

// The bl_mynn_* options of mynn_bl_driver (physics_wrf/module_bl_mynn.F, MB:286-315: the integer namelist options
// become logicals) and the flags MPAS passes (mpas_atmphys_vars.F: spp_pbl = icloud_bl = 0)
struct Options {
  bool tkeadvect = false;
  int tkebudget = 0, cloudpdf = 2, mixlength = 2, stfunc = 1, topdown = 0, scaleaware = 1, dheat_opt = 1, edmf = 1,
      edmf_dd = 0, edmf_mom = 0, edmf_tke = 0, output = 0, mixscalars = 1, cloudmix = 1, mixqt = 0;
  real closure = real(2.5);
  int icloud_bl = 0, spp_pbl = 0;
  bool do_DAcycling = false;
  // the option values without a verified port, or nullptr (which combinations: check_physics_supported)
  const char* refused() const {
    if (tkebudget != 0 && tkebudget != 1) return "config_mynn_tkebudget not 0 or 1";
    if (cloudpdf != 0 && cloudpdf != 1 && cloudpdf != 2) return "config_mynn_cloudpdf not 0, 1 or 2";
    if (mixlength != 0 && mixlength != 1 && mixlength != 2) return "config_mynn_mixlength not 0, 1 or 2";
    if (stfunc != 0 && stfunc != 1) return "config_mynn_stfunc not 0 or 1";
    if (topdown != 0 && topdown != 1) return "config_mynn_topdown not 0 or 1";
    if (scaleaware != 1 && scaleaware != 0) return "config_mynn_scaleaware not 0 or 1";
    if (dheat_opt != 1 && dheat_opt != 0) return "config_mynn_dheat_opt not 0 or 1";
    if (edmf != 0 && edmf != 1) return "config_mynn_edmf not 0 or 1";
    if (edmf_dd != 0 && edmf_dd != 1) return "config_mynn_edmf_dd not 0 or 1";
    if (edmf_mom != 0 && edmf_mom != 1) return "config_mynn_edmf_mom not 0 or 1";
    if (edmf_tke != 0 && edmf_tke != 1) return "config_mynn_edmf_tke not 0 or 1";
    if (output != 0 && output != 1) return "config_mynn_edmf_output not 0 or 1";
    if (mixscalars != 0 && mixscalars != 1) return "config_mynn_mixscalars not 0 or 1";
    if (cloudmix != 0 && cloudmix != 1) return "config_mynn_mixclouds not 0 or 1";
    if (mixqt != 0 && mixqt != 1) return "config_mynn_mixqt not 0 or 1";
    if (closure != real(2.0) && closure != real(2.5) && closure != real(3.0)) return "config_mynn_closure not 2.0, 2.5 or 3.0";
    if (icloud_bl != 0) return "icloud_bl /= 0";
    if (spp_pbl != 0) return "spp_pbl /= 0";
    return nullptr;
  }
};

}  // namespace cppmpas::phys::mynn
