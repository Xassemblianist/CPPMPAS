// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Helpers shared by the CAM column routines (cam_lw.cpp, cam_sw.cpp, cam_rad.cpp).
#include "core/backend.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"

namespace cppmpas::phys::cam::detail {

// Integer MIN / MAX (host and device)
CPPMPAS_HD inline int i_min(int a, int b) { return a < b ? a : b; }
CPPMPAS_HD inline int i_max(int a, int b) { return a > b ? a : b; }

// Fortran MIN / MAX of two reals: gfortran's minsd / maxsd (core/minmax.hpp)
CPPMPAS_HD inline double c_min(double a, double b) { return sel_lt(a, b); }
CPPMPAS_HD inline double c_max(double a, double b) { return sel_gt(a, b); }

// A libm call in a loop over the columns that gfortran vectorises (lv: the column's lane bit) or does not
CPPMPAS_HD inline double vexp(bool lv, double x) { return lv ? libm::mvec_exp(x) : libm::exp(x); }
CPPMPAS_HD inline double vlog(bool lv, double x) { return lv ? libm::mvec_log(x) : libm::log(x); }
CPPMPAS_HD inline double vpow(bool lv, double x, double y) { return lv ? libm::mvec_pow(x, y) : libm::pow(x, y); }
CPPMPAS_HD inline double vcos(bool lv, double x) { return lv ? libm::mvec_cos(x) : libm::cos(x); }

// w<p><tp>_<te><rh> of the h2o look-up (p: 0 wp, 1 wp1; tp: 0 wtp, 1 wtp1; te: 0 wte, 1 wte1; rh: 0 wrh, 1 wrh1)
struct H2oWeights {
  double w[2][2][2][2];
};
CPPMPAS_HD H2oWeights h2o_weights(double wtp, double wtp1, double wte, double wte1, double wrh, double wrh1, double wp,
                                  double wp1);
CPPMPAS_HD double h2o_table_sum(const double* tab, int ip, int ip1, int itp, int itp1, int iu, int iu1, int ite,
                                int ite1, int irh, int irh1, const H2oWeights& w, double wu, double wu1);

}  // namespace cppmpas::phys::cam::detail
