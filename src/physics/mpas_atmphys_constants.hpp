// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The constants of MPAS-Atmosphere's physics: src/framework/mpas_constants.F:46-51 (rgas, rv, cp, rvord, gravity)
// and src/core_atmosphere/physics/mpas_atmphys_constants.F:37-84 (R_d => rgas). With -fdefault-real-8 every literal
// and parameter is a double, and gfortran folds the parameter expressions one correctly rounded operation per node,
// as the constexpr expressions below.
#include "core/precision.hpp"

namespace cppmpas::physics_constants {

constexpr real rgas = real(287.0);              // mpas_constants.F:47
constexpr real rv = real(461.6);                // :48
constexpr real cp = real(7.0) * rgas / real(2.0);     // :50
constexpr real rvord = rv / rgas;         // :51
constexpr real gravity = real(9.80616);         // :46
constexpr real pii = real(3.141592653589793);    // :43

constexpr real R_d = rgas;                // mpas_atmphys_constants.F:11
constexpr real P0 = real(100000.);              // :40
constexpr real R_v = real(461.6);               // :42
constexpr real ep_1 = R_v / R_d - real(1.);     // :43
constexpr real ep_2 = R_d / R_v;          // :44
constexpr real cpv = real(4.) * R_v;            // :45
constexpr real rdg = R_d / gravity;       // :46
constexpr real rcp = R_d / cp;            // :47
constexpr real rcv = R_d / (cp - R_d);    // :48
constexpr real rho_a = real(1.28);              // :50
constexpr real rho_r = real(1000.0);            // :51
constexpr real rho_s = real(100.0);             // :52
constexpr real rho_w = real(1000.0);            // :53
constexpr real svp1 = real(0.6112);             // :55
constexpr real svp2 = real(17.67);              // :56
constexpr real svp3 = real(29.65);              // :57
constexpr real svpt0 = real(273.15);            // :58
constexpr real xlv = real(2.50e6);              // :60
constexpr real xlf = real(3.50e5);              // :61
constexpr real xls = xlv + xlf;           // :62
constexpr real xlv0 = real(3.15e6);             // :64
constexpr real xlv1 = real(2370.);              // :65
constexpr real xls0 = real(2.905e6);            // :66
constexpr real xls1 = real(259.532);            // :67
constexpr real karman = real(0.4);              // :69
constexpr real stbolt = real(5.67051e-8);       // :71
constexpr real cliq = real(4190.);              // :73
constexpr real cice = real(2106.);              // :74
constexpr real epsilon = real(1.e-15);          // :75
constexpr real psat = real(610.78);             // :76
constexpr real re_qc_bg = real(2.49e-6);        // :78
constexpr real re_qi_bg = real(4.99e-6);        // :79
constexpr real re_qs_bg = real(9.99e-6);        // :80
constexpr real re_qc_max = real(50.e-6);        // :82
constexpr real re_qi_max = real(125.e-6);       // :83
constexpr real re_qs_max = real(999.e-6);       // :84

}  // namespace cppmpas::physics_constants
