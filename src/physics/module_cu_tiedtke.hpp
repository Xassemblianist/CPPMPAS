// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS-Atmosphere's Tiedtke wrapper cu_tiedtke (physics/physics_wrf/module_cu_tiedtke.F:134-475, TK, -Dmpas) for the
// row j = 1 of cells its..ite: zi and zl (TK:346-367; the top zl(kte) = 2 zi(kte) - zl(kte-1), not from dz8w), slimsk
// (TK:369-372), the vertical velocity in pressure units and the flipped column (TK:374-408: q1b / q1bl = 0 when
// itimestep = 1, driver_convection's initflag), sig1 = znu of every column (TK:410-416), evap = qfx (TK:428-430),
// tiecnv (TK:432-433; physics/cu_tiedtke.hpp, the kernel shared with CPPWRF) and the tendencies (TK:435-470).
//
// MPAS calls tiecnv once for the row (lq = im = ite - its + 1 columns); the columns are independent except for
// cumastr_new's "if (icum == 0) return" (TK:1004) and the 2-lane exp of tiecnv's conversion loop (cu_tiedtke.hpp):
// one kernel computes each column's icum after the first cloud ascent (tiedtke_first_ascent), the host takes the
// row's OR, and a second kernel runs tiecnv on each column with it, the column's lane from CPPWRF's lane rule.
//
// Reference object code (TK compiled standalone with the reference flags, -Dmpas): cu_tiedtke calls no libm
// function; no FMA, no ymm register.
// Refused: kts /= 1, its /= 1, fewer than 12 levels (cumastr_new's ktop0 = max(12, kctop) reads paph(ktop0 + 1),
// TK:1064-1079) or more than cu_tiedtke::kMaxLevels, stepcu < 1; at run time a cloud top at level 3 or above or a
// cloud base at level 2 (TK indexes level 0 there, cu_tiedtke.hpp).
#include "core/precision.hpp"
#include "physics/mpas_atmphys_interface.hpp"

namespace cppmpas::phys {

// The arguments of cu_tiedtke (TK:134-160): kernel views of (ims:ime, kms:kme) and (ims:ime, jms:jme) arrays of
// mpas_atmphys_vars (trivially copyable, captured by the column kernels)
struct TiedtkeArgs {
  real dt = 0;
  int itimestep = 0, stepcu = 1;  // itimestep: driver_convection's initflag (CV:476-478)
  PView raincv, pratec;
  PCView qfx, xland;
  PCView u3d, v3d, w, t3d, qv3d, qc3d, qi3d, pi3d, rho3d, qvften, qvpblten, dz8w, pcps, p8w, znu;
  bool f_qc = true, f_qi = true;
  PView rthcuten, rqvcuten, rqccuten, rqicuten, rucuten, rvcuten;
  // mpas_atmphys_constants (TK:26-34): R_d, R_v, cp, xlv, xls, xlf, gravity
  real rd = 0, rv = 0, cp = 0, xlv = 0, xls = 0, xlf = 0, g = 0;
  int kts = 1, kte = 0;
};

// TK:134-475 on its..ite, j = 1
// (named run_cu_tiedtke: cu_tiedtke is the kernel's namespace, physics/cu_tiedtke.hpp)
void run_cu_tiedtke(const TiedtkeArgs& a, int its, int ite);

}  // namespace cppmpas::phys
