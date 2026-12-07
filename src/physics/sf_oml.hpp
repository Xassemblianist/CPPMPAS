// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// physics/physics_wrf/module_sf_oml.F (MPAS v8.4.2, 162 lines; SO): OML1D, the 1-d ocean mixed layer of one water
// column (Pollard, Rhines and Thompson 1973), statement by statement.
//
// The reference build compiles the file with gfortran -O3 -fdefault-real-8 -fdefault-double-8: every REAL and every
// literal is a double, the arithmetic is scalar SSE2 with no FMA and no reassociation, and the locals rhoair = 1.,
// rhowater = 1000. and cwater = 4200. are constants gfortran propagates: rhoair/rhowater folds to the double nearest
// 1/1000 (written below as rhoair / rhowater of constexpr doubles, the same IEEE division) and rhowater*cwater to
// 4200000. (exact). tml*tml*tml*tml is evaluated left to right, as written. The MAX calls (SO:76, 117, 126) never see
// a NaN or a +0/-0 tie in a run (1.e-6 and tmoml are non-zero; hsqrd's MAX only feeds sqrt, and a -0. there gives
// h = -0. < hold, so h = hold): any operand order gives the same double; sel_gt keeps the selection the CPU's on the
// GPU (core/minmax.hpp).
#include "core/backend.hpp"
#include "core/minmax.hpp"
#include "core/precision.hpp"

#include <cmath>

namespace cppmpas::phys::sfoml {

// SO:9-160. tml, h, huml, hvml and tsk are INTENT(INOUT); the rest are inputs. f is the Coriolis parameter, g gravity,
// dt the time step (dt_pbl), stbolt the Stefan-Boltzmann constant.
CPPMPAS_HD inline void oml1d(real& tml, real t0ml, real& h, real h0, real& huml, real& hvml, real& tsk, real hfx,
                             real lh, real gsw, real glw, real tmoml, real uair, real vair, real ust, real f,
                             real emiss, real stbolt, real g, real dt, real oml_gamma, real oml_relaxation_time) {
  constexpr real rhoair = real(1.), rhowater = real(1000.), cwater = real(4200.);  // SO:64-66
  const real hu1 = huml;                                                            // SO:62-63
  const real hv1 = hvml;
  const real Gam = oml_gamma;  // SO:68
  const real alp = sel_gt((tml - real(273.15)) * real(1.e-5), real(1.e-6));  // SO:76 max((tml-273.15)*1.e-5, 1.e-6)
  const real BV2 = alp * g * Gam;                                             // SO:77
  const real thp = t0ml - Gam * (h - h0);                                     // SO:78
  const real A1 = (tml - thp) * h - real(0.5) * Gam * h * h;                  // SO:79
  // SO:80-86: u, v of the old layer are never read after SO:130-135 sets them again

  // SO:90
  const real q = (-hfx - lh + gsw + glw * emiss - stbolt * emiss * tml * tml * tml * tml) / (rhowater * cwater);
  real wspd = std::sqrt(uair * uair + vair * vair);  // SO:92
  if (CPPMPAS_LT32(wspd, real(1.e-10))) wspd = real(1.e-10);      // SO:93-96
  const real ust2 = real(0.5) * ust;                 // SO:100
  const real tauxair = ust2 * ust2 * uair / wspd;    // SO:101
  const real taux = rhoair / rhowater * tauxair;     // SO:102
  const real tauyair = ust2 * ust2 * vair / wspd;    // SO:103
  const real tauy = rhoair / rhowater * tauyair;     // SO:104
  // SO:105-107: forward-backward Coriolis force
  const real hu2 = hu1 + dt * (f * hv1 + taux);
  const real hv2 = hv1 + dt * (-f * hu2 + tauy);
  const real A2 = A1 + q * dt;  // SO:109

  huml = hu2;  // SO:111-112
  hvml = hv2;

  const real hold = h;                                                                       // SO:114
  const real B2 = hu2 * hu2 + hv2 * hv2;                                                     // SO:115
  const real hsqrd = -A2 / Gam + std::sqrt(A2 * A2 / (Gam * Gam) + real(2.) * B2 / BV2);     // SO:116
  h = std::sqrt(sel_gt(hsqrd, real(0.0)));                                                   // SO:117
  if (h < hold) h = hold;                                                                    // SO:119

  if (tml >= tmoml && h != real(0.)) {  // SO:122-136
    if (tml >= tmoml)
      tml = sel_gt(t0ml - Gam * (h - h0) + real(0.5) * Gam * h + A2 / h, tmoml);  // SO:126
    else
      tml = tmoml;
    // SO:130-131: u = hu2/h, v = hv2/h are never read
  } else {
    tml = t0ml;  // SO:133
  }

  if (oml_relaxation_time > real(0.)) {  // SO:140-145
    tml = tml - (tml - t0ml) * dt / oml_relaxation_time;
    h = h - (h - h0) * dt / oml_relaxation_time;
    huml = huml - huml * dt / oml_relaxation_time;
    hvml = hvml - hvml * dt / oml_relaxation_time;
  }

  tsk = tml;  // SO:147
}

}  // namespace cppmpas::phys::sfoml
