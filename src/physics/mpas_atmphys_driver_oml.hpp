// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// physics/mpas_atmphys_driver_oml.F (MPAS v8.4.2, 152 lines; DO): driver_oml1d, the 1-d ocean mixed layer of every
// water cell (xland > 1.5) after the surface layer and before the land surface (mpas_atmphys_driver.F:279-280), and
// its initialisation in physics_init (mpas_atmphys_init.F:346-380, physics_init_oml1d below). The column is
// physics/sf_oml.hpp (module_sf_oml.F). One kernel, one thread per cell, as the surface-layer and LSM drivers.
#include "core/field.hpp"
#include "core/precision.hpp"
#include "io/registry_pools.hpp"

namespace cppmpas::phys {

struct OmlPools {
  // diag_physics: the mixed layer's state and initial state (DO:96-102)
  FView<real> t_oml, h_oml, hu_oml, hv_oml;
  FView<const real> t_oml_initial, t_oml_200m_initial, h_oml_initial;
  // diag_physics fluxes after the surface layer (DO:105-110); sfc_input (DO:112-114)
  FView<const real> hfx, lh, gsw, glw, sfc_emiss, ust, xland;
  FView<real> sst, skintemp;
  // diag (DO:116-117): the lowest level of the reconstructed wind; mesh (DO:119)
  FView<const real> uReconstructZonal, uReconstructMeridional, latCell;
};

// The pools' arrays for driver_oml1d.
OmlPools oml_pools(RegistryPools& p, const FArray<real>& uReconstructZonal, const FArray<real>& uReconstructMeridional,
                   const FArray<real>& latCell);

// DO:42-148 with config_oml1d = true (the caller tests it, DR:280). dt_pbl: mpas_atmphys_vars.F.
void driver_oml1d(const OmlPools& q, int nCellsSolve, real dt_pbl, real oml_gamma, real oml_relaxation_time);

// mpas_atmphys_init.F:346-380 (config_oml1d = true; the caller tests it): on a cold start t_oml and t_oml_initial
// from sst; with config_oml_hml0 > 0 the constant depth, zero transports and sst - 5 K below.
void physics_init_oml1d(bool config_do_restart, real config_oml_hml0, int nCellsSolve, RegistryPools& p);

}  // namespace cppmpas::phys
