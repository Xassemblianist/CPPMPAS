// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The time-dependent lower boundary of MPAS-Atmosphere's physics, statement by statement, from
// physics/mpas_atmphys_update_surface.F (US):
//  * physics_update_sst (US:114-326): the SST and sea-ice update after the 'surface' stream is read, with the
//    re-initialisation of the cells whose sea ice appears or disappears (land-use and soil categories, deep-soil and
//    soil temperatures, soil moisture, snow, albedo and emissivity);
//  * physics_update_sstskin (US:329-464): the diurnal cycle of the skin SST (cool skin and warm layer);
//  * physics_update_deepsoiltemp (US:467-568): the lagged deep-soil temperature.
// physics_timetracker (mpas_atmphys_manager.F:239-254) calls them; physics_update_surface (US:54-111) is in
// physics/mpas_atmphys_landuse.hpp. One rank: nCellsSolve = nCells. The arrays are the Registry pools'
// (io/registry_pools.hpp). The routines run on the host (FArray storage is managed memory in the CUDA build, and the
// device is idle between the kernels of the step).
#include "io/registry_pools.hpp"

namespace cppmpas::phys {

// US:114-326. xice_threshold: mpas_atmphys_manager.F:740-744.
void physics_update_sst(bool config_frac_seaice, real xice_threshold, int nCellsSolve, RegistryPools& p);

// US:329-464. dt: dt_dyn.
void physics_update_sstskin(real dt, int nCellsSolve, RegistryPools& p);

// US:467-568. julian_in: curr_julday of physics_timetracker (mpas_atmphys_manager.F:203-206), LeapYear its
// isLeapYear(year).
void physics_update_deepsoiltemp(bool LeapYear, real dt, real julian_in, int nCellsSolve, RegistryPools& p);

// The update physics_update_deepsoiltemp makes at a step (US:525-561): 0 none, 1 the end of a day (a step within dt/2
// of midnight), 2 the end of the year (that step in the last dt/2 of the year's last day, yrday - julian <= 1).
int deepsoiltemp_update_kind(bool LeapYear, real dt, real julian_in);

}  // namespace cppmpas::phys
