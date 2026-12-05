// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Kain-Fritsch's lookup tables (module_cu_kfeta.F:7-11, TTAB, QSTAB, THE0K, ALU, RDPR, RDTHK, PLUTOP) and KF_LUTAB
// (module_cu_kfeta.F:2855-2982), which MPAS's init_convection calls with svp1, svp2, svp3, svpt0
// (mpas_atmphys_driver_convection.F:396). CPPWRF's (commit 0ba7a75, src/phys/cu_kf/kf_tables.hpp and kf_tables.cpp,
// last changed in e184a72; SHARED_WITH_CPPWRF.md), copied unchanged except the namespace: MPAS's
// KF_LUTAB is WRF 4.8.0's text (diff: comments only), and its -O3 object calls the scalar exp@plt, pow@plt and log@plt
// (no libmvec, no FMA; module_cu_kfeta.F:2916-2979 in a -g build), as CPPWRF's port does.
#include <cstddef>

namespace cppmpas::phys::cu_kf {

inline constexpr int KFNT = 250;
inline constexpr int KFNP = 220;
inline constexpr int KFNALU = 200;

template <typename T>
struct KFTables {
  T rdpr;
  T rdthk;
  T plutop;
  T the0k[KFNP];
  T alu[KFNALU];
  // ttab[kp][it] matches Fortran TTAB(it, kp) in binary memory layout
  T ttab[KFNP][KFNT];
  T qstab[KFNP][KFNT];
};

// KF_LUTAB(SVP1, SVP2, SVP3, SVPT0) in MPAS's working precision (double and float instantiated)
template <typename T>
void init_kf_tables(KFTables<T>& tables, T svp1, T svp2, T svp3, T svpt0);

}  // namespace cppmpas::phys::cu_kf
