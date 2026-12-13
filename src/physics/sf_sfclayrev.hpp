// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The revised MM5 surface layer (MMM-physics sf_sfclayrev.F90, pinned commit a4baf7f): sf_sfclayrev_init's tables and
// sf_sfclayrev_run for one point, the scheme of CPPWRF (commit 7fac5bf, src/phys/sf_sfclayrev/sfclayrev.hpp lines
// 14-763, last changed in f9299dd): SFClayRevTables, the similarity functions, zolri / zolri2, depth_dependent_z0,
// init_sfclayrev_tables and SFClayRevKernel. Shared with CPPWRF (SHARED_WITH_CPPWRF.md).
//
// Source comparison: MPAS v8.4.2 builds the scheme from MMM-physics a4baf7f; its sf_sfclayrev.F90 is WRF 4.8.0's
// phys/physics_mmm/sf_sfclayrev.F90 (the file CPPWRF ported) without WRF's turbulent orographic form drag option
// (if_kim_tofd, varf, tofd_factor and cf, added in WRF in 2025). CPPWRF's kernel with kim_tofd = false is the MPAS
// code: cf = 0 and cd / cda = x + 0 = x for the non-negative x of the squares; ust takes the else branch. MPAS's
// wrapper physics_wrf/module_sf_sfclayrev.F and sf_sfclayrev_pre.F only copy (i, j) arrays to its..ite columns and
// level kts.
//
// MPAS parameters (gfortran -O3 vectorises more loops than WRF's -O2 -ftree-vectorize):
//  * thcon_lanes of SFClayRevKernel: loop 30 (sf_sfclayrev.F90:255-264), thcon = (p1000mb*0.001/pl)**rovcp, is a
//    libmvec loop in MPAS (_ZGVbN2vv_pow at line 258) and scalar in WRF; loop 5 (line 230, thgb) is vectorised in
//    both (CPPWRF's vm::pow). The rule of both is CPPWRF's lane(i, n): pairs of i from its, scalar pow for an odd last
//    i and a 1-trip loop (the vector loops are entered behind overlap tests of the wrapper's local its..ite copies,
//    which never overlap). MPAS calls the kernel with i = column - its and nx = ite - its + 1.
//  * init_sfclayrev_tables_o3: sf_sfclayrev_init (sf_sfclayrev.F90:39-49) is one vector loop in MPAS. n = 0 is peeled
//    and constant-folded (psim_stab(0) = psih_stab(0) = -6.1*log(1) and -5.3*log(1), -0.0; psim_unstab(0) =
//    psih_unstab(0) = +0.0: the values the scalar formulas give), n = 1..1000 run as 250 iterations of 4 lanes
//    (two 2-lane calls per operation): _ZGVbN2vv_pow, _ZGVbN2v_log and _ZGVbN2v_atan, and sqrtpd for
//    (1.-16.*zolf)**.5 (line 1021: the vectoriser's pow(x, 0.5) -> sqrt); no scalar libm call. WRF's table loop is
//    scalar (CPPWRF's init_sfclayrev_tables).
//    CPU vendor: of these lanes only _ZGVbN2v_log depends on the hardware (rcpps, whose bits Intel and AMD define
//    differently; libm.hpp mvec_log holds Intel's table). pow (libmvec's own reciprocal table), atan and the scalar
//    calls do not. The tables, and so every psim / psih, need the AMD rcpps table of the reference runners.
// Object code: sf_sfclayrev.F90 compiled standalone with the reference flags (gfortran 14.2.0 -O3
// -ffree-line-length-none -fconvert=big-endian -ffree-form -fdefault-real-8 -fdefault-double-8) is
// instruction-identical to the reference executable's (bin/atmosphere_model, sha256 524a1cf4...:
// sf_sfclayrev_run 10063 instructions, sf_sfclayrev_init, zolri, zolri2.isra.0, psim_unstable_full.isra.0,
// psih_unstable_full.isra.0); with -g the libmvec calls map to lines 230, 258 (run) and 989-1025 (init). No FMA, no
// ymm register. Every other libm call of sf_sfclayrev_run is scalar (exp, log, pow, and the inlined
// psim/psih_stable_full).
//
// The code is CPPWRF's, copied unchanged except CPPWRF_HD spelled CPPMPAS_HD, libm:: resolving to cppmpas::libm
// (core/libm.hpp), View2 / c_min / c_max from bl_ysu.hpp (CPPWRF's), and the MPAS parameter / variant marked
// "MPAS parameter". tests/pbl_column checks it against MPAS's own code built with the reference flags.
#include <algorithm>
#include <cassert>
#include <cmath>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/bl_ysu.hpp"

namespace cppmpas::phys::sfclayrev {

using ysu::c_max;
using ysu::c_min;
using ysu::View2;

// CPPWRF's lane rule (CPPWRF 7fac5bf src/core/backend.hpp:197-201): libmvec's 2-lane pow for the pairs of iterations
// from the start of the loop, the scalar pow for an odd last iteration and a 1-trip loop
namespace vm {
// In the FP32 build (MPAS PRECISION=single) the same loops call libmvec's 4-lane float functions for
// i = 0 .. 4*(n/4)-1 and the scalar function for the rest (vectorised for n >= 4 only: cmp $0x2 on n - 1);
// libm::mvec_lane is that rule, and CPPWRF's pairs (n > 1, an odd last i scalar) in the FP64 build.
CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }
CPPMPAS_HD inline real pow(real a, real b, int i, int n) {
  return lane(i, n) ? ::cppmpas::libm::mvec_pow(a, b) : ::cppmpas::libm::pow(a, b);
}
}  // namespace vm

// ---- copied from CPPWRF 7fac5bf src/phys/sf_sfclayrev/sfclayrev.hpp:14-763 (MPAS parameter marked) ----
template <typename T>
struct SFClayRevTables {
  T psim_stab[1001];
  T psim_unstab[1001];
  T psih_stab[1001];
  T psih_unstab[1001];
};

template <typename T>
CPPMPAS_HD inline T psim_stable_full(T zolf) {
  using std::log;
  using std::pow;
  // -6.1*log(..) is -(6.1*log(..)): mulsd then xorpd in sf_sfclayrev.F90 and sf_mynn.F90's objects (a NaN's sign flips)
  return -(static_cast<T>(6.1) * libm::log(zolf + libm::pow(static_cast<T>(1.0) + libm::pow(zolf, static_cast<T>(2.5)), static_cast<T>(1.0) / static_cast<T>(2.5))));
}

template <typename T>
CPPMPAS_HD inline T psih_stable_full(T zolf) {
  using std::log;
  using std::pow;
  return -(static_cast<T>(5.3) * libm::log(zolf + libm::pow(static_cast<T>(1.0) + libm::pow(zolf, static_cast<T>(1.1)), static_cast<T>(1.0) / static_cast<T>(1.1))));  // 1./1.1: REAL; -(5.3*log), as psim
}

template <typename T>
CPPMPAS_HD inline T psim_unstable_full(T zolf) {
  using std::atan;
  using std::log;
  using std::pow;
  using std::sqrt;
  T x = libm::pow(static_cast<T>(1.0) - static_cast<T>(16.0) * zolf, static_cast<T>(0.25));
  T psimk = static_cast<T>(2.0) * libm::log(static_cast<T>(0.5) * (static_cast<T>(1.0) + x)) +
            libm::log(static_cast<T>(0.5) * (static_cast<T>(1.0) + x * x)) -
            static_cast<T>(2.0) * libm::atan(x) + static_cast<T>(2.0) * libm::atan(static_cast<T>(1.0));

  T ym = libm::pow(static_cast<T>(1.0) - static_cast<T>(10.0) * zolf, static_cast<T>(0.33));
  T sqrt3 = sqrt(static_cast<T>(3.0));
  T psimc = (static_cast<T>(3.0) / static_cast<T>(2.0)) * libm::log((ym * ym + ym + static_cast<T>(1.0)) / static_cast<T>(3.0)) -
            sqrt3 * libm::atan((static_cast<T>(2.0) * ym + static_cast<T>(1.0)) / sqrt3) +
            static_cast<T>(4.0) * libm::atan(static_cast<T>(1.0)) / sqrt3;

  return (psimk + zolf * zolf * psimc) / (static_cast<T>(1.0) + zolf * zolf);
}

template <typename T>
CPPMPAS_HD inline T psih_unstable_full(T zolf) {
  using std::atan;
  using std::log;
  using std::pow;
  using std::sqrt;
  T y = libm::pow(static_cast<T>(1.0) - static_cast<T>(16.0) * zolf, static_cast<T>(0.5));  // WRF's **.5: a pow call
  T psihk = static_cast<T>(2.0) * libm::log((static_cast<T>(1.0) + y) * static_cast<T>(0.5));

  T yh = libm::pow(static_cast<T>(1.0) - static_cast<T>(34.0) * zolf, static_cast<T>(0.33));
  T sqrt3 = sqrt(static_cast<T>(3.0));
  T psihc = (static_cast<T>(3.0) / static_cast<T>(2.0)) * libm::log((yh * yh + yh + static_cast<T>(1.0)) / static_cast<T>(3.0)) -
            sqrt3 * libm::atan((static_cast<T>(2.0) * yh + static_cast<T>(1.0)) / sqrt3) +
            static_cast<T>(4.0) * libm::atan(static_cast<T>(1.0)) / sqrt3;

  return (psihk + zolf * zolf * psihc) / (static_cast<T>(1.0) + zolf * zolf);
}

// The table index of psim_stable / psih_stable / psim_unstable / psih_unstable (sf_sfclayrev.F90:1034-1095):
// nzol = int(s), s = zolf*100. (stable) or -zolf*100. (unstable), then psi*_stab / psi*_unstab (0:1000) at nzol and
// nzol+1 when nzol+1 < 1000, else the full function. MPAS's int() is a 32-bit cvttsd2si: s >= 2^31 or a NaN gives
// -2^31 and s <= -1 a negative nzol, both an index below the tables (undefined in MPAS; a C++ conversion out of
// range is undefined too); s >= 2^31 - 1 overflows nzol+1. Refused on both builds; any other s is MPAS's lookup.
template <typename T>
CPPMPAS_HD inline int zol_table_index(T s) {
  if (!(s > static_cast<T>(-1.0) && s < static_cast<T>(2147483647.0)))
    kernel_fail("sf_sfclayrev: z/L outside the psim / psih lookup (MPAS indexes its tables out of bounds)");
  return static_cast<int>(s);
}

template <typename T>
CPPMPAS_HD inline T psim_stable(T zolf, const SFClayRevTables<T>& tbl) {
  int nzol = zol_table_index(zolf * static_cast<T>(100.0));
  T rzol = zolf * static_cast<T>(100.0) - static_cast<T>(nzol);
  if (nzol + 1 < 1000) {
    return tbl.psim_stab[nzol] + rzol * (tbl.psim_stab[nzol + 1] - tbl.psim_stab[nzol]);
  } else {
    return psim_stable_full(zolf);
  }
}

template <typename T>
CPPMPAS_HD inline T psih_stable(T zolf, const SFClayRevTables<T>& tbl) {
  int nzol = zol_table_index(zolf * static_cast<T>(100.0));
  T rzol = zolf * static_cast<T>(100.0) - static_cast<T>(nzol);
  if (nzol + 1 < 1000) {
    return tbl.psih_stab[nzol] + rzol * (tbl.psih_stab[nzol + 1] - tbl.psih_stab[nzol]);
  } else {
    return psih_stable_full(zolf);
  }
}

template <typename T>
CPPMPAS_HD inline T psim_unstable(T zolf, const SFClayRevTables<T>& tbl) {
  int nzol = zol_table_index(-zolf * static_cast<T>(100.0));
  T rzol = -zolf * static_cast<T>(100.0) - static_cast<T>(nzol);
  if (nzol + 1 < 1000) {
    return tbl.psim_unstab[nzol] + rzol * (tbl.psim_unstab[nzol + 1] - tbl.psim_unstab[nzol]);
  } else {
    return psim_unstable_full(zolf);
  }
}

template <typename T>
CPPMPAS_HD inline T psih_unstable(T zolf, const SFClayRevTables<T>& tbl) {
  int nzol = zol_table_index(-zolf * static_cast<T>(100.0));
  T rzol = -zolf * static_cast<T>(100.0) - static_cast<T>(nzol);
  if (nzol + 1 < 1000) {
    return tbl.psih_unstab[nzol] + rzol * (tbl.psih_unstab[nzol + 1] - tbl.psih_unstab[nzol]);
  } else {
    return psih_unstable_full(zolf);
  }
}

template <typename T>
CPPMPAS_HD inline T zolri2(T& zol2, T ri2, T z, T z0, const SFClayRevTables<T>& tbl) {
  using std::log;
  if (zol2 * ri2 < static_cast<T>(0.0)) {
    zol2 = static_cast<T>(0.0);
  }
  T zol20 = zol2 * z0 / z;
  T zol3 = zol2 + zol20;

  T psix2, psih2;
  if (ri2 < static_cast<T>(0.0)) {
    psix2 = libm::log((z + z0) / z0) - (psim_unstable(zol3, tbl) - psim_unstable(zol20, tbl));
    psih2 = libm::log((z + z0) / z0) - (psih_unstable(zol3, tbl) - psih_unstable(zol20, tbl));
  } else {
    psix2 = libm::log((z + z0) / z0) - (psim_stable(zol3, tbl) - psim_stable(zol20, tbl));
    psih2 = libm::log((z + z0) / z0) - (psih_stable(zol3, tbl) - psih_stable(zol20, tbl));
  }
  return zol2 * psih2 / (psix2 * psix2) - ri2;
}

template <typename T>
CPPMPAS_HD inline T zolri(T ri, T z, T z0, const SFClayRevTables<T>& tbl) {
  using std::abs;
  T x1, x2;
  if (ri < static_cast<T>(0.0)) {
    x1 = static_cast<T>(-5.0);
    x2 = static_cast<T>(0.0);
  } else {
    x1 = static_cast<T>(0.0);
    x2 = static_cast<T>(5.0);
  }

  T fx1 = zolri2(x1, ri, z, z0, tbl);
  T fx2 = zolri2(x2, ri, z, z0, tbl);
  // WRF's zolri is undefined if it returns before its first update (fx1 == fx2): the bound of the smaller |f|
  T zolri_val = (abs(fx2) < abs(fx1)) ? x1 : x2;
  int iter = 0;
  while (abs(x1 - x2) > static_cast<T>(0.01)) {
    if (iter == 10) return zolri_val;
    if (fx1 == fx2) return zolri_val;
    if (abs(fx2) < abs(fx1)) {
      x1 = x1 - fx1 / (fx2 - fx1) * (x2 - x1);
      fx1 = zolri2(x1, ri, z, z0, tbl);
      zolri_val = x1;
    } else {
      x2 = x2 - fx2 / (fx2 - fx1) * (x2 - x1);
      fx2 = zolri2(x2, ri, z, z0, tbl);
      zolri_val = x2;
    }
    iter++;
  }
  return zolri_val;
}

template <typename T>
CPPMPAS_HD inline T depth_dependent_z0(T water_depth, T z0, T ust) {
  using std::exp;
  using std::log;
  T effective_depth;
  if (CPPMPAS_LT32(water_depth, static_cast<T>(10.0))) {
    effective_depth = static_cast<T>(10.0);
  } else if (CPPMPAS_GT32(water_depth, static_cast<T>(100.0))) {
    effective_depth = static_cast<T>(100.0);
  } else {
    effective_depth = water_depth;
  }
  T depth_b = static_cast<T>(1.0) / static_cast<T>(30.0) * libm::log(static_cast<T>(1260.0) / effective_depth);
  T res = libm::exp((static_cast<T>(2.7) * ust - static_cast<T>(1.8) / depth_b) /
              (ust + static_cast<T>(0.17) / depth_b));
  return c_min(res, static_cast<T>(0.1));
}

template <typename T>
void init_sfclayrev_tables(SFClayRevTables<T>& tbl) {
  for (int n = 0; n <= 1000; ++n) {
    T zolf = static_cast<T>(n) * static_cast<T>(0.01);
    tbl.psim_stab[n] = psim_stable_full(zolf);
    tbl.psih_stab[n] = psih_stable_full(zolf);

    zolf = -static_cast<T>(n) * static_cast<T>(0.01);
    tbl.psim_unstab[n] = psim_unstable_full(zolf);
    tbl.psih_unstab[n] = psih_unstable_full(zolf);
  }
}

struct SFClayRevKernel {
  // Inputs (level 0 slices of 3D or 2D)
  View2<const real> u1d;
  View2<const real> v1d;
  View2<const real> t1d;
  View2<const real> qv1d;
  View2<const real> p1d;
  View2<const real> dz8w1d;
  View2<const real> psfcpa;
  View2<const real> tsk;
  View2<const real> xland;
  View2<const real> dx;
  View2<const real> mavail;
  View2<const real> pblh;
  View2<const real> lakemask;
  View2<const real> water_depth;
  View2<const real> varf;  // var2d (subgrid orography standard deviation), used with kim_tofd

  // Inout
  View2<real> regime;
  View2<real> hfx;
  View2<real> qfx;
  View2<real> qsfc;
  View2<real> mol;
  View2<real> rmol;
  View2<real> gz1oz0;
  View2<real> wspd;
  View2<real> br;
  View2<real> psim;
  View2<real> psih;
  View2<real> fm;
  View2<real> fh;
  View2<real> znt;
  View2<real> zol;
  View2<real> ust;
  View2<real> cpm;
  View2<real> chs2;
  View2<real> cqs2;
  View2<real> chs;
  View2<real> flhc;
  View2<real> flqc;
  View2<real> qgh;
  View2<real> ustm;

  // Outputs
  View2<real> lh;
  View2<real> u10;
  View2<real> v10;
  View2<real> th2;
  View2<real> t2;
  View2<real> q2;
  View2<real> ck;
  View2<real> cka;
  View2<real> cd;
  View2<real> cda;

  // Constants & options
  const SFClayRevTables<real>* tables;
  bool isfflx;
  bool shalwater_z0;
  int isftcflx;
  int iz0tlnd;
  bool scm_force_flux;
  bool kim_tofd;      // turbulent orographic form drag (Koo et al. 2018)
  real tofd_factor;

  real cp;
  real g;
  real rovcp;
  real r;
  real xlv;
  real svp1;
  real svp2;
  real svp3;
  real svpt0;
  real ep1;
  real ep2;
  real karman;
  real p1000mb;
  int nx = 0;  // WRF's i loop (its..ite): glibc libmvec lanes of the vectorised pow loops (cppwrf::vm)
  // MPAS parameter: loop 30's thcon in libmvec lanes (MPAS -O3, sf_sfclayrev.F90:258); false: scalar pow (WRF)
  bool thcon_lanes = false;

  CPPMPAS_HD void operator()(int i, int j) const {
    using std::abs;
    using std::exp;
    using std::log;
    using std::pow;
    using std::sqrt;

    const SFClayRevTables<real>& tbl = *tables;

    constexpr real vconvc = real(1.0);
    constexpr real czo = real(0.0185);
    constexpr real ozo = real(1.59e-5);
    constexpr real xka = real(2.4e-5);
    constexpr real prt = real(1.0);
    constexpr real salinity_factor = real(0.98);

    // WRF sf_sfclayrev.F90 lines 219-222
    real psfc_cb = psfcpa(i, j) / real(1000.0);

    // WRF lines 226-231: Convert ground temp to potential temp
    real tgdsa = tsk(i, j);
    real thgb = tsk(i, j) * vm::pow(p1000mb / psfcpa(i, j), rovcp, i, nx);  // WRF loop 5: vectorised (libmvec)

    // WRF lines 253-263
    real pl = p1d(i, j) / real(1000.0);
    real scr3 = t1d(i, j);
    real thcon = thcon_lanes ? vm::pow(p1000mb * real(0.001) / pl, rovcp, i, nx)  // MPAS parameter (MPAS -O3)
                             : libm::pow(p1000mb * real(0.001) / pl, rovcp);  // scalar in WRF (loop 30 is not vectorised)
    real thx = scr3 * thcon;
    real scr4 = scr3;
    real thvx = thx;
    real qx = real(0.0);

    // WRF lines 265-270
    qgh(i, j) = real(0.0);
    flhc(i, j) = real(0.0);
    flqc(i, j) = real(0.0);
    cpm(i, j) = cp;

    // WRF lines 273-278
    qx = qv1d(i, j);
    real tvcon = real(1.0) + ep1 * qx;
    thvx = thx * tvcon;
    scr4 = scr3 * tvcon;

    // WRF lines 280-292
    real e1 = svp1 * libm::exp(svp2 * (tgdsa - svpt0) / (tgdsa - svp3));
    if (xland(i, j) > real(1.5) && lakemask(i, j) == real(0.0)) {
      e1 = e1 * salinity_factor;
    }
    if (xland(i, j) > real(1.5) || qsfc(i, j) <= real(0.0)) {
      qsfc(i, j) = ep2 * e1 / (psfc_cb - e1);
    }
    e1 = svp1 * libm::exp(svp2 * (t1d(i, j) - svpt0) / (t1d(i, j) - svp3));
    pl = p1d(i, j) / real(1000.0);
    qgh(i, j) = ep2 * e1 / (pl - e1);
    cpm(i, j) = cp * (real(1.0) + real(0.8) * qx);

    // WRF lines 298-313
    real zqklp1 = real(0.0);
    real rhox = psfc_cb * real(1000.0) / (r * scr4);
    real zqkl = dz8w1d(i, j) + zqklp1;
    real za = real(0.5) * (zqkl + zqklp1);
    real govrth = g / thx;

    // WRF lines 317-358
    gz1oz0(i, j) = libm::log((za + znt(i, j)) / znt(i, j));
    real gz2oz0 = libm::log((real(2.0) + znt(i, j)) / znt(i, j));
    real gz10oz0 = libm::log((real(10.0) + znt(i, j)) / znt(i, j));

    real zl;
    if ((xland(i, j) - real(1.5)) >= real(0.0)) {
      zl = znt(i, j);
    } else {
      zl = real(0.01);
    }

    wspd(i, j) = sqrt(u1d(i, j) * u1d(i, j) + v1d(i, j) * v1d(i, j));
    real tskv = thgb * (real(1.0) + ep1 * qsfc(i, j));
    real dthvdz = thvx - tskv;

    real vconv;
    if (xland(i, j) < real(1.5)) {
      real fluxc = c_max(hfx(i, j) / rhox / cp + ep1 * tskv * qfx(i, j) / rhox, real(0.0));
      vconv = vconvc * libm::pow(g / tgdsa * pblh(i, j) * fluxc, real(0.33));
    } else {
      real dthvm = (-dthvdz >= real(0.0)) ? -dthvdz : real(0.0);
      vconv = sqrt(dthvm);
    }

    real vsgd = real(0.32) * libm::pow(c_max(dx(i, j) / real(5000.0) - real(1.0), real(0.0)), real(0.33));
    wspd(i, j) = sqrt(wspd(i, j) * wspd(i, j) + vconv * vconv + vsgd * vsgd);
    wspd(i, j) = c_max(wspd(i, j), real(0.1));
    br(i, j) = govrth * za * dthvdz / (wspd(i, j) * wspd(i, j));
    if (mol(i, j) < real(0.0)) {
      br(i, j) = c_min(br(i, j), real(0.0));
    }
    rmol(i, j) = -govrth * dthvdz * za * karman;

    // WRF lines 379-401
    if (br(i, j) > real(0.0)) {
      if (br(i, j) > real(250.0)) {
        zol(i, j) = zolri(real(250.0), za, znt(i, j), tbl);
      } else {
        zol(i, j) = zolri(br(i, j), za, znt(i, j), tbl);
      }
    }
    if (br(i, j) < real(0.0)) {
      if (ust(i, j) < real(0.001)) {
        zol(i, j) = br(i, j) * gz1oz0(i, j);
      } else {
        if (br(i, j) < real(-250.0)) {
          zol(i, j) = zolri(real(-250.0), za, znt(i, j), tbl);
        } else {
          zol(i, j) = zolri(br(i, j), za, znt(i, j), tbl);
        }
      }
    }

    // WRF lines 405-416
    real zolzz = zol(i, j) * (za + znt(i, j)) / za;
    real zol10 = zol(i, j) * (real(10.0) + znt(i, j)) / za;
    real zol2 = zol(i, j) * (real(2.0) + znt(i, j)) / za;
    real zol0 = zol(i, j) * znt(i, j) / za;
    real zl2 = (real(2.0)) / za * zol(i, j);
    real zl10 = (real(10.0)) / za * zol(i, j);

    if ((xland(i, j) - real(1.5)) < real(0.0)) {
      zl = (real(0.01)) / za * zol(i, j);
    } else {
      zl = zol0;
    }

    real psim10, psih10, psih2, pq, pq2, pq10;  // WRF's psim2 is never read

    // WRF lines 425-506: Regimes (br < 0 -> class 4, br == 0 -> class 3, otherwise class 1, also for a NaN br)
    if (br(i, j) < real(0.0)) {
      // Class 4: Free convection
      regime(i, j) = real(4.0);
      psim(i, j) = psim_unstable(zolzz, tbl) - psim_unstable(zol0, tbl);
      psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
      psim10 = psim_unstable(zol10, tbl) - psim_unstable(zol0, tbl);
      psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
      psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);

      pq = psih_unstable(zol(i, j), tbl) - psih_unstable(zl, tbl);
      pq2 = psih_unstable(zl2, tbl) - psih_unstable(zl, tbl);
      pq10 = psih_unstable(zl10, tbl) - psih_unstable(zl, tbl);

      psih(i, j) = c_min(psih(i, j), real(0.9) * gz1oz0(i, j));
      psim(i, j) = c_min(psim(i, j), real(0.9) * gz1oz0(i, j));
      psih2 = c_min(psih2, real(0.9) * gz2oz0);
      psim10 = c_min(psim10, real(0.9) * gz10oz0);
      psih10 = c_min(psih10, real(0.9) * gz10oz0);
      rmol(i, j) = zol(i, j) / za;
    } else if (br(i, j) == real(0.0)) {
      // Class 3: Forced convection
      regime(i, j) = real(3.0);
      psim(i, j) = real(0.0);
      psih(i, j) = real(0.0);
      psim10 = real(0.0);
      psih10 = real(0.0);
      psih2 = real(0.0);

      pq = real(0.0);
      pq2 = real(0.0);
      pq10 = real(0.0);
      zol(i, j) = real(0.0);
      rmol(i, j) = real(0.0);
    } else {
      // Class 1: Stable
      regime(i, j) = real(1.0);
      psim(i, j) = psim_stable(zolzz, tbl) - psim_stable(zol0, tbl);
      psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
      psim10 = psim_stable(zol10, tbl) - psim_stable(zol0, tbl);
      psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
      psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);

      pq = psih_stable(zol(i, j), tbl) - psih_stable(zl, tbl);
      pq2 = psih_stable(zl2, tbl) - psih_stable(zl, tbl);
      pq10 = psih_stable(zl10, tbl) - psih_stable(zl, tbl);
      rmol(i, j) = zol(i, j) / za;
    }

    // WRF lines 506-528
    real dtg = thx - thgb;
    real psix = gz1oz0(i, j) - psim(i, j);
    real psix10 = gz10oz0 - psim10;
    real psit = gz1oz0(i, j) - psih(i, j);
    real psit2 = gz2oz0 - psih2;

    if ((xland(i, j) - real(1.5)) >= real(0.0)) {
      zl = znt(i, j);
    } else {
      zl = real(0.01);
    }

    real psiq = libm::log(karman * ust(i, j) * za / xka + za / zl) - pq;
    real psiq2 = libm::log(karman * ust(i, j) * real(2.0) / xka + real(2.0) / zl) - pq2;
    real psiq10 = libm::log(karman * ust(i, j) * real(10.0) / xka + real(10.0) / zl) - pq10;

    // WRF lines 531-587: Fairall 2003 over water
    if ((xland(i, j) - real(1.5)) >= real(0.0)) {
      real visc = (real(1.32) + real(0.009) * (scr3 - real(273.15))) * real(1.0e-5);
      real restar = ust(i, j) * znt(i, j) / visc;
      real z0t = (real(5.5e-5)) * libm::pow(restar, real(-0.60));
      z0t = c_min(z0t, real(1.0e-4));
      z0t = c_max(z0t, real(2.0e-9));
      real z0q = z0t;

      zolzz = zol(i, j) * (za + z0t) / za;
      zol10 = zol(i, j) * (real(10.0) + z0t) / za;
      zol2 = zol(i, j) * (real(2.0) + z0t) / za;
      zol0 = zol(i, j) * z0t / za;

      if (zol(i, j) > real(0.0)) {
        psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
        psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
        psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);
      } else {
        if (zol(i, j) == real(0.0)) {
          psih(i, j) = real(0.0);
          psih10 = real(0.0);
          psih2 = real(0.0);
        } else {
          psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
          psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
          psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);
        }
      }
      psit = libm::log((za + z0t) / z0t) - psih(i, j);
      psit2 = libm::log((real(2.0) + z0t) / z0t) - psih2;

      zolzz = zol(i, j) * (za + z0q) / za;
      zol10 = zol(i, j) * (real(10.0) + z0q) / za;
      zol2 = zol(i, j) * (real(2.0) + z0q) / za;
      zol0 = zol(i, j) * z0q / za;

      if (zol(i, j) > real(0.0)) {
        psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
        psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
        psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);
      } else {
        if (zol(i, j) == real(0.0)) {
          psih(i, j) = real(0.0);
          psih10 = real(0.0);
          psih2 = real(0.0);
        } else {
          psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
          psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
          psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);
        }
      }

      psiq = libm::log((za + z0q) / z0q) - psih(i, j);
      psiq2 = libm::log((real(2.0) + z0q) / z0q) - psih2;
      psiq10 = libm::log((real(10.0) + z0q) / z0q) - psih10;

      // WRF lines 589-626: isftcflx == 1
      if (isftcflx == 1) {
        z0q = real(1.e-4);
        zolzz = zol(i, j) * (za + z0q) / za;
        zol10 = zol(i, j) * (real(10.0) + z0q) / za;
        zol2 = zol(i, j) * (real(2.0) + z0q) / za;
        zol0 = zol(i, j) * z0q / za;

        if (zol(i, j) > real(0.0)) {
          psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
          psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
          psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);
        } else {
          if (zol(i, j) == real(0.0)) {
            psih(i, j) = real(0.0);
            psih10 = real(0.0);
            psih2 = real(0.0);
          } else {
            psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
            psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
            psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);
          }
        }
        psiq = libm::log((za + z0q) / z0q) - psih(i, j);
        psit = psiq;
        psiq2 = libm::log((real(2.0) + z0q) / z0q) - psih2;
        psiq10 = libm::log((real(10.0) + z0q) / z0q) - psih10;
        psit2 = psiq2;
      }

      // WRF lines 627-699: isftcflx == 2
      if (isftcflx == 2) {
        visc = (real(1.32) + real(0.009) * (scr3 - real(273.15))) * real(1.0e-5);
        restar = ust(i, j) * znt(i, j) / visc;
        real gz0ozt = real(0.40) * (real(7.3) * sqrt(sqrt(restar)) * sqrt(real(0.71)) - real(5.0));
        z0t = znt(i, j) / libm::exp(gz0ozt);

        zolzz = zol(i, j) * (za + z0t) / za;
        zol10 = zol(i, j) * (real(10.0) + z0t) / za;
        zol2 = zol(i, j) * (real(2.0) + z0t) / za;
        zol0 = zol(i, j) * z0t / za;

        if (zol(i, j) > real(0.0)) {
          psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
          psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
          psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);
        } else {
          if (zol(i, j) == real(0.0)) {
            psih(i, j) = real(0.0);
            psih10 = real(0.0);
            psih2 = real(0.0);
          } else {
            psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
            psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
            psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);
          }
        }

        psit = libm::log((za + z0t) / z0t) - psih(i, j);
        psit2 = libm::log((real(2.0) + z0t) / z0t) - psih2;

        real gz0ozq = real(0.40) * (real(7.3) * sqrt(sqrt(restar)) * sqrt(real(0.60)) - real(5.0));
        z0q = znt(i, j) / libm::exp(gz0ozq);

        zolzz = zol(i, j) * (za + z0q) / za;
        zol10 = zol(i, j) * (real(10.0) + z0q) / za;
        zol2 = zol(i, j) * (real(2.0) + z0q) / za;
        zol0 = zol(i, j) * z0q / za;

        if (zol(i, j) > real(0.0)) {
          psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
          psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
          psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);
        } else {
          if (zol(i, j) == real(0.0)) {
            psih(i, j) = real(0.0);
            psih10 = real(0.0);
            psih2 = real(0.0);
          } else {
            psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
            psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
            psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);
          }
        }

        psiq = libm::log((za + z0q) / z0q) - psih(i, j);
        psiq2 = libm::log((real(2.0) + z0q) / z0q) - psih2;
        psiq10 = libm::log((real(10.0) + z0q) / z0q) - psih10;
      }
    }

    // WRF lines 700-705: ck, cd, cka, cda
    // option for tofd as in kim model (koo et. al. 2018, koo and hong 2025). WRF also sets an unused
    // dx_factor here (from itself, uninitialised); it does not enter cf.
    constexpr real varf_min = real(5.);
    constexpr real ca_square = real(0.4) * real(0.4);
    real cf = real(0.);
    if (kim_tofd && varf(i, j) > varf_min) {
      const real zf = c_min(varf(i, j) * tofd_factor, za);
      const real fri = c_min(c_max(real(1.) - br(i, j), real(0.)), real(1.));
      const real ff = libm::log((za + zf) / zf);
      cf = ca_square / (ff * ff) * fri;
    }
    ck(i, j) = (karman / psix10) * (karman / psiq10);
    cka(i, j) = (karman / psix) * (karman / psiq);
    cd(i, j) = (karman / psix10) * (karman / psix10) + cf;
    cda(i, j) = (karman / psix) * (karman / psix) + cf;

    // WRF lines 706-756: iz0tlnd over land
    if (iz0tlnd >= 1 && (xland(i, j) - real(1.5)) <= real(0.0)) {
      zl = znt(i, j);
      real visc = (real(1.32) + real(0.009) * (scr3 - real(273.15))) * real(1.0e-5);
      real restar = ust(i, j) * zl / visc;
      real czil = real(0.0);
      if (iz0tlnd == 1) {
        czil = libm::pow(real(10.0), real(-0.40) * (zl / real(0.07)));
      } else if (iz0tlnd == 2) {
        czil = real(0.1);
      }

      real z0t = znt(i, j) / libm::exp(czil * karman * sqrt(restar));
      zolzz = zol(i, j) * (za + z0t) / za;
      zol10 = zol(i, j) * (real(10.0) + z0t) / za;
      zol2 = zol(i, j) * (real(2.0) + z0t) / za;
      zol0 = zol(i, j) * z0t / za;

      if (zol(i, j) > real(0.0)) {
        psih(i, j) = psih_stable(zolzz, tbl) - psih_stable(zol0, tbl);
        psih10 = psih_stable(zol10, tbl) - psih_stable(zol0, tbl);
        psih2 = psih_stable(zol2, tbl) - psih_stable(zol0, tbl);
      } else {
        if (zol(i, j) == real(0.0)) {
          psih(i, j) = real(0.0);
          psih10 = real(0.0);
          psih2 = real(0.0);
        } else {
          psih(i, j) = psih_unstable(zolzz, tbl) - psih_unstable(zol0, tbl);
          psih10 = psih_unstable(zol10, tbl) - psih_unstable(zol0, tbl);
          psih2 = psih_unstable(zol2, tbl) - psih_unstable(zol0, tbl);
        }
      }

      psiq = libm::log((za + z0t) / z0t) - psih(i, j);
      psiq2 = libm::log((real(2.0) + z0t) / z0t) - psih2;
      psit = psiq;
      psit2 = psiq2;
    }

    // WRF lines 757-780: ust update and diagnostics
    if (kim_tofd && cf > real(1.e-20))
      ust(i, j) = real(0.5) * ust(i, j) + real(0.5) * karman * wspd(i, j) / psix + real(0.5) * sqrt(cf) * wspd(i, j);
    else
      ust(i, j) = real(0.5) * ust(i, j) + real(0.5) * karman * wspd(i, j) / psix;
    real wspdi = sqrt(u1d(i, j) * u1d(i, j) + v1d(i, j) * v1d(i, j));
    ustm(i, j) = real(0.5) * ustm(i, j) + real(0.5) * karman * wspdi / psix;

    u10(i, j) = u1d(i, j) * psix10 / psix;
    v10(i, j) = v1d(i, j) * psix10 / psix;
    th2(i, j) = thgb + dtg * psit2 / psit;
    q2(i, j) = qsfc(i, j) + (qx - qsfc(i, j)) * psiq2 / psiq;
    t2(i, j) = th2(i, j) * libm::pow(psfcpa(i, j) / p1000mb, rovcp);

    if ((xland(i, j) - real(1.5)) < real(0.0)) {
      ust(i, j) = c_max(ust(i, j), real(0.001));
    }
    mol(i, j) = karman * dtg / psit / prt;
    real denomq = psiq;
    real denomq2 = psiq2;
    real denomt2 = psit2;
    fm(i, j) = psix;
    fh(i, j) = psit;

    // WRF lines 784-792: Surface fluxes initialization
    if (!scm_force_flux) {
      qfx(i, j) = real(0.0);
      hfx(i, j) = real(0.0);
    }

    if (isfflx) {
      // WRF lines 797-847
      if ((xland(i, j) - real(1.5)) >= real(0.0)) {
        if (shalwater_z0) {
          znt(i, j) = depth_dependent_z0(water_depth(i, j), znt(i, j), ust(i, j));
        } else {
          znt(i, j) = czo * ust(i, j) * ust(i, j) / g + real(0.11) * real(1.5e-5) / ust(i, j);
          znt(i, j) = c_min(znt(i, j), real(2.85e-3));
        }

        if (isftcflx != 0) {
          real zw = c_min(libm::pow(ust(i, j) / real(1.06), real(0.3)), real(1.0));
          real zn1 = real(0.011) * ust(i, j) * ust(i, j) / g + ozo;
          real zn2 = real(10.0) * libm::exp(real(-9.5) * libm::pow(ust(i, j), real(-0.3333))) +
                     real(0.11) * real(1.5e-5) / c_max(ust(i, j), real(0.01));
          znt(i, j) = (real(1.0) - zw) * zn1 + zw * zn2;
          znt(i, j) = c_min(znt(i, j), real(2.85e-3));
          znt(i, j) = c_max(znt(i, j), real(1.27e-7));
        }
        zl = znt(i, j);
      } else {
        zl = real(0.01);
      }

      flqc(i, j) = rhox * mavail(i, j) * ust(i, j) * karman / denomq;
      real dtthx = abs(thx - thgb);
      if (dtthx > real(1.e-5)) {
        flhc(i, j) = cpm(i, j) * rhox * ust(i, j) * mol(i, j) / (thx - thgb);
      } else {
        flhc(i, j) = real(0.0);
      }

      if (!scm_force_flux) {
        qfx(i, j) = flqc(i, j) * (qsfc(i, j) - qx);
        lh(i, j) = xlv * qfx(i, j);
        if ((xland(i, j) - real(1.5)) > real(0.0) || (xland(i, j) - real(1.5)) < real(0.0))  // WRF loop 400
          hfx(i, j) = flhc(i, j) * (thgb - thx);
      }

      chs(i, j) = ust(i, j) * karman / denomq;
      cqs2(i, j) = ust(i, j) * karman / denomq2;
      chs2(i, j) = ust(i, j) * karman / denomt2;
    }
  }
};

// ---- MPAS variant: sf_sfclayrev_init as the MPAS executable computes it (gfortran -O3, sf_sfclayrev.F90:39-49 with
// the functions of lines 987-1030 inlined into the vector loop). One lane of each 2-lane call; the expressions are
// those of the scalar functions above, with (1.-16.*zolf)**.5 a square root. ATAN(1.) and sqrt(3.) are folded by
// gfortran (correctly rounded); the scalar functions above take them from atan(1.0) and sqrt(3.0), the same values.
namespace o3 {
inline real psim_stable_full(real zolf) {  // :989
  return real(-6.1) * libm::mvec_log(zolf + libm::mvec_pow(real(1.0) + libm::mvec_pow(zolf, real(2.5)), real(1.0) / real(2.5)));
}
inline real psih_stable_full(real zolf) {  // :997
  return real(-5.3) * libm::mvec_log(zolf + libm::mvec_pow(real(1.0) + libm::mvec_pow(zolf, real(1.1)), real(1.0) / real(1.1)));
}
inline real psim_unstable_full(real zolf) {  // :1006-1012
  real x = libm::mvec_pow(real(1.0) - real(16.0) * zolf, real(0.25));
  real psimk = real(2.0) * libm::mvec_log(real(0.5) * (real(1.0) + x)) + libm::mvec_log(real(0.5) * (real(1.0) + x * x)) -
               real(2.0) * libm::mvec_atan(x) + real(2.0) * libm::atan(real(1.0));
  real ym = libm::mvec_pow(real(1.0) - real(10.0) * zolf, real(0.33));
  real sqrt3 = std::sqrt(real(3.0));
  real psimc = (real(3.0) / real(2.0)) * libm::mvec_log((ym * ym + ym + real(1.0)) / real(3.0)) -
               sqrt3 * libm::mvec_atan((real(2.0) * ym + real(1.0)) / sqrt3) + real(4.0) * libm::atan(real(1.0)) / sqrt3;
  return (psimk + zolf * zolf * psimc) / (real(1.0) + zolf * zolf);
}
inline real psih_unstable_full(real zolf) {  // :1021-1027
  real y = std::sqrt(real(1.0) - real(16.0) * zolf);  // **.5: sqrtpd in the vector loop
  real psihk = real(2.0) * libm::mvec_log((real(1.0) + y) * real(0.5));
  real yh = libm::mvec_pow(real(1.0) - real(34.0) * zolf, real(0.33));
  real sqrt3 = std::sqrt(real(3.0));
  real psihc = (real(3.0) / real(2.0)) * libm::mvec_log((yh * yh + yh + real(1.0)) / real(3.0)) -
               sqrt3 * libm::mvec_atan((real(2.0) * yh + real(1.0)) / sqrt3) + real(4.0) * libm::atan(real(1.0)) / sqrt3;
  return (psihk + zolf * zolf * psihc) / (real(1.0) + zolf * zolf);
}
}  // namespace o3

// MPAS parameter (variant of init_sfclayrev_tables): n = 0 as the folded constants (the scalar formulas' values),
// n = 1..1000 in libmvec lanes
inline void init_sfclayrev_tables_o3(SFClayRevTables<real>& tbl) {
  tbl.psim_stab[0] = psim_stable_full(real(0.0));
  tbl.psih_stab[0] = psih_stable_full(real(0.0));
  tbl.psim_unstab[0] = psim_unstable_full(-real(0.0));
  tbl.psih_unstab[0] = psih_unstable_full(-real(0.0));
  for (int n = 1; n <= 1000; ++n) {
    real zolf = static_cast<real>(n) * real(0.01);  // :41
    tbl.psim_stab[n] = o3::psim_stable_full(zolf);
    tbl.psih_stab[n] = o3::psih_stable_full(zolf);
    zolf = -static_cast<real>(n) * real(0.01);  // :46
    tbl.psim_unstab[n] = o3::psim_unstable_full(zolf);
    tbl.psih_unstab[n] = o3::psih_unstable_full(zolf);
  }
}

}  // namespace cppmpas::phys::sfclayrev
