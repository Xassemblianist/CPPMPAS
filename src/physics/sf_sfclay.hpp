// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The original MM5 surface layer, physics_wrf/module_sf_sfclay.F (SC, MPAS v8.4.2): sfclayinit (SC:949-964) and
// SFCLAY1D (SC:262-946) for one point, the scheme of config_sfclayer_scheme = 'sf_monin_obukhov'. Not in CPPWRF
// (CPPWRF ports only the revised scheme, sf_sfclayrev), so written statement by statement from MPAS's file.
//
// MPAS calls it through SFCLAY (SC:14-258, -Dmpas: isftcflx, iz0tlnd, scm_force_flux, ustm, ck, cka, cd, cda present)
// with isfflx = 1, isftcflx = 0, iz0tlnd = 0, scm_force_flux = 0 (mpas_atmphys_driver_sfclayer.F:30-33), so the
// ISFTCFLX = 1 / 2, IZ0TLND >= 1 and SCM_FORCE_FLUX = 1 branches are dead and left out (hard errors in the driver if
// those constants ever change). SFCLAY1D's loops over i are independent per point, so the point's statements of
// every loop run in one thread in MPAS's order (loops 5 ... 400 and the CHS loop); EOMEG and STBOLT are unused.
//
// Reference object code (bin/atmosphere_model, sha256 524a1cf4...; MPAS's file compiled standalone with the
// reference flags gives the same 3564 instructions, with -g the line numbers below):
//  * sfclayinit is one vector loop: PSIMTB(0) = PSIHTB(0) = +0.0 peeled and folded, N = 1..1000 as 250 iterations of
//    4 lanes, _ZGVbN2vv_pow for **0.25, _ZGVbN2v_log, _ZGVbN2v_atan, sqrtpd for (1-16*ZOLN)**0.5; 2.*ATAN(1.)
//    folded (correctly rounded, the value of libm::atan(1.0)). No scalar libm call.
//  * SFCLAY1D: loop 5 (SC:402, THGB) and loop 30 (SC:430, THCON) are 2-lane _ZGVbN2vv_pow loops with a scalar pow for
//    an odd last point (CPPWRF's lane rule, as sf_sfclayrev.hpp); every other libm call is scalar (exp at SC:453, 458;
//    log at SC:489-491, 708-712, 726-730; pow at SC:510, 522, 721, 805). No FMA, no ymm register.
//  * MIN / MAX are gfortran 14's MIN_EXPR / MAX_EXPR, whose operand order at a tie (+0 / -0) or a NaN is the compiler's
//    choice per site; the object code has the variable as the minsd / maxsd destination (x < c ? x : c,
//    x > c ? x : c: sel_lt(x, c) / sel_gt(x, c)) everywhere but SC:683 PSIH2 = AMIN1(PSIH2, 0.9*GZ2OZ0)
//    (0.9*GZ2OZ0 < PSIH2 ? 0.9*GZ2OZ0 : PSIH2) and SC:701 PSIT = AMAX1(GZ1OZ0-PSIH, 2.) (2 > x ? 2 : x). The ties
//    happen: BR = AMIN1(BR, 0.0) (SC:527) turns BR = -0.0 into +0.0, QFX = AMAX1(QFX, 0.) (SC:895) a -0.0 flux too.
//
// MPAS's oddities, kept: regime 1 (BR >= 0.2) leaves ZOL as it was (SC:566-588); regime 3 (BR = 0, also a positive BR
// that MOL < 0 clipped to 0 at SC:527) takes ZOL and RMOL from the previous MOL / UST unclamped (SC:637-643);
// regime 4 scales ZOL10 / ZOL2 from the unclamped ZOL before ZOL is clamped (SC:656-663); QFX >= 0 everywhere
// (SC:895) and HFX >= -250 over land only (SC:913); UST >= 0.1 over land (SC:813).
#include <cmath>
#include <cstddef>

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/precision.hpp"

namespace cppmpas::phys::sfclay {

// SC:9: PSIMTB, PSIHTB (0:1000), the module's SAVE tables
struct SFClayTables {
  real psimtb[1001];
  real psihtb[1001];
};

// SC:949-964 as the MPAS executable computes it (header): one lane of each 2-lane call
inline void sfclayinit(SFClayTables& t) {
  t.psimtb[0] = real(0.0);  // N = 0 folded: 2*log(1)+log(1)-2*atan(1)+2*atan(1) = +0.0
  t.psihtb[0] = real(0.0);
  for (int N = 1; N <= 1000; ++N) {
    const real ZOLN = -real(N) * real(0.01);                                 // SC:956
    const real X = libm::mvec_pow(1 - real(16.) * ZOLN, real(0.25));              // SC:957
    t.psimtb[N] = 2 * libm::mvec_log(real(0.5) * (1 + X)) + libm::mvec_log(real(0.5) * (1 + X * X)) - real(2.) * libm::mvec_atan(X) +
                  real(2.) * libm::atan(real(1.));                                 // SC:958-959
    const real Y = std::sqrt(1 - 16 * ZOLN);                           // SC:960: **0.5, sqrtpd
    t.psihtb[N] = 2 * libm::mvec_log(real(0.5) * (1 + Y));                   // SC:961
  }
}

// CPPWRF's lane rule (CPPWRF 7fac5bf src/core/backend.hpp:197): the pairs of points from its in libmvec lanes, the
// scalar pow for an odd last point and a 1-point loop
CPPMPAS_HD inline real lane_pow(real a, real b, int i, int n) {
  return libm::mvec_lane(i, n) ? libm::mvec_pow(a, b) : libm::pow(a, b);
}

// SFCLAY1D for point i (0-based within its..ite, nx points). Arrays: element i of the point arrays (the driver's
// (ims:ime) arrays and SFCLAY's level-1 copies).
struct SFClayKernel {
  // in
  const real *ux, *vx, *t1d, *qv1d, *p1d, *dz8w1d, *psfcpa, *tsk, *xland, *dx, *mavail, *pblh;
  // inout
  real *regime, *hfx, *qfx, *qsfc, *mol, *rmol, *gz1oz0, *wspd, *br, *psim, *psih, *fm, *fh, *znt, *zol, *ust, *cpm,
      *chs2, *cqs2, *chs, *flhc, *flqc, *qgh, *ustm;
  // out
  real *lh, *u10, *v10, *th2, *t2, *q2, *ck, *cka, *cd, *cda;
  const SFClayTables* tables;
  real cp, g, rovcp, r, xlv, svp1, svp2, svp3, svpt0, ep1, ep2, karman, p1000mb;
  int nx;

  CPPMPAS_HD void operator()(int i) const {
    constexpr real VCONVC = real(1.), CZO = real(0.0185);  // SC:5-6 (OZO, SC:7, only with isftcflx /= 0)
    constexpr real XKA = real(2.4E-5), PRT = real(1.);     // SC:279-280
    const real* PSIMTB = tables->psimtb;
    const real* PSIHTB = tables->psihtb;
    const real PSFC = psfcpa[i] / real(1000.);  // SC:393
    // loop 5 (SC:398-403)
    const real TGDSA = tsk[i];
    const real THGB = tsk[i] * lane_pow(p1000mb / psfcpa[i], rovcp, i, nx);
    // loop 30 (SC:425-435)
    real PL = p1d[i] / real(1000.);
    const real SCR3 = t1d[i];
    const real THCON = lane_pow(p1000mb * real(0.001) / PL, rovcp, i, nx);
    const real THX = SCR3 * THCON;
    real SCR4 = SCR3;
    real THVX = THX;
    real QX = real(0.);
    // SC:437-442
    qgh[i] = real(0.);
    flhc[i] = real(0.);
    flqc[i] = real(0.);
    cpm[i] = cp;
    // loop 50 (SC:445-450)
    QX = qv1d[i];
    const real TVCON = (real(1.) + ep1 * QX);
    THVX = THX * TVCON;
    SCR4 = SCR3 * TVCON;
    // loop 60 (SC:452-462)
    real E1 = svp1 * libm::exp(svp2 * (TGDSA - svpt0) / (TGDSA - svp3));
    if (xland[i] > real(1.5) || qsfc[i] <= real(0.0)) qsfc[i] = ep2 * E1 / (PSFC - E1);
    E1 = svp1 * libm::exp(svp2 * (t1d[i] - svpt0) / (t1d[i] - svp3));
    PL = p1d[i] / real(1000.);
    qgh[i] = ep2 * E1 / (PL - E1);
    cpm[i] = cp * (real(1.) + real(0.8) * QX);
    // loops 90-160 (SC:468-483)
    const real ZQKLP1 = real(0.);
    const real RHOX = PSFC * real(1000.) / (r * SCR4);
    const real ZQKL = dz8w1d[i] + ZQKLP1;
    const real ZA = real(0.5) * (ZQKL + ZQKLP1);
    const real GOVRTH = g / THX;
    // loop 260 (SC:488-532)
    gz1oz0[i] = libm::log(ZA / znt[i]);
    const real GZ2OZ0 = libm::log(real(2.) / znt[i]);
    const real GZ10OZ0 = libm::log(real(10.) / znt[i]);
    wspd[i] = std::sqrt(ux[i] * ux[i] + vx[i] * vx[i]);
    const real TSKV = THGB * (real(1.) + ep1 * qsfc[i]);
    const real DTHVDZ = (THVX - TSKV);
    real VCONV;
    if (xland[i] < real(1.5)) {
      const real fluxc = sel_gt(hfx[i] / RHOX / cp + ep1 * TSKV * qfx[i] / RHOX, real(0.));
      VCONV = VCONVC * libm::pow(g / TGDSA * pblh[i] * fluxc, real(.33));
    } else {
      real DTHVM;
      if (-DTHVDZ >= 0) {
        DTHVM = -DTHVDZ;
      } else {
        DTHVM = real(0.);
      }
      VCONV = std::sqrt(DTHVM);
    }
    const real VSGD = real(0.32) * libm::pow(sel_gt(dx[i] / real(5000.) - real(1.), real(0.)), real(.33));
    wspd[i] = std::sqrt(wspd[i] * wspd[i] + VCONV * VCONV + VSGD * VSGD);
    wspd[i] = sel_gt(wspd[i], real(0.1));
    br[i] = GOVRTH * ZA * DTHVDZ / (wspd[i] * wspd[i]);
    if (mol[i] < real(0.)) br[i] = sel_lt(br[i], real(0.0));
    rmol[i] = -GOVRTH * DTHVDZ * ZA * karman;
    // loop 320 (SC:558-690)
    real PSIM10, PSIH10, PSIM2, PSIH2;
    if (!(br[i] < real(0.))) {
      if (!(br[i] < real(0.2))) {  // regime 1 (SC:566-588): ZOL not set
        regime[i] = real(1.);
        psim[i] = -real(10.) * gz1oz0[i];
        psim[i] = sel_gt(psim[i], real(-10.));
        psih[i] = psim[i];
        PSIM10 = real(10.) / ZA * psim[i];
        PSIM10 = sel_gt(PSIM10, real(-10.));
        PSIH10 = PSIM10;
        PSIM2 = real(2.) / ZA * psim[i];
        PSIM2 = sel_gt(PSIM2, real(-10.));
        PSIH2 = PSIM2;
        if (ust[i] < real(0.01)) {
          rmol[i] = br[i] * gz1oz0[i];
        } else {
          rmol[i] = karman * GOVRTH * ZA * mol[i] / (ust[i] * ust[i]);
        }
        rmol[i] = sel_lt(rmol[i], real(9.999));
        rmol[i] = rmol[i] / ZA;
      } else if (!(br[i] == real(0.0))) {  // regime 2 (SC:592-624)
        regime[i] = real(2.);
        psim[i] = -real(5.0) * br[i] * gz1oz0[i] / (real(1.1) - real(5.0) * br[i]);
        psim[i] = sel_gt(psim[i], real(-10.));
        psih[i] = psim[i];
        PSIM10 = real(10.) / ZA * psim[i];
        PSIM10 = sel_gt(PSIM10, real(-10.));
        PSIH10 = PSIM10;
        PSIM2 = real(2.) / ZA * psim[i];
        PSIM2 = sel_gt(PSIM2, real(-10.));
        PSIH2 = PSIM2;
        zol[i] = br[i] * gz1oz0[i] / (real(1.00001) - real(5.0) * br[i]);
        if (zol[i] > real(0.5)) {
          zol[i] = (real(1.89) * gz1oz0[i] + real(44.2)) * br[i] * br[i] + (real(1.18) * gz1oz0[i] - real(1.37)) * br[i];
          zol[i] = sel_lt(zol[i], real(9.999));
        }
        rmol[i] = zol[i] / ZA;
      } else {  // regime 3 (SC:628-645)
        regime[i] = real(3.);
        psim[i] = real(0.0);
        psih[i] = psim[i];
        PSIM10 = real(0.);
        PSIH10 = PSIM10;
        PSIM2 = real(0.);
        PSIH2 = PSIM2;
        if (ust[i] < real(0.01)) {
          zol[i] = br[i] * gz1oz0[i];
        } else {
          zol[i] = karman * GOVRTH * ZA * mol[i] / (ust[i] * ust[i]);
        }
        rmol[i] = zol[i] / ZA;
      }
    } else {  // regime 4 (SC:649-688)
      regime[i] = real(4.);
      if (ust[i] < real(0.01)) {
        zol[i] = br[i] * gz1oz0[i];
      } else {
        zol[i] = karman * GOVRTH * ZA * mol[i] / (ust[i] * ust[i]);
      }
      real ZOL10 = real(10.) / ZA * zol[i];
      real ZOL2 = real(2.) / ZA * zol[i];
      zol[i] = sel_lt(zol[i], real(0.));
      zol[i] = sel_gt(zol[i], real(-9.9999));
      ZOL10 = sel_lt(ZOL10, real(0.));
      ZOL10 = sel_gt(ZOL10, real(-9.9999));
      ZOL2 = sel_lt(ZOL2, real(0.));
      ZOL2 = sel_gt(ZOL2, real(-9.9999));
      // INT(-ZOL*100.): ZOL in [-9.9999, 0] (a NaN is cleared by the clamps above), NZOL in 0..999
      const int NZOL = int(-zol[i] * real(100.));
      const real RZOL = -zol[i] * real(100.) - NZOL;
      const int NZOL10 = int(-ZOL10 * real(100.));
      const real RZOL10 = -ZOL10 * real(100.) - NZOL10;
      const int NZOL2 = int(-ZOL2 * real(100.));
      const real RZOL2 = -ZOL2 * real(100.) - NZOL2;
      psim[i] = PSIMTB[NZOL] + RZOL * (PSIMTB[NZOL + 1] - PSIMTB[NZOL]);
      psih[i] = PSIHTB[NZOL] + RZOL * (PSIHTB[NZOL + 1] - PSIHTB[NZOL]);
      PSIM10 = PSIMTB[NZOL10] + RZOL10 * (PSIMTB[NZOL10 + 1] - PSIMTB[NZOL10]);
      PSIH10 = PSIHTB[NZOL10] + RZOL10 * (PSIHTB[NZOL10 + 1] - PSIHTB[NZOL10]);
      PSIM2 = PSIMTB[NZOL2] + RZOL2 * (PSIMTB[NZOL2 + 1] - PSIMTB[NZOL2]);
      PSIH2 = PSIHTB[NZOL2] + RZOL2 * (PSIHTB[NZOL2 + 1] - PSIHTB[NZOL2]);
      psih[i] = sel_lt(psih[i], real(0.9) * gz1oz0[i]);
      psim[i] = sel_lt(psim[i], real(0.9) * gz1oz0[i]);
      PSIH2 = sel_lt(real(0.9) * GZ2OZ0, PSIH2);  // SC:683: the object code's operand order (header)
      PSIM10 = sel_lt(PSIM10, real(0.9) * GZ10OZ0);
      PSIH10 = sel_lt(PSIH10, real(0.9) * GZ10OZ0);
      rmol[i] = zol[i] / ZA;
    }
    (void)PSIM2;  // SC: PSIM2 is never read after loop 320
    // loop 330 (SC:695-821)
    const real DTG = THX - THGB;
    const real PSIX = gz1oz0[i] - psim[i];
    const real PSIX10 = GZ10OZ0 - PSIM10;
    real PSIT = sel_gt(real(2.), gz1oz0[i] - psih[i]);  // SC:701: the object code's operand order (header)
    real ZL;
    if ((xland[i] - real(1.5)) >= 0) {
      ZL = znt[i];
    } else {
      ZL = real(0.01);
    }
    real PSIQ = libm::log(karman * ust[i] * ZA / XKA + ZA / ZL) - psih[i];
    real PSIT2 = GZ2OZ0 - PSIH2;
    real PSIQ2 = libm::log(karman * ust[i] * real(2.) / XKA + real(2.) / ZL) - PSIH2;
    real PSIQ10 = libm::log(karman * ust[i] * real(10.) / XKA + real(10.) / ZL) - PSIH10;
    if ((xland[i] - real(1.5)) >= real(0.)) {  // SC:716-731
      const real VISC = (real(1.32) + real(0.009) * (SCR3 - real(273.15))) * real(1.E-5);
      const real RESTAR = ust[i] * znt[i] / VISC;
      real Z0T = (real(5.5e-5)) * libm::pow(RESTAR, -real(0.60));
      Z0T = sel_lt(Z0T, real(1.0e-4));
      Z0T = sel_gt(Z0T, real(2.0e-9));
      const real Z0Q = Z0T;
      PSIQ = sel_gt(libm::log((ZA + Z0Q) / Z0Q) - psih[i], real(2.));
      PSIT = sel_gt(libm::log((ZA + Z0T) / Z0T) - psih[i], real(2.));
      PSIQ2 = sel_gt(libm::log((real(2.) + Z0Q) / Z0Q) - PSIH2, real(2.));
      PSIT2 = sel_gt(libm::log((real(2.) + Z0T) / Z0T) - PSIH2, real(2.));
      PSIQ10 = sel_gt(libm::log((real(10.) + Z0Q) / Z0Q) - PSIH10, real(2.));
    }
    // SC:733-764 (ISFTCFLX = 0) and SC:771-792 (IZ0TLND = 0): no change
    ck[i] = (karman / PSIX10) * (karman / PSIQ10);  // SC:765-770 (present)
    cd[i] = (karman / PSIX10) * (karman / PSIX10);
    cka[i] = (karman / PSIX) * (karman / PSIQ);
    cda[i] = (karman / PSIX) * (karman / PSIX);
    ust[i] = real(0.5) * ust[i] + real(0.5) * karman * wspd[i] / PSIX;
    const real WSPDI = std::sqrt(ux[i] * ux[i] + vx[i] * vx[i]);
    ustm[i] = real(0.5) * ustm[i] + real(0.5) * karman * WSPDI / PSIX;  // SC:797-799 (present)
    u10[i] = ux[i] * PSIX10 / PSIX;
    v10[i] = vx[i] * PSIX10 / PSIX;
    th2[i] = THGB + DTG * PSIT2 / PSIT;
    q2[i] = qsfc[i] + (QX - qsfc[i]) * PSIQ2 / PSIQ;
    t2[i] = th2[i] * libm::pow(psfcpa[i] / p1000mb, rovcp);
    if ((xland[i] - real(1.5)) < real(0.)) ust[i] = sel_gt(ust[i], real(0.1));
    mol[i] = karman * DTG / PSIT / PRT;
    const real DENOMQ = PSIQ, DENOMQ2 = PSIQ2, DENOMT2 = PSIT2;
    fm[i] = PSIX;
    fh[i] = PSIT;
    // SC:826-832 (SCM_FORCE_FLUX = 0)
    qfx[i] = real(0.);
    hfx[i] = real(0.);
    // loop 360 (SC:839-883), ISFFLX = 1, ISFTCFLX = 0
    if ((xland[i] - real(1.5)) >= 0) {
      znt[i] = CZO * ust[i] * ust[i] / g + real(0.11) * real(1.5E-5) / ust[i];
      znt[i] = sel_lt(znt[i], real(2.85e-3));
    }
    flqc[i] = RHOX * mavail[i] * ust[i] * karman / DENOMQ;
    const real DTTHX = std::fabs(THX - THGB);
    if (DTTHX > real(1.E-5)) {
      flhc[i] = cpm[i] * RHOX * ust[i] * mol[i] / (THX - THGB);
    } else {
      flhc[i] = real(0.);
    }
    // loop 370 (SC:893-897)
    qfx[i] = flqc[i] * (qsfc[i] - QX);
    qfx[i] = sel_gt(qfx[i], real(0.));
    lh[i] = xlv * qfx[i];
    // loop 400 (SC:902-915)
    if (xland[i] - real(1.5) > real(0.)) {
      hfx[i] = flhc[i] * (THGB - THX);
    } else if (xland[i] - real(1.5) < real(0.)) {
      hfx[i] = flhc[i] * (THGB - THX);
      hfx[i] = sel_gt(hfx[i], real(-250.));
    }
    // SC:919-932
    chs[i] = ust[i] * karman / DENOMQ;
    cqs2[i] = ust[i] * karman / DENOMQ2;
    chs2[i] = ust[i] * karman / DENOMT2;
  }
};

}  // namespace cppmpas::phys::sfclay
