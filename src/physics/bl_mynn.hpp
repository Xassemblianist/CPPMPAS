// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MYNN planetary boundary layer as MPAS-Atmosphere v8.4.2 runs it: MMM-physics a4baf7f (the reference executable's
// physics_mmm; cppmpas-data `inputs` mmm-physics-a4baf7f.tar.gz) bl_mynn.F90 (BM), bl_mynn_subroutines.F90 (BS) and
// mynn_shared.F90 (MS), statement by statement, one column per call (CPPMPAS_HD, the k loops inside the thread).
// Written from MPAS's Fortran: CPPWRF ports MYNN-EDMF v6 (WRF 4.8), whose routines differ from this v5 line, so no
// CPPWRF code is shared.
//
// Ported: bl_mynn_init (BM:24-122), bl_mynn_run for one column (BM:130-1240) with the config_mynn_* options as
// MPAS passes them (module_bl_mynn.F:309-337), and from BS: mym_initialize (473-633), mym_level2 (677-788),
// mym_length (808-1202, mixlength 0, 1 and 2) with boulac_length (1376-1526), mym_turbulence (1577-2108, closure
// 2.5 and 3), mym_predict (2156-2526), mym_condensation (2562-2981, cloudpdf 0, 1 and 2), mynn_tendencies
// (2987-4092, mixqt, cloudmix), moisture_check (4095-4182), retrieve_exchange_coeffs (4316-4340), tridiag2
// (4380-4412), get_pblh (4475-4615), dmp_mf (4637-5785, with momentum and TKE transport; no chemistry),
// condensation_edmf (5789-5846), DDMF_JPL (5892-6269) up to its stratocumulus branch, scale_aware (6273-6344),
// phim (6346-6395), phih (6398-6444), topdown_cloudrad (6446-6560); MS esat_blend, qsat_blend (waterice absent),
// xl_blend. Hard errors: DDMF_JPL's stratocumulus branch (an unset first guess in MPAS, ddmf_jpl), bl_mynn_cloudpdf
// < 0 (BS:2960), spp_pbl > 0, icloud_bl > 0, the black-carbon aerosols (flag_qnbca) and ozone (flag_qoz) (BlMynnOptions::refused and the
// driver); which option values and sets run: check_physics_supported. The number concentrations of the
// aerosol-aware Thompson scheme (flag_qnc / qnwfa / qnifa: nc, nwfa, nifa) are mixed as MPAS mixes them, under
// bl_mynn_cloudmix and bl_mynn_mixscalars (mynn_tendencies BS:3653-3772, 3915-3924, 4018-4035; their mass flux in
// dmp_mf; BM:1097-1116).
//
// Reference object code (bin/atmosphere_model sha256 524a1cf4...): bl_mynn.F90, bl_mynn_subroutines.F90 and
// mynn_shared.F90 compiled standalone with the reference flags (gfortran 14.2 -O3 -ffree-line-length-none
// -fconvert=big-endian -ffree-form -fdefault-real-8 -fdefault-double-8, no -Dmpas, as the build log) are
// instruction-identical to the executable's (normalised objdump, 0 differing lines in all 24 routines). No FMA, no
// ymm register. Every untyped literal is a double (-fdefault-real-8). The libm calls (-g build, objdump -l):
//  * libmvec lanes (pairs of iterations from the loop start; the odd last iteration and a 1-trip loop call the scalar
//    function: lane(i, n)):
//      BM:975 qke1(k)**1.5 _ZGVbN2vv_pow and BM:978 exp(-10000./max(p1(k),1.)) _ZGVbN2v_exp, the dissipative heating
//        loop k = kts..kte-1;
//      BS:5033 l**d in DMP_mf's second plume loop i = 1..8 (four pairs, _ZGVbN2vv_pow); the first loop (BS:5007,
//        the sum cn) calls the scalar pow, so the two loops' l**d may differ.
//  * scalar libm (FMA variants, core/libm.hpp): pow (mym_initialize 586, 589, 601; mym_length 1110, 1132, 1178;
//    mym_condensation 2635-2636; DMP_mf 5046, 5071; condensation_edmf 5812; scale_aware 6298, 6328; phim / phih),
//    tanh (mym_length 1135 = 1162 = 1182, computed once; get_pblh 4594; DMP_mf 4977-5015), exp (mym_condensation
//    2863, 2919-2923; DMP_mf 5716-5720), atan (2856, 5661, phim / phih), log10 (2833, 2841), log (phim / phih).
//    Powers with a real exponent stay pow calls (x**0.5 in phih included); x**2. and integer powers are multiplies.
//  * folded constants (no call in the object; the .rodata value is used): mym_initialize's (b1*pmz)**(2.0/3.0)
//    (BS:529, 0x4020a402fcc79298) and phh*b2/(b1*pmz)**(1.0/3.0) (BS:537, 0x4014cd03bbf9773e; pmz = phh = 1. are
//    constants there), and exp(-1.) of BS:2869-2870 (0x3fd78b56362cef38).
//  * MAX(a, b) and MIN(a, b) are maxsd / minsd with a as the destination: a > b ? a : b, a < b ? a : b.
#include <cmath>
#include <cstdio>
#include <limits>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/libm.hpp"
#include "core/precision.hpp"
#include "core/minmax.hpp"
#include "physics/bl_mynn_common.hpp"

namespace cppmpas::phys::mynn {

inline constexpr int kMaxLevels = 100;      // nVertLevels <= kMaxLevels
inline constexpr int KM = kMaxLevels + 3;   // 1-based levels 1..kte+1
inline constexpr int NUP = 8;               // BS:4718
// A column's bytes in the GPU's work buffer (core/column_work.hpp): the level arrays of every routine below
// (BlMynnKernel 121, mym_length 5 and boulac_length 2, mym_initialize 13, mym_turbulence 6, tridiag2 2,
// mym_predict 16, mym_condensation 6, mynn_tendencies 20, dmp_mf 9 and its 15 plume arrays of NUP + 1), a bound of
// any call path.
inline constexpr std::size_t kWorkBytes =
    column_bytes<real>(KM) * (121 + 5 + 2 + 13 + 6 + 2 + 16 + 6 + 20 + 9) + column_bytes<real>(KM * (NUP + 1)) * 15;

// SQRT in the argument's kind (sqrtsd / sqrtss): a float argument gives a float, so the arithmetic around it stays in
// the working precision (__builtin_sqrt would return a double and carry the expression into double in FP32)
CPPMPAS_HD inline float msqrt(float x) { return std::sqrt(x); }
CPPMPAS_HD inline double msqrt(double x) { return __builtin_sqrt(x); }
// MAX(a, b): maxsd / maxss, a the destination; MIN(a, b): minsd / minss. Arguments of two kinds (the
// kind_phys8 locals of mym_turbulence and mym_condensation with a kind_phys one) in the wider kind, as gfortran.
// The source operand b is the result when either is a NaN (and on a +0 / -0 tie), so the operands are in the order
// of MPAS's object code, which is not always the Fortran text's (gfortran makes a constant the source of most
// MIN / MAX, but not all, and the vectorised and scalar copies of a loop may differ). The comments write the
// instruction AT&T-style, `maxsd src, dst`.
template <class A, class B>
CPPMPAS_HD inline auto fmx(A a, B b) {
  using T = decltype(a + b);
  return sel_gt(T(a), T(b));
}
template <class A, class B>
CPPMPAS_HD inline auto fmn(A a, B b) {
  using T = decltype(a + b);
  return sel_lt(T(a), T(b));
}
CPPMPAS_HD inline real fabs_(real a) { return __builtin_fabs(a); }  // ABS: andpd (sign cleared)
// a * b and a + b with a the destination of mulsd / addsd (mulss / addss): of two NaN operands the CPU returns the
// destination's, and GCC chooses the operand order of a commutative operation itself. Where MPAS's object makes a
// NaN's sign depend on that choice (phim, phih) the operand that is the destination there comes first. The finite
// result is a * b (a + b), as written either way. On the device a plain * (+): a GPU's NaN results are its own.
// The templates carry both dialects ({AT&T|Intel}: GCC picks the one -masm selects, unit_mynn_dst_order builds them
// with -masm=intel); no SSE2 (an i386 build without it), CUDA or HIP device code: the plain operator.
#if (defined(__x86_64__) || defined(__i386__)) && defined(__SSE2__) && !defined(__CUDA_ARCH__) && \
    !defined(__HIP_DEVICE_COMPILE__)
#define CPPMPAS_X86_DST_ASM 1
#endif
CPPMPAS_HD inline real mul_dst(real a, real b) {
#if defined(CPPMPAS_X86_DST_ASM)
#if defined(CPPMPAS_SINGLE_PRECISION)
  asm("{mulss %1, %0|mulss %0, %1}" : "+x"(a) : "x"(b));
#else
  asm("{mulsd %1, %0|mulsd %0, %1}" : "+x"(a) : "x"(b));
#endif
  return a;
#else
  return a * b;
#endif
}
CPPMPAS_HD inline real add_dst(real a, real b) {
#if defined(CPPMPAS_X86_DST_ASM)
#if defined(CPPMPAS_SINGLE_PRECISION)
  asm("{addss %1, %0|addss %0, %1}" : "+x"(a) : "x"(b));
#else
  asm("{addsd %1, %0|addsd %0, %1}" : "+x"(a) : "x"(b));
#endif
  return a;
#else
  return a + b;
#endif
}
// the libmvec rule (CPPWRF 7fac5bf src/core/backend.hpp:197): lanes for the pairs from the loop start, the scalar
// libm for an odd last iteration and a 1-trip loop; i is the 0-based iteration, n the trip count
CPPMPAS_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }
// +Inf in the working precision (gfortran's MAXVAL scan and seed, dmp_mf)
inline constexpr real kInf = std::numeric_limits<real>::infinity();
// the FP32 build (MPAS PRECISION=single), where MPAS single's object orders an operand pair differently
inline constexpr bool kSingle = sizeof(real) == 4;
// MPAS single's clamps of BS:2321 and BS:2386: the loop in fours, the rest (n % 4 iterations) a scalar epilogue
// unrolled three times whose third copy has the clamp's variable as the source operand (it wins on a NaN): true for
// that iteration (i = n - 1 when n % 4 == 3) in the FP32 build, never in FP64
CPPMPAS_HD inline bool epi3_var(int i, int n) {
#if defined(CPPMPAS_SINGLE_PRECISION)
  return n % 4 == 3 && i == n - 1;
#else
  (void)i;
  (void)n;
  return false;
#endif
}

// ---- mynn_shared.F90 ----
inline constexpr real j0 = real(.611583699e03), j1 = real(.444606896e02), j2 = real(.143177157e01), j3 = real(.264224321e-1),
                      j4 = real(.299291081e-3), j5 = real(.203154182e-5), j6 = real(.702620698e-8), j7 = real(.379534310e-11),
                      j8 = -real(.321582393e-13);
inline constexpr real k0 = real(.609868993e03), k1 = real(.499320233e02), k2 = real(.184672631e01), k3 = real(.402737184e-1),
                      k4 = real(.565392987e-3), k5 = real(.521693933e-5), k6 = real(.307839583e-7), k7 = real(.105785160e-9),
                      k8 = real(.161444444e-12);
CPPMPAS_HD inline real esat_l(real xc) {
  return j0 + xc * (j1 + xc * (j2 + xc * (j3 + xc * (j4 + xc * (j5 + xc * (j6 + xc * (j7 + xc * j8)))))));
}
CPPMPAS_HD inline real esat_i(real xc) {
  return k0 + xc * (k1 + xc * (k2 + xc * (k3 + xc * (k4 + xc * (k5 + xc * (k6 + xc * (k7 + xc * k8)))))));
}
// MS:46-63
CPPMPAS_HD inline real esat_blend(real t, real t0c, real tic) {
  const real xc = fmx(t - t0c, -real(80.));
  if (t >= t0c) return esat_l(xc);
  if (t <= tic) return esat_i(xc);
  const real esl = esat_l(xc);
  const real esi = esat_i(xc);
  const real chi = (real(273.16) - t) / real(20.16);
  return (real(1.) - chi) * esl + chi * esi;
}
// MS:67-97 (waterice absent: wrt = 'b')
CPPMPAS_HD inline real qsat_blend(real t, real t0c, real tic, real p) {
  const real xc = fmx(t - t0c, -real(80.));
  if (t >= t0c) {
    const real esl = esat_l(xc);
    return real(0.622) * esl / (p - esl);
  }
  if (t <= tic) {
    const real esi = esat_i(xc);
    return real(0.622) * esi / (p - esi);
  }
  const real esl = esat_l(xc);
  const real esi = esat_i(xc);
  const real rslf = real(0.622) * esl / (p - esl);
  const real rsif = real(0.622) * esi / (p - esi);
  const real chi = (t0c - t) / (t0c - tic);
  return (real(1.) - chi) * rslf + chi * rsif;
}
// MS:101-118
CPPMPAS_HD inline real xl_blend(real t, real t0c, real tic, real cice, real cliq, real cpv, real xls, real xlv) {
  if (t >= t0c) return xlv + (cpv - cliq) * (t - t0c);
  if (t <= tic) return xls + (cpv - cice) * (t - t0c);
  const real xlvt = xlv + (cpv - cliq) * (t - t0c);
  const real xlst = xls + (cpv - cice) * (t - t0c);
  const real chi = (t0c - t) / (t0c - tic);
  return (real(1.) - chi) * xlvt + chi * xlst;
}

// ---- bl_mynn_subroutines.F90 ----
// Column arrays are 1-based (index k = Fortran k), kts = 1.

// BS:677-788
CPPMPAS_HD inline void mym_level2(const Const& C, int kte, const real* dz, const real* u, const real* v,
                                  const real* thl, const real* thetav, const real* qw, const real* ql,
                                  const real* vt, const real* vq, real* dtl, real* dqw, real* dtv, real* gm,
                                  real* gh, real* sm, real* sh) {
  (void)thetav;
  (void)ql;
  const int kts = 1;
  for (int k = kts + 1; k <= kte; ++k) {  // BS:725
    const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
    const real afk = dz[k] / (dz[k] + dz[k - 1]);
    const real abk = real(1.0) - afk;
    real duz = (u[k] - u[k - 1]) * (u[k] - u[k - 1]) + (v[k] - v[k - 1]) * (v[k] - v[k - 1]);
    duz = duz / (dzk * dzk);
    const real dtz = (thl[k] - thl[k - 1]) / (dzk);
    const real dqz = (qw[k] - qw[k - 1]) / (dzk);
    const real vtt = real(1.0) + vt[k] * abk + vt[k - 1] * afk;  // BS:734
    const real vqq = C.tv0 + vq[k] * abk + vq[k - 1] * afk;
    const real dtq = vtt * dtz + vqq * dqz;
    dtl[k] = dtz;  // BS:740
    dqw[k] = dqz;
    dtv[k] = dtq;
    gm[k] = duz;  // BS:747
    gh[k] = -dtq * C.gtr;
    const real ri = -gh[k] / fmx(duz, real(1.0e-10));  // BS:751
    real a2fac;
    if (CKmod == 1) {  // BS:754
      // BS:755 MAX(ri,0.0): the loop is vectorised (lane(i, n): maxpd / maxps with 0. the source, 0. wins on a NaN) and
      // its odd last iteration and a 1-trip loop are scalar (`pxor %xmm0,%xmm0; maxsd %xmm9,%xmm0`: ri wins)
      a2fac = real(1.) / (real(1.) + (lane(k - (kts + 1), kte - kts) ? fmx(ri, real(0.0)) : fmx(real(0.0), ri)));
    } else {
      a2fac = real(1.);
    }
    const real rfc = g1 / (g1 + g2);  // BS:760
    const real f1 = b1 * (g1 - c1) + real(3.0) * a2 * a2fac * (real(1.0) - c2) * (real(1.0) - c5) + real(2.0) * a1 * (real(3.0) - real(2.0) * c2);
    const real f2 = b1 * (g1 + g2) - real(3.0) * a1 * (real(1.0) - c2);
    const real rf1 = b1 * (g1 - c1) / f1;
    const real rf2 = b1 * g1 / f2;
    const real smc = a1 / (a2 * a2fac) * f1 / f2;
    const real shc = real(3.0) * (a2 * a2fac) * (g1 + g2);
    const real ri1 = real(0.5) / smc;  // BS:769
    const real ri2 = rf1 * smc;
    const real ri3 = real(4.0) * rf2 * smc - real(2.0) * ri2;
    const real ri4 = ri2 * ri2;
    const real rf = fmn(ri1 * (ri + ri2 - msqrt(ri * ri - ri3 * ri + ri4)), rfc);  // BS:775
    sh[k] = shc * (rfc - rf) / (real(1.0) - rf);
    sm[k] = smc * (rf1 - rf) / (rf2 - rf) * sh[k];
  }
}

// BS:1376-1526 boulac_length (inlined in mym_length's object code; no libm call)
CPPMPAS_HD inline void boulac_length(int kte, const real* zw, const real* dz, const real* qtke, const real* theta,
                                     real* lb1, real* lb2, real gtr,
    CPPMPAS_COLUMN_CURSOR) {
  const int kts = 1;
  CPPMPAS_COLUMN_ARRAY(real, dlu, KM)
  CPPMPAS_COLUMN_ARRAY(real, dld, KM)
  const real Lmax = real(2000.);  // BS:1394
  for (int iz = kts; iz <= kte; ++iz) {  // BS:1400
    real zup = real(0.);
    dlu[iz] = zw[kte + 1] - zw[iz] - dz[iz] * real(0.5);
    real zzz = real(0.);
    real zup_inf = real(0.);
    const real beta = gtr;
    if (iz < kte) {  // BS:1411
      int found = 0;
      int izz = iz;
      while (found == 0) {
        if (izz < kte) {
          const real dzt = dz[izz];
          zup = zup - beta * theta[iz] * dzt;
          zup = zup + beta * (theta[izz + 1] + theta[izz]) * dzt * real(0.5);
          zzz = zzz + dzt;
          if (qtke[iz] < zup && qtke[iz] >= zup_inf) {  // BS:1422
            const real bbb = (theta[izz + 1] - theta[izz]) / dzt;
            real tl;
            if (bbb != real(0.)) {
              const real bt = beta * (theta[izz] - theta[iz]);
              tl = (-bt + msqrt(fmx(bt * bt + real(2.) * bbb * beta * (qtke[iz] - zup_inf), real(0.)))) / bbb / beta;
            } else {
              if (theta[izz] != theta[iz]) {
                tl = (qtke[iz] - zup_inf) / (beta * (theta[izz] - theta[iz]));
              } else {
                tl = real(0.);
              }
            }
            dlu[iz] = zzz - dzt + tl;
            found = 1;
          }
          zup_inf = zup;
          izz = izz + 1;
        } else {
          found = 1;
        }
      }
    }
    real zdo = real(0.);  // BS:1450
    real zdo_sup = real(0.);
    dld[iz] = zw[iz];
    zzz = real(0.);
    if (iz > kts) {
      int found = 0;
      int izz = iz;
      while (found == 0) {
        if (izz > kts) {
          const real dzt = dz[izz - 1];
          zdo = zdo + beta * theta[iz] * dzt;
          zdo = zdo - beta * (theta[izz - 1] + theta[izz]) * dzt * real(0.5);
          zzz = zzz + dzt;
          if (qtke[iz] < zdo && qtke[iz] >= zdo_sup) {  // BS:1467
            const real bbb = (theta[izz] - theta[izz - 1]) / dzt;
            real tl;
            if (bbb != real(0.)) {
              const real bt = beta * (theta[izz] - theta[iz]);
              tl = (bt + msqrt(fmx(bt * bt + real(2.) * bbb * beta * (qtke[iz] - zdo_sup), real(0.)))) / bbb / beta;
            } else {
              if (theta[izz] != theta[iz]) {
                tl = (qtke[iz] - zdo_sup) / (beta * (theta[izz] - theta[iz]));
              } else {
                tl = real(0.);
              }
            }
            dld[iz] = zzz - dzt + tl;
            found = 1;
          }
          zdo_sup = zdo;
          izz = izz - 1;
        } else {
          found = 1;
        }
      }
    }
    dld[iz] = fmn(dld[iz], zw[iz + 1]);  // BS:1505
    // BS:1429 / 1478 max(0.,..): 0. the source (0. wins on a NaN); BS:1506 min(dlu,dld): `minsd dlu,dld` (dlu wins)
    lb1[iz] = fmn(dld[iz], dlu[iz]);
    // BS:1508-1509 MAX(0.1,MIN(x,1000.)): maxsd 0.1, MIN(..) (0.1 wins on a NaN)
    dlu[iz] = fmx(fmn(dlu[iz], real(1000.)), real(0.1));
    dld[iz] = fmx(fmn(dld[iz], real(1000.)), real(0.1));
    lb2[iz] = msqrt(dlu[iz] * dld[iz]);
    lb1[iz] = lb1[iz] / (real(1.) + (lb1[iz] / Lmax));
    lb2[iz] = lb2[iz] / (real(1.) + (lb2[iz] / Lmax));
    if (iz == kte) {
      lb1[kte] = lb1[kte - 1];
      lb2[kte] = lb2[kte - 1];
    }
  }
}

// BS:808-1202 for bl_mynn_mixlength 0 (CASE (0), BS:880-958), 1 (CASE (1), BS:960-1057) and 2 (CASE (2),
// BS:1059-1192). Only scalar libm calls: pow (BS:919, 945; 1008, 1038; 1110, 1132, 1178) and tanh (BS:1042, 1135);
// CASE (0)'s wt (BS:950) is not used and has no call in the object.
CPPMPAS_HD inline void mym_length(const Const& C, int kte, real xland, const real* dz, real dx, const real* zw,
                                  real rmo, real flt, real fltv, real flq, const real* vt, const real* vq,
                                  const real* u1, const real* v1, const real* qke, const real* dtv, real* el,
                                  real zi, const real* theta, real* qkw, real Psig_bl, const real* cldfra_bl1D,
                                  int bl_mynn_mixlength, const real* edmf_w1, const real* edmf_a1,
    CPPMPAS_COLUMN_CURSOR) {
  (void)xland;
  (void)dx;
  const int kts = 1;
  if (bl_mynn_mixlength == 0) {  // BS:880 ORIGINAL MYNN MIXING LENGTH + BouLac
    const real cns = real(2.7), alp1 = real(0.23), alp2 = real(1.0), alp3 = real(5.0), alp4 = real(100.);
    const real zi2 = fmn(zw[kte - 2], real(10000.));  // BS:890 MIN(10000.,zw(kte-2)): minsd 10000., zw (the constant wins on a NaN)
    real h1 = fmx(real(0.3) * zi2, real(300.));              // mindz
    h1 = fmn(h1, real(750.));                          // maxdz
    const real h2 = h1 / real(2.0);
    (void)h2;  // BS:950 wt is not used
    qkw[kts] = msqrt(fmx(qke[kts], real(1.0e-10)));  // BS:895
    for (int k = kts + 1; k <= kte; ++k) {
      const real afk = dz[k] / (dz[k] + dz[k - 1]);
      const real abk = real(1.0) - afk;
      qkw[k] = msqrt(fmx(qke[k] * abk + qke[k - 1] * afk, real(1.0e-3)));
    }
    real elt = real(1.0e-5);  // BS:902
    real vsc = real(1.0e-5);
    int k = kts + 1;
    real zwk = zw[k];
    while (zwk <= zi2 + h1) {  // BS:908 (no bound on k in MPAS)
      if (k > kte) {
        kernel_fail("mym_length: zi2 + h1 is above the model top (MPAS reads dz and qkw past kte there)");
        return;
      }
      const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
      const real qdz = fmx(qkw[k] - qmin, real(0.03)) * dzk;
      elt = elt + qdz * zwk;
      vsc = vsc + qdz;
      k = k + 1;
      zwk = zw[k];
    }
    elt = alp1 * elt / vsc;  // BS:917
    const real vflx = (vt[kts] + real(1.0)) * flt + (vq[kts] + C.tv0) * flq;
    vsc = libm::pow(C.gtr * elt * fmx(vflx, real(0.0)), real(1.0) / real(3.0));  // BS:919
    el[kts] = real(0.0);  // BS:922
    for (k = kts + 1; k <= kte; ++k) {  // BS:925
      zwk = zw[k];
      real elb, elf;
      if (dtv[k] > real(0.0)) {  // BS:929
        const real bv = msqrt(C.gtr * dtv[k]);
        elb = alp2 * qkw[k] / bv * (real(1.0) + alp3 / alp2 * msqrt(vsc / (bv * elt)));
        elf = alp2 * qkw[k] / bv;
      } else {
        elb = real(1.0e10);
        elf = elb;
      }
      real els;
      if (rmo > real(0.0)) {  // BS:942
        els = C.karman * zwk / (real(1.0) + cns * fmn(zwk * rmo, zmax));
      } else {
        els = C.karman * zwk * libm::pow(real(1.0) - alp4 * zwk * rmo, real(0.2));
      }
      el[k] = fmn(elb / (elb / elt + elb / els + real(1.0)), elf);  // BS:952
    }
    return;
  }
  if (bl_mynn_mixlength == 1) {  // BS:960 NONLOCAL (using BouLac) FORM OF MIXING LENGTH
    CPPMPAS_COLUMN_ARRAY(real, qtke, KM)
    CPPMPAS_COLUMN_ARRAY(real, thetaw, KM)
    CPPMPAS_COLUMN_ARRAY(real, elBLmin, KM)
    CPPMPAS_COLUMN_ARRAY(real, elBLavg, KM)
    const real ugrid = msqrt(u1[kts] * u1[kts] + v1[kts] * v1[kts]);  // BS:962
    const real uonset = real(15.);
    const real wt_u = (real(1.0) - fmn(fmx(ugrid - uonset, real(0.0)) / real(30.0), real(0.5)));
    const real cns = real(2.7), alp1 = real(0.23), alp2 = real(0.3), alp3 = real(2.5) * wt_u, alp4 = real(5.0), alp5 = real(0.3), alp6 = real(50.);
    const real zi2 = fmx(zi, real(300.));  // BS:974
    real h1 = fmx(real(0.3) * zi2, real(300.));
    h1 = fmn(h1, real(600.));
    const real h2 = h1 / real(2.0);
    qtke[kts] = fmx(real(0.5) * qke[kts], real(0.01));  // BS:979
    thetaw[kts] = theta[kts];
    qkw[kts] = msqrt(fmx(qke[kts], real(1.0e-10)));
    for (int k = kts + 1; k <= kte; ++k) {  // BS:983
      const real afk = dz[k] / (dz[k] + dz[k - 1]);
      const real abk = real(1.0) - afk;
      qkw[k] = msqrt(fmx(qke[k] * abk + qke[k - 1] * afk, real(1.0e-3)));
      qtke[k] = real(0.5) * (qkw[k] * qkw[k]);
      thetaw[k] = theta[k] * abk + theta[k - 1] * afk;
    }
    real elt = real(1.0e-5);  // BS:991
    real vsc = real(1.0e-5);
    int k = kts + 1;
    real zwk = zw[k];
    while (zwk <= zi2 + h1) {  // BS:997 (no bound on k in MPAS)
      if (k > kte) {
        kernel_fail("mym_length: zi2 + h1 is above the model top (MPAS reads dz and qkw past kte there)");
        return;
      }
      const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
      const real qdz = fmn(fmx(qkw[k] - qmin, real(0.03)), real(30.0)) * dzk;
      elt = elt + qdz * zwk;
      vsc = vsc + qdz;
      k = k + 1;
      zwk = zw[k];
    }
    // BS:1004 MAX(alp1*elt/vsc, 10.): FP64 maxsd 10., x (10. wins on a NaN); FP32 `movss 10.,%xmm5; maxss %xmm7,%xmm5`
    // (x wins). The MIN with 400. returns 400. in both.
#if defined(CPPMPAS_SINGLE_PRECISION)
    elt = fmn(fmx(real(10.), alp1 * elt / vsc), real(400.));
#else
    elt = fmn(fmx(alp1 * elt / vsc, real(10.)), real(400.));
#endif
    const real vflx = fltv;
    vsc = libm::pow(C.gtr * elt * fmx(real(0.0), vflx), onethird);  // BS:1008 MAX(vflx, 0.0): maxsd vflx, 0. (vflx wins on a NaN)
    el[kts] = real(0.0);  // BS:1011
    boulac_length(kte, zw, dz, qtke, thetaw, elBLmin, elBLavg, C.gtr, cppmpas_cw_);  // BS:1015
    for (k = kts + 1; k <= kte; ++k) {  // BS:1017
      zwk = zw[k];
      real elb, elf;
      if (dtv[k] > real(0.0)) {  // BS:1021
        const real bv = fmx(msqrt(C.gtr * dtv[k]), real(0.0001));
        elb = fmx(alp2 * qkw[k], alp6 * edmf_a1[k - 1] * edmf_w1[k - 1]) / bv *
              (real(1.0) + alp3 * msqrt(vsc / (bv * elt)));
        elb = fmn(elb, zwk);
        elf = real(1.0) * qkw[k] / bv;
        elBLavg[k] = fmx(elBLavg[k], alp6 * edmf_a1[k - 1] * edmf_w1[k - 1] / bv);
      } else {
        elb = real(1.0e10);
        elf = elb;
      }
      real els;
      if (rmo > real(0.0)) {  // BS:1035
        els = C.karman * zwk / (real(1.0) + cns * fmn(zwk * rmo, zmax));
      } else {
        els = C.karman * zwk * libm::pow(real(1.0) - alp4 * zwk * rmo, real(0.2));
      }
      const real wt = real(.5) * libm::tanh((zwk - (zi2 + h1)) / h2) + real(.5);  // BS:1042
      el[k] = msqrt(els * els / (real(1.) + (els * els / (elt * elt))));  // BS:1050
      el[k] = fmn(el[k], elb);
      el[k] = fmn(el[k], elf);
      el[k] = el[k] * (real(1.) - wt) + alp5 * elBLavg[k] * wt;
      el[k] = el[k] * Psig_bl;  // BS:1055
    }
    return;
  }
  (void)flt;
  (void)flq;
  (void)vt;
  (void)vq;
  (void)theta;
  const real ctau = real(1000.);  // BS:873
  CPPMPAS_COLUMN_ARRAY(real, qtke, KM)
  // BS:1061-1069 (Uonset and Ugrid are not used)
  (void)u1;
  (void)v1;
  const real cns = real(3.5), alp1 = real(0.22), alp2 = real(0.30), alp3 = real(2.0), alp4 = real(5.0), alp5 = alp2, alp6 = real(50.0);
  const real zi2 = fmx(zi, real(300.));  // BS:1073
  real h1 = fmx(real(0.3) * zi2, real(300.));  // BS:1076
  h1 = fmn(h1, real(600.));
  const real h2 = h1 * real(0.5);
  qtke[kts] = fmx(real(0.5) * qke[kts], real(0.01));  // BS:1080
  qkw[kts] = msqrt(fmx(qke[kts], real(1.0e-4)));
  for (int k = kts + 1; k <= kte; ++k) {  // BS:1083
    const real afk = dz[k] / (dz[k] + dz[k - 1]);
    const real abk = real(1.0) - afk;
    qkw[k] = msqrt(fmx(qke[k] * abk + qke[k - 1] * afk, real(1.0e-3)));
    qtke[k] = real(0.5) * (qkw[k] * qkw[k]);
  }
  real elt = real(1.0e-5);  // BS:1090
  real vsc = real(1.0e-5);
  const real PBLH_PLUS_ENT = fmx(zi + h1, real(100.));  // BS:1094
  int k = kts + 1;
  real zwk = zw[k];
  while (zwk <= PBLH_PLUS_ENT) {
    // BS:1094-1104 has no bound on k: with the PBL top above the column MPAS reads dz(k), qkw(k) past kte (undefined)
    if (k > kte) {
      kernel_fail("mym_length: zi + h1 is above the model top (MPAS reads dz and qkw past kte there)");
      return;
    }
    const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
    const real qdz = fmn(fmx(qkw[k] - qmin, real(0.03)), real(30.0)) * dzk;
    elt = elt + qdz * zwk;
    vsc = vsc + qdz;
    k = k + 1;
    zwk = zw[k];
  }
  elt = fmn(fmx(alp1 * elt / vsc, real(10.)), real(400.));  // BS:1106
  const real vflx = fltv;  // BS:1109
  vsc = libm::pow(C.gtr * elt * fmx(real(0.0), vflx), onethird);  // BS:1110 maxsd vflx, 0. (vflx wins on a NaN)
  el[kts] = real(0.0);  // BS:1113
  // the wstar of BS:1132 = 1159 (loop invariant, one pow in the object)
  const real wstar = real(1.25) * libm::pow(C.gtr * zi * fmx(vflx, real(1.0e-4)), onethird);
  for (k = kts + 1; k <= kte; ++k) {  // BS:1116
    zwk = zw[k];
    const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
    const real cldavg = real(0.5) * (cldfra_bl1D[k - 1] + cldfra_bl1D[k]);
    (void)cldavg;
    // tanh of BS:1135 = 1162 = 1182: one call per level
    const real wt = real(.5) * libm::tanh((zwk - (zi2 + h1)) / h2) + real(.5);
    real elb, elf, elb_mf;
    if (dtv[k] > real(0.0)) {  // BS:1122
      const real bv = fmx(msqrt(C.gtr * dtv[k]), real(0.001));
      // BS:1126: gfortran unswitches the level loop on rmo > 0 (BS:1175), and its two copies put the MAX's operands
      // the other way round (dbl 11cd: maxsd alp2*qkw(k) as the source, the rmo > 0 copy; 1f12: the mass-flux term
      // as the source; sgl 15ce / 23c2 the same): a NaN mass-flux term keeps alp2*qkw(k) when rmo > 0
      const real mf_term = alp6 * edmf_a1[k - 1] * edmf_w1[k - 1];
      elb_mf = (rmo > real(0.0) ? fmx(mf_term, alp2 * qkw[k]) : fmx(alp2 * qkw[k], mf_term)) / bv *
               (real(1.0) + alp3 * msqrt(vsc / (bv * elt)));
      elb = fmn(fmx(alp5 * qkw[k], alp6 * edmf_a1[k] * edmf_w1[k]) / bv, zwk);
      real tau_cloud = fmn(fmx(real(30.), ctau * wstar / C.grav), real(150.));  // BS:1133 maxsd x, 30. (x wins on a NaN)
      tau_cloud = tau_cloud * (real(1.) - wt) + real(50.) * wt;                 // BS:1136
      // BS:1137 / 1166 MIN(qtke(k),40.): one minsd for both, 40. the destination (qtke(k) wins on a NaN), both copies
      elf = fmn(fmx(tau_cloud * msqrt(fmn(real(40.), qtke[k])), alp6 * edmf_a1[k] * edmf_w1[k] / bv), zwk);
    } else {
      real tau_cloud = fmn(fmx(ctau * wstar / C.grav, real(50.)), real(200.));  // BS:1160
      tau_cloud = tau_cloud * (real(1.) - wt) + fmx(dzk * real(0.25), real(100.)) * wt;  // BS:1164 MAX(100.,dzk*0.25): maxsd 100., x (100. wins on a NaN)
      elb = fmn(tau_cloud * msqrt(fmn(real(40.), qtke[k])), zwk);
      elf = elb;
      elb_mf = elb;
    }
    elf = elf / (real(1.) + (elf / real(800.)));  // BS:1171
    elb_mf = fmx(elb_mf, real(0.01));
    real els;
    if (rmo > real(0.0)) {  // BS:1175
      els = C.karman * zwk / (real(1.0) + cns * fmn(zwk * rmo, zmax));
    } else {
      els = C.karman * zwk * libm::pow(real(1.0) - alp4 * zwk * rmo, real(0.2));
    }
    el[k] = msqrt(els * els / (real(1.) + (els * els / (elt * elt)) + (els * els / (elb_mf * elb_mf))));
    el[k] = el[k] * (real(1.) - wt) + elf * wt;  // BS:1186
    const real el_les = fmn(els / (real(1.) + (els / real(12.))), elb_mf);
    el[k] = el[k] * Psig_bl + (real(1.) - Psig_bl) * el_les;
  }
}

// BS:473-633
CPPMPAS_HD inline void mym_initialize(const Const& C, int kte, real xland, const real* dz, real dx, const real* zw,
                                      const real* u, const real* v, const real* thl, const real* qw, real zi,
                                      const real* theta, const real* thetav, real* sh, real* sm, real ust, real rmo,
                                      real* el, real* qke, real* tsq, real* qsq, real* cov, real Psig_bl,
                                      const real* cldfra_bl1D, int bl_mynn_mixlength, const real* edmf_w1,
                                      const real* edmf_a1, bool INITIALIZE_QKE,
    CPPMPAS_COLUMN_CURSOR) {
  const int kts = 1;
  CPPMPAS_COLUMN_ARRAY(real, ql, KM)
  CPPMPAS_COLUMN_ARRAY(real, pdk, KM)
  CPPMPAS_COLUMN_ARRAY(real, pdt, KM)
  CPPMPAS_COLUMN_ARRAY(real, pdq, KM)
  CPPMPAS_COLUMN_ARRAY(real, pdc, KM)
  CPPMPAS_COLUMN_ARRAY(real, dtl, KM)
  CPPMPAS_COLUMN_ARRAY(real, dqw, KM)
  CPPMPAS_COLUMN_ARRAY(real, dtv, KM)
  CPPMPAS_COLUMN_ARRAY(real, gm, KM)
  CPPMPAS_COLUMN_ARRAY(real, gh, KM)
  CPPMPAS_COLUMN_ARRAY(real, qkw, KM)
  CPPMPAS_COLUMN_ARRAY(real, vt, KM)
  CPPMPAS_COLUMN_ARRAY(real, vq, KM)
  // pmz = phh = 1. and flt = fltv = flq = 0. (BS:504-505, saved locals never changed)
  const real flt = real(0.), fltv = real(0.), flq = real(0.);
  for (int k = kts; k <= kte; ++k) {  // BS:511
    ql[k] = real(0.0);
    vt[k] = real(0.0);
    vq[k] = real(0.0);
  }
  mym_level2(C, kte, dz, u, v, thl, thetav, qw, ql, vt, vq, dtl, dqw, dtv, gm, gh, sm, sh);  // BS:518
  el[kts] = real(0.0);  // BS:526
  // (b1*pmz)**(2.0/3.0) and phh*b2/(b1*pmz)**(1.0/3.0): folded by gfortran (no pow in the object), the .rodata values
#if defined(CPPMPAS_SINGLE_PRECISION)
  // MPAS single folds them in binary32 (__bl_mynn_subroutines_MOD_mym_initialize's .rodata 0x6ce6fc, 0x6ce700)
  constexpr real b1pmz_2_3 = __builtin_bit_cast(float, 0x41052018u);  // 8.320335
  constexpr real phm0 = __builtin_bit_cast(float, 0x40a6681du);       // 5.200209
#else
  constexpr real b1pmz_2_3 = static_cast<real>(__builtin_bit_cast(double, 0x4020a402fcc79298ull));  // 8.320335292207616
  constexpr real phm0 = static_cast<real>(__builtin_bit_cast(double, 0x4014cd03bbf9773eull));       // 5.20020955762976
#endif
  if (INITIALIZE_QKE) {
    qke[kts] = real(1.5) * (ust * ust) * b1pmz_2_3;  // BS:529
    for (int k = kts + 1; k <= kte; ++k)       // BS:530
      qke[k] = qke[kts] * fmx((ust * real(700.) - zw[k]) / (fmx(ust, real(0.01)) * real(700.)), real(0.01));
  }
  real phm = phm0;  // BS:537
  tsq[kts] = phm * ((flt / ust) * (flt / ust));
  qsq[kts] = phm * ((flq / ust) * (flq / ust));
  cov[kts] = phm * (flt / ust) * (flq / ust);
  for (int k = kts + 1; k <= kte; ++k) {  // BS:542
    const real vkz = C.karman * zw[k];
    el[k] = vkz / (real(1.0) + vkz / real(100.0));
    tsq[k] = real(0.0);
    qsq[k] = real(0.0);
    cov[k] = real(0.0);
  }
  const int lmax = 5;  // BS:554
  for (int l = 1; l <= lmax; ++l) {
    mym_length(C, kte, xland, dz, dx, zw, rmo, flt, fltv, flq, vt, vq, u, v, qke, dtv, el, zi, theta, qkw, Psig_bl,
               cldfra_bl1D, bl_mynn_mixlength, edmf_w1, edmf_a1, cppmpas_cw_);
    for (int k = kts + 1; k <= kte; ++k) {  // BS:572
      const real elq = el[k] * qkw[k];
      pdk[k] = elq * (sm[k] * gm[k] + sh[k] * gh[k]);
      pdt[k] = elq * sh[k] * (dtl[k] * dtl[k]);
      pdq[k] = elq * sh[k] * (dqw[k] * dqw[k]);
      pdc[k] = elq * sh[k] * dtl[k] * dqw[k];
    }
    const real vkz = C.karman * real(0.5) * dz[kts];  // BS:582
    const real elv = real(0.5) * (el[kts + 1] + el[kts]) / vkz;
    if (INITIALIZE_QKE) {  // BS:586 (b1*pmz = 24.)
      const real m = fmx(ust, real(0.02));
      qke[kts] = real(1.0) * (m * m) * libm::pow(b1 * real(1.) * elv, real(2.0) / real(3.0));
    }
    phm = real(1.) * b2 / libm::pow(b1 * real(1.) / (elv * elv), real(1.0) / real(3.0));  // BS:589
    tsq[kts] = phm * ((flt / ust) * (flt / ust));
    qsq[kts] = phm * ((flq / ust) * (flq / ust));
    cov[kts] = phm * (flt / ust) * (flq / ust);
    for (int k = kts + 1; k <= kte - 1; ++k) {  // BS:594
      const real b1l = b1 * real(0.25) * (el[k + 1] + el[k]);
      const real tmpq = fmn(fmx(b1l * (pdk[k + 1] + pdk[k]), qkemin), real(125.));
      if (INITIALIZE_QKE) qke[k] = libm::pow(tmpq, twothirds);
      real b2l;
      if (qke[k] <= real(0.0)) {
        b2l = real(0.0);
      } else {
        b2l = b2 * (b1l / b1) / msqrt(qke[k]);
      }
      tsq[k] = b2l * (pdt[k + 1] + pdt[k]);
      qsq[k] = b2l * (pdq[k + 1] + pdq[k]);
      cov[k] = b2l * (pdc[k + 1] + pdc[k]);
    }
  }
  if (INITIALIZE_QKE) {  // BS:622
    qke[kts] = real(0.5) * (qke[kts] + qke[kts + 1]);
    qke[kte] = qke[kte - 1];
  }
  tsq[kte] = tsq[kte - 1];
  qsq[kte] = qsq[kte - 1];
  cov[kte] = cov[kte - 1];
}

// BS:1577-2108 (closure < 3: the level-2.5 branch; closure >= 3: the level-3 terms of BS:1857-1998; spp_pbl = 0)
CPPMPAS_HD inline void mym_turbulence(const Const& C, int kte, real xland, real closure, const real* dz, real dx,
                                      const real* zw, const real* u, const real* v, const real* thl,
                                      const real* thetav, const real* ql, const real* qw, const real* qke,
                                      const real* tsq, const real* qsq, const real* cov, const real* vt,
                                      const real* vq, real rmo, real flt, real fltv, real flq, real zi,
                                      const real* theta, real* sh, real* sm, real* el, real* dfm, real* dfh,
                                      real* dfq, real* tcd, real* qcd, real* pdk, real* pdt, real* pdq, real* pdc,
                                      real Psig_bl, real Psig_shcu, const real* cldfra_bl1D, const real* edmf_w1,
                                      const real* edmf_a1, const real* TKEprodTD, int bl_mynn_mixlength,
                                      bool bl_mynn_tkebudget, real* qSHEAR1D, real* qBUOY1D,
    CPPMPAS_COLUMN_CURSOR) {
  (void)Psig_shcu;
  const int kts = 1;
  CPPMPAS_COLUMN_ARRAY(real, qkw, KM)
  CPPMPAS_COLUMN_ARRAY(real, dtl, KM)
  CPPMPAS_COLUMN_ARRAY(real, dqw, KM)
  CPPMPAS_COLUMN_ARRAY(real, dtv, KM)
  CPPMPAS_COLUMN_ARRAY(real, gm, KM)
  CPPMPAS_COLUMN_ARRAY(real, gh, KM)
  const real Prlimit = real(5.0);  // BS:1649
  mym_level2(C, kte, dz, u, v, thl, thetav, qw, ql, vt, vq, dtl, dqw, dtv, gm, gh, sm, sh);  // BS:1664
  mym_length(C, kte, xland, dz, dx, zw, rmo, flt, fltv, flq, vt, vq, u, v, qke, dtv, el, zi, theta, qkw, Psig_bl,
             cldfra_bl1D, bl_mynn_mixlength, edmf_w1, edmf_a1, cppmpas_cw_);  // BS:1670
  for (int k = kts + 1; k <= kte; ++k) {  // BS:1684
    const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
    const real afk = dz[k] / (dz[k] + dz[k - 1]);
    const real abk = real(1.0) - afk;
    // q2sq .. wden, e1 .. eden are real(kind=kind_phys8) (BS:1641-1643): double in either build
    const double elsq = el[k] * el[k];
    double q3sq = qkw[k] * qkw[k];
    const double q2sq = b1 * elsq * (sm[k] * gm[k] + sh[k] * gh[k]);
    sh[k] = fmx(sh[k], real(1e-5));  // BS:1694 (sh20, sm20 are not used)
    real duz = (u[k] - u[k - 1]) * (u[k] - u[k - 1]) + (v[k] - v[k - 1]) * (v[k] - v[k - 1]);  // BS:1697
    duz = duz / (dzk * dzk);
    const real ri = -gh[k] / fmx(duz, real(1.0e-10));
    real a2fac;
    if (CKmod == 1) {
      a2fac = real(1.) / (real(1.) + fmx(ri, real(0.0)));
    } else {
      a2fac = real(1.);
    }
    const double gmel = gm[k] * elsq;  // BS:1717
    const double ghel = gh[k] * elsq;
    double dlsq = elsq;  // BS:1736
    if (q3sq / dlsq < -gh[k]) q3sq = -dlsq * gh[k];
    double qdiv, e1, e2, e3, e4, eden;
    if (q3sq < q2sq) {  // BS:1739
      qdiv = msqrt(q3sq / q2sq);
      sh[k] = sh[k] * qdiv;
      sm[k] = sm[k] * qdiv;
      const double qd2 = qdiv * qdiv;
      e1 = q3sq - e1c * ghel * a2fac * qd2;  // BS:1776
      e2 = q3sq - e2c * ghel * a2fac * qd2;
      e3 = e1 + e3c * ghel * (a2fac * a2fac) * qd2;
      e4 = e1 - e4c * ghel * a2fac * qd2;
      eden = e2 * e4 + e3 * e5c * gmel * qd2;
      // BS:1781 MAX(eden,1.0d-20): 1.0d-20 the source (it wins on a NaN) but in MPAS single's copy of the k loop for
      // bl_mynn_tkebudget (the loop is unswitched on it, BS:2044), `maxsd %xmm3,%xmm7` (0x229a4): eden wins
      eden = (kSingle && bl_mynn_tkebudget) ? fmx(1.0e-20, eden) : fmx(eden, 1.0e-20);  // 1.0d-20
    } else {
      e1 = q3sq - e1c * ghel * a2fac;  // BS:1792
      e2 = q3sq - e2c * ghel * a2fac;
      e3 = e1 + e3c * ghel * (a2fac * a2fac);
      e4 = e1 - e4c * ghel * a2fac;
      eden = e2 * e4 + e3 * e5c * gmel;
      // BS:1797: FP64 `maxsd %xmm1,%xmm3` on %xmm3 = 1.0d-20 in both copies (eden wins on a NaN); FP32 1.0d-20 wins
      eden = kSingle ? fmx(eden, 1.0e-20) : fmx(1.0e-20, eden);
      qdiv = real(1.0);
      sm[k] = q3sq * a1 * (e3 - real(3.0) * c1 * e4) / eden;  // BS:1801
      sh[k] = q3sq * (a2 * a2fac) * (e2 + real(3.0) * c1 * e5c * gmel) / eden;
    }
    const real sh25max = real(4.), sh25min = real(0.0);  // BS:1817
    if (sh[k] > sh25max) sh[k] = sh25max;  // BS:1840
    if (sh[k] < sh25min) sh[k] = sh25min;
    const real shb = fmx(real(0.002), sh[k]);  // BS:1853 maxsd sh(k), 0.002 (sh(k) wins on a NaN)
    // BS:1854 MIN(sm(k),Prlimit*shb): the copy without the TKE budget (MPAS's default) is `minsd %xmm7,%xmm1` with
    // %xmm7 = sm(k) (0x1e358, single 0x21cb1: sm(k) wins on a NaN); the bl_mynn_tkebudget copy has Prlimit*shb
    // the source (0x1ef90, 0x229d3)
    sm[k] = bl_mynn_tkebudget ? fmn(sm[k], Prlimit * shb) : fmn(Prlimit * shb, sm[k]);
    real gamt, gamq, gamv;
    if (closure >= real(3.0)) {  // BS:1857 level 3
      double t2sq = qdiv * b2 * elsq * sh[k] * (dtl[k] * dtl[k]);
      double r2sq = qdiv * b2 * elsq * sh[k] * (dqw[k] * dqw[k]);
      double c2sq = qdiv * b2 * elsq * sh[k] * dtl[k] * dqw[k];
      double t3sq = fmx(tsq[k] * abk + tsq[k - 1] * afk, real(0.0));  // BS:1862
      double r3sq = fmx(qsq[k] * abk + qsq[k - 1] * afk, real(0.0));
      double c3sq = cov[k] * abk + cov[k - 1] * afk;
      c3sq = __builtin_copysign(fmn(__builtin_fabs(c3sq), msqrt(t3sq * r3sq)), c3sq);  // BS:1867 SIGN
      const real vtt = real(1.0) + vt[k] * abk + vt[k - 1] * afk;  // BS:1869
      const real vqq = C.tv0 + vq[k] * abk + vq[k - 1] * afk;
      t2sq = vtt * t2sq + vqq * c2sq;  // BS:1872
      r2sq = vtt * c2sq + vqq * r2sq;
      c2sq = fmx(vtt * t2sq + vqq * r2sq, 0.0);  // 0.0d0
      t3sq = vtt * t3sq + vqq * c3sq;
      r3sq = vtt * c3sq + vqq * r3sq;
      c3sq = fmx(vtt * t3sq + vqq * r3sq, 0.0);
      const double qd2 = qdiv * qdiv;
      const real cw25 = e1 * (e2 + real(3.0) * c1 * e5c * gmel * qd2) / (real(3.0) * eden);  // BS:1880
      dlsq = elsq;  // BS:1883
      if (q3sq / dlsq < -gh[k]) q3sq = -dlsq * gh[k];
      // BS:1887-1902: auh .. aem, Req, Rsl, Rsl2 are not used (Rsl = .12 is a constant below)
      e2 = q3sq - e2c * ghel * a2fac * qd2;  // BS:1904
      e3 = q3sq + e3c * ghel * (a2fac * a2fac) * qd2;
      e4 = q3sq - e4c * ghel * a2fac * qd2;
      eden = e2 * e4 + e3 * e5c * gmel * qd2;
      const double wden = cc3 * (C.gtr * C.gtr) * (dlsq * dlsq) / elsq * qd2 *  // BS:1912
                        (e2 * e4c * a2fac - e3c * e5c * gmel * (a2fac * a2fac) * qd2);
      if (wden != real(0.0)) {  // BS:1916
        const real clow = q3sq * (real(0.12) - cw25) * eden / wden;
        const real cupp = q3sq * (real(0.76) - cw25) * eden / wden;
        if (wden > real(0.0)) {
          c3sq = fmn(fmx(c3sq, c2sq + clow), c2sq + cupp);
        } else {
          c3sq = fmx(fmn(c3sq, c2sq + clow), c2sq + cupp);
        }
      }
      e1 = e2 + e5c * gmel * qd2;  // BS:1926
      eden = fmx(eden, 1.0e-20);
      const real e6c = real(3.0) * (a2 * a2fac) * cc3 * C.gtr * dlsq / elsq;  // BS:1932
      double enumr;
      // BS:1951-1963 MAX / MIN(qdiv*e6c*(..), 0.0d0): 0.0d0 the source (it wins on a NaN and a +-0 tie), except in
      // the FP64 copy of the k loop for bl_mynn_tkebudget, where the expression is (0x1f41f, 0x1fc20, 0x1f460, 0x1fc10)
      const bool ex = !kSingle && bl_mynn_tkebudget;
      if (t2sq >= real(0.0)) {  // BS:1936
        enumr = ex ? fmx(0.0, qdiv * e6c * (t3sq - t2sq)) : fmx(qdiv * e6c * (t3sq - t2sq), 0.0);  // 0.0d0
      } else {
        enumr = ex ? fmn(0.0, qdiv * e6c * (t3sq - t2sq)) : fmn(qdiv * e6c * (t3sq - t2sq), 0.0);
      }
      // BS:1955 gamt = -e1*enum/eden is -(enum*e1/eden): mulsd, divsd, then xorpd (a NaN's sign flips), both copies
      gamt = -(enumr * e1 / eden);
      if (r2sq >= real(0.0)) {  // BS:1945
        enumr = ex ? fmx(0.0, qdiv * e6c * (r3sq - r2sq)) : fmx(qdiv * e6c * (r3sq - r2sq), 0.0);
      } else {
        enumr = ex ? fmn(0.0, qdiv * e6c * (r3sq - r2sq)) : fmn(qdiv * e6c * (r3sq - r2sq), 0.0);
      }
      gamq = -(enumr * e1 / eden);  // BS:1965, as BS:1955
      enumr = fmx(qdiv * e6c * (c3sq - c2sq), 0.0);  // BS:1954
      const real smd = dlsq * enumr * C.gtr / eden * qd2 * (e3c * (a2fac * a2fac) + e4c * a2fac) * a1 / (a2 * a2fac);
      gamv = e1 * enumr * C.gtr / eden;  // BS:1962
      sm[k] = sm[k] + smd;
      qdiv = real(1.0);  // BS:1967
    } else {
      gamt = real(0.0);  // BS:2000
      gamq = real(0.0);
      gamv = real(0.0);
    }
    const real cldavg = real(0.5) * (cldfra_bl1D[k - 1] + cldfra_bl1D[k]);  // BS:2007
    if (edmf_a1[k] > real(0.001) || cldavg > real(0.02)) {
      sm[k] = fmx(sm[k], real(0.03) * fmn(real(10.) * edmf_a1[k] * edmf_w1[k], real(1.0)));
      sh[k] = fmx(sh[k], real(0.03) * fmn(real(10.) * edmf_a1[k] * edmf_w1[k], real(1.0)));
      sm[k] = fmx(sm[k], real(0.05) * fmn(cldavg, real(1.0)));
      sh[k] = fmx(sh[k], real(0.05) * fmn(cldavg, real(1.0)));
    }
    const real elq = el[k] * qkw[k];  // BS:2017
    const real elh = elq * qdiv;
    pdk[k] = elq * (sm[k] * gm[k] + sh[k] * gh[k] + gamv) + real(0.5) * TKEprodTD[k];  // BS:2022
    pdt[k] = elh * (sh[k] * dtl[k] + gamt) * dtl[k];
    pdq[k] = elh * (sh[k] * dqw[k] + gamq) * dqw[k];
    pdc[k] = elh * (sh[k] * dtl[k] + gamt) * dqw[k] * real(0.5) + elh * (sh[k] * dqw[k] + gamq) * dtl[k] * real(0.5);
    tcd[k] = elq * gamt;  // BS:2032
    qcd[k] = elq * gamq;
    dfm[k] = elq * sm[k] / dzk;  // BS:2036
    dfh[k] = elq * sh[k] / dzk;
    dfq[k] = dfm[k];
    if (bl_mynn_tkebudget) {  // BS:2044
      qSHEAR1D[k] = elq * sm[k] * gm[k];  // staggered
      qBUOY1D[k] = elq * (sh[k] * gh[k] + gamv) + real(0.5) * TKEprodTD[k];
    }
  }
  dfm[kts] = real(0.0);  // BS:2079
  dfh[kts] = real(0.0);
  dfq[kts] = real(0.0);
  tcd[kts] = real(0.0);
  qcd[kts] = real(0.0);
  tcd[kte] = real(0.0);
  qcd[kte] = real(0.0);
  for (int k = kts; k <= kte - 1; ++k) {  // BS:2089
    const real dzk = dz[k];
    tcd[k] = (tcd[k + 1] - tcd[k]) / (dzk);
    qcd[k] = (qcd[k + 1] - qcd[k]) / (dzk);
  }
}

// BS:4380-4412
CPPMPAS_HD inline void tridiag2(int n, const real* a, const real* b, const real* c, const real* d, real* x,
    CPPMPAS_COLUMN_CURSOR) {
  CPPMPAS_COLUMN_ARRAY(real, cp, KM)
  CPPMPAS_COLUMN_ARRAY(real, dp, KM)
  // BS:4380-4412, one out-of-line copy in the object that all 30 calls share (FP64 0x5f0, FP32 0x900): its products
  // are `mulsd a(i),cp(i-1)`, `mulsd dp(i-1),a(i)` and `mulsd x(i+1),cp(i)`, so of two NaN operands cp(i-1), a(i)
  // and cp(i) give theirs; mul_dst keeps that order in every inlined copy (GCC picks the destination of a plain
  // product per call site: two builds of these lines gave either sign)
  cp[1] = c[1] / b[1];
  dp[1] = d[1] / b[1];
  for (int i = 2; i <= n; ++i) {
    const real m = b[i] - mul_dst(cp[i - 1], a[i]);
    cp[i] = c[i] / m;
    dp[i] = (d[i] - mul_dst(a[i], dp[i - 1])) / m;
  }
  x[n] = dp[n];
  for (int i = n - 1; i >= 1; --i) x[i] = dp[i] - mul_dst(cp[i], x[i + 1]);
}

// BS:2156-2526 (closure > 2.5: prognostic qsq; closure >= 3: prognostic tsq and cov)
CPPMPAS_HD inline void mym_predict(const Const& C, int kte, real closure, real delt, const real* dz, real ust,
                                   real flt, real flq, real pmz, real phh, const real* el, const real* dfq,
                                   const real* rho, real* pdk, real* pdt, real* pdq, real* pdc, real* qke, real* tsq,
                                   real* qsq, real* cov, const real* s_aw, const real* s_awqke,
                                   bool bl_mynn_edmf_tke, real* qWT1D, real* qDISS1D, bool bl_mynn_tkebudget,
    CPPMPAS_COLUMN_CURSOR) {
  const int kts = 1;
  CPPMPAS_COLUMN_ARRAY(real, qkw, KM)
  CPPMPAS_COLUMN_ARRAY(real, bp, KM)
  CPPMPAS_COLUMN_ARRAY(real, rp, KM)
  CPPMPAS_COLUMN_ARRAY(real, df3q, KM)
  CPPMPAS_COLUMN_ARRAY(real, dtz, KM)
  CPPMPAS_COLUMN_ARRAY(real, a, KM)
  CPPMPAS_COLUMN_ARRAY(real, b, KM)
  CPPMPAS_COLUMN_ARRAY(real, c, KM)
  CPPMPAS_COLUMN_ARRAY(real, d, KM)
  CPPMPAS_COLUMN_ARRAY(real, x, KM)
  CPPMPAS_COLUMN_ARRAY(real, rhoinv, KM)
  CPPMPAS_COLUMN_ARRAY(real, rhoz, KM)
  CPPMPAS_COLUMN_ARRAY(real, kqdz, KM)
  CPPMPAS_COLUMN_ARRAY(real, kmdz, KM)
  real onoff;
  if (!bl_mynn_edmf_tke) {  // BS:2200
    onoff = real(0.0);
  } else {
    onoff = real(1.0);
  }
  const real vkz = C.karman * real(0.5) * dz[kts];  // BS:2207
  for (int k = kts; k <= kte; ++k) {  // BS:2211
    // BS:2213 SQRT(MAX(qke(k),0.0)): lanes (lane(i, n)) maxpd / maxps with 0. the source (0. wins on a NaN); the odd
    // last iteration and a 1-trip loop scalar, `maxsd (mem),%xmm0` on a zeroed %xmm0 (qke(k) wins)
    qkw[k] = msqrt(lane(k - kts, kte - kts + 1) ? fmx(qke[k], real(0.0)) : fmx(real(0.0), qke[k]));
    df3q[k] = Sqfac * dfq[k];
    dtz[k] = delt / dz[k];
  }
  rhoz[kts] = rho[kts];  // BS:2221
  rhoinv[kts] = real(1.) / rho[kts];
  kqdz[kts] = rhoz[kts] * df3q[kts];
  kmdz[kts] = rhoz[kts] * dfq[kts];
  for (int k = kts + 1; k <= kte; ++k) {
    rhoz[k] = (rho[k] * dz[k - 1] + rho[k - 1] * dz[k]) / (dz[k - 1] + dz[k]);
    rhoz[k] = fmx(rhoz[k], real(1E-4));
    rhoinv[k] = real(1.) / fmx(rho[k], real(1E-4));
    kqdz[k] = rhoz[k] * df3q[k];
    kmdz[k] = rhoz[k] * dfq[k];
  }
  rhoz[kte + 1] = rhoz[kte];  // BS:2232
  kqdz[kte + 1] = rhoz[kte + 1] * df3q[kte];
  kmdz[kte + 1] = rhoz[kte + 1] * dfq[kte];
  for (int k = kts + 1; k <= kte - 1; ++k) {  // BS:2237
    // BS:2238-2241 in the object (FP64 and FP32 alike): the vectorised iterations (lane(i, n): maxpd / maxps, a pair
    // or a four with a pair) multiply the difference by -0.5 and have the new bound the source of all four MAXes;
    // the odd last iteration and a 1-trip loop are scalar (mym_predict 0x1b8e7-0x1b934 FP64, 0x1ec0e-0x1ec6a FP32):
    // 0.5*(..) then xorpd (a NaN difference comes out flipped), and BS:2240 is `maxsd kmdz(k),%xmm1` on
    // %xmm1 = 0.5*s_aw(k): kmdz(k) is the source there (a NaN kmdz is kept, then lost to the bound at BS:2241)
    const bool vec = lane(k - (kts + 1), kte - kts - 1);
    const real half = real(0.5) * s_aw[k];
    const real bound = vec ? -real(0.5) * (s_aw[k] - s_aw[k + 1]) : -(real(0.5) * (s_aw[k] - s_aw[k + 1]));
    kqdz[k] = fmx(kqdz[k], half);
    kqdz[k] = fmx(kqdz[k], bound);
    kmdz[k] = vec ? fmx(kmdz[k], half) : fmx(half, kmdz[k]);
    kmdz[k] = fmx(kmdz[k], bound);
  }
  const real pdk1 = real(2.0) * (ust * ust * ust) * pmz / (vkz);  // BS:2245
  const real phm = real(2.0) / ust * phh / (vkz);
  const real pdt1 = phm * (flt * flt);
  const real pdq1 = phm * (flq * flq);
  const real pdc1 = phm * flt * flq;
  (void)pdt1;
  (void)pdq1;
  (void)pdc1;
  pdk[kts] = pdk1 - pdk[kts + 1];  // BS:2252
  pdt[kts] = pdt[kts + 1];
  pdq[kts] = pdq[kts + 1];
  pdc[kts] = pdc[kts + 1];
  for (int k = kts; k <= kte - 1; ++k) {  // BS:2263
    const real b1l = b1 * real(0.5) * (el[k + 1] + el[k]);
    bp[k] = real(2.) * qkw[k] / b1l;
    rp[k] = pdk[k + 1] + pdk[k];
  }
  for (int k = kts; k <= kte - 1; ++k) {  // BS:2275
    // BS:2287-2288 a(k) = -P + Q: the object subtracts, Q - P (subpd / subsd with Q the destination, FP64 and FP32,
    // packed and scalar), so of two NaNs Q's is the result; the same at the ten interior a(k) of mynn_tendencies
    // (BS:3153, 3214, 3285, 3353, 3420, 3485, 3623, 3664, 3705, 3747), each further term added after
    a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * onoff - dtz[k] * kqdz[k] * rhoinv[k];
    b[k] = real(1.) + dtz[k] * (kqdz[k] + kqdz[k + 1]) * rhoinv[k] +
           real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * onoff + bp[k] * delt;
    // the tridiagonal coefficients' -dtz(k)*k*rhoinv(k) are -(dtz(k)*k*rhoinv(k)) in the object: the product, then
    // xorpd (BS:2293, 2372, 2430, 2478, 3146-3831, 4286-4295: a NaN k or rhoinv gives the flipped NaN), here and below
    c[k] = -(dtz[k] * kqdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff;
    d[k] = rp[k] * delt + qke[k] + dtz[k] * rhoinv[k] * (s_awqke[k] - s_awqke[k + 1]) * onoff;
  }
  a[kte] = real(0.);  // BS:2311
  b[kte] = real(1.);
  c[kte] = real(0.);
  d[kte] = qke[kte];
  tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
  for (int k = kts; k <= kte; ++k) {  // BS:2319
    // BS:2321 max(x(k),1.e-4): FP64 maxpd / maxsd with 1.e-4 the source (1.e-4 wins on a NaN). MPAS single: maxps in
    // fours, then a scalar epilogue unrolled three times (mym_predict 0x1f4af-0x1f4f7) whose third copy is
    // `maxss (mem),%xmm0` on %xmm0 = 1.e-4: x(k) wins at the last k when the trip count n is 3 mod 4.
    qke[k] = epi3_var(k - kts, kte - kts + 1) ? fmx(real(1.e-4), x[k]) : fmx(x[k], real(1.e-4));
    qke[k] = fmn(qke[k], real(150.));
  }
  if (bl_mynn_tkebudget) {  // BS:2327 (TKE budget, Puhales 2020)
    CPPMPAS_COLUMN_ARRAY(real, tke_up, KM)
    CPPMPAS_COLUMN_ARRAY(real, dzinv, KM)
    for (int k = kts; k <= kte; ++k) {
      tke_up[k] = real(0.5) * qke[k];
      dzinv[k] = real(1.) / dz[k];
    }
    int k = kts;  // BS:2331
    qWT1D[k] = dzinv[k] * ((kqdz[k + 1] * (tke_up[k + 1] - tke_up[k]) - kqdz[k] * tke_up[k]) +
                           real(0.5) * rhoinv[k] *
                               (s_aw[k + 1] * tke_up[k + 1] + (s_aw[k + 1] - s_aw[k]) * tke_up[k] +
                                (s_awqke[k] - s_awqke[k + 1])) *
                               onoff);
    for (k = kts + 1; k <= kte - 1; ++k)  // BS:2337
      qWT1D[k] = dzinv[k] * ((kqdz[k + 1] * (tke_up[k + 1] - tke_up[k]) - kqdz[k] * (tke_up[k] - tke_up[k - 1])) +
                             real(0.5) * rhoinv[k] *
                                 (s_aw[k + 1] * tke_up[k + 1] + (s_aw[k + 1] - s_aw[k]) * tke_up[k] -
                                  s_aw[k] * tke_up[k - 1] + (s_awqke[k] - s_awqke[k + 1])) *
                                 onoff);
    k = kte;  // BS:2344
    qWT1D[k] = dzinv[k] * (-kqdz[k] * (tke_up[k] - tke_up[k - 1]) +
                           real(0.5) * rhoinv[k] * (-(s_aw[k] * tke_up[k]) - s_aw[k] * tke_up[k - 1] + s_awqke[k]) * onoff);  // BS:2347 -(s_aw*tke_up): mulsd, xorpd
    // BS:2347 qDISS1D = bp*tke_up over kts:kte: bp(kte) is never set (BS:2263 fills kts:kte-1) and qdiss(kte) is
    // written 0 by bl_mynn_run (BM:1178), so qDISS1D(kte) is not used
    for (k = kts; k <= kte - 1; ++k) qDISS1D[k] = bp[k] * tke_up[k];
  }
  if (closure > real(2.5)) {  // BS:2353 prognostic qsq
    for (int k = kts; k <= kte - 1; ++k) {
      const real b2l = b2 * real(0.5) * (el[k + 1] + el[k]);
      bp[k] = real(2.) * qkw[k] / b2l;
      rp[k] = pdq[k + 1] + pdq[k];
    }
    for (int k = kts; k <= kte - 1; ++k) {  // BS:2368
      a[k] = -(dtz[k] * kmdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (kmdz[k] + kmdz[k + 1]) * rhoinv[k] + bp[k] * delt;
      c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]);
      d[k] = rp[k] * delt + qsq[k];
    }
    a[kte] = -real(1.);  // BS:2378
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = real(0.);
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    // BS:2386 as BS:2321 (MPAS single 0x2010a-0x2013b: x(k) wins at the last k when n is 3 mod 4)
    for (int k = kts; k <= kte; ++k) qsq[k] = epi3_var(k - kts, kte - kts + 1) ? fmx(real(1e-17), x[k]) : fmx(x[k], real(1e-17));
  } else {
    for (int k = kts; k <= kte - 1; ++k) {  // BS:2390 level 2 diagnostic
      real b2l;
      if (qkw[k] <= real(0.0)) {
        b2l = real(0.0);
      } else {
        b2l = b2 * real(0.25) * (el[k + 1] + el[k]) / qkw[k];
      }
      qsq[k] = b2l * (pdq[k + 1] + pdq[k]);
    }
    qsq[kte] = qsq[kte - 1];
  }
  if (closure >= real(3.0)) {  // BS:2402 prognostic tsq and cov
    for (int k = kts; k <= kte - 1; ++k) {
      const real b2l = b2 * real(0.5) * (el[k + 1] + el[k]);
      bp[k] = real(2.) * qkw[k] / b2l;
      rp[k] = pdt[k + 1] + pdt[k];
    }
    for (int k = kts; k <= kte - 1; ++k) {  // BS:2418
      a[k] = -(dtz[k] * kmdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (kmdz[k] + kmdz[k + 1]) * rhoinv[k] + bp[k] * delt;
      c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]);
      d[k] = rp[k] * delt + tsq[k];
    }
    a[kte] = -real(1.);  // BS:2428
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = real(0.);
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    for (int k = kts; k <= kte; ++k) tsq[k] = x[k];  // BS:2436
    for (int k = kts; k <= kte - 1; ++k) {  // BS:2443
      const real b2l = b2 * real(0.5) * (el[k + 1] + el[k]);
      bp[k] = real(2.) * qkw[k] / b2l;
      rp[k] = pdc[k + 1] + pdc[k];
    }
    for (int k = kts; k <= kte - 1; ++k) {  // BS:2458
      a[k] = -(dtz[k] * kmdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (kmdz[k] + kmdz[k + 1]) * rhoinv[k] + bp[k] * delt;
      c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]);
      d[k] = rp[k] * delt + cov[k];
    }
    a[kte] = -real(1.);  // BS:2468
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = real(0.);
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    for (int k = kts; k <= kte; ++k) cov[k] = x[k];  // BS:2476
    return;
  }
  for (int k = kts; k <= kte - 1; ++k) {  // BS:2505 (closure < 3: level 2.5 diagnostic)
    real b2l;
    if (qkw[k] <= real(0.0)) {
      b2l = real(0.0);
    } else {
      b2l = b2 * real(0.25) * (el[k + 1] + el[k]) / qkw[k];
    }
    tsq[k] = b2l * (pdt[k + 1] + pdt[k]);
    cov[k] = b2l * (pdc[k + 1] + pdc[k]);
  }
  tsq[kte] = tsq[kte - 1];
  cov[kte] = cov[kte - 1];
}

// BS:2562-2981, bl_mynn_cloudpdf 0 (CASE (0), BS:2649-2703), 1 (CASE (1, -1), BS:2705-2772) and 2 (CASE (2, -2),
// BS:2774-2955), spp_pbl as passed (0 in MPAS); the negative values (BS:2960) are refused by the caller. CASE (0)
// and (1): scalar erf (BS:2689, 2744) and exp (BS:2692, 2750)
CPPMPAS_HD inline void mym_condensation(const Const& C, int kte, real dx, const real* dz, const real* zw, real xland,
                                        const real* thl, const real* qw, const real* qv, const real* qc,
                                        const real* qi, const real* qs, const real* p, const real* exner,
                                        const real* tsq, const real* qsq, const real* cov, const real* Sh,
                                        const real* el, real* qc_bl1D, real* qi_bl1D, real* cldfra_bl1D, real PBLH1,
                                        real HFX1, real* vt, real* vq, const real* th, real* sgm, real rmo,
                                        int spp_pbl, const real* rstoch_col, int bl_mynn_cloudpdf,
    CPPMPAS_COLUMN_CURSOR) {
  (void)dx;
  (void)zw;
  (void)qv;
  (void)HFX1;
  (void)rmo;
  const int kts = 1;
  const real qpct_sfc = real(0.025), qpct_pbl = real(0.030), qpct_trp = real(0.040), rhcrit = real(0.83), rhmax = real(1.02);  // BS:2601-2605
  CPPMPAS_COLUMN_ARRAY(real, alp, KM)
  CPPMPAS_COLUMN_ARRAY(real, bet, KM)
  CPPMPAS_COLUMN_ARRAY(real, a, KM)
  CPPMPAS_COLUMN_ARRAY(real, b, KM)
  CPPMPAS_COLUMN_ARRAY(real, q1, KM)
  CPPMPAS_COLUMN_ARRAY(real, RH, KM)
  // BS:2632-2643: the tropopause level
  int k;
  for (k = kte - 3; k >= kts; --k) {
    const real theta1 = th[k];
    const real theta2 = th[k + 2];
    const real ht1 = real(44307.692) * (real(1.0) - libm::pow(p[k] / real(101325.), real(0.190)));
    const real ht2 = real(44307.692) * (real(1.0) - libm::pow(p[k + 2] / real(101325.), real(0.190)));
    if ((((theta2 - theta1) / (ht2 - ht1)) < real(10.) / real(1500.)) && (ht1 < real(19000.)) && (ht1 > real(4000.))) break;  // goto 86
  }
  const int k_tropo = k + 2 > kts + 2 ? k + 2 : kts + 2;  // MAX(kts+2, k+2)
  if (bl_mynn_cloudpdf == 0 || bl_mynn_cloudpdf == 1) {
    for (k = kts; k <= kte - 1; ++k) {  // BS:2651 (CASE (0)), 2707 (CASE (1))
      const real t = th[k] * exner[k];
      const real esat = esat_blend(t, C.t0c, tice);
      const real qsl = C.ep_2 * esat / fmx((p[k] - C.ep_3 * esat), real(1.e-4));  // BS:2668 / 2725: maxsd 1.e-4, x (1.e-4 wins on a NaN)
      const real dqsl = qsl * C.ep_2 * C.xlv / (C.r_d * (t * t));
      alp[k] = real(1.0) / (real(1.0) + dqsl * C.xlvcp);
      bet[k] = dqsl * exner[k];
      if (bl_mynn_cloudpdf == 0) {  // BS:2662 (t3sq, r3sq, c3sq DOUBLE PRECISION)
        const double t3sq = fmx(real(0.0), tsq[k]);  // BS:2677-2678: maxsd tsq(k), 0. (tsq, qsq win on a NaN)
        double r3sq = fmx(real(0.0), qsq[k]);
        double c3sq = cov[k];
        c3sq = __builtin_copysign(fmn(__builtin_fabs(c3sq), msqrt(t3sq * r3sq)), c3sq);
        r3sq = r3sq + (bet[k] * bet[k]) * t3sq - real(2.0) * bet[k] * c3sq;
        sgm[k] = msqrt(fmx(r3sq, 1.0e-10));  // BS:2683 (1.0d-10; qmq below)
      } else {  // BS:2718
        real dzk;
        if (k == kts) {
          dzk = real(0.5) * dz[k];
        } else {
          dzk = dz[k];
        }
        const int km1 = k - 1 > kts ? k - 1 : kts;
        const real dth = real(0.5) * (thl[k + 1] + thl[k]) - real(0.5) * (thl[k] + thl[km1]);
        const real dqw = real(0.5) * (qw[k + 1] + qw[k]) - real(0.5) * (qw[k] + qw[km1]);
        const real g = dqw / dzk - bet[k] * (dth / dzk);
        sgm[k] = msqrt(fmx((alp[k] * alp[k] * fmx(el[k] * el[k], real(0.1)) * b2 * fmx(real(0.03), Sh[k])) / real(4.) * (g * g),
                                    real(1.0e-10)));  // BS:2738-2740 (MAX(Sh(k),0.03): maxsd Sh(k), 0.03, Sh wins on a NaN)
      }
      const real qmq = qw[k] - qsl;
      q1[k] = qmq / sgm[k];
      cldfra_bl1D[k] = real(0.5) * (real(1.0) + libm::erf(q1[k] * rr2));  // BS:2689 / 2744
      const real q1k = q1[k];
      const real eq1 = rrp * libm::exp(-(real(0.5) * q1k * q1k));  // BS:2692 / 2750 EXP(-0.5*q1k*q1k): the product negated (xorpd)
      const real qll = fmx(cldfra_bl1D[k] * q1k + eq1, real(0.0));
      const real qlk = alp[k] * sgm[k] * qll;  // ql(k)
      const real liq_frac = fmn(fmx((t - real(240.0)) / real(29.0), real(0.0)), real(1.0));  // BS:2697 / 2754: the constants win on a NaN
      qc_bl1D[k] = liq_frac * qlk;
      qi_bl1D[k] = (real(1.0) - liq_frac) * qlk;
      const real q2p = C.xlvcp / exner[k];  // BS:2697
      const real pt = thl[k] + q2p * qlk;
      const real qt = real(1.0) + C.p608 * qw[k] - (real(1.) + C.p608) * (qc_bl1D[k] + qi_bl1D[k]) * cldfra_bl1D[k];
      const real rac = alp[k] * (cldfra_bl1D[k] - qll * eq1) * (q2p * qt - (real(1.) + C.p608) * pt);
      vt[k] = qt - real(1.0) - rac * bet[k];
      vq[k] = C.p608 * pt - C.tv0 + rac;
    }
    vt[kte] = vt[kte - 1];  // BS:2968
    vq[kte] = vq[kte - 1];
    qc_bl1D[kte] = real(0.);
    qi_bl1D[kte] = real(0.);
    cldfra_bl1D[kte] = real(0.);
    return;
  }
  (void)thl;
  (void)tsq;
  (void)cov;
  (void)Sh;
  (void)el;
  const real pblh2 = fmx(PBLH1, real(10.));  // BS:2778 MAX(10._kind_phys,pblh1): maxsd 10., pblh1 (10. wins on a NaN)
  real zagl = real(0.);
  real dzm1 = real(0.);
  // exp(-1.): folded by gfortran (BS:2869-2870, no call), the .rodata value
#if defined(CPPMPAS_SINGLE_PRECISION)
  constexpr real em1 = __builtin_bit_cast(float, 0x3ebc5ab2u);  // exp(-1.) folded in binary32 (mym_condensation 0x6ce6cc)
#else
  constexpr real em1 = static_cast<real>(__builtin_bit_cast(double, 0x3fd78b56362cef38ull));
#endif
  for (k = kts; k <= kte - 1; ++k) {  // BS:2781
    zagl = zagl + real(0.5) * (dz[k] + dzm1);
    dzm1 = dz[k];
    const real t = th[k] * exner[k];  // BS:2785
    const real xl = xl_blend(t, C.t0c, tice, C.cice, C.cliq, C.cpv, C.xls, C.xlv);
    const real qsat_tk = qsat_blend(t, C.t0c, tice, p[k]);
    RH[k] = fmx(fmn(qw[k] / fmx(real(1.E-10), qsat_tk), rhmax), real(0.001));  // BS:2788 minsd rhmax, x (rhmax wins on a NaN)
    const real dqsl = qsat_tk * C.ep_2 * C.xlv / (C.r_d * (t * t));  // BS:2791
    alp[k] = real(1.0) / (real(1.0) + dqsl * C.xlvcp);
    bet[k] = dqsl * exner[k];
    const real rsl = xl * qsat_tk / (C.r_v * (t * t));  // BS:2795
    const real cpm = C.cp + qw[k] * C.cpv;
    a[k] = real(1.) / (real(1.) + xl * rsl / cpm);
    b[k] = a[k] * rsl;
    const real qw_pert = qw[k] + qw[k] * real(0.5) * rstoch_col[k] * real(spp_pbl);  // BS:2802
    const real qmq = qw_pert - qsat_tk;
    const real r3sq = fmx(qsq[k], real(0.0));  // BS:2809
    sgm[k] = msqrt(r3sq);
    // BS:2813 min(sgm(k), qsat_tk*0.666) and BS:2823 max(sgm(k), qsat_tk*qpct): in all four object copies (FP64 and
    // FP32) `minsd sgm, x` and `maxsd sgm, x`, sgm the source (a NaN qsat_tk leaves sgm, and so ql_water, finite)
    sgm[k] = fmn(qsat_tk * real(0.666), sgm[k]);
    real wt = fmx(real(500.) - fmx(dz[k] - real(100.), real(0.0)), real(0.0)) / real(500.);  // BS:2817
    sgm[k] = sgm[k] + sgm[k] * real(0.2) * (real(1.0) - wt);
    real qpct = qpct_pbl * wt + qpct_trp * (real(1.0) - wt);  // BS:2821
    qpct = fmn(qpct, fmx(qpct_pbl * zagl / real(500.), qpct_sfc));  // BS:2822 maxsd qpct_sfc, x (qpct_sfc wins on a NaN)
    sgm[k] = fmx(qsat_tk * qpct, sgm[k]);
    q1[k] = qmq / sgm[k];  // BS:2825
    real rh_hack = RH[k];
    (void)rh_hack;
    const real wt2 = fmn(fmx(zagl - pblh2, real(0.0)) / real(300.), real(1.0));
    if ((qi[k] + qs[k]) > real(1.e-9) && (zagl > pblh2)) {  // BS:2832
      rh_hack = fmn(rhcrit + wt2 * real(0.045) * (real(9.0) + libm::log10(qi[k] + qs[k])), rhmax);  // BS:2833 (rhmax wins on a NaN)
      RH[k] = fmx(RH[k], rh_hack);
      const real q1_rh = -real(3.) + real(3.) * (RH[k] - rhcrit) / (real(1.) - rhcrit);
      q1[k] = fmx(q1[k], q1_rh);  // BS:2837 / 2845: maxsd q1_rh, q1(k) in every copy (q1_rh wins on a NaN)
    }
    if (qc[k] > real(1.e-6) && (zagl > pblh2)) {  // BS:2840
      rh_hack = fmn(rhcrit + wt2 * real(0.08) * (real(6.0) + libm::log10(qc[k])), rhmax);  // BS:2841
      RH[k] = fmx(RH[k], rh_hack);
      const real q1_rh = -real(3.) + real(3.) * (RH[k] - rhcrit) / (real(1.) - rhcrit);
      q1[k] = fmx(q1[k], q1_rh);  // BS:2837 / 2845: maxsd q1_rh, q1(k) in every copy (q1_rh wins on a NaN)
    }
    real q1k = q1[k];  // BS:2848
    cldfra_bl1D[k] = fmx(fmn(real(0.5) + real(0.36) * libm::atan(real(1.8) * (q1[k] + real(0.2))), real(1.)), real(0.));  // BS:2856 (the constants win on a NaN)
    const real maxqc = fmx(qw[k] - qsat_tk, real(0.0));  // BS:2861
    real ql_water, ql_ice;
    if (q1k < real(0.)) {
      ql_water = sgm[k] * libm::exp(real(1.2) * q1k - real(1.));
      ql_ice = sgm[k] * libm::exp(real(1.2) * q1k - real(1.));
    } else if (q1k > real(2.)) {
      // BS:2866 / 2869 min(x, maxqc): minsd x, maxqc (both copies; x wins on a NaN)
      ql_water = fmn(maxqc, sgm[k] * q1k);
      ql_ice = sgm[k] * q1k;
    } else {
      ql_water = fmn(maxqc, sgm[k] * (em1 + real(0.66) * q1k + real(0.086) * (q1k * q1k)));
      ql_ice = sgm[k] * (em1 + real(0.66) * q1k + real(0.086) * (q1k * q1k));
    }
    if (cldfra_bl1D[k] < real(0.001)) {  // BS:2878
      ql_ice = real(0.0);
      ql_water = real(0.0);
      cldfra_bl1D[k] = real(0.0);
    }
    const real liq_frac = fmn(fmx((t - tice) / (tliq - tice), real(0.0)), real(1.0));  // BS:2884 (the constants win on a NaN)
    qc_bl1D[k] = liq_frac * ql_water;
    qi_bl1D[k] = (real(1.0) - liq_frac) * ql_ice;
    if (k >= k_tropo) {  // BS:2890
      cldfra_bl1D[k] = real(0.);
      qc_bl1D[k] = real(0.);
      qi_bl1D[k] = real(0.);
    }
    if ((xland - real(1.5)) >= 0) {  // BS:2899
      q1k = fmx(q1[k], -real(2.5));
    } else {
      q1k = fmx(q1[k], -real(2.0));
    }
    real Fng;
    if (q1k >= real(1.0)) {  // BS:2916
      Fng = real(1.0);
    } else if (q1k >= -real(1.7) && q1k < real(1.0)) {
      Fng = libm::exp(-(real(0.4) * (q1k - real(1.0))));  // BS:2919-2923: each product negated (xorpd)
    } else if (q1k >= -real(2.5) && q1k < -real(1.7)) {
      Fng = real(3.0) + libm::exp(-(real(3.8) * (q1k + real(1.7))));
    } else {
      Fng = fmn(real(23.9) + libm::exp(-(real(1.6) * (q1k + real(2.5)))), real(60.));
    }
    real cfmax = fmn(cldfra_bl1D[k], real(0.6));  // BS:2926
    const real zsl = fmn(real(100.), fmx(real(0.1) * pblh2, real(25.)));  // BS:2928: maxsd 25., x; minsd x, 100. (x wins the MIN on a NaN)
    wt = fmn(zagl / zsl, real(1.0));
    cfmax = cfmax * wt;
    const real bb = b[k] * t / th[k];  // BS:2932
    const real qww = real(1.) + real(0.61) * qw[k];  // BS:2938
    const real alpha = real(0.61) * th[k];
    const real beta = (th[k] / t) * (xl / C.cp) - real(1.61) * th[k];
    vt[k] = qww - cfmax * beta * bb * Fng - real(1.);
    vq[k] = alpha + cfmax * beta * a[k] * Fng - C.tv0;
    const real fac_damp = fmn(zagl * real(0.0025), real(1.0));  // BS:2950
    const real rd = fmx((RH[k] - real(0.92)), real(0.0)) / real(0.145);  // BS:2953 (0. wins on a NaN)
    const real cld_factor = real(1.0) + fac_damp * fmn(rd * rd, real(0.37));
    cldfra_bl1D[k] = fmn(cld_factor * cldfra_bl1D[k], real(1.));  // BS:2954 (1. wins on a NaN)
  }
  (void)alp;  // alp and bet feed only cloudpdf 0 / 1 (BS:2792-2793 sets them)
  (void)bet;
  // BS:2968-2973 (ql is not used: the cloudpdf 2 branch does not set it)
  vt[kte] = vt[kte - 1];
  vq[kte] = vq[kte - 1];
  qc_bl1D[kte] = real(0.);
  qi_bl1D[kte] = real(0.);
  cldfra_bl1D[kte] = real(0.);
}

// BS:4095-4182
CPPMPAS_HD inline void moisture_check(const Const& C, int kte, real delt, const real* dp, const real* exner,
                                      real* qv, real* qc, real* qi, real* qs, real* th, real* dqv, real* dqc,
                                      real* dqi, real* dqs, real* dth) {
  const real qvmin = real(1e-20), qcmin = real(0.0), qimin = real(0.0);
  real dqv2 = real(0.);
  for (int k = kte; k >= 1; --k) {  // BS:4124
    const real dqc2 = fmx(qcmin - qc[k], real(0.0));  // BS:4125-4127: maxsd 0., x (0. wins on a NaN)
    const real dqi2 = fmx(qimin - qi[k], real(0.0));
    const real dqs2 = fmx(qimin - qs[k], real(0.0));
    dqc[k] = dqc[k] + dqc2 / delt;  // BS:4130
    dqi[k] = dqi[k] + dqi2 / delt;
    dqs[k] = dqs[k] + dqs2 / delt;
    dqv[k] = dqv[k] - (dqc2 + dqi2 + dqs2) / delt;
    dth[k] = dth[k] + C.xlvcp / exner[k] * (dqc2 / delt) + C.xlscp / exner[k] * ((dqi2 + dqs2) / delt);
    qc[k] = qc[k] + dqc2;  // BS:4137
    qi[k] = qi[k] + dqi2;
    qs[k] = qs[k] + dqs2;
    qv[k] = qv[k] - dqc2 - dqi2 - dqs2;
    th[k] = th[k] + C.xlvcp / exner[k] * dqc2 + C.xlscp / exner[k] * (dqi2 + dqs2);
    dqv2 = fmx(qvmin - qv[k], real(0.0));  // BS:4145 (0. wins on a NaN)
    dqv[k] = dqv[k] + dqv2 / delt;
    qv[k] = qv[k] + dqv2;
    if (k != 1) {
      qv[k - 1] = qv[k - 1] - dqv2 * dp[k] / dp[k - 1];
      dqv[k - 1] = dqv[k - 1] - dqv2 * dp[k] / dp[k - 1] / delt;
    }
    qv[k] = fmx(qv[k], qvmin);  // BS:4152
    qc[k] = fmx(qc[k], qcmin);
    qi[k] = fmx(qi[k], qimin);
    qs[k] = fmx(qs[k], qimin);
  }
  if (dqv2 > real(1.e-20)) {  // BS:4160
    real sum = real(0.0);
    for (int k = 1; k <= kte; ++k)
      if (qv[k] > real(2.0) * qvmin) sum = sum + qv[k] * dp[k];
    const real aa = dqv2 * dp[1] / fmx(sum, real(1.e-20));  // BS:4165 (1.e-20 wins on a NaN)
    if (aa < real(0.5)) {
      for (int k = 1; k <= kte; ++k) {
        if (qv[k] > real(2.0) * qvmin) {
          const real dum = aa * qv[k];
          qv[k] = qv[k] - dum;
          dqv[k] = dqv[k] - dum / delt;
        }
      }
    }
  }
}

// BS:2987-4092 with bl_mynn_mixqt, bl_mynn_cloudmix, bl_mynn_mixscalars and bl_mynn_edmf_mom as passed, FLAG_QNC,
// FLAG_QNWFA and FLAG_QNIFA as passed (mp_thompson_aerosols' nc, nwfa and nifa), FLAG_QNBCA = FLAG_OZONE = .false.
// (checked by the caller); the mass-flux terms of the solvers as in the source
struct TendIn {
  const real *dz, *rho, *u, *v, *th, *tk, *qv, *qc, *qi, *qs, *qnc, *qni, *p, *exner;
  const real *sqv, *sqc, *sqi, *sqs;
  const real *qnwfa, *qnifa, *qnbca, *ozone;
  const real *tcd, *qcd, *dfm, *dfh, *diss_heat;
  const real *s_aw, *s_awthl, *s_awqt, *s_awqv, *s_awqc, *s_awu, *s_awv, *s_awqnc, *s_awqni, *s_awqnwfa,
      *s_awqnifa, *s_awqnbca, *sd_aw, *sd_awthl, *sd_awqt, *sd_awqv, *sd_awqc, *sd_awu, *sd_awv;
  const real *sub_thl, *sub_sqv, *sub_u, *sub_v, *det_thl, *det_sqv, *det_sqc, *det_u, *det_v;
  real delt, psfc, ust, flt, flq, flqv, flqc, wspd, uoce, voce;
  bool FLAG_QC, FLAG_QI, FLAG_QNI, FLAG_QS, bl_mynn_edmf_mom, bl_mynn_mixscalars, bl_mynn_cloudmix, bl_mynn_mixqt;
  bool FLAG_QNC, FLAG_QNWFA, FLAG_QNIFA;
};
struct TendOut {
  real *thl, *sqw;  // inout (thl is updated)
  real *du, *dv, *dth, *dqv, *dqc, *dqi, *dqs, *dqni, *dqnc, *dqnwfa, *dqnifa, *dqnbca, *dozone;
};
CPPMPAS_HD inline void mynn_tendencies(const Const& C, int kte, const TendIn& I, const TendOut& O,
    CPPMPAS_COLUMN_CURSOR) {
  const int kts = 1;
  const real* dz = I.dz;
  const real* rho = I.rho;
  const real* p = I.p;
  const real* s_aw = I.s_aw;
  const real* sd_aw = I.sd_aw;
  const real delt = I.delt;
  real* thl = O.thl;
  CPPMPAS_COLUMN_ARRAY(real, dtz, KM)
  CPPMPAS_COLUMN_ARRAY(real, delp, KM)
  CPPMPAS_COLUMN_ARRAY(real, sqv2, KM)
  CPPMPAS_COLUMN_ARRAY(real, sqw2, KM)
  CPPMPAS_COLUMN_ARRAY(real, sqc2, KM)
  CPPMPAS_COLUMN_ARRAY(real, sqi2, KM)
  CPPMPAS_COLUMN_ARRAY(real, sqs2, KM)
  CPPMPAS_COLUMN_ARRAY(real, qni2, KM)
  CPPMPAS_COLUMN_ARRAY(real, qnc2, KM)
  CPPMPAS_COLUMN_ARRAY(real, qnwfa2, KM)
  CPPMPAS_COLUMN_ARRAY(real, qnifa2, KM)
  CPPMPAS_COLUMN_ARRAY(real, rhoinv, KM)
  CPPMPAS_COLUMN_ARRAY(real, a, KM)
  CPPMPAS_COLUMN_ARRAY(real, b, KM)
  CPPMPAS_COLUMN_ARRAY(real, c, KM)
  CPPMPAS_COLUMN_ARRAY(real, d, KM)
  CPPMPAS_COLUMN_ARRAY(real, x, KM)
  CPPMPAS_COLUMN_ARRAY(real, rhoz, KM)
  CPPMPAS_COLUMN_ARRAY(real, khdz, KM)
  CPPMPAS_COLUMN_ARRAY(real, kmdz, KM)
  const real nonloc = real(1.0);  // BS:3081
  const real dztop = real(.5) * (dz[kte] + dz[kte - 1]);  // BS:3083
  (void)dztop;
  real onoff;
  if (!I.bl_mynn_edmf_mom) {  // BS:3088
    onoff = real(0.0);
  } else {
    onoff = real(1.0);
  }
  const real rhosfc = I.psfc / (C.r_d * (I.tk[kts] + C.p608 * I.qv[kts]));  // BS:3096
  dtz[kts] = delt / dz[kts];
  rhoz[kts] = rho[kts];
  rhoinv[kts] = real(1.) / rho[kts];
  khdz[kts] = rhoz[kts] * I.dfh[kts];
  kmdz[kts] = rhoz[kts] * I.dfm[kts];
  delp[kts] = I.psfc - (p[kts + 1] * dz[kts] + p[kts] * dz[kts + 1]) / (dz[kts] + dz[kts + 1]);
  for (int k = kts + 1; k <= kte; ++k) {  // BS:3103
    dtz[k] = delt / dz[k];
    rhoz[k] = (rho[k] * dz[k - 1] + rho[k - 1] * dz[k]) / (dz[k - 1] + dz[k]);
    rhoz[k] = fmx(rhoz[k], real(1E-4));
    rhoinv[k] = real(1.) / fmx(rho[k], real(1E-4));
    khdz[k] = rhoz[k] * I.dfh[k];
    kmdz[k] = rhoz[k] * I.dfm[k];
  }
  for (int k = kts + 1; k <= kte - 1; ++k)  // BS:3112
    delp[k] = (p[k] * dz[k - 1] + p[k - 1] * dz[k]) / (dz[k] + dz[k - 1]) -
              (p[k + 1] * dz[k] + p[k] * dz[k + 1]) / (dz[k] + dz[k + 1]);
  delp[kte] = delp[kte - 1];
  rhoz[kte + 1] = rhoz[kte];
  khdz[kte + 1] = rhoz[kte + 1] * I.dfh[kte];
  kmdz[kte + 1] = rhoz[kte + 1] * I.dfm[kte];
  for (int k = kts + 1; k <= kte - 1; ++k) {  // BS:3122
    // BS:3123-3126 as BS:2238-2241 (mym_predict above): the scalar odd last iteration (mynn_tendencies
    // 0x108a3-0x1090b FP64) has the bound -(0.5*(..)) (xorpd) and kmdz(k) the source of BS:3125's MAX
    const bool vec = lane(k - (kts + 1), kte - kts - 1);
    const real half = real(0.5) * s_aw[k];
    const real bound = vec ? -real(0.5) * (s_aw[k] - s_aw[k + 1]) : -(real(0.5) * (s_aw[k] - s_aw[k + 1]));
    khdz[k] = fmx(khdz[k], half);
    khdz[k] = fmx(khdz[k], bound);
    kmdz[k] = vec ? fmx(kmdz[k], half) : fmx(half, kmdz[k]);
    kmdz[k] = fmx(kmdz[k], bound);
  }
  const real ust = I.ust, wspd = I.wspd;
  for (int k = kts; k <= kte; ++k) O.dth[k] = real(0.0);  // BS:3131

  // u (BS:3137-3192)
  {
    const int k = kts;
    a[k] = -(dtz[k] * kmdz[k] * rhoinv[k]);
    b[k] = real(1.) + dtz[k] * (kmdz[k + 1] + rhosfc * (ust * ust) / wspd) * rhoinv[k] -
           real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff - real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1] * onoff;
    c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1] * onoff;
    d[k] = I.u[k] + dtz[k] * I.uoce * (ust * ust) / wspd - dtz[k] * rhoinv[k] * I.s_awu[k + 1] * onoff +
           dtz[k] * rhoinv[k] * I.sd_awu[k + 1] * onoff + I.sub_u[k] * delt + I.det_u[k] * delt;
  }
  for (int k = kts + 1; k <= kte - 1; ++k) {
    a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * onoff - dtz[k] * kmdz[k] * rhoinv[k] +
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k] * onoff;
    b[k] = real(1.) + dtz[k] * (kmdz[k] + kmdz[k + 1]) * rhoinv[k] +
           real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * onoff +
           real(0.5) * dtz[k] * rhoinv[k] * (sd_aw[k] - sd_aw[k + 1]) * onoff;
    c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1] * onoff;
    d[k] = I.u[k] + dtz[k] * rhoinv[k] * (I.s_awu[k] - I.s_awu[k + 1]) * onoff -
           dtz[k] * rhoinv[k] * (I.sd_awu[k] - I.sd_awu[k + 1]) * onoff + I.sub_u[k] * delt + I.det_u[k] * delt;
  }
  a[kte] = 0;
  b[kte] = real(1.);
  c[kte] = real(0.);
  d[kte] = I.u[kte];
  tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
  for (int k = kts; k <= kte; ++k) O.du[k] = (x[k] - I.u[k]) / delt;

  // v (BS:3198-3253)
  {
    const int k = kts;
    a[k] = -(dtz[k] * kmdz[k] * rhoinv[k]);
    b[k] = real(1.) + dtz[k] * (kmdz[k + 1] + rhosfc * (ust * ust) / wspd) * rhoinv[k] -
           real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff - real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1] * onoff;
    c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1] * onoff;
    d[k] = I.v[k] + dtz[k] * I.voce * (ust * ust) / wspd - dtz[k] * rhoinv[k] * I.s_awv[k + 1] * onoff +
           dtz[k] * rhoinv[k] * I.sd_awv[k + 1] * onoff + I.sub_v[k] * delt + I.det_v[k] * delt;
  }
  for (int k = kts + 1; k <= kte - 1; ++k) {
    a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * onoff - dtz[k] * kmdz[k] * rhoinv[k] +
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k] * onoff;
    b[k] = real(1.) + dtz[k] * (kmdz[k] + kmdz[k + 1]) * rhoinv[k] +
           real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * onoff +
           real(0.5) * dtz[k] * rhoinv[k] * (sd_aw[k] - sd_aw[k + 1]) * onoff;
    c[k] = -(dtz[k] * kmdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * onoff -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1] * onoff;
    d[k] = I.v[k] + dtz[k] * rhoinv[k] * (I.s_awv[k] - I.s_awv[k + 1]) * onoff -
           dtz[k] * rhoinv[k] * (I.sd_awv[k] - I.sd_awv[k + 1]) * onoff + I.sub_v[k] * delt + I.det_v[k] * delt;
  }
  a[kte] = 0;
  b[kte] = real(1.);
  c[kte] = real(0.);
  d[kte] = I.v[kte];
  tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
  for (int k = kts; k <= kte; ++k) O.dv[k] = (x[k] - I.v[k]) / delt;

  // thl (BS:3258-3321)
  {
    const int k = kts;
    a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
    b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    // BS:3279 in the object (mynn_tendencies 0x1180e-0x118ab FP64, 0x13992-0x13a2e FP32): the surface term first,
    // `addsd thl(1)` onto it, then each term added to or subtracted from the sum (the destination): of two NaNs the
    // flux term's, then the sum's survives. add_dst keeps that order (GCC picks the destination of a plain + per
    // build: a NaN flt with a NaN tcd gave either sign)
    d[k] = add_dst(add_dst(add_dst(add_dst(add_dst(dtz[k] * rhosfc * I.flt * rhoinv[k], thl[k]), I.tcd[k] * delt) -
                                       dtz[k] * rhoinv[k] * I.s_awthl[k + 1] - dtz[k] * rhoinv[k] * I.sd_awthl[k + 1],
                                   I.diss_heat[k] * delt),
                           I.sub_thl[k] * delt),
                   I.det_thl[k] * delt);
  }
  for (int k = kts + 1; k <= kte - 1; ++k) {
    a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] - dtz[k] * khdz[k] * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k];
    b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) +
           real(0.5) * dtz[k] * rhoinv[k] * (sd_aw[k] - sd_aw[k + 1]);
    c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    d[k] = thl[k] + I.tcd[k] * delt + dtz[k] * rhoinv[k] * (I.s_awthl[k] - I.s_awthl[k + 1]) +
           dtz[k] * rhoinv[k] * (I.sd_awthl[k] - I.sd_awthl[k + 1]) + I.diss_heat[k] * delt +
           I.sub_thl[k] * delt + I.det_thl[k] * delt;
  }
  a[kte] = real(0.);
  b[kte] = real(1.);
  c[kte] = real(0.);
  d[kte] = thl[kte];
  tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
  for (int k = kts; k <= kte; ++k) thl[k] = x[k];

  if (I.bl_mynn_mixqt) {  // BS:3323 total water (sqw)
    const real* sqw = O.sqw;
    {
      const int k = kts;
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
             real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
             real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
      d[k] = sqw[k] + dtz[k] * rhosfc * I.flq * rhoinv[k] + I.qcd[k] * delt - dtz[k] * rhoinv[k] * I.s_awqt[k + 1] -
             dtz[k] * rhoinv[k] * I.sd_awqt[k + 1];
    }
    for (int k = kts + 1; k <= kte - 1; ++k) {  // BS:3364
      a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] - dtz[k] * khdz[k] * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k];
      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) +
             real(0.5) * dtz[k] * rhoinv[k] * (sd_aw[k] - sd_aw[k + 1]);
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
             real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
      d[k] = sqw[k] + I.qcd[k] * delt + dtz[k] * rhoinv[k] * (I.s_awqt[k] - I.s_awqt[k + 1]) +
             dtz[k] * rhoinv[k] * (I.sd_awqt[k] - I.sd_awqt[k + 1]);
    }
    a[kte] = real(0.);  // BS:3375
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = sqw[kte];
    tridiag2(kte, a, b, c, d, sqw2, cppmpas_cw_);
  }
  // else sqw2 = sqw (BS:3384-3386), read only by the mixqt split below

  // sqc (BS:3388-3444): with bl_mynn_mixqt sqc2 is set by the split below
  if (I.bl_mynn_mixqt) {
  } else if (I.bl_mynn_cloudmix && I.FLAG_QC) {
    const int k = kts;
    a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
    b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    d[k] = I.sqc[k] + dtz[k] * rhosfc * I.flqc * rhoinv[k] + I.qcd[k] * delt - dtz[k] * rhoinv[k] * I.s_awqc[k + 1] -
           dtz[k] * rhoinv[k] * I.sd_awqc[k + 1] + I.det_sqc[k] * delt;
    for (int kk = kts + 1; kk <= kte - 1; ++kk) {
      const int q = kk;
      a[q] = real(0.5) * dtz[q] * rhoinv[q] * s_aw[q] - dtz[q] * khdz[q] * rhoinv[q] + real(0.5) * dtz[q] * rhoinv[q] * sd_aw[q];
      b[q] = real(1.) + dtz[q] * (khdz[q] + khdz[q + 1]) * rhoinv[q] +
             real(0.5) * dtz[q] * rhoinv[q] * (s_aw[q] - s_aw[q + 1]) + real(0.5) * dtz[q] * rhoinv[q] * (sd_aw[q] - sd_aw[q + 1]);
      c[q] = -dtz[q] * khdz[q + 1] * rhoinv[q] - real(0.5) * dtz[q] * rhoinv[q] * s_aw[q + 1] -
             real(0.5) * dtz[q] * rhoinv[q] * sd_aw[q + 1];
      d[q] = I.sqc[q] + I.qcd[q] * delt + dtz[q] * rhoinv[q] * (I.s_awqc[q] - I.s_awqc[q + 1]) +
             dtz[q] * rhoinv[q] * (I.sd_awqc[q] - I.sd_awqc[q + 1]) + I.det_sqc[q] * delt;
    }
    a[kte] = real(0.);
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = I.sqc[kte];
    tridiag2(kte, a, b, c, d, sqc2, cppmpas_cw_);
  } else {
    for (int k = kts; k <= kte; ++k) sqc2[k] = I.sqc[k];
  }

  // sqv (BS:3447-3521): with bl_mynn_mixqt sqv2 = sqv (BS:3519), then the split below
  if (I.bl_mynn_mixqt) {
    for (int k = kts; k <= kte; ++k) sqv2[k] = I.sqv[k];
  } else {
  {
    const int k = kts;
    real qvflux = I.flqv;  // BS:3470
    if (qvflux < real(0.0)) qvflux = fmx(qvflux, (fmn(real(0.9) * I.sqv[kts] - real(1e-8), real(0.0)) / dtz[kts]));
    a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
    b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    d[k] = I.sqv[k] + dtz[k] * rhosfc * qvflux * rhoinv[k] + I.qcd[k] * delt - dtz[k] * rhoinv[k] * I.s_awqv[k + 1] -
           dtz[k] * rhoinv[k] * I.sd_awqv[k + 1] + I.sub_sqv[k] * delt + I.det_sqv[k] * delt;
  }
  for (int k = kts + 1; k <= kte - 1; ++k) {
    a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] - dtz[k] * khdz[k] * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k];
    b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) +
           real(0.5) * dtz[k] * rhoinv[k] * (sd_aw[k] - sd_aw[k + 1]);
    c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] -
           real(0.5) * dtz[k] * rhoinv[k] * sd_aw[k + 1];
    d[k] = I.sqv[k] + I.qcd[k] * delt + dtz[k] * rhoinv[k] * (I.s_awqv[k] - I.s_awqv[k + 1]) +
           dtz[k] * rhoinv[k] * (I.sd_awqv[k] - I.sd_awqv[k + 1]) + I.sub_sqv[k] * delt + I.det_sqv[k] * delt;
  }
  a[kte] = real(0.);
  b[kte] = real(1.);
  c[kte] = real(0.);
  d[kte] = I.sqv[kte];
  tridiag2(kte, a, b, c, d, sqv2, cppmpas_cw_);
  }

  // sqi (BS:3526-3570)
  if (I.bl_mynn_cloudmix && I.FLAG_QI) {
    {
      const int k = kts;
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k];
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]);
      d[k] = I.sqi[k];
    }
    for (int k = kts + 1; k <= kte - 1; ++k) {
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k];
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]);
      d[k] = I.sqi[k];
    }
    a[kte] = real(0.);
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = I.sqi[kte];
    tridiag2(kte, a, b, c, d, sqi2, cppmpas_cw_);
  } else {
    for (int k = kts; k <= kte; ++k) sqi2[k] = I.sqi[k];
  }

  for (int k = kts; k <= kte; ++k) sqs2[k] = I.sqs[k];  // BS:3576-3607 (snow mixing disabled: .false.)

  // qni (BS:3612-3647)
  if (I.bl_mynn_cloudmix && I.FLAG_QNI && I.bl_mynn_mixscalars) {
    {
      const int k = kts;
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qni[k] - dtz[k] * rhoinv[k] * I.s_awqni[k + 1] * nonloc;
    }
    for (int k = kts + 1; k <= kte - 1; ++k) {
      a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * nonloc - dtz[k] * khdz[k] * rhoinv[k];
      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] +
             real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qni[k] + dtz[k] * rhoinv[k] * (I.s_awqni[k] - I.s_awqni[k + 1]) * nonloc;
    }
    a[kte] = real(0.);
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = I.qni[kte];
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    for (int k = kts; k <= kte; ++k) qni2[k] = x[k];
  } else {
    for (int k = kts; k <= kte; ++k) qni2[k] = I.qni[k];
  }
  // qnc, qnwfa and qnifa (BS:3653-3772, each under bl_mynn_cloudmix .AND. FLAG_x .AND. bl_mynn_mixscalars): qni's
  // solver with their own number concentration and mass flux. b(kts) adds khdz(k) + khdz(k+1) for qnwfa / qnifa and khdz(k+1) + khdz(k) for qnc
  // (as written): the same sum. qnbca (BS:3777-3814) and ozone (BS:3819-3851): their flags are .false.
  // qnc (BS:3653-3688)
  if (I.bl_mynn_cloudmix && I.FLAG_QNC && I.bl_mynn_mixscalars) {  // BS:3656
    {
      const int k = kts;
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qnc[k] - dtz[k] * rhoinv[k] * I.s_awqnc[k + 1] * nonloc;
    }
    for (int k = kts + 1; k <= kte - 1; ++k) {
      a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * nonloc - dtz[k] * khdz[k] * rhoinv[k];
      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] +
             real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qnc[k] + dtz[k] * rhoinv[k] * (I.s_awqnc[k] - I.s_awqnc[k + 1]) * nonloc;
    }
    a[kte] = real(0.);
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = I.qnc[kte];
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    for (int k = kts; k <= kte; ++k) qnc2[k] = x[k];
  } else {
    for (int k = kts; k <= kte; ++k) qnc2[k] = I.qnc[k];
  }
  // qnwfa (BS:3693-3730)
  if (I.bl_mynn_cloudmix && I.FLAG_QNWFA && I.bl_mynn_mixscalars) {  // BS:3695
    {
      const int k = kts;
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qnwfa[k] - dtz[k] * rhoinv[k] * I.s_awqnwfa[k + 1] * nonloc;
    }
    for (int k = kts + 1; k <= kte - 1; ++k) {
      a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * nonloc - dtz[k] * khdz[k] * rhoinv[k];
      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] +
             real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qnwfa[k] + dtz[k] * rhoinv[k] * (I.s_awqnwfa[k] - I.s_awqnwfa[k + 1]) * nonloc;
    }
    a[kte] = real(0.);
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = I.qnwfa[kte];
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    for (int k = kts; k <= kte; ++k) qnwfa2[k] = x[k];
  } else {
    for (int k = kts; k <= kte; ++k) qnwfa2[k] = I.qnwfa[k];
  }
  // qnifa (BS:3735-3772)
  if (I.bl_mynn_cloudmix && I.FLAG_QNIFA && I.bl_mynn_mixscalars) {  // BS:3737
    {
      const int k = kts;
      a[k] = -(dtz[k] * khdz[k] * rhoinv[k]);
      b[k] = real(1.) + dtz[k] * (khdz[k + 1] + khdz[k]) * rhoinv[k] - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qnifa[k] - dtz[k] * rhoinv[k] * I.s_awqnifa[k + 1] * nonloc;
    }
    for (int k = kts + 1; k <= kte - 1; ++k) {
      a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * nonloc - dtz[k] * khdz[k] * rhoinv[k];
      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] +
             real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * nonloc;
      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;
      d[k] = I.qnifa[k] + dtz[k] * rhoinv[k] * (I.s_awqnifa[k] - I.s_awqnifa[k + 1]) * nonloc;
    }
    a[kte] = real(0.);
    b[kte] = real(1.);
    c[kte] = real(0.);
    d[kte] = I.qnifa[kte];
    tridiag2(kte, a, b, c, d, x, cppmpas_cw_);
    for (int k = kts; k <= kte; ++k) qnifa2[k] = x[k];
  } else {
    for (int k = kts; k <= kte; ++k) qnifa2[k] = I.qnifa[k];
  }
  for (int k = kts; k <= kte; ++k) O.dozone[k] = real(0.0);

  if (I.bl_mynn_mixqt) {  // BS:3858 the total water split into vapour and condensate
    for (int k = kts; k <= kte; ++k) {
      const real th_new = thl[k] + C.xlvcp / I.exner[k] * I.sqc[k] + C.xlscp / I.exner[k] * I.sqi[k];
      const real t = th_new * I.exner[k];
      const real qsat = qsat_blend(t, C.t0c, tice, p[k]);
      if (cmp_gt(I.sqc[k], real(0.0)) || cmp_gt(I.sqi[k], real(0.0))) {  // initially saturated
        sqv2[k] = fmn(qsat, sqw2[k]);  // BS:3873 MIN(sqw2(k),qsat): minsd sqw2, qsat (sqw2 wins on a NaN qsat)
        const real portion_qc = I.sqc[k] / (I.sqc[k] + I.sqi[k]);
        const real portion_qi = I.sqi[k] / (I.sqc[k] + I.sqi[k]);
        const real condensate = fmx(sqw2[k] - qsat, real(0.0));
        sqc2[k] = condensate * portion_qc;
        sqi2[k] = condensate * portion_qi;
      } else {  // initially unsaturated
        sqv2[k] = sqw2[k];
        sqi2[k] = real(0.0);
        sqc2[k] = real(0.0);
      }
    }
  }

  for (int k = kts; k <= kte; ++k) O.dqv[k] = (sqv2[k] - I.sqv[k]) / delt;  // BS:3891
  if (!I.bl_mynn_cloudmix) {  // BS:3958 the cloud species not mixed
    for (int k = kts; k <= kte; ++k) {
      O.dqc[k] = real(0.);
      O.dqnc[k] = real(0.);
      O.dqi[k] = real(0.);
      O.dqni[k] = real(0.);
      O.dqs[k] = real(0.);
    }
  } else {
  if (I.FLAG_QC) {  // BS:3896
    for (int k = kts; k <= kte; ++k) O.dqc[k] = (sqc2[k] - I.sqc[k]) / delt;
  } else {
    for (int k = kts; k <= kte; ++k) O.dqc[k] = real(0.);
  }
  if (I.FLAG_QNC && I.bl_mynn_mixscalars) {  // BS:3915-3924
    for (int k = kts; k <= kte; ++k) O.dqnc[k] = (qnc2[k] - I.qnc[k]) / delt;
  } else {
    for (int k = kts; k <= kte; ++k) O.dqnc[k] = real(0.);
  }
  if (I.FLAG_QI) {
    for (int k = kts; k <= kte; ++k) O.dqi[k] = (sqi2[k] - I.sqi[k]) / delt;
  } else {
    for (int k = kts; k <= kte; ++k) O.dqi[k] = real(0.);
  }
  for (int k = kts; k <= kte; ++k) O.dqs[k] = real(0.);  // BS:3943 (disabled)
  if (I.FLAG_QNI && I.bl_mynn_mixscalars) {
    for (int k = kts; k <= kte; ++k) O.dqni[k] = (qni2[k] - I.qni[k]) / delt;
  } else {
    for (int k = kts; k <= kte; ++k) O.dqni[k] = real(0.);
  }
  }
  moisture_check(C, kte, delt, delp, I.exner, sqv2, sqc2, sqi2, sqs2, thl, O.dqv, O.dqc, O.dqi, O.dqs, O.dth);
  for (int k = kts; k <= kte; ++k)  // BS:3985
    if (O.dozone[k] * delt + I.ozone[k] < real(0.)) O.dozone[k] = -I.ozone[k] * real(0.99) / delt;
  if (I.FLAG_QI) {  // BS:3994
    for (int k = kts; k <= kte; ++k)
      O.dth[k] = (thl[k] + C.xlvcp / I.exner[k] * sqc2[k] + C.xlscp / I.exner[k] * (sqi2[k] + I.sqs[k]) - I.th[k]) /
                 delt;
  } else {
    for (int k = kts; k <= kte; ++k) O.dth[k] = (thl[k] + C.xlvcp / I.exner[k] * sqc2[k] - I.th[k]) / delt;
  }
  // not under bl_mynn_cloudmix (BS:4018-4035): without it qnwfa2 = qnwfa and qnifa2 = qnifa, so both are (x - x) / delt
  if (I.FLAG_QNWFA && I.FLAG_QNIFA && I.bl_mynn_mixscalars) {  // BS:4018-4035
    for (int k = kts; k <= kte; ++k) {
      O.dqnwfa[k] = (qnwfa2[k] - I.qnwfa[k]) / delt;
      O.dqnifa[k] = (qnifa2[k] - I.qnifa[k]) / delt;
    }
  } else {
    for (int k = kts; k <= kte; ++k) {
      O.dqnwfa[k] = real(0.);
      O.dqnifa[k] = real(0.);
    }
  }
  for (int k = kts; k <= kte; ++k) O.dqnbca[k] = real(0.);  // BS:4040-4048 (FLAG_QNBCA = .false.)
}

// BS:4316-4340
CPPMPAS_HD inline void retrieve_exchange_coeffs(int kte, const real* dfm, const real* dfh, const real* dz, real* K_m,
                                                real* K_h) {
  const int kts = 1;
  K_m[kts] = real(0.);
  K_h[kts] = real(0.);
  for (int k = kts + 1; k <= kte; ++k) {
    const real dzk = real(0.5) * (dz[k] + dz[k - 1]);
    K_m[k] = dfm[k] * dzk;
    K_h[k] = dfh[k] * dzk;
  }
}

// BS:4475-4615
CPPMPAS_HD inline void get_pblh(int kte, real& zi, const real* thetav1D, const real* qke1D, const real* zw1D,
                                const real* dz1D, real landsea, int& kzi) {
  const int kts = 1;
  const real sbl_lim = real(200.), sbl_damp = real(400.);
  kzi = 2;  // BS:4513
  int k = kts + 1;
  int kthv = 1;
  real minthv = real(9.E9);
  while (zw1D[k] <= real(200.)) {  // BS:4519
    // no bound on k in MPAS: a column top at or below 200 m reads thetav1D(k) past kte (undefined)
    if (k > kte) {
      kernel_fail("get_pblh: the model top is at or below 200 m (MPAS reads thetav1D past kte there)");
      return;
    }
    if (minthv > thetav1D[k]) {
      minthv = thetav1D[k];
      kthv = k;
    }
    k = k + 1;
  }
  (void)kthv;
  zi = real(0.);
  real delt_thv;
  if ((landsea - real(1.5)) >= 0) {  // BS:4532
    delt_thv = real(1.0);
  } else {
    delt_thv = real(1.25);
  }
  zi = real(0.);
  for (k = kts + 1; k <= kte - 1; ++k) {  // BS:4543
    if (thetav1D[k] >= (minthv + delt_thv)) {
      zi = zw1D[k] - dz1D[k - 1] *
                         fmn((thetav1D[k] - (minthv + delt_thv)) / fmx(thetav1D[k] - thetav1D[k - 1], real(1E-6)), real(1.0));
    }
    if (k == kte - 1) zi = zw1D[kts + 1];  // EXIT SAFEGUARD
    if (zi != real(0.0)) break;
  }
  const real maxqke = fmx(real(0.), qke1D[kts]);  // BS:4560 MAX(Qke1D(kts),0.): maxsd qke1D(kts), 0. (qke1D(kts) wins on a NaN)
  real TKEeps = maxqke / real(40.);
  TKEeps = fmx(TKEeps, real(0.02));
  real PBLH_TKE = real(0.);
  for (k = kts + 1; k <= kte - 1; ++k) {  // BS:4569
    const real qtke = fmx(qke1D[k] / real(2.), real(0.));
    const real qtkem1 = fmx(qke1D[k - 1] / real(2.), real(0.));
    if (qtke <= TKEeps) {
      PBLH_TKE = zw1D[k] - dz1D[k - 1] * fmn((TKEeps - qtke) / fmx(qtkem1 - qtke, real(1E-6)), real(1.0));
      PBLH_TKE = fmx(PBLH_TKE, zw1D[kts + 1]);
    }
    if (k == kte - 1) PBLH_TKE = zw1D[kts + 1];  // EXIT SAFEGUARD
    if (PBLH_TKE != real(0.)) break;
  }
  PBLH_TKE = fmn(zi + real(350.), PBLH_TKE);  // BS:4591 MIN(PBLH_TKE,zi+350.): minsd PBLH_TKE, zi+350. (PBLH_TKE wins on a NaN)
  PBLH_TKE = fmx(PBLH_TKE, fmx(zi - real(350.), real(10.)));
  const real wt = real(.5) * libm::tanh((zi - sbl_lim) / sbl_damp) + real(.5);  // BS:4594
  if (maxqke <= real(0.05)) {
  } else {
    zi = PBLH_TKE * (real(1.) - wt) + zi * wt;
  }
  for (k = kts + 1; k <= kte - 1; ++k) {  // BS:4603
    if (zw1D[k] >= zi) {
      kzi = k - 1;
      break;
    }
  }
}

// BS:5789-5846 (an out-of-line function in the object, condensation_edmf.isra.0)
CPPMPAS_HD inline void condensation_edmf(const Const& C, real QT, real THL, real P, real zagl, real& THV, real& QC) {
  const int niter = 50;  // BS:5808
  const real diff = real(1.e-6);
  const real EXN = libm::pow(P / C.p1000mb, C.rcp);  // BS:5812
  for (int i = 1; i <= niter; ++i) {
    const real T = EXN * THL + C.xlvcp * QC;
    const real QS = qsat_blend(T, C.t0c, tice, P);
    const real QCOLD = QC;
    QC = real(0.5) * QC + real(0.5) * fmx((QT - QS), real(0.));
    if (fabs_(QC - QCOLD) < diff) break;
  }
  const real T = EXN * THL + C.xlvcp * QC;  // BS:5822
  const real QS = qsat_blend(T, C.t0c, tice, P);
  QC = fmx(QT - QS, real(0.));
  if (zagl < real(100.)) QC = real(0.);  // BS:5827
  THV = (THL + C.xlvcp * QC) * (real(1.) + QT * (C.rvovrd - real(1.)) - C.rvovrd * QC);  // BS:5830
}

// BS:4637-5785 DMP_mf with momentum_opt = bl_mynn_edmf_mom, tke_opt = bl_mynn_edmf_tke, scalar_opt =
// bl_mynn_mixscalars, mix_chem = .false., env_subs = .false. (BS:407: so sub_u, sub_v, det_u, det_v stay 0)
struct MfIn {
  const real *zw, *dz, *p, *rho, *u, *v, *w, *th, *thl, *thv, *tk, *qt, *qv, *qc, *qke, *qnc, *qni, *qnwfa, *qnifa,
      *qnbca, *exner;
  real dt, ust, flt, fltv, flq, flqv, pblh, dx, landsea, ts, Psig_shcu;
  int kpbl;
  bool scalar_opt;
  const real* rstoch_col;
  bool momentum_opt, tke_opt;
};
struct MfOut {
  real *vt, *vq, *sgm;                                                     // inout
  real *edmf_a, *edmf_w, *edmf_qt, *edmf_thl, *edmf_ent, *edmf_qc;          // out
  real *s_aw, *s_awthl, *s_awqt, *s_awqv, *s_awqc, *s_awu, *s_awv, *s_awqke, *s_awqnc, *s_awqni, *s_awqnwfa,
      *s_awqnifa, *s_awqnbca;                                              // kts:kte+1
  real *sub_thl, *sub_sqv, *sub_u, *sub_v, *det_thl, *det_sqv, *det_sqc, *det_u, *det_v;
  real *qc_bl1d, *cldfra_bl1d;                                             // inout
  real *maxwidth, *maxmf, *ztop;
  int* ktop;
};
CPPMPAS_HD inline void dmp_mf(const Const& C, int kte, const MfIn& I, const MfOut& O,
    CPPMPAS_COLUMN_CURSOR) {
  const int kts = 1;
  const real* zw = I.zw;
  const real* dz = I.dz;
  const real pblh = I.pblh, dx = I.dx, landsea = I.landsea, flt = I.flt, fltv = I.fltv, flq = I.flq;
  // BS:4724-4730 (kts:kte+1, 1:NUP); 1-based [k][i]
  CPPMPAS_COLUMN_ARRAY2(real, UPW, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPTHL, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQT, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQC, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPA, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPU, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPV, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPTHV, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQKE, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQNC, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQNI, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQNWFA, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQNIFA, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, UPQNBCA, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY2(real, ENT, KM, NUP + 1)
  CPPMPAS_COLUMN_ARRAY(real, exneri, KM)
  CPPMPAS_COLUMN_ARRAY(real, dzi, KM)
  CPPMPAS_COLUMN_ARRAY(real, rhoz, KM)
  CPPMPAS_COLUMN_ARRAY(real, edmf_th, KM)
  CPPMPAS_COLUMN_ARRAY(real, envm_thl, KM)
  CPPMPAS_COLUMN_ARRAY(real, envm_sqv, KM)
  CPPMPAS_COLUMN_ARRAY(real, envm_sqc, KM)
  CPPMPAS_COLUMN_ARRAY(real, envm_u, KM)
  CPPMPAS_COLUMN_ARRAY(real, envm_v, KM)
  const real Atot = real(0.10), lmax = real(1000.), lmin = real(300.), dlmin = real(0.), dcut = real(1.2);  // BS:4752-4758
  const real cf_thresh = real(0.5), fluxportion = real(0.75), dzpmax = real(300.), pgfac = real(0.00);
  for (int k = kts; k <= kte + 1; ++k)  // BS:4836-4855
    for (int i = 1; i <= NUP; ++i) {
      UPW[k][i] = real(0.);
      UPTHL[k][i] = real(0.);
      UPTHV[k][i] = real(0.);
      UPQT[k][i] = real(0.);
      UPA[k][i] = real(0.);
      UPU[k][i] = real(0.);
      UPV[k][i] = real(0.);
      UPQC[k][i] = real(0.);
      UPQKE[k][i] = real(0.);
      UPQNC[k][i] = real(0.);
      UPQNI[k][i] = real(0.);
      UPQNWFA[k][i] = real(0.);
      UPQNIFA[k][i] = real(0.);
      UPQNBCA[k][i] = real(0.);
      if (k <= kte) ENT[k][i] = real(0.001);
    }
  for (int k = kts; k <= kte; ++k) {  // BS:4857-4862
    O.edmf_a[k] = real(0.);
    O.edmf_w[k] = real(0.);
    O.edmf_qt[k] = real(0.);
    O.edmf_thl[k] = real(0.);
    O.edmf_ent[k] = real(0.);
    O.edmf_qc[k] = real(0.);
  }
  for (int k = kts; k <= kte + 1; ++k) {  // BS:4868-4880
    O.s_aw[k] = real(0.);
    O.s_awthl[k] = real(0.);
    O.s_awqt[k] = real(0.);
    O.s_awqv[k] = real(0.);
    O.s_awqc[k] = real(0.);
    O.s_awu[k] = real(0.);
    O.s_awv[k] = real(0.);
    O.s_awqke[k] = real(0.);
    O.s_awqnc[k] = real(0.);
    O.s_awqni[k] = real(0.);
    O.s_awqnwfa[k] = real(0.);
    O.s_awqnifa[k] = real(0.);
    O.s_awqnbca[k] = real(0.);
  }
  for (int k = kts; k <= kte; ++k) {  // BS:4886-4894
    O.sub_thl[k] = real(0.);
    O.sub_sqv[k] = real(0.);
    O.sub_u[k] = real(0.);
    O.sub_v[k] = real(0.);
    O.det_thl[k] = real(0.);
    O.det_sqv[k] = real(0.);
    O.det_sqc[k] = real(0.);
    O.det_u[k] = real(0.);
    O.det_v[k] = real(0.);
  }
  real nup2 = NUP;  // BS:4895
  real maxw = real(0.0);  // BS:4899
  real cloud_base = real(9000.0);
  int k50 = 0;
  for (int k = 1; k <= kte - 1; ++k) {  // BS:4901
    if (zw[k] > pblh + real(500.)) break;
    real wpbl = I.w[k];
    if (I.w[k] < real(0.)) wpbl = real(2.) * I.w[k];
    maxw = fmx(maxw, fabs_(wpbl));
    if (zw[k] <= real(50.)) k50 = k;
    const real qc_sgs = fmx(I.qc[k], O.qc_bl1d[k]);
    if (qc_sgs > real(1E-5) && (O.cldfra_bl1d[k] >= real(0.5)) && cloud_base == real(9000.0)) cloud_base = real(0.5) * (zw[k] + zw[k + 1]);
  }
  maxw = fmx(maxw - real(1.0), real(0.));  // BS:4919-4920: maxsd 0., x (0. wins on a NaN)
  real Psig_w = fmx(real(1.0) - maxw, real(0.0));
  Psig_w = fmn(Psig_w, I.Psig_shcu);
  real fltv2 = fltv;  // BS:4924
  if (Psig_w == real(0.0) && fltv > real(0.0)) fltv2 = -real(1.) * fltv;
  bool superadiabatic = false;  // BS:4929
  real hux;
  if ((landsea - real(1.5)) >= 0) {
    hux = -real(0.001);
  } else {
    hux = -real(0.005);
  }
  const real tvs = I.ts * (real(1.0) + C.p608 * I.qv[kts]);  // BS:4935
  for (int k = 1; k <= (k50 - 1 > 1 ? k50 - 1 : 1); ++k) {
    if (k == 1) {
      if ((I.thv[k] - tvs) / (real(0.5) * dz[k]) < hux) {
        superadiabatic = true;
      } else {
        superadiabatic = false;
        break;
      }
    } else {
      if ((I.thv[k] - I.thv[k - 1]) / (real(0.5) * (dz[k] + dz[k - 1])) < hux) {
        superadiabatic = true;
      } else {
        superadiabatic = false;
        break;
      }
    }
  }
  real maxwidth = fmn(dx * dcut, lmax);  // BS:4963
  maxwidth = fmn(maxwidth, real(1.1) * pblh);
  // BS:4968 / 4970: the object's minsd / minss takes cloud_base's product as the destination and maxwidth as the
  // source in both precisions (dbl a686, 7e42; sgl abbe, 89c4): a NaN cloud_base keeps maxwidth
  if ((landsea - real(1.5)) < 0) {  // BS:4967
    maxwidth = fmn(real(0.5) * cloud_base, maxwidth);
  } else {
    maxwidth = fmn(real(0.9) * cloud_base, maxwidth);
  }
  const real wspd_pbl = msqrt(fmx(I.u[kts] * I.u[kts] + I.v[kts] * I.v[kts], real(0.01)));  // BS:4973
  (void)wspd_pbl;
  real width_flx;
  if ((landsea - real(1.5)) < 0) {  // BS:4976
    width_flx = fmx(fmn(real(1000.) * (real(0.6) * libm::tanh((fltv - real(0.040)) / real(0.04)) + real(.5)), real(1000.)), real(0.));
  } else {
    width_flx = fmx(fmn(real(1000.) * (real(0.6) * libm::tanh((fltv - real(0.007)) / real(0.02)) + real(.5)), real(1000.)), real(0.));
  }
  // BS:4981: the double object's minsd takes width_flx as the destination and maxwidth (its stack slot) as the
  // source (dbl 7ea7), the single one's minss the reverse (sgl 8a37)
  maxwidth = kSingle ? fmn(maxwidth, width_flx) : fmn(width_flx, maxwidth);  // BS:4981
  real minwidth = lmin;
  if (maxwidth >= (lmax - real(1.0)) && fltv > real(0.2)) minwidth = lmin + dlmin * fmn((fltv - real(0.2)) / real(0.3), real(1.));
  if (maxwidth <= minwidth) {  // BS:4987
    nup2 = 0;
    maxwidth = real(0.0);
  }
  int ktop = 0;  // BS:4993
  real ztop = real(0.0);
  real maxmf = real(0.0);
  real dl = real(0.);
  const real* thl = I.thl;
  if (fltv2 > real(0.002) && (maxwidth > minwidth) && superadiabatic) {  // BS:4998
    real cn = real(0.);
    const real d = -real(1.9);
    dl = (maxwidth - minwidth) / real(NUP - 1);
    for (int i = 1; i <= NUP; ++i) {  // BS:5004: the scalar pow in the double build; MPAS single vectorises the
      // l**d of this loop (two _ZGVbN4vv_powf for i = 1..4, 5..8, the sum cn in order: __bl_mynn_subroutines_MOD_dmp_mf
      // 0x2e112f, 0x2e11b7) and reuses them in the loop of BS:5030
      const real l = minwidth + dl * real(i - 1);
      const real ld = libm::kLanes == 4 ? libm::mvec_pow(l, d) : libm::pow(l, d);
      cn = cn + ld * (l * l) / (dx * dx) * dl;
    }
    const real Cc = Atot / cn;  // BS:5009
    real acfac;
    if ((landsea - real(1.5)) < 0) {  // BS:5012
      acfac = real(.5) * libm::tanh((fltv2 - real(0.02)) / real(0.05)) + real(.5);
    } else {
      acfac = real(.5) * libm::tanh((fltv2 - real(0.01)) / real(0.03)) + real(.5);
    }
    real ac_wsp;
    if (wspd_pbl <= real(10.)) {  // BS:5021
      ac_wsp = real(1.0);
    } else {
      ac_wsp = real(1.0) - fmn((wspd_pbl - real(10.0)) / real(15.), real(1.0));
    }
    acfac = acfac * ac_wsp;
    for (int i = 1; i <= NUP; ++i) {  // BS:5030: _ZGVbN2vv_pow, four pairs (i = 1,2 / 3,4 / 5,6 / 7,8)
      const real l = minwidth + dl * real(i - 1);
      const real N = Cc * libm::mvec_pow(l, d);
      UPA[1][i] = N * l * l / (dx * dx) * dl;
      UPA[1][i] = UPA[1][i] * acfac;
    }
    const real z0 = real(50.);  // BS:5042
    const real pwmin = real(0.1);
    const real pwmax = real(0.4);
    const real wstar = fmx(real(1.E-2), libm::pow(C.gtr * fltv2 * pblh, onethird));  // BS:5046
    const real qstar = fmx(real(1.0E-5), flq) / wstar;  // BS:5047 maxsd flq, 1.0E-5 (flq wins on a NaN)
    const real thstar = flt / wstar;
    const real csigma = real(1.34);  // BS:5050-5054 (water and land)
    real exc_fac;
    if ((landsea - real(1.5)) >= 0) {  // BS:5059 (env_subs = .false.)
      exc_fac = real(0.58) * real(4.0);
    } else {
      exc_fac = real(0.58);
    }
    exc_fac = exc_fac * ac_wsp;
    const real zp = libm::pow(z0 / pblh, onethird);  // BS:5071-5073: one pow
    const real sigmaW = csigma * wstar * zp * (1 - real(0.8) * z0 / pblh);
    const real sigmaQT = csigma * qstar * zp;
    const real sigmaTH = csigma * thstar * zp;
    const real wmin = fmn(sigmaW * pwmin, real(0.1));  // BS:5077
    // BS:5078 MIN(sigmaW*pwmax,0.5): FP64 minsd 0.5, x (0.5 wins on a NaN); FP32 minss x, 0.5 (x wins)
#if defined(CPPMPAS_SINGLE_PRECISION)
    const real wmax = fmn(real(0.5), sigmaW * pwmax);
#else
    const real wmax = fmn(sigmaW * pwmax, real(0.5));
#endif
    for (int i = 1; i <= NUP; ++i) {  // BS:5081
      UPW[1][i] = wmin + real(i) / real(NUP) * (wmax - wmin);
      UPU[1][i] = (I.u[kts] * dz[kts + 1] + I.u[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPV[1][i] = (I.v[kts] * dz[kts + 1] + I.v[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPQC[1][i] = real(0.0);
      const real exc_heat = exc_fac * UPW[1][i] * sigmaTH / sigmaW;
      UPTHV[1][i] = (I.thv[kts] * dz[kts + 1] + I.thv[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]) + exc_heat;
      UPTHL[1][i] = (thl[kts] * dz[kts + 1] + thl[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]) + exc_heat;
      const real exc_moist = exc_fac * UPW[1][i] * sigmaQT / sigmaW;
      UPQT[1][i] = (I.qt[kts] * dz[kts + 1] + I.qt[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]) + exc_moist;
      UPQKE[1][i] = (I.qke[kts] * dz[kts + 1] + I.qke[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPQNC[1][i] = (I.qnc[kts] * dz[kts + 1] + I.qnc[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPQNI[1][i] = (I.qni[kts] * dz[kts + 1] + I.qni[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPQNWFA[1][i] = (I.qnwfa[kts] * dz[kts + 1] + I.qnwfa[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPQNIFA[1][i] = (I.qnifa[kts] * dz[kts + 1] + I.qnifa[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
      UPQNBCA[1][i] = (I.qnbca[kts] * dz[kts + 1] + I.qnbca[kts + 1] * dz[kts]) / (dz[kts] + dz[kts + 1]);
    }
    for (int k = kts; k <= kte; ++k) {  // BS:5119
      envm_thl[k] = thl[k];
      envm_sqv[k] = I.qv[k];
      envm_sqc[k] = I.qc[k];
      envm_u[k] = I.u[k];
      envm_v[k] = I.v[k];
    }
    for (int k = kts; k <= kte - 1; ++k)  // BS:5124
      rhoz[k] = (I.rho[k] * dz[k + 1] + I.rho[k + 1] * dz[k]) / (dz[k + 1] + dz[k]);
    rhoz[kte] = I.rho[kte];
    const real dxsa = real(1.) - fmn(fmx((real(12000.0) - dx) / (real(12000.0) - real(3000.0)), real(0.)), real(1.));  // BS:5130
    real dzp = real(0.);
    for (int i = 1; i <= NUP; ++i) {  // BS:5133
      real QCn = real(0.);
      int overshoot = 0;
      const real l = minwidth + dl * real(i - 1);
      for (int k = kts + 1; k <= kte - 1; ++k) {  // BS:5137
        const real wmin_k = real(0.3) + l * real(0.0005);  // BS:5140
        ENT[k][i] = real(0.33) / (fmn(fmx(UPW[k - 1][i], wmin_k), real(0.9)) * l);
        ENT[k][i] = fmx(ENT[k][i], real(0.0003));
        if (zw[k] >= fmn(pblh + real(1500.), real(4000.))) ENT[k][i] = ENT[k][i] + (zw[k] - fmn(pblh + real(1500.), real(4000.))) * real(5.0E-6);
        ENT[k][i] = ENT[k][i] * (real(1.0) - I.rstoch_col[k]);  // BS:5158
        ENT[k][i] = fmn(ENT[k][i], real(0.9) / (zw[k + 1] - zw[k]));
        const real Uk = (I.u[k] * dz[k + 1] + I.u[k + 1] * dz[k]) / (dz[k + 1] + dz[k]);  // BS:5163
        const real Ukm1 = (I.u[k - 1] * dz[k] + I.u[k] * dz[k - 1]) / (dz[k - 1] + dz[k]);
        const real Vk = (I.v[k] * dz[k + 1] + I.v[k + 1] * dz[k]) / (dz[k + 1] + dz[k]);
        const real Vkm1 = (I.v[k - 1] * dz[k] + I.v[k] * dz[k - 1]) / (dz[k - 1] + dz[k]);
        const real EntExp = ENT[k][i] * (zw[k + 1] - zw[k]);  // BS:5169
        const real EntExm = EntExp * real(0.3333);
        const real QTn = UPQT[k - 1][i] * (real(1.) - EntExp) + I.qt[k] * EntExp;
        const real THLn = UPTHL[k - 1][i] * (real(1.) - EntExp) + thl[k] * EntExp;
        const real Un = UPU[k - 1][i] * (real(1.) - EntExm) + I.u[k] * EntExm + dxsa * pgfac * (Uk - Ukm1);
        const real Vn = UPV[k - 1][i] * (real(1.) - EntExm) + I.v[k] * EntExm + dxsa * pgfac * (Vk - Vkm1);
        const real QKEn = UPQKE[k - 1][i] * (real(1.) - EntExp) + I.qke[k] * EntExp;
        const real QNCn = UPQNC[k - 1][i] * (real(1.) - EntExp) + I.qnc[k] * EntExp;
        const real QNIn = UPQNI[k - 1][i] * (real(1.) - EntExp) + I.qni[k] * EntExp;
        const real QNWFAn = UPQNWFA[k - 1][i] * (real(1.) - EntExp) + I.qnwfa[k] * EntExp;
        const real QNIFAn = UPQNIFA[k - 1][i] * (real(1.) - EntExp) + I.qnifa[k] * EntExp;
        const real QNBCAn = UPQNBCA[k - 1][i] * (real(1.) - EntExp) + I.qnbca[k] * EntExp;
        const real qc_ent = QCn;  // BS:5184
        const real qt_ent = QTn;
        const real thl_ent = THLn;
        const real Pk = (I.p[k] * dz[k + 1] + I.p[k + 1] * dz[k]) / (dz[k + 1] + dz[k]);  // BS:5206
        real THVn;
        condensation_edmf(C, QTn, THLn, Pk, zw[k + 1], THVn, QCn);
        const real THVk = (I.thv[k] * dz[k + 1] + I.thv[k + 1] * dz[k]) / (dz[k + 1] + dz[k]);  // BS:5211
        const real THVkm1 = (I.thv[k - 1] * dz[k] + I.thv[k] * dz[k - 1]) / (dz[k - 1] + dz[k]);
        const real B = C.grav * (THVn / THVk - real(1.0));  // BS:5215
        real BCOEFF;
        if (B > real(0.)) {
          BCOEFF = real(0.15);
        } else {
          BCOEFF = real(0.2);
        }
        real Wn;
        if (UPW[k - 1][i] < real(0.2)) {  // BS:5230
          Wn = UPW[k - 1][i] + (-real(2.) * ENT[k][i] * UPW[k - 1][i] + BCOEFF * B / fmx(UPW[k - 1][i], real(0.2))) *
                                   fmn(real(250.), zw[k] - zw[k - 1]);
        } else {
          Wn = UPW[k - 1][i] + (-real(2.) * ENT[k][i] * UPW[k - 1][i] + BCOEFF * B / UPW[k - 1][i]) *
                                   fmn(real(250.), zw[k] - zw[k - 1]);
        }
        if (Wn > UPW[k - 1][i] + fmn(real(1.25) * (zw[k] - zw[k - 1]) / real(200.), real(2.0)))  // BS:5237
          Wn = UPW[k - 1][i] + fmn(real(1.25) * (zw[k] - zw[k - 1]) / real(200.), real(2.0));
        if (Wn < UPW[k - 1][i] - fmn(real(1.25) * (zw[k] - zw[k - 1]) / real(200.), real(2.0)))
          Wn = UPW[k - 1][i] - fmn(real(1.25) * (zw[k] - zw[k - 1]) / real(200.), real(2.0));
        Wn = fmn(fmx(Wn, real(0.0)), real(3.0));
        if (k == kts + 1 && Wn == real(0.)) {  // BS:5248
          nup2 = 0;
          break;
        }
        if (Wn <= real(0.0) && overshoot == 0) {  // BS:5264
          overshoot = 1;
          if (THVk - THVkm1 > real(0.0)) {
            const real bvf = msqrt(C.gtr * (THVk - THVkm1) / dz[k]);
            const real Frz = UPW[k - 1][i] / (bvf * dz[k]);
            dzp = dz[k] * fmx(fmn(Frz, real(1.0)), real(0.0));
          }
        } else {
          dzp = dz[k];
        }
        const real aratio = fmn(UPA[k - 1][i] / (real(1.) - UPA[k - 1][i]), real(0.5));  // BS:5285
        const real detturb = real(0.00008);
        // BS:5287 -0.060/MAX(1.0,x): maxsd 1.0, x (1.0 wins on a NaN), then the quotient negated (xorpd)
        const real oow = -(real(0.060) / fmx((real(0.5) * (Wn + UPW[k - 1][i])), real(1.0)));
        // BS:5288 MIN(MAX(..),.0002): minsd MAX(..), .0002 (the MAX wins on a NaN)
        const real detrate = fmn(real(.0002), fmx(oow * (Wn - UPW[k - 1][i]) / dz[k], detturb));
        const real detrateUV = fmn(fmx(oow * (Wn - UPW[k - 1][i]) / dz[k], detturb), real(.0001));
        envm_thl[k] = envm_thl[k] + (real(0.5) * (thl_ent + UPTHL[k - 1][i]) - thl[k]) * detrate * aratio * fmn(dzp, dzpmax);
        const real qv_ent = real(0.5) * (fmx(qt_ent - qc_ent, real(0.)) + fmx(UPQT[k - 1][i] - UPQC[k - 1][i], real(0.)));
        envm_sqv[k] = envm_sqv[k] + (qv_ent - I.qv[k]) * detrate * aratio * fmn(dzp, dzpmax);
        if (UPQC[k - 1][i] > real(1E-8)) {  // BS:5293
          real qc_grid;
          if (I.qc[k] > real(1E-6)) {
            qc_grid = I.qc[k];
          } else {
            qc_grid = O.cldfra_bl1d[k] * O.qc_bl1d[k];
          }
          envm_sqc[k] = envm_sqc[k] + fmx(UPA[k - 1][i] * real(0.5) * (QCn + UPQC[k - 1][i]) - qc_grid, real(0.0)) * detrate *
                                          aratio * fmn(dzp, dzpmax);
        }
        envm_u[k] = envm_u[k] + (real(0.5) * (Un + UPU[k - 1][i]) - I.u[k]) * detrateUV * aratio * fmn(dzp, dzpmax);
        envm_v[k] = envm_v[k] + (real(0.5) * (Vn + UPV[k - 1][i]) - I.v[k]) * detrateUV * aratio * fmn(dzp, dzpmax);
        if (Wn > real(0.)) {  // BS:5304
          UPW[k][i] = Wn;
          UPTHV[k][i] = THVn;
          UPTHL[k][i] = THLn;
          UPQT[k][i] = QTn;
          UPQC[k][i] = QCn;
          UPU[k][i] = Un;
          UPV[k][i] = Vn;
          UPQKE[k][i] = QKEn;
          UPQNC[k][i] = QNCn;
          UPQNI[k][i] = QNIn;
          UPQNWFA[k][i] = QNWFAn;
          UPQNIFA[k][i] = QNIFAn;
          UPQNBCA[k][i] = QNBCAn;
          UPA[k][i] = UPA[k - 1][i];
          ktop = ktop > k ? ktop : k;
        } else {
          break;
        }
      }
    }
  } else {
    nup2 = real(0.);  // BS:5352
  }
  ktop = ktop < kte - 1 ? ktop : kte - 1;  // BS:5355
  if (ktop == 0) {
    ztop = real(0.0);
  } else {
    ztop = zw[ktop];
  }
  if (nup2 > 0) {  // BS:5362
    for (int i = 1; i <= NUP; ++i)
      for (int k = kts; k <= kte - 1; ++k) {
        O.s_aw[k + 1] = O.s_aw[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * Psig_w;
        O.s_awthl[k + 1] = O.s_awthl[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPTHL[k][i] * Psig_w;
        O.s_awqt[k + 1] = O.s_awqt[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQT[k][i] * Psig_w;
        const real qc_plume = UPQC[k][i];
        O.s_awqc[k + 1] = O.s_awqc[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * qc_plume * Psig_w;
        O.s_awqv[k + 1] = O.s_awqt[k + 1] - O.s_awqc[k + 1];
      }
    if (I.momentum_opt)  // BS:5383
      for (int i = 1; i <= NUP; ++i)
        for (int k = kts; k <= kte - 1; ++k) {
          O.s_awu[k + 1] = O.s_awu[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPU[k][i] * Psig_w;
          O.s_awv[k + 1] = O.s_awv[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPV[k][i] * Psig_w;
        }
    if (I.tke_opt)  // BS:5392
      for (int i = 1; i <= NUP; ++i)
        for (int k = kts; k <= kte - 1; ++k)
          O.s_awqke[k + 1] = O.s_awqke[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQKE[k][i] * Psig_w;
    if (I.scalar_opt) {  // BS:5410 (k up to kte: rhoz(kte) = rho(kte))
      for (int k = kts; k <= kte; ++k)
        for (int i = 1; i <= NUP; ++i) {
          O.s_awqnc[k + 1] = O.s_awqnc[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQNC[k][i] * Psig_w;
          O.s_awqni[k + 1] = O.s_awqni[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQNI[k][i] * Psig_w;
          O.s_awqnwfa[k + 1] = O.s_awqnwfa[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQNWFA[k][i] * Psig_w;
          O.s_awqnifa[k + 1] = O.s_awqnifa[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQNIFA[k][i] * Psig_w;
          O.s_awqnbca[k + 1] = O.s_awqnbca[k + 1] + rhoz[k] * UPA[k][i] * UPW[k][i] * UPQNBCA[k][i] * Psig_w;
        }
    }
    real flx1;
    if (O.s_aw[kts + 1] != real(0.)) {  // BS:5425
      dzi[kts] = real(0.5) * (dz[kts] + dz[kts + 1]);
      flx1 = fmx(O.s_aw[kts + 1] * (I.th[kts] - I.th[kts + 1]) / dzi[kts], real(1.0e-5));
    } else {
      flx1 = real(0.0);
    }
    real adjustment = real(1.0);  // BS:5433
    if (flx1 > fluxportion * flt / dz[kts] && flx1 > real(0.0)) {
      adjustment = fluxportion * flt / dz[kts] / flx1;
      for (int k = kts; k <= kte + 1; ++k) {
        O.s_aw[k] = O.s_aw[k] * adjustment;
        O.s_awthl[k] = O.s_awthl[k] * adjustment;
        O.s_awqt[k] = O.s_awqt[k] * adjustment;
        O.s_awqc[k] = O.s_awqc[k] * adjustment;
        O.s_awqv[k] = O.s_awqv[k] * adjustment;
        O.s_awqnc[k] = O.s_awqnc[k] * adjustment;
        O.s_awqni[k] = O.s_awqni[k] * adjustment;
        O.s_awqnwfa[k] = O.s_awqnwfa[k] * adjustment;
        O.s_awqnifa[k] = O.s_awqnifa[k] * adjustment;
        O.s_awqnbca[k] = O.s_awqnbca[k] * adjustment;
        if (I.momentum_opt) {  // BS:5448
          O.s_awu[k] = O.s_awu[k] * adjustment;
          O.s_awv[k] = O.s_awv[k] * adjustment;
        }
        if (I.tke_opt) O.s_awqke[k] = O.s_awqke[k] * adjustment;  // BS:5452
        for (int i = 1; i <= NUP; ++i) UPA[k][i] = UPA[k][i] * adjustment;
      }
    }
    for (int k = kts; k <= kte - 1; ++k)  // BS:5464
      for (int i = 1; i <= NUP; ++i) {
        O.edmf_a[k] = O.edmf_a[k] + UPA[k][i];
        O.edmf_w[k] = O.edmf_w[k] + rhoz[k] * UPA[k][i] * UPW[k][i];
        O.edmf_qt[k] = O.edmf_qt[k] + rhoz[k] * UPA[k][i] * UPQT[k][i];
        O.edmf_thl[k] = O.edmf_thl[k] + rhoz[k] * UPA[k][i] * UPTHL[k][i];
        O.edmf_ent[k] = O.edmf_ent[k] + rhoz[k] * UPA[k][i] * ENT[k][i];
        O.edmf_qc[k] = O.edmf_qc[k] + rhoz[k] * UPA[k][i] * UPQC[k][i];
      }
    for (int k = kts; k <= kte - 1; ++k) {  // BS:5474
      if (O.edmf_a[k] > real(0.)) {
        O.edmf_w[k] = O.edmf_w[k] / O.edmf_a[k];
        O.edmf_qt[k] = O.edmf_qt[k] / O.edmf_a[k];
        O.edmf_thl[k] = O.edmf_thl[k] / O.edmf_a[k];
        O.edmf_ent[k] = O.edmf_ent[k] / O.edmf_a[k];
        O.edmf_qc[k] = O.edmf_qc[k] / O.edmf_a[k];
        O.edmf_a[k] = O.edmf_a[k] * Psig_w;
        if (O.edmf_a[k] * O.edmf_w[k] > maxmf) maxmf = O.edmf_a[k] * O.edmf_w[k];
      }
    }
    for (int k = kts; k <= kte - 1; ++k) {  // BS:5584
      exneri[k] = (I.exner[k] * dz[k + 1] + I.exner[k + 1] * dz[k]) / (dz[k + 1] + dz[k]);
      edmf_th[k] = O.edmf_thl[k] + C.xlvcp / exneri[k] * O.edmf_qc[k];
      dzi[k] = real(0.5) * (dz[k] + dz[k + 1]);
    }
    for (int k = kts + 1; k <= kte - 2; ++k) {  // BS:5593
      if (k > ktop) break;
      if (real(0.5) * (O.edmf_qc[k] + O.edmf_qc[k - 1]) > real(0.0) && (O.cldfra_bl1d[k] < cf_thresh)) {
        const real Aup = (O.edmf_a[k] * dzi[k - 1] + O.edmf_a[k - 1] * dzi[k]) / (dzi[k - 1] + dzi[k]);
        const real QTp = (O.edmf_qt[k] * dzi[k - 1] + O.edmf_qt[k - 1] * dzi[k]) / (dzi[k - 1] + dzi[k]);
        // BS:5598 THp and BS:5603-5605 esat_blend / qsl are not used
        real QCp;
        if (O.edmf_qc[k] > real(0.0) && O.edmf_qc[k - 1] > real(0.0)) {  // BS:5608
          QCp = (O.edmf_qc[k] * dzi[k - 1] + O.edmf_qc[k - 1] * dzi[k]) / (dzi[k - 1] + dzi[k]);
        } else {
          QCp = fmx(O.edmf_qc[k], O.edmf_qc[k - 1]);
        }
        const real tk = I.tk[k];
        const real xl = xl_blend(tk, C.t0c, tice, C.cice, C.cliq, C.cpv, C.xls, C.xlv);  // BS:5615
        const real qsat_tk = qsat_blend(tk, C.t0c, tice, I.p[k]);
        const real rsl = xl * qsat_tk / (C.r_v * (tk * tk));
        const real cpm = C.cp + I.qt[k] * C.cpv;
        const real a = real(1.) / (real(1.) + xl * rsl / cpm);
        const real b9 = a * rsl;
        const real q2p = C.xlvcp / I.exner[k];  // BS:5624
        const real pt = thl[k] + q2p * QCp * Aup;
        const real bb = b9 * tk / pt;
        const real qww = real(1.) + real(0.61) * I.qt[k];  // BS:5632
        const real alpha = real(0.61) * pt;
        const real beta = pt * xl / (tk * C.cp) - real(1.61) * pt;
        real sigq = real(10.) * Aup * (QTp - I.qt[k]);  // BS:5649
        sigq = fmx(sigq, qsat_tk * real(0.02));
        sigq = fmn(sigq, qsat_tk * real(0.25));
        const real qmq = a * (I.qt[k] - qsat_tk);  // BS:5654
        real Q1 = qmq / sigq;
        real mf_cf;
        if ((landsea - real(1.5)) >= 0) {  // BS:5657
          mf_cf = fmn(fmx(real(0.5) + real(0.36) * libm::atan(real(1.55) * Q1), real(0.01)), real(0.6));
          mf_cf = fmx(mf_cf, real(1.2) * Aup);
          mf_cf = fmn(mf_cf, real(5.0) * Aup);
        } else {
          mf_cf = fmn(fmx(real(0.5) + real(0.36) * libm::atan(real(1.55) * Q1), real(0.01)), real(0.6));
          mf_cf = fmx(mf_cf, real(1.8) * Aup);
          mf_cf = fmn(mf_cf, real(5.0) * Aup);
        }
        if (QCp * Aup > real(5e-5)) {  // BS:5684-5700 (water and land alike)
          O.qc_bl1d[k] = real(1.86) * (QCp * Aup) - real(2.2e-5);
        } else {
          O.qc_bl1d[k] = real(1.18) * (QCp * Aup);
        }
        O.cldfra_bl1d[k] = mf_cf;
        Q1 = fmx(-real(2.25), Q1);  // BS:5708 maxsd Q1, -2.25 (Q1 wins on a NaN)
        real Fng;
        if (Q1 >= real(1.0)) {  // BS:5713
          Fng = real(1.0);
        } else if (Q1 >= -real(1.7) && Q1 < real(1.0)) {
          Fng = libm::exp(-(real(0.4) * (Q1 - real(1.0))));  // BS:5716-5720: each product negated (xorpd)
        } else if (Q1 >= -real(2.5) && Q1 < -real(1.7)) {
          Fng = real(3.0) + libm::exp(-(real(3.8) * (Q1 + real(1.7))));
        } else {
          Fng = fmn(real(23.9) + libm::exp(-(real(1.6) * (Q1 + real(2.5)))), real(60.));
        }
        O.vt[k] = qww - (real(1.5) * Aup) * beta * bb * Fng - real(1.);  // BS:5724
        O.vq[k] = alpha + (real(1.5) * Aup) * beta * a * Fng - C.tv0;
      }
    }
  }
  (void)UPTHV;    // BS:5307: not read (momentum / scalar options)
  (void)edmf_th;  // BS:5586: read by no statement in the options ported
  if (ktop > 0) {  // BS:5732
    // BS:5733 MAXVAL(edmf_qc(1:ktop)) as gfortran expands it (dmp_mf 0xd8f6-0xd993 FP64, 0xe653-0xe6f2 FP32): a scan
    // for the first element >= -Inf (comisd: a NaN is not), none found (all NaN): MAXVAL is NaN and BS:5734 false;
    // else from that element `maxsd acc, x` with acc = -Inf, acc the source (a later NaN and an equal value keep the
    // maximum so far): the maximum of the ordered elements
    int k0 = 1;
    while (k0 <= ktop && !(O.edmf_qc[k0] >= -kInf)) ++k0;
    if (k0 <= ktop) {
      real maxqc = -kInf;
      for (int k = k0; k <= ktop; ++k) maxqc = fmx(O.edmf_qc[k], maxqc);
      if (maxqc < real(1.E-8)) maxmf = -real(1.0) * maxmf;  // BS:5734
    }
  }
  if (O.edmf_w[1] > real(4.0)) {  // BS:5740 (debugging print; edmf_w(1) <= rhoz(1)*wmax <= 0.5*rho)
    printf(" flq: %g fltv: %g\n pblh: %g\n", flq, fltv2, pblh);
  }
  *O.maxwidth = maxwidth;
  *O.maxmf = maxmf;
  *O.ztop = ztop;
  *O.ktop = ktop;
}

inline constexpr int NDOWN = 5;  // BS:5934 (DDMF_JPL's downdrafts)

// BS:5892-6269 DDMF_JPL, the EDMF downdrafts (bl_mynn_edmf_dd), as far as MPAS's result is defined. The cloud-top
// branch (cloudflg, BS:6005-6010) calls condensation_edmf (BS:6166) with QCn as its inout first guess before QCn
// is ever set: the reference executable reads a stack slot of DDMF_JPL (0x240(%rsp)) that only its caller's
// earlier calls wrote (DMP_mf's THVn when its plumes ran in that column), not a value of the model. That branch is
// a hard error here (kernel_fail). Without it no downdraft starts: DOWNA and DOWNW stay 0, so every sd_* flux is a
// sum of rho_int*0*0 = +0 (BS:6255-6266), as the zeros here. F0, Adn (BS:6025-6031, from the whole rthraten array
// bl_mynn_run passes, BM:932) and qlBase feed only the cloud-top branch. The edmf_*_dd outputs are written nowhere
// in MPAS (module_bl_mynn.F:536-596 passes no edmf_a_dd .. edmf_qc_dd; BM:1214-1226) and are left out.
CPPMPAS_HD inline void ddmf_jpl(int kte, const real* qc, const real* cldfra_bl1d, int kpbl, real* sd_aw,
                                real* sd_awthl, real* sd_awqt, real* sd_awqv, real* sd_awqc, real* sd_awu,
                                real* sd_awv, real* sd_awqke) {
  const int kts = 1;
  for (int k = kts; k <= kte + 1; ++k) {  // BS:5978-5995
    sd_aw[k] = real(0.);
    sd_awthl[k] = real(0.);
    sd_awqt[k] = real(0.);
    sd_awqv[k] = real(0.);
    sd_awqc[k] = real(0.);
    sd_awu[k] = real(0.);
    sd_awv[k] = real(0.);
    sd_awqke[k] = real(0.);
  }
  bool cloudflg = false;  // BS:5996
  for (int k = (3 > kpbl - 2 ? 3 : kpbl - 2); k <= kpbl + 3; ++k)  // BS:6005
    if (qc[k] > real(1.e-6) && cldfra_bl1d[k] > real(0.5)) cloudflg = true;
  if (cloudflg)  // BS:6034
    kernel_fail(
        "ddmf_jpl: a stratocumulus top with config_mynn_edmf_dd = 1 (MPAS's DDMF_JPL starts condensation_edmf from "
        "QCn before QCn is set, BS:6166: an uninitialized value)");
}

// BS:6446-6560 topdown_cloudrad (bl_mynn_topdown): TKEprodTD, the only output bl_mynn_run uses (BM:862-875;
// KHtopdown and maxKHtopdown are discarded). Scalar exp (BS:6503, 6505); we (BS:6533) and the second dthvx are not
// used (no call for wm3**twothirds in the object).
CPPMPAS_HD inline void topdown_cloudrad(const Const& C, int kte, const real* dz1, const real* zw, real fltv,
                                        real xland, int kpbl, real PBLH, const real* sqc, const real* sqi,
                                        const real* sqw, const real* thl, const real* th1, const real* ex1,
                                        const real* p1, const real* rho1, const real* thetav,
                                        const real* cldfra_bl1D, const real* rthraten, real* TKEprodTD) {
  const int kts = 1;
  const real zfmin = real(0.01);  // BS:6469 (phifac feeds only KHtopdown)
  bool cloudflg = false;  // BS:6475
  real minrad = real(100.);
  int kminrad = kpbl;
  real zminrad = PBLH;
  for (int k = kts; k <= kte; ++k) TKEprodTD[k] = real(0.0);  // BS:6480
  // BS:6484-6550 read sqc, sqi, cldfra_bl1D, rthraten, dz1 at up to kpbl + 3 (and write TKEprodTD there), and in the
  // cloud branch thl / th1 / sqw / p1 at up to kpbl + 4: past kte when the PBL top is that high (get_pblh allows
  // kte - 2), which MPAS's kts:kte arrays leave undefined. Refused (as get_pblh's own bounds are)
  if (kpbl + 3 > kte) kernel_fail("bl_mynn: topdown_cloudrad reads past kte (kpbl + 3 > kte; undefined in MPAS)");
  for (int kk = (1 > kpbl - 2 ? 1 : kpbl - 2); kk <= kpbl + 3; ++kk) {  // BS:6484
    if (sqc[kk] > real(1.e-6) || sqi[kk] > real(1.e-6) || cldfra_bl1D[kk] > real(0.5)) cloudflg = true;
    if (rthraten[kk] < minrad) {
      minrad = rthraten[kk];
      kminrad = kk;
      zminrad = zw[kk] + real(0.5) * dz1[kk];
    }
  }
  if ((kminrad > kpbl ? kminrad : kpbl) < 2) cloudflg = false;  // BS:6496
  if (cloudflg) {
    if (kpbl + 4 > kte) kernel_fail("bl_mynn: topdown_cloudrad reads past kte (kpbl + 4 > kte; undefined in MPAS)");
    const real zl1 = dz1[kts];  // BS:6498
    const int k = (kpbl - 1 > kminrad - 1 ? kpbl - 1 : kminrad - 1);
    const real templ = thl[k] * ex1[k];
    real rvls = real(100.) * real(6.112) * libm::exp(real(17.67) * (templ - real(273.16)) / (templ - real(29.65))) * (C.ep_2 / p1[k + 1]);
    const real temps = templ + (sqw[k] - rvls) / (C.cp / C.xlv + C.ep_2 * C.xlv * rvls / (C.r_d * (templ * templ)));
    rvls = real(100.) * real(6.112) * libm::exp(real(17.67) * (temps - real(273.15)) / (temps - real(29.65))) * (C.ep_2 / p1[k + 1]);
    const real rcldb = fmx(sqw[k] - rvls, real(0.));
    real dthvx = (thl[k + 2] + th1[k + 2] * C.p608 * sqw[k + 2]) - (thl[k] + th1[k] * C.p608 * sqw[k]);
    dthvx = fmx(dthvx, real(0.1));
    const real tmp1 = C.xlvcp * rcldb / (ex1[k] * dthvx);
    const real ent_eff = real(0.2) + real(0.2) * real(8.) * tmp1;
    real radsum = real(0.);  // BS:6516
    for (int kk = (1 > kpbl - 3 ? 1 : kpbl - 3); kk <= kpbl + 3; ++kk) {
      real radflux = rthraten[kk] * ex1[kk];
      radflux = radflux * C.cp / C.grav * (p1[kk] - p1[kk + 1]);
      if (radflux < real(0.0)) radsum = fabs_(radflux) + radsum;
    }
    real bfx0;
    if ((xland - real(1.5)) >= 0) {  // BS:6523 water
      radsum = fmn(radsum, real(90.0));
      bfx0 = fmx(radsum / rho1[k] / C.cp, real(0.));
    } else {  // land
      radsum = fmn(real(0.25) * radsum, real(30.0));
      bfx0 = fmx(radsum / rho1[k] / C.cp - fmx(fltv, real(0.0)), real(0.));
    }
    const real wm3 = C.grav / thetav[k] * bfx0 * fmn(real(1500.), PBLH);  // BS:6534 minsd pblh, 1500. (pblh wins on a NaN)
    for (int kk = kts; kk <= kpbl + 3; ++kk) {  // BS:6539
      const real zfac = fmn(fmx((real(1.) - (zw[kk + 1] - zl1) / (zminrad - zl1)), zfmin), real(1.));
      const real omz = real(1.) - zfac;
      const real zfacent = real(10.) * fmx((zminrad - zw[kk + 1]) / zminrad, real(0.0)) * (omz * omz * omz);
      // BS:6546-6548 wscalek2 and KHtopdown (libmvec pow pairs) feed only KHtopdown, which bl_mynn_run discards
      TKEprodTD[kk] = real(2.) * ent_eff * wm3 / fmx(PBLH, real(100.)) * zfacent;  // BS:6550
      TKEprodTD[kk] = fmx(TKEprodTD[kk], real(0.0));
    }
  }
}

// BS:6273-6344
CPPMPAS_HD inline void scale_aware(real dx, real PBL1, real& Psig_bl, real& Psig_shcu) {
  Psig_bl = real(1.0);
  Psig_shcu = real(1.0);
  real dxdh = fmx(real(2.5) * dx, real(10.)) / fmn(PBL1, real(3000.));  // BS:6290
  real pw = libm::pow(dxdh, real(0.667));  // one pow for the two dxdh**0.667 of BS:6298
  Psig_bl = ((dxdh * dxdh) + real(0.106) * pw) / ((dxdh * dxdh) + real(0.066) * pw + real(0.071));
  // BS:6301 MIN(PBL1+500.,3500.) is `movss 3500.,%xmm1; minss %xmm4,%xmm1` (minsd in FP64): 3500. is the destination,
  // so PBL1+500. wins on a NaN, where BS:6290's MIN(PBL1,3000.) (minsd .LC(3000.),%xmm1) returns 3000.
  dxdh = fmx(real(2.5) * dx, real(10.)) / fmn(real(3500.), PBL1 + real(500.));
  pw = libm::pow(dxdh, real(0.667));
  Psig_shcu = ((dxdh * dxdh) + real(0.145) * pw) / ((dxdh * dxdh) + real(0.172) * pw + real(0.170));  // BS:6328
  if (CPPMPAS_GT32(Psig_bl, real(1.0))) Psig_bl = real(1.0);
  if (CPPMPAS_LT32(Psig_bl, real(0.0))) Psig_bl = real(0.0);
  if (CPPMPAS_GT32(Psig_shcu, real(1.0))) Psig_shcu = real(1.0);
  if (CPPMPAS_LT32(Psig_shcu, real(0.0))) Psig_shcu = real(0.0);
}

// BS:6346-6395
CPPMPAS_HD inline real phim(real zet) {
  const real am_st = real(6.1), bm_st = real(2.5), rbm_st = real(1.) / bm_st, am_unst = real(10.);
  real phi_m;
  if (zet >= real(0.0)) {
    const real dummy_0 = 1 + libm::pow(zet, bm_st);
    const real dummy_1 = zet + libm::pow(dummy_0, rbm_st);
    const real dummy_11 = 1 + libm::pow(dummy_0, rbm_st - 1) * libm::pow(zet, bm_st - 1);
    const real dummy_2 = (-am_st / dummy_1) * dummy_11;
    phi_m = 1 - zet * dummy_2;
  } else {
    real dummy_0 = libm::pow(real(1.0) - cphm_unst * zet, real(0.25));
    phi_m = real(1.) / dummy_0;
    const real dummy_psi = real(2.) * libm::log(real(0.5) * (real(1.) + dummy_0)) + libm::log(real(0.5) * (real(1.) + dummy_0 * dummy_0)) -
                           real(2.) * libm::atan(dummy_0) + real(1.570796);
    dummy_0 = (real(1.) - am_unst * zet);  // BS:6373
    real dummy_1 = libm::pow(dummy_0, real(0.333333));
    // BS:6375 -0.33333*am_unst*dummy_0**(-0.6666667) is -(0.33333*am_unst*pow): the product, then xorpd (a NaN's sign flips)
    real dummy_11 = -(real(0.33333) * am_unst * libm::pow(dummy_0, -real(0.6666667)));
    real dummy_2 = real(0.33333) * (dummy_1 * dummy_1 + dummy_1 + real(1.));
    real dummy_22 = mul_dst(real(0.3333) * dummy_11, real(2.) * dummy_1 + real(1.));
    const real dummy_3 = real(0.57735) * (real(2.) * dummy_1 + real(1.));
    const real dummy_33 = real(1.1547) * dummy_11;
    const real dummy_4 = real(1.5) * libm::log(dummy_2) - real(1.73205) * libm::atan(dummy_3) + real(1.813799364);
    // A NaN zet: MPAS's result is the NaN of dummy_11's negation (BS:6375), through dummy_22 = (0.3333*dummy_11)*(..),
    // dummy_44 = dummy_22*(1.5/dummy_2) - .., dummy_2 = (dummy_44*dummy_0 + (..))*dummy_1 and (dummy_2 + dummy_22)*zet:
    // the first operand of each is the destination of mulsd / addsd in the object (0x3f90-0x4142), whose NaN wins
    // (mul_dst, add_dst). The finite values are the Fortran's: these only commute products and sums.
    const real dummy_44 = mul_dst(dummy_22, real(1.5) / dummy_2) - real(1.73205) * dummy_33 / (real(1.) + dummy_3 * dummy_3);
    dummy_0 = zet * zet;  // BS:6383
    dummy_1 = real(1.) / (real(1.) + dummy_0);
    dummy_11 = real(2.) * zet;
    dummy_2 = mul_dst(add_dst(mul_dst(dummy_44, dummy_0), (1 - phi_m) / zet + dummy_4 * dummy_11), dummy_1);
    dummy_22 = -dummy_11 * (dummy_psi + dummy_0 * dummy_4) * (dummy_1 * dummy_1);
    phi_m = real(1.) - mul_dst(add_dst(dummy_2, dummy_22), zet);
  }
  return phi_m;
}

// BS:6398-6444
CPPMPAS_HD inline real phih(real zet) {
  const real ah_st = real(5.3), bh_st = real(1.1), rbh_st = real(1.) / bh_st, ah_unst = real(34.);
  real ph;
  if (zet >= real(0.0)) {
    const real dummy_0 = 1 + libm::pow(zet, bh_st);
    const real dummy_1 = zet + libm::pow(dummy_0, rbh_st);
    const real dummy_11 = 1 + libm::pow(dummy_0, rbh_st - 1) * libm::pow(zet, bh_st - 1);
    const real dummy_2 = (-ah_st / dummy_1) * dummy_11;
    ph = 1 - zet * dummy_2;
  } else {
    real dummy_0 = libm::pow(real(1.0) - cphh_unst * zet, real(0.5));  // pow, not sqrt (object)
    const real phh = real(1.) / dummy_0;
    const real dummy_psi = real(2.) * libm::log(real(0.5) * (real(1.) + dummy_0));
    dummy_0 = (real(1.) - ah_unst * zet);  // BS:6425
    real dummy_1 = libm::pow(dummy_0, real(0.333333));
    real dummy_11 = -(real(0.33333) * ah_unst * libm::pow(dummy_0, -real(0.6666667)));  // BS:6427, as BS:6375
    real dummy_2 = real(0.33333) * (dummy_1 * dummy_1 + dummy_1 + real(1.));
    real dummy_22 = mul_dst(real(0.3333) * dummy_11, real(2.) * dummy_1 + real(1.));
    const real dummy_3 = real(0.57735) * (real(2.) * dummy_1 + real(1.));
    const real dummy_33 = real(1.1547) * dummy_11;
    const real dummy_4 = real(1.5) * libm::log(dummy_2) - real(1.73205) * libm::atan(dummy_3) + real(1.813799364);
    const real dummy_44 = mul_dst(dummy_22, real(1.5) / dummy_2) - real(1.73205) * dummy_33 / (real(1.) + dummy_3 * dummy_3);  // as phim
    dummy_0 = zet * zet;  // BS:6435
    dummy_1 = real(1.) / (real(1.) + dummy_0);
    dummy_11 = real(2.) * zet;
    dummy_2 = mul_dst(add_dst(mul_dst(dummy_44, dummy_0), (1 - phh) / zet + dummy_4 * dummy_11), dummy_1);
    dummy_22 = -dummy_11 * (dummy_psi + dummy_0 * dummy_4) * (dummy_1 * dummy_1);
    ph = real(1.) - mul_dst(add_dst(dummy_2, dummy_22), zet);
  }
  return ph;
}

// a (ims:ime, kms:kme) array of mpas_atmphys_vars at column i, level k (1-based), or an (ims:ime) one at i
struct V3 {
  real* p = nullptr;
  int ldi = 0;
  CPPMPAS_HD real& operator()(int i, int k) const { return p[static_cast<long>(k - 1) * ldi + (i - 1)]; }
};
struct V2 {
  real* p = nullptr;
  CPPMPAS_HD real& operator()(int i) const { return p[i - 1]; }
};
struct V2i {
  int* p = nullptr;
  CPPMPAS_HD int& operator()(int i) const { return p[i - 1]; }
};

// physics_wrf/module_bl_mynn.F mynn_bl_driver (MB:19-746) for one column i (j = 1): the copies into the its:ite
// arrays, bl_mynn_pre_run (physics_wrf/bl_mynn_pre.F:63-144, BP), bl_mynn_run (BM) and bl_mynn_post_run
// (physics_wrf/bl_mynn_post.F:63-155, BO), and the copies back, with the arguments mpas_atmphys_driver_pbl.F:904-971
// passes (nbca, qoz, rnbcablten and rqozblten absent; every other optional argument present).
struct BlMynnKernel {
  Const C{};
  Options o{};
  int kte = 0;
  real delt = 0;
  int initflag = 0;
  bool do_restart = false;
  bool f_qc = false, f_qi = false, f_qs = false, f_qoz = false, f_nc = false, f_ni = false, f_nifa = false,
       f_nwfa = false, f_nbca = false;
  V2 dx, xland, ps, ts, qsfc, ust, ch, hfx, qfx, rmol, wspd, uoce, voce, znt;
  V3 dz, u, v, w, th, tt, p, exner, rho, qv, qc, qi, qs, nc, ni, nifa, nwfa, rthraten;
  V2 pblh, maxwidth, maxmf, ztop_plume;
  V2i kpbl, ktop_plume;
  V3 cldfra_bl, qc_bl, qi_bl, el_pbl, qke, qke_adv, cov, qsq, tsq, sh3d, sm3d;
  V3 rublten, rvblten, rthblten, rqvblten, rqcblten, rqiblten, rqsblten, rncblten, rniblten, rnifablten, rnwfablten;
  V3 edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, sub_thl, sub_sqv, det_thl, det_sqv;
  V3 exch_h, exch_m, dqke, qwt, qshear, qbuoy, qdiss;

  // column i; its level arrays in work on the GPU (core/column_work.hpp)
  CPPMPAS_HD void operator()(int i, const ColumnWork& work) const {
    CPPMPAS_COLUMN_SLOTS(work, i)
    const int kts = 1;
    const Const& c = C;
    // ---- MB:324-458: the its:ite copies, cloud species and number concentrations (nbca, qoz absent: 0) ----
    CPPMPAS_COLUMN_ARRAY(real, qv_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, qc_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, qi_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, qs_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, nc_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, ni_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, nifa_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, nwfa_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, nbca_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, qoz_hv, KM)
    for (int k = kts; k <= kte; ++k) {
      qv_hv[k] = qv(i, k);
      qc_hv[k] = real(0.);
      qi_hv[k] = real(0.);
      qs_hv[k] = real(0.);
      qoz_hv[k] = real(0.);
      nc_hv[k] = real(0.);
      ni_hv[k] = real(0.);
      nifa_hv[k] = real(0.);
      nwfa_hv[k] = real(0.);
      nbca_hv[k] = real(0.);
    }
    for (int k = kts; k <= kte; ++k) {  // MB:397-453
      if (f_qc) qc_hv[k] = qc(i, k);
      if (f_qi) qi_hv[k] = qi(i, k);
      if (f_qs) qs_hv[k] = qs(i, k);
      if (f_nc) nc_hv[k] = nc(i, k);
      if (f_ni) ni_hv[k] = ni(i, k);
      if (f_nifa) nifa_hv[k] = nifa(i, k);
      if (f_nwfa) nwfa_hv[k] = nwfa(i, k);
    }
    // ---- BP:96-141 bl_mynn_pre_run ----
    CPPMPAS_COLUMN_ARRAY(real, sqv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sqc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sqi1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sqs1, KM)
    for (int k = kts; k <= kte; ++k) {
      sqc1[k] = real(0.);
      sqi1[k] = real(0.);
      sqs1[k] = real(0.);  // intent(out), not set without f_qs (f_qs is required)
    }
    for (int k = kts; k <= kte; ++k) sqv1[k] = qv_hv[k] / (real(1.) + qv_hv[k]);
    if (f_qc)
      for (int k = kts; k <= kte; ++k) sqc1[k] = qc_hv[k] / (real(1.) + qv_hv[k]);
    if (f_qi)
      for (int k = kts; k <= kte; ++k) sqi1[k] = qi_hv[k] / (real(1.) + qv_hv[k]);
    if (f_qs)  // BP:135: qs/(1.+qs), as MPAS (not qs/(1.+qv))
      for (int k = kts; k <= kte; ++k) sqs1[k] = qs_hv[k] / (real(1.) + qs_hv[k]);

    // ---- BM:446-1236 bl_mynn_run for column i ----
    CPPMPAS_COLUMN_ARRAY(real, dqke_c, KM)
    for (int k = kts; k <= kte; ++k) dqke_c[k] = qke(i, k);  // BM:450 (present(dqke))
    const real dx1 = dx(i), xland1 = xland(i), ps1 = ps(i), ts1 = ts(i), ust1 = ust(i), hfx1 = hfx(i),
               qfx1 = qfx(i), wspd1 = wspd(i), uoce1 = uoce(i), voce1 = voce(i);
    real rmol1 = rmol(i);
    (void)qsfc;
    (void)ch;
    (void)znt;
    CPPMPAS_COLUMN_ARRAY(real, dz1, KM)
    CPPMPAS_COLUMN_ARRAY(real, u1, KM)
    CPPMPAS_COLUMN_ARRAY(real, v1, KM)
    CPPMPAS_COLUMN_ARRAY(real, w1, KM)
    CPPMPAS_COLUMN_ARRAY(real, th1, KM)
    CPPMPAS_COLUMN_ARRAY(real, tk1, KM)
    CPPMPAS_COLUMN_ARRAY(real, p1, KM)
    CPPMPAS_COLUMN_ARRAY(real, ex1, KM)
    CPPMPAS_COLUMN_ARRAY(real, rho1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sh1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sm1, KM)
    CPPMPAS_COLUMN_ARRAY(real, rthraten1, KM)
    CPPMPAS_COLUMN_ARRAY(real, rstoch_col, KM)
    CPPMPAS_COLUMN_ARRAY(real, kzero, KM)
    for (int k = kts; k <= kte; ++k) {  // BM:489-513
      dz1[k] = dz(i, k);
      u1[k] = u(i, k);
      v1[k] = v(i, k);
      w1[k] = w(i, k);
      th1[k] = th(i, k);
      tk1[k] = tt(i, k);
      p1[k] = p(i, k);
      ex1[k] = exner(i, k);
      rho1[k] = rho(i, k);
      rthraten1[k] = rthraten(i, k);
      kzero[k] = real(0.);
    }
    w1[kte + 1] = w(i, kte + 1);  // BM:514-516
    for (int k = kts; k <= kte; ++k) rstoch_col[k] = real(0.);  // BM:519-523 (spp_pbl /= 1)
    int kpbl1 = kpbl(i);  // BM:526
    real pblh1 = pblh(i);
    CPPMPAS_COLUMN_ARRAY(real, cldfra_bl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qc_bl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qi_bl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, el_pbl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qke1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qke_adv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, cov1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qsq1, KM)
    CPPMPAS_COLUMN_ARRAY(real, tsq1, KM)
    for (int k = kts; k <= kte; ++k) {  // BM:529-544
      cldfra_bl1[k] = cldfra_bl(i, k);
      qc_bl1[k] = qc_bl(i, k);
      qi_bl1[k] = qi_bl(i, k);
      el_pbl1[k] = el_pbl(i, k);
      qke1[k] = qke(i, k);
      qke_adv1[k] = qke_adv(i, k);
      cov1[k] = cov(i, k);
      qsq1[k] = qsq(i, k);
      tsq1[k] = tsq(i, k);
      sh1[k] = sh3d(i, k);
      sm1[k] = sm3d(i, k);
    }
    int ktop_plume1 = 0;  // BM:547-551
    real maxwidth1 = real(0.), maxmf1 = real(0.), ztop_plume1 = real(0.);
    CPPMPAS_COLUMN_ARRAY(real, du1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dth1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqi1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqs1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqnc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqni1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqnifa1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqnwfa1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqnbca1, KM)
    CPPMPAS_COLUMN_ARRAY(real, dqozone1, KM)
    CPPMPAS_COLUMN_ARRAY(real, edmf_a1, KM)
    CPPMPAS_COLUMN_ARRAY(real, edmf_w1, KM)
    CPPMPAS_COLUMN_ARRAY(real, edmf_qt1, KM)
    CPPMPAS_COLUMN_ARRAY(real, edmf_thl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, edmf_ent1, KM)
    CPPMPAS_COLUMN_ARRAY(real, edmf_qc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sub_thl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sub_sqv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, det_thl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, det_sqv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, exch_h1, KM)
    CPPMPAS_COLUMN_ARRAY(real, exch_m1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sub_u, KM)
    CPPMPAS_COLUMN_ARRAY(real, sub_v, KM)
    CPPMPAS_COLUMN_ARRAY(real, det_sqc, KM)
    CPPMPAS_COLUMN_ARRAY(real, det_u, KM)
    CPPMPAS_COLUMN_ARRAY(real, det_v, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_aw1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awthl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqt1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awu1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqke1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqnc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqni1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqnwfa1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqnifa1, KM)
    CPPMPAS_COLUMN_ARRAY(real, s_awqnbca1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_aw1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awthl1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awqt1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awqv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awqc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awu1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, sd_awqke1, KM)  // ddmf_jpl's (not read: BM:919-932)
    CPPMPAS_COLUMN_ARRAY(real, qwt1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qshear1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qbuoy1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qdiss1, KM)
    for (int k = kts; k <= kte; ++k) {  // BM:553-609
      qwt1[k] = real(0.);
      qshear1[k] = real(0.);
      qbuoy1[k] = real(0.);
      qdiss1[k] = real(0.);
      du1[k] = real(0.);
      dv1[k] = real(0.);
      dth1[k] = real(0.);
      dqv1[k] = real(0.);
      dqc1[k] = real(0.);
      dqi1[k] = real(0.);
      dqs1[k] = real(0.);
      dqnc1[k] = real(0.);
      dqni1[k] = real(0.);
      dqnifa1[k] = real(0.);
      dqnwfa1[k] = real(0.);
      dqnbca1[k] = real(0.);
      dqozone1[k] = real(0.);
      edmf_a1[k] = real(0.);
      edmf_w1[k] = real(0.);
      edmf_qc1[k] = real(0.);
      edmf_ent1[k] = real(0.);
      edmf_qt1[k] = real(0.);
      edmf_thl1[k] = real(0.);
      sub_thl1[k] = real(0.);
      sub_sqv1[k] = real(0.);
      det_thl1[k] = real(0.);
      det_sqv1[k] = real(0.);
      exch_h1[k] = real(0.);
      exch_m1[k] = real(0.);
      sub_u[k] = real(0.);
      sub_v[k] = real(0.);
      det_sqc[k] = real(0.);
      det_u[k] = real(0.);
      det_v[k] = real(0.);
    }
    for (int k = kts; k <= kte + 1; ++k) {  // BM:610-633
      s_aw1[k] = real(0.);
      s_awthl1[k] = real(0.);
      s_awqt1[k] = real(0.);
      s_awqv1[k] = real(0.);
      s_awqc1[k] = real(0.);
      s_awu1[k] = real(0.);
      s_awv1[k] = real(0.);
      s_awqke1[k] = real(0.);
      s_awqnc1[k] = real(0.);
      s_awqni1[k] = real(0.);
      s_awqnwfa1[k] = real(0.);
      s_awqnifa1[k] = real(0.);
      s_awqnbca1[k] = real(0.);
      sd_aw1[k] = real(0.);
      sd_awthl1[k] = real(0.);
      sd_awqt1[k] = real(0.);
      sd_awqv1[k] = real(0.);
      sd_awqc1[k] = real(0.);
      sd_awu1[k] = real(0.);
      sd_awv1[k] = real(0.);
    }
    CPPMPAS_COLUMN_ARRAY(real, qv1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qc1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qi1, KM)
    CPPMPAS_COLUMN_ARRAY(real, qs1, KM)
    for (int k = kts; k <= kte; ++k) {  // BM:640
      qv1[k] = sqv1[k] / (real(1.) - sqv1[k]);
      qc1[k] = sqc1[k] / (real(1.) - sqv1[k]);
      qi1[k] = sqi1[k] / (real(1.) - sqv1[k]);
      qs1[k] = sqs1[k] / (real(1.) - sqv1[k]);
    }
    (void)qs1;
    CPPMPAS_COLUMN_ARRAY(real, zw, KM)
    zw[kts] = real(0.);  // BM:647
    for (int k = kts + 1; k <= kte + 1; ++k) zw[k] = zw[k - 1] + dz1[k - 1];
    CPPMPAS_COLUMN_ARRAY(real, sqw, KM)
    CPPMPAS_COLUMN_ARRAY(real, thl, KM)
    CPPMPAS_COLUMN_ARRAY(real, thetav, KM)
    for (int k = kts; k <= kte; ++k) {  // BM:688
      sqw[k] = sqv1[k] + sqc1[k] + sqi1[k];
      thl[k] = th1[k] - c.xlvcp / ex1[k] * sqc1[k] - c.xlscp / ex1[k] * (sqi1[k]);
      thetav[k] = th1[k] * (real(1.) + real(0.608) * sqv1[k]);
    }
    real psig_bl, psig_shcu;
    const bool scaleaware = o.scaleaware == 1;
    if (initflag > 0 && !do_restart) {  // BM:703
      const bool cycling = o.do_DAcycling;
      bool initialize_qke;
      if ((do_restart || cycling)) {
        initialize_qke = qke1[kts] < real(0.0002);
      } else {
        initialize_qke = true;
      }
      if (!do_restart || !cycling) {  // BM:716
        for (int k = kts; k <= kte; ++k) {
          sh1[k] = real(0.);
          sm1[k] = real(0.);
          el_pbl1[k] = real(0.);
          tsq1[k] = real(0.);
          qsq1[k] = real(0.);
          cov1[k] = real(0.);
          cldfra_bl1[k] = real(0.);
          qc_bl1[k] = real(0.);
          qi_bl1[k] = real(0.);
          qke1[k] = real(0.);
        }
      }
      if (initialize_qke)  // BM:736
        for (int k = kts; k <= kte; ++k)
          qke1[k] = real(5.) * ust1 * fmx((ust1 * real(700.) - zw[k]) / (fmx(ust1, real(0.01)) * real(700.)), real(0.01));
      get_pblh(kte, pblh1, thetav, qke1, zw, dz1, xland1, kpbl1);  // BM:743
      if (scaleaware) {
        scale_aware(dx1, pblh1, psig_bl, psig_shcu);
      } else {
        psig_bl = real(1.);
        psig_shcu = real(1.);
      }
      mym_initialize(c, kte, xland1, dz1, dx1, zw, u1, v1, thl, sqv1, pblh1, th1, thetav, sh1, sm1, ust1, rmol1,
                     el_pbl1, qke1, tsq1, qsq1, cov1, psig_bl, cldfra_bl1, o.mixlength, edmf_w1, edmf_a1,
                     initialize_qke, cppmpas_cw_);
    }
    if (o.tkeadvect)  // BM:766: qke_adv is never written (BM:1141 copies qke_adv1 back), so this is its initial value
      for (int k = kts; k <= kte; ++k) qke1[k] = qke_adv1[k];
    // BM:772 dqke1 = qke1 (tkebudget) is not used; BM:779 icloud_bl > 0 is refused
    get_pblh(kte, pblh1, thetav, qke1, zw, dz1, xland1, kpbl1);  // BM:792
    if (scaleaware) {
      scale_aware(dx1, pblh1, psig_bl, psig_shcu);
    } else {
      psig_bl = real(1.);
      psig_shcu = real(1.);
    }
    const real cpm = c.cp * (real(1.) + real(0.84) * qv1[kts]);  // BM:803 (exnerg is not used)
    const real flqv = qfx1 / rho1[kts];  // BM:813
    const real flqc = real(0.0);
    const real th_sfc = ts1 / ex1[kts];
    const real flq = flqv + flqc;  // BM:818
    const real flt = hfx1 / (rho1[kts] * cpm) - c.xlvcp * flqc / ex1[kts];
    const real fltv = flt + flqv * c.p608 * th_sfc;
    // BM:817 -karman*gtr*fltv/max(..) is -(karman*gtr*fltv/max(..)): the quotient, then xorpd (a NaN's sign flips)
    rmol1 = -(c.karman * c.gtr * fltv / fmx(ust1 * ust1 * ust1, real(1.0e-6)));  // BM:823
    real zet = real(0.5) * dz1[kts] * rmol1;
    zet = fmx(zet, -real(20.));
    zet = fmn(zet, real(20.));
    real phi_m, pmz, phh;
    if (o.stfunc == 0) {  // BM:823 Kansas-type stability functions
      if (zet >= real(0.0)) {
        pmz = real(1.0) + (cphm_st - real(1.0)) * zet;
        phh = real(1.0) + cphh_st * zet;
      } else {
        pmz = real(1.0) / libm::pow(real(1.0) - cphm_unst * zet, real(0.25)) - zet;  // BM:829 pow
        phh = real(1.0) / msqrt(real(1.0) - cphh_unst * zet);
      }
      phi_m = pmz + zet;
    } else {  // BM:835 Puhales (2020)
      phi_m = phim(zet);
      pmz = phi_m - zet;
      phh = phih(zet);
    }
    CPPMPAS_COLUMN_ARRAY(real, vt, KM)
    CPPMPAS_COLUMN_ARRAY(real, vq, KM)
    CPPMPAS_COLUMN_ARRAY(real, sgm, KM)
    for (int k = kts; k <= kte; ++k) {  // BM:849
      vt[k] = real(0.);
      vq[k] = real(0.);
      sgm[k] = real(0.);
    }
    mym_condensation(c, kte, dx1, dz1, zw, xland1, thl, sqw, sqv1, sqc1, sqi1, sqs1, p1, ex1, tsq1, qsq1, cov1, sh1,
                     el_pbl1, qc_bl1, qi_bl1, cldfra_bl1, pblh1, hfx1, vt, vq, th1, sgm, rmol1, o.spp_pbl,
                     rstoch_col, o.cloudpdf, cppmpas_cw_);  // BM:855
    CPPMPAS_COLUMN_ARRAY(real, tkeprodtd, KM)
    if (o.topdown == 1) {  // BM:862
      topdown_cloudrad(c, kte, dz1, zw, fltv, xland1, kpbl1, pblh1, sqc1, sqi1, sqw, thl, th1, ex1, p1, rho1, thetav,
                       cldfra_bl1, rthraten1, tkeprodtd);
    } else {
      for (int k = kts; k <= kte; ++k) tkeprodtd[k] = real(0.);  // BM:868-874
    }
    if (o.edmf == 1) {  // BM:878 dmp_mf
      MfIn mi{zw, dz1, p1, rho1, u1, v1, w1, th1, thl, thetav, tk1, sqw, sqv1, sqc1, qke1, nc_hv, ni_hv, nwfa_hv,
              nifa_hv, nbca_hv, ex1, delt, ust1, flt, fltv, flq, flqv, pblh1, dx1, xland1, th_sfc, psig_shcu, kpbl1,
              o.mixscalars == 1, rstoch_col, o.edmf_mom == 1, o.edmf_tke == 1};
      MfOut mo{vt, vq, sgm, edmf_a1, edmf_w1, edmf_qt1, edmf_thl1, edmf_ent1, edmf_qc1, s_aw1, s_awthl1, s_awqt1,
               s_awqv1, s_awqc1, s_awu1, s_awv1, s_awqke1, s_awqnc1, s_awqni1, s_awqnwfa1, s_awqnifa1, s_awqnbca1,
               sub_thl1, sub_sqv1, sub_u, sub_v, det_thl1, det_sqv1, det_sqc, det_u, det_v, qc_bl1, cldfra_bl1,
               &maxwidth1, &maxmf1, &ztop_plume1, &ktop_plume1};
      dmp_mf(c, kte, mi, mo, cppmpas_cw_);
      if (o.edmf_dd == 1)  // BM:919
        ddmf_jpl(kte, sqc1, cldfra_bl1, kpbl1, sd_aw1, sd_awthl1, sd_awqt1, sd_awqv1, sd_awqc1, sd_awu1, sd_awv1,
                 sd_awqke1);
    }
    const real delt2 = delt;  // BM:937
    CPPMPAS_COLUMN_ARRAY(real, dfm, KM)
    CPPMPAS_COLUMN_ARRAY(real, dfh, KM)
    CPPMPAS_COLUMN_ARRAY(real, dfq, KM)
    CPPMPAS_COLUMN_ARRAY(real, tcd, KM)
    CPPMPAS_COLUMN_ARRAY(real, qcd, KM)
    CPPMPAS_COLUMN_ARRAY(real, pdk, KM)
    CPPMPAS_COLUMN_ARRAY(real, pdt, KM)
    CPPMPAS_COLUMN_ARRAY(real, pdq, KM)
    CPPMPAS_COLUMN_ARRAY(real, pdc, KM)
    mym_turbulence(c, kte, xland1, o.closure, dz1, dx1, zw, u1, v1, thl, thetav, sqc1, sqw, qke1, tsq1, qsq1, cov1, vt,
                   vq, rmol1, flt, fltv, flq, pblh1, th1, sh1, sm1, el_pbl1, dfm, dfh, dfq, tcd, qcd, pdk, pdt, pdq,
                   pdc, psig_bl, psig_shcu, cldfra_bl1, edmf_w1, edmf_a1, tkeprodtd, o.mixlength, o.tkebudget == 1,
                   qshear1, qbuoy1, cppmpas_cw_);  // BM:939
    mym_predict(c, kte, o.closure, delt2, dz1, ust1, flt, flq, pmz, phh, el_pbl1, dfq, rho1, pdk, pdt, pdq, pdc,
                qke1, tsq1, qsq1, cov1, s_aw1, s_awqke1, o.edmf_tke == 1, qwt1, qdiss1, o.tkebudget == 1,
                cppmpas_cw_);  // BM:963
    CPPMPAS_COLUMN_ARRAY(real, diss_heat, KM)
    if (o.dheat_opt == 1) {  // BM:972: the loop k = kts..kte-1 runs in libmvec lanes (libm::mvec_lane: pairs in the
      // double build; MPAS single: _ZGVbN4vv_powf / _ZGVbN4v_expf for k - kts < 4*(n/4), vectorised for n >= 4 only,
      // the rest scalar: __bl_mynn_MOD_bl_mynn_run 0x2d3d4c-0x2d4144)
      const int n = kte - 1;
      for (int k = kts; k <= kte - 1; ++k) {
        const bool ln = libm::mvec_lane(k - kts, n);
        const real q15 = ln ? libm::mvec_pow(qke1[k], real(1.5)) : libm::pow(qke1[k], real(1.5));
        diss_heat[k] = fmn(fmx(real(1.0) * (q15) / (b1 * fmx(real(0.5) * (el_pbl1[k] + el_pbl1[k + 1]), real(1.))) / c.cp, real(0.0)), real(0.002));
        // BM:978 exp(-10000./MAX(p1(k),1.)): in the lanes maxpd / maxps with 1. the source (1. wins on a NaN) and a
        // folded -10000. (divpd); the scalar iterations `maxsd (mem),%xmm1` on %xmm1 = 1. (p1(k) wins), then
        // -(10000./..): divsd and xorpd (a NaN's sign flips)
        const real ea = ln ? -real(10000.) / fmx(p1[k], real(1.)) : -(real(10000.) / fmx(real(1.), p1[k]));
        diss_heat[k] = diss_heat[k] * (ln ? libm::mvec_exp(ea) : libm::exp(ea));
      }
      diss_heat[kte] = real(0.);
    } else {
      for (int k = kts; k <= kte; ++k) diss_heat[k] = real(0.);
    }
    {  // BM:986 mynn_tendencies (kzero replaces qs and sqs)
      TendIn ti{dz1, rho1, u1, v1, th1, tk1, qv1, qc1, qi1, kzero, nc_hv, ni_hv, p1, ex1, sqv1, sqc1, sqi1, kzero,
                nwfa_hv, nifa_hv, nbca_hv, qoz_hv, tcd, qcd, dfm, dfh, diss_heat, s_aw1, s_awthl1, s_awqt1, s_awqv1,
                s_awqc1, s_awu1, s_awv1, s_awqnc1, s_awqni1, s_awqnwfa1, s_awqnifa1, s_awqnbca1, sd_aw1, sd_awthl1,
                sd_awqt1, sd_awqv1, sd_awqc1, sd_awu1, sd_awv1, sub_thl1, sub_sqv1, sub_u, sub_v, det_thl1,
                det_sqv1, det_sqc, det_u, det_v, delt, ps1, ust1, flt, flq, flqv, flqc, wspd1, uoce1, voce1, f_qc,
                f_qi, f_ni, f_qs, o.edmf_mom == 1, o.mixscalars == 1, o.cloudmix == 1, o.mixqt == 1, f_nc, f_nwfa,
                f_nifa};
      TendOut to{thl, sqw, du1, dv1, dth1, dqv1, dqc1, dqi1, dqs1, dqni1, dqnc1, dqnwfa1, dqnifa1, dqnbca1, dqozone1};
      mynn_tendencies(c, kte, ti, to, cppmpas_cw_);
    }
    retrieve_exchange_coeffs(kte, dfm, dfh, dz1, exch_m1, exch_h1);  // BM:1069
    // BM:1075-1129 tendencies (qnc / qnifa / qnwfa / qnbca off)
    CPPMPAS_COLUMN_ARRAY(real, rqv_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, rqc_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, rqi_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, rqs_hv, KM)
    CPPMPAS_COLUMN_ARRAY(real, rni_hv, KM)
    for (int k = kts; k <= kte; ++k) {
      rqc_hv[k] = real(0.);
      rqi_hv[k] = real(0.);
      rqs_hv[k] = real(0.);
      rni_hv[k] = real(0.);
      rublten(i, k) = du1[k];
      rvblten(i, k) = dv1[k];
      rthblten(i, k) = dth1[k];
      rqv_hv[k] = dqv1[k];
    }
    const bool cloudmix = o.cloudmix == 1, mixscalars = o.mixscalars == 1;
    for (int k = kts; k <= kte; ++k) {
      if (cloudmix && f_qc) rqc_hv[k] = dqc1[k];
      if (cloudmix && f_qi) rqi_hv[k] = dqi1[k];
      if (cloudmix && f_qs) rqs_hv[k] = dqs1[k];
      if (cloudmix && mixscalars && f_ni) rni_hv[k] = dqni1[k];
    }
    kpbl(i) = kpbl1;  // BM:1132
    ktop_plume(i) = ktop_plume1;
    pblh(i) = pblh1;
    for (int k = kts; k <= kte; ++k) {  // BM:1137-1153
      cldfra_bl(i, k) = cldfra_bl1[k];
      qc_bl(i, k) = qc_bl1[k];
      qi_bl(i, k) = qi_bl1[k];
      el_pbl(i, k) = el_pbl1[k];
      qke(i, k) = qke1[k];
      qke_adv(i, k) = qke_adv1[k];
      cov(i, k) = cov1[k];
      qsq(i, k) = qsq1[k];
      tsq(i, k) = tsq1[k];
      sh3d(i, k) = sh1[k];
      sm3d(i, k) = sm1[k];
    }
    if (o.tkebudget == 1) {  // BM:1153 the TKE budget
      const real u3 = ust1 * ust1 * ust1;
      qshear1[kts] = real(4.) * (u3 * phi_m / (c.karman * dz1[kts])) - qshear1[kts + 1];  // BM:1156
      qbuoy1[kts] = real(4.) * (-(u3 * zet / (c.karman * dz1[kts]))) - qbuoy1[kts + 1];
      for (int k = kts; k <= kte - 1; ++k) {  // BM:1160
        qshear(i, k) = real(0.5) * (qshear1[k] + qshear1[k + 1]);
        qbuoy(i, k) = real(0.5) * (qbuoy1[k] + qbuoy1[k + 1]);
        qwt(i, k) = qwt1[k];
        qdiss(i, k) = qdiss1[k];
        dqke(i, k) = (qke1[k] - dqke_c[k]) * real(0.5) / delt;
      }
      qshear(i, kte) = real(0.);  // BM:1168
      qbuoy(i, kte) = real(0.);
      qwt(i, kte) = real(0.);
      qdiss(i, kte) = real(0.);
      dqke(i, kte) = real(0.);
    } else {
      for (int k = kts; k <= kte; ++k) {  // BM:1175
        qshear(i, k) = real(0.);
        qbuoy(i, k) = real(0.);
        qwt(i, k) = real(0.);
        qdiss(i, k) = real(0.);
        dqke(i, k) = real(0.);
      }
    }
    if (o.edmf == 1 && o.output == 1) {  // BM:1187
      for (int k = kts; k <= kte; ++k) {
        edmf_a(i, k) = edmf_a1[k];
        edmf_w(i, k) = edmf_w1[k];
        edmf_qt(i, k) = edmf_qt1[k];
        edmf_thl(i, k) = edmf_thl1[k];
        edmf_ent(i, k) = edmf_ent1[k];
        edmf_qc(i, k) = edmf_qc1[k];
        sub_thl(i, k) = sub_thl1[k];
        sub_sqv(i, k) = sub_sqv1[k];
        det_thl(i, k) = det_thl1[k];
        det_sqv(i, k) = det_sqv1[k];
      }
    } else {
      for (int k = kts; k <= kte; ++k) {  // BM:1200
        edmf_a(i, k) = real(0.);
        edmf_w(i, k) = real(0.);
        edmf_qt(i, k) = real(0.);
        edmf_thl(i, k) = real(0.);
        edmf_ent(i, k) = real(0.);
        edmf_qc(i, k) = real(0.);
        sub_thl(i, k) = real(0.);
        sub_sqv(i, k) = real(0.);
        det_thl(i, k) = real(0.);
        det_sqv(i, k) = real(0.);
      }
    }
    maxwidth(i) = maxwidth1;  // BM:1228
    maxmf(i) = maxmf1;
    ztop_plume(i) = ztop_plume1;
    for (int k = kts; k <= kte; ++k) {  // BM:1232
      exch_h(i, k) = exch_h1[k];
      exch_m(i, k) = exch_m1[k];
    }

    // ---- BO:96-151 bl_mynn_post_run ----
    CPPMPAS_COLUMN_ARRAY(real, sqv_n, KM)
    for (int k = kts; k <= kte; ++k) {
      const real sq = qv_hv[k] / (real(1.) + qv_hv[k]);
      sqv_n[k] = sq + rqv_hv[k] * delt;
      const real rq = sqv_n[k] / (real(1.) - sqv_n[k]);
      rqv_hv[k] = (rq - qv_hv[k]) / delt;
    }
    if (f_qc)
      for (int k = kts; k <= kte; ++k) {
        const real sq = qc_hv[k] / (real(1.) + qv_hv[k]);
        const real sqx = sq + rqc_hv[k] * delt;
        const real rq = sqx * (real(1.) + sqv_n[k]);
        rqc_hv[k] = (rq - qc_hv[k]) / delt;
      }
    if (f_qi)
      for (int k = kts; k <= kte; ++k) {
        const real sq = qi_hv[k] / (real(1.) + qv_hv[k]);
        const real sqx = sq + rqi_hv[k] * delt;
        const real rq = sqx * (real(1.) + sqv_n[k]);
        rqi_hv[k] = (rq - qi_hv[k]) / delt;
      }
    if (f_qs)  // BO:139-147: MPAS converts rqsblten too
      for (int k = kts; k <= kte; ++k) {
        const real sq = qs_hv[k] / (real(1.) + qv_hv[k]);
        const real sqx = sq + rqs_hv[k] * delt;
        const real rq = sqx * (real(1.) + sqv_n[k]);
        rqs_hv[k] = (rq - qs_hv[k]) / delt;
      }
    // ---- MB:599-690: the tendencies back. nc, nifa and nwfa (mp_thompson_aerosols): rncblten_hv, rnifablten_hv and
    // rnwfablten_hv are bl_mynn_run's dqnc1, dqnifa1 and dqnwfa1 with bl_mynn_cloudmix and bl_mynn_mixscalars (BM:
    // 1097-1116), 0 otherwise (MB:520-532, BM:454-457); bl_mynn_post_run converts none of them (BO:96-151) ----
    const bool mixn = o.cloudmix == 1 && o.mixscalars == 1;
    for (int k = kts; k <= kte; ++k) {
      rqvblten(i, k) = rqv_hv[k];
      if (f_qc) rqcblten(i, k) = rqc_hv[k];
      if (f_qi) rqiblten(i, k) = rqi_hv[k];
      if (f_qs) rqsblten(i, k) = rqs_hv[k];
      if (f_nc) rncblten(i, k) = mixn ? dqnc1[k] : real(0.);
      if (f_ni) rniblten(i, k) = rni_hv[k];
      if (f_nifa) rnifablten(i, k) = mixn ? dqnifa1[k] : real(0.);
      if (f_nwfa) rnwfablten(i, k) = mixn ? dqnwfa1[k] : real(0.);
    }
  }
};
}  // namespace cppmpas::phys::mynn
