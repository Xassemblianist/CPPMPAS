// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS v8.4.2's Thompson microphysics, physics/physics_wrf/module_mp_thompson.F (MT), the "reference: WRF-v4.1.4"
// copy of the scheme MPAS builds with -Dmpas (Nt_c / mu_c per column from mp_gt_driver's ntc / muc arguments, the
// lookup tables read from MPAS's MP_THOMPSON_*_DATA.DBL, GAMMLN / WGAMMA / RSLF / RSIF of
// mpas_atmphys_functions.F). Statement by statement, for one column (kts = 1 .. kte), on the host and the device
// (CPPMPAS_HD): mp_thompson (MT:1400-3642) and calc_refl10cm (MT:4924-5235). The module values thompson_init sets
// (MT:433-993) come in a ThompsonView (physics/mp_thompson_init.hpp builds them).
//
// MPAS-own code: this is not CPPWRF's src/phys/mp_thompson (WRF 4.8.0's scheme: hail-aware graupel densities, 37
// graupel and snow table bins, other process rates; `diff` of the two module_mp_thompson.F: 2233 differing lines).
// CPPWRF's kernel was the guide to the layout (one column per call, the column arrays on the stack, the libmvec
// lane rule, the table index blocks), nothing of it is shared.
//
// The reference executable (bin/atmosphere_model sha256 524a1cf4..., __module_mp_thompson_MOD_mp_thompson, 11814
// instructions; MT compiled alone with the reference compiler and flags gives the same instructions) was read for
// the libm calls: 113 pow@plt, 11 __powidf2 (Fortran's REAL**INTEGER, `powi` below), 17 log10, 6 log, 5 exp, 24
// lround (NINT), 4 RSLF and 1 RSIF calls, and 5 _ZGVbN2vv_pow. A -g build of the same object puts the vector pows at
// MT:1941, 1944 (rain slopes, the k loop kte .. kts, both pows), MT:3021, 3024 (the same loop after the tendency
// update) and MT:3251 (rain sedimentation: the two (lamr+fv_r)**(-cre) of one k paired into one call, SLP). Every
// other libm call is scalar. No FMA, no ymm register. With -fdefault-real-8 / -fdefault-double-8 every REAL, DOUBLE
// PRECISION, literal and SNGL / DBLE is a double. x**2.0 (REAL constant 2) is x*x (GCC folds pow(x, 2.0)); x**0.0 is
// 1; the other REAL powers stay pow calls. MAX / MIN: c_max / c_min with the Fortran operand order.
//
// The aerosol-aware branches (is_aerosol_aware, `aero` below: .true. for mp_thompson_aerosols, set by
// init_thompson_aerosols_forMPAS, mpas_atmphys_init_microphysics.F:133) are ported: the cloud droplet number nc
// predicted, droplet activation (activ_ncloud, MT:4391-4466, with the CCN_ACTIVATE_DATA table tnccn_act) and
// evaporation (tnc_wev), DeMott ice nucleation (iceDeMott, MT:4662-4729), Koop freezing of aqueous aerosols
// (iceKoop, MT:4736-4761), wet scavenging (Eff_aero, MT:4176-4212) and the nwfa / nifa tendencies. MPAS computes
// the scavenging rates pna_* / pnd_* also when not aerosol-aware; they feed only nwfa / nifa, so only `aero` runs them
// here. L_nifa / L_nwfa (MT:1627-1694, 3108) are set and never read. The four aerosol functions are calls of their
// own in the reference object (scalar exp / log / pow: Eff_aero 4 pow, 1 exp, 1 log; iceDeMott 2 pow; iceKoop 2 exp,
// 1 log, 1 pow; activ_ncloud 6 log, 1 lround; the counts above include them); their folded constants
// (ar_volume 0x1.2dd58a7788152p-54, rho_not0 0x1.4ad31a4390880p+0) are the plain double arithmetic below.
// calc_effectRad (MT:4809-4913, config_microp_re) is ported below. Not ported: iiwarm = .false. (a PARAMETER).
#include <cmath>
#include <cstdint>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/mp_radar.hpp"

namespace cppmpas::phys {
// physics/mpas_atmphys_functions.F:156-186 / 188-218 (mpas_atmphys_microphysics.cpp)
real rslf(real p, real t);
real rsif(real p, real t);
}  // namespace cppmpas::phys

namespace cppmpas::phys::thompson {

using RK = ::cppmpas::real;  // MT's REAL (REAL(KIND=RKIND)); DOUBLE PRECISION / REAL(KIND=R8SIZE) is double

inline constexpr int kMaxLevels = 128;
// A column's bytes in the GPU's work buffer (core/column_work.hpp): the level arrays (kMaxLevels + 2 elements) of
// the driver's two column kernels (mpas_atmphys_microphysics_thompson.cpp: 18 and 10) and of mp_thompson (131
// double, 5 bool) and calc_refl10cm (22 double, 3 bool), a bound of either kernel's call path.
inline constexpr std::size_t kWorkBytes = column_bytes<double>(kMaxLevels + 2) * (18 + 10 + 131 + 22) +
                                          column_bytes<bool>(kMaxLevels + 2) * (5 + 3);
// The same arrays as level arrays of interleaved columns (column_for_levels): one 8-byte row per element
inline constexpr std::size_t kWorkRows = std::size_t(kMaxLevels + 2) * (18 + 10 + 131 + 22 + 5 + 3);

// ---- module parameters (MT:84-363) ----
// The Fortran kinds (the FP32 build, MPAS PRECISION=single: binary32 REAL and default literals, binary64 DOUBLE
// PRECISION and REAL(KIND=R8SIZE); both binary64 in FP64): RK is MT's REAL (RKIND), double its DOUBLE PRECISION.
// Every untyped literal is RK(...) (a default REAL constant), each operation is done in the kind Fortran's rules give
// (REAL op REAL in RK, REAL op DOUBLE in double), and the PARAMETERs are folded in their kind (gfortran: one
// correctly rounded operation per node, as constexpr arithmetic of that type).
inline constexpr RK T_0 = RK(273.15);
inline constexpr RK PI = RK(3.1415926536);
inline constexpr RK rho_w = RK(1000.0), rho_s = RK(100.0), rho_g = RK(500.0), rho_i = RK(890.0);
inline constexpr RK Nt_c_max = RK(1999.E6);
inline constexpr RK naIN0 = RK(1.5E6), naIN1 = RK(0.5E6), naCCN0 = RK(300.0E6), naCCN1 = RK(50.0E6);
inline constexpr RK mu_r = RK(0.0), mu_g = RK(0.0), mu_i = RK(0.0);
inline constexpr RK mu_s = RK(0.6357), Kap0 = RK(490.6), Kap1 = RK(17.46), Lam0 = RK(20.78), Lam1 = RK(3.29);
inline constexpr RK gonv_min = RK(1.E4), gonv_max = RK(3.E6);
inline constexpr RK am_r = PI * rho_w / RK(6.0), bm_r = RK(3.0);
inline constexpr RK am_s = RK(0.069), bm_s = RK(2.0);
inline constexpr RK am_g = PI * rho_g / RK(6.0), bm_g = RK(3.0);
inline constexpr RK am_i = PI * rho_i / RK(6.0), bm_i = RK(3.0);
inline constexpr RK av_r = RK(4854.0), bv_r = RK(1.0), fv_r = RK(195.0);
inline constexpr RK av_s = RK(40.0), bv_s = RK(0.55), fv_s = RK(100.0);
inline constexpr RK av_g = RK(442.0), bv_g = RK(0.89);
inline constexpr RK av_i = RK(1847.5), bv_i = RK(1.0);
inline constexpr RK av_c = RK(0.316946E8), bv_c = RK(2.0);
inline constexpr RK C_cube = RK(0.5), C_sqrd = RK(0.15);
inline constexpr RK Ef_si = RK(0.05), Ef_rs = RK(0.95), Ef_rg = RK(0.75), Ef_ri = RK(0.95);
inline constexpr RK R1 = RK(1.E-12), R2 = RK(1.E-6), eps = RK(1.E-15);
inline constexpr RK TNO = RK(5.0), ATO = RK(0.304);
inline constexpr RK rho_not = RK(101325.0) / (RK(287.05) * RK(298.0));
inline constexpr RK Sc = RK(0.632);
inline constexpr RK HGFR = RK(235.16);
inline constexpr RK Rv = RK(461.5), oRv = RK(1.) / Rv, R = RK(287.04), Cp = RK(1004.0);
inline constexpr RK lsub = RK(2.834E6), lvap0 = RK(2.5E6), lfus = lsub - lvap0, olfus = RK(1.) / lfus;
inline constexpr RK xm0i = RK(1.E-12), D0c = RK(1.E-6), D0r = RK(50.E-6), D0s = RK(200.E-6), D0g = RK(250.E-6);
inline constexpr RK R_uni = RK(8.314);                          // MT:216
// MT:223 (= gfortran's folded value: (2.5e-6)**3 correctly rounded in RK is the product of the three here)
inline constexpr RK ar_volume = RK(4.) / RK(3.) * PI * (RK(2.5e-6) * RK(2.5e-6) * RK(2.5e-6));
inline constexpr bool dustyIce = true, homogIce = true;        // MT:88-89
// the CCN activation table (MT:257-261, 342-351): tnccn_act(ntb_arc, ntb_arw, ntb_art, ntb_arr, ntb_ark), REAL(4)
inline constexpr int ntb_arc = 7, ntb_arw = 9, ntb_art = 7, ntb_arr = 5, ntb_ark = 4;
inline constexpr RK ta_Tk1 = RK(243.15);  // ta_Tk(1); ta_Na and ta_Ww are activ_ncloud's local copies (device code)
inline constexpr int nbins = 100, nbc = nbins, nbi = nbins, nbr = nbins, nbs = nbins, nbg = nbins;
inline constexpr int ntb_c = 37, ntb_i = 64, ntb_r = 37, ntb_s = 28, ntb_g = 28, ntb_g1 = 28, ntb_r1 = 37,
                     ntb_i1 = 55, ntb_t = 9, ntb_IN = 55;
inline constexpr int IFDRY = 0;
// sa / sb (MT:332-337): the snow moment coefficients (Field et al. 2005), 1-based as in MT
inline constexpr RK sa[11] = {RK(0.), RK(5.065339), -RK(0.062659), -RK(3.032362), RK(0.029469), -RK(0.000285),
                                  RK(0.31255), RK(0.000204), RK(0.003199), RK(0.0), -RK(0.015952)};
inline constexpr RK sb[11] = {RK(0.), RK(0.476221), -RK(0.015896), RK(0.165977), RK(0.007468), -RK(0.000141),
                                  RK(0.060366), RK(0.000079), RK(0.000594), RK(0.0), -RK(0.003577)};
// r_c(1), r_i(1), r_r(1), r_s(1), r_g(1), Nt_i(1), Nt_IN(1) (MT:252-325): the lower ends of the table ranges
inline constexpr RK r_c1 = RK(1.e-6), r_i1 = RK(1.e-10), r_r1 = RK(1.e-6), r_s1 = RK(1.e-5), r_g1 = RK(1.e-5), Nt_i1 = RK(1.0),
                        Nt_IN1 = RK(1.0);

// ---- the module variables thompson_init sets (MT:387-417, 491-778) and the lookup tables (MT:362-384) ----
// Fortran layouts, 1-based accessors. Trivially copyable: the tables are pointers (host or device memory).
struct ThompsonView {
  // REAL (MT:387-417)
  RK cce[5 * 15], ccg[5 * 15], ocg1[15], ocg2[15];
  RK cie[7], cig[7], oig1, oig2, obmi;
  RK cre[13], crg[13], ore1, org1, org2, org3, obmr;
  RK cse[18], csg[18], oams, obms, ocms;
  RK cge[12], cgg[12], oge1, ogg1, ogg2, ogg3, oamg, obmg, ocmg;
  RK t1_qr_qc, t1_qr_qi, t2_qr_qi, t1_qg_qc, t1_qs_qc, t1_qs_qi, t1_qr_ev, t2_qr_ev;
  RK t1_qs_sd, t2_qs_sd, t1_qg_sd, t2_qg_sd, t1_qs_me, t2_qs_me, t1_qg_me, t2_qg_me;
  RK Sc3, D0i, xm0s, xm0g;
  int nic1, nic2, nii2, nii3, nir2, nir3, nis2, nig2, nig3, niIN2;
  // DOUBLE PRECISION (MT:265-271)
  double Dc[nbc], dtc[nbc], Di[nbi], dti[nbi], Dr[nbr], dtr[nbr], Ds[nbs], dts[nbs], Dg[nbg], dtg[nbg];
  double t_Nc[nbc];
  // tables (REAL(KIND=R8SIZE)): (ntb_g1, ntb_g, ntb_r1, ntb_r), (ntb_s, ntb_t, ntb_r1, ntb_r),
  // (ntb_r, ntb_r1, 45, ntb_IN), (ntb_c, nbc, 45, ntb_IN), (ntb_i, ntb_i1), (nbr, nbc), (nbs, nbc)
  const double *tcg_racg, *tmr_racg, *tcr_gacr, *tmg_gacr, *tnr_racg, *tnr_gacr;
  const double *tcs_racs1, *tmr_racs1, *tcs_racs2, *tmr_racs2, *tcr_sacr1, *tms_sacr1, *tcr_sacr2, *tms_sacr2,
      *tnr_racs1, *tnr_racs2, *tnr_sacr1, *tnr_sacr2;
  const double *tpi_qrfz, *tni_qrfz, *tpg_qrfz, *tnr_qrfz, *tpi_qcfz, *tni_qcfz;
  const double *tpi_ide, *tps_iaus, *tni_iaus;
  const double *t_Efrw, *t_Efsw;
  const double* tnc_wev;    // (nbc, ntb_c, nbc): the aerosol-aware droplet evaporation (MT:3101-3105)
  const float* tnccn_act;   // (ntb_arc, ntb_arw, ntb_art, ntb_arr, ntb_ark), REAL(KIND=R4SIZE) (MT:383); null until
                            // table_ccnAct read it (mp_thompson_aerosols)
  // the radar values thompson_init's radar_init call leaves (MT:978-988, mp_radar's module variables)
  radar::RadarTables radar;

  CPPMPAS_HD RK CCE(int i, int n) const { return cce[(n - 1) * 5 + (i - 1)]; }
  CPPMPAS_HD RK CCG(int i, int n) const { return ccg[(n - 1) * 5 + (i - 1)]; }
  static CPPMPAS_HD std::size_t i4(int i, int j, int k, int m, int ni, int nj, int nk) {
    return std::size_t(i - 1) + std::size_t(ni) * (std::size_t(j - 1) + std::size_t(nj) * (std::size_t(k - 1) +
                                                                                       std::size_t(nk) * (m - 1)));
  }
  CPPMPAS_HD std::size_t gr(int i, int j, int k, int m) const { return i4(i, j, k, m, ntb_g1, ntb_g, ntb_r1); }
  CPPMPAS_HD std::size_t sr(int i, int j, int k, int m) const { return i4(i, j, k, m, ntb_s, ntb_t, ntb_r1); }
  CPPMPAS_HD std::size_t rfz(int i, int j, int k, int m) const { return i4(i, j, k, m, ntb_r, ntb_r1, 45); }
  CPPMPAS_HD std::size_t cfz(int i, int j, int k, int m) const { return i4(i, j, k, m, ntb_c, nbc, 45); }
  CPPMPAS_HD std::size_t ia(int i, int j) const { return std::size_t(i - 1) + std::size_t(ntb_i) * (j - 1); }
  CPPMPAS_HD std::size_t ev(int i, int j, int k) const {
    return std::size_t(i - 1) + std::size_t(nbc) * (std::size_t(j - 1) + std::size_t(ntb_c) * (k - 1));
  }
  CPPMPAS_HD std::size_t ccn(int i, int j, int k, int l, int m) const {
    return std::size_t(i - 1) +
           std::size_t(ntb_arc) *
               (std::size_t(j - 1) +
                std::size_t(ntb_arw) * (std::size_t(k - 1) + std::size_t(ntb_art) * (std::size_t(l - 1) +
                                                                                     std::size_t(ntb_arr) * (m - 1))));
  }
};

namespace detail {
// MIN / MAX (minsd / maxsd, minss / maxss): the operand order of MT. Arguments of two kinds (gfortran's extension,
// MIN(9999.D3, REAL)) are taken in the wider kind, as gfortran converts them.
template <class A, class B>
CPPMPAS_HD inline auto c_min(A a, B b) {
  using T = decltype(a + b);
  return sel_lt(T(a), T(b));
}
template <class A, class B>
CPPMPAS_HD inline auto c_max(A a, B b) {
  using T = decltype(a + b);
  return sel_gt(T(a), T(b));
}
CPPMPAS_HD inline int i_min(int a, int b) { return (a < b) ? a : b; }
CPPMPAS_HD inline int i_max(int a, int b) { return (a > b) ? a : b; }
// NINT: lround@plt (DOUBLE PRECISION) / lroundf@plt (REAL); the same integer for either
template <class T>
CPPMPAS_HD inline int nint(T x) { return static_cast<int>(std::lround(x)); }
// REAL**INTEGER with a variable exponent: libgcc's __powidf2 / __powisf2 (square-and-multiply in the base's kind,
// 1/y for m < 0); CPPWRF 7fac5bf src/core/backend.hpp:183-195 (also physics/sf_noah.hpp)
template <class T>
CPPMPAS_HD inline T powi(T x, int m) {
  unsigned int n = m < 0 ? 0u - unsigned(m) : unsigned(m);
  T y = (n % 2) ? x : T(1.0);
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? T(1.0) / y : y;
}
// libmvec's 2-lane pow for the pairs of a vectorised loop from its first iteration i = 0, the scalar pow for an odd
// last iteration and a 1-trip loop (CPPWRF's lane(i, n), physics/mp_kessler.hpp vm::). Double precision only.
CPPMPAS_HD inline double vpow(double a, double b, int i, int n) {
  const bool lane = n > 1 && !((n & 1) && i == n - 1);
  return lane ? ::cppmpas::libm::mvec_pow(a, b) : ::cppmpas::libm::pow(a, b);
}
// mp_thompson's and calc_refl10cm's vectorised pows (the rain slopes, the rain fall speeds) are libmvec's 2-lane pow
// in the double build only: MPAS single's mp_thompson calls no libmvec function (its object: pow / powf scalar, the
// mixed REAL / DOUBLE PRECISION loops are not vectorised), so the FP32 build takes the scalar pow of the operands' kind
template <class T>
CPPMPAS_HD inline T kpow(T a, T b, int i, int n) {
  if constexpr (sizeof(RK) == 8) {
    return vpow(a, b, i, n);
  } else {
    (void)i;
    (void)n;
    return ::cppmpas::libm::pow(a, b);
  }
}
// x**y: gfortran converts operands of two kinds (REAL, DOUBLE PRECISION) to the wider one, as the C++ arithmetic
// conversions do; mp_thompson, calc_effectRad and calc_refl10cm call pow through this
template <class A, class B>
CPPMPAS_HD inline auto mpow(A a, B b) {
  using T = decltype(a + b);
  return ::cppmpas::libm::pow(T(a), T(b));
}
// The lookup-table index blocks of MT (e.g. MT:2034-2045): n = the exponent with 1 <= x / 10**n < 10 among
// NINT(ALOG10(x)) - 1 .. + 1 (the last tried when none fits), then INT(x / 10**n) + 10 * (n - n2) - (n - n2). 10.**nn
// is a REAL power (__powisf2 in MPAS single), converted to x's kind; ALOG10 / DLOG10 of x's kind.
template <class T>
CPPMPAS_HD inline int table_index(T x, int n2) {
  const int nic = nint(::cppmpas::libm::log10(x));
  int n = nic - 1;
  for (int nn = nic - 1; nn <= nic + 1; ++nn) {
    n = nn;
    if ((x / T(powi(RK(10.), nn))) >= T(1.0) && (x / T(powi(RK(10.), nn))) < T(10.0)) break;
  }
  return static_cast<int>(x / T(powi(RK(10.), n))) + 10 * (n - n2) - (n - n2);
}
}  // namespace detail

// The snow moment of order `cse` (MT:1855-1867 form): a_ * smo2**b_, all REAL
CPPMPAS_HD inline RK snow_moment(RK tc0, RK c, RK smo2) {
  const RK loga_ = sa[1] + sa[2] * tc0 + sa[3] * c + sa[4] * tc0 * c + sa[5] * tc0 * tc0 + sa[6] * c * c +
                   sa[7] * tc0 * tc0 * c + sa[8] * tc0 * c * c + sa[9] * tc0 * tc0 * tc0 + sa[10] * c * c * c;
  const RK a_ = ::cppmpas::libm::pow(RK(10.0), loga_);
  const RK b_ = sb[1] + sb[2] * tc0 + sb[3] * c + sb[4] * tc0 * c + sb[5] * tc0 * tc0 + sb[6] * c * c +
                sb[7] * tc0 * tc0 * c + sb[8] * tc0 * c * c + sb[9] * tc0 * tc0 * tc0 + sb[10] * c * c * c;
  return a_ * ::cppmpas::libm::pow(smo2, b_);
}

// calc_effectRad (MT:4809-4913) for one column, as mp_gt_driver calls it after mp_thompson when has_reqc, has_reqi and
// has_reqs are all non-zero (config_microp_re, MT:1353-1366): out(k, re_qc1d(k), re_qi1d(k), re_qs1d(k)) for k =
// kts..kte, starting from the caller's 2.49E-6 / 4.99E-6 / 9.99E-6 (MT:1354-1358). Nt_c is mp_gt_driver's module
// value (ntc of the column, MT:1144). The local arrays rho, rc, nc, ri, ni, rs of MT:4834-4845 are recomputed per
// level in the second pass (the same operations on the same values); the first pass sets has_qc / has_qi / has_qs.
// The reference object (__module_mp_thompson_MOD_calc_effectrad, a call of its own from mp_gt_driver): four scalar
// pow (lamc, lami, 10.0**loga_ and smo2**b_ of the snow moment), one lround (NINT), no FMA, no single rounding
// (in the double build SNGL / DBLE are doubles); bm_s = 2 is a PARAMETER, so smo2 = smob (MT:4881-4882) and the bm_s
// branch is gone. Kinds as declared: the column arrays, rho .. rs, the snow moments REAL; lamc, lami DOUBLE PRECISION.
template <class Out>
CPPMPAS_HD inline void calc_effectRad(const ThompsonView& P, RK Nt_c, bool aero, ColRef<const RK> t1d,
                                      ColRef<const RK> p1d, ColRef<const RK> qv1d, ColRef<const RK> qc1d,
                                      ColRef<const RK> nc1d, ColRef<const RK> qi1d, ColRef<const RK> ni1d,
                                      ColRef<const RK> qs1d, int kts, int kte, Out out) {
  using detail::mpow;
  using detail::c_max;
  using detail::c_min;
  // g_ratio (MT:4827-4828)
  constexpr RK g_ratio[15] = {24, 60, 120, 210, 336, 504, 720, 990, 1320, 1716, 2184, 2730, 3360, 4080, 4896};
  auto rho_of = [&](int k) { return RK(0.622) * p1d[k] / (R * t1d[k] * (qv1d[k] + RK(0.622))); };  // MT:4835
  auto nc_of = [&](int k, RK rho) {  // MT:4837-4838
    RK nc = c_max(RK(2.), c_min(nc1d[k] * rho, Nt_c_max));
    if (!aero) nc = Nt_c;
    return nc;
  };
  bool has_qc = false, has_qi = false, has_qs = false;  // MT:4830-4832
  for (int k = kts; k <= kte; ++k) {                    // MT:4834-4845
    const RK rho = rho_of(k);
    const RK rc = c_max(R1, qc1d[k] * rho);
    const RK nc = nc_of(k, rho);
    if (rc > R1 && nc > R2) has_qc = true;
    const RK ri = c_max(R1, qi1d[k] * rho);
    const RK ni = c_max(R2, ni1d[k] * rho);
    if (ri > R1 && ni > R2) has_qi = true;
    const RK rs = c_max(R1, qs1d[k] * rho);
    // nvcc sm_120 compiles the unrolled loop's rs > R1 tests to max.f64(rs, rs') > R1 (gpu_no_fp_minmax): cmp_gt
    if (cmp_gt(rs, R1)) has_qs = true;
  }
  for (int k = kts; k <= kte; ++k) {
    const RK rho = rho_of(k);
    RK re_qc = RK(2.49E-6), re_qi = RK(4.99E-6), re_qs = RK(9.99E-6);  // the caller's (MT:1354-1358)
    if (has_qc) {                                               // MT:4847-4861
      re_qc = RK(2.49E-6);
      const RK rc = c_max(R1, qc1d[k] * rho);
      const RK nc = nc_of(k, rho);
      if (!(rc <= R1 || nc <= R2)) {
        int inu_c;
        if (nc < 100) {
          inu_c = 15;
        } else if (nc > RK(1.E10)) {
          inu_c = 2;
        } else {
          inu_c = detail::i_min(15, detail::nint(RK(1000.E6) / nc) + 2);
        }
        const double lamc = mpow(nc * am_r * g_ratio[inu_c - 1] / rc, P.obmr);  // a REAL power
        re_qc = c_max(RK(2.51E-6), c_min(RK(0.5 * double(RK(3.) + inu_c) / lamc), RK(50.E-6)));  // SNGL(0.5D0 * DBLE(..)/lamc)
      }
    }
    if (has_qi) {  // MT:4863-4870
      re_qi = RK(2.49E-6);
      const RK ri = c_max(R1, qi1d[k] * rho);
      const RK ni = c_max(R2, ni1d[k] * rho);
      if (!(ri <= R1 || ni <= R2)) {
        const double lami = mpow(am_i * P.cig[1] * P.oig1 * ni / ri, P.obmi);  // a REAL power
        re_qi = c_max(RK(2.51E-6), c_min(RK(0.5 * double(RK(3.) + mu_i) / lami), RK(125.E-6)));
      }
    }
    if (has_qs) {  // MT:4872-4911
      re_qs = RK(4.99E-6);
      const RK rs = c_max(R1, qs1d[k] * rho);
      if (!(rs <= R1)) {
        const RK tc0 = c_min(-RK(0.1), t1d[k] - RK(273.15));
        const RK smob = rs * P.oams;
        const RK smo2 = smob;                            // bm_s = 2 (MT:4881-4882)
        const RK smoc = snow_moment(tc0, P.cse[0], smo2);  // the bm_s+1 moment (MT:4898-4908)
        re_qs = c_max(RK(5.01E-6), c_min(RK(0.5) * (smoc / smob), RK(999.E-6)));
      }
    }
    out(k, re_qc, re_qi, re_qs);
  }
}

// Eff_aero (MT:4176-4212): the collision efficiency of rain ('r'), snow ('s') or graupel ('g') of diameter D with
// aerosols of diameter Da (Wang et al. 2010). A call of its own in the reference: scalar exp, log and pow. Eff_aero,
// iceDeMott, iceKoop and activ_ncloud are all REAL (MT:4179-4183, 4665-4680, 4739-4742, 4394-4397).
CPPMPAS_HD inline RK eff_aero(RK D, RK Da, RK visc, RK rhoa, RK Temp, char species) {
  using ::cppmpas::libm::exp;
  using ::cppmpas::libm::log;
  using detail::mpow;
  constexpr RK boltzman = RK(1.3806503E-23), meanPath = RK(0.0256E-6);
  RK vt = RK(1.);
  if (species == 'r') {
    vt = -RK(0.1021) + RK(4.932E3) * D - RK(0.9551E6) * D * D + RK(0.07934E9) * D * D * D - RK(0.002362E12) * D * D * D * D;
  } else if (species == 's') {
    vt = av_s * mpow(D, bv_s);
  } else if (species == 'g') {
    vt = av_g * mpow(D, bv_g);
  }
  const RK Cc = RK(1.) + RK(2.) * meanPath / Da * (RK(1.257) + RK(0.4) * exp(-(RK(0.55) * Da / meanPath)));
  const RK diff = boltzman * Temp * Cc / (RK(3.) * PI * visc * Da);
  const RK Re = RK(0.5) * rhoa * D * vt / visc;
  const RK Sc_ = visc / (rhoa * diff);
  const RK St = Da * Da * vt * RK(1000.) / (RK(9.) * visc * D);
  const RK aval = RK(1.) + log(RK(1.) + Re);
  const RK St2 = (RK(1.2) + RK(1.) / RK(12.) * aval) / (RK(1.) + aval);
  RK Eff = RK(4.) / (Re * Sc_) * (RK(1.) + RK(0.4) * std::sqrt(Re) * mpow(Sc_, RK(0.3333)) + RK(0.16) * std::sqrt(Re) * std::sqrt(Sc_)) +
               RK(4.) * Da / D * (RK(0.02) + Da / D * (RK(1.) + RK(2.) * std::sqrt(Re)));
  if (St > St2) Eff = Eff + mpow((St - St2) / (St - St2 + RK(0.666667)), RK(1.5));
  return detail::c_max(RK(1.E-5), detail::c_min(Eff, RK(1.0)));
}

// iceDeMott (MT:4662-4729): the DeMott et al. (2010) branch, the only one MPAS's code keeps. maxsd with the variable
// as destination, as the reference.
CPPMPAS_HD inline RK ice_demott(RK tempc, RK rho, RK nifa) {
  constexpr RK rho_not0 = RK(101325.) / (RK(287.05) * RK(273.15));
  const RK nifa_cc = sel_gt(nifa * rho_not0 * RK(1.E-6) / rho, RK(0.5));
  RK xni = (RK(5.94e-5) * ::cppmpas::libm::pow(-tempc, RK(3.33))) *
               ::cppmpas::libm::pow(nifa_cc, (-(RK(0.0264) * tempc)) + RK(0.0033));
  xni = xni * rho / rho_not0 * RK(1000.);
  return sel_gt(xni, RK(0.));
}

// iceKoop (MT:4736-4761): homogeneous freezing of deliquesced aerosols (Koop et al. 2001)
CPPMPAS_HD inline RK ice_koop(RK temp, RK qv, RK qvs, RK naero, RK dt) {
  using ::cppmpas::libm::exp;
  RK xni = RK(0.0);
  const RK satw = qv / qvs;
  const RK mu_diff =
      RK(210368.0) + (RK(131.438) * temp) - (RK(3.32373E6) / temp) - (RK(41729.1) * ::cppmpas::libm::log(temp));
  const RK a_w_i = exp(mu_diff / (R_uni * temp));
  const RK delta_aw = satw - a_w_i;
  RK log_J_rate = -RK(906.7) + (RK(8502.0) * delta_aw) - (RK(26924.0) * delta_aw * delta_aw) +
                      (RK(29180.0) * delta_aw * delta_aw * delta_aw);
  log_J_rate = sel_lt(log_J_rate, RK(20.0));  // MIN(20.0, log_J_rate): minsd with log_J_rate as destination
  const RK J_rate = ::cppmpas::libm::pow(RK(10.), log_J_rate);
  const RK prob_h = sel_lt(RK(1.) - exp(-(J_rate * ar_volume * dt)), RK(1.));
  if (prob_h > RK(0.)) xni = sel_lt(prob_h * naero, RK(1000.E3));
  return sel_gt(xni, RK(0.0));
}

// activ_ncloud (MT:4391-4466): the activated CCN from the table of activated fractions (l = 3, m = 2)
CPPMPAS_HD inline RK activ_ncloud(const ThompsonView& P, RK Tt, RK Ww, RK NCCN) {
  using ::cppmpas::libm::log;
  constexpr RK ta_Na[ntb_arc] = {RK(10.0), RK(31.6), RK(100.0), RK(316.0), RK(1000.0), RK(3160.0), RK(10000.0)};
  constexpr RK ta_Ww[ntb_arw] = {RK(0.01), RK(0.0316), RK(0.1), RK(0.316), RK(1.0), RK(3.16), RK(10.0), RK(31.6), RK(100.0)};
  RK n_local = NCCN * RK(1.E-6);
  RK w_local = Ww;
  if (n_local >= ta_Na[ntb_arc - 1]) {
    n_local = ta_Na[ntb_arc - 1] - RK(1.0);
  } else if (n_local <= ta_Na[0]) {
    n_local = ta_Na[0] + RK(1.0);
  }
  int n;
  for (n = 2; n <= ntb_arc; ++n)
    if (n_local >= ta_Na[n - 2] && n_local < ta_Na[n - 1]) break;
  const int i = n;
  const RK x1 = log(ta_Na[i - 2]);
  const RK x2 = log(ta_Na[i - 1]);
  if (w_local >= ta_Ww[ntb_arw - 1]) {
    w_local = ta_Ww[ntb_arw - 1] - RK(1.0);
  } else if (w_local <= ta_Ww[0]) {
    w_local = ta_Ww[0] + RK(0.001);
  }
  for (n = 2; n <= ntb_arw; ++n)
    if (w_local >= ta_Ww[n - 2] && w_local < ta_Ww[n - 1]) break;
  const int j = n;
  const RK y1 = log(ta_Ww[j - 2]);
  const RK y2 = log(ta_Ww[j - 1]);
  const int k = detail::i_max(1, detail::i_min(detail::nint((Tt - ta_Tk1) * RK(0.1)) + 1, ntb_art));
  const int l = 3, m = 2;
  if (i > ntb_arc || j > ntb_arw) ::cppmpas::kernel_fail("activ_ncloud: no table interval (MT:4410-4430)");
  const RK A = P.tnccn_act[P.ccn(i - 1, j - 1, k, l, m)];
  const RK B = P.tnccn_act[P.ccn(i, j - 1, k, l, m)];
  const RK C = P.tnccn_act[P.ccn(i, j, k, l, m)];
  const RK D = P.tnccn_act[P.ccn(i - 1, j, k, l, m)];
  const RK nx = log(n_local);
  const RK wy = log(w_local);
  const RK t = (nx - x1) / (x2 - x1);
  const RK u = (wy - y1) / (y2 - y1);
  const RK fraction = (RK(1.0) - t) * (RK(1.0) - u) * A + t * (RK(1.0) - u) * B + t * u * C + (RK(1.0) - t) * u * D;
  return NCCN * fraction;
}

// mp_thompson (MT:1400-3642) for one column, arrays 1-based. The kinds of MT's declarations (MT:1408-1497): the
// arguments, the tendencies, the column copies and most scalars REAL (RK); the process rates (pr* / pn*), ilamr, ilamg,
// N0_r, N0_g and N0_exp, N0_min, lam_exp, lamc, lamr, lamg, lami, ilami, ilamc, Dr_star, Dc_star DOUBLE PRECISION. (index 0 unused, 1..kte). Nt_c / mu_c: the module
// variables mp_gt_driver sets from ntc / muc before the call (MT:1144-1147; mu_c is not read by mp_thompson).
// aero: is_aerosol_aware (nwfa1d / nifa1d read and updated). Returns the precipitation pptrain .. pptice (added to,
// as MT's INOUT arguments).
CPPMPAS_HD inline void mp_thompson(const ThompsonView& P, RK Nt_c, bool aero, ColRef<RK> qv1d, ColRef<RK> qc1d,
                                   ColRef<RK> qi1d, ColRef<RK> qr1d, ColRef<RK> qs1d, ColRef<RK> qg1d,
                                   ColRef<RK> ni1d, ColRef<RK> nr1d, ColRef<RK> nc1d, ColRef<RK> nwfa1d,
                                   ColRef<RK> nifa1d, ColRef<RK> t1d, ColRef<const RK> p1d, ColRef<const RK> w1d,
                                   ColRef<const RK> dzq, RK& pptrain, RK& pptsnow, RK& pptgraul, RK& pptice,
                                   ColRef<RK> rainprod, ColRef<RK> evapprod, int kts, int kte, RK dt,
    CPPMPAS_COLUMN_CURSOR) {
  using namespace detail;
  using ::cppmpas::libm::exp;
  using ::cppmpas::libm::log;
  using ::cppmpas::libm::log10;
  using detail::mpow;
  using std::fabs;
  using std::sqrt;
  constexpr int NK = kMaxLevels + 2;
  CPPMPAS_COLUMN_LEVELS(RK, tten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qvten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qcten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qiten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qrten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qsten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qgten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, niten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nrten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ncten, NK)
  CPPMPAS_COLUMN_LEVELS(double, prw_vcd, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnc_wcd, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnc_wau, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnc_rcw, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnc_scw, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnc_gcw, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_wau, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_rcw, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_rcs, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_rcg, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_sml, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_gml, NK)
  CPPMPAS_COLUMN_LEVELS(double, prr_rci, NK)
  CPPMPAS_COLUMN_LEVELS(double, prv_rev, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_wau, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_rcs, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_rcg, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_rci, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_sml, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_gml, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_rev, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_rcr, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnr_rfz, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_inu, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_inu, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_ihm, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_ihm, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_wfz, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_wfz, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_rfz, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_rfz, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_ide, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_ide, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_rci, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_rci, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_sci, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_iau, NK)
  CPPMPAS_COLUMN_LEVELS(double, pri_iha, NK)
  CPPMPAS_COLUMN_LEVELS(double, pni_iha, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_iau, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_sci, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_rcs, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_scw, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_sde, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_ihm, NK)
  CPPMPAS_COLUMN_LEVELS(double, prs_ide, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_scw, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_rfz, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_gde, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_gcw, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_rci, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_rcs, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_rcg, NK)
  CPPMPAS_COLUMN_LEVELS(double, prg_ihm, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nwfaten, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nifaten, NK)
  CPPMPAS_COLUMN_LEVELS(double, pna_rca, NK)
  CPPMPAS_COLUMN_LEVELS(double, pna_sca, NK)
  CPPMPAS_COLUMN_LEVELS(double, pna_gca, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnd_rcd, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnd_scd, NK)
  CPPMPAS_COLUMN_LEVELS(double, pnd_gcd, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nwfa, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nifa, NK)
  constexpr double zeroD0 = 0.0;  // 0.0d0
  CPPMPAS_COLUMN_LEVELS(RK, temp, NK)
  CPPMPAS_COLUMN_LEVELS(RK, pres, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qv, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rc, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ri, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rr, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rs, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rg, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ni, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nr, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nc, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rho, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rhof, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rhof2, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qvs, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qvsi, NK)
  CPPMPAS_COLUMN_LEVELS(RK, delQvs, NK)
  CPPMPAS_COLUMN_LEVELS(RK, satw, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sati, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ssatw, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ssati, NK)
  CPPMPAS_COLUMN_LEVELS(RK, diffu, NK)
  CPPMPAS_COLUMN_LEVELS(RK, visco, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vsc2, NK)
  CPPMPAS_COLUMN_LEVELS(RK, tcond, NK)
  CPPMPAS_COLUMN_LEVELS(RK, lvap, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ocp, NK)
  CPPMPAS_COLUMN_LEVELS(RK, lvt2, NK)
  CPPMPAS_COLUMN_LEVELS(double, ilamr, NK)
  CPPMPAS_COLUMN_LEVELS(double, ilamg, NK)
  CPPMPAS_COLUMN_LEVELS(double, N0_r, NK)
  CPPMPAS_COLUMN_LEVELS(double, N0_g, NK)
  CPPMPAS_COLUMN_LEVELS(RK, mvd_r, NK)
  CPPMPAS_COLUMN_LEVELS(RK, mvd_c, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smob, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smo2, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smo1, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smo0, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smoc, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smod, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smoe, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smof, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sed_r, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sed_s, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sed_g, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sed_i, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sed_n, NK)
  CPPMPAS_COLUMN_LEVELS(RK, sed_c, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtik, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtnik, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtrk, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtnrk, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtsk, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtgk, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtck, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vtnck, NK)
  CPPMPAS_COLUMN_LEVELS(RK, vts_boost, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qc, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qi, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qr, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qs, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qg, NK)
  RK onstep[6];
  int ksed1[6];
  RK rgvm, delta_tp, orho, lfus2;
  double N0_exp, N0_min, lam_exp, lamc = 0, lamr, lamg;
  double lami, ilami, ilamc;
  RK xDc = 0, Dc_b, Dc_g, xDi, xDs, xDg;
  RK zeta1, zeta, taud, tau;
  RK stoke_g;
  RK vti, vtr, vts, vtg, vtc;
  RK Mrat, ils1, ils2, t1_vts, t2_vts, t3_vts, t4_vts, C_snow;
  RK tf;
  RK tempc, tc0, xnc, xri, xni, xmi, oxmi, xrc, xrr, xnr;
  RK xsat, rate_max, sump, ratio;
  RK clap, fcd, dfcd;
  RK otemp, rvs, rvs_p, rvs_pp, gamsc, alphsc, t1_evap, t1_subl;
  RK r_frac, g_frac;
  RK Ef_rw, Ef_sw, Ef_gw, Ef_rr, Ef_ra, Ef_sa, Ef_ga;
  double Dc_star;
  int idx_d;
  RK dtsave, odts, odt, odzq, hgt_agl, SR;
  RK xslw1, ygra1, zans1, eva_factor;
  int k, n, nstep, k_0;
  int idx_tc, idx_t, idx_s, idx_g1, idx_g, idx_r1, idx_r, idx_i1, idx_i, idx_c, idx, idx_n, idx_IN;
  bool no_micro;
  int nu_c = 0;
  (void)rgvm;
  (void)Nt_IN1;

  no_micro = true;  // MT:1519-1523
  dtsave = dt;
  odt = RK(1.) / dt;
  odts = RK(1.) / dtsave;

  for (k = kts; k <= kte; ++k) {  // MT:1540-1617
    tten[k] = RK(0.); qvten[k] = RK(0.); qcten[k] = RK(0.); qiten[k] = RK(0.); qrten[k] = RK(0.); qsten[k] = RK(0.); qgten[k] = RK(0.);
    niten[k] = RK(0.); nrten[k] = RK(0.); ncten[k] = RK(0.);
    prw_vcd[k] = RK(0.);
    pnc_wcd[k] = RK(0.); pnc_wau[k] = RK(0.); pnc_rcw[k] = RK(0.); pnc_scw[k] = RK(0.); pnc_gcw[k] = RK(0.);
    prv_rev[k] = RK(0.); prr_wau[k] = RK(0.); prr_rcw[k] = RK(0.); prr_rcs[k] = RK(0.); prr_rcg[k] = RK(0.); prr_sml[k] = RK(0.);
    prr_gml[k] = RK(0.); prr_rci[k] = RK(0.); pnr_wau[k] = RK(0.); pnr_rcs[k] = RK(0.); pnr_rcg[k] = RK(0.); pnr_rci[k] = RK(0.);
    pnr_sml[k] = RK(0.); pnr_gml[k] = RK(0.); pnr_rev[k] = RK(0.); pnr_rcr[k] = RK(0.); pnr_rfz[k] = RK(0.);
    pri_inu[k] = RK(0.); pni_inu[k] = RK(0.); pri_ihm[k] = RK(0.); pni_ihm[k] = RK(0.); pri_wfz[k] = RK(0.); pni_wfz[k] = RK(0.);
    pri_rfz[k] = RK(0.); pni_rfz[k] = RK(0.); pri_ide[k] = RK(0.); pni_ide[k] = RK(0.); pri_rci[k] = RK(0.); pni_rci[k] = RK(0.);
    pni_sci[k] = RK(0.); pni_iau[k] = RK(0.); pri_iha[k] = RK(0.); pni_iha[k] = RK(0.);
    prs_iau[k] = RK(0.); prs_sci[k] = RK(0.); prs_rcs[k] = RK(0.); prs_scw[k] = RK(0.); prs_sde[k] = RK(0.); prs_ihm[k] = RK(0.);
    prs_ide[k] = RK(0.);
    prg_scw[k] = RK(0.); prg_rfz[k] = RK(0.); prg_gde[k] = RK(0.); prg_gcw[k] = RK(0.); prg_rci[k] = RK(0.); prg_rcs[k] = RK(0.);
    prg_rcg[k] = RK(0.); prg_ihm[k] = RK(0.);
    nwfaten[k] = RK(0.); nifaten[k] = RK(0.);
    pna_rca[k] = RK(0.); pna_sca[k] = RK(0.); pna_gca[k] = RK(0.); pnd_rcd[k] = RK(0.); pnd_scd[k] = RK(0.); pnd_gcd[k] = RK(0.);
  }
  for (k = kts; k <= kte; ++k) {  // MT:1618-1621
    rainprod[k] = RK(0.);
    evapprod[k] = RK(0.);
  }
  for (k = kts; k <= kte; ++k) {  // MT:1633-1644
    smo0[k] = RK(0.); smo1[k] = RK(0.); smo2[k] = RK(0.); smob[k] = RK(0.); smoc[k] = RK(0.); smod[k] = RK(0.); smoe[k] = RK(0.);
    smof[k] = RK(0.); mvd_r[k] = RK(0.); mvd_c[k] = RK(0.);
  }

  // Put column of data into local arrays (MT:1649-1749)
  for (k = kts; k <= kte; ++k) {
    temp[k] = t1d[k];
    qv[k] = c_max(RK(1.E-10), qv1d[k]);
    pres[k] = p1d[k];
    rho[k] = RK(0.622) * pres[k] / (R * temp[k] * (qv[k] + RK(0.622)));
    nwfa[k] = c_max(RK(11.1E6), c_min(RK(9999.E6), nwfa1d[k] * rho[k]));  // MT:1659-1660
    nifa[k] = c_max(naIN1 * RK(0.01), c_min(RK(9999.E6), nifa1d[k] * rho[k]));

    if (qc1d[k] > R1) {
      no_micro = false;
      rc[k] = qc1d[k] * rho[k];
      nc[k] = c_max(RK(2.), c_min(nc1d[k] * rho[k], Nt_c_max));
      L_qc[k] = true;
      nu_c = i_min(15, nint(RK(1000.E6) / nc[k]) + 2);
      lamc = mpow(nc[k] * am_r * P.CCG(2, nu_c) * P.ocg1[nu_c - 1] / rc[k], P.obmr);
      xDc = (bm_r + nu_c + RK(1.)) / lamc;
      if (xDc < D0c) {
        lamc = P.CCE(2, nu_c) / D0c;
      } else if (xDc > D0r * RK(2.)) {
        lamc = P.CCE(2, nu_c) / (D0r * RK(2.));
      }
      nc[k] = c_min(Nt_c_max, P.CCG(1, nu_c) * P.ocg2[nu_c - 1] * rc[k] / am_r * mpow(lamc, bm_r));
      if (!aero) nc[k] = Nt_c;
    } else {
      qc1d[k] = RK(0.0);
      nc1d[k] = RK(0.0);
      rc[k] = R1;
      nc[k] = RK(2.);
      L_qc[k] = false;
    }

    if (qi1d[k] > R1) {
      no_micro = false;
      ri[k] = qi1d[k] * rho[k];
      ni[k] = c_max(R2, ni1d[k] * rho[k]);
      L_qi[k] = true;
      if (ni[k] <= R2) {
        lami = P.cie[1] / RK(5.E-6);
        ni[k] = c_min(9999.E3, P.cig[0] * P.oig2 * ri[k] / am_i * mpow(lami, bm_i));  // 9999.D3
      }
      lami = mpow(am_i * P.cig[1] * P.oig1 * ni[k] / ri[k], P.obmi);
      ilami = RK(1.) / lami;
      xDi = (bm_i + mu_i + RK(1.)) * ilami;
      if (xDi < RK(5.E-6)) {
        lami = P.cie[1] / RK(5.E-6);
        ni[k] = c_min(9999.E3, P.cig[0] * P.oig2 * ri[k] / am_i * mpow(lami, bm_i));  // 9999.D3
      } else if (xDi > RK(300.E-6)) {
        lami = P.cie[1] / RK(300.E-6);
        ni[k] = P.cig[0] * P.oig2 * ri[k] / am_i * mpow(lami, bm_i);
      }
    } else {
      qi1d[k] = RK(0.0);
      ni1d[k] = RK(0.0);
      ri[k] = R1;
      ni[k] = R2;
      L_qi[k] = false;
    }

    if (qr1d[k] > R1) {
      no_micro = false;
      rr[k] = qr1d[k] * rho[k];
      nr[k] = c_max(R2, nr1d[k] * rho[k]);
      if (nr[k] <= R2) {
        mvd_r[k] = RK(1.0E-3);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        nr[k] = P.crg[1] * P.org3 * rr[k] * mpow(lamr, bm_r) / am_r;
      }
      L_qr[k] = true;
      lamr = mpow(am_r * P.crg[2] * P.org2 * nr[k] / rr[k], P.obmr);
      mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) / lamr;
      if (mvd_r[k] > RK(2.5E-3)) {
        mvd_r[k] = RK(2.5E-3);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        nr[k] = P.crg[1] * P.org3 * rr[k] * mpow(lamr, bm_r) / am_r;
      } else if (mvd_r[k] < D0r * RK(0.75)) {
        mvd_r[k] = D0r * RK(0.75);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        nr[k] = P.crg[1] * P.org3 * rr[k] * mpow(lamr, bm_r) / am_r;
      }
    } else {
      qr1d[k] = RK(0.0);
      nr1d[k] = RK(0.0);
      rr[k] = R1;
      nr[k] = R2;
      L_qr[k] = false;
    }
    if (qs1d[k] > R1) {
      no_micro = false;
      rs[k] = qs1d[k] * rho[k];
      L_qs[k] = true;
    } else {
      qs1d[k] = RK(0.0);
      rs[k] = R1;
      L_qs[k] = false;
    }
    if (qg1d[k] > R1) {
      no_micro = false;
      rg[k] = qg1d[k] * rho[k];
      L_qg[k] = true;
    } else {
      qg1d[k] = RK(0.0);
      rg[k] = R1;
      L_qg[k] = false;
    }
  }

  // Derive various thermodynamic variables frequently used (MT:1769-1811)
  for (k = kts; k <= kte; ++k) {
    tempc = temp[k] - RK(273.15);
    rhof[k] = sqrt(rho_not / rho[k]);
    rhof2[k] = sqrt(rhof[k]);
    qvs[k] = rslf(pres[k], temp[k]);
    delQvs[k] = c_max(RK(0.0), rslf(pres[k], RK(273.15)) - qv[k]);
    if (tempc <= RK(0.0)) {
      qvsi[k] = rsif(pres[k], temp[k]);
    } else {
      qvsi[k] = qvs[k];
    }
    satw[k] = qv[k] / qvs[k];
    sati[k] = qv[k] / qvsi[k];
    ssatw[k] = satw[k] - RK(1.);
    ssati[k] = sati[k] - RK(1.);
    if (fabs(ssatw[k]) < eps) ssatw[k] = RK(0.0);
    if (fabs(ssati[k]) < eps) ssati[k] = RK(0.0);
    if (no_micro && ssati[k] > RK(0.0)) no_micro = false;
    diffu[k] = RK(2.11E-5) * mpow(temp[k] / RK(273.15), RK(1.94)) * (RK(101325.) / pres[k]);
    if (tempc >= RK(0.0)) {
      visco[k] = (RK(1.718) + RK(0.0049) * tempc) * RK(1.0E-5);
    } else {
      visco[k] = (RK(1.718) + RK(0.0049) * tempc - RK(1.2E-5) * tempc * tempc) * RK(1.0E-5);
    }
    ocp[k] = RK(1.) / (Cp * (RK(1.) + RK(0.887) * qv[k]));
    vsc2[k] = sqrt(rho[k] / visco[k]);
    lvap[k] = lvap0 + (RK(2106.0) - RK(4218.0)) * tempc;
    tcond[k] = (RK(5.69) + RK(0.0168) * tempc) * RK(1.0E-5) * RK(418.936);
  }

  if (no_micro) return;  // MT:1818

  // Snow moments (MT:1823-1908); bm_s = 2: smo2 = smob
  for (k = kts; k <= kte; ++k) {
    if (!L_qs[k]) continue;
    tc0 = c_min(-RK(0.1), temp[k] - RK(273.15));
    smob[k] = rs[k] * P.oams;
    smo2[k] = smob[k];
    {  // 0th moment (MT:1849-1852)
      const RK loga_ = sa[1] + sa[2] * tc0 + sa[5] * tc0 * tc0 + sa[9] * tc0 * tc0 * tc0;
      const RK a_ = mpow(RK(10.0), loga_);
      const RK b_ = sb[1] + sb[2] * tc0 + sb[5] * tc0 * tc0 + sb[9] * tc0 * tc0 * tc0;
      smo0[k] = a_ * mpow(smo2[k], b_);
    }
    {  // 1st moment (MT:1855-1865)
      const RK loga_ = sa[1] + sa[2] * tc0 + sa[3] + sa[4] * tc0 + sa[5] * tc0 * tc0 + sa[6] +
                           sa[7] * tc0 * tc0 + sa[8] * tc0 + sa[9] * tc0 * tc0 * tc0 + sa[10];
      const RK a_ = mpow(RK(10.0), loga_);
      const RK b_ = sb[1] + sb[2] * tc0 + sb[3] + sb[4] * tc0 + sb[5] * tc0 * tc0 + sb[6] + sb[7] * tc0 * tc0 +
                        sb[8] * tc0 + sb[9] * tc0 * tc0 * tc0 + sb[10];
      smo1[k] = a_ * mpow(smo2[k], b_);
    }
    smoc[k] = snow_moment(tc0, P.cse[0], smo2[k]);   // bm_s+1 (MT:1868-1878)
    smoe[k] = snow_moment(tc0, P.cse[12], smo2[k]);  // bv_s+2 (MT:1881-1891)
    smof[k] = snow_moment(tc0, P.cse[15], smo2[k]);  // 1+(bv_s+1)/2 (MT:1894-1904)
  }

  // Graupel y-intercept and slope (MT:1913-1933)
  N0_min = gonv_max;
  k_0 = kts;
  for (k = kte; k >= kts; --k)
    if (temp[k] >= RK(270.65)) k_0 = i_max(k_0, k);
  for (k = kte; k >= kts; --k) {
    if (k > k_0 && L_qr[k] && mvd_r[k] > RK(100.E-6)) {
      xslw1 = RK(4.01) + log10(mvd_r[k]);
    } else {
      xslw1 = RK(0.01);
    }
    ygra1 = RK(4.31) + log10(c_max(RK(5.E-5), rg[k]));
    zans1 = RK(3.1) + (RK(100.) / (RK(300.) * xslw1 * ygra1 / (RK(10.) / xslw1 + RK(1.) + RK(0.25) * ygra1) + RK(30.) + RK(10.) * ygra1));
    N0_exp = mpow(RK(10.), zans1);
    N0_exp = c_max(gonv_min, c_min(N0_exp, gonv_max));
    N0_min = c_min(N0_exp, N0_min);
    N0_exp = N0_min;
    lam_exp = mpow(N0_exp * am_g * P.cgg[0] / rg[k], P.oge1);
    lamg = lam_exp * mpow(P.cgg[2] * P.ogg2 * P.ogg1, P.obmg);
    ilamg[k] = RK(1.) / lamg;
    N0_g[k] = N0_exp / (P.cgg[1] * lam_exp) * mpow(lamg, P.cge[1]);
  }

  // Rain y-intercept and slope (MT:1939-1945): vectorised from kte, _ZGVbN2vv_pow (MT:1941, 1944)
  for (k = kte; k >= kts; --k) {
    const int li = kte - k, ln = kte - kts + 1;
    lamr = kpow(am_r * P.crg[2] * P.org2 * nr[k] / rr[k], P.obmr, li, ln);
    ilamr[k] = RK(1.) / lamr;
    mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) / lamr;
    N0_r[k] = nr[k] * P.org2 * kpow(lamr, double(P.cre[1]), li, ln);  // lamr**cre(2): DOUBLE ** REAL
  }

  // Warm-rain process terms (MT:1950-2016)
  for (k = kts; k <= kte; ++k) {
    if (L_qr[k] && mvd_r[k] > D0r) {
      Ef_rr = RK(1.0) - exp(RK(2300.0) * (mvd_r[k] - RK(1950.0E-6)));
      pnr_rcr[k] = Ef_rr * RK(2.0) * nr[k] * rr[k];
    }

    mvd_c[k] = D0c;
    if (L_qc[k]) {
      nu_c = i_min(15, nint(RK(1000.E6) / nc[k]) + 2);
      xDc = c_max(D0c * RK(1.E6), (mpow(rc[k] / (am_r * nc[k]), P.obmr)) * RK(1.E6));
      lamc = mpow(nc[k] * am_r * P.CCG(2, nu_c) * P.ocg1[nu_c - 1] / rc[k], P.obmr);
      mvd_c[k] = (RK(3.0) + nu_c + RK(0.672)) / lamc;
    }

    if (rc[k] > RK(0.01e-3)) {
      Dc_g = (mpow(P.CCG(3, nu_c) * P.ocg2[nu_c - 1], P.obmr) / lamc) * RK(1.E6);
      Dc_b = mpow(xDc * xDc * xDc * Dc_g * Dc_g * Dc_g - xDc * xDc * xDc * xDc * xDc * xDc, RK(1.) / RK(6.));
      zeta1 = RK(0.5) * ((RK(6.25E-6) * xDc * Dc_b * Dc_b * Dc_b - RK(0.4)) + fabs(RK(6.25E-6) * xDc * Dc_b * Dc_b * Dc_b - RK(0.4)));
      zeta = RK(0.027) * rc[k] * zeta1;
      taud = RK(0.5) * ((RK(0.5) * Dc_b - RK(7.5)) + fabs(RK(0.5) * Dc_b - RK(7.5))) + R1;
      tau = RK(3.72) / (rc[k] * taud);
      prr_wau[k] = zeta / tau;
      prr_wau[k] = c_min(rc[k] * odts, prr_wau[k]);
      pnr_wau[k] = prr_wau[k] / (am_r * nu_c * RK(200.) * D0r * D0r * D0r);
      pnc_wau[k] = c_min(nc[k] * odts, prr_wau[k] / (am_r * mvd_c[k] * mvd_c[k] * mvd_c[k]));
    }

    if (L_qr[k] && mvd_r[k] > D0r && mvd_c[k] > D0c) {
      lamr = RK(1.) / ilamr[k];
      idx = 1 + static_cast<int>(nbr * log(mvd_r[k] / P.Dr[0]) / log(P.Dr[nbr - 1] / P.Dr[0]));
      idx = i_min(idx, nbr);
      Ef_rw = P.t_Efrw[(idx - 1) + std::size_t(nbr) * (static_cast<int>(mvd_c[k] * RK(1.E6)) - 1)];
      prr_rcw[k] = rhof[k] * P.t1_qr_qc * Ef_rw * rc[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[8]));
      prr_rcw[k] = c_min(rc[k] * odts, prr_rcw[k]);
      pnc_rcw[k] = rhof[k] * P.t1_qr_qc * Ef_rw * nc[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[8]));
      pnc_rcw[k] = c_min(nc[k] * odts, pnc_rcw[k]);
    }
    // Rain collecting aerosols, wet scavenging (MT:2003-2014)
    if (aero && L_qr[k] && mvd_r[k] > D0r) {
      Ef_ra = eff_aero(mvd_r[k], RK(0.04E-6), visco[k], rho[k], temp[k], 'r');
      lamr = RK(1.) / ilamr[k];
      pna_rca[k] = rhof[k] * P.t1_qr_qc * Ef_ra * nwfa[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[8]));
      pna_rca[k] = c_min(nwfa[k] * odts, pna_rca[k]);
      Ef_ra = eff_aero(mvd_r[k], RK(0.8E-6), visco[k], rho[k], temp[k], 'r');
      pnd_rcd[k] = rhof[k] * P.t1_qr_qc * Ef_ra * nifa[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[8]));
      pnd_rcd[k] = c_min(nifa[k] * odts, pnd_rcd[k]);
    }
  }

  // Frozen species process terms (MT:2021-2551)
  for (k = kts; k <= kte; ++k) {
    vts_boost[k] = RK(1.0);
    xDs = RK(0.0);
    if (L_qs[k]) xDs = smoc[k] / smob[k];

    tempc = temp[k] - RK(273.15);
    idx_tc = i_max(1, i_min(nint(-tempc), 45));
    idx_t = static_cast<int>((tempc - RK(2.5)) / RK(5.)) - 1;
    idx_t = i_max(1, -idx_t);
    idx_t = i_min(idx_t, ntb_t);

    if (rc[k] > r_c1) {
      idx_c = i_max(1, i_min(table_index(rc[k], P.nic2), ntb_c));
    } else {
      idx_c = 1;
    }

    idx_n = nint(RK(1.0) + double(nbc) * log(nc[k] / P.t_Nc[0]) / P.nic1);
    idx_n = i_max(1, i_min(idx_n, nbc));

    if (ri[k] > r_i1) {
      idx_i = i_max(1, i_min(table_index(ri[k], P.nii2), ntb_i));
    } else {
      idx_i = 1;
    }

    if (ni[k] > Nt_i1) {
      idx_i1 = i_max(1, i_min(table_index(ni[k], P.nii3), ntb_i1));
    } else {
      idx_i1 = 1;
    }

    if (rr[k] > r_r1) {
      idx_r = i_max(1, i_min(table_index(rr[k], P.nir2), ntb_r));
      lamr = RK(1.) / ilamr[k];
      lam_exp = lamr * mpow(P.crg[2] * P.org2 * P.org1, bm_r);
      N0_exp = P.org1 * rr[k] / am_r * mpow(lam_exp, P.cre[0]);
      idx_r1 = i_max(1, i_min(table_index(N0_exp, P.nir3), ntb_r1));
    } else {
      idx_r = 1;
      idx_r1 = ntb_r1;
    }

    if (rs[k] > r_s1) {
      idx_s = i_max(1, i_min(table_index(rs[k], P.nis2), ntb_s));
    } else {
      idx_s = 1;
    }

    if (rg[k] > r_g1) {
      idx_g = i_max(1, i_min(table_index(rg[k], P.nig2), ntb_g));
      lamg = RK(1.) / ilamg[k];
      lam_exp = lamg * mpow(P.cgg[2] * P.ogg2 * P.ogg1, bm_g);
      N0_exp = P.ogg1 * rg[k] / am_g * mpow(lam_exp, P.cge[0]);
      idx_g1 = i_max(1, i_min(table_index(N0_exp, P.nig3), ntb_g1));
    } else {
      idx_g = 1;
      idx_g1 = ntb_g1;
    }

    // Deposition/sublimation prefactor (MT:2156-2173)
    otemp = RK(1.) / temp[k];
    rvs = rho[k] * qvsi[k];
    rvs_p = rvs * otemp * (lsub * otemp * oRv - RK(1.));
    rvs_pp = rvs * (otemp * (lsub * otemp * oRv - RK(1.)) * otemp * (lsub * otemp * oRv - RK(1.)) +
                    (-RK(2.) * lsub * otemp * otemp * otemp * oRv) + otemp * otemp);
    gamsc = lsub * diffu[k] / tcond[k] * rvs_p;
    alphsc = RK(0.5) * (gamsc / (RK(1.) + gamsc)) * (gamsc / (RK(1.) + gamsc)) * rvs_pp / rvs_p * rvs / rvs_p;
    alphsc = c_max(RK(1.E-9), alphsc);
    xsat = ssati[k];
    if (fabs(xsat) < RK(1.E-9)) xsat = RK(0.);
    t1_subl = RK(4.) * PI *
              (RK(1.0) - alphsc * xsat + RK(2.) * alphsc * alphsc * xsat * xsat -
               RK(5.) * alphsc * alphsc * alphsc * xsat * xsat * xsat) /
              (RK(1.) + gamsc);

    // Snow collecting cloud water (MT:2176-2186)
    if (L_qc[k] && mvd_c[k] > D0c) {
      if (xDs > D0s) {
        idx = 1 + static_cast<int>(nbs * log(xDs / P.Ds[0]) / log(P.Ds[nbs - 1] / P.Ds[0]));
        idx = i_min(idx, nbs);
        Ef_sw = P.t_Efsw[(idx - 1) + std::size_t(nbs) * (static_cast<int>(mvd_c[k] * RK(1.E6)) - 1)];
        prs_scw[k] = rhof[k] * P.t1_qs_qc * Ef_sw * rc[k] * smoe[k];
        prs_scw[k] = c_min(rc[k] * odts, prs_scw[k]);
        pnc_scw[k] = rhof[k] * P.t1_qs_qc * Ef_sw * nc[k] * smoe[k];
        pnc_scw[k] = c_min(nc[k] * odts, pnc_scw[k]);
      }

      // Graupel collecting cloud water (MT:2189-2209)
      if (rg[k] >= r_g1 && mvd_c[k] > D0c) {
        xDg = (bm_g + mu_g + RK(1.)) * ilamg[k];
        vtg = rhof[k] * av_g * P.cgg[5] * P.ogg3 * mpow(ilamg[k], bv_g);
        stoke_g = mvd_c[k] * mvd_c[k] * vtg * rho_w / (RK(9.) * visco[k] * xDg);
        if (xDg > D0g) {
          if (stoke_g >= RK(0.4) && stoke_g <= RK(10.)) {
            Ef_gw = RK(0.55) * log10(RK(2.51) * stoke_g);
          } else if (stoke_g < RK(0.4)) {
            Ef_gw = RK(0.0);
          } else if (stoke_g > 10) {
            Ef_gw = RK(0.77);
          }
          prg_gcw[k] = rhof[k] * P.t1_qg_qc * Ef_gw * rc[k] * N0_g[k] * mpow(ilamg[k], P.cge[8]);
          pnc_gcw[k] = rhof[k] * P.t1_qg_qc * Ef_gw * nc[k] * N0_g[k] * mpow(ilamg[k], P.cge[8]);
          pnc_gcw[k] = c_min(nc[k] * odts, pnc_gcw[k]);
        }
      }
    }
    // Snow and graupel collecting aerosols, wet scavenging (MT:2212-2233)
    if (aero && rs[k] > r_s1) {
      Ef_sa = eff_aero(xDs, RK(0.04E-6), visco[k], rho[k], temp[k], 's');
      pna_sca[k] = rhof[k] * P.t1_qs_qc * Ef_sa * nwfa[k] * smoe[k];
      pna_sca[k] = c_min(nwfa[k] * odts, pna_sca[k]);
      Ef_sa = eff_aero(xDs, RK(0.8E-6), visco[k], rho[k], temp[k], 's');
      pnd_scd[k] = rhof[k] * P.t1_qs_qc * Ef_sa * nifa[k] * smoe[k];
      pnd_scd[k] = c_min(nifa[k] * odts, pnd_scd[k]);
    }
    if (aero && rg[k] > r_g1) {
      xDg = (bm_g + mu_g + RK(1.)) * ilamg[k];
      Ef_ga = eff_aero(xDg, RK(0.04E-6), visco[k], rho[k], temp[k], 'g');
      pna_gca[k] = rhof[k] * P.t1_qg_qc * Ef_ga * nwfa[k] * N0_g[k] * mpow(ilamg[k], P.cge[8]);
      pna_gca[k] = c_min(nwfa[k] * odts, pna_gca[k]);
      Ef_ga = eff_aero(xDg, RK(0.8E-6), visco[k], rho[k], temp[k], 'g');
      pnd_gcd[k] = rhof[k] * P.t1_qg_qc * Ef_ga * nifa[k] * N0_g[k] * mpow(ilamg[k], P.cge[8]);
      pnd_gcd[k] = c_min(nifa[k] * odts, pnd_gcd[k]);
    }

    // Rain collecting snow (MT:2238-2270)
    const std::size_t is = P.sr(idx_s, idx_t, idx_r1, idx_r);
    if (rr[k] >= r_r1) {
      if (rs[k] >= r_s1) {
        if (temp[k] < T_0) {
          prr_rcs[k] = -(P.tmr_racs2[is] + P.tcr_sacr2[is] + P.tmr_racs1[is] + P.tcr_sacr1[is]);
          prs_rcs[k] = P.tmr_racs2[is] + P.tcr_sacr2[is] - P.tcs_racs1[is] - P.tms_sacr1[is];
          prg_rcs[k] = P.tmr_racs1[is] + P.tcr_sacr1[is] + P.tcs_racs1[is] + P.tms_sacr1[is];
          prr_rcs[k] = c_max(-rr[k] * odts, prr_rcs[k]);
          prs_rcs[k] = c_max(-rs[k] * odts, prs_rcs[k]);
          prg_rcs[k] = c_min((rr[k] + rs[k]) * odts, prg_rcs[k]);
          pnr_rcs[k] = P.tnr_racs1[is] + P.tnr_racs2[is] + P.tnr_sacr1[is] + P.tnr_sacr2[is];
          pnr_rcs[k] = c_min(nr[k] * odts, pnr_rcs[k]);
        } else {
          prs_rcs[k] = -P.tcs_racs1[is] - P.tms_sacr1[is] + P.tmr_racs2[is] + P.tcr_sacr2[is];
          prs_rcs[k] = c_max(-rs[k] * odts, prs_rcs[k]);
          prr_rcs[k] = -prs_rcs[k];
        }
      }

      // Rain collecting graupel (MT:2275-2298)
      if (rg[k] >= r_g1) {
        const std::size_t ig = P.gr(idx_g1, idx_g, idx_r1, idx_r);
        if (temp[k] < T_0) {
          prg_rcg[k] = P.tmr_racg[ig] + P.tcr_gacr[ig];
          prg_rcg[k] = c_min(rr[k] * odts, prg_rcg[k]);
          prr_rcg[k] = -prg_rcg[k];
          pnr_rcg[k] = P.tnr_racg[ig] + P.tnr_gacr[ig];
          pnr_rcg[k] = c_min(nr[k] * odts, pnr_rcg[k]);
        } else {
          prr_rcg[k] = P.tcg_racg[ig];
          prr_rcg[k] = c_min(rg[k] * odts, prr_rcg[k]);
          prg_rcg[k] = -prr_rcg[k];
          pnr_rcg[k] = -RK(5.0) * P.tnr_gacr[ig];
        }
      }
    }

    // Processes below 0C (MT:2306-2507)
    if (temp[k] < T_0) {
      vts_boost[k] = RK(1.0);
      rate_max = (qv[k] - qvsi[k]) * rho[k] * odts * RK(0.999);

      // MT:2324-2330: DeMott dust nuclei when aerosol-aware, else 1.0 per Liter
      if (dustyIce && aero) {
        xni = ice_demott(tempc, rho[k], nifa[k]);
      } else {
        xni = RK(1.0) * RK(1000.);
      }
      if (xni > Nt_IN1) {
        idx_IN = i_max(1, i_min(table_index(xni, P.niIN2), ntb_IN));
      } else {
        idx_IN = 1;
      }

      // Freezing of water drops (MT:2348-2357)
      if (rr[k] > r_r1) {
        const std::size_t ir = P.rfz(idx_r, idx_r1, idx_tc, idx_IN);
        prg_rfz[k] = P.tpg_qrfz[ir] * odts;
        pri_rfz[k] = P.tpi_qrfz[ir] * odts;
        pni_rfz[k] = P.tni_qrfz[ir] * odts;
        pnr_rfz[k] = P.tnr_qrfz[ir] * odts;
        pnr_rfz[k] = c_min(nr[k] * odts, pnr_rfz[k]);
      } else if (rr[k] > R1 && temp[k] < HGFR) {
        pri_rfz[k] = rr[k] * odts;
        pni_rfz[k] = nr[k] * odts;
      }

      if (rc[k] > r_c1) {  // MT:2359-2368
        const std::size_t ic = P.cfz(idx_c, idx_n, idx_tc, idx_IN);
        pri_wfz[k] = P.tpi_qcfz[ic] * odts;
        pri_wfz[k] = c_min(rc[k] * odts, pri_wfz[k]);
        pni_wfz[k] = P.tni_qcfz[ic] * odts;
        pni_wfz[k] = c_min(c_min(nc[k] * odts, pri_wfz[k] / (RK(2.) * xm0i)), pni_wfz[k]);
      } else if (rc[k] > R1 && temp[k] < HGFR) {
        pri_wfz[k] = rc[k] * odts;
        pni_wfz[k] = nc[k] * odts;
      }

      // Deposition nucleation (MT:2372-2383)
      if ((ssati[k] >= RK(0.25)) || (ssatw[k] > eps && temp[k] < RK(253.15))) {
        if (dustyIce && aero) {
          xnc = ice_demott(tempc, rho[k], nifa[k]);
        } else {
          xnc = c_min(RK(250.E3), TNO * exp(ATO * (T_0 - temp[k])));
        }
        xni = ni[k] + (pni_rfz[k] + pni_wfz[k]) * dtsave;
        pni_inu[k] = RK(0.5) * (xnc - xni + fabs(xnc - xni)) * odts;
        pri_inu[k] = c_min(rate_max, xm0i * pni_inu[k]);
        pni_inu[k] = pri_inu[k] / xm0i;
      }
      // Freezing of aqueous aerosols, Koop et al. (2001) (MT:2384-2391)
      xni = smo0[k] + ni[k] + (pni_rfz[k] + pni_wfz[k] + pni_inu[k]) * dtsave;
      if (aero && homogIce && (xni <= RK(999.E3)) && (temp[k] < 238) && (ssati[k] >= RK(0.4))) {
        xnc = ice_koop(temp[k], qv[k], qvs[k], nwfa[k], dtsave);
        pni_iha[k] = xnc * odts;
        pri_iha[k] = c_min(rate_max, xm0i * RK(0.1) * pni_iha[k]);
        pni_iha[k] = pri_iha[k] / (xm0i * RK(0.1));
      }

      // Deposition/sublimation of cloud ice (MT:2398-2433)
      if (L_qi[k]) {
        lami = mpow(am_i * P.cig[1] * P.oig1 * ni[k] / ri[k], P.obmi);
        ilami = RK(1.) / lami;
        xDi = c_max(P.D0i, (bm_i + mu_i + RK(1.)) * ilami);
        xmi = am_i * mpow(xDi, bm_i);
        oxmi = RK(1.) / xmi;
        pri_ide[k] = C_cube * t1_subl * diffu[k] * ssati[k] * rvs * P.oig1 * P.cig[4] * ni[k] * ilami;

        if (pri_ide[k] < RK(0.0)) {
          pri_ide[k] = c_max(c_max(-ri[k] * odts, pri_ide[k]), rate_max);
          pni_ide[k] = pri_ide[k] * oxmi;
          pni_ide[k] = c_max(-ni[k] * odts, pni_ide[k]);
        } else {
          pri_ide[k] = c_min(pri_ide[k], rate_max);
          prs_ide[k] = (1.0 - P.tpi_ide[P.ia(idx_i, idx_i1)]) * pri_ide[k];  // 1.0D0
          pri_ide[k] = P.tpi_ide[P.ia(idx_i, idx_i1)] * pri_ide[k];
        }

        if ((idx_i == ntb_i) || (xDi > RK(5.0) * D0s)) {
          prs_iau[k] = ri[k] * RK(.99) * odts;
          pni_iau[k] = ni[k] * RK(.95) * odts;
        } else if (xDi < RK(0.1) * D0s) {
          prs_iau[k] = RK(0.);
          pni_iau[k] = RK(0.);
        } else {
          prs_iau[k] = P.tps_iaus[P.ia(idx_i, idx_i1)] * odts;
          prs_iau[k] = c_min(ri[k] * RK(.99) * odts, prs_iau[k]);
          pni_iau[k] = P.tni_iaus[P.ia(idx_i, idx_i1)] * odts;
          pni_iau[k] = c_min(ni[k] * RK(.95) * odts, pni_iau[k]);
        }
      }

      // Deposition/sublimation of snow / graupel (MT:2437-2460)
      if (L_qs[k]) {
        C_snow = C_sqrd + (tempc + RK(1.5)) * (C_cube - C_sqrd) / (-RK(30.) + RK(1.5));
        C_snow = c_max(C_sqrd, c_min(C_snow, C_cube));
        prs_sde[k] = C_snow * t1_subl * diffu[k] * ssati[k] * rvs *
                     (P.t1_qs_sd * smo1[k] + P.t2_qs_sd * rhof2[k] * vsc2[k] * smof[k]);
        if (prs_sde[k] < RK(0.)) {
          prs_sde[k] = c_max(c_max(-rs[k] * odts, prs_sde[k]), rate_max);
        } else {
          prs_sde[k] = c_min(prs_sde[k], rate_max);
        }
      }

      if (L_qg[k] && ssati[k] < -eps) {
        prg_gde[k] = C_cube * t1_subl * diffu[k] * ssati[k] * rvs * N0_g[k] *
                     (P.t1_qg_sd * mpow(ilamg[k], P.cge[9]) + P.t2_qg_sd * vsc2[k] * rhof2[k] * mpow(ilamg[k], P.cge[10]));
        if (prg_gde[k] < RK(0.)) {
          prg_gde[k] = c_max(c_max(-rg[k] * odts, prg_gde[k]), rate_max);
        } else {
          prg_gde[k] = c_min(prg_gde[k], rate_max);
        }
      }

      // Snow collecting cloud ice, rain collecting cloud ice (MT:2463-2482)
      if (L_qi[k]) {
        lami = mpow(am_i * P.cig[1] * P.oig1 * ni[k] / ri[k], P.obmi);
        ilami = RK(1.) / lami;
        xDi = c_max(P.D0i, (bm_i + mu_i + RK(1.)) * ilami);
        xmi = am_i * mpow(xDi, bm_i);
        oxmi = RK(1.) / xmi;
        if (rs[k] >= r_s1) {
          prs_sci[k] = P.t1_qs_qi * rhof[k] * Ef_si * ri[k] * smoe[k];
          pni_sci[k] = prs_sci[k] * oxmi;
        }

        if (rr[k] >= r_r1 && mvd_r[k] > RK(4.) * xDi) {
          lamr = RK(1.) / ilamr[k];
          pri_rci[k] = rhof[k] * P.t1_qr_qi * Ef_ri * ri[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[8]));
          pnr_rci[k] = rhof[k] * P.t1_qr_qi * Ef_ri * ni[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[8]));
          pni_rci[k] = pri_rci[k] * oxmi;
          prr_rci[k] = rhof[k] * P.t2_qr_qi * Ef_ri * ni[k] * N0_r[k] * (mpow(lamr + fv_r, -P.cre[7]));
          prr_rci[k] = c_min(rr[k] * odts, prr_rci[k]);
          prg_rci[k] = pri_rci[k] + prr_rci[k];
        }
      }

      // Hallett-Mossop (MT:2485-2498)
      if (prg_gcw[k] > eps && tempc > -RK(8.0)) {
        tf = RK(0.);
        if (tempc >= -RK(5.0) && tempc < -RK(3.0)) {
          tf = RK(0.5) * (-RK(3.0) - tempc);
        } else if (tempc > -RK(8.0) && tempc < -RK(5.0)) {
          tf = RK(0.33333333) * (RK(8.0) + tempc);
        }
        pni_ihm[k] = RK(3.5E8) * tf * prg_gcw[k];
        pri_ihm[k] = xm0i * pni_ihm[k];
        prs_ihm[k] = prs_scw[k] / (prs_scw[k] + prg_gcw[k]) * pri_ihm[k];
        prg_ihm[k] = prg_gcw[k] / (prs_scw[k] + prg_gcw[k]) * pri_ihm[k];
      }

      // Rimed snow into graupel (MT:2504-2511)
      if (prs_scw[k] > RK(2.0) * prs_sde[k] && prs_sde[k] > eps) {
        r_frac = c_min(30.0, prs_scw[k] / prs_sde[k]);  // 30.0D0
        g_frac = c_min(RK(0.95), RK(0.15) + (r_frac - RK(2.)) * RK(.028));
        vts_boost[k] = c_min(RK(1.5), RK(1.1) + (r_frac - RK(2.)) * RK(.014));
        prg_scw[k] = g_frac * prs_scw[k];
        prs_scw[k] = (RK(1.) - g_frac) * prs_scw[k];
      }

    } else {
      // Melting and sublimation of snow and graupel (MT:2517-2560)
      if (L_qs[k]) {
        prr_sml[k] = (tempc * tcond[k] - lvap0 * diffu[k] * delQvs[k]) *
                     (P.t1_qs_me * smo1[k] + P.t2_qs_me * rhof2[k] * vsc2[k] * smof[k]);
        if (prr_sml[k] > RK(0.)) {
          prr_sml[k] = prr_sml[k] + RK(4218.) * olfus * tempc * (prr_rcs[k] + prs_scw[k]);
        }
        prr_sml[k] = c_min(rs[k] * odts, c_max(0.0, prr_sml[k]));  // 0.D0
        pnr_sml[k] = smo0[k] / rs[k] * prr_sml[k] * mpow(RK(10.0), -RK(0.25) * tempc);
        pnr_sml[k] = c_min(smo0[k] * odts, pnr_sml[k]);

        if (ssati[k] < RK(0.)) {
          prs_sde[k] = C_cube * t1_subl * diffu[k] * ssati[k] * rvs *
                       (P.t1_qs_sd * smo1[k] + P.t2_qs_sd * rhof2[k] * vsc2[k] * smof[k]);
          prs_sde[k] = c_max(-rs[k] * odts, prs_sde[k]);
        }
      }

      if (L_qg[k]) {
        prr_gml[k] = (tempc * tcond[k] - lvap0 * diffu[k] * delQvs[k]) * N0_g[k] *
                     (P.t1_qg_me * mpow(ilamg[k], P.cge[9]) + P.t2_qg_me * rhof2[k] * vsc2[k] * mpow(ilamg[k], P.cge[10]));
        prr_gml[k] = c_min(rg[k] * odts, c_max(0.0, prr_gml[k]));  // 0.D0
        pnr_gml[k] = N0_g[k] * P.cgg[1] * mpow(ilamg[k], P.cge[1]) / rg[k] * prr_gml[k] * mpow(RK(10.0), -RK(0.5) * tempc);

        if (ssati[k] < RK(0.)) {
          prg_gde[k] = C_cube * t1_subl * diffu[k] * ssati[k] * rvs * N0_g[k] *
                       (P.t1_qg_sd * mpow(ilamg[k], P.cge[9]) + P.t2_qg_sd * vsc2[k] * rhof2[k] * mpow(ilamg[k], P.cge[10]));
          prg_gde[k] = c_max(-rg[k] * odts, prg_gde[k]);
        }
      }

      if (dt > RK(120.)) {  // MT:2555-2559
        prr_rcw[k] = prr_rcw[k] + prs_scw[k] + prg_gcw[k];
        prs_scw[k] = RK(0.);
        prg_gcw[k] = RK(0.);
      }
    }
  }

  // Ensure we do not deplete more hydrometeor species than exists (MT:2569-2662)
  for (k = kts; k <= kte; ++k) {
    sump = pri_inu[k] + pri_ide[k] + prs_ide[k] + prs_sde[k] + prg_gde[k] + pri_iha[k];
    rate_max = (qv[k] - qvsi[k]) * rho[k] * odts * RK(0.999);
    if ((sump > eps && sump > rate_max) || (sump < -eps && sump < rate_max)) {
      ratio = rate_max / sump;
      pri_inu[k] = pri_inu[k] * ratio;
      pri_ide[k] = pri_ide[k] * ratio;
      pni_ide[k] = pni_ide[k] * ratio;
      prs_ide[k] = prs_ide[k] * ratio;
      prs_sde[k] = prs_sde[k] * ratio;
      prg_gde[k] = prg_gde[k] * ratio;
      pri_iha[k] = pri_iha[k] * ratio;
    }

    sump = -prr_wau[k] - pri_wfz[k] - prr_rcw[k] - prs_scw[k] - prg_scw[k] - prg_gcw[k];
    rate_max = -rc[k] * odts;
    if (sump < rate_max && L_qc[k]) {
      ratio = rate_max / sump;
      prr_wau[k] = prr_wau[k] * ratio;
      pri_wfz[k] = pri_wfz[k] * ratio;
      prr_rcw[k] = prr_rcw[k] * ratio;
      prs_scw[k] = prs_scw[k] * ratio;
      prg_scw[k] = prg_scw[k] * ratio;
      prg_gcw[k] = prg_gcw[k] * ratio;
    }

    sump = pri_ide[k] - prs_iau[k] - prs_sci[k] - pri_rci[k];
    rate_max = -ri[k] * odts;
    if (sump < rate_max && L_qi[k]) {
      ratio = rate_max / sump;
      pri_ide[k] = pri_ide[k] * ratio;
      prs_iau[k] = prs_iau[k] * ratio;
      prs_sci[k] = prs_sci[k] * ratio;
      pri_rci[k] = pri_rci[k] * ratio;
    }

    sump = -prg_rfz[k] - pri_rfz[k] - prr_rci[k] + prr_rcs[k] + prr_rcg[k];
    rate_max = -rr[k] * odts;
    if (sump < rate_max && L_qr[k]) {
      ratio = rate_max / sump;
      prg_rfz[k] = prg_rfz[k] * ratio;
      pri_rfz[k] = pri_rfz[k] * ratio;
      prr_rci[k] = prr_rci[k] * ratio;
      prr_rcs[k] = prr_rcs[k] * ratio;
      prr_rcg[k] = prr_rcg[k] * ratio;
    }

    sump = prs_sde[k] - prs_ihm[k] - prr_sml[k] + prs_rcs[k];
    rate_max = -rs[k] * odts;
    if (sump < rate_max && L_qs[k]) {
      ratio = rate_max / sump;
      prs_sde[k] = prs_sde[k] * ratio;
      prs_ihm[k] = prs_ihm[k] * ratio;
      prr_sml[k] = prr_sml[k] * ratio;
      prs_rcs[k] = prs_rcs[k] * ratio;
    }

    sump = prg_gde[k] - prg_ihm[k] - prr_gml[k] + prg_rcg[k];
    rate_max = -rg[k] * odts;
    if (sump < rate_max && L_qg[k]) {
      ratio = rate_max / sump;
      prg_gde[k] = prg_gde[k] * ratio;
      prg_ihm[k] = prg_ihm[k] * ratio;
      prr_gml[k] = prr_gml[k] * ratio;
      prg_rcg[k] = prg_rcg[k] * ratio;
    }

    pri_ihm[k] = prs_ihm[k] + prg_ihm[k];
    ratio = c_min(fabs(prr_rcg[k]), fabs(prg_rcg[k]));
    prr_rcg[k] = ratio * std::copysign(RK(1.0), RK(prr_rcg[k]));  // SIGN(1.0, SNGL(prr_rcg(k)))
    prg_rcg[k] = -prr_rcg[k];
    if (temp[k] > T_0) {
      ratio = c_min(fabs(prr_rcs[k]), fabs(prs_rcs[k]));
      prr_rcs[k] = ratio * std::copysign(RK(1.0), RK(prr_rcs[k]));
      prs_rcs[k] = -prr_rcs[k];
    }
  }

  // Tendencies (MT:2668-2841)
  for (k = kts; k <= kte; ++k) {
    orho = RK(1.) / rho[k];
    lfus2 = lsub - lvap[k];

    if (aero) {  // MT:2678-2689
      nwfaten[k] = nwfaten[k] - (pna_rca[k] + pna_sca[k] + pna_gca[k] + pni_iha[k]) * orho;
      nifaten[k] = nifaten[k] - (pnd_rcd[k] + pnd_scd[k] + pnd_gcd[k]) * orho;
      if (dustyIce) {
        nifaten[k] = nifaten[k] - pni_inu[k] * orho;
      } else {
        nifaten[k] = RK(0.);
      }
    }

    qvten[k] = qvten[k] + (-pri_inu[k] - pri_iha[k] - pri_ide[k] - prs_ide[k] - prs_sde[k] - prg_gde[k]) * orho;

    qcten[k] = qcten[k] + (-prr_wau[k] - pri_wfz[k] - prr_rcw[k] - prs_scw[k] - prg_scw[k] - prg_gcw[k]) * orho;

    ncten[k] = ncten[k] + (-pnc_wau[k] - pnc_rcw[k] - pni_wfz[k] - pnc_scw[k] - pnc_gcw[k]) * orho;

    xrc = c_max(R1, (qc1d[k] + qcten[k] * dtsave) * rho[k]);
    xnc = c_max(RK(2.), (nc1d[k] + ncten[k] * dtsave) * rho[k]);
    if (xrc > R1) {
      nu_c = i_min(15, nint(RK(1000.E6) / xnc) + 2);
      lamc = mpow(xnc * am_r * P.CCG(2, nu_c) * P.ocg1[nu_c - 1] / rc[k], P.obmr);
      xDc = (bm_r + nu_c + RK(1.)) / lamc;
      if (xDc < D0c) {
        lamc = P.CCE(2, nu_c) / D0c;
        xnc = P.CCG(1, nu_c) * P.ocg2[nu_c - 1] * xrc / am_r * mpow(lamc, bm_r);
        ncten[k] = (xnc - nc1d[k] * rho[k]) * odts * orho;
      } else if (xDc > D0r * RK(2.)) {
        lamc = P.CCE(2, nu_c) / (D0r * RK(2.));
        xnc = P.CCG(1, nu_c) * P.ocg2[nu_c - 1] * xrc / am_r * mpow(lamc, bm_r);
        ncten[k] = (xnc - nc1d[k] * rho[k]) * odts * orho;
      }
    } else {
      ncten[k] = -nc1d[k] * odts;
    }
    xnc = c_max(RK(0.), (nc1d[k] + ncten[k] * dtsave) * rho[k]);
    if (xnc > Nt_c_max) ncten[k] = (Nt_c_max - nc1d[k] * rho[k]) * odts * orho;

    qiten[k] = qiten[k] + (pri_inu[k] + pri_iha[k] + pri_ihm[k] + pri_wfz[k] + pri_rfz[k] + pri_ide[k] -
                           prs_iau[k] - prs_sci[k] - pri_rci[k]) *
                              orho;

    niten[k] = niten[k] + (pni_inu[k] + pni_iha[k] + pni_ihm[k] + pni_wfz[k] + pni_rfz[k] + pni_ide[k] -
                           pni_iau[k] - pni_sci[k] - pni_rci[k]) *
                              orho;

    xri = c_max(R1, (qi1d[k] + qiten[k] * dtsave) * rho[k]);
    xni = c_max(R2, (ni1d[k] + niten[k] * dtsave) * rho[k]);
    if (xri > R1) {
      lami = mpow(am_i * P.cig[1] * P.oig1 * xni / xri, P.obmi);
      ilami = RK(1.) / lami;
      xDi = (bm_i + mu_i + RK(1.)) * ilami;
      if (xDi < RK(5.E-6)) {
        lami = P.cie[1] / RK(5.E-6);
        xni = c_min(9999.E3, P.cig[0] * P.oig2 * xri / am_i * mpow(lami, bm_i));  // 9999.D3
        niten[k] = (xni - ni1d[k] * rho[k]) * odts * orho;
      } else if (xDi > RK(300.E-6)) {
        lami = P.cie[1] / RK(300.E-6);
        xni = P.cig[0] * P.oig2 * xri / am_i * mpow(lami, bm_i);
        niten[k] = (xni - ni1d[k] * rho[k]) * odts * orho;
      }
    } else {
      niten[k] = -ni1d[k] * odts;
    }
    xni = c_max(RK(0.), (ni1d[k] + niten[k] * dtsave) * rho[k]);
    if (xni > RK(9999.E3)) niten[k] = (RK(9999.E3) - ni1d[k] * rho[k]) * odts * orho;

    qrten[k] = qrten[k] + (prr_wau[k] + prr_rcw[k] + prr_sml[k] + prr_gml[k] + prr_rcs[k] + prr_rcg[k] -
                           prg_rfz[k] - pri_rfz[k] - prr_rci[k]) *
                              orho;

    nrten[k] = nrten[k] + (pnr_wau[k] + pnr_sml[k] + pnr_gml[k] -
                           (pnr_rfz[k] + pnr_rcr[k] + pnr_rcg[k] + pnr_rcs[k] + pnr_rci[k] + pni_rfz[k])) *
                              orho;

    xrr = c_max(R1, (qr1d[k] + qrten[k] * dtsave) * rho[k]);
    xnr = c_max(R2, (nr1d[k] + nrten[k] * dtsave) * rho[k]);
    if (xrr > R1) {
      lamr = mpow(am_r * P.crg[2] * P.org2 * xnr / xrr, P.obmr);
      mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) / lamr;
      if (mvd_r[k] > RK(2.5E-3)) {
        mvd_r[k] = RK(2.5E-3);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        xnr = P.crg[1] * P.org3 * xrr * mpow(lamr, bm_r) / am_r;
        nrten[k] = (xnr - nr1d[k] * rho[k]) * odts * orho;
      } else if (mvd_r[k] < D0r * RK(0.75)) {
        mvd_r[k] = D0r * RK(0.75);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        xnr = P.crg[1] * P.org3 * xrr * mpow(lamr, bm_r) / am_r;
        nrten[k] = (xnr - nr1d[k] * rho[k]) * odts * orho;
      }
    } else {
      qrten[k] = -qr1d[k] * odts;
      nrten[k] = -nr1d[k] * odts;
    }

    qsten[k] = qsten[k] + (prs_iau[k] + prs_sde[k] + prs_sci[k] + prs_scw[k] + prs_rcs[k] + prs_ide[k] -
                           prs_ihm[k] - prr_sml[k]) *
                              orho;

    qgten[k] = qgten[k] + (prg_scw[k] + prg_rfz[k] + prg_gde[k] + prg_rcg[k] + prg_gcw[k] + prg_rci[k] +
                           prg_rcs[k] - prg_ihm[k] - prr_gml[k]) *
                              orho;

    if (temp[k] < T_0) {
      tten[k] = tten[k] + (lsub * ocp[k] *
                               (pri_inu[k] + pri_ide[k] + prs_ide[k] + prs_sde[k] + prg_gde[k] + pri_iha[k]) +
                           lfus2 * ocp[k] *
                               (pri_wfz[k] + pri_rfz[k] + prg_rfz[k] + prs_scw[k] + prg_scw[k] + prg_gcw[k] +
                                prg_rcs[k] + prs_rcs[k] + prr_rci[k] + prg_rcg[k])) *
                              orho * (1 - IFDRY);
    } else {
      tten[k] = tten[k] + (lfus * ocp[k] * (-prr_sml[k] - prr_gml[k] - prr_rcg[k] - prr_rcs[k]) +
                           lsub * ocp[k] * (prs_sde[k] + prg_gde[k])) *
                              orho * (1 - IFDRY);
    }
  }

  // Update variables for TAU+1 before condensation & sedimention (MT:2847-2871)
  for (k = kts; k <= kte; ++k) {
    temp[k] = t1d[k] + dt * tten[k];
    otemp = RK(1.) / temp[k];
    tempc = temp[k] - RK(273.15);
    qv[k] = c_max(RK(1.E-10), qv1d[k] + dt * qvten[k]);
    rho[k] = RK(0.622) * pres[k] / (R * temp[k] * (qv[k] + RK(0.622)));
    rhof[k] = sqrt(rho_not / rho[k]);
    rhof2[k] = sqrt(rhof[k]);
    qvs[k] = rslf(pres[k], temp[k]);
    ssatw[k] = qv[k] / qvs[k] - RK(1.);
    if (fabs(ssatw[k]) < eps) ssatw[k] = RK(0.0);
    diffu[k] = RK(2.11E-5) * mpow(temp[k] / RK(273.15), RK(1.94)) * (RK(101325.) / pres[k]);
    if (tempc >= RK(0.0)) {
      visco[k] = (RK(1.718) + RK(0.0049) * tempc) * RK(1.0E-5);
    } else {
      visco[k] = (RK(1.718) + RK(0.0049) * tempc - RK(1.2E-5) * tempc * tempc) * RK(1.0E-5);
    }
    vsc2[k] = sqrt(rho[k] / visco[k]);
    lvap[k] = lvap0 + (RK(2106.0) - RK(4218.0)) * tempc;
    tcond[k] = (RK(5.69) + RK(0.0168) * tempc) * RK(1.0E-5) * RK(418.936);
    ocp[k] = RK(1.) / (Cp * (RK(1.) + RK(0.887) * qv[k]));
    lvt2[k] = lvap[k] * lvap[k] * ocp[k] * oRv * otemp * otemp;
    nwfa[k] = c_max(RK(11.1E6), (nwfa1d[k] + nwfaten[k] * dt) * rho[k]);  // MT:2864 (read by activ_ncloud only)
  }

  for (k = kts; k <= kte; ++k) {  // MT:2873-2935
    if ((qc1d[k] + qcten[k] * dt) > R1) {
      rc[k] = (qc1d[k] + qcten[k] * dt) * rho[k];
      nc[k] = c_max(RK(2.), c_min((nc1d[k] + ncten[k] * dt) * rho[k], Nt_c_max));
      if (!aero) nc[k] = Nt_c;
      L_qc[k] = true;
    } else {
      rc[k] = R1;
      nc[k] = RK(2.);
      L_qc[k] = false;
    }

    if ((qi1d[k] + qiten[k] * dt) > R1) {
      ri[k] = (qi1d[k] + qiten[k] * dt) * rho[k];
      ni[k] = c_max(R2, (ni1d[k] + niten[k] * dt) * rho[k]);
      L_qi[k] = true;
    } else {
      ri[k] = R1;
      ni[k] = R2;
      L_qi[k] = false;
    }

    if ((qr1d[k] + qrten[k] * dt) > R1) {
      rr[k] = (qr1d[k] + qrten[k] * dt) * rho[k];
      nr[k] = c_max(R2, (nr1d[k] + nrten[k] * dt) * rho[k]);
      L_qr[k] = true;
      lamr = mpow(am_r * P.crg[2] * P.org2 * nr[k] / rr[k], P.obmr);
      mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) / lamr;
      if (mvd_r[k] > RK(2.5E-3)) {
        mvd_r[k] = RK(2.5E-3);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        nr[k] = P.crg[1] * P.org3 * rr[k] * mpow(lamr, bm_r) / am_r;
      } else if (mvd_r[k] < D0r * RK(0.75)) {
        mvd_r[k] = D0r * RK(0.75);
        lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
        nr[k] = P.crg[1] * P.org3 * rr[k] * mpow(lamr, bm_r) / am_r;
      }
    } else {
      rr[k] = R1;
      nr[k] = R2;
      L_qr[k] = false;
    }

    if ((qs1d[k] + qsten[k] * dt) > R1) {
      rs[k] = (qs1d[k] + qsten[k] * dt) * rho[k];
      L_qs[k] = true;
    } else {
      rs[k] = R1;
      L_qs[k] = false;
    }

    if ((qg1d[k] + qgten[k] * dt) > R1) {
      rg[k] = (qg1d[k] + qgten[k] * dt) * rho[k];
      L_qg[k] = true;
    } else {
      rg[k] = R1;
      L_qg[k] = false;
    }
  }

  // Snow moments and graupel / rain intercepts again (MT:2941-3025)
  for (k = kts; k <= kte; ++k) {
    smo2[k] = RK(0.);
    smob[k] = RK(0.);
    smoc[k] = RK(0.);
    smod[k] = RK(0.);
  }
  for (k = kts; k <= kte; ++k) {
    if (!L_qs[k]) continue;
    tc0 = c_min(-RK(0.1), temp[k] - RK(273.15));
    smob[k] = rs[k] * P.oams;
    smo2[k] = smob[k];
    smoc[k] = snow_moment(tc0, P.cse[0], smo2[k]);   // bm_s+1 (MT:2971-2981)
    smod[k] = snow_moment(tc0, P.cse[13], smo2[k]);  // bm_s+bv_s (MT:2984-2994)
  }

  N0_min = gonv_max;  // MT:3001-3017
  k_0 = kts;
  for (k = kte; k >= kts; --k)
    if (temp[k] >= RK(270.65)) k_0 = i_max(k_0, k);
  for (k = kte; k >= kts; --k) {
    if (k > k_0 && L_qr[k] && mvd_r[k] > RK(100.E-6)) {
      xslw1 = RK(4.01) + log10(mvd_r[k]);
    } else {
      xslw1 = RK(0.01);
    }
    ygra1 = RK(4.31) + log10(c_max(RK(5.E-5), rg[k]));
    zans1 = RK(3.1) + (RK(100.) / (RK(300.) * xslw1 * ygra1 / (RK(10.) / xslw1 + RK(1.) + RK(0.25) * ygra1) + RK(30.) + RK(10.) * ygra1));
    N0_exp = mpow(RK(10.), zans1);
    N0_exp = c_max(gonv_min, c_min(N0_exp, gonv_max));
    N0_min = c_min(N0_exp, N0_min);
    N0_exp = N0_min;
    lam_exp = mpow(N0_exp * am_g * P.cgg[0] / rg[k], P.oge1);
    lamg = lam_exp * mpow(P.cgg[2] * P.ogg2 * P.ogg1, P.obmg);
    ilamg[k] = RK(1.) / lamg;
    N0_g[k] = N0_exp / (P.cgg[1] * lam_exp) * mpow(lamg, P.cge[1]);
  }

  for (k = kte; k >= kts; --k) {  // MT:3020-3025, _ZGVbN2vv_pow (MT:3021, 3024)
    const int li = kte - k, ln = kte - kts + 1;
    lamr = kpow(am_r * P.crg[2] * P.org2 * nr[k] / rr[k], P.obmr, li, ln);
    ilamr[k] = RK(1.) / lamr;
    mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) / lamr;
    N0_r[k] = nr[k] * P.org2 * kpow(lamr, double(P.cre[1]), li, ln);  // lamr**cre(2): DOUBLE ** REAL
  }

  // Cloud water condensation and evaporation (MT:3035-3130)
  for (k = kts; k <= kte; ++k) {
    orho = RK(1.) / rho[k];
    if ((ssatw[k] > eps) || (ssatw[k] < -eps && L_qc[k])) {
      clap = (qv[k] - qvs[k]) / (RK(1.) + lvt2[k] * qvs[k]);
      for (n = 1; n <= 3; ++n) {
        fcd = qvs[k] * exp(lvt2[k] * clap) - qv[k] + clap;
        dfcd = qvs[k] * lvt2[k] * exp(lvt2[k] * clap) + RK(1.);
        clap = clap - fcd / dfcd;
      }
      xrc = rc[k] + clap * rho[k];
      xnc = RK(0.);
      if (xrc > R1) {
        prw_vcd[k] = clap * odt;
        if (clap > eps) {
          if (aero) {
            xnc = c_max(RK(2.), activ_ncloud(P, temp[k], w1d[k], nwfa[k]));
          } else {
            xnc = Nt_c;
          }
          pnc_wcd[k] = RK(0.5) * (xnc - nc[k] + fabs(xnc - nc[k])) * odts * orho;
        } else if (clap < -eps && ssatw[k] < -RK(1.E-6) && aero) {  // MT:3058-3105
          tempc = temp[k] - RK(273.15);
          otemp = RK(1.) / temp[k];
          rvs = rho[k] * qvs[k];
          rvs_p = rvs * otemp * (lvap[k] * otemp * oRv - RK(1.));
          rvs_pp = rvs * (otemp * (lvap[k] * otemp * oRv - RK(1.)) * otemp * (lvap[k] * otemp * oRv - RK(1.)) +
                          (-RK(2.) * lvap[k] * otemp * otemp * otemp * oRv) + otemp * otemp);
          gamsc = lvap[k] * diffu[k] / tcond[k] * rvs_p;
          alphsc = RK(0.5) * (gamsc / (RK(1.) + gamsc)) * (gamsc / (RK(1.) + gamsc)) * rvs_pp / rvs_p * rvs / rvs_p;
          alphsc = c_max(RK(1.E-9), alphsc);
          xsat = ssatw[k];
          if (fabs(xsat) < RK(1.E-9)) xsat = RK(0.);
          t1_evap = RK(2.) * PI *
                    (RK(1.0) - alphsc * xsat + RK(2.) * alphsc * alphsc * xsat * xsat -
                     RK(5.) * alphsc * alphsc * alphsc * xsat * xsat * xsat) /
                    (RK(1.) + gamsc);
          Dc_star = sqrt(-(2.0 * dt * t1_evap / (RK(2.) * PI) * RK(4.) * diffu[k] * ssatw[k] * rvs / rho_w));  // -2.D0*DT*..: double
          idx_d = i_max(1, i_min(static_cast<int>(RK(1.E6) * Dc_star), nbc));
          idx_n = nint(RK(1.0) + double(nbc) * log(nc[k] / P.t_Nc[0]) / P.nic1);
          idx_n = i_max(1, i_min(idx_n, nbc));
          if (rc[k] > r_c1) {
            idx_c = i_max(1, i_min(table_index(rc[k], P.nic2), ntb_c));
          } else {
            idx_c = 1;
          }
          prw_vcd[k] = c_max(-rc[k] * RK(0.99) * orho * odt, prw_vcd[k]);
          pnc_wcd[k] = c_max(-nc[k] * RK(0.99) * orho * odt, -P.tnc_wev[P.ev(idx_d, idx_c, idx_n)] * orho * odt);
        }
      } else {
        prw_vcd[k] = -rc[k] * orho * odt;
        pnc_wcd[k] = -nc[k] * orho * odt;
      }

      qvten[k] = qvten[k] - prw_vcd[k];
      qcten[k] = qcten[k] + prw_vcd[k];
      ncten[k] = ncten[k] + pnc_wcd[k];
      nwfaten[k] = nwfaten[k] - pnc_wcd[k];
      tten[k] = tten[k] + lvap[k] * ocp[k] * prw_vcd[k] * (1 - IFDRY);
      rc[k] = c_max(R1, (qc1d[k] + dt * qcten[k]) * rho[k]);
      if (rc[k] == R1) L_qc[k] = false;
      nc[k] = c_max(RK(2.), c_min((nc1d[k] + ncten[k] * dt) * rho[k], Nt_c_max));
      if (!aero) nc[k] = Nt_c;
      qv[k] = c_max(RK(1.E-10), qv1d[k] + dt * qvten[k]);
      temp[k] = t1d[k] + dt * tten[k];
      rho[k] = RK(0.622) * pres[k] / (R * temp[k] * (qv[k] + RK(0.622)));
      qvs[k] = rslf(pres[k], temp[k]);
      ssatw[k] = qv[k] / qvs[k] - RK(1.);
    }
  }

  // Rain evaporation (MT:3136-3209)
  for (k = kts; k <= kte; ++k) {
    if ((ssatw[k] < -eps) && L_qr[k] && (!(prw_vcd[k] > RK(0.)))) {
      tempc = temp[k] - RK(273.15);
      otemp = RK(1.) / temp[k];
      orho = RK(1.) / rho[k];
      rhof[k] = sqrt(rho_not * orho);
      rhof2[k] = sqrt(rhof[k]);
      diffu[k] = RK(2.11E-5) * mpow(temp[k] / RK(273.15), RK(1.94)) * (RK(101325.) / pres[k]);
      if (tempc >= RK(0.0)) {
        visco[k] = (RK(1.718) + RK(0.0049) * tempc) * RK(1.0E-5);
      } else {
        visco[k] = (RK(1.718) + RK(0.0049) * tempc - RK(1.2E-5) * tempc * tempc) * RK(1.0E-5);
      }
      vsc2[k] = sqrt(rho[k] / visco[k]);
      lvap[k] = lvap0 + (RK(2106.0) - RK(4218.0)) * tempc;
      tcond[k] = (RK(5.69) + RK(0.0168) * tempc) * RK(1.0E-5) * RK(418.936);
      ocp[k] = RK(1.) / (Cp * (RK(1.) + RK(0.887) * qv[k]));

      rvs = rho[k] * qvs[k];
      rvs_p = rvs * otemp * (lvap[k] * otemp * oRv - RK(1.));
      rvs_pp = rvs * (otemp * (lvap[k] * otemp * oRv - RK(1.)) * otemp * (lvap[k] * otemp * oRv - RK(1.)) +
                      (-RK(2.) * lvap[k] * otemp * otemp * otemp * oRv) + otemp * otemp);
      gamsc = lvap[k] * diffu[k] / tcond[k] * rvs_p;
      alphsc = RK(0.5) * (gamsc / (RK(1.) + gamsc)) * (gamsc / (RK(1.) + gamsc)) * rvs_pp / rvs_p * rvs / rvs_p;
      alphsc = c_max(RK(1.E-9), alphsc);
      xsat = c_min(-RK(1.E-9), ssatw[k]);
      t1_evap = RK(2.) * PI *
                (RK(1.0) - alphsc * xsat + RK(2.) * alphsc * alphsc * xsat * xsat -
                 RK(5.) * alphsc * alphsc * alphsc * xsat * xsat * xsat) /
                (RK(1.) + gamsc);

      lamr = RK(1.) / ilamr[k];
      if (qv[k] / qvs[k] < RK(0.95) && rr[k] * orho <= RK(1.E-8)) {
        prv_rev[k] = rr[k] * orho * odts;
      } else {
        prv_rev[k] = t1_evap * diffu[k] * (-ssatw[k]) * N0_r[k] * rvs *
                     (P.t1_qr_ev * mpow(ilamr[k], P.cre[9]) +
                      P.t2_qr_ev * vsc2[k] * rhof2[k] * (mpow(lamr + RK(0.5) * fv_r, -P.cre[10])));
        rate_max = c_min((rr[k] * orho * odts), (qvs[k] - qv[k]) * odts);
        prv_rev[k] = c_min(rate_max, prv_rev[k] * orho);

        if (prr_gml[k] > RK(0.0)) {
          eva_factor = c_min(RK(1.0), RK(0.01) + (RK(0.99) - RK(0.01)) * (tempc / RK(20.0)));
          prv_rev[k] = prv_rev[k] * eva_factor;
        }
      }

      pnr_rev[k] = c_min(nr[k] * RK(0.99) * orho * odts, prv_rev[k] * nr[k] / rr[k]);

      qrten[k] = qrten[k] - prv_rev[k];
      qvten[k] = qvten[k] + prv_rev[k];
      nrten[k] = nrten[k] - pnr_rev[k];
      nwfaten[k] = nwfaten[k] + pnr_rev[k];
      tten[k] = tten[k] - lvap[k] * ocp[k] * prv_rev[k] * (1 - IFDRY);

      rr[k] = c_max(R1, (qr1d[k] + dt * qrten[k]) * rho[k]);
      qv[k] = c_max(RK(1.E-10), qv1d[k] + dt * qvten[k]);
      nr[k] = c_max(R2, (nr1d[k] + dt * nrten[k]) * rho[k]);
      temp[k] = t1d[k] + dt * tten[k];
      rho[k] = RK(0.622) * pres[k] / (R * temp[k] * (qv[k] + RK(0.622)));
    }
  }
  for (k = kts; k <= kte; ++k) {  // MT:3210-3217
    evapprod[k] = prv_rev[k] - (c_min(zeroD0, prs_sde[k]) + c_min(zeroD0, prg_gde[k]));
    rainprod[k] = prr_wau[k] + prr_rcw[k] + prs_scw[k] + prg_scw[k] + prs_iau[k] + prg_gcw[k] + prs_sci[k] +
                  pri_rci[k];
  }

  // Fall speeds and the number of sedimentation sub-steps (MT:3227-3424)
  nstep = 0;
  for (int i = 1; i <= 5; ++i) {
    onstep[i] = RK(1.0);
    ksed1[i] = 1;
  }
  for (k = kte + 1; k >= kts; --k) {
    vtrk[k] = RK(0.); vtnrk[k] = RK(0.); vtik[k] = RK(0.); vtnik[k] = RK(0.); vtsk[k] = RK(0.); vtgk[k] = RK(0.); vtck[k] = RK(0.);
    vtnck[k] = RK(0.);
  }

  auto any = [&](const ::cppmpas::ColRef<bool>& L) {
    for (int kk = kts; kk <= kte; ++kk)
      if (L[kk]) return true;
    return false;
  };

  if (any(L_qr)) {  // MT:3243-3274; MT:3251's two pows paired in one _ZGVbN2vv_pow (double build; FP32: scalar)
    for (k = kte; k >= kts; --k) {
      vtr = RK(0.);
      rhof[k] = sqrt(rho_not / rho[k]);
      if (rr[k] > R1) {
        lamr = mpow(am_r * P.crg[2] * P.org2 * nr[k] / rr[k], P.obmr);
        vtr = rhof[k] * av_r * P.crg[5] * P.org3 * mpow(lamr, P.cre[2]) *
              (kpow(lamr + fv_r, double(-P.cre[5]), 0, 2));
        vtrk[k] = vtr;
        vtr = rhof[k] * av_r * P.crg[6] / P.crg[11] * mpow(lamr, P.cre[11]) *
              (kpow(lamr + fv_r, double(-P.cre[6]), 0, 2));
        vtnrk[k] = vtr;
      } else {
        vtrk[k] = vtrk[k + 1];
        vtnrk[k] = vtnrk[k + 1];
      }

      if (c_max(vtrk[k], vtnrk[k]) > RK(1.E-3)) {
        ksed1[1] = i_max(ksed1[1], k);
        delta_tp = dzq[k] / (c_max(vtrk[k], vtnrk[k]));
        nstep = i_max(nstep, static_cast<int>(dt / delta_tp + RK(1.)));
      }
    }
    if (ksed1[1] == kte) ksed1[1] = kte - 1;
    if (nstep > 0) onstep[1] = RK(1.) / RK(nstep);
  }

  if (any(L_qc)) {  // MT:3277-3299
    hgt_agl = RK(0.);
    for (k = kts; k <= kte - 1; ++k) {
      if (rc[k] > R2) ksed1[5] = k;
      hgt_agl = hgt_agl + dzq[k];
      if (hgt_agl > RK(500.0)) break;
    }

    for (k = ksed1[5]; k >= kts; --k) {
      vtc = RK(0.);
      if (rc[k] > R1 && w1d[k] < RK(1.E-1)) {
        nu_c = i_min(15, nint(RK(1000.E6) / nc[k]) + 2);
        lamc = mpow(nc[k] * am_r * P.CCG(2, nu_c) * P.ocg1[nu_c - 1] / rc[k], P.obmr);
        ilamc = RK(1.) / lamc;
        vtc = rhof[k] * av_c * P.CCG(5, nu_c) * P.ocg2[nu_c - 1] * (ilamc * ilamc);  // ilamc**bv_c, bv_c = 2.0
        vtck[k] = vtc;
        vtc = rhof[k] * av_c * P.CCG(4, nu_c) * P.ocg1[nu_c - 1] * (ilamc * ilamc);
        vtnck[k] = vtc;
      }
    }
  }

  if (any(L_qi)) {  // MT:3305-3334
    nstep = 0;
    for (k = kte; k >= kts; --k) {
      vti = RK(0.);
      if (ri[k] > R1) {
        lami = mpow(am_i * P.cig[1] * P.oig1 * ni[k] / ri[k], P.obmi);
        ilami = RK(1.) / lami;
        vti = rhof[k] * av_i * P.cig[2] * P.oig2 * ilami;  // ilami**bv_i, bv_i = 1.0
        vtik[k] = vti;
        vti = rhof[k] * av_i * P.cig[5] / P.cig[6] * ilami;
        vtnik[k] = vti;
      } else {
        vtik[k] = vtik[k + 1];
        vtnik[k] = vtnik[k + 1];
      }

      if (vtik[k] > RK(1.E-3)) {
        ksed1[2] = i_max(ksed1[2], k);
        delta_tp = dzq[k] / vtik[k];
        nstep = i_max(nstep, static_cast<int>(dt / delta_tp + RK(1.)));
      }
    }
    if (ksed1[2] == kte) ksed1[2] = kte - 1;
    if (nstep > 0) onstep[2] = RK(1.) / RK(nstep);
  }

  if (any(L_qs)) {  // MT:3338-3376
    nstep = 0;
    for (k = kte; k >= kts; --k) {
      vts = RK(0.);
      if (rs[k] > R1) {
        xDs = smoc[k] / smob[k];
        Mrat = RK(1.) / xDs;
        ils1 = RK(1.) / (Mrat * Lam0 + fv_s);
        ils2 = RK(1.) / (Mrat * Lam1 + fv_s);
        t1_vts = Kap0 * P.csg[3] * mpow(ils1, P.cse[3]);
        t2_vts = Kap1 * mpow(Mrat, mu_s) * P.csg[9] * mpow(ils2, P.cse[9]);
        ils1 = RK(1.) / (Mrat * Lam0);
        ils2 = RK(1.) / (Mrat * Lam1);
        t3_vts = Kap0 * P.csg[0] * mpow(ils1, P.cse[0]);
        t4_vts = Kap1 * mpow(Mrat, mu_s) * P.csg[6] * mpow(ils2, P.cse[6]);
        vts = rhof[k] * av_s * (t1_vts + t2_vts) / (t3_vts + t4_vts);
        if (temp[k] > (T_0 + RK(0.1))) {
          SR = rs[k] / (rs[k] + rr[k]);
          vtsk[k] = vts * SR + (RK(1.) - SR) * vtrk[k];
        } else {
          vtsk[k] = vts * vts_boost[k];
        }
      } else {
        vtsk[k] = vtsk[k + 1];
      }

      if (vtsk[k] > RK(1.E-3)) {
        ksed1[3] = i_max(ksed1[3], k);
        delta_tp = dzq[k] / vtsk[k];
        nstep = i_max(nstep, static_cast<int>(dt / delta_tp + RK(1.)));
      }
    }
    if (ksed1[3] == kte) ksed1[3] = kte - 1;
    if (nstep > 0) onstep[3] = RK(1.) / RK(nstep);
  }

  if (any(L_qg)) {  // MT:3380-3405
    nstep = 0;
    for (k = kte; k >= kts; --k) {
      vtg = RK(0.);
      if (rg[k] > R1) {
        vtg = rhof[k] * av_g * P.cgg[5] * P.ogg3 * mpow(ilamg[k], bv_g);
        if (temp[k] > T_0) {
          vtgk[k] = c_max(vtg, vtrk[k]);
        } else {
          vtgk[k] = vtg;
        }
      } else {
        vtgk[k] = vtgk[k + 1];
      }

      if (vtgk[k] > RK(1.E-3)) {
        ksed1[4] = i_max(ksed1[4], k);
        delta_tp = dzq[k] / vtgk[k];
        nstep = i_max(nstep, static_cast<int>(dt / delta_tp + RK(1.)));
      }
    }
    if (ksed1[4] == kte) ksed1[4] = kte - 1;
    if (nstep > 0) onstep[4] = RK(1.) / RK(nstep);
  }

  // Sedimentation (MT:3413-3541)
  if (any(L_qr)) {
    nstep = nint(RK(1.) / onstep[1]);
    for (n = 1; n <= nstep; ++n) {
      for (k = kte; k >= kts; --k) {
        sed_r[k] = vtrk[k] * rr[k];
        sed_n[k] = vtnrk[k] * nr[k];
      }
      k = kte;
      odzq = RK(1.) / dzq[k];
      orho = RK(1.) / rho[k];
      qrten[k] = qrten[k] - sed_r[k] * odzq * onstep[1] * orho;
      nrten[k] = nrten[k] - sed_n[k] * odzq * onstep[1] * orho;
      rr[k] = c_max(R1, rr[k] - sed_r[k] * odzq * dt * onstep[1]);
      nr[k] = c_max(R2, nr[k] - sed_n[k] * odzq * dt * onstep[1]);
      for (k = ksed1[1]; k >= kts; --k) {
        odzq = RK(1.) / dzq[k];
        orho = RK(1.) / rho[k];
        qrten[k] = qrten[k] + (sed_r[k + 1] - sed_r[k]) * odzq * onstep[1] * orho;
        nrten[k] = nrten[k] + (sed_n[k + 1] - sed_n[k]) * odzq * onstep[1] * orho;
        rr[k] = c_max(R1, rr[k] + (sed_r[k + 1] - sed_r[k]) * odzq * dt * onstep[1]);
        nr[k] = c_max(R2, nr[k] + (sed_n[k + 1] - sed_n[k]) * odzq * dt * onstep[1]);
      }

      if (rr[kts] > R1 * RK(1000.)) pptrain = pptrain + sed_r[kts] * dt * onstep[1];
    }
  }

  if (any(L_qc)) {
    for (k = kte; k >= kts; --k) {
      sed_c[k] = vtck[k] * rc[k];
      sed_n[k] = vtnck[k] * nc[k];
    }
    for (k = ksed1[5]; k >= kts; --k) {
      odzq = RK(1.) / dzq[k];
      orho = RK(1.) / rho[k];
      qcten[k] = qcten[k] + (sed_c[k + 1] - sed_c[k]) * odzq * orho;
      ncten[k] = ncten[k] + (sed_n[k + 1] - sed_n[k]) * odzq * orho;
      rc[k] = c_max(R1, rc[k] + (sed_c[k + 1] - sed_c[k]) * odzq * dt);
      nc[k] = c_max(RK(10.), nc[k] + (sed_n[k + 1] - sed_n[k]) * odzq * dt);
    }
  }

  if (any(L_qi)) {
    nstep = nint(RK(1.) / onstep[2]);
    for (n = 1; n <= nstep; ++n) {
      for (k = kte; k >= kts; --k) {
        sed_i[k] = vtik[k] * ri[k];
        sed_n[k] = vtnik[k] * ni[k];
      }
      k = kte;
      odzq = RK(1.) / dzq[k];
      orho = RK(1.) / rho[k];
      qiten[k] = qiten[k] - sed_i[k] * odzq * onstep[2] * orho;
      niten[k] = niten[k] - sed_n[k] * odzq * onstep[2] * orho;
      ri[k] = c_max(R1, ri[k] - sed_i[k] * odzq * dt * onstep[2]);
      ni[k] = c_max(R2, ni[k] - sed_n[k] * odzq * dt * onstep[2]);
      for (k = ksed1[2]; k >= kts; --k) {
        odzq = RK(1.) / dzq[k];
        orho = RK(1.) / rho[k];
        qiten[k] = qiten[k] + (sed_i[k + 1] - sed_i[k]) * odzq * onstep[2] * orho;
        niten[k] = niten[k] + (sed_n[k + 1] - sed_n[k]) * odzq * onstep[2] * orho;
        ri[k] = c_max(R1, ri[k] + (sed_i[k + 1] - sed_i[k]) * odzq * dt * onstep[2]);
        ni[k] = c_max(R2, ni[k] + (sed_n[k + 1] - sed_n[k]) * odzq * dt * onstep[2]);
      }

      if (ri[kts] > R1 * RK(1000.)) pptice = pptice + sed_i[kts] * dt * onstep[2];
    }
  }

  if (any(L_qs)) {
    nstep = nint(RK(1.) / onstep[3]);
    for (n = 1; n <= nstep; ++n) {
      for (k = kte; k >= kts; --k) sed_s[k] = vtsk[k] * rs[k];
      k = kte;
      odzq = RK(1.) / dzq[k];
      orho = RK(1.) / rho[k];
      qsten[k] = qsten[k] - sed_s[k] * odzq * onstep[3] * orho;
      rs[k] = c_max(R1, rs[k] - sed_s[k] * odzq * dt * onstep[3]);
      for (k = ksed1[3]; k >= kts; --k) {
        odzq = RK(1.) / dzq[k];
        orho = RK(1.) / rho[k];
        qsten[k] = qsten[k] + (sed_s[k + 1] - sed_s[k]) * odzq * onstep[3] * orho;
        rs[k] = c_max(R1, rs[k] + (sed_s[k + 1] - sed_s[k]) * odzq * dt * onstep[3]);
      }

      if (rs[kts] > R1 * RK(1000.)) pptsnow = pptsnow + sed_s[kts] * dt * onstep[3];
    }
  }

  if (any(L_qg)) {
    nstep = nint(RK(1.) / onstep[4]);
    for (n = 1; n <= nstep; ++n) {
      for (k = kte; k >= kts; --k) sed_g[k] = vtgk[k] * rg[k];
      k = kte;
      odzq = RK(1.) / dzq[k];
      orho = RK(1.) / rho[k];
      qgten[k] = qgten[k] - sed_g[k] * odzq * onstep[4] * orho;
      rg[k] = c_max(R1, rg[k] - sed_g[k] * odzq * dt * onstep[4]);
      for (k = ksed1[4]; k >= kts; --k) {
        odzq = RK(1.) / dzq[k];
        orho = RK(1.) / rho[k];
        qgten[k] = qgten[k] + (sed_g[k + 1] - sed_g[k]) * odzq * onstep[4] * orho;
        rg[k] = c_max(R1, rg[k] + (sed_g[k + 1] - sed_g[k]) * odzq * dt * onstep[4]);
      }

      if (rg[kts] > R1 * RK(1000.)) pptgraul = pptgraul + sed_g[kts] * dt * onstep[4];
    }
  }

  // Instant melting / freezing (MT:3547-3567)
  for (k = kts; k <= kte; ++k) {
    xri = c_max(RK(0.0), qi1d[k] + qiten[k] * dt);
    if ((temp[k] > T_0) && (xri > RK(0.0))) {
      qcten[k] = qcten[k] + xri * odt;
      ncten[k] = ncten[k] + ni1d[k] * odt;
      qiten[k] = qiten[k] - xri * odt;
      niten[k] = -ni1d[k] * odt;
      tten[k] = tten[k] - lfus * ocp[k] * xri * odt * (1 - IFDRY);
    }

    xrc = c_max(RK(0.0), qc1d[k] + qcten[k] * dt);
    if ((temp[k] < HGFR) && (xrc > RK(0.0))) {
      lfus2 = lsub - lvap[k];
      xnc = nc1d[k] + ncten[k] * dt;
      qiten[k] = qiten[k] + xrc * odt;
      niten[k] = niten[k] + xnc * odt;
      qcten[k] = qcten[k] - xrc * odt;
      ncten[k] = ncten[k] - xnc * odt;
      tten[k] = tten[k] + lfus2 * ocp[k] * xrc * odt * (1 - IFDRY);
    }
  }

  // Apply the tendencies (MT:3572-3640)
  for (k = kts; k <= kte; ++k) {
    t1d[k] = t1d[k] + tten[k] * dt;
    qv1d[k] = c_max(RK(1.E-10), qv1d[k] + qvten[k] * dt);
    qc1d[k] = qc1d[k] + qcten[k] * dt;
    nc1d[k] = c_max(RK(2.) / rho[k], c_min(nc1d[k] + ncten[k] * dt, Nt_c_max));
    nwfa1d[k] = c_max(RK(11.1E6), c_min(RK(9999.E6), (nwfa1d[k] + nwfaten[k] * dt)));  // MT:3582-3585
    nifa1d[k] = c_max(naIN1 * RK(0.01), c_min(RK(9999.E6), (nifa1d[k] + nifaten[k] * dt)));

    if (qc1d[k] <= R1) {
      qc1d[k] = RK(0.0);
      nc1d[k] = RK(0.0);
    } else {
      nu_c = i_min(15, nint(RK(1000.E6) / (nc1d[k] * rho[k])) + 2);
      lamc = mpow(am_r * P.CCG(2, nu_c) * P.ocg1[nu_c - 1] * nc1d[k] / qc1d[k], P.obmr);
      xDc = (bm_r + nu_c + RK(1.)) / lamc;
      if (xDc < D0c) {
        lamc = P.CCE(2, nu_c) / D0c;
      } else if (xDc > D0r * RK(2.)) {
        lamc = P.CCE(2, nu_c) / (D0r * RK(2.));
      }
      nc1d[k] = c_min(P.CCG(1, nu_c) * P.ocg2[nu_c - 1] * qc1d[k] / am_r * mpow(lamc, bm_r), double(Nt_c_max) / rho[k]);
    }

    qi1d[k] = qi1d[k] + qiten[k] * dt;
    ni1d[k] = c_max(R2 / rho[k], ni1d[k] + niten[k] * dt);
    if (qi1d[k] <= R1) {
      qi1d[k] = RK(0.0);
      ni1d[k] = RK(0.0);
    } else {
      lami = mpow(am_i * P.cig[1] * P.oig1 * ni1d[k] / qi1d[k], P.obmi);
      ilami = RK(1.) / lami;
      xDi = (bm_i + mu_i + RK(1.)) * ilami;
      if (xDi < RK(5.E-6)) {
        lami = P.cie[1] / RK(5.E-6);
      } else if (xDi > RK(300.E-6)) {
        lami = P.cie[1] / RK(300.E-6);
      }
      ni1d[k] = c_min(P.cig[0] * P.oig2 * qi1d[k] / am_i * mpow(lami, bm_i), 9999.E3 / rho[k]);  // 9999.D3/rho(k)
    }
    qr1d[k] = qr1d[k] + qrten[k] * dt;
    nr1d[k] = c_max(R2 / rho[k], nr1d[k] + nrten[k] * dt);
    if (qr1d[k] <= R1) {
      qr1d[k] = RK(0.0);
      nr1d[k] = RK(0.0);
    } else {
      lamr = mpow(am_r * P.crg[2] * P.org2 * nr1d[k] / qr1d[k], P.obmr);
      mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) / lamr;
      if (mvd_r[k] > RK(2.5E-3)) {
        mvd_r[k] = RK(2.5E-3);
      } else if (mvd_r[k] < D0r * RK(0.75)) {
        mvd_r[k] = D0r * RK(0.75);
      }
      lamr = (RK(3.0) + mu_r + RK(0.672)) / mvd_r[k];
      nr1d[k] = P.crg[1] * P.org3 * qr1d[k] * mpow(lamr, bm_r) / am_r;
    }
    qs1d[k] = qs1d[k] + qsten[k] * dt;
    if (qs1d[k] <= R1) qs1d[k] = RK(0.0);
    qg1d[k] = qg1d[k] + qgten[k] * dt;
    if (qg1d[k] <= R1) qg1d[k] = RK(0.0);
  }
}

// calc_refl10cm (MT:4924-5235) for one column, arrays 1-based (1..kte); dBZ out. Lanes: the dBZ loop (MT:5186-5188,
// k = kte .. kts) is vectorised, _ZGVbN2v_log10 on the pairs from kte, an odd last k = kts and a 1-trip loop with
// log10@plt (the reference's one _ZGVbN2v_log10 is at MT:5187). Every other libm call is scalar.
CPPMPAS_HD inline void calc_refl10cm(const ThompsonView& P, ColRef<const RK> qv1d, ColRef<const RK> qc1d,
                                     ColRef<const RK> qr1d, ColRef<const RK> nr1d, ColRef<const RK> qs1d,
                                     ColRef<const RK> qg1d, ColRef<const RK> t1d, ColRef<const RK> p1d, ColRef<RK> dBZ,
                                     int kts, int kte,
    CPPMPAS_COLUMN_CURSOR) {
  using namespace detail;
  using ::cppmpas::libm::exp;
  using ::cppmpas::libm::log10;
  using detail::mpow;
  using std::sqrt;
  (void)qc1d;
  const radar::RadarTables& T = P.radar;
  constexpr int NK = kMaxLevels + 2;
  CPPMPAS_COLUMN_LEVELS(RK, temp, NK)
  CPPMPAS_COLUMN_LEVELS(RK, pres, NK)
  CPPMPAS_COLUMN_LEVELS(RK, qv, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rho, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rhof, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rc, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rr, NK)
  CPPMPAS_COLUMN_LEVELS(RK, nr, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rs, NK)
  CPPMPAS_COLUMN_LEVELS(RK, rg, NK)
  CPPMPAS_COLUMN_LEVELS(double, ilamr, NK)
  CPPMPAS_COLUMN_LEVELS(double, ilamg, NK)
  CPPMPAS_COLUMN_LEVELS(double, N0_r, NK)
  CPPMPAS_COLUMN_LEVELS(double, N0_g, NK)
  CPPMPAS_COLUMN_LEVELS(RK, mvd_r, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smob, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smo2, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smoc, NK)
  CPPMPAS_COLUMN_LEVELS(RK, smoz, NK)
  RK oM3, M0, Mrat, slam1, slam2;
  CPPMPAS_COLUMN_LEVELS(RK, ze_rain, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ze_snow, NK)
  CPPMPAS_COLUMN_LEVELS(RK, ze_graupel, NK)
  double N0_exp, N0_min, lam_exp, lamr, lamg;
  RK tc0;
  double fmelt_s, fmelt_g;
  int k, k_0, n;
  bool melti;
  CPPMPAS_COLUMN_LEVELS(bool, L_qr, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qs, NK)
  CPPMPAS_COLUMN_LEVELS(bool, L_qg, NK)
  double cback, x, eta, f_d;
  RK xslw1, ygra1, zans1;

  for (k = kts; k <= kte; ++k) dBZ[k] = -RK(35.0);

  for (k = kts; k <= kte; ++k) {  // MT:4970-5003
    temp[k] = t1d[k];
    qv[k] = c_max(RK(1.E-10), qv1d[k]);
    pres[k] = p1d[k];
    rho[k] = RK(0.622) * pres[k] / (R * temp[k] * (qv[k] + RK(0.622)));
    rhof[k] = sqrt(rho_not / rho[k]);
    rc[k] = c_max(R1, qc1d[k] * rho[k]);
    if (qr1d[k] > R1) {
      rr[k] = qr1d[k] * rho[k];
      nr[k] = c_max(R2, nr1d[k] * rho[k]);
      lamr = mpow(am_r * P.crg[2] * P.org2 * nr[k] / rr[k], P.obmr);
      ilamr[k] = RK(1.) / lamr;
      N0_r[k] = nr[k] * P.org2 * mpow(lamr, P.cre[1]);
      mvd_r[k] = (RK(3.0) + mu_r + RK(0.672)) * ilamr[k];
      L_qr[k] = true;
    } else {
      rr[k] = R1;
      nr[k] = R1;
      mvd_r[k] = RK(50.E-6);
      L_qr[k] = false;
    }
    if (qs1d[k] > R2) {
      rs[k] = qs1d[k] * rho[k];
      L_qs[k] = true;
    } else {
      rs[k] = R1;
      L_qs[k] = false;
    }
    if (qg1d[k] > R2) {
      rg[k] = qg1d[k] * rho[k];
      L_qg[k] = true;
    } else {
      rg[k] = R1;
      L_qg[k] = false;
    }
  }

  auto any = [&](const ::cppmpas::ColRef<bool>& L) {
    for (int kk = kts; kk <= kte; ++kk)
      if (L[kk]) return true;
    return false;
  };

  for (k = kts; k <= kte; ++k) {  // MT:5008-5013
    smo2[k] = RK(0.);
    smob[k] = RK(0.);
    smoc[k] = RK(0.);
    smoz[k] = RK(0.);
  }
  if (any(L_qs)) {  // MT:5014-5058, bm_s = 2: smo2 = smob
    for (k = kts; k <= kte; ++k) {
      if (!L_qs[k]) continue;
      tc0 = c_min(-RK(0.1), temp[k] - RK(273.15));
      smob[k] = rs[k] * P.oams;
      smo2[k] = smob[k];
      smoc[k] = snow_moment(tc0, P.cse[0], smo2[k]);  // bm_s+1
      smoz[k] = snow_moment(tc0, P.cse[2], smo2[k]);  // bm_s*2
    }
  }

  if (any(L_qg)) {  // MT:5064-5089
    N0_min = gonv_max;
    k_0 = kts;
    for (k = kte; k >= kts; --k)
      if (temp[k] >= RK(270.65)) k_0 = i_max(k_0, k);
    for (k = kte; k >= kts; --k) {
      if (k > k_0 && L_qr[k] && mvd_r[k] > RK(100.E-6)) {
        xslw1 = RK(4.01) + log10(mvd_r[k]);
      } else {
        xslw1 = RK(0.01);
      }
      ygra1 = RK(4.31) + log10(c_max(RK(5.E-5), rg[k]));
      zans1 = RK(3.1) + (RK(100.) / (RK(300.) * xslw1 * ygra1 / (RK(10.) / xslw1 + RK(1.) + RK(0.25) * ygra1) + RK(30.) + RK(10.) * ygra1));
      N0_exp = mpow(RK(10.), zans1);
      N0_exp = c_max(gonv_min, c_min(N0_exp, gonv_max));
      N0_min = c_min(N0_exp, N0_min);
      N0_exp = N0_min;
      lam_exp = mpow(N0_exp * am_g * P.cgg[0] / rg[k], P.oge1);
      lamg = lam_exp * mpow(P.cgg[2] * P.ogg2 * P.ogg1, P.obmg);
      ilamg[k] = RK(1.) / lamg;
      N0_g[k] = N0_exp / (P.cgg[1] * lam_exp) * mpow(lamg, P.cge[1]);
    }
  }

  melti = false;  // MT:5094-5104
  k_0 = kts;
  for (k = kte - 1; k >= kts; --k) {
    if ((temp[k] > RK(273.15)) && L_qr[k] && (L_qs[k + 1] || L_qg[k + 1])) {
      k_0 = i_max(k + 1, k_0);
      melti = true;
      break;
    }
  }

  for (k = kts; k <= kte; ++k) {  // MT:5111-5121
    ze_rain[k] = RK(1.e-22);
    ze_snow[k] = RK(1.e-22);
    ze_graupel[k] = RK(1.e-22);
    if (L_qr[k]) ze_rain[k] = N0_r[k] * P.crg[3] * mpow(ilamr[k], P.cre[3]);
    if (L_qs[k])
      ze_snow[k] = (RK(0.176) / RK(0.93)) * (RK(6.0) / PI) * (RK(6.0) / PI) * (am_s / RK(900.0)) * (am_s / RK(900.0)) * smoz[k];
    if (L_qg[k])
      ze_graupel[k] = (RK(0.176) / RK(0.93)) * (RK(6.0) / PI) * (RK(6.0) / PI) * (am_g / RK(900.0)) * (am_g / RK(900.0)) * N0_g[k] *
                      P.cgg[3] * mpow(ilamg[k], P.cge[3]);
  }

  if (melti && k_0 >= 2) {  // MT:5131-5179 (iiwarm = .false.)
    for (k = k_0 - 1; k >= kts; --k) {
      if (L_qs[k] && L_qs[k_0]) {
        fmelt_s = c_max(0.05, c_min(1.0 - rs[k] / rs[k_0], 0.99));  // 0.05d0, 1.0d0, 0.99d0
        eta = 0.;  // 0.d0
        oM3 = RK(1.) / smoc[k];
        M0 = (smob[k] * oM3);
        Mrat = smob[k] * M0 * M0 * M0;
        slam1 = M0 * Lam0;
        slam2 = M0 * Lam1;
        for (n = 1; n <= radar::nrbins; ++n) {
          x = am_s * (T.xxDs[n - 1] * T.xxDs[n - 1]);  // xxDs(n)**bm_s, bm_s = 2.0
          cback = radar::rayleigh_soak_wetgraupel(x, P.ocms, P.obms, fmelt_s, T.m_w_0, T.m_i_0, T.pi5, T.lamda4);
          f_d = Mrat * (Kap0 * exp(-slam1 * T.xxDs[n - 1]) +
                        Kap1 * mpow(M0 * T.xxDs[n - 1], mu_s) * exp(-slam2 * T.xxDs[n - 1]));
          eta = eta + f_d * cback * T.simpson[n - 1] * T.xdts[n - 1];
        }
        ze_snow[k] = T.lamda4 / (T.pi5 * T.k_w) * eta;
      }

      if (L_qg[k] && L_qg[k_0]) {
        fmelt_g = c_max(0.05, c_min(1.0 - rg[k] / rg[k_0], 0.99));
        eta = 0.;  // 0.d0
        lamg = RK(1.) / ilamg[k];
        for (n = 1; n <= radar::nrbins; ++n) {
          x = am_g * mpow(T.xxDg[n - 1], bm_g);
          cback = radar::rayleigh_soak_wetgraupel(x, P.ocmg, P.obmg, fmelt_g, T.m_w_0, T.m_i_0, T.pi5, T.lamda4);
          f_d = N0_g[k] * exp(-lamg * T.xxDg[n - 1]);  // xxDg(n)**mu_g, mu_g = 0.0: 1
          eta = eta + f_d * cback * T.simpson[n - 1] * T.xdtg[n - 1];
        }
        ze_graupel[k] = T.lamda4 / (T.pi5 * T.k_w) * eta;
      }
    }
  }

  for (k = kte; k >= kts; --k) {  // MT:5186-5188
    // _ZGVbN2v_log10 for li < kLanes*(ln/kLanes): pairs in the double build; MPAS single vectorises the loop four
    // levels at a time (addps of the REAL sums, two _ZGVbN2v_log10 per four levels, ln >= 4; the last ln % 4 levels
    // call log10@plt: __module_mp_thompson_MOD_calc_refl10cm 0x372720-0x3728e4)
    const int li = kte - k, ln = kte - kts + 1;
    const bool lane = ::cppmpas::libm::mvec_lane(li, ln);
    const double z = (ze_rain[k] + ze_snow[k] + ze_graupel[k]) * 1.e18;  // a REAL sum times 1.d18
    dBZ[k] = RK(10.) * (lane ? ::cppmpas::libm::mvec_log10(z) : log10(z));
  }
}

}  // namespace cppmpas::phys::thompson
