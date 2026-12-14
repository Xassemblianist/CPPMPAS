// SPDX-License-Identifier: GPL-3.0-or-later
// MPAS's own phim, phih, scale_aware and get_pblh (bl_mynn_subroutines.o of build_ref.sh, the reference flags; the
// four are global symbols of the module) on NaN and finite inputs, each result printed as its bits: run_check.sh
// compares the lines with `test_mynn_column nanpoints` (CPPMPAS's port of the same routines). A NaN's sign and the
// operand a MIN / MAX returns for it are what the compiled code does (minsd / maxsd return the source operand on a
// NaN; -(a*b) flips a NaN's sign where (-a)*b keeps it), so these lines pin the operand order of each site.
//   cc -O1 [-DNAN_POINTS_SINGLE] nan_points.c bl_mynn_subroutines.o mynn_shared.o ccpp_kind_types.o -lgfortran -lm
// The points are those of test_mynn_column.cpp nanpoints(), in the same order.
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#ifdef NAN_POINTS_SINGLE
typedef float R;
#else
typedef double R;
#endif

extern R __bl_mynn_subroutines_MOD_phim(R* zet);
extern R __bl_mynn_subroutines_MOD_phih(R* zet);
extern void __bl_mynn_subroutines_MOD_scale_aware(R* dx, R* pbl1, R* psig_bl, R* psig_shcu);
extern void __bl_mynn_subroutines_MOD_get_pblh(int* kts, int* kte, R* zi, R* thetav1d, R* qke1d, R* zw1d, R* dz1d,
                                               R* landsea, int* kzi);

static void put(const char* name, int i, R x) {
  if (sizeof(R) == 8) {
    uint64_t u;
    memcpy(&u, &x, 8);
    printf("%s %d %016llx\n", name, i, (unsigned long long)u);
  } else {
    uint32_t u;
    memcpy(&u, &x, 4);
    printf("%s %d %08x\n", name, i, u);
  }
}

static R qnan(int neg) {
  if (sizeof(R) == 8) {
    uint64_t u = neg ? 0xfff8000000000000ull : 0x7ff8000000000000ull;
    double d;
    memcpy(&d, &u, 8);
    return (R)d;
  }
  uint32_t u = neg ? 0xffc00000u : 0x7fc00000u;
  float f;
  memcpy(&f, &u, 4);
  return (R)f;
}

enum { KTE = 12 };
static const double ZW[KTE + 1] = {0., 40., 100., 180., 280., 400., 550., 750., 1000., 1300., 1700., 2200., 2800.};
static const double THV[KTE] = {300.0, 299.9, 299.95, 300.0, 300.1, 300.3, 300.8, 301.5, 302.2, 303.0, 304.0, 305.0};
static const double QKE[KTE] = {1.2, 1.1, 1.0, 0.9, 0.7, 0.5, 0.3, 0.1, 0.05, 0.02, 0.01, 0.01};

int main(void) {
  // phim, phih: zet = +-NaN (the unstable branch, BS:6375 / 6427) and two finite values
  const double zets[] = {0, 1, -0.7, 0.4};
  for (int i = 0; i < 4; ++i) {
    R z = i < 2 ? qnan(i) : (R)zets[i];
    put("phim", i, __bl_mynn_subroutines_MOD_phim(&z));
    z = i < 2 ? qnan(i) : (R)zets[i];
    put("phih", i, __bl_mynn_subroutines_MOD_phih(&z));
  }
  // scale_aware: PBL1 = +-NaN (BS:6290, 6301), 800 m and 3200 m at dx = 3 km
  const double pbls[] = {0, 1, 800., 3200.};
  for (int i = 0; i < 4; ++i) {
    R dx = (R)3000., p = i < 2 ? qnan(i) : (R)pbls[i], bl, sh;
    __bl_mynn_subroutines_MOD_scale_aware(&dx, &p, &bl, &sh);
    put("psig_bl", i, bl);
    put("psig_shcu", i, sh);
  }
  // get_pblh: the profile as it is, qke1D(kts) = +-NaN (BS:4560), NaN at level 1 of thetav1D, qke1D and dz1D
  // together, and dz1D(7) = +-NaN (the theta-based zi NaN at k = 8, whose sign reaches zi), over land and water
  for (int i = 0; i < 14; ++i) {
    R thv[KTE], qke[KTE], dz[KTE], zw[KTE + 1], zi, ls = (R)(i % 2 ? 2.0 : 1.0);
    for (int k = 0; k < KTE; ++k) {
      thv[k] = (R)THV[k];
      qke[k] = (R)QKE[k];
      dz[k] = (R)(ZW[k + 1] - ZW[k]);
    }
    for (int k = 0; k <= KTE; ++k) zw[k] = (R)ZW[k];
    int c = i / 2, kts = 1, kte = KTE, kzi = -1;
    if (c == 1 || c == 2) qke[0] = qnan(c == 2);
    if (c == 3 || c == 4) {
      thv[0] = qnan(c == 4);
      qke[0] = qnan(c == 4);
      dz[0] = qnan(c == 4);
    }
    if (c == 5 || c == 6) dz[6] = qnan(c == 6);
    __bl_mynn_subroutines_MOD_get_pblh(&kts, &kte, &zi, thv, qke, zw, dz, &ls, &kzi);
    put("pblh_zi", i, zi);
    printf("pblh_kzi %d %d\n", i, kzi);
  }
  return 0;
}
