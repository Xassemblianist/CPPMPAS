// SPDX-License-Identifier: GPL-3.0-or-later
// See module_cu_tiedtke.hpp. TK = src/core_atmosphere/physics/physics_wrf/module_cu_tiedtke.F (MPAS v8.4.2, -Dmpas).
#include "physics/module_cu_tiedtke.hpp"

#include <cmath>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/error.hpp"
#include "physics/cu_tiedtke.hpp"
#include "physics/module_cu_gf.hpp"  // IArray

namespace cppmpas::phys {

namespace {
// CPPWRF's lane rule (CPPWRF 7fac5bf src/core/backend.hpp:197): column i - its of n in a libmvec pair (the pairs from
// its; the odd last column and a 1-column call are scalar)
// MPAS's single-precision build (objdump of the mpas-8.4.2-single asset's tiecnv: one _ZGVbN4v_expf in the conversion
// loop, TK:613-631): 4-lane vectors of columns from its, the n mod 4 last columns scalar (libm::mvec_lane)
#if defined(CPPMPAS_SINGLE_PRECISION)
CPPMPAS_HD inline bool lane(int i, int n) { return libm::mvec_lane(i, n); }
#else
CPPMPAS_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }
#endif

// the wrapper's own column arrays (zi, zl and the columns tiecnv updates, u1 ... q3)
#define CPPMPAS_TIEDTKE_KERNEL(X) X(T, zi, KM) X(T, zl, KM)
#define CPPMPAS_TIEDTKE_OUT(X) X(T, u1, KM) X(T, v1, KM) X(T, t1, KM) X(T, q1, KM) X(T, q2, KM) X(T, q3, KM)

// TK:346-430 for column i: the inputs of tiecnv (in), flipped (zz = kte + 1 - k), levels 1 (top) .. kx
CPPMPAS_HD inline void tiedtke_column_in(const TiedtkeArgs& a, real g, int i, real* zi, real* zl,
                                         const cu_tiedtke::TdInput<real>& in) {
  const int kts = a.kts, kte = a.kte;
  zi[kts] = real(0.0);  // TK:347-349
  for (int k = kts + 1; k <= kte; ++k) {  // TK:351-356
    const int km = k - 1;
    zi[k] = zi[km] + a.dz8w(i, km);
  }
  for (int k = kts + 1; k <= kte; ++k) {  // TK:358-363
    const int km = k - 1;
    zl[km] = (zi[k] + zi[km]) * real(0.5);
  }
  zl[kte] = real(2.) * zi[kte] - zl[kte - 1];  // TK:365-367: not from dz8w(kte)
  for (int k = kts; k <= kte; ++k) {     // TK:374-401 (dot of TK:374-379 at the level it is used)
    const int kp = k + 1;
    const real dot = -real(0.5) * g * a.rho3d(i, k) * (a.w(i, k) + a.w(i, kp));
    const int zz = kte + 1 - k;
    in.pu[zz] = a.u3d(i, k);
    in.pv[zz] = a.v3d(i, k);
    in.pt[zz] = a.t3d(i, k);
    in.pqv[zz] = a.qv3d(i, k);
    if (a.itimestep == 1) {
      in.pqvf[zz] = real(0.);
      in.pqvbl[zz] = real(0.);
    } else {
      in.pqvf[zz] = a.qvften(i, k);
      in.pqvbl[zz] = a.qvpblten(i, k);
    }
    in.pqc[zz] = a.qc3d(i, k);
    in.pqi[zz] = a.qi3d(i, k);
    in.pomg[zz] = dot;
    in.poz[zz] = zl[k];
    in.pap[zz] = a.pcps(i, k);
  }
  for (int k = kts; k <= kte + 1; ++k) {  // TK:403-408
    const int zz = kte + 2 - k;
    in.paph[zz] = a.p8w(i, k);
  }
  for (int k = kts; k <= kte; ++k) {  // TK:410-416 (-Dmpas: sig1 of every column)
    const int zz = kte + 1 - k;
    in.sig1[zz] = a.znu(i, k);
  }
}
}  // namespace

void run_cu_tiedtke(const TiedtkeArgs& a, int its, int ite) {
  namespace td = cu_tiedtke;
  using td::KM;
  using T = real;  // the column lists' element type
  const int kts = a.kts, kte = a.kte;
  if (kts != 1) throw Error("cu_tiedtke: kts /= 1");
  if (its != 1) throw Error("cu_tiedtke: its /= 1");
  if (kte > td::kMaxLevels) throw Error("cu_tiedtke: more than 100 levels");
  if (kte < 12) throw Error("cu_tiedtke: fewer than 12 levels (cumastr_new's ktop0 = max(12, kctop) reads paph(ktop0 + 1))");
  if (a.stepcu < 1) throw Error("cu_tiedtke: stepcu < 1");
  if (ite < its) return;

  // TK:26-34 (-Dmpas) and the module parameters (TK:41-128)
  const td::TdConst<real> c = td::make_tdconst<real>(a.rd, a.rv, a.cp, a.xlv, a.xls, a.xlf, a.g);
  const real g = a.g;
  // TK:331-335: cu_act_flag = .true. (driver_convection's local, not used after the call)
  const int im = ite - its + 1, kx = kte - kts + 1;  // TK:337-338
  const real delt = a.dt * real(a.stepcu);           // TK:339
  const real rdelt = real(1.) / delt;                      // TK:340
  constexpr std::size_t kBytes = 0 CPPMPAS_TIEDTKE_KERNEL(CPPMPAS_COLUMN_BYTES) CPPMPAS_TIEDTKE_OUT(CPPMPAS_COLUMN_BYTES) +
                                 td::kWorkBytes<real>;

  // cumastr_new's icum after the first cloud ascent of each column (TK:994-1004), then the row's (icum = kcum, the
  // count of columns with ldcum)
  IArray icum1_a;
  icum1_a.allocate(ite);
  const IView icum1 = icum1_a.view();
  column_for(its, ite, kBytes, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
    CPPMPAS_COLUMN_SLOTS(work, i)
    CPPMPAS_TIEDTKE_KERNEL(CPPMPAS_COLUMN_ARRAY)
    CPPMPAS_TD_STRUCT(td::TdInput<real>, in, CPPMPAS_TD_INPUT)
    tiedtke_column_in(a, g, i, zi, zl, in);
    const int slimsk = int(std::fabs(a.xland(i) - real(2.)));  // TK:369-372 (integer = real: truncation)
    const real evap = a.qfx(i);                          // TK:428-430
    icum1(i) = td::tiedtke_first_ascent<real>(c, kx, in, evap, slimsk, delt, lane(i - its, im), cppmpas_cw_);
  });
  // the host reads the first pass's icum: physics_driver runs in an AsyncRegion (core/backend.hpp), whose launches
  // the host would otherwise not wait for here
#if defined(CPPMPAS_USE_CUDA)
  gpu::synchronize("cu_tiedtke first ascent");
#endif
  int row_icum = 0;
  for (int i = its; i <= ite; ++i) row_icum = row_icum || icum1_a(i) != 0;

  // TK:432-469
  column_for(its, ite, kBytes, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
    CPPMPAS_COLUMN_SLOTS(work, i)
    CPPMPAS_TIEDTKE_KERNEL(CPPMPAS_COLUMN_ARRAY)
    CPPMPAS_TD_STRUCT(td::TdInput<real>, in, CPPMPAS_TD_INPUT)
    tiedtke_column_in(a, g, i, zi, zl, in);
    const int slimsk = int(std::fabs(a.xland(i) - real(2.)));
    const real evap = a.qfx(i);
    CPPMPAS_TIEDTKE_OUT(CPPMPAS_COLUMN_ARRAY)
    for (int k = 1; k <= kx; ++k) {  // tiecnv updates pu, pv, pt, pqv, pqc, pqi in place (u1 ... q3)
      u1[k] = in.pu[k];
      v1[k] = in.pv[k];
      t1[k] = in.pt[k];
      q1[k] = in.pqv[k];
      q2[k] = in.pqc[k];
      q3[k] = in.pqi[k];
    }
    // TK:432-433
    const real rn = td::tiecnv<real>(c, kx, in, u1, v1, t1, q1, q2, q3, evap, slimsk, delt, lane(i - its, im), row_icum,
                                     cppmpas_cw_);
    a.raincv(i) = rn / real(a.stepcu);  // TK:435-438
    a.pratec(i) = rn / (real(a.stepcu) * a.dt);
    for (int k = kts; k <= kte; ++k) {  // TK:440-448
      const int zz = kte + 1 - k;
      a.rthcuten(i, k) = (t1[zz] - a.t3d(i, k)) / a.pi3d(i, k) * rdelt;
      a.rqvcuten(i, k) = (q1[zz] - a.qv3d(i, k)) * rdelt;
      a.rucuten(i, k) = (u1[zz] - a.u3d(i, k)) * rdelt;
      a.rvcuten(i, k) = (v1[zz] - a.v3d(i, k)) * rdelt;
    }
    if (a.f_qc) {  // TK:450-459 (rqccuten present)
      for (int k = kts; k <= kte; ++k) a.rqccuten(i, k) = (q2[kte + 1 - k] - a.qc3d(i, k)) * rdelt;
    }
    if (a.f_qi) {  // TK:461-470 (rqicuten present)
      for (int k = kts; k <= kte; ++k) a.rqicuten(i, k) = (q3[kte + 1 - k] - a.qi3d(i, k)) * rdelt;
    }
  });
}

}  // namespace cppmpas::phys
