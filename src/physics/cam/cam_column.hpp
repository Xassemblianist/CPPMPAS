// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// One column of MPAS-Atmosphere v8.4.2's CAM radiation: camrad's column part (physics_wrf/module_ra_cam.F, RC:197-787)
// and everything it calls, statement by statement, for one column ii of the call's its..ite.
//
// MPAS calls camrad once per driver call with every column of its..ite (one rank, one thread: ncol = nCellsSolve),
// and CAM's routines loop over the columns innermost (do k ... do i = 1,ncol). Each column's values depend only on that
// column's inputs (the two routines that couple the columns, radozn and vert_interpolate, and radclwmx's gathered
// maximum-overlap regions are per column in value: see their comments), so the loops are run column by column here,
// in MPAS's statement order within the column. What a column cannot see by itself is how gfortran vectorised the
// loops over i: a loop with a libm call that the reference object code (gfortran 14.2 -O3, the reference flags; the
// map of every libm call site from the object code with debug lines, which adds no code) vectorises over i calls
// libmvec's 2-lane function (_ZGVbN2v_exp, ...) for the pairs (1,2), (3,4), ... of the loop's columns and the scalar
// libm for the last column of an odd count. Column::lv is that lane bit for the loops over 1..ncol; radcswmx's loops
// over the day columns (1..ndayc, the columns with coszrs > 0 in order) use Column::lvd, the bit of the column's
// position among them.
//
// r8 everywhere (CAM's real(r8), double).
//
// Storage (CPU and CUDA alike): a Column and every array it uses live in one block of bytes the caller hands it
// (Column::work_bytes, 8-byte aligned), the arrays one after another from an 8-byte boundary, each zeroed when it is
// carved out, as Arena did with new double[]() before. The CUDA build runs camrad's column loop as a kernel, one
// thread per column, each column in its own block of the column work buffer (core/column_work.hpp column_for, in
// chunks of columns when the buffer does not hold them all); the CPU build runs the columns one after another in one
// block. Only the storage moved: every statement and its order are the same on both sides.
#include <cstddef>
#include <new>

#include "core/backend.hpp"
#include "physics/cam/cam_tables.hpp"

namespace cppmpas::phys::cam {

// 1-based (Fortran) views on a column's arrays
struct A1 {
  double* p = nullptr;
  int lo = 1;
  CPPMPAS_HD double& operator()(int k) const { return p[k - lo]; }
};
struct A2 {
  double* p = nullptr;
  int lo1 = 1, n1 = 0, lo2 = 1;
  CPPMPAS_HD double& operator()(int a, int b) const { return p[(a - lo1) + std::ptrdiff_t(b - lo2) * n1]; }
};
struct A3 {
  double* p = nullptr;
  int lo1 = 1, n1 = 0, lo2 = 1, n2 = 0, lo3 = 1;
  CPPMPAS_HD double& operator()(int a, int b, int c) const {
    return p[(a - lo1) + std::ptrdiff_t(n1) * ((b - lo2) + std::ptrdiff_t(n2) * (c - lo3))];
  }
};
struct I1 {
  int* p = nullptr;
  int lo = 1;
  CPPMPAS_HD int& operator()(int k) const { return p[k - lo]; }
};
struct I2 {
  int* p = nullptr;
  int lo1 = 1, n1 = 0, lo2 = 1;
  CPPMPAS_HD int& operator()(int a, int b) const { return p[(a - lo1) + std::ptrdiff_t(b - lo2) * n1]; }
};

// The arrays of one column, carved out of the column's bytes [base, base + bytes) one after another (each from an
// 8-byte boundary, zeroed). base = nullptr: only counted (Column::work_bytes), every view null.
class Arena {
 public:
  CPPMPAS_HD Arena(char* base, std::size_t bytes) : base_(base), bytes_(bytes) {}
  CPPMPAS_HD std::size_t used() const { return used_; }
  CPPMPAS_HD A1 a1(int lo, int hi) { return A1{take<double>(n(lo, hi)), lo}; }
  CPPMPAS_HD A2 a2(int lo1, int hi1, int lo2, int hi2) {
    return A2{take<double>(n(lo1, hi1) * n(lo2, hi2)), lo1, hi1 - lo1 + 1, lo2};
  }
  CPPMPAS_HD A3 a3(int lo1, int hi1, int lo2, int hi2, int lo3, int hi3) {
    return A3{take<double>(n(lo1, hi1) * n(lo2, hi2) * n(lo3, hi3)), lo1, hi1 - lo1 + 1, lo2, hi2 - lo2 + 1, lo3};
  }
  CPPMPAS_HD I1 i1(int lo, int hi) { return I1{take<int>(n(lo, hi)), lo}; }
  CPPMPAS_HD I2 i2(int lo1, int hi1, int lo2, int hi2) {
    return I2{take<int>(n(lo1, hi1) * n(lo2, hi2)), lo1, hi1 - lo1 + 1, lo2};
  }

 private:
  static CPPMPAS_HD std::size_t n(int lo, int hi) { return std::size_t(hi - lo + 1); }
  template <class T>
  CPPMPAS_HD T* take(std::size_t cnt) {
    const std::size_t b = (cnt * sizeof(T) + 7) / 8 * 8;
    T* r = nullptr;
    if (base_) {
      if (b > bytes_ - used_) kernel_fail("CAM radiation: a column's arrays do not fit its bytes of the work buffer");
      r = reinterpret_cast<T*>(base_ + used_);
      for (std::size_t e = 0; e < cnt; ++e) r[e] = T();
    }
    used_ += b;
    return r;
  }
  char* base_;
  std::size_t bytes_;
  std::size_t used_ = 0;
};

// The values camrad / radctl compute once per call (the same for every column)
struct CamCall {
  bool dolw = false, dosw = false, doabsems = false;
  int ncol = 0;
  double co2vmr = 0, co2mmr = 0;              // RC:417-427 (the module's co2vmr / co2mmr)
  int oz_nm = 0, oz_np = 0;                   // oznint (RC:917-986)
  double oz_fact1 = 0, oz_fact2 = 0;
  double aer_fact1 = 0, aer_fact2 = 0;        // get_aerosol (RC:988-1169)
  double solcon = 0, eccf = 0;                // radctl's solcon; radinp's eccf
  double xtime = 0, radt = 0, gmt = 0, declin = 0, degrad = 0;
  double sindec = 0, cosdec = 0;              // sincos(declin): hoisted out of RC:496-508 in the object code
};

// radclwmx's local arrays and the arrays radtpl, trcpth, radems and radabs share (RC:4565-4808)
struct ColumnLw {
  A1 plco2, plh2o, plol, plos, aer_mpp, co2em, co2eml, cldp, ful, fsul, fdl, fsdl, fclb4, fclt4, tplnka, s2c, tcg, w,
      h2otr, co2t, tint, tint4, tlayr, tlayr4, emx, asort;
  A2 s, plh2ob, wb, abplnk1, abplnk2;
  A1 ucfc11, ucfc12, un2o0, un2o1, uch4, uco211, uco212, uco213, uco221, uco222, uco223, bn2o0, bn2o1, bch4, uptype;
  I1 kx1, kx2, nxs, ksort;
  I2 kxs;
  double tplnke = 0;
  I1 ncolmx;  // radclwmx's regions: ncolmx(irgn), irgn = 0..pverp (RC:4977-5058)
  // trcplk, radems, radabs
  A1 emplnk;  // (14)
  A1 h2oems, co2ems, o3ems, emstrc, pnmsq, dbvtly, dbvtit;
};

// radcswmx's local arrays for one column
struct ColumnSw {
  A1 pflx;                                             // (0:pverp)
  A1 uh2o, uo3, uco2, uo2;                             // (0:pver)
  A1 usul, ubg, usslt, ucphil, ucphob, ucb, uvolc;     // (pver)
  A2 udst;                                             // (ndstsz, pver)
  A1 wcl, gcl, fcl, wci, gci, fci, tauxar, wa, ga, fa;  // (0:pver)
  A2 rdir, rdif, tdir, tdif, explay, rdirc, rdifc, tdirc, tdifc, explayc;  // (nspint, 0:pver)
  A1 asort;                                            // (pverp)
  A2 wstr;                                             // (pverp, pverp)
  I2 ccon, cstr, icond, iconu, istrtd, istrtu;
  I1 istr, ksort, kx1, kx2, nstr, nuniqd, nuniqu;
  A2 exptdn, rdndif, rupdif, rupdir, tdntot;           // (0:pverp, nconfgmax)
  A1 exptdnc, rdndifc, rupdifc, rupdirc, tdntotc, fluxup, fluxdn, totfld, fswup, fswdn, fswupc, fswdnc;
};

// One column: camrad's ii-th column (pcols = ncol, pver = kte - kts + 1, CAM's level order: 1 = model top)
class Column {
 public:
  using Lw = ColumnLw;
  using Sw = ColumnSw;
  // The bytes of a column's block (the Column, then its arrays) and the Column made in a block of that many bytes
  // (8-byte aligned). t: device-accessible in the CUDA build (CamRad::dev_tables).
  static std::size_t block_bytes(const CamTables& t, int pver, int levsiz, int num_months, int paerlev);
  static CPPMPAS_HD Column* make(char* block, std::size_t bytes, const CamTables& t, int pver, int levsiz,
                                 int num_months, int paerlev) {
    const std::size_t head = (sizeof(Column) + 7) / 8 * 8;
    if (bytes < head) kernel_fail("CAM radiation: a column's block is smaller than its Column");
    return ::new (static_cast<void*>(block))
        Column(t, pver, levsiz, num_months, paerlev, block + head, bytes - head);
  }
  CPPMPAS_HD Column(const CamTables& t, int pver, int levsiz, int num_months, int paerlev, char* work,
                    std::size_t bytes);
  Column(const Column&) = delete;
  Column& operator=(const Column&) = delete;

  const CamTables& T;
  const int pver, pverp, levsiz, num_months, paerlev;
  bool lv = false;   // the column's lane bit in the loops over 1..ncol (see above)
  bool lvd = false;  // the lane bit among the day columns (radcswmx)

  // camrad's column inputs (RC:428-579, filled by camrad_column)
  double coszrs = 0, clat = 0, landfrac = 0, landm = 0, snowh = 0, icefrac = 0, lwups = 0, ps = 0;
  double asdir = 0, asdif = 0, aldir = 0, aldif = 0, m_psjp = 0, m_psjn = 0;
  A2 q;                // q(k, m), m = 1..3
  A1 cld, pmid, lnpmid, pdel, t, zm;  // (pver)
  A1 pint, lnpint;     // (pverp)
  A2 ozmixmj;          // (levsiz, num_months)
  A2 aerosoljp, aerosoljn;  // (paerlev, naer_c)
  const double* pin = nullptr;    // (levsiz)
  const double* m_hybi = nullptr; // (paerlev)

  // param_cldoptics_calc outputs (RC:1910-2030)
  A1 cicewp, cliqwp, emis, rel, rei;
  A1 pmxrgn;  // (pverp)
  int nmxrgn = 0;
  A1 tauxcl, tauxci;  // (0:pver)

  // radctl outputs (RC:1426-1909)
  A1 fsup, fsupc, fsdn, fsdnc, flup, flupc, fldn, fldnc;  // (pverp)
  A1 qrs, qrl;                                            // (pver)
  double fsns = 0, fsnt = 0, flns = 0, flnt = 0, swcf = 0, lwcf = 0, flut = 0, flwds = 0, sols = 0, soll = 0,
         solsd = 0, solld = 0, fsds = 0;

  // the column's slices of camrad's abstot_3d / absnxt_3d / emstot_3d (radclwmx reads them when doabsems is false
  // and radabs / radems write them when it is true); camrad copies them (RC:603-626, 683-704)
  A2 abstot;  // (pverp, pverp)
  A2 absnxt;  // (pver, 4)
  A1 emstot;  // (pverp)

  CPPMPAS_HD void param_cldoptics_calc();          // RC:1910-2030
  CPPMPAS_HD void radctl(const CamCall& c);        // RC:1426-1909
 private:
  Arena ar_;
  // radctl's local arrays
  A1 o3vmr, o3mmr, pbr, pnm, ozmix, rh, esat, qsat, n2o, ch4, cfc11, cfc12;
  A1 ficemr;                 // param_cldoptics_calc's ficemr (pver)
  A2 aerosol;                // (pver, naer_all)
  A2 aer_m, aer_p, aer_lev;  // get_aerosol's AEROSOLm / AEROSOLp (pver, naer); vert_interpolate's AEROSOL (pverp, naer)
  // radclwmx and the routines it calls; radcswmx
  Lw lw_;
  Sw sw_;

  double co2vmr_ = 0;   // the module's co2vmr of this call (radtpl reads it)
  double flutc_ = 0, fsntoa_ = 0, fsntoac_ = 0, solin_ = 0;
  CPPMPAS_HD void lw_alloc();
  CPPMPAS_HD void sw_alloc();
  CPPMPAS_HD void radozn();                                   // RC:7757-7871 (o3vmr)
  CPPMPAS_HD void radinp();                                   // RC:7609-7693
  CPPMPAS_HD void aqsat();                                    // CS:1677-1740
  CPPMPAS_HD void get_aerosol(const CamCall& c);              // RC:988-1169
  CPPMPAS_HD void vert_interpolate(double match_ps, const A2& aerosolc, const A2& aerosol_mmr);  // CS:1914-2098
  CPPMPAS_HD void trcmix();                                   // CS:1295-1429
  CPPMPAS_HD void radclwmx(const CamCall& c);                 // RC:4565-5512
  CPPMPAS_HD void radtpl();                                   // RC:4377-4562
  CPPMPAS_HD void radoz2();                                   // RC:7694-7754
  CPPMPAS_HD void trcpth(const CamCall& c);                   // CS:1523-1673
  CPPMPAS_HD void trcplk();                                   // CS:1431-1521
  CPPMPAS_HD void radems(const CamCall& c);                   // RC:3442-4375
  CPPMPAS_HD double trcems(int k, double up2, double th2o, double tco2, double to3);  // CS:1022-1293
  CPPMPAS_HD void radabs(const CamCall& c);                   // RC:2032-3438
  CPPMPAS_HD double trcab(int k1, int k2, double to3co2, double dw, double pnew, double dplh2o, double tco2,
                          double th2o, double to3);           // CS:441-725
  CPPMPAS_HD double trcabn(int k2, int kn, const double* tbar, const A2& bplnk, const double* winpl,
                           const double* pinpl, double tco2, double th2o, double to3, double dw, double up2,
                           double pnew, const double* uinpl);  // CS:729-1018
  CPPMPAS_HD void radcswmx(const CamCall& c);                 // RC:5514-7331
};

}  // namespace cppmpas::phys::cam
