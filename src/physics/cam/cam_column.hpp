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
#include <memory>
#include <vector>

#include "physics/cam/cam_tables.hpp"

namespace cppmpas::phys::cam {

// 1-based (Fortran) views on a column's arrays
struct A1 {
  double* p = nullptr;
  int lo = 1;
  double& operator()(int k) const { return p[k - lo]; }
};
struct A2 {
  double* p = nullptr;
  int lo1 = 1, n1 = 0, lo2 = 1;
  double& operator()(int a, int b) const { return p[(a - lo1) + std::ptrdiff_t(b - lo2) * n1]; }
};
struct A3 {
  double* p = nullptr;
  int lo1 = 1, n1 = 0, lo2 = 1, n2 = 0, lo3 = 1;
  double& operator()(int a, int b, int c) const {
    return p[(a - lo1) + std::ptrdiff_t(n1) * ((b - lo2) + std::ptrdiff_t(n2) * (c - lo3))];
  }
};
struct I1 {
  int* p = nullptr;
  int lo = 1;
  int& operator()(int k) const { return p[k - lo]; }
};
struct I2 {
  int* p = nullptr;
  int lo1 = 1, n1 = 0, lo2 = 1;
  int& operator()(int a, int b) const { return p[(a - lo1) + std::ptrdiff_t(b - lo2) * n1]; }
};

// The arrays of one column, allocated once for the column size and reused for every column of a call.
class Arena {
 public:
  A1 a1(int lo, int hi);
  A2 a2(int lo1, int hi1, int lo2, int hi2);
  A3 a3(int lo1, int hi1, int lo2, int hi2, int lo3, int hi3);
  I1 i1(int lo, int hi);
  I2 i2(int lo1, int hi1, int lo2, int hi2);

 private:
  std::vector<std::unique_ptr<double[]>> d_;
  std::vector<std::unique_ptr<int[]>> i_;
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

// One column: camrad's ii-th column (pcols = ncol, pver = kte - kts + 1, CAM's level order: 1 = model top)
class Column {
 public:
  Column(const CamTables& t, int pver, int levsiz, int num_months, int paerlev);
  ~Column();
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

  void param_cldoptics_calc();          // RC:1910-2030
  void radctl(const CamCall& c);        // RC:1426-1909
 private:
  Arena ar_;
  // radctl's local arrays
  A1 o3vmr, o3mmr, pbr, pnm, ozmix, rh, esat, qsat, n2o, ch4, cfc11, cfc12;
  A2 aerosol;                // (pver, naer_all)
  A2 aer_m, aer_p, aer_lev;  // get_aerosol's AEROSOLm / AEROSOLp (pver, naer); vert_interpolate's AEROSOL (pverp, naer)
  // radclwmx and the routines it calls
  struct Lw;
  std::unique_ptr<Lw> lw_;
  struct Sw;
  std::unique_ptr<Sw> sw_;

  double co2vmr_ = 0;   // the module's co2vmr of this call (radtpl reads it)
  double flutc_ = 0, fsntoa_ = 0, fsntoac_ = 0, solin_ = 0;
  void lw_alloc();
  void sw_alloc();
  void radozn();                                   // RC:7757-7871 (o3vmr)
  void radinp();                                   // RC:7609-7693
  void aqsat();                                    // CS:1677-1740
  void get_aerosol(const CamCall& c);              // RC:988-1169
  void vert_interpolate(double match_ps, const A2& aerosolc, const A2& aerosol_mmr);  // CS:1914-2098
  void trcmix();                                   // CS:1295-1429
  void radclwmx(const CamCall& c);                 // RC:4565-5512
  void radtpl();                                   // RC:4377-4562
  void radoz2();                                   // RC:7694-7754
  void trcpth(const CamCall& c);                   // CS:1523-1673
  void trcplk();                                   // CS:1431-1521
  void radems(const CamCall& c);                   // RC:3442-4375
  double trcems(int k, double up2, double th2o, double tco2, double to3);  // CS:1022-1293
  void radabs(const CamCall& c);                   // RC:2032-3438
  double trcab(int k1, int k2, double to3co2, double dw, double pnew, double dplh2o, double tco2, double th2o,
               double to3);                        // CS:441-725
  double trcabn(int k2, int kn, const double* tbar, const A2& bplnk, const double* winpl, const double* pinpl,
                double tco2, double th2o, double to3, double dw, double up2, double pnew,
                const double* uinpl);              // CS:729-1018
  void radcswmx(const CamCall& c);                 // RC:5514-7331
};

}  // namespace cppmpas::phys::cam
