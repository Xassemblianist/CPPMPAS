// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The local arrays of radclwmx (with radtpl, trcpth, radems, radabs) and of radcswmx for one column
// (cam_column.hpp), shared by cam_lw.cpp, cam_sw.cpp and cam_rad.cpp.
#include "physics/cam/cam_column.hpp"

namespace cppmpas::phys::cam {

// radclwmx's local arrays and the arrays radtpl, trcpth, radems and radabs share (RC:4565-4808)
struct Column::Lw {
  A1 plco2, plh2o, plol, plos, aer_mpp, co2em, co2eml, cldp, ful, fsul, fdl, fsdl, fclb4, fclt4, tplnka, s2c, tcg, w,
      h2otr, co2t, tint, tint4, tlayr, tlayr4, emx, asort;
  A2 s, plh2ob, wb, abplnk1, abplnk2;
  A1 ucfc11, ucfc12, un2o0, un2o1, uch4, uco211, uco212, uco213, uco221, uco222, uco223, bn2o0, bn2o1, bch4, uptype;
  I1 kx1, kx2, nxs, ksort;
  I2 kxs;
  double tplnke = 0;
  // trcplk, radems, radabs
  A1 emplnk;  // (14)
  A1 h2oems, co2ems, o3ems, emstrc, pnmsq, dbvtly, dbvtit;
};

// radcswmx's local arrays for one column
struct Column::Sw {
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

}  // namespace cppmpas::phys::cam
