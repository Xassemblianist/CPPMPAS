// SPDX-License-Identifier: GPL-3.0-or-later
// physics/mpas_atmphys_update_surface.F (US): physics_update_sst, physics_update_sstskin, physics_update_deepsoiltemp.
// The reference build compiles the file with gfortran -O3 -fdefault-real-8 -fdefault-double-8: every literal is a
// double, and its object code (atmosphere_model of mpas-build, __mpas_atmphys_update_surface_MOD_*) has scalar SSE2
// arithmetic, no FMA, and scalar calls of pow and exp (glibc's, through core/libm.hpp).
#include "physics/mpas_atmphys_update_surface.hpp"

#include <cmath>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::phys {

void physics_update_sst(bool config_frac_seaice, real xice_threshold, int nCellsSolve, RegistryPools& p) {
  const int nSoilLevels = p.R("tslb").extent(0);
  const int isice = p.I("isice_lu")(1), iswater = p.I("iswater_lu")(1);
  auto &isltyp = p.I("isltyp"), &ivgtyp = p.I("ivgtyp");
  auto &vegfra = p.R("vegfra"), &sfc_albbck = p.R("sfc_albbck"), &sst = p.R("sst"), &tmn = p.R("tmn");
  auto &tsk = p.R("skintemp"), &tslb = p.R("tslb"), &sh2o = p.R("sh2o"), &smois = p.R("smois");
  auto &snow = p.R("snow"), &snowc = p.R("snowc"), &snowh = p.R("snowh"), &seaice = p.R("seaice");
  auto &xice = p.R("xice"), &xland = p.R("xland");
  auto &sfc_albedo = p.R("sfc_albedo"), &sfc_emiss = p.R("sfc_emiss"), &sfc_emibck = p.R("sfc_emibck");
  auto& xicem = p.R("xicem");

  if (config_frac_seaice) {  // US:184-198
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell)
      if (xice(iCell) < xice_threshold) xice(iCell) = real(0.);
  } else {
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      if (xice(iCell) >= xice_threshold)
        xice(iCell) = real(1.);
      else
        xice(iCell) = real(0.);
    }
  }

  // US:201-208: sfc_albedo and sfc_emiss of the earlier sea ice xicem, scaled to the new xice
  if (config_frac_seaice) {
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      if (xice(iCell) != xicem(iCell) && xicem(iCell) >= xice_threshold) {
        sfc_albedo(iCell) = real(0.08) + (sfc_albedo(iCell) - real(0.08)) * xice(iCell) / xicem(iCell);
        sfc_emiss(iCell) = real(0.98) + (sfc_emiss(iCell) - real(0.98)) * xice(iCell) / xicem(iCell);
      }
    }
  }

  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {  // US:213-282
    if (xland(iCell) >= real(1.5) && xice(iCell) >= xice_threshold && xicem(iCell) < xice_threshold) {
      // US:216-237: sea-ice points are converted to land points
      ivgtyp(iCell) = isice;
      isltyp(iCell) = 16;
      vegfra(iCell) = real(0.);
      xland(iCell) = real(1.);
      tmn(iCell) = real(271.4);
      for (int iSoil = 1; iSoil <= nSoilLevels; ++iSoil) {
        tslb(iSoil, iCell) = tsk(iCell);
        smois(iSoil, iCell) = real(1.0);
        sh2o(iSoil, iCell) = real(0.0);
      }
      sfc_albedo(iCell) = real(0.80) * xice(iCell) + real(0.08) * (real(1.) - xice(iCell));
      sfc_emiss(iCell) = real(0.98) * xice(iCell) + real(0.98) * (real(1.) - xice(iCell));
      sfc_albbck(iCell) = real(0.80);
      sfc_emibck(iCell) = real(0.98);
    } else if (xland(iCell) < real(1.5) && xice(iCell) < xice_threshold && xicem(iCell) >= xice_threshold) {
      // US:239-263: land points turn to water points
      ivgtyp(iCell) = iswater;
      isltyp(iCell) = 14;
      vegfra(iCell) = real(0.);
      xland(iCell) = real(2.);
      tmn(iCell) = sst(iCell);
      snowc(iCell) = 0;
      snow(iCell) = real(0.0);
      snowh(iCell) = real(0.0);
      sfc_albedo(iCell) = real(0.08);
      sfc_albbck(iCell) = real(0.08);
      sfc_emiss(iCell) = real(0.98);
      sfc_emibck(iCell) = real(0.98);
      for (int iSoil = 1; iSoil <= nSoilLevels; ++iSoil) {
        tslb(iSoil, iCell) = sst(iCell);
        smois(iSoil, iCell) = real(1.0);
        sh2o(iSoil, iCell) = real(1.0);
      }
    } else if (xice(iCell) < xice_threshold && xicem(iCell) < xice_threshold) {  // US:265-268
      xice(iCell) = real(0.);
    }
    if (xland(iCell) >= real(1.5)) {  // US:271-276
      tsk(iCell) = sst(iCell);
      for (int iSoil = 1; iSoil <= nSoilLevels; ++iSoil) tslb(iSoil, iCell) = real(273.16);
    }
  }

  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {  // US:284-291: the sea-ice flag; xice saved for the next update
    xicem(iCell) = xice(iCell);
    seaice(iCell) = real(0.);
    if (xice(iCell) > real(0.)) seaice(iCell) = real(1.);
  }
}

namespace {

// gfortran's MAX(a, b) / MIN(a, b) of two doubles as the reference object code computes them: maxsd / minsd with the
// first operand of the instruction as written below (dest > src ? dest : src; a tie or a NaN gives src)
inline real maxsd(real dest, real src) { return dest > src ? dest : src; }
inline real minsd(real dest, real src) { return dest < src ? dest : src; }

}  // namespace

void physics_update_sstskin(real dt, int nCellsSolve, RegistryPools& p) {
  auto &tsk = p.R("skintemp"), &sst = p.R("sst"), &xland = p.R("xland");
  auto &sstsk = p.R("sstsk"), &dtc1 = p.R("sstsk_dtc"), &dtw1 = p.R("sstsk_dtw"), &emiss = p.R("sfc_emiss");
  auto &glw = p.R("glw"), &gsw = p.R("gsw"), &hfx = p.R("hfx"), &qfx = p.R("qfx"), &ust = p.R("ust");

  // US:351-352 parameters: z1=3., an=.3, zk=.4, rho=1.2, rhow=1025., cw=4190., g=9.8, znuw=1.e-6, zkw=1.4e-7
  constexpr real z1 = real(3.), an = real(.3), zk = real(.4), rhow = real(1025.), cw = real(4190.), g = real(9.8), znuw = real(1.e-6), zkw = real(1.4e-7);
  // Products of parameters that gfortran folds at compile time (the reference's .rodata holds these doubles; each
  // equals the left-to-right IEEE double evaluation written next to it):
  constexpr real rhow_cw = rhow * cw;            // 4294750.0
  constexpr real one_over_rhow_cw = real(1.) / rhow_cw;  // max(1./(rhow*cw),-q): 0x1.f40679ebb91fep-23
  constexpr real g16 = real(16.) * g;                  // 16.*g of con4: 156.8
  constexpr real znuw3 = znuw * znuw * znuw;     // znuw**3: 0x1.2725dd1d243abp-60
  constexpr real zkw2 = zkw * zkw;               // zkw**2: 0x1.61150bc41c975p-46
  constexpr real g5z1 = real(5.) * z1 * g;             // 5.*z1*g of con1: 147.0
  constexpr real zkg = zk * g;                   // zk*g of con2: 0x1.f5c28f5c28f5dp+1
  constexpr real an1 = an + real(1.);                  // (an+1.): 1.3
  constexpr real an1_an = an1 / an;              // (an+1.) / an: 0x1.1555555555556p+2
  // sqrt(rho/rhow) (folded: 0x1.184c0ffddaa3cp-5) and f1 = 1. -0.27*exp(-2.8*z1)-0.45*exp(-0.07*z1) (US:409, the
  // "TEMPORARY KLUDGE", folded with MPFR: 0x1.4535d67ccd09bp-1); constexpr C++ has neither function, so the folded
  // doubles of the reference are written out
  constexpr real sqrt_rho_rhow = 0x1.184c0ffddaa3cp-5;
  constexpr real f1 = 0x1.4535d67ccd09bp-1;
#if defined(CPPMPAS_SINGLE_PRECISION)
  // MPAS single folds the same expressions in binary32 (one rounding per operation, the intrinsics correctly
  // rounded); the .rodata floats of the single executable's physics_update_sstskin (objdump of the mpas-8.4.2-single
  // asset) are the doubles above rounded to float, and the float products of the parameters
  static_assert(sqrt_rho_rhow == 0x1.184c10p-5f && f1 == 0x1.4535d6p-1f);
  static_assert(rhow_cw == 0x1.062178p+22f && one_over_rhow_cw == 0x1.f4067ap-23f && g16 == 0x1.39999ap+7f &&
                znuw3 == 0x1.2725dcp-60f && zkw2 == 0x1.61150ap-46f && g5z1 == 147.0f && zkg == 0x1.f5c290p+1f &&
                an1 == 0x1.4cccccp+0f && an1_an == 0x1.155554p+2f);
#endif

  for (int iCell = 1; iCell <= nCellsSolve; ++iCell)  // US:384-387
    if (xland(iCell) >= real(1.5)) tsk(iCell) = sst(iCell);

  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {  // US:389-457
    if (!(xland(iCell) >= real(1.5))) continue;
    const real s2 = sstsk(iCell) * sstsk(iCell);  // sstsk**4: (x*x)*(x*x), as gfortran expands it
    const real qo = glw(iCell) - emiss(iCell) * physics_constants::stbolt * (s2 * s2) - real(2.5e6) * qfx(iCell) - hfx(iCell);
    const real swo = gsw(iCell);
    const real us = maxsd(real(0.01), ust(iCell));  // max(ust(iCell),0.01)
    const real tb = tsk(iCell) - real(273.15);
    real dtwo = dtw1(iCell);
    const real delt = dt;

    const real q = qo / rhow_cw;
    const real sw = swo / rhow_cw;
    // cool skin
    real dtc = real(0.0);
    real alw = real(1.e-5) * maxsd(tb, real(1.));
    const real con4 = g16 * alw * znuw3 / zkw2;
    real usw = sqrt_rho_rhow * us;
    const real usw2 = usw * usw;
    const real con5 = con4 / (usw2 * usw2);  // usw**4
    const real q2 = maxsd(-q, one_over_rhow_cw);
    const real zlan = real(6.) / libm::pow(real(1.) + libm::pow(con5 * q2, real(0.75)), real(0.333));
    const real dep = zlan * znuw / usw;  // skin layer depth (m)
    real fs = real(0.065) + real(11.) * dep - (real(6.6e-5) / dep) * (real(1.) - libm::exp(-dep / real(8.e-4)));
    fs = maxsd(fs, real(0.01));            // fract. of solar rad. absorbed in sublayer
    dtc = dep * (q + sw * fs) / zkw;  // cool skin temp. diff (deg C)
    dtc = minsd(dtc, real(0.));
    // warm layer (X. Zeng)
    real dtw = real(0.0);
    alw = real(1.e-5) * maxsd(tb, real(1.));
    const real con1 = std::sqrt(g5z1 * alw / an);
    const real con2 = zkg * alw;
    real qn = q + sw * f1;
    usw = sqrt_rho_rhow * us;
    if (dtwo > real(0.) && qn < real(0.)) {  // US:431-434
      const real qn1 = std::sqrt(dtwo) * usw2 / con1;  // usw**2
      qn = maxsd(qn1, qn);
    }
    const real zeta = z1 * con2 * qn / (usw2 * usw);  // usw**3: (x*x)*x
    real phi;
    if (zeta > real(0.))
      phi = real(1.) + real(5.) * zeta;
    else
      phi = real(1.) / std::sqrt(real(1.) - real(16.) * zeta);
    const real con3 = zk * usw / (z1 * phi);
    dtw = (dtwo + an1_an * (q + sw * f1) * delt / z1) / (real(1.) + an1 * con3 * delt);  // use all SW flux
    dtw = maxsd(dtw, real(0.));  // max(0.,dtw)
    dtwo = dtw;
    const real ts = tb + dtw + dtc;
    // skinmax / skinmin (amax1 / amin1 of ts-tb) are never read
    sstsk(iCell) = ts + real(273.15);  // convert ts (in C) to sstsk (in K)
    dtc1(iCell) = dtc;           // dtc always in C
    dtw1(iCell) = dtw;           // dtw always in C
  }

  for (int iCell = 1; iCell <= nCellsSolve; ++iCell)  // US:459-462
    if (xland(iCell) >= real(1.5)) tsk(iCell) = sstsk(iCell);
}

int deepsoiltemp_update_kind(bool LeapYear, real dt, real julian_in) {
  const real yrday = LeapYear ? real(366.) : real(365.);  // US:510-514
  // US:525: nint is lround (gfortran calls lround@plt), the integer converted back to a double
  const real deltat = (julian_in - static_cast<real>(static_cast<int>(std::lround(julian_in)))) * real(24.) * real(3600.);
  if (!(std::fabs(deltat) <= dt / 2)) return 0;  // US:533: not the end of a day
  const real julian = julian_in - real(1.) + dt / (real(3600.) * real(24.));  // US:534
  return yrday - julian <= real(1.) ? 2 : 1;  // US:554
}

void physics_update_deepsoiltemp(bool LeapYear, real dt, real julian_in, int nCellsSolve, RegistryPools& p) {
  auto &nsteps_accum = p.R("nsteps_accum"), &ndays_accum = p.R("ndays_accum"), &tday_accum = p.R("tday_accum");
  auto &tyear_accum = p.R("tyear_accum"), &tyear_mean = p.R("tyear_mean"), &tlag = p.R("tlag");
  auto &tmn = p.R("tmn"), &tsk = p.R("skintemp");
  const int nLags = tlag.extent(0);
  constexpr real tconst = real(0.6);

  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {  // US:517-522
    tday_accum(iCell) = tday_accum(iCell) + tsk(iCell) * dt;
    nsteps_accum(iCell) = nsteps_accum(iCell) + dt;
  }

  const int kind = deepsoiltemp_update_kind(LeapYear, dt, julian_in);
  if (kind != 0) {  // US:533-563: the end of the day
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      real tprior = real(0.);  // US:539-544
      for (int iLag = 1; iLag <= nLags; ++iLag) tprior = tprior + tlag(iLag, iCell);
      tprior = tprior / nLags;
      tmn(iCell) = tconst * tyear_mean(iCell) + (1 - tconst) * tprior;
      for (int iLag = 1; iLag <= nLags - 1; ++iLag) tlag(iLag, iCell) = tlag(iLag + 1, iCell);  // US:547-551
      tlag(nLags, iCell) = tday_accum(iCell) / nsteps_accum(iCell);
      tday_accum(iCell) = real(0.0);
      nsteps_accum(iCell) = real(0.0);
      if (kind == 2) {  // US:554-561: the end of the year
        tyear_mean(iCell) = tyear_accum(iCell) / ndays_accum(iCell);
        tyear_accum(iCell) = real(0.);
        ndays_accum(iCell) = real(0.0);
      } else {
        tyear_accum(iCell) = tyear_accum(iCell) + tlag(nLags, iCell);
        ndays_accum(iCell) = ndays_accum(iCell) + real(1.);
      }
    }
  }
}

}  // namespace cppmpas::phys
