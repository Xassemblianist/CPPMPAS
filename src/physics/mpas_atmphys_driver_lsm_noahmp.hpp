// SPDX-License-Identifier: GPL-3.0-or-later AND LicenseRef-UCAR-NoahMP
#pragma once
// MPAS-Atmosphere's Noah-MP path (config_lsm_scheme = 'sf_noahmp'), statement by statement, on the arrays of the
// MPAS pools (Fortran layout: (iCell) and (nSoilLevels / nSnowLevels / nzSnowLevels, iCell), 1-based). One rank, one
// thread: its..ite = 1..nCellsSolve (mpas_atmphys_lsm_noahmpinit.F:117-120).
//
//  * init_lsm_noahmp (mpas_atmphys_lsm_noahmpinit.F:33-104): noahmp_read_dimensions, noahmp_read_namelist,
//    NoahmpIOVarInitDefault (physics_noahmp/drivers/mpas/NoahmpIOVarInitMod.F90:466-845, the arrays this path
//    reads), NoahmpReadTable (NoahmpReadTableMod.F90, physics/noahmp/noahmp_tables.cpp) and noahmp_init (:219-544)
//    with NoahmpInitMain (NoahmpInitMainMod.F90:13-252) and NoahmpSnowInitMain (NoahmpSnowInitMod.F90:13-82);
//  * driver_lsm_noahmp (mpas_atmphys_driver_lsm_noahmp.F:1048-1083): lsm_noahmp_fromMPAS (:37-558),
//    lsm_noahmp_sounding_fromMPAS (:561-645), NoahmpDriverMain (drivers/mpas/NoahmpDriverMainMod.F90:33-229) with the
//    *VarInTransfer / *VarOutTransfer modules of drivers/mpas, and lsm_noahmp_toMPAS (:648-1045). NoahmpMain and
//    NoahmpMainGlacier are CPPWRF's kernel (physics/noahmp, SHARED_WITH_CPPWRF.md) with MPAS's revision
//    (DomainType::MpasRevision).
//
// The NoahmpIO structure (mpas_atmphys_vars' mpas_noahmp) is a copy of the pool arrays for most fields:
// lsm_noahmp_fromMPAS copies them in, NoahmpDriverMain reads and writes the copy, lsm_noahmp_toMPAS copies them back.
// Here the kernel reads and writes the pool arrays themselves, which gives the same values: every field toMPAS writes
// back is one fromMPAS copied in, except t2mvxy, t2mbxy, t2mxy, q2mvxy, q2mbxy, q2mxy, which only NoahmpIO keeps from
// step to step (NoahmpIoState: the land points' last values; noahmp_init's skin temperature or the -9999.0 of
// NoahmpIOVarInitDefault elsewhere). NoahmpDriverMain's whole-array statements (the acc_* zeroing, the ocean
// initialisation of the first step, the sea-ice points' sh2o and lai) reach the pools through toMPAS and are written
// there.
//
// The 23 config_noahmp_iopt_* options (NoahmpPools::iopt, physics/mpas_atmphys_control.hpp NoahmpIopt): the Registry
// defaults (dveg 4, crs 1, btr 1, runsrf 3, runsub 3, sfc 1, frz 1, inf 1, rad 3, alb 1, snf 1, tksno 1, tbot 2, stc 1,
// gla 1, rsf 4, soil 1, pedo 1, crop 0, irr 0, irrm 0, infdv 1, tdrn 0; Registry_noahmp.xml:52-165) and the other
// values check_physics_supported accepts (noahmp_options_refused: every value MPAS's code has but runsrf 8, runsub 5,
// soil 4, pedo /= 1, infdv /= 1, crop, irr, irrm, tdrn). soil 2 and 3 read the soil composition of the mesh pool
// (soilcl1-4, soilcomp; LI:309-320).
//
// config_urban_physics (NoahmpPools::sf_urban_physics, LI:281-286: 1 when true): MPAS runs no urban canopy model
// (module_sf_urban.F is called only by Noah's WRF driver, with sf_urban_physics = 0, mpas_atmphys_driver_lsm.F:37-38).
// With 1, Noah-MP's urban cells (ivgtyp == isurban or > urbtype_beg) take the vegetation tables of NATURAL and
// gvfmax = 96 % (CI:130-139) and, on a cold start, the vegetated initial state (IM:154-176). The urban irrigation
// (DM:186-197) never runs: it needs iri_urban == 1, and iri_urban is set only by NoahmpIOVarInitDefault with
// sf_urban_physics > 0 (NoahmpIOVarInitMod.F90:716-718, to undefined_int_neg), which LI:68 calls before LI:286 sets
// it, so iri_urban keeps the module variable's 0. The option is accepted with the Registry defaults of the
// config_noahmp_iopt_* options only (RGURB, mpas842-dbl-rgurb-001).
#include <string>
#include <vector>

#include "core/field.hpp"
#include "core/precision.hpp"
#include "physics/mpas_atmphys_control.hpp"
#include "physics/mpas_atmphys_interface.hpp"
#include "physics/noahmp/noahmp_tables.hpp"

namespace cppmpas::phys {

// The pool arrays the Noah-MP path reads or writes (Registry names). A kernel reads them through a managed copy.
#define CPPMPAS_NOAHMP_POOL_REAL(X)                                                                                  \
  X(shdmax) X(shdmin) X(vegfra) X(tmn) X(xice) X(xland) X(coszr) X(glw) X(gsw) X(sfc_albedo) X(swddir) X(swddif)    \
  X(sr) X(rainncv) X(snowncv) X(graupelncv) X(skintemp) X(hfx) X(qfx) X(lh) X(grdflx) X(smstav) X(smstot)          \
  X(sfcrunoff) X(udrunoff) X(snowc) X(snow) X(snowh) X(canwat) X(acsnom) X(acsnow) X(sfc_emiss) X(qsfc) X(lai)     \
  X(z0) X(znt)                                                                                                     \
  X(tvxy) X(tgxy) X(canicexy) X(canliqxy) X(eahxy) X(tahxy) X(cmxy) X(chxy) X(fwetxy) X(sneqvoxy) X(alboldxy)       \
  X(qsnowxy) X(qrainxy) X(wslakexy) X(zwtxy) X(waxy) X(wtxy) X(deeprechxy) X(rechxy) X(lfmassxy) X(rtmassxy)        \
  X(stmassxy) X(woodxy) X(grainxy) X(gddxy) X(stblcpxy) X(fastcpxy) X(xsaixy) X(taussxy)                           \
  X(t2mvxy) X(t2mbxy) X(t2mxy) X(q2mvxy) X(q2mbxy) X(q2mxy)                                                       \
  X(tradxy) X(neexy) X(gppxy) X(nppxy) X(fvegxy) X(runsfxy) X(runsbxy) X(ecanxy) X(edirxy) X(etranxy) X(fsaxy)     \
  X(firaxy) X(aparxy) X(psnxy) X(savxy) X(sagxy) X(rssunxy) X(rsshaxy) X(bgapxy) X(wgapxy) X(tgvxy) X(tgbxy)        \
  X(chvxy) X(chbxy) X(shgxy) X(shcxy) X(shbxy) X(evgxy) X(evbxy) X(ghvxy) X(ghbxy) X(irgxy) X(ircxy) X(irbxy)       \
  X(trxy) X(evcxy) X(chleafxy) X(chucxy) X(chv2xy) X(chb2xy) X(rs) X(qtdrain)                                      \
  X(pahxy) X(pahgxy) X(pahbxy) X(pahvxy) X(qintsxy) X(qintrxy) X(qdripsxy) X(qdriprxy) X(qthrosxy) X(qthrorxy)      \
  X(qsnsubxy) X(qmeltxy) X(qsnfroxy) X(qsubcxy) X(qfrocxy) X(qevacxy) X(qdewcxy) X(qfrzcxy) X(qmeltcxy)            \
  X(qsnbotxy) X(pondingxy) X(fpicexy) X(rainlsm) X(snowlsm) X(forctlsm) X(forcqlsm) X(forcplsm) X(forczlsm)         \
  X(forcwlsm) X(acc_ssoilxy) X(acc_qinsurxy) X(acc_qsevaxy) X(eflxbxy) X(soilenergy) X(snowenergy) X(canhsxy)       \
  X(acc_dwaterxy) X(acc_prcpxy) X(acc_ecanxy) X(acc_etranxy) X(acc_edirxy)                                         \
  X(irwatsi) X(ireloss) X(irrsplh) X(irwatmi) X(irmivol) X(irwatfi) X(irfivol)
#define CPPMPAS_NOAHMP_POOL_SOIL(X) X(dzs) X(sh2o) X(smois) X(tslb)
#define CPPMPAS_NOAHMP_POOL_SNOW(X) X(tsnoxy) X(snicexy) X(snliqxy) X(zsnsoxy)
#define CPPMPAS_NOAHMP_POOL_INT(X) X(isltyp) X(ivgtyp) X(isnowxy) X(irnumsi) X(irnummi) X(irnumfi)

struct NoahmpPools {
  int nCellsSolve = 0, nSoilLevels = 0, nSnowLevels = 0, nVertLevels = 0;
  bool microp = false, convection = false;  // config_microp_scheme / config_convection_scheme /= 'off'
#define CPPMPAS_X(a) FView<real> a;
  CPPMPAS_NOAHMP_POOL_REAL(CPPMPAS_X) CPPMPAS_NOAHMP_POOL_SOIL(CPPMPAS_X) CPPMPAS_NOAHMP_POOL_SNOW(CPPMPAS_X)
#undef CPPMPAS_X
#define CPPMPAS_X(a) FView<int> a;
  CPPMPAS_NOAHMP_POOL_INT(CPPMPAS_X)
#undef CPPMPAS_X
  FView<real> raincv;  // a field of the convection packages: read only with a convection scheme
  NoahmpIopt iopt;     // &physics_lsm_noahmp (noahmp_read_namelist, LI:144-206)
  int sf_urban_physics = 0;  // LI:285-286: 1 with config_urban_physics = true
  // the soil composition (mesh pool, package sf_noahmp_in), read only with iopt.soil > 1 (LI:309-320): soilcl1-4
  // (iCell), soilcomp (nSoilComps, iCell)
  FView<const real> soilcl1, soilcl2, soilcl3, soilcl4, soilcomp;
  // mesh, state (time level 1) and diag of lsm_noahmp_sounding_fromMPAS and noahmp_init
  FView<const real> latCell, zgrid, theta_m, scalars, exner, pressure_base, pressure_p, uReconstructZonal,
      uReconstructMeridional;
  int index_qv = 0;
};

// The NoahmpIO arrays that only NoahmpIO keeps between steps (see the file comment), and its scalars
struct NoahmpIoState {
  WorkArray t2mvxy, t2mbxy, t2mxy, q2mvxy, q2mbxy, q2mxy;  // (its:ite), 0-based i - 1
  real dzs[4] = {};  // dzs(1:nsoil) of the first cell (noahmp_init: mpas_noahmp%dzs(ns) = dzs(ns,its))
  real dtbl = 0;     // the clock's time step (noahmp_init)
  int nsoil = 0, nsnow = 0;
  bool restart_flag = false;
  noahmp::NoahmpTables tables;  // NoahmpReadTable
  // the kernels' copies (CUDA build, managed memory): the tables once, at init_lsm_noahmp; the pools' views at
  // every step, in the same block (kernel_ptr_kept: driver_lsm_noahmp runs inside physics_driver's AsyncRegion)
  KernelCopy<noahmp::NoahmpTables> tables_k;
  KernelCopy<NoahmpPools> pools_k;
};

// NoahmpTable.TBL as NoahmpReadTableMod.F90's namelist reads take it (read(15, noahmp_*_parameters), :95-98, 788-833;
// gfortran 14.2.0's namelist input), for CPPWRF's shared table reader (noahmp/noahmp_tables.cpp, unchanged): the
// file itself when the reader takes it the same way, else the groups written out with one 'NAME = values' record per
// name: values [r*]c spelled for strtod (physics/fortran_list_read.hpp), null values and later assignments merged as
// gfortran assigns them (a later assignment overrides the elements it gives), MPAS's INTEGER variables in integer
// form only, NROOT (REAL, used truncated) as its truncation. Refused: subscripted or component names, a null element
// that no assignment sets, Inf / NaN, \v / \f and the forms gfortran rejects. Empty for a missing file
std::string noahmp_table_as_read(const std::string& path);
// the INTEGER namelist variables of NoahmpReadTableMod.F90 the check above uses (upper case; unit_inputs pins them
// against the MPAS source)
std::vector<std::string> noahmp_integer_keys();

// mpas_atmphys_lsm_noahmpinit.F:33-104 (init_lsm_noahmp). mminlu: the land-use data set; table_dir holds
// NoahmpTable.TBL; dt the clock's time step.
void init_lsm_noahmp(bool config_do_restart, const std::string& mminlu, const std::string& table_dir, real dt,
                     NoahmpPools& p, NoahmpIoState& io);
// mpas_atmphys_driver_lsm_noahmp.F:1048-1083 (driver_lsm_noahmp) for the cells its..ite: year, month, day and
// curr_julday of mpas_atmphys_manager (physics_timetracker), xice_threshold of mpas_atmphys_vars
void driver_lsm_noahmp(int itimestep, int year, int month, int day, real curr_julday, real xice_threshold,
                       NoahmpPools& p, NoahmpIoState& io, int its, int ite);

}  // namespace cppmpas::phys
