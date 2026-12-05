// SPDX-License-Identifier: GPL-3.0-or-later
// See mpas_atmphys_driver_oml.hpp. DO = src/core_atmosphere/physics/mpas_atmphys_driver_oml.F,
// IN = physics/mpas_atmphys_init.F (MPAS v8.4.2).
#include "physics/mpas_atmphys_driver_oml.hpp"

#include "core/backend.hpp"
#include "core/libm.hpp"
#include "physics/mpas_atmphys_constants.hpp"
#include "physics/sf_oml.hpp"

namespace cppmpas::phys {

OmlPools oml_pools(RegistryPools& p, const FArray<real>& uReconstructZonal, const FArray<real>& uReconstructMeridional,
                   const FArray<real>& latCell) {
  OmlPools q;
  q.t_oml = p.v("t_oml");
  q.h_oml = p.v("h_oml");
  q.hu_oml = p.v("hu_oml");
  q.hv_oml = p.v("hv_oml");
  q.t_oml_initial = p.R("t_oml_initial").cview();
  q.t_oml_200m_initial = p.R("t_oml_200m_initial").cview();
  q.h_oml_initial = p.R("h_oml_initial").cview();
  q.hfx = p.R("hfx").cview();
  q.lh = p.R("lh").cview();
  q.gsw = p.R("gsw").cview();
  q.glw = p.R("glw").cview();
  q.sfc_emiss = p.R("sfc_emiss").cview();
  q.ust = p.R("ust").cview();
  q.xland = p.R("xland").cview();
  q.sst = p.v("sst");
  q.skintemp = p.v("skintemp");
  q.uReconstructZonal = uReconstructZonal.cview();
  q.uReconstructMeridional = uReconstructMeridional.cview();
  q.latCell = latCell.cview();
  return q;
}

namespace {
// omega: mpas_constants.F:45 (a parameter: 2.*omega folds to the exact double of 2*7.29212e-5); stbolt:
// mpas_atmphys_constants.F:71; gravity: mpas_constants.F:46
constexpr real omega = real(7.29212e-5);
}  // namespace

void driver_oml1d(const OmlPools& q, int nCellsSolve, real dt_pbl, real oml_gamma, real oml_relaxation_time) {
  parallel_for(1, nCellsSolve, [=] CPPMPAS_LAMBDA(int iCell) {  // DO:126-142
    if (q.xland(iCell) > real(1.5)) {                             // DO:129: an ocean point
      // DO:130: sin(latCell) is a scalar call of libm's sin (the loop calls oml1d, which is in another module, so
      // gfortran does not vectorise it)
      const real f_coriolis = real(2.) * omega * libm::sin(q.latCell(iCell));
      sfoml::oml1d(q.t_oml(iCell), q.t_oml_initial(iCell), q.h_oml(iCell), q.h_oml_initial(iCell), q.hu_oml(iCell),
                   q.hv_oml(iCell), q.skintemp(iCell), q.hfx(iCell), q.lh(iCell), q.gsw(iCell), q.glw(iCell),
                   q.t_oml_200m_initial(iCell), q.uReconstructZonal(1, iCell), q.uReconstructMeridional(1, iCell),
                   q.ust(iCell), f_coriolis, q.sfc_emiss(iCell), physics_constants::stbolt,
                   physics_constants::gravity, dt_pbl, oml_gamma, oml_relaxation_time);  // DO:131-136
      q.sst(iCell) = q.skintemp(iCell);  // DO:138
    }
  });
}

void physics_init_oml1d(bool config_do_restart, real config_oml_hml0, int nCellsSolve, RegistryPools& p) {
  if (config_do_restart) return;  // IN:348: the restart file holds the state (Registry.xml:916-922)
  auto &t_oml = p.R("t_oml"), &t_oml_initial = p.R("t_oml_initial"), &t_oml_200m_initial = p.R("t_oml_200m_initial");
  auto &h_oml = p.R("h_oml"), &h_oml_initial = p.R("h_oml_initial"), &hu_oml = p.R("hu_oml"), &hv_oml = p.R("hv_oml");
  auto& sst = p.R("sst");
  for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {  // IN:350-353
    t_oml(iCell) = sst(iCell);
    t_oml_initial(iCell) = sst(iCell);
  }
  if (config_oml_hml0 > real(0.)) {  // IN:354-361
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      h_oml(iCell) = config_oml_hml0;
      h_oml_initial(iCell) = config_oml_hml0;
      hu_oml(iCell) = real(0.);
      hv_oml(iCell) = real(0.);
      t_oml_200m_initial(iCell) = sst(iCell) - real(5.);
    }
  } else if (config_oml_hml0 == real(0.)) {  // IN:362-369: the climatological depth h_oml_initial of the input stream
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      h_oml(iCell) = h_oml_initial(iCell);
      hu_oml(iCell) = real(0.);
      hv_oml(iCell) = real(0.);
      t_oml_200m_initial(iCell) = sst(iCell) - real(5.);
    }
  } else {  // IN:370-378
    for (int iCell = 1; iCell <= nCellsSolve; ++iCell) {
      h_oml(iCell) = h_oml_initial(iCell);
      // IN:375-376: (t > 200.) .and. (t <= 200.) is never true, so t_oml_200m_initial keeps its input value
      if ((t_oml_200m_initial(iCell) > real(200.)) && (t_oml_200m_initial(iCell) <= real(200.)))
        t_oml_200m_initial(iCell) = sst(iCell);
    }
  }
}

}  // namespace cppmpas::phys
