// SPDX-License-Identifier: GPL-3.0-or-later
// The LES dissipation models of src/core_atmosphere/dynamics/mpas_atm_dissipation_models.F (DM) and their calls in
// atm_compute_dyn_tend (TI = mpas_atm_time_integration.F); see atm_dissipation_models.hpp. Statement by statement,
// each expression evaluated left to right as gfortran evaluates the Fortran (no FMA, no reassociation).
#include "core_atmosphere/atm_dissipation_models.hpp"

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core/namelist.hpp"
#include "core/views.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas {

namespace {

namespace pc = physics_constants;

// src/framework/mpas_constants.F:43-56 (prandtl = 1.0) and the DM module parameters (DM:26-28)
constexpr real prandtl = real(1.0);
constexpr real epsilon_bv = real(1.e-06);
constexpr real c_k = real(0.25);
// calculate_n2's constants (DM:470): with DO_PHYSICS, svp1 ... ep_2 of mpas_atmphys_constants; cp, gravity and rvord
// of mpas_constants (Cp is cp: Fortran names are case-insensitive)
constexpr real qc_cr = real(0.00001);  // DM:496
// folded by gfortran as by the compiler here: 1000.*svp1 (611.1999999999999, 0x6f4988), xlv*xlv (6.25e12, 0x6f4998),
// xlv/cp (2488.8003982080636, 0x6f49a0); 1.9*c_k and max(0., 0.93 - 1.9*c_k) of DM:427 (0x6f49b8, 0x6f49b0)
constexpr real esw_scale = real(1000.) * pc::svp1;
constexpr real xlv_xlv = pc::xlv * pc::xlv;
constexpr real xlv_cp = pc::xlv / pc::cp;
constexpr real c_diss_a = real(1.9) * c_k;
constexpr real c_diss_b = (real(0.0) > real(0.93) - real(1.9) * c_k) ? real(0.0) : real(0.93) - real(1.9) * c_k;
static_assert(c_diss_a == real(0.475) && c_diss_b == real(0.45500000000000007), "DM:427 constants as the reference folds them");

std::string rtrim(std::string s) {
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s;
}

}  // namespace

int les_model_from_string(const std::string& str) {  // DM:57-78
  const std::string s = rtrim(str);
  if (s == "none") return LES_MODEL_NONE;
  if (s == "3d_smagorinsky") return LES_MODEL_3D_SMAGORINSKY;
  if (s == "prognostic_1.5_order") return LES_MODEL_PROGNOSTIC_15_ORDER;
  return LES_INVALID_OPT;
}

int les_surface_from_string(const std::string& str) {  // DM:95-116
  const std::string s = rtrim(str);
  if (s == "none") return LES_SURFACE_NONE;
  if (s == "specified") return LES_SURFACE_SPECIFIED;
  if (s == "varying") return LES_SURFACE_VARYING;
  return LES_INVALID_OPT;
}

LesConfig read_les_config(const std::string& namelist_path) {
  const auto kv = effective_namelist(namelist_path);
  auto get = [&](const char* k) -> const std::string& {
    const auto it = kv.find(k);
    if (it == kv.end()) throw Error(std::string("read_les_config: option ") + k + " is not in the Registry table");
    return it->second;
  };
  LesConfig c;
  c.config_les_model = get("config_les_model");      // Registry.xml:149
  c.config_les_surface = get("config_les_surface");  // :154
  c.config_surface_heat_flux = c_strtoreal(get("config_surface_heat_flux"));          // :159
  c.config_surface_moisture_flux = c_strtoreal(get("config_surface_moisture_flux"));  // :164
  c.config_surface_drag_coefficient = c_strtoreal(get("config_surface_drag_coefficient"));  // :169
  c.model = les_model_from_string(c.config_les_model);        // TI:6068
  c.surface = les_surface_from_string(c.config_les_surface);  // TI:6069
  return c;
}

void check_les_supported(const LesConfig& c, const LesContext& x) {
  auto no = [](const std::string& what) { throw Error("dycore: " + what + " has no verified port"); };
  // an unknown name is LES_INVALID_OPT, which MPAS takes as an LES model that sets no eddy viscosity (TI:6371,
  // DM:445-449)
  if (c.model == LES_INVALID_OPT) no("config_les_model = '" + c.config_les_model + "'");
  if (c.model == LES_MODEL_NONE) {
    // the surface options are read only by the LES branches (DM:914, 1523); the scalar mixing of
    // config_mix_scalars without an LES model (DM:1334-1409 alone) has no reference
    if (x.mix_scalars) no("config_mix_scalars = true with config_les_model = 'none' (DM:1334)");
    // which every reference without an LES model has at the Registry defaults (MPAS ignores them there)
    if (c.surface != LES_SURFACE_NONE || c.config_surface_heat_flux != 0.0 || c.config_surface_moisture_flux != 0.0 ||
        c.config_surface_drag_coefficient != 0.0)
      no("config_les_surface or a config_surface_* value other than its default with config_les_model = 'none'");
    return;
  }
  // the verified configurations (cppmpas-data SCLES and SCTKE: the supercell with Kessler and no physics suite)
  if (x.physics_suite != "none" || !x.kessler)
    no("config_les_model = '" + c.config_les_model + "' with config_physics_suite = '" + x.physics_suite +
       "' or microphysics other than Kessler");
  // varying: the surface layer's ustm, hfx, qfx (TI:5965-5981, DM:918-923, 1532-1535)
  if (c.surface != LES_SURFACE_NONE && c.surface != LES_SURFACE_SPECIFIED)
    no("config_les_surface = '" + c.config_les_surface + "'");
  for (const real v : {c.config_surface_heat_flux, c.config_surface_moisture_flux, c.config_surface_drag_coefficient})
    if (!std::isfinite(v)) no("a config_surface_* value that is not finite");
  const bool smag_set = c.model == LES_MODEL_3D_SMAGORINSKY && c.surface == LES_SURFACE_NONE && !x.mix_scalars;
  const bool tke_set = c.model == LES_MODEL_PROGNOSTIC_15_ORDER && c.surface == LES_SURFACE_SPECIFIED && x.mix_scalars;
  if (!smag_set && !tke_set)
    no("config_les_model = '" + c.config_les_model + "' with config_les_surface = '" + c.config_les_surface +
       "' and config_mix_scalars = " + (x.mix_scalars ? "true" : "false") +
       " (verified: '3d_smagorinsky' with 'none' and false, 'prognostic_1.5_order' with 'specified' and true)");
  // the 2nd-order vertical mixing of the perturbation (DM:848-882, 1442-1466) is the references' branch
  if (x.mix_full) no("config_les_model = '" + c.config_les_model + "' with config_mix_full = true");
  // dynamics_substep > 1 (split transport, TI:2178): les_models' other branch (DM:440) and no scalar mixing (DM:1334)
  if (x.split_dynamics_transport)
    no("config_les_model = '" + c.config_les_model + "' with config_split_dynamics_transport = true");
  // the surface values: SCLES's 3d_smagorinsky with 'none' reads none of them and has the defaults; SCTKE's
  // 'specified' surface runs with its heat flux 0.1, moisture flux 0.0001 and drag coefficient 0.0013 (TI:5965-5981,
  // DM:918-923, 1532-1535); other values (0 included) have no run that verifies them
  const real heat = c.config_surface_heat_flux, moist = c.config_surface_moisture_flux,
             drag = c.config_surface_drag_coefficient;
  const bool surface_values =
      smag_set ? heat == real(0.0) && moist == real(0.0) && drag == real(0.0)
               : heat == real(0.1) && moist == real(0.0001) && drag == real(0.0013);
  if (!surface_values)
    no("config_les_model = '" + c.config_les_model + "' with config_surface_heat_flux = " +
       std::to_string(c.config_surface_heat_flux) + ", config_surface_moisture_flux = " +
       std::to_string(c.config_surface_moisture_flux) + " and config_surface_drag_coefficient = " +
       std::to_string(c.config_surface_drag_coefficient) + " (verified: SCLES's 0, 0, 0; SCTKE's 0.1, 0.0001, 0.0013)");
}

void les_allocate(const Mesh& m, const std::vector<std::string>& scalar_names, LesFields& les) {
  const int nC = m.nCells + 1, nL = m.nVertLevels;
  if (!les.eddy_visc_vert.allocated()) {
    // diag fields (Registry.xml:1996-2006), MPAS's extents and default 0
    les.eddy_visc_vert.allocate({nL, nC}, real(0.0));
    les.prandtl_3d_inv.allocate({nL, nC}, real(0.0));
    les.bn2.allocate({nL, nC}, real(0.0));
  }
  les.index_tke = les.index_qc = 0;
  for (std::size_t k = 0; k < scalar_names.size(); ++k) {
    if (scalar_names[k] == "tke") les.index_tke = static_cast<int>(k) + 1;
    if (scalar_names[k] == "qc") les.index_qc = static_cast<int>(k) + 1;
  }
  if (les.index_tke == 0) throw Error("les_allocate: tke is not an active scalar (the 'les' package)");
}

void les_eddy_viscosities(const Mesh& m, const LesConfig& c, LesFields& les, int dynamics_substep, real c_s,
                          real config_len_disp, real invDt, real config_visc4_2dsmag, int index_qv,
                          const FArray<real>& theta_m_a, const FArray<real>& exner_a, const FArray<real>& pressure_b_a,
                          const FArray<real>& pp_a, const FArray<real>& qtot_a, const FArray<real>& u_a,
                          const FArray<real>& v_a, const FArray<real>& uCell_a, const FArray<real>& vCell_a,
                          const FArray<real>& w_a, const FArray<real>& rho_zz_a, FArray<real>& scalars_a,
                          FArray<real>& tend_scalars_a, FArray<real>& eddy_visc_horz_a, real& h_mom_eddy_visc4,
                          real& h_theta_eddy_visc4) {
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "les_models");
  if (nVertLevels < 3) throw Error("les_models: nVertLevels < 3 (DM:335-349 read levels 1 to 3)");
  if (c.model != LES_MODEL_3D_SMAGORINSKY && c.model != LES_MODEL_PROGNOSTIC_15_ORDER)
    throw Error("les_models: config_les_model = '" + c.config_les_model + "' is not ported");
  const int index_qc = les.index_qc, index_tke = les.index_tke;
  const auto theta_m = theta_m_a.cview(), exner = exner_a.cview(), pressure_b = pressure_b_a.cview(),
             pp = pp_a.cview(), qtot = qtot_a.cview(), u = u_a.cview(), v = v_a.cview(), uCell = uCell_a.cview(),
             vCell = vCell_a.cview(), w = w_a.cview(), rho_zz = rho_zz_a.cview();
  const auto scalars = scalars_a.view(), tend_scalars = tend_scalars_a.view();
  const auto bn2 = les.bn2.view(), eddy_visc_horz = eddy_visc_horz_a.view(), eddy_visc_vert = les.eddy_visc_vert.view(),
             prandtl_3d_inv = les.prandtl_3d_inv.view();

  // calculate_n2 (DM:464-575), cellStart..cellEnd
  parallel_for(1, m.nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    Column<real> theta(nVertLevels + 1), temp(nVertLevels + 1), qvsw(nVertLevels + 1), coefa(nVertLevels + 1);
    for (int k = 1; k <= nVertLevels; ++k) {  // DM:512-526
      theta[k] = theta_m(k, iCell) / (real(1.0) + pc::rvord * scalars(index_qv, k, iCell));
      temp[k] = exner(k, iCell) * theta[k];
      const real p = pressure_b(k, iCell) + pp(k, iCell);
      real esw = esw_scale * libm::exp(pc::svp2 * (temp[k] - pc::svpt0) / (temp[k] - pc::svp3));  // exp@plt
      if (p < esw) esw = p * real(0.99);  // fix for pressure < esw
      qvsw[k] = pc::ep_2 * esw / (p - esw);
      coefa[k] = (real(1.0) + pc::xlv * qvsw[k] / pc::R_d / temp[k]) /
                 (real(1.0) + xlv_xlv * qvsw[k] / pc::cp / pc::R_v / temp[k] / temp[k]);
    }
    for (int k = 2; k <= nVertLevels - 1; ++k) {  // DM:529-562
      const real dz = real(0.5) * (m.zgrid(k + 2, iCell) + m.zgrid(k + 1, iCell)) - real(0.5) * (m.zgrid(k, iCell) + m.zgrid(k - 1, iCell));
      const real rdz = real(1.0) / dz;
      bool dry_bv_frequency = true;
      if (index_qc > 0) {  // if moist simulation, qc exists
        if (scalars(index_qc, k, iCell) >= qc_cr) dry_bv_frequency = false;
      }
      if (dry_bv_frequency) {  // DM:550-554
        bn2(k, iCell) = pc::gravity * ((theta[k + 1] - theta[k - 1]) / theta[k] * rdz +
                                       pc::rvord * (scalars(index_qv, k + 1, iCell) - scalars(index_qv, k - 1, iCell)) * rdz -
                                       (qtot(k + 1, iCell) - qtot(k - 1, iCell)) * rdz);
      } else {  // DM:555-559, Durran and Klemp (1982) Eq. 36
        bn2(k, iCell) = pc::gravity * (coefa[k] * ((theta[k + 1] - theta[k - 1]) / theta[k] * rdz +
                                                   xlv_cp / temp[k] * (qvsw[k + 1] - qvsw[k - 1]) * rdz) -
                                       (qtot(k + 1, iCell) - qtot(k - 1, iCell)) * rdz);
      }
    }
    bn2(1, iCell) = bn2(2, iCell);  // DM:564-565
    bn2(nVertLevels, iCell) = bn2(nVertLevels - 1, iCell);
  });

  // les_models (DM:208-460)
  const real pr_inv = real(1.) / prandtl;  // DM:270
  // DM:274-275: config_len_disp**3 as (len*len)*len, as smagorinsky_2d (atm_dissipation.cpp)
  h_mom_eddy_visc4 = config_visc4_2dsmag * (config_len_disp * config_len_disp * config_len_disp);
  h_theta_eddy_visc4 = h_mom_eddy_visc4;
  // (c_s * config_len_disp)**2, (0.01*config_len_disp**2) * invDt and (config_len_disp**2): integer powers as
  // multiplies (the reference forms (len*len)*0.01, the same product)
  const real cl = c_s * config_len_disp;
  const real kfac = cl * cl;
  const real kmax = (real(0.01) * (config_len_disp * config_len_disp)) * invDt;
  const real len2 = config_len_disp * config_len_disp;
  const real ck_len = c_k * config_len_disp;  // c_k*l_horizontal, l_horizontal = config_len_disp (DM:397, 408)
  const int model = c.model;
  parallel_for(1, m.nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    Column<real> dudx(nVertLevels + 1), dudy(nVertLevels + 1), dvdx(nVertLevels + 1), dvdy(nVertLevels + 1);
    Column<real> dudz(nVertLevels + 1), dvdz(nVertLevels + 1), dwdz(nVertLevels + 1);
    Column<real> dwdx(nVertLevels + 2), dwdy(nVertLevels + 2);
    for (int k = 1; k <= nVertLevels; ++k) {  // DM:283-292
      dudx[k] = real(0.0);
      dudy[k] = real(0.0);
      dvdx[k] = real(0.0);
      dvdy[k] = real(0.0);
      dudz[k] = real(0.0);
      dvdz[k] = real(0.0);
      dwdz[k] = real(0.0);
    }
    for (int k = 1; k <= nVertLevels + 1; ++k) {  // DM:295-298
      dwdx[k] = real(0.0);
      dwdy[k] = real(0.0);
    }
    for (int iEdge = 1; iEdge <= m.nEdgesOnCell(iCell); ++iEdge) {  // DM:301-326 (iEdge: the local edge number)
      const int ie = m.edgesOnCell(iEdge, iCell);
      const int cell1 = m.cellsOnEdge(1, ie);
      const int cell2 = m.cellsOnEdge(2, ie);
      const real c2 = m.deformation_coef_c2(iEdge, iCell), s2 = m.deformation_coef_s2(iEdge, iCell);
      const real cs = m.deformation_coef_cs(iEdge, iCell);
      for (int k = 1; k <= nVertLevels; ++k) {
        dudx[k] = dudx[k] + c2 * u(k, ie) - cs * v(k, ie);
        dudy[k] = dudy[k] + cs * u(k, ie) - s2 * v(k, ie);
        dvdx[k] = dvdx[k] + cs * u(k, ie) + c2 * v(k, ie);
        dvdy[k] = dvdy[k] + s2 * u(k, ie) + cs * v(k, ie);
      }
      const real dc = m.deformation_coef_c(iEdge, iCell), ds = m.deformation_coef_s(iEdge, iCell);
      for (int k = 1; k <= nVertLevels + 1; ++k) {
        const real wk = real(0.5) * (w(k, cell1) + w(k, cell2));
        dwdx[k] = dwdx[k] + dc * wk;
        dwdy[k] = dwdy[k] + ds * wk;
      }
    }
    for (int k = 1; k <= nVertLevels; ++k) {  // DM:329-332
      const real rdz = real(1.) / (m.zgrid(k + 1, iCell) - m.zgrid(k, iCell));
      dwdz[k] = (w(k + 1, iCell) - w(k, iCell)) * rdz;
    }
    for (int k = 2; k <= nVertLevels - 1; ++k) {  // DM:335-339
      const real rdz =
          real(1.) / (m.zgrid(k + 2, iCell) + m.zgrid(k + 1, iCell) - m.zgrid(k, iCell) - m.zgrid(k - 1, iCell));
      dudz[k] = (uCell(k + 1, iCell) - uCell(k - 1, iCell)) * rdz;
      dvdz[k] = (vCell(k + 1, iCell) - vCell(k - 1, iCell)) * rdz;
    }
    {  // DM:341-344
      const int k = 1;
      const real rdz = real(1.) / (m.zgrid(k + 1, iCell) - m.zgrid(k, iCell));
      dudz[k] = (uCell(k + 1, iCell) - uCell(k, iCell)) * rdz;
      dvdz[k] = (vCell(k + 1, iCell) - vCell(k, iCell)) * rdz;
    }
    {  // DM:346-349
      const int k = nVertLevels - 1;
      const real rdz = real(1.) / (m.zgrid(k + 1, iCell) - m.zgrid(k, iCell));
      dudz[k + 1] = (uCell(k + 1, iCell) - uCell(k, iCell)) * rdz;
      dvdz[k + 1] = (vCell(k + 1, iCell) - vCell(k, iCell)) * rdz;
    }
    // DM:352-359: d_11 ... d_23 (dudx ... dvdz become the strain components in place: each is read only here)
    for (int k = 1; k <= nVertLevels; ++k) {
      const real d_11 = real(2.) * dudx[k];
      const real d_22 = real(2.) * dvdy[k];
      const real d_33 = real(2.) * dwdz[k];
      const real d_12 = dudy[k] + dvdx[k];
      const real d_13 = dwdx[k] + dudz[k];
      const real d_23 = dwdy[k] + dvdz[k];
      dudx[k] = d_11;
      dvdy[k] = d_22;
      dwdz[k] = d_33;
      dudy[k] = d_12;
      dudz[k] = d_13;
      dvdz[k] = d_23;
    }
    const auto& d_11 = dudx;
    const auto& d_22 = dvdy;
    const auto& d_33 = dwdz;
    const auto& d_12 = dudy;
    const auto& d_13 = dudz;
    const auto& d_23 = dvdz;

    if (model == LES_MODEL_3D_SMAGORINSKY) {  // DM:361-371
      for (int k = 1; k <= nVertLevels; ++k) {
        const real def2 = real(0.5) * (d_11[k] * d_11[k] + d_22[k] * d_22[k] + d_33[k] * d_33[k]) + d_12[k] * d_12[k] +
                          d_13[k] * d_13[k] + d_23[k] * d_23[k];
        // max(0., x): maxpd / maxsd with x the destination (0x261e56, 0x261f6e); min: minpd / minsd, the bound the
        // source (0x261e63, 0x261f7a)
        const real s = std::sqrt(sel_gt(def2 - pr_inv * bn2(k, iCell), real(0.0)));
        eddy_visc_horz(k, iCell) = sel_lt(kfac * s, kmax);
        const real delta_z = m.zgrid(k + 1, iCell) - m.zgrid(k, iCell);
        eddy_visc_vert(k, iCell) = (c_s * delta_z) * (c_s * delta_z) * s;
      }
    } else {  // LES_MODEL_PROGNOSTIC_15_ORDER, DM:373-443
      for (int k = 1; k <= nVertLevels; ++k)  // DM:376-379: maxsd with tke the destination (0x2618e9)
        scalars(index_tke, k, iCell) = sel_gt(scalars(index_tke, k, iCell), real(0.0));
      for (int k = 1; k <= nVertLevels; ++k) {  // DM:382-443
        const real tke = scalars(index_tke, k, iCell);
        const real delta_z = m.zgrid(k + 1, iCell) - m.zgrid(k, iCell);
        const real delta_s = libm::pow(len2 * delta_z, real(1.) / real(3.));  // pow@plt, exponent 0.3333333333333333
        const real bv = sel_gt(std::sqrt(std::fabs(bn2(k, iCell))), epsilon_bv);
        real tke_length = delta_s;
        // isentropic mixing formulation; the continuation line of DM:389-390 is the only statement under the if
        if (bn2(k, iCell) > real(1.e-06)) tke_length = real(0.76) * std::sqrt(tke) / bv;
        tke_length = sel_lt(tke_length, delta_z);
        // min(delta_s, max(tke_length, 0.01*delta_s)): maxsd with 0.01*delta_s the destination, then minsd with
        // delta_s the source (0x262862, 0x262866)
        real diss_length = sel_lt(sel_gt(real(0.01) * delta_s, tke_length), delta_s);
        if (bn2(k, iCell) <= 0) diss_length = delta_s;
        // non-isotropic mixing (DM:397-399)
        const real l_vertical = sel_lt(delta_z, tke_length);
        if (bn2(k, iCell) <= 0) diss_length = delta_z;
        // DM:408-413
        real eddy_visc_h = ck_len * std::sqrt(tke);
        eddy_visc_h = sel_lt(eddy_visc_h, kmax);
        eddy_visc_h = sel_gt(eddy_visc_h, real(0.01));
        real eddy_visc_v = c_k * l_vertical * std::sqrt(tke);
        // min(eddy_visc_v, bound): minsd with the bound the destination (0x2625f5); max(0.01, x): maxsd with x the
        // destination (0x262615), as for eddy_visc_h (0x2625ae, 0x2625c1)
        eddy_visc_v = sel_lt((real(0.01) * (delta_z * delta_z)) * invDt, eddy_visc_v);
        eddy_visc_v = sel_gt(eddy_visc_v, real(0.01));
        eddy_visc_horz(k, iCell) = eddy_visc_h;  // DM:415-416
        eddy_visc_vert(k, iCell) = eddy_visc_v;
        if (dynamics_substep == 1) {
          // DM:420-430: the terms of the tke tendency
          const real shear_production = eddy_visc_h * (d_11[k] * d_11[k] + d_22[k] * d_22[k] + d_12[k] * d_12[k]) +
                                        eddy_visc_v * (d_33[k] * d_33[k] + d_13[k] * d_13[k] + d_23[k] * d_23[k]);
          const real buoyancy = -eddy_visc_v * bn2(k, iCell);
          const real c_dissipation = c_diss_a + c_diss_b * diss_length / delta_s;
          const real dissipation = -c_dissipation * libm::pow(tke, real(1.5)) / diss_length;  // pow@plt, exponent 1.5
          prandtl_3d_inv(k, iCell) = real(1.0) + (real(2.0) * l_vertical / delta_z);  // DM:435
          // DM:440-441
          tend_scalars(index_tke, k, iCell) = rho_zz(k, iCell) * (shear_production + buoyancy + dissipation);
        } else {
          prandtl_3d_inv(k, iCell) = real(1.0) + (real(2.0) * l_vertical / delta_z);  // DM:435
        }
      }
    }
  });
}

void u_dissipation_les(const Mesh& m, const LesDissipation& l, const FArray<real>& u_a, const FArray<real>& rho_edge_a,
                       FArray<real>& tend_u_euler_a) {
  if (l.les == nullptr || l.v == nullptr || l.rho_zz == nullptr)
    throw Error("u_dissipation_3d: the LES arrays are not set");
  const FArray<real>& rho_zz_a = *l.rho_zz;
  if (l.surface != LES_SURFACE_NONE && l.surface != LES_SURFACE_SPECIFIED)
    throw Error("u_dissipation_3d: config_les_surface = 'varying' (DM:918-923) is not ported");
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "u_dissipation_3d");
  const auto u = u_a.cview(), v = l.v->cview(), rho_edge = rho_edge_a.cview(), rho_zz = rho_zz_a.cview(),
             eddy_visc_vert = l.les->eddy_visc_vert.cview();
  const auto tend_u_euler = tend_u_euler_a.view();
  const int surface = l.surface;
  const real cd = l.config_surface_drag_coefficient;
  parallel_for(1, m.nEdgesSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {  // DM:893-936
    Column<real> turb_vflux(nVertLevels + 2);
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    turb_vflux[nVertLevels + 1] = real(0.0);  // no turbulent flux out of the domain
    turb_vflux[1] = real(0.0);
    for (int k = 2; k <= nVertLevels; ++k) {  // DM:901-912
      const real rho_k_cell1 = m.fzm(k) * rho_zz(k, cell1) * m.zz(k, cell1) * eddy_visc_vert(k, cell1) +
                               m.fzp(k) * rho_zz(k - 1, cell1) * m.zz(k - 1, cell1) * eddy_visc_vert(k - 1, cell1);
      const real rho_k_cell2 = m.fzm(k) * rho_zz(k, cell2) * m.zz(k, cell2) * eddy_visc_vert(k, cell2) +
                               m.fzp(k) * rho_zz(k - 1, cell2) * m.zz(k - 1, cell2) * eddy_visc_vert(k - 1, cell2);
      const real rho_k_at_w = real(0.5) * (rho_k_cell1 + rho_k_cell2);
      const real zz_cell1 = m.fzm(k) * m.zz(k, cell1) + m.fzp(k) * m.zz(k - 1, cell1);
      const real zz_cell2 = m.fzm(k) * m.zz(k, cell2) + m.fzp(k) * m.zz(k - 1, cell2);
      const real zz_at_w = real(0.5) * (zz_cell1 + zz_cell2);
      turb_vflux[k] = -(rho_k_at_w * zz_at_w * m.rdzu(k) * (u(k, iEdge) - u(k - 1, iEdge)));
    }
    if (surface == LES_SURFACE_SPECIFIED) {  // DM:914-917
      const real velocity_magnitude = std::sqrt(u(1, iEdge) * u(1, iEdge) + v(1, iEdge) * v(1, iEdge));
      turb_vflux[1] = -(rho_edge(1, iEdge) * cd * u(1, iEdge) * velocity_magnitude);
      turb_vflux[nVertLevels + 1] = turb_vflux[nVertLevels];
    } else {  // DM:924-928, test conditions for the supercell case
      turb_vflux[1] = turb_vflux[2];
      turb_vflux[nVertLevels + 1] = turb_vflux[nVertLevels];
    }
    for (int k = 1; k <= nVertLevels; ++k)  // DM:932-934
      tend_u_euler(k, iEdge) = tend_u_euler(k, iEdge) - m.rdzw(k) * (turb_vflux[k + 1] - turb_vflux[k]);
  });
}

void w_dissipation_les(const Mesh& m, const LesDissipation& l, const FArray<real>& w_a, const FArray<real>& rho_zz_a,
                       FArray<real>& tend_w_euler_a) {
  if (l.les == nullptr || l.divergence == nullptr) throw Error("w_dissipation_3d: the LES arrays are not set");
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "w_dissipation_3d");
  const auto w = w_a.cview(), rho_zz = rho_zz_a.cview(), divergence = l.divergence->cview(),
             eddy_visc_vert = l.les->eddy_visc_vert.cview();
  const auto tend_w_euler = tend_w_euler_a.view();
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // DM:1126-1143
    Column<real> turb_vflux(nVertLevels + 2);
    for (int k = 1; k <= nVertLevels; ++k)  // DM:1130-1134
      turb_vflux[k] = -(rho_zz(k, iCell) * eddy_visc_vert(k, iCell) * m.zz(k, iCell) *
                        (real(2.0) * m.zz(k, iCell) * m.rdzw(k) * (w(k + 1, iCell) - w(k, iCell)) + divergence(k, iCell)));
    turb_vflux[nVertLevels + 1] = real(0.0);
    for (int k = 2; k <= nVertLevels; ++k)  // DM:1139-1142
      tend_w_euler(k, iCell) = tend_w_euler(k, iCell) - m.rdzu(k) * (turb_vflux[k] - turb_vflux[k - 1]);
  });
}

void scalar_mixing_horizontal(const Mesh& m, const LesDissipation& l, real prandtl_inv, real h_theta_eddy_visc4,
                              const FArray<real>& rho_edge_a, const FArray<real>& eddy_visc_horz_a,
                              FArray<real>& delsq_theta_a) {
  if (l.scalars == nullptr || l.tend_scalars == nullptr) throw Error("scalar_dissipation_3d_les: no scalars");
  const int nVertLevels = m.nVertLevels;
  const auto scalars = l.scalars->cview(), rho_edge = rho_edge_a.cview(), eddy_visc_horz = eddy_visc_horz_a.cview();
  const auto tend_scalars = l.tend_scalars->view(), delsq_theta = delsq_theta_a.view();
  const int num_scalars = l.scalars->extent(0);
  for (int iScalar = 1; iScalar <= num_scalars; ++iScalar) {  // DM:1336-1407
    parallel_for(1, m.nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // DM:1341-1372
      for (int k = 1; k <= nVertLevels; ++k) delsq_theta(k, iCell) = real(0.0);
      const real r_areaCell = m.invAreaCell(iCell);
      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
        const int iEdge = m.edgesOnCell(i, iCell);
        const real edge_sign = r_areaCell * m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge) * m.invDcEdge(iEdge);
        const real pr_scale = prandtl_inv * m.meshScalingDel2(iEdge);
        const int cell1 = m.cellsOnEdge(1, iEdge);
        const int cell2 = m.cellsOnEdge(2, iEdge);
        for (int k = 1; k <= nVertLevels; ++k) {  // DM:1360-1370
          real theta_turb_flux =
              edge_sign * (scalars(iScalar, k, cell2) - scalars(iScalar, k, cell1)) * rho_edge(k, iEdge);
          delsq_theta(k, iCell) = delsq_theta(k, iCell) + theta_turb_flux;
          theta_turb_flux = theta_turb_flux * real(0.5) * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2)) * pr_scale;
          tend_scalars(iScalar, k, iCell) = tend_scalars(iScalar, k, iCell) + theta_turb_flux;
        }
      }
    });
    if (h_theta_eddy_visc4 > real(0.0)) {  // DM:1378-1405 (cellSolveStart..cellSolveEnd)
      parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
        const real r_areaCell = h_theta_eddy_visc4 * prandtl_inv * m.invAreaCell(iCell);
        for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
          const int iEdge = m.edgesOnCell(i, iCell);
          const real edge_sign =
              m.meshScalingDel4(iEdge) * r_areaCell * m.dvEdge(iEdge) * m.edgesOnCell_sign(i, iCell) * m.invDcEdge(iEdge);
          const int cell1 = m.cellsOnEdge(1, iEdge);
          const int cell2 = m.cellsOnEdge(2, iEdge);
          for (int k = 1; k <= nVertLevels; ++k)
            tend_scalars(iScalar, k, iCell) =
                tend_scalars(iScalar, k, iCell) - edge_sign * (delsq_theta(k, cell2) - delsq_theta(k, cell1));
        }
      });
    }
  }
}

void scalar_dissipation_les(const Mesh& m, const LesDissipation& l, real prandtl_inv, const FArray<real>& theta_m_a,
                            const FArray<real>& rho_zz_a, FArray<real>& tend_theta_euler_a) {
  if (l.les == nullptr || l.scalars == nullptr || l.tend_scalars == nullptr)
    throw Error("scalar_dissipation_3d_les: the LES arrays are not set");
  if (l.surface != LES_SURFACE_NONE && l.surface != LES_SURFACE_SPECIFIED)
    throw Error("scalar_dissipation_3d_les: config_les_surface = 'varying' (DM:1532-1535) is not ported");
  const int nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "scalar_dissipation_3d_les");
  const auto theta_m = theta_m_a.cview(), rho_zz = rho_zz_a.cview(), scalars = l.scalars->cview(),
             eddy_visc_vert = l.les->eddy_visc_vert.cview(), prandtl_3d_inv = l.les->prandtl_3d_inv.cview();
  const auto tend_theta_euler = tend_theta_euler_a.view(), tend_scalars = l.tend_scalars->view();
  const int model = l.model, surface = l.surface, index_qv = l.index_qv;
  const int num_scalars = l.scalars->extent(0);
  const bool mix_scalars = l.mix_scalars;
  const real heat_flux_cfg = l.config_surface_heat_flux, moisture_flux_cfg = l.config_surface_moisture_flux;
  parallel_for(1, m.nCellsSolve(), [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // DM:1477-1595
    Column<real> turb_vflux(nVertLevels + 2), prandtl_1d_inverse(nVertLevels + 2), rho_k_at_w(nVertLevels + 1),
        zz_at_w(nVertLevels + 1);
    turb_vflux[nVertLevels + 1] = real(0.);  // no turbulent flux out of the domain
    turb_vflux[1] = real(0.);
    if (model == LES_MODEL_3D_SMAGORINSKY) {  // DM:1483-1487
      for (int k = 2; k <= nVertLevels; ++k) prandtl_1d_inverse[k] = prandtl_inv;
    } else {  // prognostic_1.5_order, DM:1501-1504
      for (int k = 2; k <= nVertLevels; ++k)
        prandtl_1d_inverse[k] = m.fzm(k) * prandtl_3d_inv(k, iCell) + m.fzp(k) * prandtl_3d_inv(k - 1, iCell);
    }
    for (int k = 2; k <= nVertLevels; ++k) {  // DM:1509-1519
      rho_k_at_w[k] = m.fzm(k) * rho_zz(k, iCell) * m.zz(k, iCell) * m.zz(k, iCell) * eddy_visc_vert(k, iCell) +
                      m.fzp(k) * rho_zz(k - 1, iCell) * m.zz(k - 1, iCell) * m.zz(k - 1, iCell) * eddy_visc_vert(k - 1, iCell);
      zz_at_w[k] = m.fzm(k) * m.zz(k, iCell) + m.fzp(k) * m.zz(k - 1, iCell);
      turb_vflux[k] = -(prandtl_1d_inverse[k] * rho_k_at_w[k] * zz_at_w[k] * m.rdzu(k) *
                        (theta_m(k, iCell) - theta_m(k - 1, iCell)));
    }
    real moisture_flux = real(0.0);
    const bool flux_bc = surface == LES_SURFACE_SPECIFIED;  // LES_SURFACE_VARYING is refused (DM:1532-1535)
    if (flux_bc) {  // DM:1523-1544
      moisture_flux = moisture_flux_cfg;
      const real heat_flux = heat_flux_cfg;
      const real qv_cell = scalars(index_qv, 1, iCell);
      const real theta_m_cell = theta_m(1, iCell);
      const real theta_cell = theta_m_cell / (real(1.0) + pc::rvord * qv_cell);  // (rv/rgas): folded
      const real theta_m_flux = heat_flux * (real(1.0) + pc::rvord * qv_cell) + pc::rvord * theta_cell * moisture_flux;
      turb_vflux[1] = theta_m_flux * rho_zz(1, iCell);
      moisture_flux = moisture_flux * rho_zz(1, iCell);
      turb_vflux[nVertLevels + 1] = turb_vflux[nVertLevels];
    } else {  // DM:1546-1551
      turb_vflux[1] = turb_vflux[2];
      turb_vflux[nVertLevels + 1] = turb_vflux[nVertLevels];
    }
    for (int k = 1; k <= nVertLevels; ++k)  // DM:1554-1557
      tend_theta_euler(k, iCell) = tend_theta_euler(k, iCell) - m.rdzw(k) * (turb_vflux[k + 1] - turb_vflux[k]);
    if (mix_scalars) {  // DM:1559-1593
      // rho_k_at_w and zz_at_w of DM:1569-1573 are the values of DM:1515-1517 (the same expressions of the same
      // inputs); the fluxes of each scalar in turn (turb_vflux reused): each tendency reads only its own scalar's
      for (int iScalar = 1; iScalar <= num_scalars; ++iScalar) {
        turb_vflux[nVertLevels + 1] = real(0.0);  // DM:1563-1566
        turb_vflux[1] = real(0.0);
        for (int k = 2; k <= nVertLevels; ++k)  // DM:1576-1581
          turb_vflux[k] = -(prandtl_1d_inverse[k] * rho_k_at_w[k] * zz_at_w[k] * m.rdzu(k) *
                            (scalars(iScalar, k, iCell) - scalars(iScalar, k - 1, iCell)));
        if (flux_bc && iScalar == index_qv) turb_vflux[1] = moisture_flux;  // DM:1583, lower b.c. for qv
        for (int k = 1; k <= nVertLevels; ++k)  // DM:1586-1591
          tend_scalars(iScalar, k, iCell) =
              tend_scalars(iScalar, k, iCell) - m.rdzw(k) * (turb_vflux[k + 1] - turb_vflux[k]);
      }
    }
  });
}

}  // namespace cppmpas
