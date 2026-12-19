// SPDX-License-Identifier: GPL-3.0-or-later
// atm_mpas_init_block and atm_core_init (src/core_atmosphere/mpas_atm_core.F, CORE). Every loop over cells / edges /
// vertices is a kernel (core/backend.hpp parallel_for): one thread per element, its inner loops in MPAS's order; a
// loop MPAS runs as one sequence is one thread (serial); the work arrays MPAS allocates are the thread's own.
#include "core_atmosphere/atm_init.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <regex>
#include <sstream>

#include "core/error.hpp"
#include "core/halo.hpp"
#include "core/mpas_timekeeping.hpp"
#include "core/libm.hpp"
#include "core/par.hpp"
#include "core/views.hpp"
#include "operators/geometry_utils.hpp"
#include "core_atmosphere/atm_solve_diagnostics.hpp"
#include "operators/vector_operations.hpp"
#include "operators/vector_reconstruct.hpp"

namespace cppmpas {

namespace {

// Physical constants, src/framework/mpas_constants.F:47-48, :50-51 (gfortran folds the parameter expressions with one
// correctly rounded operation each, as the C++ compiler does here)
constexpr real rgas = real(287.0);
constexpr real rv = real(461.6);
constexpr real cp = real(7.0) * rgas / real(2.0);
constexpr real rvord = rv / rgas;

// pi as acos(m1) (CORE:1292-1293) and 2.*asin(1.0) (CORE:1698): folded at compile time in the reference (no acos or
// asin call in atm_compute_damping_coefs; atm_initialize_deformation_weights calls asin only in the geometry
// functions) to the double nearest pi; the single-precision build folds them in REAL(4) to the float nearest pi, which
// is that double rounded to float (0x1.921fb6p+1)
constexpr real kPi = static_cast<real>(0x1.921fb54442d18p+1);

}  // namespace

void allocate_init_fields(Mesh& m, State& s, Diag& d, bool restart) {
  if (m.nVertLevels <= 0) throw Error("atm_mpas_init_block: the mesh has no vertical levels (not an init file)");
  const int nC = m.nCells + 1, nE = m.nEdges + 1, nV = m.nVertices + 1, nL = m.nVertLevels, nL1 = m.nVertLevels + 1;
  // Registry default value 0 / 0.0 for all of them (no default_value, gen_inc.c:615-630; specZoneMask* "0.0")
  m.invAreaCell.allocate({nC}, real(0.0));
  m.invDvEdge.allocate({nE}, real(0.0));
  m.invDcEdge.allocate({nE}, real(0.0));
  m.invAreaTriangle.allocate({nV}, real(0.0));
  m.edgesOnCell_sign.allocate({m.maxEdges, nC}, real(0.0));
  m.edgesOnVertex_sign.allocate({m.vertexDegree, nV}, real(0.0));
  m.zb_cell.allocate({nL1, m.maxEdges, nC}, real(0.0));
  m.zb3_cell.allocate({nL1, m.maxEdges, nC}, real(0.0));
  m.kiteForCell.allocate({m.maxEdges, nC}, 0);
  m.advCellsForEdge.allocate({15, nE}, 0);
  m.nAdvCellsForEdge.allocate({nE}, 0);
  m.adv_coefs.allocate({15, nE}, real(0.0));
  m.adv_coefs_3rd.allocate({15, nE}, real(0.0));
  for (auto* a : {&m.deformation_coef_c2, &m.deformation_coef_s2, &m.deformation_coef_cs, &m.deformation_coef_c,
                  &m.deformation_coef_s})
    a->allocate({m.maxEdges, nC}, real(0.0));
  m.meshScalingDel2.allocate({nE}, real(0.0));
  m.meshScalingDel4.allocate({nE}, real(0.0));
  m.meshScalingRegionalCell.allocate({nC}, real(0.0));
  m.meshScalingRegionalEdge.allocate({nE}, real(0.0));
  m.etp.allocate({nL}, real(0.0));
  m.etm.allocate({nL}, real(0.0));
  m.ewp.allocate({nL1}, real(0.0));
  m.ewm.allocate({nL1}, real(0.0));
  m.specZoneMaskCell.allocate({nC}, real(0.0));
  m.specZoneMaskEdge.allocate({nE}, real(0.0));
  m.specZoneMaskVertex.allocate({nV}, real(0.0));
  m.nearestRelaxationCell.allocate({nC}, 0);
  // a restart run read these from the restart stream (Registry.xml:670-690) into the arrays MPAS allocated
  if (restart) {
    struct Read { const char* name; const FArray<real>* a; std::vector<int> ext; };
    const Read read[] = {{"theta_m", &s.theta_m, {nL, nC}},         {"rho_zz", &s.rho_zz, {nL, nC}},
                         {"ru", &d.ru, {nL, nE}},                   {"rw", &d.rw, {nL1, nC}},
                         {"rho_p", &d.rho_p, {nL, nC}},             {"rtheta_base", &d.rtheta_base, {nL, nC}},
                         {"rtheta_p", &d.rtheta_p, {nL, nC}},       {"exner", &d.exner, {nL, nC}},
                         {"exner_base", &d.exner_base, {nL, nC}},   {"pressure_p", &d.pressure_p, {nL, nC}},
                         {"pressure_base", &d.pressure_base, {nL, nC}}};
    for (const auto& r : read)
      if (r.a->extents() != r.ext)
        throw Error(std::string("atm_mpas_init_block: config_do_restart = true, but ") + r.name +
                    " was not read from the restart stream");
    return;
  }
  s.theta_m.allocate({nL, nC}, real(0.0));
  s.rho_zz.allocate({nL, nC}, real(0.0));
  d.ru.allocate({nL, nE}, real(0.0));
  d.rw.allocate({nL1, nC}, real(0.0));
  for (auto* a : {&d.rho_p, &d.rtheta_base, &d.rtheta_p, &d.exner, &d.exner_base, &d.pressure_p, &d.pressure_base})
    a->allocate({nL, nC}, real(0.0));
}

// mpas_atm_core.F:1184-1271
void atm_compute_signs(Mesh& m, std::vector<std::string>& log) {
  const int nCells = m.nCells, nVertices = m.nVertices, nEdges = m.nEdges, vertexDegree = m.vertexDegree;
  const int nL1 = m.nVertLevels + 1;
  parallel_for(1, nVertices, [=, m = view(m)] CPPMPAS_LAMBDA(int iVtx) {  // :1220-1232
    for (int i = 1; i <= vertexDegree; ++i) {
      if (m.edgesOnVertex(i, iVtx) <= nEdges) {
        if (iVtx == m.verticesOnEdge(2, m.edgesOnVertex(i, iVtx)))
          m.edgesOnVertex_sign(i, iVtx) = real(1.0);
        else
          m.edgesOnVertex_sign(i, iVtx) = -real(1.0);
      } else {
        m.edgesOnVertex_sign(i, iVtx) = real(0.0);
      }
    }
  });
  parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :1234-1250
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int e = m.edgesOnCell(i, iCell);
      if (e <= nEdges) {
        const int side = (iCell == m.cellsOnEdge(1, e)) ? 1 : 2;
        m.edgesOnCell_sign(i, iCell) = side == 1 ? real(1.0) : -real(1.0);
        for (int k = 1; k <= nL1; ++k) {
          m.zb_cell(k, i, iCell) = m.zb(k, side, e);
          m.zb3_cell(k, i, iCell) = m.zb3(k, side, e);
        }
      } else {
        m.edgesOnCell_sign(i, iCell) = real(0.0);
      }
    }
  });
  // the log line of :1262-1264, once per occurrence: counted per cell by its thread, written in cell order after
  FArray<int> kite_errors({nCells + 1}, 0);
  const auto kite_err = kite_errors.view();
  parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :1252-1269
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iVtx = m.verticesOnCell(i, iCell);
      if (iVtx <= nVertices) {
        int j = 1;
        for (; j <= vertexDegree; ++j) {
          if (iCell == m.cellsOnVertex(j, iVtx)) {
            m.kiteForCell(i, iCell) = j;
            break;
          }
        }
        if (j > vertexDegree) kite_err(iCell) = kite_err(iCell) + 1;  // :1262-1264
      } else {
        m.kiteForCell(i, iCell) = 1;
      }
    }
  });
  for (int iCell = 1; iCell <= nCells; ++iCell)
    for (int n = 0; n < kite_errors(iCell); ++n) log.push_back("ERROR: Unexpected error while identifying kiteForCell");
}

// mpas_atm_core.F:459-473
void atm_compute_inverses(Mesh& m) {
  parallel_for(1, m.nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    m.invAreaCell(iCell) = real(1.0) / m.areaCell(iCell);
  });
  parallel_for(1, m.nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {
    m.invDvEdge(iEdge) = real(1.0) / m.dvEdge(iEdge);
  });
  parallel_for(1, m.nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {
    m.invDcEdge(iEdge) = real(1.0) / m.dcEdge(iEdge);
  });
  parallel_for(1, m.nVertices, [=, m = view(m)] CPPMPAS_LAMBDA(int iVertex) {
    m.invAreaTriangle(iVertex) = real(1.0) / m.areaTriangle(iVertex);
  });
}

// mpas_atm_core.F:1620-1850
void atm_initialize_deformation_weights(Mesh& m, int nCells, bool on_a_sphere, real sphere_radius) {
  const real x_period = m.x_period, y_period = m.y_period;  // :1665, :1668-1669
  fill_all(m.deformation_coef_c2, real(0.0));                     // :1692-1696
  fill_all(m.deformation_coef_s2, real(0.0));
  fill_all(m.deformation_coef_cs, real(0.0));
  fill_all(m.deformation_coef_c, real(0.0));
  fill_all(m.deformation_coef_s, real(0.0));
  const real pii = kPi;  // :1698
  FArray<real> theta_abs_a({nCells + 1});  // theta_abs(nCells): element iCell is the cell's own (read in its thread)
  const auto theta_abs = theta_abs_a.view();
  if (m.is_periodic)
    throw Error("atm_initialize_deformation_weights: the periodic-plane path (mpas_fix_periodicity with x_period / "
                "y_period) is not verified");
#if defined(CPPMPAS_SINGLE_PRECISION)
  // the sphere path's cos / sin loop over a cell's cnt = nEdgesOnCell edges (:1776-1779) in the single executable:
  // up to six unrolled groups of four _ZGVbN4v_cosf / _ZGVbN4v_sinf lanes, then up to three sincosf@plt, and a
  // scalar loop for cnt <= 3 (+0x1ec1). The single references' meshes have cnt 5 and 6 (x1.10242, x1.40962) and 7
  // (x5.30210's 41 heptagons, RGV48): the first group and one to three remainder calls. The scalar loop (cnt <= 3),
  // the first group alone (cnt = 4, no remainder call) and the second to sixth groups (cnt >= 8) no reference runs
  if (on_a_sphere)
    for (int iCell = 1; iCell <= nCells; ++iCell) {
      const int cnt = m.nEdgesOnCell(iCell);
      if (cnt < 5 || cnt > 7)
        throw Error("atm_initialize_deformation_weights: nEdgesOnCell = " + std::to_string(cnt) + " (cell " +
                    std::to_string(iCell) + ") on a spherical mesh has no verified port in the FP32 build (MPAS "
                    "PRECISION=single): its cosf / sinf lanes (verified: 5 to 7 edges, one group of four and one to "
                    "three sincosf)");
    }
#endif

  parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
    real xc[26], yc[26], zc[26], thetav[26], thetat[26], dl_sphere[26], xp[26], yp[26];  // dimension(25), 1-based
    int cell_list[26] = {};
    // :1702-1706; MPAS's dimension(25) holds the cell and at most 24 neighbours: checked before the copy. The
    // (maxEdges, nCells+1) arrays hold nEdgesOnCell in 1..maxEdges (checked by the reader; this routine is public)
    const int ne = m.nEdgesOnCell(iCell);
    if (ne < 1 || ne > m.maxEdges)
      return kernel_fail("atm_initialize_deformation_weights: nEdgesOnCell(", iCell, ") outside 1..maxEdges");
    const int n = ne + 1;
    if (n > 25) return kernel_fail("atm_initialize_deformation_weights: nEdgesOnCell > 24 overflows MPAS's dimension(25)");
    cell_list[1] = iCell;
    for (int i = 2; i <= n; ++i) cell_list[i] = m.cellsOnCell(i - 1, iCell);
    bool do_the_cell = true;  // :1710-1716
    for (int i = 1; i <= n; ++i)
      if (cell_list[i] > nCells) do_the_cell = false;
    if (!do_the_cell) return;

    if (on_a_sphere) {
      xc[1] = m.xCell(iCell) / sphere_radius;  // :1725-1734
      yc[1] = m.yCell(iCell) / sphere_radius;
      zc[1] = m.zCell(iCell) / sphere_radius;
      for (int i = 2; i <= n; ++i) {
        const int iv = m.verticesOnCell(i - 1, iCell);
        xc[i] = m.xVertex(iv) / sphere_radius;
        yc[i] = m.yVertex(iv) / sphere_radius;
        zc[i] = m.zVertex(iv) / sphere_radius;
      }
      if (zc[1] == real(1.0)) {  // :1742-1750
        theta_abs[iCell] = pii / real(2.);
      } else {
        theta_abs[iCell] = pii / real(2.) - mpas_sphere_angle(xc[1], yc[1], zc[1], xc[2], yc[2], zc[2], real(0.0), real(0.0), real(1.0));
      }
      thetat[1] = theta_abs[iCell];  // :1760-1772
      for (int i = 1; i <= n - 1; ++i) {
        int ip2 = i + 2;
        if (ip2 > n) ip2 = 2;
        thetav[i] = mpas_sphere_angle(xc[1], yc[1], zc[1], xc[i + 1], yc[i + 1], zc[i + 1], xc[ip2], yc[ip2], zc[ip2]);
        dl_sphere[i] = sphere_radius * mpas_arc_length(xc[1], yc[1], zc[1], xc[i + 1], yc[i + 1], zc[i + 1]);
        if (i > 1) thetat[i] = thetat[i - 1] + thetav[i - 1];
      }
      // :1776-1779. gfortran vectorised this loop: the lanes i = 1 .. kLanes*(cnt/kLanes) call libmvec's cos and sin
      // (one lane each), the remaining i sincos. Double precision: pairs (1,2), (3,4), ... of _ZGVbN2v_cos /
      // _ZGVbN2v_sin, an odd last i sincos@plt (reference executable, atm_initialize_deformation_weights +0x1a90 ...
      // +0x1b23). Single precision: groups of four of _ZGVbN4v_cosf / _ZGVbN4v_sinf (the loop unrolled for up to
      // six groups, +0x1a0e ... +0x1bbc; cnt <= 3 takes the scalar loop, +0x1ec1), the remaining i sincosf@plt
      // (+0x1c53 ... +0x1d0d).
      const int cnt = n - 1;
      for (int i = 1; i <= cnt; ++i) {
        if (libm::mvec_lane(i - 1, cnt)) {
          xp[i] = libm::mvec_cos(thetat[i]) * dl_sphere[i];
          yp[i] = libm::mvec_sin(thetat[i]) * dl_sphere[i];
        } else {
          real s, c;
          libm::sincos(thetat[i], &s, &c);
          xp[i] = c * dl_sphere[i];
          yp[i] = s * dl_sphere[i];
        }
      }
    } else {
      for (int i = 1; i <= n - 1; ++i) {  // :1783-1787
        const int iv = m.verticesOnCell(i, iCell);
        xp[i] = mpas_fix_periodicity(m.xVertex(iv), m.xCell(iCell), x_period) - m.xCell(iCell);
        yp[i] = mpas_fix_periodicity(m.yVertex(iv), m.yCell(iCell), y_period) - m.yCell(iCell);
      }
      for (int i = 1; i <= n - 1; ++i) {  // :1789-1794, atan2@plt
        const int ie = m.edgesOnCell(i, iCell);
        const real xe = mpas_fix_periodicity(m.xEdge(ie), m.xCell(iCell), x_period) - m.xCell(iCell);
        const real ye = mpas_fix_periodicity(m.yEdge(ie), m.yCell(iCell), y_period) - m.yCell(iCell);
        thetat[i] = libm::atan2(ye, xe);
      }
      theta_abs[iCell] = thetat[1];  // :1796
    }

    thetat[1] = theta_abs[iCell];  // :1802-1812 (values overwritten at :1821 before any read)
    for (int i = 2; i <= n - 1; ++i) {
      int ip1 = i + 1;
      if (ip1 == n) ip1 = 1;
      thetat[i] = mpas_plane_angle(real(0.0), real(0.0), real(0.0), xp[i] - xp[i - 1], yp[i] - yp[i - 1], real(0.0), xp[ip1] - xp[i],
                                   yp[ip1] - yp[i], real(0.0), real(0.0), real(0.0), real(1.0));
      thetat[i] = thetat[i] + thetat[i - 1];
    }

    real area_cell = real(0.);  // :1814-1822, atan2@plt
    for (int i = 1; i <= n - 1; ++i) {
      int ip1 = i + 1;
      if (ip1 == n) ip1 = 1;
      const real dx = xp[ip1] - xp[i];
      const real dy = yp[ip1] - yp[i];
      area_cell = area_cell + real(0.25) * (xp[i] + xp[ip1]) * (yp[ip1] - yp[i]) - real(0.25) * (yp[i] + yp[ip1]) * (xp[ip1] - xp[i]);
      thetat[i] = libm::atan2(dy, dx) - pii / real(2.);
    }

    for (int i = 1; i <= n - 1; ++i) {  // :1826-1846; sin / cos of thetat(i) fused into one sincos@plt
      int ip1 = i + 1;
      if (ip1 == n) ip1 = 1;
      const real dl = std::sqrt((xp[ip1] - xp[i]) * (xp[ip1] - xp[i]) + (yp[ip1] - yp[i]) * (yp[ip1] - yp[i]));
      real s, c;
      libm::sincos(thetat[i], &s, &c);
      const real sint2 = s * s;
      const real cost2 = c * c;
      const real sint_cost = s * c;
      m.deformation_coef_c2(i, iCell) = dl * cost2 / area_cell;
      m.deformation_coef_s2(i, iCell) = dl * sint2 / area_cell;
      m.deformation_coef_cs(i, iCell) = dl * sint_cost / area_cell;
      m.deformation_coef_c(i, iCell) = dl * c / area_cell;
      m.deformation_coef_s(i, iCell) = dl * s / area_cell;
      if (m.cellsOnEdge(1, m.edgesOnCell(i, iCell)) != iCell) {
        m.deformation_coef_c2(i, iCell) = -m.deformation_coef_c2(i, iCell);
        m.deformation_coef_s2(i, iCell) = -m.deformation_coef_s2(i, iCell);
        m.deformation_coef_cs(i, iCell) = -m.deformation_coef_cs(i, iCell);
      }
    }
  });
}

// mpas_atm_core.F:1391-1536
void atm_adv_coef_compression(Mesh& m) {
  const int nCells = m.nCells, nEdges = m.nEdges;
  auto adv = m.adv_coefs.view();
  auto adv3 = m.adv_coefs_3rd.view();
  parallel_for(1, nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {
    int cell_list[21];
    m.nAdvCellsForEdge(iEdge) = 0;
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    if (!(cell1 <= nCells || cell2 <= nCells)) return;  // :1431
    cell_list[1] = cell1;
    cell_list[2] = cell2;
    int n = 2;
    for (int i = 1; i <= m.nEdgesOnCell(cell1); ++i) {  // :1438-1443
      if (m.cellsOnCell(i, cell1) != cell2) {
        n = n + 1;
        if (n > 20) return kernel_fail("atm_adv_coef_compression: more than 20 cells overflow MPAS's cell_list(20)");
        cell_list[n] = m.cellsOnCell(i, cell1);
      }
    }
    for (int iCell = 1; iCell <= m.nEdgesOnCell(cell2); ++iCell) {  // :1446-1456
      bool addcell = true;
      for (int i = 1; i <= n; ++i)
        if (cell_list[i] == m.cellsOnCell(iCell, cell2)) addcell = false;
      if (addcell) {
        n = n + 1;
        if (n > 20) return kernel_fail("atm_adv_coef_compression: more than 20 cells overflow MPAS's cell_list(20)");
        cell_list[n] = m.cellsOnCell(iCell, cell2);
      }
    }
    if (n > 15) return kernel_fail("atm_adv_coef_compression: more than 15 cells overflow advCellsForEdge(FIFTEEN, nEdges)");
    m.nAdvCellsForEdge(iEdge) = n;  // :1458-1461
    for (int iCell = 1; iCell <= n; ++iCell) m.advCellsForEdge(iCell, iEdge) = cell_list[iCell];

    for (int j = 1; j <= 15; ++j) {  // :1465-1466
      adv(j, iEdge) = real(0.);
      adv3(j, iEdge) = real(0.);
    }
    auto slot = [&](int c) {  // the last j with cell_list(j) == c (0: none)
      int j_in = 0;
      for (int j = 1; j <= n; ++j)
        if (cell_list[j] == c) j_in = j;
      // (on the GPU the launch throws; slot 1 keeps the thread's indices inside the arrays until then)
      if (j_in == 0) return kernel_fail("atm_adv_coef_compression: cell not in cell_list (MPAS would index slot 0)"), 1;
      return j_in;
    };
    int j_in = slot(cell1);  // :1471-1476
    adv(j_in, iEdge) = adv(j_in, iEdge) + m.deriv_two(1, 1, iEdge);
    adv3(j_in, iEdge) = adv3(j_in, iEdge) + m.deriv_two(1, 1, iEdge);
    for (int iCell = 1; iCell <= m.nEdgesOnCell(cell1); ++iCell) {  // :1478-1485
      j_in = slot(m.cellsOnCell(iCell, cell1));
      adv(j_in, iEdge) = adv(j_in, iEdge) + m.deriv_two(iCell + 1, 1, iEdge);
      adv3(j_in, iEdge) = adv3(j_in, iEdge) + m.deriv_two(iCell + 1, 1, iEdge);
    }
    j_in = slot(cell2);  // :1490-1495
    adv(j_in, iEdge) = adv(j_in, iEdge) + m.deriv_two(1, 2, iEdge);
    adv3(j_in, iEdge) = adv3(j_in, iEdge) - m.deriv_two(1, 2, iEdge);
    for (int iCell = 1; iCell <= m.nEdgesOnCell(cell2); ++iCell) {  // :1497-1504
      j_in = slot(m.cellsOnCell(iCell, cell2));
      adv(j_in, iEdge) = adv(j_in, iEdge) + m.deriv_two(iCell + 1, 2, iEdge);
      adv3(j_in, iEdge) = adv3(j_in, iEdge) - m.deriv_two(iCell + 1, 2, iEdge);
    }
    for (int j = 1; j <= n; ++j) {  // :1506-1509
      adv(j, iEdge) = -((m.dcEdge(iEdge) * m.dcEdge(iEdge)) * adv(j, iEdge) / real(12.));
      adv3(j, iEdge) = -((m.dcEdge(iEdge) * m.dcEdge(iEdge)) * adv3(j, iEdge) / real(12.));
    }
    j_in = slot(cell1);  // :1513-1517
    adv(j_in, iEdge) = adv(j_in, iEdge) + real(0.5);
    j_in = slot(cell2);  // :1519-1523
    adv(j_in, iEdge) = adv(j_in, iEdge) + real(0.5);
    for (int j = 1; j <= n; ++j) {  // :1527-1530
      adv(j, iEdge) = m.dvEdge(iEdge) * adv(j, iEdge);
      adv3(j, iEdge) = m.dvEdge(iEdge) * adv3(j, iEdge);
    }
  });
}

// mpas_atm_core.F:1539-1558: whole arrays, garbage element and unused slots included
void atm_couple_coef_3rd_order(Mesh& m, const InitConfig& cfg) {
  const real c = cfg.config_coef_3rd_order;
  parallel_for_n(m.adv_coefs_3rd.size(), [=, m = view(m)] CPPMPAS_LAMBDA(std::size_t k) {
    m.adv_coefs_3rd.data()[k] = c * m.adv_coefs_3rd.data()[k];
  });
  parallel_for_n(m.zb3_cell.size(), [=, m = view(m)] CPPMPAS_LAMBDA(std::size_t k) {
    m.zb3_cell.data()[k] = c * m.zb3_cell.data()[k];
  });
}

// mpas_atm_core.F:1124-1181. (a+b)/2.0 is (a+b)*0.5 in the reference (exact). The edge loops call pow@plt; the
// meshScalingRegionalCell loop is vectorised (libm::mvec_lane): in the double build cells (1,2), (3,4), ... call
// _ZGVbN2vv_pow, an odd last cell pow@plt (reference executable, atm_compute_mesh_scaling +0x8e0 ... +0x9ad); in the
// single build (MPAS PRECISION=single) the loop runs for nCells >= 4 (+0x7d4 cmp $0x2 on nCells-1), four cells per
// _ZGVbN4vv_powf call for cells 1 .. 4*(nCells/4) (+0x917) and scalar powf@plt for the last nCells % 4 (+0x9ca ...)
void atm_compute_mesh_scaling(Mesh& m, const InitConfig& cfg) {
  const int nEdges = m.nEdges, nCells = m.nCells;
  fill_all(m.meshScalingDel2, real(1.0));  // :1153-1154
  fill_all(m.meshScalingDel4, real(1.0));
  if (cfg.config_h_ScaleWithMesh) {
    parallel_for(1, nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {  // :1156-1161
      const int cell1 = m.cellsOnEdge(1, iEdge);
      const int cell2 = m.cellsOnEdge(2, iEdge);
      m.meshScalingDel2(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.25));
      m.meshScalingDel4(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.75));
    });
  }
  fill_all(m.meshScalingRegionalCell, real(1.0));  // :1167-1168
  fill_all(m.meshScalingRegionalEdge, real(1.0));
  if (cfg.config_h_ScaleWithMesh) {
    parallel_for(1, nEdges, [=, m = view(m)] CPPMPAS_LAMBDA(int iEdge) {  // :1170-1174
      const int cell1 = m.cellsOnEdge(1, iEdge);
      const int cell2 = m.cellsOnEdge(2, iEdge);
      m.meshScalingRegionalEdge(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.25));
    });
    // :1176-1178: the libmvec lanes for cells 1 .. kLanes*(nCells/kLanes), the scalar pow for the rest
    parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {
      const real p = libm::mvec_lane(iCell - 1, nCells) ? libm::mvec_pow(m.meshDensity(iCell), real(0.25))
                                                         : libm::pow(m.meshDensity(iCell), real(0.25));
      m.meshScalingRegionalCell(iCell) = real(1.0) / p;
    });
  }
}

// mpas_atm_core.F:1274-1388. sin(...)**2.0 and sin(...)**2 are s*s (no pow call in the reference); sin@plt.
void atm_compute_damping_coefs(Mesh& m, const InitConfig& cfg) {
  const int nCells = m.nCells, nVertLevels = m.nVertLevels;
  fits_column(nVertLevels, "atm_compute_damping_coefs");
  const real pii = kPi;  // :1292-1293
  const real config_zd = cfg.config_zd, config_xnutr = cfg.config_xnutr;
  fill_all(m.dss, real(0.0));  // :1304
  parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :1305-1313
    const real zt = m.zgrid(nVertLevels + 1, iCell);
    for (int k = 1; k <= nVertLevels; ++k) {
      const real z = real(0.5) * (m.zgrid(k, iCell) + m.zgrid(k + 1, iCell));
      if (z > config_zd) {
        const real s = libm::sin(real(0.5) * pii * (z - config_zd) / (zt - config_zd));
        m.dss(k, iCell) = config_xnutr * (s * s);
      }
    }
  });
  const real min_coeff = cfg.config_epssm_minimum, max_coeff = cfg.config_epssm_maximum;
  const real transition_lower_bound = cfg.config_epssm_transition_bottom_z;
  const real transition_upper_bound = cfg.config_epssm_transition_top_z;
  // the levels at or above the transition's top (:1355, :1369: max_coeff) have no reference: JW's 45 km top (26
  // levels, mpas842-dbl-jw-001) runs the transition branch (:1357-1359, :1371-1373: sin(0.5*pii*z)**2) on its levels
  // between 30 and 45 km, every other reference's top is at 30 km. Refused on the host before the sequence below
  {
    auto check = [&](real h) {
      if (h >= transition_upper_bound)
        throw Error("atm_compute_damping_coefs: a level at " + std::to_string(h) +
                    " m, at or above config_epssm_transition_top_z (mpas_atm_core.F:1355, 1369; no reference's model "
                    "top is that high) has no verified port");
    };
    real hw = 0.0;  // height_w_levels(k)
    for (int k = 1; k <= nVertLevels; ++k) {
      const real hw1 = hw + 1.0 / m.rdzw(k);
      check(hw);
      check(0.5 * (hw1 + hw));
      hw = hw1;
    }
    check(hw);
  }
  // one sequence (:1330-1381, height_w_levels(k+1) from height_w_levels(k)): one thread
  serial([=, m = view(m)] CPPMPAS_LAMBDA() {
  Column<real> height_u_levels(nVertLevels + 1), epssm_coeff_u(nVertLevels + 1),
      height_w_levels(nVertLevels + 2), epssm_coeff_w(nVertLevels + 2);
  const real transition_width = transition_upper_bound - transition_lower_bound;  // :1330
  std::fill(height_w_levels.begin(), height_w_levels.end(), real(0.0));                 // :1335
  for (int k = 1; k <= nVertLevels; ++k) {                                        // :1336-1339
    height_w_levels[k + 1] = height_w_levels[k] + real(1.0) / m.rdzw(k);
    height_u_levels[k] = real(0.5) * (height_w_levels[k + 1] + height_w_levels[k]);
  }
  for (int k = 1; k <= nVertLevels; ++k) {  // :1352-1366
    if (height_u_levels[k] <= transition_lower_bound) {
      epssm_coeff_u[k] = min_coeff;
    } else if (height_u_levels[k] >= transition_upper_bound) {
      epssm_coeff_u[k] = max_coeff;
    } else {
      const real z = (height_u_levels[k] - transition_lower_bound) / transition_width;
      const real s = libm::sin(real(0.5) * pii * z);
      epssm_coeff_u[k] = min_coeff + s * s * (max_coeff - min_coeff);
    }
    m.etp(k) = real(0.5) * (real(1.0) + epssm_coeff_u[k]);
    m.etm(k) = real(0.5) * (real(1.0) - epssm_coeff_u[k]);
  }
  for (int k = 1; k <= nVertLevels + 1; ++k) {  // :1367-1381
    if (height_w_levels[k] <= transition_lower_bound) {
      epssm_coeff_w[k] = min_coeff;
    } else if (height_w_levels[k] >= transition_upper_bound) {
      epssm_coeff_w[k] = max_coeff;
    } else {
      const real z = (height_w_levels[k] - transition_lower_bound) / transition_width;
      const real s = libm::sin(real(0.5) * pii * z);
      epssm_coeff_w[k] = min_coeff + s * s * (max_coeff - min_coeff);
    }
    m.ewp(k) = real(0.5) * (real(1.0) + epssm_coeff_w[k]);
    m.ewm(k) = real(0.5) * (real(1.0) - epssm_coeff_w[k]);
  }
  });
}

// src/core_atmosphere/dynamics/mpas_atm_boundaries.F:659-753 (nRelaxZone = 5, :37)
void mpas_atm_setup_bdy_masks(Mesh& m) {
  constexpr int nRelaxZone = 5;
  const int nCells = m.nCells;
  parallel_for_n(m.bdyMaskCell.size(), [=, m = view(m)] CPPMPAS_LAMBDA(std::size_t k) {  // :697-699, whole arrays
    if (m.bdyMaskCell.data()[k] > nRelaxZone) m.specZoneMaskCell.data()[k] = real(1.0);
  });
  parallel_for_n(m.bdyMaskEdge.size(), [=, m = view(m)] CPPMPAS_LAMBDA(std::size_t k) {
    if (m.bdyMaskEdge.data()[k] > nRelaxZone) m.specZoneMaskEdge.data()[k] = real(1.0);
  });
  parallel_for_n(m.bdyMaskVertex.size(), [=, m = view(m)] CPPMPAS_LAMBDA(std::size_t k) {
    if (m.bdyMaskVertex.data()[k] > nRelaxZone) m.specZoneMaskVertex.data()[k] = real(1.0);
  });
  fill_all(m.nearestRelaxationCell, nCells + 1);  // :702
  parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :708-722
    auto dist2 = [&](int a, int b) {
      const real dx = m.xCell(a) - m.xCell(b), dy = m.yCell(a) - m.yCell(b), dz = m.zCell(a) - m.zCell(b);
      return dx * dx + dy * dy + dz * dz;
    };
    if (m.bdyMaskCell(iCell) == nRelaxZone + 1) {
      real dmin = real(1.0e36);
      for (int j = 1; j <= m.nEdgesOnCell(iCell); ++j) {
        const int i = m.cellsOnCell(j, iCell);
        if (m.bdyMaskCell(i) == nRelaxZone) {
          const real d = dist2(i, iCell);
          if (d < dmin) {
            dmin = d;
            m.nearestRelaxationCell(iCell) = i;
          }
        }
      }
    }
  });
  parallel_for(1, nCells, [=, m = view(m)] CPPMPAS_LAMBDA(int iCell) {  // :728-751
    auto dist2 = [&](int a, int b) {
      const real dx = m.xCell(a) - m.xCell(b), dy = m.yCell(a) - m.yCell(b), dz = m.zCell(a) - m.zCell(b);
      return dx * dx + dy * dy + dz * dz;
    };
    if (m.bdyMaskCell(iCell) == nRelaxZone + 2) {
      real dmin = real(1.0e36);
      for (int j = 1; j <= m.nEdgesOnCell(iCell); ++j) {
        const int i = m.cellsOnCell(j, iCell);
        if (m.bdyMaskCell(i) == nRelaxZone + 1) {
          for (int jj = 1; jj <= m.nEdgesOnCell(i); ++jj) {
            const int ii = m.cellsOnCell(jj, i);
            if (m.bdyMaskCell(ii) == nRelaxZone) {
              const real d = dist2(ii, iCell);
              if (d < dmin) {
                dmin = d;
                m.nearestRelaxationCell(iCell) = ii;
              }
            }
          }
        }
      }
    }
  });
}

// src/core_atmosphere/dynamics/mpas_atm_time_integration.F:7440-7665, cellStart..cellEnd = 1..nCells,
// edgeStart..edgeEnd = 1..nEdges (one thread). The exner / exner_base loop (:7633-7638) is vectorised over k:
// levels (1,2), (3,4), ... call _ZGVbN2vv_pow (one lane each), an odd last level pow@plt (reference executable,
// atm_init_coupled_diagnostics +0x41b0 ... +0x43af). The scalar loop +0x4a37 (pow@plt on every level) is taken for
// nVertLevels <= 2 (+0x3ff0: cmpl $0x1 against nVertLevels - 1, jbe, so the vector loop needs at least 3 levels) or
// overlapping arrays.
void atm_init_coupled_diagnostics(const Mesh& m, State& s, Diag& d) {
  const int nVertLevels = m.nVertLevels;
  int index_qv = 0;
  for (std::size_t k = 0; k < s.scalar_names.size(); ++k)
    if (s.scalar_names[k] == "qv") index_qv = static_cast<int>(k) + 1;
  if (index_qv == 0) throw Error("atm_init_coupled_diagnostics: qv is not an active scalar");
  constexpr real rcv = rgas / (cp - rgas);  // :7538
  constexpr real p0 = real(1.e5);                 // :7539
  constexpr real rgas_p0 = rgas / p0;       // (rgas/p0) of :7635-7636, folded
  const auto zz = m.zz.cview();
  auto theta_m = s.theta_m.view();
  auto rho_zz = s.rho_zz.view();

  parallel_for(1, m.nCells, [=, s = view(s)] CPPMPAS_LAMBDA(int iCell) {  // :7543-7549
    for (int k = 1; k <= nVertLevels; ++k) {
      theta_m(k, iCell) = s.theta(k, iCell) * (real(1.) + rvord * s.scalars(index_qv, k, iCell));
      rho_zz(k, iCell) = s.rho(k, iCell) / zz(k, iCell);
    }
  });
  parallel_for(1, m.nEdges, [=, m = view(m), s = view(s), d = view(d)] CPPMPAS_LAMBDA(int iEdge) {  // :7556-7563
    const int cell1 = m.cellsOnEdge(1, iEdge);
    const int cell2 = m.cellsOnEdge(2, iEdge);
    for (int k = 1; k <= nVertLevels; ++k)
      d.ru(k, iEdge) = real(0.5) * s.u(k, iEdge) * (rho_zz(k, cell1) + rho_zz(k, cell2));
  });
  parallel_for(1, m.nCells, [=, m = view(m), s = view(s), d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7572-7582
    d.rw(1, iCell) = real(0.0);
    d.rw(nVertLevels + 1, iCell) = real(0.0);
    for (int k = 2; k <= nVertLevels; ++k) {
      d.rw(k, iCell) = s.w(k, iCell) * (m.fzp(k) * rho_zz(k - 1, iCell) + m.fzm(k) * rho_zz(k, iCell)) *
                       (m.fzp(k) * zz(k - 1, iCell) + m.fzm(k) * zz(k, iCell));
    }
  });
  parallel_for(1, m.nCells, [=, m = view(m), d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7587-7600
    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {
      const int iEdge = m.edgesOnCell(i, iCell);
      for (int k = 2; k <= nVertLevels; ++k) {
        const real flux = (m.fzm(k) * d.ru(k, iEdge) + m.fzp(k) * d.ru(k - 1, iEdge));
        d.rw(k, iCell) = d.rw(k, iCell) - m.edgesOnCell_sign(i, iCell) *
                                              (m.zb_cell(k, i, iCell) + std::copysign(real(1.0), flux) * m.zb3_cell(k, i, iCell)) *
                                              flux * (m.fzp(k) * zz(k - 1, iCell) + m.fzm(k) * zz(k, iCell));
      }
    }
  });
  parallel_for(1, m.nCells, [=, s = view(s), d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7605-7609
    for (int k = 1; k <= nVertLevels; ++k) d.rho_p(k, iCell) = rho_zz(k, iCell) - s.rho_base(k, iCell);
  });
  parallel_for(1, m.nCells, [=, s = view(s), d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7614-7618
    for (int k = 1; k <= nVertLevels; ++k) d.rtheta_base(k, iCell) = s.theta_base(k, iCell) * s.rho_base(k, iCell);
  });
  parallel_for(1, m.nCells, [=, s = view(s), d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7623-7628
    for (int k = 1; k <= nVertLevels; ++k)
      d.rtheta_p(k, iCell) = theta_m(k, iCell) * d.rho_p(k, iCell) +
                             s.rho_base(k, iCell) * (theta_m(k, iCell) - s.theta_base(k, iCell));
  });
  parallel_for(1, m.nCells, [=, d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7633-7638
    auto lane = [&](int k, bool vector) {
      const real xe = zz(k, iCell) * rgas_p0 * (d.rtheta_p(k, iCell) + d.rtheta_base(k, iCell));
      const real xb = zz(k, iCell) * rgas_p0 * (d.rtheta_base(k, iCell));
      d.exner(k, iCell) = vector ? libm::mvec_pow(xe, rcv) : libm::pow(xe, rcv);
      d.exner_base(k, iCell) = vector ? libm::mvec_pow(xb, rcv) : libm::pow(xb, rcv);
    };
#if defined(CPPMPAS_SINGLE_PRECISION)
    // The single-precision reference (atm_init_coupled_diagnostics of the mpas-build asset mpas-8.4.2-single-7be24aab:
    // _ZGVbN4vv_powf at +0x3f8f and +0x401f) runs the vectorised k loop only for nVertLevels >= 33 (cmpl $0x1f on
    // nVertLevels - 1 before the alias checks, +0x3d20; fewer levels: the scalar loop at +0x4a24, powf@plt), four
    // levels per call over k = 1 .. 4*(nVertLevels/4), the remaining levels powf@plt
    for (int k = 1; k <= nVertLevels; ++k) lane(k, nVertLevels >= 33 && libm::mvec_lane(k - 1, nVertLevels));
    return;
#endif
    if (nVertLevels <= 2) {
      for (int k = 1; k <= nVertLevels; ++k) lane(k, false);
      return;
    }
    int k = 1;
    for (; k + 1 <= nVertLevels; k += 2) {
      lane(k, true);
      lane(k + 1, true);
    }
    if (k <= nVertLevels) lane(k, false);
  });
  parallel_for(1, m.nCells, [=, d = view(d)] CPPMPAS_LAMBDA(int iCell) {  // :7643-7651
    for (int k = 1; k <= nVertLevels; ++k) {
      d.pressure_p(k, iCell) = zz(k, iCell) * rgas *
                               (d.exner(k, iCell) * d.rtheta_p(k, iCell) +
                                d.rtheta_base(k, iCell) * (d.exner(k, iCell) - d.exner_base(k, iCell)));
      d.pressure_base(k, iCell) = zz(k, iCell) * rgas * d.exner_base(k, iCell) * d.rtheta_base(k, iCell);
    }
  });
}

// mpas_atm_core.F:366-617, in MPAS's order
void atm_mpas_init_block(Mesh& m, State& s, Diag& d, const InitConfig& cfg, std::vector<std::string>& log) {
  if (cfg.config_do_DAcycling) throw Error("atm_mpas_init_block: config_do_DAcycling = true is not ported");
  allocate_init_fields(m, s, d, cfg.config_do_restart);
  allocate_solve_diag_fields(m, d);
  atm_compute_signs(m, log);                                                       // :427
  atm_compute_inverses(m);                                                         // :459-473
  atm_initialize_deformation_weights(m, m.nCells, m.on_a_sphere, m.sphere_radius);  // :478-480
  atm_adv_coef_compression(m);                                                     // :482
  atm_couple_coef_3rd_order(m, cfg);                                               // :484
  SolveDiagWork work;
  allocate_solve_diag_work(m, work);  // :492-499 module ke_vertex / ke_edge, garbage column zeroed
  // :502-517 thread ranges: one thread, cellThreadStart(1) = 1, cellThreadEnd(1) = nCells etc.
  // (mpas_atm_threading.F:114-125); :519 mpas_atm_pre_compute_solve_diagnostics only moves data for OpenACC
  // :522-530: a cold start (or DA cycling) couples the state read from the input stream; a restart run keeps the
  // coupled fields the restart stream holds
  if (!cfg.config_do_restart || (cfg.config_do_restart && cfg.config_do_DAcycling)) atm_init_coupled_diagnostics(m, s, d);
  atm_compute_solve_diagnostics(cfg.config_dt, cfg.config_apvm_upwinding, m, s.rho_zz, s.u, d, work, 1, m.nCells, 1,
                                m.nVertices, 1, m.nEdges);  // :532-535, time level 1, dt = config_dt, no rk_step
  // :538 mpas_atm_post_compute_solve_diagnostics (OpenACC data only); :540-541 deallocate ke_vertex / ke_edge
  mpas_initialize_vectors(m);  // :543 mpas_rbf_interp_initialize
  mpas_init_reconstruct(m);    // :544
  // :552-563 (h2d / d2h are OpenACC copies)
  mpas_reconstruct_2d(m, s.u, d.uReconstructX, d.uReconstructY, d.uReconstructZ, d.uReconstructZonal,
                      d.uReconstructMeridional);
  // :565-597 (moist physics) physics initialisation: later unit
  atm_compute_mesh_scaling(m, cfg);   // :599
  atm_compute_damping_coefs(m, cfg);  // :601
  mpas_atm_setup_bdy_masks(m);        // :606
}

namespace {
std::string num(real x) {
  std::ostringstream o;
  o.precision(17);
  o << x;
  return o.str();
}
}  // namespace

// mpas_atm_core.F:155-201
void atm_core_init_len_disp(Mesh& m, InitConfig& cfg, std::vector<std::string>& log) {
  if (!m.nominalMinDc.allocated()) throw Error("atm_core_init: nominalMinDc was not read");
  real& nominalMinDc = m.nominalMinDc(1);
  log.push_back("");
  if (cfg.config_len_disp > real(0.0)) {  // :170-185
    log.push_back("Setting nominalMinDc to " + num(cfg.config_len_disp) + " based on namelist option config_len_disp");
    if (nominalMinDc > real(0.0) && std::fabs(nominalMinDc - cfg.config_len_disp) > real(1.0e-6) * cfg.config_len_disp) {
      log.push_back("WARNING: nominalMinDc was read from input file as a positive value (" + num(nominalMinDc) +
                    ") that differs");
      log.push_back("WARNING: from the specified config_len_disp value (" + num(cfg.config_len_disp) + ")");
    }
    nominalMinDc = cfg.config_len_disp;
  } else if (nominalMinDc > real(0.0)) {  // :190-192
    log.push_back("Setting config_len_disp to " + num(nominalMinDc) + " based on nominalMinDc value in input file");
    cfg.config_len_disp = nominalMinDc;
  } else {  // :193-199
    throw Error("Both config_len_disp and nominalMinDc are <= 0.0. Please either specify config_len_disp in the "
                "&nhyd_model namelist group, or use an input file that provides a valid value for the nominalMinDc "
                "variable.");
  }
}

// mpas_atm_core.F:238-239: startTimeStamp, the start time of the clock (atm_simulation_clock_init, :329-338) as
// mpas_get_time's dateTimeString: config_start_time, or for 'file' the time read from the restart_timestamp file
// (:329-334, core/mpas_timekeeping.hpp read_restart_timestamp; cfg.restart_timestamp_path). Only a time already in
// the form YYYY-MM-DD_hh:mm:ss with every field in its range in the gregorian calendar (February 29 in a leap year)
// is handled: other spellings and fields out of their range (month 13, day 32, February 29 of 2001, hour 24, ...),
// which ESMF_TimeSet normalises or refuses (mpas_set_time's error is not checked, :338), have no verified port.
std::string atm_start_time_stamp(const InitConfig& cfg) {
  std::string stamp = cfg.config_start_time;
  if (stamp == "file") {
    if (cfg.restart_timestamp_path.empty())
      throw Error("config_start_time = 'file': no restart_timestamp file is given (InitConfig::restart_timestamp_path)");
    stamp = read_restart_timestamp(cfg.restart_timestamp_path);
  }
  static const std::regex canonical(R"(\d{4}-\d{2}-\d{2}_\d{2}:\d{2}:\d{2})");
  if (!std::regex_match(stamp, canonical))
    throw Error("config_start_time = '" + cfg.config_start_time +
                "': only YYYY-MM-DD_hh:mm:ss is handled (other spellings of mpas_set_time have no verified port)");
  if (!is_time_stamp(stamp))
    throw Error("config_start_time = '" + cfg.config_start_time +
                "': a field out of its range is not handled (ESMF_TimeSet's handling of it has no verified port)");
  return stamp;
}

// mpas_atm_core.F:1578-1617 without physics_compatibility_check (:1597-1603: it tests only
// config_gwdo_scheme = 'bl_ysu_gwdo', which no accepted physics suite selects)
void mpas_atm_run_compatibility(const Mesh& m, const InitConfig& cfg, std::vector<std::string>& log) {
  // mpas_atm_bdy_checks, dynamics/mpas_atm_boundaries.F:775-874
  log.push_back("");
  log.push_back("Checking consistency of limited-area settings...");
  log.push_back(std::string(" - config_apply_lbcs = ") + (cfg.config_apply_lbcs ? "T" : "F"));
  if (!m.bdyMaskCell.allocated()) throw Error("mpas_atm_run_compatibility: bdyMaskCell was not read");
  int maxmask = -2147483647;
  for (int iCell = 1; iCell <= m.nCellsSolve(); ++iCell) maxmask = std::max(maxmask, m.bdyMaskCell(iCell));
  maxmask = par::comm().max_int(maxmask);  // mpas_atm_boundaries.F:822 mpas_dmpar_max_int
  log.push_back(" - Maximum value in bdyMaskCell = " + std::to_string(maxmask));
  if (!cfg.config_apply_lbcs && maxmask > 0)
    throw Error("Boundary cells found in the bdyMaskCell field, but config_apply_lbcs = false. Please ensure that "
                "config_apply_lbcs = true for limited-area simulations.");
  if (cfg.config_apply_lbcs && maxmask == 0)
    throw Error("config_apply_lbcs = true, but no boundary cells found in the bdyMaskCell field. Please ensure that "
                "config_apply_lbcs = false for global simulations.");
  // mpas_atm_boundaries.F:852-868, the lbc_in stream's input interval: checked by the run's stream setup
  // (core_atmosphere/atm_boundaries.hpp setup_lbc_stream) before atm_core_init
  // mpas_atm_dynamics_checks, dynamics/mpas_atm_time_integration.F:134-208 (warnings only)
  log.push_back("");
  log.push_back("Checking consistency of dynamics settings...");
  if (cfg.config_positive_definite)
    log.push_back("WARNING: The positive definite advection option is currently unimplemented, and setting "
                  "config_positive_definite = true will enable monotonic advection.");
  if (cfg.config_epssm != real(0.0))
    log.push_back("WARNING: The specification of the off-centering parameter for the vertically implicit acoustic "
                  "integration using config_epssm in the &nhyd_model namelist group is no longer supported.");
}

// atm_core_init, mpas_atm_core.F:155-262: the parts that touch fields, around atm_mpas_init_block
// cfg is MPAS's config pool: config_len_disp keeps the value :190-192 gives it.
void atm_core_init(Mesh& m, State& s, Diag& d, InitConfig& cfg, std::vector<std::string>& log) {
  // the clock is set up from config_start_time before atm_core_init (mpas_subdriver.F:288): checked first
  const std::string stamp = atm_start_time_stamp(cfg);  // :238-239
  atm_core_init_len_disp(m, cfg, log);                // :155-201
  halo_exchange(m, s.u, Element::Edge, {1, 2, 3});    // :241 'initialization:u' (mpas_atm_halos.F:186)
  mpas_atm_run_compatibility(m, cfg, log);            // :247-251
  atm_mpas_init_block(m, s, d, cfg, log);             // :259
  s.xtime = stamp;                                    // :261-262, xtime = startTimeStamp (blank-padded)
  s.xtime.resize(64, ' ');
  // :279 'initialization:pv_edge,ru,rw' (mpas_atm_halos.F:190-192): pv_edge and ru layers 1-3, rw layers 1 and 2
  halo_exchange(m, d.pv_edge, Element::Edge, {1, 2, 3});
  halo_exchange(m, d.ru, Element::Edge, {1, 2, 3});
  halo_exchange(m, d.rw, Element::Cell, {1, 2});
}

const std::vector<std::string>& init_block_computed_fields() {
  static const std::vector<std::string> v = {
      // mesh pool, computed (allocate_init_fields) or overwritten (dss, mpas_initialize_vectors, mpas_init_reconstruct)
      "invAreaCell", "invDvEdge", "invDcEdge", "invAreaTriangle", "edgesOnCell_sign", "edgesOnVertex_sign", "zb_cell",
      "zb3_cell", "kiteForCell", "advCellsForEdge", "nAdvCellsForEdge", "adv_coefs", "adv_coefs_3rd",
      "deformation_coef_c2", "deformation_coef_s2", "deformation_coef_cs", "deformation_coef_c", "deformation_coef_s",
      "meshScalingDel2", "meshScalingDel4", "meshScalingRegionalCell", "meshScalingRegionalEdge", "etp", "etm", "ewp",
      "ewm", "specZoneMaskCell", "specZoneMaskEdge", "specZoneMaskVertex", "nearestRelaxationCell", "dss",
      "edgeNormalVectors", "localVerticalUnitVectors", "cellTangentPlane", "coeffs_reconstruct", "nominalMinDc",
      // state and diag
      "xtime", "theta_m", "rho_zz", "ru", "rw", "rho_p", "rtheta_base", "rtheta_p", "exner", "exner_base",
      "pressure_p", "pressure_base",
      // atm_compute_solve_diagnostics and mpas_reconstruct (CORE:532-563)
      "v", "rho_edge", "vorticity", "divergence", "ke", "pv_edge", "pv_vertex", "pv_cell", "gradPVt", "gradPVn",
      "uReconstructX", "uReconstructY", "uReconstructZ", "uReconstructZonal", "uReconstructMeridional"};
  return v;
}

bool mesh_scaling_unverified(const Mesh& m, const InitConfig& cfg) {
  if (!cfg.config_h_ScaleWithMesh) return false;
  if (!m.meshDensity.allocated() || m.meshDensity.extent(0) < m.nCells)
    throw Error("mesh_scaling_unverified: meshDensity was not read");
  // RGV48 (mpas842-dbl-rgv48-001, x5.30210: 27095 distinct meshDensity values, nCells = 30210) verifies the scaling of
  // a variable-resolution mesh: the pow@plt of the edge loops and the _ZGVbN2vv_pow lanes of meshScalingRegionalCell
  // (initdump_RGV48_meshScaling*, dycore_RGV48_*). An odd nCells sends the last cell of that loop through scalar
  // pow@plt (atm_compute_mesh_scaling), which no reference has: unverified unless its meshDensity is 1 (pow = 1).
  return mesh_scaling_tail_unverified(m);
}

bool mesh_scaling_tail_unverified(const Mesh& m) {
  // the scalar cells of meshScalingRegionalCell's vectorised loop (atm_compute_mesh_scaling): kLanes*(nCells/kLanes)+1
  // .. nCells. Double build: the last cell of an odd nCells, which no reference has (RGV48: 30210 cells). Single build
  // (PRECISION=single): the nCells % 4 cells after the _ZGVbN4vv_powf lanes, three unrolled powf@plt calls, or every
  // cell through the loop's scalar copy when nCells < 4 (+0x7d7 jbe); RGV48's single reference (mpas842-sgl-rgv48-002,
  // 30210 % 4 = 2) runs the first two of those calls on cells 30209-30210, the third (nCells % 4 = 3) and the scalar
  // copy no reference runs. A tail cell whose pow is unverified counts only with meshDensity other than 1 (pow = 1).
  if (!(m.meshDensity.allocated() && m.meshDensity.extent(0) >= m.nCells))
    throw Error("mesh_scaling_tail_unverified: meshDensity was not read");
  const int first = libm::kLanes * (m.nCells / libm::kLanes) + 1;
#if defined(CPPMPAS_SINGLE_PRECISION)
  const int verified = m.nCells >= libm::kLanes ? 2 : 0;
#else
  const int verified = 0;
#endif
  for (int iCell = first + verified; iCell <= m.nCells; ++iCell)
    if (m.meshDensity(iCell) != real(1.0)) return true;
  return false;
}

std::vector<std::string> init_block_verified_fields(int nVertLevels, bool scaled_mesh) {
  // restart / step-0 tests (init_restart_*, init_step0_*) and every field of the initdump stream (initdump_*_*)
  std::vector<std::string> v = {"edgeNormalVectors", "localVerticalUnitVectors", "cellTangentPlane",
                                "coeffs_reconstruct", "dss", "nominalMinDc"};
  const std::vector<std::string>& all = init_block_computed_fields();
  // exner and what uses it: the last level of an odd nVertLevels, and every level of nVertLevels <= 2, go through the
  // scalar pow (atm_init_coupled_diagnostics), which no reference exercises
  const std::vector<std::string> pow_tail = {"exner", "exner_base", "pressure_p", "pressure_base"};
  // the mesh scaling pows (atm_compute_mesh_scaling) only ever had the argument 1 in a reference (JW)
  const std::vector<std::string> scaling = {"meshScalingDel2", "meshScalingDel4", "meshScalingRegionalCell",
                                            "meshScalingRegionalEdge"};
  for (const auto& n : all) {
    if (std::find(v.begin(), v.end(), n) != v.end()) continue;
    if (scaled_mesh && std::find(scaling.begin(), scaling.end(), n) != scaling.end()) continue;
#if defined(CPPMPAS_SINGLE_PRECISION)
    // FP32: the exner loop's 4-lane powf (nVertLevels >= 33) and its scalar powf (the tail, and every level below 33)
    // are both exercised by the single references (RG 55 levels, MW 70, SC 40, JW 26: all scalar)
    (void)nVertLevels;
    (void)pow_tail;
#else
    if ((nVertLevels % 2 != 0 || nVertLevels <= 2) && std::find(pow_tail.begin(), pow_tail.end(), n) != pow_tail.end()) continue;
#endif
    v.push_back(n);
  }
  return v;
}

}  // namespace cppmpas
