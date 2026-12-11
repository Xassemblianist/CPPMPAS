// SPDX-License-Identifier: GPL-3.0-or-later
// mesh_scaling_tail_unverified (core_atmosphere/atm_init.hpp): the cells after the libmvec lanes of
// meshScalingRegionalCell's vectorised loop (mpas_atm_core.F:1176-1178) whose scalar pow no reference runs, with a
// meshDensity other than 1. Built on cppmpas (double: the last cell of an odd nCells) and on cppmpas_fp32 (single:
// the third tail cell of nCells % 4 = 3 and every cell of nCells < 4; RGV48's single reference runs tail cells one
// and two, 30210 % 4 = 2). Synthetic meshes: only nCells and meshDensity are read.
#include <cstdio>
#include <string>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core_atmosphere/atm_init.hpp"

using namespace cppmpas;

namespace {
int fails = 0;
void expect(bool ok, const std::string& what) {
  std::printf("%s: %s\n", ok ? "ok" : "FAIL", what.c_str());
  if (!ok) ++fails;
}
// a mesh of n cells, meshDensity 1 except cell c (0: none) set to 0.5
Mesh mesh(int n, int c) {
  Mesh m;
  m.nCells = n;
  m.meshDensity = FArray<real>({n + 1}, real(1.0));
  if (c > 0) m.meshDensity(c) = real(0.5);
  return m;
}
}  // namespace

int main() {
  constexpr bool single = libm::kLanes == 4;
  expect(!mesh_scaling_tail_unverified(mesh(30210, 0)), "meshDensity 1: verified (pow = 1)");
  expect(!mesh_scaling_tail_unverified(mesh(30210, 30210)), "30210 cells (RGV48), the last cell's density 0.5");
  expect(!mesh_scaling_tail_unverified(mesh(30210, 1)), "30210 cells, the first cell's density 0.5");
  expect(!mesh_scaling_tail_unverified(mesh(3621, 1)), "3621 cells, a lane cell's density 0.5");
  // nCells % 4 = 1: double, the odd last cell; single, the first tail cell (verified)
  expect(mesh_scaling_tail_unverified(mesh(3621, 3621)) == !single, "3621 cells, the last cell's density 0.5");
  // nCells % 4 = 3: the third tail cell in single, the odd last cell in double
  expect(mesh_scaling_tail_unverified(mesh(3623, 3623)), "3623 cells, the last cell's density 0.5");
  expect(mesh_scaling_tail_unverified(mesh(3623, 3622)) == false, "3623 cells, the next-to-last cell's density 0.5");
  expect(!mesh_scaling_tail_unverified(mesh(3623, 3621)), "3623 cells, the first tail cell's density 0.5");
  // fewer cells than lanes: the loop's scalar copy in single (every cell); in double the odd last cell
  expect(mesh_scaling_tail_unverified(mesh(3, 1)) == single, "3 cells, the first cell's density 0.5");
  expect(mesh_scaling_tail_unverified(mesh(3, 3)), "3 cells, the last cell's density 0.5");
  expect(mesh_scaling_tail_unverified(mesh(2, 1)) == single, "2 cells, the first cell's density 0.5");
  Mesh none;
  none.nCells = 4;
  bool threw = false;
  try {
    (void)mesh_scaling_tail_unverified(none);
  } catch (const Error& e) {
    threw = std::string(e.what()).find("meshDensity was not read") != std::string::npos;
  }
  expect(threw, "no meshDensity: an error");
  std::printf("%s\n", fails ? "FAIL" : "PASS");
  return fails ? 1 : 0;
}
