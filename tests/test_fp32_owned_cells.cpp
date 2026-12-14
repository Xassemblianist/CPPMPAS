// SPDX-License-Identifier: GPL-3.0-or-later
// fp32_suite_owned_cells_verified and fp32_kessler_mesh_verified (core_atmosphere/atm_dycore.hpp): the owned-cell tails
// (nCellsSolve % 4 of one rank) that the FP32 build accepts, by rank count and lateral boundaries, against the cells per
// rank of MPAS single's own runs: one rank x1.10242 / x1.40962 / x5.30210 (tail 2) and RGL's 3621 cells with the
// lateral boundaries (tail 1); 2 ranks 5121 + 5121 (tail 1); 4 ranks 2561, 2561, 2560, 2560 (tails 1, 0) and RGL's
// 906, 905, 905, 905 with the lateral boundaries (tails 2, 1); Kessler: SC's 28080 cells, 14040 and 7020 per rank,
// 40 levels. Every other combination is refused, also on a rank count other than 1, 2 and 4.
#include <cstdio>
#include <string>

#include "core_atmosphere/atm_dycore.hpp"

using namespace cppmpas;

namespace {
int fails = 0;
void expect(bool ok, const std::string& what) {
  std::printf("%s: %s\n", ok ? "ok" : "FAIL", what.c_str());
  if (!ok) ++fails;
}
}  // namespace

int main() {
  // the references' cells per rank: accepted
  expect(fp32_suite_owned_cells_verified(1, false, 10242), "1 rank, x1.10242 (tail 2)");
  expect(fp32_suite_owned_cells_verified(1, false, 40962), "1 rank, x1.40962 (tail 2)");
  expect(fp32_suite_owned_cells_verified(1, false, 30210), "1 rank, x5.30210 (tail 2)");
  expect(fp32_suite_owned_cells_verified(1, true, 3621), "1 rank, RGL's 3621 cells with the lateral boundaries (tail 1)");
  expect(fp32_suite_owned_cells_verified(2, false, 5121), "2 ranks, 5121 cells (tail 1)");
  expect(fp32_suite_owned_cells_verified(4, false, 2561), "4 ranks, 2561 cells (tail 1)");
  expect(fp32_suite_owned_cells_verified(4, false, 2560), "4 ranks, 2560 cells (tail 0)");
  expect(fp32_suite_owned_cells_verified(4, true, 906), "4 ranks with the lateral boundaries, 906 cells (tail 2)");
  expect(fp32_suite_owned_cells_verified(4, true, 905), "4 ranks with the lateral boundaries, 905 cells (tail 1)");
  // no reference: refused
  expect(!fp32_suite_owned_cells_verified(1, false, 3621), "1 rank, tail 1 without the lateral boundaries");
  expect(!fp32_suite_owned_cells_verified(1, true, 3622), "1 rank, tail 2 with the lateral boundaries");
  expect(!fp32_suite_owned_cells_verified(1, false, 1600), "1 rank, tail 0");
  expect(!fp32_suite_owned_cells_verified(1, false, 10243), "1 rank, tail 3");
  expect(!fp32_suite_owned_cells_verified(2, false, 5120), "2 ranks, tail 0");
  expect(!fp32_suite_owned_cells_verified(2, false, 5122), "2 ranks, tail 2");
  expect(!fp32_suite_owned_cells_verified(2, false, 5123), "2 ranks, tail 3");
  expect(!fp32_suite_owned_cells_verified(2, true, 5121), "2 ranks with the lateral boundaries");
  expect(!fp32_suite_owned_cells_verified(4, false, 2562), "4 ranks, tail 2");
  expect(!fp32_suite_owned_cells_verified(4, false, 2563), "4 ranks, tail 3");
  expect(!fp32_suite_owned_cells_verified(4, true, 904), "4 ranks with the lateral boundaries, tail 0");
  expect(!fp32_suite_owned_cells_verified(4, true, 907), "4 ranks with the lateral boundaries, tail 3");
  expect(!fp32_suite_owned_cells_verified(3, false, 3413), "3 ranks");
  expect(!fp32_suite_owned_cells_verified(8, false, 1281), "8 ranks");
  // fewer than 18 cells: the vectorised loops' other branches (ni_p's scalar loop below 18 cells, no lane below 4)
  expect(!fp32_suite_owned_cells_verified(1, false, 14), "1 rank, 14 cells (tail 2)");
  expect(!fp32_suite_owned_cells_verified(4, false, 17), "4 ranks, 17 cells (tail 1)");
  expect(fp32_suite_owned_cells_verified(4, false, 21), "4 ranks, 21 cells (tail 1)");
  // Kessler
  expect(fp32_kessler_mesh_verified(1, 28080, 40), "Kessler, 1 rank, 28080 cells, 40 levels");
  expect(fp32_kessler_mesh_verified(2, 14040, 40), "Kessler, 2 ranks, 14040 cells, 40 levels");
  expect(fp32_kessler_mesh_verified(4, 7020, 40), "Kessler, 4 ranks, 7020 cells, 40 levels");
  expect(!fp32_kessler_mesh_verified(2, 14041, 40), "Kessler, tail 1");
  expect(!fp32_kessler_mesh_verified(2, 14042, 40), "Kessler, tail 2");
  expect(!fp32_kessler_mesh_verified(2, 14039, 40), "Kessler, tail 3");
  expect(!fp32_kessler_mesh_verified(1, 28080, 39), "Kessler, 39 levels");
  expect(!fp32_kessler_mesh_verified(1, 28080, 44), "Kessler, 44 levels");
  expect(!fp32_kessler_mesh_verified(1, 0, 40), "Kessler, no cell");
  expect(!fp32_kessler_mesh_verified(3, 9360, 40), "Kessler, 3 ranks");
  std::printf("%s\n", fails ? "FAIL" : "PASS");
  return fails ? 1 : 0;
}
