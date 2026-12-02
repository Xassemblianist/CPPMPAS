// SPDX-License-Identifier: GPL-3.0-or-later
// Unit test of the ports in src/core/decomp.cpp on a hand-made 3-cell strip with known answers.
//
//   cell 1 | cell 2 | cell 3      edgesOnCell (global IDs): 1: (4, 1, 2)  2: (2, 5, 3)  3: (3, 6, 7)
//
// first-seen edge order: 4 1 2 5 3 6 7 (mpas_block_decomp.F:662-676). With owned cells {2}, the owned edges keep
// their order at the front and the others go to the end backwards (mpas_block_decomp.F:596-609).
#include <sys/mman.h>
#include <sys/resource.h>

#include <climits>
#include <cstdio>
#include <new>
#include <string>
#include <vector>

#include "core/decomp.hpp"
#include "core/error.hpp"
#include "core/halo.hpp"
#include "core/mesh.hpp"
#include "core_atmosphere/atm_dycore.hpp"

using namespace cppmpas;

static int fails = 0;
static void expect(bool ok, const char* what) {
  if (!ok) {
    std::printf("FAIL %s\n", what);
    ++fails;
  }
}
template <class F> static bool throws_with(F f, const std::string& text) {
  try {
    f();
  } catch (const Error& e) {
    return std::string(e.what()).find(text) != std::string::npos;
  }
  return false;
}
// n ints of address space, untouched pages not backed by memory (a 2^31-element array costs a few pages here)
static int* sparse_ints(std::size_t n) {
  void* p = mmap(nullptr, n * sizeof(int), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
  return p == MAP_FAILED ? nullptr : static_cast<int*>(p);
}

int main() {
  const int maxEdges = 3, nCells = 3;
  const std::vector<int> nEdgesOnCell = {3, 3, 3};
  const std::vector<int> edgesOnCell = {4, 1, 2, 2, 5, 3, 3, 6, 7};
  std::vector<int> list = block_decomp_all_edges_in_block(maxEdges, nCells, nEdgesOnCell.data(), edgesOnCell.data());
  expect(list == std::vector<int>({4, 1, 2, 5, 3, 6, 7}), "first-seen edge order");

  // cellsOnEdge (2, nEdges) for the edges of list, in list order: edge 4:(1,0) 1:(1,0) 2:(1,2) 5:(2,0) 3:(2,3)
  // 6:(3,0) 7:(3,0)
  const std::vector<int> cellsOnEdge = {1, 0, 1, 0, 1, 2, 2, 0, 2, 3, 3, 0, 3, 0};
  std::vector<int> one_rank = list;
  const std::vector<int> all = block_decomp_one_block_cell_list(3);
  expect(all == std::vector<int>({1, 2, 3}), "one-block cell list");
  int ghost = block_decomp_partitioned_edge_list(3, all.data(), 2, 7, cellsOnEdge.data(), one_rank.data());
  expect(ghost == 8 && one_rank == list, "one rank: every edge owned, order kept");
  const std::vector<int> owned = {2};
  std::vector<int> part = list;
  ghost = block_decomp_partitioned_edge_list(1, owned.data(), 2, 7, cellsOnEdge.data(), part.data());
  // owned (first nonzero cell == 2): 5, 3; ghosts from the end: 4 -> slot 7, 1 -> 6, 2 -> 5, 6 -> 4, 7 -> 3
  expect(ghost == 3 && part == std::vector<int>({5, 3, 7, 6, 2, 1, 4}), "partitioned edge list with ghosts");

  // postread_reindex: global IDs -> local indices, absent (0, 99) -> n+1, garbage column untouched
  FArray<int> idx({8}, 0);
  for (int i = 1; i <= 7; ++i) idx(i) = list[i - 1];
  FArray<int> conn({3, 4}, -5);  // (maxEdges, nCells+1)
  const int vals[9] = {4, 1, 2, 2, 5, 3, 0, 99, 7};
  for (int k = 0; k < 9; ++k) conn(k % 3 + 1, k / 3 + 1) = vals[k];
  postread_reindex(conn, 3, 3, idx, 7);
  const int want[9] = {1, 2, 3, 3, 4, 5, 8, 8, 7};
  bool ok = true;
  for (int k = 0; k < 9; ++k) ok &= conn(k % 3 + 1, k / 3 + 1) == want[k];
  ok &= conn(1, 4) == -5 && conn(2, 4) == -5 && conn(3, 4) == -5;
  expect(ok, "postread_reindex");

  // only slots 1..nEdgesOnCell are walked (mpas_block_decomp.F:649, 664): cell 2 has 2 edges and junk in slot 3
  const std::vector<int> nEdgesShort = {3, 2};
  const std::vector<int> edgesJunk = {4, 1, 2, 2, 5, 99};
  expect(block_decomp_all_edges_in_block(3, 2, nEdgesShort.data(), edgesJunk.data()) == std::vector<int>({4, 1, 2, 5}),
         "unused slots are not walked");

  std::vector<std::pair<int, int>> sorted = {{2, 3}, {5, 1}, {9, 2}};
  expect(mpas_binary_search(sorted, 3, 5) == 2 && mpas_binary_search(sorted, 3, 4) == 4, "mpas_binary_search");
  expect(mpas_binary_search(sorted, 3, 2) == 1 && mpas_binary_search(sorted, 3, 9) == 3, "binary search: first, last");
  expect(mpas_binary_search(sorted, 3, 1) == 4 && mpas_binary_search(sorted, 3, 10) == 4, "binary search: below, above");
  const std::vector<std::pair<int, int>> one = {{5, 1}}, none;
  expect(mpas_binary_search(one, 1, 5) == 1 && mpas_binary_search(one, 1, 4) == 2 && mpas_binary_search(none, 0, 4) == 1,
         "binary search: n = 1 and n = 0");

  // offsets past 2^31 elements (maxEdges * nCells > INT_MAX): gfortran indexes edgesOnCell(j, i) in 64 bits
  {
    const int big = 1 << 30;  // maxEdges (or maxCells) = 2^30: element (1, 3) is at offset 2^31
    const std::size_t n = (std::size_t(1) << 31) + 1;
    int* a = sparse_ints(n);
    expect(a != nullptr, "mmap of 2^31 ints");
    if (a) {
      a[std::size_t(1) << 31] = 42;
      const std::vector<int> nE = {0, 0, 1};
      expect(block_decomp_all_edges_in_block(big, 3, nE.data(), a) == std::vector<int>({42}),
             "edgesOnCell(1, 3) at offset 2^31");
      a[0] = 1;  // cellsOnEdge (maxCells = 2^30, 3 edges): the first cell of every edge is cell 1
      a[std::size_t(1) << 30] = 1;
      a[std::size_t(1) << 31] = 1;
      std::vector<int> ids = {7, 8, 9};
      const std::vector<int> cells = {1};
      expect(block_decomp_partitioned_edge_list(1, cells.data(), big, 3, a, ids.data()) == 4 &&
                 ids == std::vector<int>({7, 8, 9}),
             "cellsOnEdge(1, 3) at offset 2^31");
      munmap(a, n * sizeof(int));
    }
  }

  // arguments the public routines refuse
  expect(throws_with([] { (void)block_decomp_one_block_cell_list(-1); }, "nCellsGlobal < 0"), "cell list of -1 cells");
  {
    const std::vector<int> nE = {3, 4};
    expect(throws_with([&] { (void)block_decomp_all_edges_in_block(3, 2, nE.data(), edgesOnCell.data()); },
                       "nEdgesOnCell(2) outside 0..maxEdges"),
           "nEdgesOnCell > maxEdges");
    const std::vector<int> nN = {3, -1};
    expect(throws_with([&] { (void)block_decomp_all_edges_in_block(3, 2, nN.data(), edgesOnCell.data()); },
                       "nEdgesOnCell(2) outside 0..maxEdges"),
           "nEdgesOnCell < 0");
    std::vector<int> l2 = list;
    expect(throws_with([&] { (void)block_decomp_partitioned_edge_list(3, all.data(), 2, -1, cellsOnEdge.data(), l2.data()); },
                       "negative dimension"),
           "partitioned edge list of -1 edges");
  }
  // a count of INT_MAX (a loop i <= n would overflow): refused before any allocation or read. The address space is
  // limited to 1 GiB meanwhile, so a missing check fails (std::bad_alloc or a crash) instead of filling 8 GiB
  {
    rlimit old{};
    getrlimit(RLIMIT_AS, &old);
    rlimit small = old;
    small.rlim_cur = rlim_t(1) << 30;
    setrlimit(RLIMIT_AS, &small);
    const std::vector<int> one = {1};
    std::vector<int> ids = {1};
    const bool a = throws_with([] { (void)block_decomp_one_block_cell_list(INT_MAX); }, "nCellsGlobal = INT_MAX");
    const bool b = throws_with([&] { (void)block_decomp_all_edges_in_block(3, INT_MAX, one.data(), one.data()); },
                               "dimension INT_MAX");
    const bool c = throws_with([&] { (void)block_decomp_all_edges_in_block(INT_MAX, 1, one.data(), one.data()); },
                               "dimension INT_MAX");
    const bool d = throws_with(
        [&] { (void)block_decomp_partitioned_edge_list(1, one.data(), 2, INT_MAX, one.data(), ids.data()); },
        "dimension INT_MAX");
    const bool e = throws_with(
        [&] { (void)block_decomp_partitioned_edge_list(INT_MAX, one.data(), 2, 1, one.data(), ids.data()); },
        "dimension INT_MAX");
    const bool f = throws_with(
        [&] { (void)block_decomp_partitioned_edge_list(1, one.data(), INT_MAX, 1, one.data(), ids.data()); },
        "dimension INT_MAX");
    setrlimit(RLIMIT_AS, &old);
    expect(a, "cell list of INT_MAX cells");
    expect(b && c, "all edges in block: nCells / maxEdges = INT_MAX");
    expect(d && e && f, "partitioned edge list: nEdges / nCells / maxCells = INT_MAX");
  }
  expect(throws_with([&] { (void)mpas_binary_search(sorted, 4, 5); }, "n2 outside 0..size"), "binary search past the list");
  expect(throws_with([&] { (void)mpas_binary_search(sorted, -1, 5); }, "n2 outside 0..size"), "binary search, n2 < 0");
  {
    FArray<int> c2({3, 4}, 0);
    expect(throws_with([&] { postread_reindex(c2, 3, 3, idx, 9); }, "dimension outside its array"),
           "postread_reindex: indexSpaceDim past indexToID");
    expect(throws_with([&] { postread_reindex(c2, 4, 3, idx, 7); }, "dimension outside its array"),
           "postread_reindex: innerDim past the field");
    expect(throws_with([&] { postread_reindex(c2, 3, 5, idx, 7); }, "dimension outside its array"),
           "postread_reindex: outerDim past the field");
    FArray<int> none;
    expect(throws_with([&] { postread_reindex(none, 1, 1, idx, 7); }, "dimension outside its array"),
           "postread_reindex: unallocated field");
    expect(throws_with([&] { postread_reindex(c2, 3, 3, none, 1); }, "dimension outside its array"),
           "postread_reindex: unallocated indexToID");
  }

  // FArray: an element count that overflows size_t, a negative dimension index
  expect(throws_with([] { FArray<char> x({1 << 30, 1 << 30, 1 << 30, 1 << 30}); }, "number of elements overflows"),
         "FArray: 2^120 elements");
  {
    FArray<int> x({2, 3});
    expect(throws_with([&] { (void)x.extent(-1); }, "negative dimension index"), "FArray::extent(-1)");
  }
  // 2^62 doubles: the element count fits size_t, the bytes do not (more than vector::max_size())
  {
    FArray<double> x;
    expect(throws_with([&] { x.allocate({1 << 30, 1 << 30, 4}); }, "number of elements overflows") && !x.allocated(),
           "FArray: 2^62 doubles");
  }
  // 2^59 doubles (4 EiB) fit max_size() but not the address space: std::bad_alloc, and the array keeps its old
  // extents and data
  {
    FArray<double> x({2, 3}, 1.5);
    bool bad_alloc = false;
    try {
      x.allocate({1 << 29, 1 << 30});
    } catch (const std::bad_alloc&) {
      bad_alloc = true;
    }
    expect(bad_alloc && x.rank() == 2 && x.extent(0) == 2 && x.extent(1) == 3 && x.size() == 6 && x(2, 3) == 1.5,
           "FArray: a failed allocation keeps the old array");
  }

  // Several ranks (core/decomp.hpp block_elements, core/halo.hpp make_halo_plan) on a ring of 6 cells, two blocks:
  //   cells 1..6, cell i between edges e(i-1) and e(i), edge e(i) between cells i and i+1 (e6: 6 and 1), cellsOnEdge
  //   (first cell first) except e3 = (4, 3); vertex v(i) on the same side as e(i), cellsOnVertex (0, i, i+1).
  // Block 0 = cells 1-3, block 1 = cells 4-6. Expected (mpas_block_creator.F, worked by hand):
  //   rank 0: cells 1 2 3 | 4 6 | 5 (halo layers sorted), edges 1 2 | 3 6 (ghosts from the end: e3 after e6 in
  //   first-seen order 1 6 2 3, so reversed) | 4 5 | -, vertices 1 2 3 | 6 | 4 5 | -;
  //   rank 1: cells 4 5 6 | 1 3 | 2, edges 4 3 5 6 (all owned: e3's first cell is 4) | - | 1 2 | -, vertices 4 5 6 | 3 |
  //   1 2 | -.
  {
    const int maxE = 2, vdeg = 3;
    const std::vector<int> nE = {2, 2, 2, 2, 2, 2};
    const std::vector<int> cOnC = {2, 6, 3, 1, 4, 2, 5, 3, 6, 4, 1, 5};
    const std::vector<int> eOnC = {1, 6, 2, 1, 3, 2, 4, 3, 5, 4, 6, 5};
    const std::vector<int> vOnC = {6, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6};
    const std::vector<int> cOnE = {1, 2, 2, 3, 4, 3, 4, 5, 5, 6, 6, 1};
    const std::vector<int> cOnV = {0, 1, 2, 0, 2, 3, 0, 3, 4, 0, 4, 5, 0, 5, 6, 0, 6, 1};
    const char* part = "/tmp/cppmpas_test_decomp_part.2";
    if (std::FILE* pf = std::fopen(part, "w")) {
      std::fputs("0\n0\n0\n1\n1\n1\n", pf);
      std::fclose(pf);
    }
    const std::vector<int> blk = read_block_decomp_file(part, 6, 2);
    expect(blk == std::vector<int>({0, 0, 0, 1, 1, 1}), "partition file read");
    const BlockElements b0 = block_elements(blk, 0, 2, maxE, vdeg, nE, cOnC, eOnC, vOnC, cOnE, cOnV);
    const BlockElements b1 = block_elements(blk, 1, 2, maxE, vdeg, nE, cOnC, eOnC, vOnC, cOnE, cOnV);
    expect(b0.cells == std::vector<int>({1, 2, 3, 4, 6, 5}) && b0.nCellsArray == std::vector<int>({3, 5, 6}),
           "rank 0 cells: owned ascending, each halo layer sorted");
    expect(b0.edges == std::vector<int>({1, 2, 3, 6, 4, 5}) && b0.nEdgesArray == std::vector<int>({2, 4, 6, 6}),
           "rank 0 edges: owned, first halo reversed, second halo first seen");
    expect(b0.vertices == std::vector<int>({1, 2, 3, 6, 4, 5}) && b0.nVerticesArray == std::vector<int>({3, 4, 6, 6}),
           "rank 0 vertices");
    expect(b1.cells == std::vector<int>({4, 5, 6, 1, 3, 2}) && b1.nCellsArray == std::vector<int>({3, 5, 6}),
           "rank 1 cells");
    expect(b1.edges == std::vector<int>({4, 3, 5, 6, 1, 2}) && b1.nEdgesArray == std::vector<int>({4, 4, 6, 6}),
           "rank 1 edges: owned by the first nonzero cellsOnEdge");
    expect(b1.vertices == std::vector<int>({4, 5, 6, 3, 1, 2}) && b1.nVerticesArray == std::vector<int>({3, 4, 6, 6}),
           "rank 1 vertices");
    const HaloPlan h0 = make_halo_plan({b0, b1}, 0);
    const auto C = static_cast<int>(Element::Cell), E = static_cast<int>(Element::Edge);
    using L = std::vector<int>;
    expect(h0.recv[C][0][1] == L({4, 5}) && h0.recv[C][1][1] == L({6}) && h0.send[C][0][1] == L({1, 3}) &&
               h0.send[C][1][1] == L({2}) && h0.recv[C][0][0].empty(),
           "rank 0 cell exchange lists");
    expect(h0.recv[E][0][1] == L({3, 4}) && h0.recv[E][1][1] == L({5, 6}) && h0.recv[E][2][1].empty() &&
               h0.send[E][0][1].empty() && h0.send[E][1][1] == L({1, 2}) && h0.send[E][2][1].empty(),
           "rank 0 edge exchange lists");
    const HaloPlan h1 = make_halo_plan({b0, b1}, 1);
    // rank 1 receives cells 1, 3 (layer 1) and 2 (layer 2) from rank 0, in its local order; rank 0 sends them so
    expect(h1.recv[C][0][0] == L({4, 5}) && h1.recv[C][1][0] == L({6}) && h1.send[C][0][0] == L({1, 3}) &&
               h1.send[C][1][0] == L({2}),
           "rank 1 cell exchange lists");
    expect(h1.recv[E][1][0] == L({5, 6}) && h1.send[E][0][0] == L({2, 4}) && h1.send[E][1][0] == L({1, 3}),
           "rank 1 edge exchange lists");
    // the same lists where the pack / unpack kernels read them: each layer's lists peer after peer, and where each
    // peer's part starts (core/halo.hpp send_all / send_start)
    using S = std::vector<std::size_t>;
    auto flat = [](const auto& v) { return L(v.begin(), v.end()); };
    expect(flat(h0.send_all[C][0]) == L({1, 3}) && h0.send_start[C][0] == S({0, 0, 2}) &&
               flat(h0.recv_all[C][1]) == L({6}) && h0.recv_start[C][1] == S({0, 0, 1}) &&
               flat(h1.send_all[E][1]) == L({1, 3}) && h1.send_start[E][1] == S({0, 2, 2}) &&
               flat(h1.recv_all[E][1]) == L({5, 6}) && h1.recv_start[E][1] == S({0, 2, 2}) &&
               h1.send_all[E][2].empty() && h1.send_start[E][2] == S({0, 0, 0}),
           "flattened exchange lists");
    // the partition file's checks
    auto write_part = [&](const char* text) {
      if (std::FILE* pf = std::fopen(part, "w")) {
        std::fputs(text, pf);
        std::fclose(pf);
      }
    };
    write_part("0\n0\n1\n");
    expect(throws_with([&] { (void)read_block_decomp_file(part, 6, 2); }, "contains less than 6 cells"), "partition: too few");
    write_part("0\n0\n0\n1\n1\n1\n1\n");
    expect(throws_with([&] { (void)read_block_decomp_file(part, 6, 2); }, "contains more than 6 cells"), "partition: too many");
    write_part("0\n0\n0\n1\n1\n2\n");
    expect(throws_with([&] { (void)read_block_decomp_file(part, 6, 2); }, "block ID 2 of cell 6 outside 0..1"),
           "partition: block ID past the ranks");
    write_part("0\n0\n0\n0\n0\n0\n");
    expect(throws_with([&] { (void)read_block_decomp_file(part, 6, 2); }, "block 1 has no cell"), "partition: empty block");
    std::remove(part);
  }

  {  // a block that owns no edge or no vertex: nEdgesSolve() / nVerticesSolve() are 0 as MPAS's (no one-rank sentinel)
    Mesh m;
    m.nCells = 4;
    m.nEdges = 9;
    m.nVertices = 6;
    expect(m.nCellsSolve() == 4 && m.nEdgesSolve() == 9 && m.nVerticesSolve() == 6, "one rank: every element owned");
    m.nCellsOwned = 1;
    m.nEdgesOwned = 0;
    m.nVerticesOwned = 0;
    expect(m.nCellsSolve() == 1 && m.nEdgesSolve() == 0 && m.nVerticesSolve() == 0,
           "a block owning no edge and no vertex: nEdgesSolve() = nVerticesSolve() = 0");
    // a variable-resolution mesh: accepted on one rank (the dycore's own checks), refused on a block of several ranks
    m.meshDensity.allocate({m.nCells + 1}, 1.0);
    m.nCellsOwned = -1;
    bool ok = true;
    try {
      check_mesh_density_on_ranks(m);
      m.nCellsOwned = 1;
      check_mesh_density_on_ranks(m);  // meshDensity = 1 everywhere
    } catch (const Error&) {
      ok = false;
    }
    expect(ok, "check_mesh_density_on_ranks accepts a uniform mesh on several ranks and any mesh on one rank");
    m.meshDensity(3) = 2.0;  // a halo cell of the block
    expect(throws_with([&] { check_mesh_density_on_ranks(m); }, "a variable-resolution mesh (meshDensity other than 1) on several ranks"),
           "check_mesh_density_on_ranks refuses a variable-resolution mesh on several ranks");
    m.nCellsOwned = -1;
    ok = true;
    try {
      check_mesh_density_on_ranks(m);
    } catch (const Error&) {
      ok = false;
    }
    expect(ok, "check_mesh_density_on_ranks leaves a variable-resolution mesh on one rank to the dycore's checks");
  }

  if (fails == 0) std::printf("OK decomp unit test\n");
  return fails ? 1 : 0;
}
