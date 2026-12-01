// SPDX-License-Identifier: GPL-3.0-or-later
#include "core/decomp.hpp"

#include <algorithm>
#include <climits>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_set>

namespace cppmpas {

// Arguments are checked (negative counts, a count beyond its dimension, a search past the list, a count of INT_MAX,
// where a C++ loop `i <= n` overflows): these routines are public, MPAS's take them as valid. Offsets into the
// (maxEdges, nCells) and (maxCells, nEdges) arrays are computed in 64 bits, as gfortran computes the offset of a 2-D
// array element: maxEdges * nCells may exceed 2^31.
namespace {
std::size_t at2(int j, int i, int dim1) {
  return static_cast<std::size_t>(j - 1) + static_cast<std::size_t>(dim1) * static_cast<std::size_t>(i - 1);
}
}  // namespace

std::vector<int> block_decomp_one_block_cell_list(int nCellsGlobal) {
  // mpas_block_decomp.F:304-315
  if (nCellsGlobal < 0) throw Error("block_decomp_one_block_cell_list: nCellsGlobal < 0");
  if (nCellsGlobal == INT_MAX) throw Error("block_decomp_one_block_cell_list: nCellsGlobal = INT_MAX");
  std::vector<int> local_cell_list(nCellsGlobal);
  for (int i = 1; i <= nCellsGlobal; ++i) local_cell_list[i - 1] = i;
  return local_cell_list;
}

std::vector<int> block_decomp_all_edges_in_block(int maxEdges, int nCells, const int* nEdgesOnCell,
                                                 const int* edgesOnCell) {
  // mpas_block_decomp.F:647-655: count the distinct IDs (the hash only answers membership)
  if (maxEdges < 0 || nCells < 0) throw Error("block_decomp_all_edges_in_block: negative dimension");
  if (maxEdges == INT_MAX || nCells == INT_MAX) throw Error("block_decomp_all_edges_in_block: dimension INT_MAX");
  for (int i = 1; i <= nCells; ++i)
    if (nEdgesOnCell[i - 1] < 0 || nEdgesOnCell[i - 1] > maxEdges)
      throw Error("block_decomp_all_edges_in_block: nEdgesOnCell(" + std::to_string(i) + ") outside 0..maxEdges");
  std::unordered_set<int> h;
  for (int i = 1; i <= nCells; ++i)
    for (int j = 1; j <= nEdgesOnCell[i - 1]; ++j) h.insert(edgesOnCell[at2(j, i, maxEdges)]);
  const int nEdges = static_cast<int>(h.size());
  std::vector<int> edgeList(nEdges);
  h.clear();
  // mpas_block_decomp.F:662-676: first-seen order
  int k = 0;
  for (int i = 1; i <= nCells; ++i) {
    for (int j = 1; j <= nEdgesOnCell[i - 1]; ++j) {
      const int e = edgesOnCell[at2(j, i, maxEdges)];
      if (!h.count(e)) {
        k = k + 1;
        if (k > nEdges) throw Error("block_decomp_all_edges_in_block: Trying to add more edges than expected.");
        edgeList[k - 1] = e;
        h.insert(e);
      }
    }
  }
  if (k < nEdges) throw Error("block_decomp_all_edges_in_block: Listed fewer edges than expected.");
  return edgeList;
}

int block_decomp_partitioned_edge_list(int nCells, const int* cellIDList, int maxCells, int nEdges,
                                       const int* cellsOnEdge, int* edgeIDList) {
  if (nCells < 0 || maxCells < 0 || nEdges < 0) throw Error("block_decomp_partitioned_edge_list: negative dimension");
  if (nCells == INT_MAX || maxCells == INT_MAX || nEdges == INT_MAX)
    throw Error("block_decomp_partitioned_edge_list: dimension INT_MAX");
  std::unordered_set<int> h;  // mpas_block_decomp.F:581-585
  for (int i = 1; i <= nCells; ++i) h.insert(cellIDList[i - 1]);
  int lastEdge = 0;
  int ghostEdgeStart = nEdges + 1;
  const std::vector<int> edgeIDListLocal(edgeIDList, edgeIDList + nEdges);  // :591
  for (int i = 1; i <= nEdges; ++i) {  // mpas_block_decomp.F:593-612
    int j = 1;
    for (; j <= maxCells; ++j)
      if (cellsOnEdge[at2(j, i, maxCells)] != 0) break;
    if (j > maxCells)
      throw Error("Error in block_decomp_partitioned_edge_list: edge/vertex is not adjacent to any valid cells");
    if (h.count(cellsOnEdge[at2(j, i, maxCells)])) {
      lastEdge = lastEdge + 1;
      edgeIDList[lastEdge - 1] = edgeIDListLocal[i - 1];
    } else {
      ghostEdgeStart = ghostEdgeStart - 1;
      edgeIDList[ghostEdgeStart - 1] = edgeIDListLocal[i - 1];
    }
    if (ghostEdgeStart <= lastEdge)
      throw Error("block_decomp_partitioned_edge_list: Somehow we have more edges than we thought we should.");
  }
  if (ghostEdgeStart != lastEdge + 1)
    throw Error("block_decomp_partitioned_edge_list: Somehow we didn't have enough edges to fill edgeIDList.");
  return ghostEdgeStart;
}

int mpas_binary_search(const std::vector<std::pair<int, int>>& sorted, int n2, int key) {
  // mpas_sort.F:430-446 with n1 = 1; sorted[k-1].first is array(1,k)
  if (n2 < 0 || static_cast<std::size_t>(n2) > sorted.size())
    throw Error("mpas_binary_search: n2 outside 0..size of the list");
  // (l + u) / 2 in 64 bits: the same k as MPAS's default-integer sum whenever that does not overflow
  const auto mid = [](int l, int u) { return static_cast<int>((static_cast<long long>(l) + u) / 2); };
  int result = n2 + 1;
  int l = 1, u = n2;
  int k = mid(l, u);
  while (u >= l) {
    if (sorted[k - 1].first == key) {
      result = k;
      break;
    } else if (sorted[k - 1].first < key) {
      l = k + 1;
      k = mid(l, u);
    } else {
      u = k - 1;
      k = mid(l, u);
    }
  }
  return result;
}

void postread_reindex(FArray<int>& field, int innerDim, int outerDim, const FArray<int>& indexToID,
                      int indexSpaceDim) {
  // mpas_stream_manager.F:5619-5624: sortedID(1,i) = indexToID(i), sortedID(2,i) = i, mpas_quicksort (IDs are unique,
  // so the sort order is fully determined)
  // an unallocated FArray has no elements (its extent() answers 1 for every dimension)
  const auto ext = [](const FArray<int>& a, int d) { return a.allocated() ? a.extent(d) : 0; };
  if (innerDim < 0 || outerDim < 0 || indexSpaceDim < 0 || indexSpaceDim > ext(indexToID, 0) ||
      innerDim > ext(field, 0) || outerDim > ext(field, 1))
    throw Error("postread_reindex: dimension outside its array");
  std::vector<std::pair<int, int>> sortedID(indexSpaceDim);
  for (int i = 1; i <= indexSpaceDim; ++i) sortedID[i - 1] = {indexToID(i), i};
  std::sort(sortedID.begin(), sortedID.end());
  for (int i = 1; i < indexSpaceDim; ++i)
    if (sortedID[i].first == sortedID[i - 1].first)
      throw Error("postread_reindex: duplicate global ID " + std::to_string(sortedID[i].first));
  // mpas_stream_manager.F:5627-5636
  for (int i = 1; i <= outerDim; ++i) {
    for (int j = 1; j <= innerDim; ++j) {
      const int k = mpas_binary_search(sortedID, indexSpaceDim, field(j, i));
      if (k <= indexSpaceDim) {
        field(j, i) = sortedID[k - 1].second;
      } else {
        field(j, i) = indexSpaceDim + 1;
      }
    }
  }
}

std::vector<int> read_block_decomp_file(const std::string& path, int nCellsGlobal, int nprocs) {
  if (nprocs < 2) throw Error("read_block_decomp_file: one rank reads no partition file (mpas_block_decomp.F:304)");
  std::ifstream in(path);
  if (!in) throw Error("Could not open block decomposition file for " + std::to_string(nprocs) + " blocks. Filename: " +
                       path + " (mpas_block_decomp.F:132-133)");
  // list-directed reads of one integer per record (mpas_block_decomp.F:167-175); a value is one whitespace-separated
  // integer per line here (the graph.info.part.N files): anything else is not handled
  std::vector<int> block(nCellsGlobal);
  std::string line;
  int i = 0;
  while (std::getline(in, line)) {
    std::istringstream ls(line);
    long long v = 0;
    std::string rest;
    if (!(ls >> v)) {
      if (line.find_first_not_of(" \t\r") == std::string::npos && i == nCellsGlobal) continue;
      throw Error("Decomposition file: " + path + ": line " + std::to_string(i + 1) + " is not an integer");
    }
    if (ls >> rest) throw Error("Decomposition file: " + path + ": line " + std::to_string(i + 1) + " holds more than one value");
    if (i >= nCellsGlobal)
      throw Error("Decomposition file: " + path + " contains more than " + std::to_string(nCellsGlobal) +
                  " cells (mpas_block_decomp.F:177-181)");
    if (v < 0 || v >= nprocs)
      throw Error("Decomposition file: " + path + ": block ID " + std::to_string(v) + " of cell " + std::to_string(i + 1) +
                  " outside 0.." + std::to_string(nprocs - 1) +
                  ": more blocks than ranks (config_number_of_blocks) is not ported");
    block[i++] = static_cast<int>(v);
  }
  if (i < nCellsGlobal)
    throw Error("Decomoposition file: " + path + " contains less than " + std::to_string(nCellsGlobal) +
                " cells (mpas_block_decomp.F:170-173)");
  std::vector<int> count(nprocs, 0);
  for (int b : block) ++count[b];
  for (int r = 0; r < nprocs; ++r)
    if (count[r] == 0)
      throw Error("Decomposition file: " + path + ": block " + std::to_string(r) +
                  " has no cell (MPAS's no_blocks branch, mpas_block_decomp.F:258-266, is not ported)");
  return block;
}

namespace {

// mpas_block_decomp_add_halo (mpas_block_decomp.F:698-770): the IDs adjacent to the vertices of the graph and not in
// it, in first-seen order (vertex by vertex, neighbour slot by slot; 0 skipped)
std::vector<int> add_halo(const std::vector<int>& vertexID, int maxEdges, const std::vector<int>& nEdgesOnCell,
                          const std::vector<int>& cellsOnCell) {
  std::unordered_set<int> h(vertexID.begin(), vertexID.end());
  if (h.size() != vertexID.size())
    throw Error("block_decomp_add_halo: There appear to be duplicates in vertexID list.");
  std::vector<int> halo;
  for (int g : vertexID) {
    for (int j = 1; j <= nEdgesOnCell[g - 1]; ++j) {
      const int c = cellsOnCell[at2(j, g, maxEdges)];
      if (c != 0 && !h.count(c)) {
        h.insert(c);
        halo.push_back(c);
      }
    }
  }
  return halo;
}

// the per-cell lists of the given cells (global IDs) as the block holds them: nEdgesOnCell(i) and the (maxEdges, i)
// column of a (maxEdges, nCells) array
void gather_cells(const std::vector<int>& cells, std::size_t n, int maxEdges, const std::vector<int>& nEdgesOnCell,
                  const std::vector<int>& xOnCell, std::vector<int>& nOn, std::vector<int>& on) {
  nOn.resize(n);
  on.resize(static_cast<std::size_t>(maxEdges) * n);
  for (std::size_t i = 0; i < n; ++i) {
    const int g = cells[i];
    nOn[i] = nEdgesOnCell[g - 1];
    for (int j = 1; j <= maxEdges; ++j) on[at2(j, static_cast<int>(i) + 1, maxEdges)] = xOnCell[at2(j, g, maxEdges)];
  }
}

}  // namespace

BlockElements block_elements(const std::vector<int>& block_of_cell, int block, int nHalos, int maxEdges,
                             int vertexDegree, const std::vector<int>& nEdgesOnCell,
                             const std::vector<int>& cellsOnCell, const std::vector<int>& edgesOnCell,
                             const std::vector<int>& verticesOnCell, const std::vector<int>& cellsOnEdge,
                             const std::vector<int>& cellsOnVertex) {
  if (nHalos < 1) throw Error("block_elements: nHalos < 1");
  const int nCellsGlobal = static_cast<int>(block_of_cell.size());
  BlockElements b;
  // mpas_block_decomp.F:144-235, mpas_block_creator.F:101-102: the owned cells, ascending
  for (int g = 1; g <= nCellsGlobal; ++g)
    if (block_of_cell[g - 1] == block) b.cells.push_back(g);
  const int nOwned = static_cast<int>(b.cells.size());
  if (nOwned == 0) throw Error("block_elements: block " + std::to_string(block) + " has no cell");

  // mpas_block_creator.F:269-456 for edges (edgesOnCell, cellsOnEdge) and vertices (verticesOnCell, cellsOnVertex)
  std::vector<int> nOn, on;
  auto owned_and_first_halo = [&](const std::vector<int>& xOnCell, const std::vector<int>& cellsOnX, int degree,
                                  std::vector<int>& list, std::vector<int>& nArray) {
    gather_cells(b.cells, nOwned, maxEdges, nEdgesOnCell, xOnCell, nOn, on);
    list = block_decomp_all_edges_in_block(maxEdges, nOwned, nOn.data(), on.data());
    const int n = static_cast<int>(list.size());
    std::vector<int> cellsOnLocal(static_cast<std::size_t>(degree) * n);
    for (int i = 1; i <= n; ++i)
      for (int j = 1; j <= degree; ++j) cellsOnLocal[at2(j, i, degree)] = cellsOnX[at2(j, list[i - 1], degree)];
    const int haloStart =
        block_decomp_partitioned_edge_list(nOwned, b.cells.data(), degree, n, cellsOnLocal.data(), list.data());
    nArray.assign(nHalos + 2, -1);  // mpas_block_creator.F:427-431
    nArray[0] = haloStart - 1;
    nArray[1] = n;
  };
  owned_and_first_halo(edgesOnCell, cellsOnEdge, 2, b.edges, b.nEdgesArray);
  owned_and_first_halo(verticesOnCell, cellsOnVertex, vertexDegree, b.vertices, b.nVerticesArray);

  // mpas_block_creator.F:473-720: nHalos layers of cells
  b.nCellsArray.assign(nHalos + 1, 0);
  b.nCellsArray[0] = nOwned;
  for (int iHalo = 1; iHalo <= nHalos; ++iHalo) {
    std::vector<int> halo = add_halo(b.cells, maxEdges, nEdgesOnCell, cellsOnCell);
    std::sort(halo.begin(), halo.end());  // :604 mpas_quicksort of distinct IDs
    b.cells.insert(b.cells.end(), halo.begin(), halo.end());
    b.nCellsArray[iHalo] = static_cast<int>(b.cells.size());
  }

  // mpas_block_creator.F:738-942: halo layers 2..nHalos+1 of edges and vertices
  auto further_halos = [&](const std::vector<int>& xOnCell, std::vector<int>& list, std::vector<int>& nArray) {
    std::unordered_set<int> seen(list.begin(), list.end());
    for (int iHalo = 3; iHalo <= nHalos + 2; ++iHalo) {
      const int nCellsInBlock = b.nCellsArray[iHalo - 2];  // nCellsSolve(iHalo-1)
      gather_cells(b.cells, nCellsInBlock, maxEdges, nEdgesOnCell, xOnCell, nOn, on);
      const std::vector<int> local = block_decomp_all_edges_in_block(maxEdges, nCellsInBlock, nOn.data(), on.data());
      const int haloSize = static_cast<int>(local.size()) - nArray[iHalo - 2];
      int added = 0;
      for (int e : local) {
        if (!seen.count(e)) {
          seen.insert(e);
          list.push_back(e);
          ++added;
        }
      }
      if (added != haloSize) throw Error("block_elements: the halo of the edges / vertices is not a superset");
      nArray[iHalo - 1] = static_cast<int>(local.size());
    }
  };
  further_halos(edgesOnCell, b.edges, b.nEdgesArray);
  further_halos(verticesOnCell, b.vertices, b.nVerticesArray);
  return b;
}

}  // namespace cppmpas
