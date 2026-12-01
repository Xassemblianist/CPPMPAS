// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS's local element numbering on one MPI rank with one block, ported routine by routine. All lists hold MPAS
// global IDs (1-based); arrays are Fortran order as in MPAS.
#include <string>
#include <vector>

#include "core/field.hpp"

namespace cppmpas {

// src/framework/mpas_block_decomp.F:303-315 (total_blocks == 1): local_cell_list(i) = i.
std::vector<int> block_decomp_one_block_cell_list(int nCellsGlobal);

// src/framework/mpas_block_decomp.F:633-685 mpas_block_decomp_all_edges_in_block: the edges (or, called with
// verticesOnCell, the vertices) of the block in first-seen order over do i=1,nCells; do j=1,nEdgesOnCell(i).
// edgesOnCell: Fortran (maxEdges, nCells) of global IDs.
std::vector<int> block_decomp_all_edges_in_block(int maxEdges, int nCells, const int* nEdgesOnCell,
                                                 const int* edgesOnCell);

// src/framework/mpas_block_decomp.F:565-620 mpas_block_decomp_partitioned_edge_list: owned edges (first nonzero
// cell of cellsOnEdge is an owned cell) keep their order at the front, ghost edges are placed from the end
// backwards. cellsOnEdge: Fortran (maxCells, nEdges) of global cell IDs, edge i of the current edgeIDList.
// Returns ghostEdgeStart (nEdges+1 when every edge is owned).
int block_decomp_partitioned_edge_list(int nCells, const int* cellIDList, int maxCells, int nEdges,
                                       const int* cellsOnEdge, int* edgeIDList);

// src/framework/mpas_sort.F:421-448 mpas_binary_search over sorted (id, index) pairs: the position of key, or
// n2+1 when absent (n1 = 1).
int mpas_binary_search(const std::vector<std::pair<int, int>>& sorted, int n2, int key);

// src/framework/mpas_stream_manager.F:5413-5645 (postread_reindex, loop 5619-5636): every entry (j=1..innerDim, i=1..outerDim) of a
// connectivity field read with global IDs becomes the local index of that ID in indexToID(1:indexSpaceDim), or
// indexSpaceDim+1 when the ID is not local (0 included). The garbage column outerDim+1 is not touched.
void postread_reindex(FArray<int>& field, int innerDim, int outerDim, const FArray<int>& indexToID,
                      int indexSpaceDim);

// src/framework/mpas_block_decomp.F:107-250 mpas_block_decomp_cells_for_proc with config_number_of_blocks = 0 and
// config_explicit_proc_decomp = .false. (MPAS's defaults: total_blocks = nProcs, one block per rank, block ID b on
// rank b, mpas_block_decomp.F:798-824): the 0-based block ID of every global cell, read list-directed from the
// partition file, one per cell (fewer or more values than nCellsGlobal: MPAS's MPAS_LOG_CRIT, :170-181). A block ID
// outside 0..nprocs-1, or a rank with no cell (MPAS's no_blocks branch, :258-266), is not ported: an error.
std::vector<int> read_block_decomp_file(const std::string& path, int nCellsGlobal, int nprocs);

// The elements of one block with its halos, as mpas_bootstrapping.F:236-283 builds them for nHalos halo layers of
// cells (config_num_halos = 2, Registry.xml:279) and nHalos+1 of edges and vertices. All lists are global IDs in
// MPAS's local order:
//  * cells (mpas_block_creator.F:55-119, 473-720): the owned cells ascending (mpas_quicksort, :102), then each halo
//    layer: the neighbours (cellsOnCell, 0 skipped) of every cell so far not yet listed, first seen
//    (mpas_block_decomp_add_halo, mpas_block_decomp.F:698-770), sorted ascending (:604);
//  * edges (vertices: verticesOnCell, cellsOnVertex; mpas_bootstrapping.F:261-266, 279-283): the edges of the owned
//    cells first seen (mpas_block_creator.F:269-456 -> mpas_block_decomp_all_edges_in_block), the owned ones (first
//    nonzero cellsOnEdge an owned cell) in that order, the others from the end backwards
//    (mpas_block_decomp_partitioned_edge_list); then halo layer k = 2..nHalos+1: the edges of cells
//    1..nCellsArray(k) first seen that are not yet listed (mpas_block_creator.F:738-942).
// n*Array(k): the number of elements of the owned set and the first k-1 halo layers (nCellsArray(1) = nCellsSolve,
// mpas_block_creator.F:1027-1033). Global arrays are Fortran order with global IDs: nEdgesOnCell(nCells),
// cellsOnCell / edgesOnCell / verticesOnCell (maxEdges, nCells), cellsOnEdge (2, nEdges), cellsOnVertex
// (vertexDegree, nVertices).
struct BlockElements {
  std::vector<int> cells, edges, vertices;
  std::vector<int> nCellsArray;                  // nHalos+1 entries
  std::vector<int> nEdgesArray, nVerticesArray;  // nHalos+2 entries
};
BlockElements block_elements(const std::vector<int>& block_of_cell, int block, int nHalos, int maxEdges,
                             int vertexDegree, const std::vector<int>& nEdgesOnCell,
                             const std::vector<int>& cellsOnCell, const std::vector<int>& edgesOnCell,
                             const std::vector<int>& verticesOnCell, const std::vector<int>& cellsOnEdge,
                             const std::vector<int>& cellsOnVertex);

}  // namespace cppmpas
