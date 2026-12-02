// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The halo exchange of a multi-rank run (src/framework/mpas_halo.F:536-929 mpas_halo_exch_group_full_halo_exch, the
// default config_halo_exch_method = 'mpas_halo', Registry.xml:442; the exchange groups of
// src/core_atmosphere/mpas_atm_halos.F:180-306): every element of the requested halo layers of a field receives the
// value its owning rank holds; the other halo elements keep what this rank computed. Halo layer k of cells is
// nCellsArray(k)+1 .. nCellsArray(k+1) (k = 1..nHalos), of edges and vertices nEdgesArray(k)+1 .. nEdgesArray(k+1)
// (k = 1..nHalos+1), core/decomp.hpp block_elements. A value is copied, never computed, so the order of the
// elements in a message changes no bit; the layers exchanged do.
#include <array>
#include <initializer_list>
#include <vector>

#include "core/decomp.hpp"
#include "core/field.hpp"
#include "core/mesh.hpp"
#include "core/precision.hpp"

namespace cppmpas {

struct HaloPlan {
  int nprocs = 1, rank = 0;
  // per element kind (Element::Cell, Edge, Vertex), per halo layer (index layer-1), per peer rank: this rank's local
  // indices (1-based) received from that peer (recv) and sent to it (send, in the order the peer receives them)
  std::array<std::vector<std::vector<std::vector<int>>>, 3> send, recv;
  std::array<std::vector<int>, 3> nArray;  // nCellsArray / nEdgesArray / nVerticesArray of this rank
  int layers(Element e) const { return static_cast<int>(recv[static_cast<int>(e)].size()); }
};

// The exchange lists of every rank's block (blocks[r] = block_elements of rank r): an element of a halo layer of rank
// r is received from the rank that owns it (the block whose owned range holds it: the owner of its first nonzero
// cellsOnEdge / cellsOnVertex for edges and vertices, mpas_block_decomp.F:593-606), and the owner sends it.
HaloPlan make_halo_plan(const std::vector<BlockElements>& blocks, int rank);

// mpas_halo_exch_group_full_halo_exch for one field: a, whose last (Fortran) dimension is the element dimension
// e with the garbage element (n+1), gets the owners' values in the given halo layers. A no-op without a halo plan
// (one rank).
void halo_exchange(const Mesh& m, FArray<real>& a, Element e, std::initializer_list<int> layers);

}  // namespace cppmpas
