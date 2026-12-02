// SPDX-License-Identifier: GPL-3.0-or-later
#include "core/halo.hpp"

#include <algorithm>
#include <string>

#include "core/backend.hpp"
#include "core/error.hpp"
#include "core/par.hpp"

namespace cppmpas {

namespace {
const std::vector<int>& list_of(const BlockElements& b, int e) {
  return e == 0 ? b.cells : e == 1 ? b.edges : b.vertices;
}
const std::vector<int>& array_of(const BlockElements& b, int e) {
  return e == 0 ? b.nCellsArray : e == 1 ? b.nEdgesArray : b.nVerticesArray;
}
}  // namespace

HaloPlan make_halo_plan(const std::vector<BlockElements>& blocks, int rank) {
  const int nprocs = static_cast<int>(blocks.size());
  if (rank < 0 || rank >= nprocs) throw Error("make_halo_plan: rank outside the blocks");
  HaloPlan plan;
  plan.nprocs = nprocs;
  plan.rank = rank;
  for (int e = 0; e < 3; ++e) {
    // the owner of every global ID and its index in the owner's block
    int maxID = 0;
    for (const auto& b : blocks)
      for (int g : list_of(b, e)) maxID = std::max(maxID, g);
    std::vector<int> owner(maxID + 1, -1), ownedLocal(maxID + 1, 0);
    for (int p = 0; p < nprocs; ++p) {
      const auto& l = list_of(blocks[p], e);
      const int nOwned = array_of(blocks[p], e)[0];
      for (int i = 1; i <= nOwned; ++i) {
        const int g = l[i - 1];
        if (owner[g] != -1) throw Error("make_halo_plan: element " + std::to_string(g) + " owned by two blocks");
        owner[g] = p;
        ownedLocal[g] = i;
      }
    }
    const auto& mine = blocks[rank];
    const auto& na = array_of(mine, e);
    plan.nArray[e] = na;
    const int nLayers = static_cast<int>(na.size()) - 1;
    plan.send[e].assign(nLayers, std::vector<std::vector<int>>(nprocs));
    plan.recv[e].assign(nLayers, std::vector<std::vector<int>>(nprocs));
    for (int L = 1; L <= nLayers; ++L) {
      // received: this rank's layer-L elements, in local order, from their owners
      const auto& l = list_of(mine, e);
      for (int i = na[L - 1] + 1; i <= na[L]; ++i) {
        const int g = l[i - 1];
        if (owner[g] < 0 || owner[g] == rank)
          throw Error("make_halo_plan: halo element " + std::to_string(g) + " has no other owner");
        plan.recv[e][L - 1][owner[g]].push_back(i);
      }
      // sent: every other rank's layer-L elements this rank owns, in that rank's local order
      for (int q = 0; q < nprocs; ++q) {
        if (q == rank) continue;
        const auto& lq = list_of(blocks[q], e);
        const auto& nq = array_of(blocks[q], e);
        for (int i = nq[L - 1] + 1; i <= nq[L]; ++i)
          if (owner[lq[i - 1]] == rank) plan.send[e][L - 1][q].push_back(ownedLocal[lq[i - 1]]);
      }
    }
  }
  return plan;
}

void halo_exchange(const Mesh& m, FArray<real>& a, Element e, std::initializer_list<int> layers) {
  if (!m.halo) return;  // one rank: every halo exchange is a no-op
  const HaloPlan& plan = *m.halo;
  const int ie = static_cast<int>(e);
  const int n = e == Element::Cell ? m.nCells : e == Element::Edge ? m.nEdges : m.nVertices;
  if (!a.allocated() || a.rank() < 1 || a.extent(a.rank() - 1) != n + 1)
    throw Error(std::string("halo_exchange: the field's last dimension is not ") + element_dim_name(e) + "+1");
  const std::size_t inner = a.size() / static_cast<std::size_t>(n + 1);
  int last = 0;
  for (int L : layers) {
    if (L < 1 || L > plan.layers(e) || L <= last)
      throw Error("halo_exchange: halo layers must be increasing in 1.." + std::to_string(plan.layers(e)));
    last = L;
  }
#if defined(CPPMPAS_USE_CUDA)
  // MPI with CUDA is not ported (the CUDA build runs on one rank, without a halo plan); the host reads the array here
  gpu::synchronize("halo_exchange");
#endif
  std::vector<std::vector<double>> send(plan.nprocs), recv(plan.nprocs);
  for (int p = 0; p < plan.nprocs; ++p) {
    std::size_t ns = 0, nr = 0;
    for (int L : layers) {
      ns += plan.send[ie][L - 1][p].size();
      nr += plan.recv[ie][L - 1][p].size();
    }
    send[p].reserve(ns * inner);
    recv[p].assign(nr * inner, 0.0);
    for (int L : layers)
      for (int i : plan.send[ie][L - 1][p]) {
        const real* src = a.data() + static_cast<std::size_t>(i - 1) * inner;
        send[p].insert(send[p].end(), src, src + inner);
      }
  }
  par::comm().exchange(send, recv);
  for (int p = 0; p < plan.nprocs; ++p) {
    std::size_t k = 0;
    for (int L : layers)
      for (int i : plan.recv[ie][L - 1][p]) {
        real* dst = a.data() + static_cast<std::size_t>(i - 1) * inner;
        for (std::size_t r = 0; r < inner; ++r) dst[r] = recv[p][k++];
      }
  }
}

}  // namespace cppmpas
