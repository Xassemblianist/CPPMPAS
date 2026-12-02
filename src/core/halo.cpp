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
    // the lists of each layer, peer after peer, where the kernels read them
    for (int w = 0; w < 2; ++w) {
      const auto& lists = w == 0 ? plan.send[e] : plan.recv[e];
      auto& all = w == 0 ? plan.send_all[e] : plan.recv_all[e];
      auto& start = w == 0 ? plan.send_start[e] : plan.recv_start[e];
      all.clear();
      start.assign(nLayers, std::vector<std::size_t>(nprocs + 1, 0));
      for (int L = 1; L <= nLayers; ++L) {
        std::vector<int> flat;
        for (int p = 0; p < nprocs; ++p) {
          start[L - 1][p] = flat.size();
          flat.insert(flat.end(), lists[L - 1][p].begin(), lists[L - 1][p].end());
        }
        start[L - 1][nprocs] = flat.size();
        all.emplace_back(flat.begin(), flat.end());
      }
    }
  }
  return plan;
}

namespace {
// the elements idx[0..n-1] (local, 1-based) of a field of inner values per element, one after another: buf[t] for
// t = j * inner + r is a(r, idx[j]) (pack), or the other way round (unpack); a copy, no arithmetic
void pack(const real* a, std::size_t inner, const int* idx, std::size_t n, real* buf) {
  parallel_for_n(n * inner, [=] CPPMPAS_LAMBDA(std::size_t t) {
    const std::size_t j = t / inner, r = t % inner;
    buf[t] = a[static_cast<std::size_t>(idx[j] - 1) * inner + r];
  });
}
void unpack(const real* buf, std::size_t inner, const int* idx, std::size_t n, real* a) {
  parallel_for_n(n * inner, [=] CPPMPAS_LAMBDA(std::size_t t) {
    const std::size_t j = t / inner, r = t % inner;
    a[static_cast<std::size_t>(idx[j] - 1) * inner + r] = buf[t];
  });
}
}  // namespace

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
  // the message to and from each peer: its elements of the given layers, layer after layer, inner values each
  std::vector<std::size_t> ns(plan.nprocs, 0), nr(plan.nprocs, 0);
  std::size_t ns_all = 0, nr_all = 0;
  for (int p = 0; p < plan.nprocs; ++p) {
    for (int L : layers) {
      ns[p] += plan.send[ie][L - 1][p].size() * inner;
      nr[p] += plan.recv[ie][L - 1][p].size() * inner;
    }
    ns_all += ns[p];
    nr_all += nr[p];
  }
  // pack: the sent elements into one buffer where the field lives (value-initialised, then written by the kernels)
  FStorage<real> sbuf(ns_all);
  {
    std::size_t pos = 0;
    for (int p = 0; p < plan.nprocs; ++p)
      for (int L : layers) {
        const auto& st = plan.send_start[ie][L - 1];
        const std::size_t cnt = st[p + 1] - st[p];
        if (cnt == 0) continue;
        pack(a.data(), inner, plan.send_all[ie][L - 1].data() + st[p], cnt, sbuf.data() + pos);
        pos += cnt * inner;
      }
  }
#if defined(CPPMPAS_USE_CUDA)
  // the host reads the pack kernels' buffer next: inside an AsyncRegion (atm_srk3, physics_driver) they may still be
  // queued (core/backend.hpp)
  gpu::synchronize("halo_exchange");
#endif
  std::vector<std::vector<double>> send(plan.nprocs), recv(plan.nprocs);
  {
    std::size_t pos = 0;
    for (int p = 0; p < plan.nprocs; ++p) {
      send[p].assign(sbuf.data() + pos, sbuf.data() + pos + ns[p]);
      recv[p].assign(nr[p], 0.0);
      pos += ns[p];
    }
  }
  par::comm().exchange(send, recv);
  // unpack: the received values, written by the host into a buffer the kernels read (core/field.hpp: a vector the
  // host fills gets no block a launch still queued in an AsyncRegion may use), then into the halo elements
  std::vector<double> flat;
  flat.reserve(nr_all);
  for (int p = 0; p < plan.nprocs; ++p) flat.insert(flat.end(), recv[p].begin(), recv[p].end());
  const FStorage<real> rbuf(flat.begin(), flat.end());
  std::size_t pos = 0;
  for (int p = 0; p < plan.nprocs; ++p)
    for (int L : layers) {
      const auto& st = plan.recv_start[ie][L - 1];
      const std::size_t cnt = st[p + 1] - st[p];
      if (cnt == 0) continue;
      unpack(rbuf.data() + pos, inner, plan.recv_all[ie][L - 1].data() + st[p], cnt, a.data());
      pos += cnt * inner;
    }
}

}  // namespace cppmpas
