// SPDX-License-Identifier: GPL-3.0-or-later
// MPI_COMM_WORLD as the communicator of cppmpas_mpi (core/par.hpp). Only this file and cppmpas_mpi's main include
// mpi.h; the library calls MPI through par::Comm.
#include <mpi.h>

#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/par.hpp"

namespace cppmpas::par {

namespace {

void check(int rc, const char* what) {
  if (rc != MPI_SUCCESS) throw Error(std::string("MPI: ") + what + " failed");
}

int count_of(std::size_t n, const char* what) {
  if (n > static_cast<std::size_t>(std::numeric_limits<int>::max())) throw Error(std::string("MPI: ") + what + " too large");
  return static_cast<int>(n);
}

class MpiComm final : public Comm {
 public:
  MpiComm() {
    check(MPI_Comm_size(MPI_COMM_WORLD, &size_), "MPI_Comm_size");
    check(MPI_Comm_rank(MPI_COMM_WORLD, &rank_), "MPI_Comm_rank");
    MPI_Comm node = MPI_COMM_NULL;
    check(MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank_, MPI_INFO_NULL, &node), "MPI_Comm_split_type");
    check(MPI_Comm_rank(node, &local_rank_), "MPI_Comm_rank");
    check(MPI_Comm_size(node, &local_size_), "MPI_Comm_size");
    check(MPI_Comm_free(&node), "MPI_Comm_free");
  }
  int size() const override { return size_; }
  int rank() const override { return rank_; }
  int local_rank() const override { return local_rank_; }
  int local_size() const override { return local_size_; }

  // Every rank posts its receives, then its sends (MPI_Irecv / MPI_Isend as mpas_dmpar_exch_group_* posts them), and
  // waits for all; the tag is the same for every message of one exchange, and the exchanges are called in the same
  // order on every rank, so the messages of two exchanges cannot cross (MPI keeps the order between two ranks).
  void exchange(const std::vector<std::vector<double>>& send, std::vector<std::vector<double>>& recv) override {
    if (static_cast<int>(send.size()) != size_ || static_cast<int>(recv.size()) != size_)
      throw Error("par::exchange: one buffer per rank expected");
    std::vector<MPI_Request> req;
    for (int p = 0; p < size_; ++p) {
      if (recv[p].empty()) continue;
      if (p == rank_) throw Error("par::exchange: a rank receives from itself");
      req.emplace_back();
      check(MPI_Irecv(recv[p].data(), count_of(recv[p].size(), "halo message"), MPI_DOUBLE, p, kTag, MPI_COMM_WORLD,
                      &req.back()),
            "MPI_Irecv");
    }
    for (int p = 0; p < size_; ++p) {
      if (send[p].empty()) continue;
      if (p == rank_) throw Error("par::exchange: a rank sends to itself");
      req.emplace_back();
      check(MPI_Isend(send[p].data(), count_of(send[p].size(), "halo message"), MPI_DOUBLE, p, kTag, MPI_COMM_WORLD,
                      &req.back()),
            "MPI_Isend");
    }
    if (!req.empty()) check(MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE), "MPI_Waitall");
  }

  void gather_bytes(const std::vector<char>& mine, std::vector<std::vector<char>>& out) override {
    const int n = count_of(mine.size(), "gather");
    std::vector<int> counts(rank_ == 0 ? size_ : 0);
    check(MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD), "MPI_Gather");
    std::vector<int> displs(counts.size());
    std::vector<char> all;
    if (rank_ == 0) {
      std::int64_t total = 0;
      for (int p = 0; p < size_; ++p) {
        displs[p] = count_of(static_cast<std::size_t>(total), "gather");
        total += counts[p];
      }
      all.resize(static_cast<std::size_t>(count_of(static_cast<std::size_t>(total), "gather")));
    }
    check(MPI_Gatherv(mine.data(), n, MPI_CHAR, all.data(), counts.data(), displs.data(), MPI_CHAR, 0, MPI_COMM_WORLD),
          "MPI_Gatherv");
    out.clear();
    if (rank_ == 0)
      for (int p = 0; p < size_; ++p) out.emplace_back(all.begin() + displs[p], all.begin() + displs[p] + counts[p]);
  }

  int max_int(int v) override {
    int r = 0;
    check(MPI_Allreduce(&v, &r, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD), "MPI_Allreduce");
    return r;
  }
  int min_int(int v) override {
    int r = 0;
    check(MPI_Allreduce(&v, &r, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD), "MPI_Allreduce");
    return r;
  }
  double max_real(double v) override {
    double r = 0.;
    check(MPI_Allreduce(&v, &r, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD), "MPI_Allreduce");
    return r;
  }
  double min_real(double v) override {
    double r = 0.;
    check(MPI_Allreduce(&v, &r, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD), "MPI_Allreduce");
    return r;
  }
  void barrier() override { check(MPI_Barrier(MPI_COMM_WORLD), "MPI_Barrier"); }

 private:
  static constexpr int kTag = 7;
  int size_ = 1, rank_ = 0, local_rank_ = 0, local_size_ = 1;
};

}  // namespace

// cppmpas_mpi's main: MPI_Init, then MPI_COMM_WORLD as the communicator
void init_mpi(int* argc, char*** argv) {
  check(MPI_Init(argc, argv), "MPI_Init");
  set_comm(std::make_unique<MpiComm>());
}
void finalize_mpi() { MPI_Finalize(); }
void abort_mpi(int code) { MPI_Abort(MPI_COMM_WORLD, code); }

}  // namespace cppmpas::par
