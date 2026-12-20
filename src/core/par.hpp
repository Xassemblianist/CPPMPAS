// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The ranks of a multi-rank run, as MPAS's dminfo holds them (src/framework/mpas_dmpar.F): the number of ranks, this
// rank's number, and the few collective operations the ported paths need (the halo exchanges of
// src/framework/mpas_halo.F, the gather of the owned elements to the writing rank, MPI_Allreduce of an integer
// maximum). The library itself holds no MPI: the default communicator is one rank, on which every operation is the
// identity, so the CPU and CUDA executables (cppmpas, cppmpas_gpu) are unchanged. The executable cppmpas_mpi
// (CMake option CPPMPAS_MPI, tools/par_mpi.cpp) installs MPI_COMM_WORLD at its start.
#include <memory>
#include <string>
#include <vector>

namespace cppmpas::par {

struct Comm {
  virtual ~Comm() = default;
  virtual int size() const { return 1; }
  virtual int rank() const { return 0; }
  // this rank's number among the ranks of its node (MPI_Comm_split_type MPI_COMM_TYPE_SHARED): the CUDA build runs
  // rank r of a node on its GPU r modulo the node's GPUs (core/backend.hpp gpu::init); several ranks may share one
  virtual int local_rank() const { return 0; }
  // the number of ranks of this rank's node (the size of the same MPI_COMM_TYPE_SHARED communicator): with the
  // node's devices, the ranks that share this rank's GPU (core/gpu_budget.hpp ranks_on_device)
  virtual int local_size() const { return 1; }
  // Point-to-point exchange between peers: send[p] goes to rank p, recv[p] (sized by the caller) comes from rank p;
  // empty buffers are not sent. Every rank calls it with matching sizes (the halo exchange lists are symmetric).
  virtual void exchange(const std::vector<std::vector<double>>& send, std::vector<std::vector<double>>& recv);
  // The bytes of every rank to rank 0, in rank order (out is filled on rank 0 only).
  virtual void gather_bytes(const std::vector<char>& mine, std::vector<std::vector<char>>& out);
  // MPI_Allreduce(MPI_MAX) of an integer (mpas_dmpar_max_int, mpas_dmpar.F:990)
  virtual int max_int(int v) { return v; }
  // MPI_Allreduce(MPI_MIN) of an integer (mpas_dmpar_min_int, mpas_dmpar.F:912-932) and MPI_Allreduce(MPI_MAX) of a real
  // (mpas_dmpar_max_real, mpas_dmpar.F:1008-1028): exact on any number of ranks (a minimum or maximum rounds nothing)
  virtual int min_int(int v) { return v; }
  virtual double max_real(double v) { return v; }
  // MPI_Allreduce(MPI_MIN) of a real (mpas_dmpar_min_real, mpas_dmpar.F:944-964): exact as the maximum
  virtual double min_real(double v) { return v; }
  virtual void barrier() {}
};

Comm& comm();
void set_comm(std::unique_ptr<Comm> c);
inline int size() { return comm().size(); }
inline int rank() { return comm().rank(); }
inline bool root() { return comm().rank() == 0; }

// The partition file of a multi-rank run: config_block_decomp_file_prefix + N (mpas_block_decomp.F:107-124), as the
// driver located it (cppmpas run --partition); empty on one rank, which reads no partition (mpas_block_decomp.F:304).
void set_partition_file(const std::string& path);
const std::string& partition_file();

// MPAS reads its text and table inputs on the IO rank and broadcasts them (the namelist, the partition file,
// mpas_block_decomp.F:165-210; sounding_locations.txt, mpas_soundings.F:120-123, 192-196; CCN_ACTIVATE_DATA,
// mpas_atmphys_init_microphysics.F:301-310; the other physics tables likewise); CPPMPAS reads them on every rank. A
// file (or, for a directory, the names and contents of its regular files) that is missing on some ranks or differs
// between them would give the ranks different inputs, where MPAS gives every rank rank 0's: refused before anything
// is read. Collective: every rank calls it with the same path. One rank: nothing to compare.
void check_same_on_ranks(const std::string& path, const std::string& what);

}  // namespace cppmpas::par
