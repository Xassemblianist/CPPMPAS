// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The device memory of a process when several ranks share one GPU (cppmpas_mpi_gpu: local rank r runs on device
// r modulo the node's devices, core/backend_cuda.cu gpu::init). Each rank holds its own CUDA context, managed arrays,
// managed cache, column work buffer (core/column_work.hpp) and stack reservation (the largest local-memory frame of
// its kernels times every thread the device can hold), so n ranks on one device need n times what one rank takes.
// The rules below give each of them its share; free of the CUDA headers, so that the CPU build's unit test
// (tests/test_gpu_budget.cpp) checks the same functions the CUDA build calls. One process on its device (n = 1, no
// CPPMPAS_COLUMN_BUDGET_MIB) gets exactly the sizes it got before these rules.
#include <cstddef>

namespace cppmpas::gpu {

// the ranks of a node that run on device dev: local rank r runs on r % ndev, so device dev holds ranks dev,
// dev + ndev, ... below local_size; at least 1 (this process)
constexpr int ranks_on_device(int local_size, int ndev, int dev) {
  if (ndev < 1 || dev < 0 || dev >= ndev || local_size <= dev) return 1;
  return (local_size - 1 - dev) / ndev + 1;
}

// the process's share of the device's memory: all of it for one process, total / n for n ranks on the device
constexpr std::size_t device_share(std::size_t total, int n) { return n > 1 ? total / std::size_t(n) : total; }

// the bytes of the column work buffer (core/column_work.hpp) for a request of bytes (at least min_bytes, one
// column): the request while it leaves half of the free memory free (one process: the rule before the shares), at
// most half the process's share when n ranks share the device, at most forced bytes when CPPMPAS_COLUMN_BUDGET_MIB
// sets them; below the request a whole number of columns, never less than one column. free_b = 0: not known.
constexpr std::size_t column_buffer_bytes(std::size_t bytes, std::size_t min_bytes, std::size_t free_b,
                                          std::size_t share, int n, std::size_t forced) {
  if (min_bytes == 0) min_bytes = 1;
  std::size_t want = bytes < min_bytes ? min_bytes : bytes;
  if (free_b > 0 && want > free_b / 2) want = free_b / 2 / min_bytes * min_bytes;
  if (n > 1 && want > share / 2) want = share / 2 / min_bytes * min_bytes;
  if (forced > 0 && want > forced) want = forced / min_bytes * min_bytes;
  if (want < min_bytes) want = min_bytes;
  return want;
}

// the managed cache (core/backend_cuda.cu take_block) is freed before a new block when the live and cached bytes
// and the block would pass this: 90% of the device for one process (as before), 90% of the share for several
constexpr std::size_t cache_limit(std::size_t total, int n) { return device_share(total, n) / 10 * 9; }

// the stack reservation of a kernel (its frame for each of the device's resident threads) fits the process: always
// for one process (the device refuses what it cannot hold); for n ranks on the device, when it is at most the share
// (n reservations larger than a share pass the device once every rank runs the kernel)
constexpr bool stack_fits(std::size_t frame, std::size_t threads, std::size_t total, int n) {
  if (n <= 1) return true;
  return threads == 0 || frame <= device_share(total, n) / threads;
}

// the kernels with large frames keep their column arrays in the column work buffer (core/column_work.hpp
// column_store_for) when several ranks share the device or a budget is set; else their local arrays, as before
constexpr bool store_in_buffer(int n, std::size_t forced) { return n > 1 || forced > 0; }

}  // namespace cppmpas::gpu
