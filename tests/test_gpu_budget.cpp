// SPDX-License-Identifier: GPL-3.0-or-later
// core/gpu_budget.hpp on the CPU: the device memory rules of a process when several ranks share one GPU, as the
// CUDA build (src/core/backend_cuda.cu) applies them: the ranks on a device, the share, the size of the column work
// buffer, the managed cache's limit, the stack reservation's check and the choice of the buffer storage. One process
// on its device without a budget must get exactly the sizes of the rule before the shares (the request while it
// leaves half of the free memory free; the cache freed at 90% of the device).
#include <cstddef>
#include <cstdio>
#include <initializer_list>

#include "core/gpu_budget.hpp"

namespace g = cppmpas::gpu;

namespace {
int failures = 0;
template <class T>
void expect(T got, T want, const char* what) {
  if (got != want) {
    std::printf("FAIL %s: got %llu, expected %llu\n", what, static_cast<unsigned long long>(got),
                static_cast<unsigned long long>(want));
    ++failures;
  }
}
constexpr std::size_t MiB = std::size_t(1) << 20;
constexpr std::size_t GiB = std::size_t(1) << 30;

// the rule of src/core/backend_cuda.cu column_work_buffer before the shares (one process)
std::size_t old_rule(std::size_t bytes, std::size_t min_bytes, std::size_t free_b) {
  if (bytes < min_bytes) bytes = min_bytes;
  std::size_t want = bytes;
  if (free_b > 0 && want > free_b / 2) want = free_b / 2 / min_bytes * min_bytes;
  if (want < min_bytes) want = min_bytes;
  return want;
}
}  // namespace

int main() {
  // ranks on a device: local rank r on device r % ndev
  expect(g::ranks_on_device(1, 1, 0), 1, "one rank, one device");
  expect(g::ranks_on_device(4, 1, 0), 4, "4 ranks on one device");
  expect(g::ranks_on_device(9, 1, 0), 9, "9 ranks on one device");
  expect(g::ranks_on_device(4, 2, 0), 2, "4 ranks, 2 devices: device 0 (ranks 0, 2)");
  expect(g::ranks_on_device(4, 2, 1), 2, "4 ranks, 2 devices: device 1 (ranks 1, 3)");
  expect(g::ranks_on_device(5, 2, 0), 3, "5 ranks, 2 devices: device 0 (ranks 0, 2, 4)");
  expect(g::ranks_on_device(5, 2, 1), 2, "5 ranks, 2 devices: device 1 (ranks 1, 3)");
  expect(g::ranks_on_device(3, 4, 2), 1, "3 ranks, 4 devices: device 2 (rank 2)");
  expect(g::ranks_on_device(2, 4, 3), 1, "2 ranks, 4 devices: device 3 has none (this process counts)");
  expect(g::ranks_on_device(4, 0, 0), 1, "no device count: this process");

  // the share
  const std::size_t a100 = 40441 * MiB;
  expect(g::device_share(a100, 1), a100, "share of one process");
  expect(g::device_share(a100, 4), a100 / 4, "share of 4 ranks");
  expect(g::device_share(a100, 0), a100, "share of n = 0 (one process)");

  // the column work buffer: one process without a budget is the rule before the shares
  const std::size_t bpc = 50232;  // WSM6's bytes per column
  for (std::size_t req : {std::size_t(1), bpc, 2560 * bpc, 10242 * bpc, 400000 * bpc})
    for (std::size_t fr : {std::size_t(0), 64 * MiB, GiB, 30 * GiB}) {
      expect(g::column_buffer_bytes(req, bpc, fr, a100, 1, 0), old_rule(req, bpc, fr), "one process: the old rule");
      expect(g::column_buffer_bytes(req, bpc, fr, g::device_share(a100, 1), 1, 0), old_rule(req, bpc, fr),
             "one process with its share: the old rule");
    }
  // several ranks: at most half the share, whole columns
  const std::size_t share4 = g::device_share(a100, 4);
  expect(g::column_buffer_bytes(2560 * bpc, bpc, 30 * GiB, share4, 4, 0), 2560 * bpc, "4 ranks: the request fits");
  expect(g::column_buffer_bytes(400000 * bpc, bpc, 30 * GiB, share4, 4, 0), share4 / 2 / bpc * bpc,
         "4 ranks: half the share");
  expect(g::column_buffer_bytes(400000 * bpc, bpc, 8 * GiB, share4, 4, 0), 8 * GiB / 2 / bpc * bpc,
         "4 ranks: half the free memory below half the share");
  // a forced budget: at most the budget, whole columns, at least one column
  expect(g::column_buffer_bytes(2560 * bpc, bpc, 30 * GiB, a100, 1, 4 * MiB), 4 * MiB / bpc * bpc,
         "budget 4 MiB, one process");
  expect(g::column_buffer_bytes(2560 * bpc, bpc, 30 * GiB, share4, 4, 4 * MiB), 4 * MiB / bpc * bpc,
         "budget 4 MiB, 4 ranks");
  expect(g::column_buffer_bytes(10 * bpc, bpc, 30 * GiB, a100, 1, 4 * MiB), 10 * bpc, "budget above the request");
  expect(g::column_buffer_bytes(2560 * bpc, bpc, 30 * GiB, a100, 1, bpc / 2), bpc, "budget below one column");
  expect(g::column_buffer_bytes(0, 0, 0, 0, 1, 0), std::size_t(1), "no request, no column size: one byte");
  expect(g::column_buffer_bytes(2560 * bpc, bpc, 0, 0, 1, 4 * MiB), 4 * MiB / bpc * bpc,
         "free memory unknown (the CPU build's host buffer), budget 4 MiB");

  // the managed cache's limit: 90% of the device for one process, of the share for several
  expect(g::cache_limit(a100, 1), a100 / 10 * 9, "cache, one process");
  expect(g::cache_limit(a100, 4), a100 / 4 / 10 * 9, "cache, 4 ranks");

  // the stack reservation: one process is never refused here; n ranks, at most the share
  const std::size_t threads = 108 * 2048;  // an A100's resident threads
  expect(g::stack_fits(49216, threads, a100, 1), true, "WSM6's frame, one process");
  expect(g::stack_fits(49216, threads, a100, 4), false, "WSM6's frame, 4 ranks on an A100-40GB");
  expect(g::stack_fits(37096, threads, a100, 4), true, "the scalar transport's frame, 4 ranks");
  expect(g::stack_fits(a100 / 4 / threads, threads, a100, 4), true, "a frame of exactly the share");
  expect(g::stack_fits(a100 / 4 / threads + 1, threads, a100, 4), false, "one byte past the share");
  expect(g::stack_fits(10320, threads, a100, 9), true, "RRTMG's frame, 9 ranks");
  expect(g::stack_fits(49216, 0, a100, 4), true, "no thread count");

  // the buffer storage: several ranks or a budget
  expect(g::store_in_buffer(1, 0), false, "one process, no budget");
  expect(g::store_in_buffer(2, 0), true, "2 ranks on the device");
  expect(g::store_in_buffer(1, 4 * MiB), true, "a budget");

  if (failures) {
    std::printf("%d failures\n", failures);
    return 1;
  }
  std::printf("gpu budget: all checks passed\n");
  return 0;
}
