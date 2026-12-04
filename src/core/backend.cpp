// SPDX-License-Identifier: GPL-3.0-or-later
// Host side of core/backend.hpp shared by the CPU and the CUDA build.
#include "core/backend.hpp"

#include <cstdio>
#include <cstdlib>
#include <vector>

#include "core/column_work.hpp"
#include "core/gpu_budget.hpp"
#include "core/par.hpp"

namespace cppmpas {

namespace detail {
void throw_kernel_error(const char* head, bool has_value, long value, const char* tail) {
  std::string msg = head ? head : "";
  if (has_value) msg += std::to_string(value);
  if (tail) msg += tail;
  throw Error(msg);
}
}  // namespace detail

void fits_column(int nVertLevels, const char* routine) {
  // both builds (core/backend.hpp): the CPU refuses the levels the GPU's column work arrays cannot hold
  if (nVertLevels + 2 > kMaxColumn)
    throw Error(std::string(routine) + ": nVertLevels = " + std::to_string(nVertLevels) + " is more than the " +
                std::to_string(kMaxColumn - 2) + " levels of the column work arrays (core/backend.hpp kMaxColumn)");
}

std::size_t column_budget_bytes() {
  static const std::size_t b = [] {
    const char* e = std::getenv("CPPMPAS_COLUMN_BUDGET_MIB");
    if (!e || !*e) return std::size_t(0);
    char* end = nullptr;
    const long v = std::strtol(e, &end, 10);
    if (*end != '\0' || v <= 0) throw Error("CPPMPAS_COLUMN_BUDGET_MIB: not a positive number of MiB");
    return std::size_t(v) << 20;
  }();
  return b;
}

bool column_store_in_buffer() {
#if defined(CPPMPAS_USE_CUDA)
  return gpu::store_in_buffer(gpu::ranks_sharing_device(), column_budget_bytes());
#else
  return gpu::store_in_buffer(1, column_budget_bytes());
#endif
}

namespace {
ColumnStats g_column_stats;
}  // namespace
ColumnStats column_stats() { return g_column_stats; }
void note_column_launches(std::size_t launches, std::size_t buffer) {
  ++g_column_stats.calls;
  if (launches > 1) ++g_column_stats.chunked;
  g_column_stats.launches += launches;
  if (buffer > g_column_stats.buffer) g_column_stats.buffer = buffer;
}

std::string column_report() {
  const ColumnStats c = column_stats();
  char buf[320];
  std::snprintf(buf, sizeof buf,
                "rank %d: column work: column budget %.0f MiB, column work buffer %.3f MiB, %zu of %zu column calls "
                "chunked (%zu launches), buffer storage %s",
                par::comm().rank(), double(column_budget_bytes()) / 1048576.0, double(c.buffer) / 1048576.0,
                c.chunked, c.calls, c.launches, column_store_in_buffer() ? "yes" : "no");
  return buf;
}

namespace detail {
// one process, the free memory not known (0): the request, or the budget's whole columns (core/gpu_budget.hpp)
char* host_column_buffer(std::size_t bytes, std::size_t min_bytes, std::size_t* have) {
  static std::vector<char> buf;
  const std::size_t want = gpu::column_buffer_bytes(bytes, min_bytes, 0, 0, 1, column_budget_bytes());
  if (buf.size() < want) {
    buf.clear();
    buf.shrink_to_fit();
    buf.resize(want);
  }
  *have = buf.size();
  return buf.data();
}
}  // namespace detail

}  // namespace cppmpas
