// SPDX-License-Identifier: GPL-3.0-or-later
// The CUDA runtime of core/backend.hpp (CUDA build only): device selection, managed memory, the checks after every
// launch and the kernel error slot. Launch checks and the local-memory reservation follow CPPWRF 7fac5bf
// src/core/backend.cpp (gpu_check_launch, reserve_local_memory; SHARED_WITH_CPPWRF.md).
#include <cuda_runtime.h>
#include <cxxabi.h>
#include <nvtx3/nvToolsExt.h>

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <map>
#include <mutex>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/gpu_probe.hpp"

namespace cppmpas {

namespace detail {
__device__ KernelError* kernel_error_slot = nullptr;
}  // namespace detail

namespace gpu {
static_assert(static_cast<int>(cudaSuccess) == kCudaSuccess && static_cast<int>(cudaErrorNoDevice) == kCudaErrorNoDevice,
              "core/gpu_probe.hpp: the CUDA error codes differ from cuda_runtime.h");
namespace {
KernelError* g_err = nullptr;  // managed: written by the device, read by the host after the launch
bool g_ready = false;

[[noreturn]] void fail(const char* what, cudaError_t e) {
  throw Error(std::string("CUDA: ") + what + ": " + cudaGetErrorString(e));
}
void ck(cudaError_t e, const char* what) {
  if (e != cudaSuccess) fail(what, e);
}
}  // namespace

bool init(std::string& why_not) {
  if (g_ready) return true;
  int n = 0;
  const cudaError_t e = cudaGetDeviceCount(&n);
  // core/gpu_probe.hpp: false (a skip) only when the machine has no device; any other CUDA error is an Error
  switch (classify_device_count(static_cast<int>(e), n)) {
    case DeviceProbe::ready:
      break;
    case DeviceProbe::no_device:
      why_not = e != cudaSuccess ? std::string(cudaGetErrorString(e)) : std::string("no CUDA device");
      (void)cudaGetLastError();
      return false;
    case DeviceProbe::error:
      (void)cudaGetLastError();
      fail("cudaGetDeviceCount", e);
  }
  ck(cudaSetDevice(0), "cudaSetDevice");
  void* p = nullptr;
  ck(cudaMallocManaged(&p, sizeof(KernelError)), "cudaMallocManaged (kernel error slot)");
  KernelError* slot = static_cast<KernelError*>(p);
  *slot = KernelError{};
  cudaError_t e2 = cudaMemcpyToSymbol(detail::kernel_error_slot, &slot, sizeof slot);
  if (e2 == cudaSuccess) e2 = cudaDeviceSynchronize();
  if (e2 != cudaSuccess) {  // the slot is not kept: a later init starts again
    (void)cudaFree(p);
    (void)cudaGetLastError();
    fail("setting the kernel error slot", e2);
  }
  g_err = slot;
  g_ready = true;
  return true;
}

void ensure_ready() {
  if (g_ready) return;
  std::string why;
  if (!init(why)) throw Error("CUDA build: no usable CUDA device (" + why + ")");
}

std::string describe() {
  int dev = 0, drv = 0, rt = 0;
  cudaDeviceProp p{};
  ck(cudaGetDevice(&dev), "cudaGetDevice");
  ck(cudaGetDeviceProperties(&p, dev), "cudaGetDeviceProperties");
  ck(cudaDriverGetVersion(&drv), "cudaDriverGetVersion");
  ck(cudaRuntimeGetVersion(&rt), "cudaRuntimeGetVersion");
  char buf[512];
  std::snprintf(buf, sizeof buf,
                "device %d: %s, compute capability %d.%d, %d SMs, %.0f MiB; CUDA driver API %d.%d, runtime %d.%d",
                dev, p.name, p.major, p.minor, p.multiProcessorCount, double(p.totalGlobalMem) / (1024.0 * 1024.0),
                drv / 1000, (drv % 1000) / 10, rt / 1000, (rt % 1000) / 10);
  return buf;
}

void* managed_alloc(std::size_t bytes) {
  if (!g_ready) {
    std::string why;
    if (!init(why)) throw Error("CUDA build: no usable CUDA device (" + why + ")");
  }
  if (bytes == 0) bytes = 1;
  void* p = nullptr;
  const cudaError_t e = cudaMallocManaged(&p, bytes);
  if (e != cudaSuccess) {
    (void)cudaGetLastError();
    std::size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
      (void)cudaGetLastError();
      free_b = total_b = 0;
    }
    char msg[320];
    std::snprintf(msg, sizeof msg,
                  "device memory too small: a managed allocation of %.0f MiB failed (%s); %.0f MiB of %.0f MiB free",
                  double(bytes) / 1048576.0, cudaGetErrorString(e), double(free_b) / 1048576.0,
                  double(total_b) / 1048576.0);
    throw Error(msg);
  }
  return p;
}
void managed_free(void* p) noexcept {
  if (p && cudaFree(p) != cudaSuccess) (void)cudaGetLastError();
}

// The cache of managed blocks. Sizes are rounded up to a class (512 B below 1 MiB, 64 KiB above), and a block is
// reused only for its own class. Before a new block is allocated, the cache is freed when the live and cached bytes
// and the new block would pass the device's memory (managed memory would then page). A failed allocation frees the
// cache and tries once more.
// The cache is never destroyed: arrays with static storage give their blocks back during the process's exit.
namespace {
struct Pool {
  std::mutex m;
  std::map<std::size_t, std::vector<void*>> free;
  std::size_t cached = 0, live = 0, device_total = 0;
};
Pool& pool() {
  static Pool* p = new Pool;
  return *p;
}
std::size_t size_class(std::size_t bytes) {
  if (bytes == 0) bytes = 1;
  const std::size_t q = bytes <= (std::size_t(1) << 20) ? 512 : 65536;
  return (bytes + q - 1) / q * q;
}
void pool_flush_locked(Pool& P) {
  for (auto& [sz, v] : P.free)
    for (void* p : v) managed_free(p);
  P.free.clear();
  P.cached = 0;
}
}  // namespace

void* managed_take(std::size_t bytes) {
  const std::size_t c = size_class(bytes);
  Pool& P = pool();
  std::lock_guard<std::mutex> lk(P.m);
  auto it = P.free.find(c);
  if (it != P.free.end() && !it->second.empty()) {
    void* p = it->second.back();
    it->second.pop_back();
    P.cached -= c;
    P.live += c;
    return p;
  }
  if (P.device_total == 0) {
    ensure_ready();
    std::size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess)
      P.device_total = total_b;
    else
      (void)cudaGetLastError();
  }
  if (P.cached > 0 && P.device_total > 0 && P.live + P.cached + c > P.device_total / 10 * 9) pool_flush_locked(P);
  void* p = nullptr;
  try {
    p = managed_alloc(c);
  } catch (const Error&) {
    if (P.cached == 0) throw;
    pool_flush_locked(P);
    p = managed_alloc(c);
  }
  P.live += c;
  return p;
}

void managed_give(void* p, std::size_t bytes) noexcept {
  if (!p) return;
  const std::size_t c = size_class(bytes);
  Pool& P = pool();
  std::lock_guard<std::mutex> lk(P.m);
  P.live -= c;
  try {
    P.free[c].push_back(p);
  } catch (...) {  // no memory for the list: free the block instead
    managed_free(p);
    return;
  }
  P.cached += c;
}

std::size_t device_free_bytes() {
  ensure_ready();
  std::size_t free_b = 0, total_b = 0;
  if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
    (void)cudaGetLastError();
    return 0;
  }
  Pool& P = pool();
  std::lock_guard<std::mutex> lk(P.m);
  return free_b + P.cached;
}

void advise_read_mostly(const void* p, std::size_t bytes) noexcept {
  if (!p || bytes == 0) return;
#if CUDART_VERSION >= 13000
  cudaMemLocation loc{};
  loc.type = cudaMemLocationTypeDevice;
  loc.id = 0;
  if (cudaMemAdvise(p, bytes, cudaMemAdviseSetReadMostly, loc) != cudaSuccess) (void)cudaGetLastError();
#else
  if (cudaMemAdvise(p, bytes, cudaMemAdviseSetReadMostly, 0) != cudaSuccess) (void)cudaGetLastError();
#endif
}

void managed_zero(void* p, std::size_t bytes) {
  ck(cudaMemset(p, 0, bytes), "cudaMemset");
  after_launch("cudaMemset");
}

void managed_copy(void* dst, const void* src, std::size_t bytes) {
  ck(cudaMemcpy(dst, src, bytes, cudaMemcpyDefault), "cudaMemcpy");
  after_launch("cudaMemcpy");
}

// core/column_work.hpp: one buffer for the process (the launches run one after another and synchronise). It grows
// to the request while that leaves half of the free device memory free, and otherwise to what does (at least
// min_bytes: one column); a failed allocation halves the request down to min_bytes.
char* column_work_buffer(std::size_t bytes, std::size_t min_bytes, std::size_t* have) {
  static char* buf = nullptr;
  static std::size_t size = 0;
  ensure_ready();
  if (bytes < min_bytes) bytes = min_bytes;
  if (size < bytes) {
    ck(cudaDeviceSynchronize(), "cudaDeviceSynchronize");
    if (buf) {
      (void)cudaFree(buf);
      buf = nullptr;
      size = 0;
    }
    std::size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
      (void)cudaGetLastError();
      free_b = 0;
    }
    std::size_t want = bytes;
    if (free_b > 0 && want > free_b / 2) want = free_b / 2 / min_bytes * min_bytes;
    if (want < min_bytes) want = min_bytes;
    for (;;) {
      void* p = nullptr;
      const cudaError_t e = cudaMalloc(&p, want);
      if (e == cudaSuccess) {
        buf = static_cast<char*>(p);
        size = want;
        break;
      }
      (void)cudaGetLastError();
      if (want == min_bytes) {
        char msg[256];
        std::snprintf(msg, sizeof msg, "device memory too small: the column work buffer of %.1f MiB (one column) failed (%s)",
                      double(min_bytes) / 1048576.0, cudaGetErrorString(e));
        throw Error(msg);
      }
      want = want / 2 / min_bytes * min_bytes;
      if (want < min_bytes) want = min_bytes;
    }
  }
  *have = size;
  return buf;
}

// CPPMPAS_COLUMN_CHUNK=n (a test of the chunked launches): at most n columns per launch; 0 or unset: no limit
std::size_t column_chunk_limit() {
  static const std::size_t n = [] {
    const char* e = std::getenv("CPPMPAS_COLUMN_CHUNK");
    if (!e || !*e) return std::size_t(0);
    char* end = nullptr;
    const long v = std::strtol(e, &end, 10);
    if (*end != '\0' || v < 0) throw Error("CPPMPAS_COLUMN_CHUNK: not a column count");
    return std::size_t(v);
  }();
  return n;
}

namespace {
int g_async_depth = 0;  // open AsyncRegions
}  // namespace

AsyncRegion::AsyncRegion(const char* what) : what_(what), uncaught_(std::uncaught_exceptions()), open_(true) {
  ++g_async_depth;
  nvtxRangePushA("async");
}
void AsyncRegion::end() {
  if (!open_) return;
  open_ = false;
  nvtxRangePop();
  if (--g_async_depth == 0) synchronize(what_);
}
AsyncRegion::~AsyncRegion() noexcept(false) {
  if (!open_) return;
  if (std::uncaught_exceptions() > uncaught_) {  // unwinding: wait for the device, the first Error is on its way
    open_ = false;
    nvtxRangePop();
    if (--g_async_depth == 0) {
      (void)cudaDeviceSynchronize();
      (void)cudaGetLastError();
      if (g_err) *g_err = KernelError{};
    }
    return;
  }
  end();
}

void after_launch(const char* what) {
  cudaError_t e = cudaGetLastError();
  if (e != cudaSuccess) fail(what, e);
  if (g_async_depth > 0) return;  // an AsyncRegion waits at its end
  e = cudaDeviceSynchronize();
  if (e != cudaSuccess) fail(what, e);
  if (g_err && g_err->set) {
    const KernelError k = *g_err;
    *g_err = KernelError{};
    detail::throw_kernel_error(k.head, k.has_value != 0, k.value, k.tail);
  }
}

void synchronize(const char* what) {
  const cudaError_t e = cudaDeviceSynchronize();
  if (e != cudaSuccess) fail(what, e);
  if (g_err && g_err->set) {
    const KernelError k = *g_err;
    *g_err = KernelError{};
    detail::throw_kernel_error(k.head, k.has_value != 0, k.value, k.tail);
  }
}

void range_push(const char* name) noexcept { nvtxRangePushA(name); }
void range_pop() noexcept { nvtxRangePop(); }

// CPPWRF 7fac5bf src/core/backend.cpp:384-428, without its stream capture (every launch here synchronises)
void reserve_local_memory(const void* kernel, const char* kernel_type) {
  cudaFuncAttributes a{};
  ck(cudaFuncGetAttributes(&a, kernel), "cudaFuncGetAttributes");
  static std::mutex m;
  static std::map<int, std::size_t> reserved_on;  // per device: the largest frame of the process's launches
  int cur = 0;
  ck(cudaGetDevice(&cur), "cudaGetDevice");
  std::lock_guard<std::mutex> lk(m);
  std::size_t& reserved = reserved_on[cur];
  if (a.localSizeBytes <= reserved) return;
  std::size_t limit = 0;
  ck(cudaDeviceGetLimit(&limit, cudaLimitStackSize), "cudaDeviceGetLimit");
  if (a.localSizeBytes <= limit) {  // the limit is never lowered
    reserved = a.localSizeBytes;
    return;
  }
  int sms = 0, tpsm = 0;
  ck(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, cur), "cudaDeviceGetAttribute");
  ck(cudaDeviceGetAttribute(&tpsm, cudaDevAttrMaxThreadsPerMultiProcessor, cur), "cudaDeviceGetAttribute");
  ck(cudaDeviceSynchronize(), "cudaDeviceSynchronize");
  std::size_t free_b = 0, total_b = 0;
  const cudaError_t mi = cudaMemGetInfo(&free_b, &total_b);
  if (mi != cudaSuccess) (void)cudaGetLastError();
  const cudaError_t e = cudaDeviceSetLimit(cudaLimitStackSize, a.localSizeBytes);
  if (e != cudaSuccess) {
    (void)cudaGetLastError();
    int st = 0;
    char* dm = abi::__cxa_demangle(kernel_type, nullptr, nullptr, &st);
    const std::string name = (st == 0 && dm) ? dm : kernel_type;
    std::free(dm);
    const double mib = 1024. * 1024.;
    char msg[640];
    std::snprintf(msg, sizeof msg,
                  "device memory too small: the kernel %.200s keeps %zu bytes per thread in local memory, which the GPU "
                  "reserves for each of its %d x %d resident threads (%.0f MiB in all, %.0f MiB of it reserved so far); "
                  "%.0f MiB of %.0f MiB are free (%s)",
                  name.c_str(), std::size_t(a.localSizeBytes), sms, tpsm, double(a.localSizeBytes) * sms * tpsm / mib,
                  double(limit) * sms * tpsm / mib, mi == cudaSuccess ? double(free_b) / mib : 0.,
                  mi == cudaSuccess ? double(total_b) / mib : 0., cudaGetErrorString(e));
    throw Error(msg);
  }
  reserved = a.localSizeBytes;
}

}  // namespace gpu
}  // namespace cppmpas
