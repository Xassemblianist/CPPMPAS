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
#include "core/gpu_budget.hpp"
#include "core/gpu_probe.hpp"
#include "core/par.hpp"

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
bool g_concurrent_managed = false;  // cudaDevAttrConcurrentManagedAccess of the device (core/backend.hpp AsyncRegion)
int g_device = 0;  // the device of this process: its rank on the node modulo the node's devices (par::Comm::local_rank)
int g_ranks = 1;   // the node's ranks on this device, this one included (core/gpu_budget.hpp ranks_on_device)
int g_async_depth = 0;  // open AsyncRegions

[[noreturn]] void fail(const char* what, cudaError_t e) {
  throw Error(std::string("CUDA: ") + what + ": " + cudaGetErrorString(e));
}
void ck(cudaError_t e, const char* what) {
  if (e != cudaSuccess) fail(what, e);
}

// CPPMPAS_ASYNC_DELAY=us (core/backend.hpp AsyncRegion): the nanoseconds the device waits; 0 or unset: none
long long async_delay_ns() {
  static const long long ns = [] {
    const char* e = std::getenv("CPPMPAS_ASYNC_DELAY");
    if (!e || !*e) return 0LL;
    char* end = nullptr;
    const long v = std::strtol(e, &end, 10);
    if (*end != '\0' || v < 0) throw Error("CPPMPAS_ASYNC_DELAY: not a number of microseconds");
    return static_cast<long long>(v) * 1000;
  }();
  return ns;
}
__device__ inline long long global_ns() {
  long long t;
  asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(t));
  return t;
}
__global__ void kdelay(long long ns) {
  const long long t0 = global_ns();
  while (global_ns() - t0 < ns) {
  }
}
// in an AsyncRegion with CPPMPAS_ASYNC_DELAY set: the launches issued after this wait ns first (one thread spins). A
// failed launch of the wait is left to the next launch's check (after_launch's cudaGetLastError).
void device_delay() noexcept {
  if (g_async_depth == 0) return;
  const long long ns = async_delay_ns();
  if (ns == 0) return;
  kdelay<<<1, 1>>>(ns);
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
  // one rank (cppmpas_gpu): device 0. Several ranks (cppmpas_mpi_gpu): rank r of a node on device r modulo the
  // node's devices, so ranks share a device when there are more ranks than devices (each its own context; the
  // device time-slices them)
  const int dev = par::comm().local_rank() % n;
  ck(cudaSetDevice(dev), "cudaSetDevice");
  int cma = 0;
  ck(cudaDeviceGetAttribute(&cma, cudaDevAttrConcurrentManagedAccess, dev), "cudaDeviceGetAttribute");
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
  g_device = dev;
  g_ranks = ranks_on_device(par::comm().local_size(), n, dev);
  g_concurrent_managed = cma != 0;
  g_ready = true;
  return true;
}

void ensure_ready() {
  if (g_ready) return;
  std::string why;
  if (!init(why)) throw Error("CUDA build: no usable CUDA device (" + why + ")");
}

int ranks_sharing_device() {
  ensure_ready();
  return g_ranks;
}

namespace {
std::size_t device_total_bytes() {
  std::size_t free_b = 0, total_b = 0;
  if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
    (void)cudaGetLastError();
    return 0;
  }
  return total_b;
}
}  // namespace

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
  device_delay();  // cudaMallocManaged may wait for the device (CPPMPAS_ASYNC_DELAY)
  return p;
}
void managed_free(void* p) noexcept {
  if (p && cudaFree(p) != cudaSuccess) (void)cudaGetLastError();
}
bool device_visible(const void* p) noexcept {
  if (!p) return false;
  cudaPointerAttributes a{};
  if (cudaPointerGetAttributes(&a, p) != cudaSuccess) {
    (void)cudaGetLastError();
    return false;
  }
  return a.type == cudaMemoryTypeManaged || a.type == cudaMemoryTypeDevice;
}
void require_device_visible(const void* p, const char* what) {
  if (device_visible(p)) return;
  char msg[384];
  std::snprintf(msg, sizeof msg, "%s: the array at %p is not device memory (managed or device): a kernel cannot read it",
                what, p);
  throw Error(msg);
}

// The cache of managed blocks. Sizes are rounded up to a class (512 B below 1 MiB, 64 KiB above), and a block is
// reused only for its own class. Before a new block is allocated, the cache is freed when the live and cached bytes
// and the new block would pass the device's memory (managed memory would then page). A failed allocation frees the
// cache and tries once more.
// The blocks given back inside an AsyncRegion are kept apart (recent) until the region ends: a launch queued in the
// region may still use them. managed_take hands them out again (the device writes the new array's first values after
// those launches), managed_take_host does not (the host would write them before those launches ran: a block given
// back by a work array whose kernel is still queued, then filled on the host with a scheme's tables, would hand the
// kernel the tables' bytes and the next kernel what the first wrote over them). Freeing a block inside a region
// waits for the device first.
// The cache is never destroyed: arrays with static storage give their blocks back during the process's exit.
namespace {
struct Pool {
  std::mutex m;
  std::map<std::size_t, std::vector<void*>> free, recent;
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
// inside an AsyncRegion a queued launch may still use a block given back in it: wait for the device before freeing
void wait_before_free() {
  if (g_async_depth == 0) return;
  (void)cudaDeviceSynchronize();  // a launch's Error stays for the region's end (cudaGetLastError not called)
  device_delay();
}
void pool_flush_locked(Pool& P) {
  wait_before_free();
  for (auto* m : {&P.free, &P.recent}) {
    for (auto& [sz, v] : *m)
      for (void* p : v) managed_free(p);
    m->clear();
  }
  P.cached = 0;
}
// a cached block of class c: one given back in the open region first (as the cache's last-in order was), when the
// device writes the new array's first values; else one given back before the region (or outside any)
void* pool_pop_locked(Pool& P, std::size_t c, bool device_init) {
  for (auto* m : {device_init ? &P.recent : nullptr, &P.free}) {
    if (!m) continue;
    auto it = m->find(c);
    if (it != m->end() && !it->second.empty()) {
      void* p = it->second.back();
      it->second.pop_back();
      P.cached -= c;
      P.live += c;
      return p;
    }
  }
  return nullptr;
}
// at the end of the outermost AsyncRegion (after its wait): the blocks given back in it are like any other again
void pool_settle() {
  Pool& P = pool();
  std::lock_guard<std::mutex> lk(P.m);
  for (auto& [c, v] : P.recent) {
    auto& f = P.free[c];
    f.insert(f.end(), v.begin(), v.end());
  }
  P.recent.clear();
}
void* take_block(std::size_t bytes, bool device_init) {
  const std::size_t c = size_class(bytes);
  Pool& P = pool();
  std::lock_guard<std::mutex> lk(P.m);
  if (void* p = pool_pop_locked(P, c, device_init)) return p;
  if (P.device_total == 0) {
    ensure_ready();
    std::size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess)
      P.device_total = total_b;
    else
      (void)cudaGetLastError();
  }
  // 90% of the device for one process, of its share for several (core/gpu_budget.hpp cache_limit)
  if (P.cached > 0 && P.device_total > 0 && P.live + P.cached + c > cache_limit(P.device_total, g_ranks))
    pool_flush_locked(P);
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
}  // namespace

void* managed_take(std::size_t bytes) { return take_block(bytes, true); }
void* managed_take_host(std::size_t bytes) { return take_block(bytes, false); }

void managed_give(void* p, std::size_t bytes) noexcept {
  if (!p) return;
  const std::size_t c = size_class(bytes);
  Pool& P = pool();
  std::lock_guard<std::mutex> lk(P.m);
  P.live -= c;
  try {
    if (g_async_depth > 0)
      P.recent[c].push_back(p);
    else
      P.free[c].push_back(p);
  } catch (...) {  // no memory for the list: free the block instead
    wait_before_free();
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
  loc.id = g_device;
  if (cudaMemAdvise(p, bytes, cudaMemAdviseSetReadMostly, loc) != cudaSuccess) (void)cudaGetLastError();
#else
  if (cudaMemAdvise(p, bytes, cudaMemAdviseSetReadMostly, g_device) != cudaSuccess) (void)cudaGetLastError();
#endif
}

// Stream-ordered on the legacy stream of the launches: it runs after the launches queued before it and before those
// queued after it, and in an AsyncRegion the host does not wait for it. (cudaMemset of managed memory returned only
// after the device had run it, on the A100 with driver 590.48.01: in a region it drained every queued launch, and the
// CPPMPAS_ASYNC_DELAY test then missed a host read that only a launch queued before the memset made right.)
void managed_zero(void* p, std::size_t bytes) {
  ck(cudaMemsetAsync(p, 0, bytes, 0), "cudaMemsetAsync");
  after_launch("cudaMemset");
}

void managed_copy(void* dst, const void* src, std::size_t bytes) {
  ck(cudaMemcpy(dst, src, bytes, cudaMemcpyDefault), "cudaMemcpy");
  device_delay();  // cudaMemcpy may wait for the device (CPPMPAS_ASYNC_DELAY)
  after_launch("cudaMemcpy");
}

// core/column_work.hpp: one buffer for the process (the launches run one after another and synchronise). It grows
// to the request while that leaves half of the free device memory free, and otherwise to what does (at least
// min_bytes: one column); a failed allocation halves the request down to min_bytes. Several ranks on the device:
// at most half the process's share; CPPMPAS_COLUMN_BUDGET_MIB: at most the budget (core/gpu_budget.hpp
// column_buffer_bytes). A buffer that already holds those caps' whole columns is kept (one process without a
// budget: the caps are the request, as before).
char* column_work_buffer(std::size_t bytes, std::size_t min_bytes, std::size_t* have) {
  static char* buf = nullptr;
  static std::size_t size = 0;
  ensure_ready();
  if (bytes < min_bytes) bytes = min_bytes;
  std::size_t share = 0, forced = 0;
  if (size < bytes) {
    forced = column_budget_bytes();
    if (g_ranks > 1) share = device_share(device_total_bytes(), g_ranks);
  }
  if (size < bytes && size < column_buffer_bytes(bytes, min_bytes, 0, share, g_ranks, forced)) {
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
    std::size_t want = column_buffer_bytes(bytes, min_bytes, free_b, share, g_ranks, forced);
    for (;;) {
      void* p = nullptr;
      const cudaError_t e = cudaMalloc(&p, want);
      if (e == cudaSuccess) {
        buf = static_cast<char*>(p);
        size = want;
        device_delay();  // after the wait above (CPPMPAS_ASYNC_DELAY)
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

AsyncRegion::AsyncRegion(const char* what) : what_(what), uncaught_(std::uncaught_exceptions()), open_(false) {
  (void)async_delay_ns();  // CPPMPAS_ASYNC_DELAY read (and refused when malformed) before the region opens
  ensure_ready();
  // no concurrent managed access: not opened, every launch waits (core/backend.hpp)
  if (!g_concurrent_managed) return;
  open_ = true;
  if (++g_async_depth == 1) device_delay();
  nvtxRangePushA("async");
}
void AsyncRegion::end() {
  if (!open_) return;
  open_ = false;
  nvtxRangePop();
  // the region's blocks join the cache after its wait, also when the wait throws a launch's Error
  struct Settle {
    bool outer;
    ~Settle() {
      if (outer) pool_settle();
    }
  } settle{g_async_depth == 1};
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
      pool_settle();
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
  device_delay();  // inside a region: the launches after this wait start late again (CPPMPAS_ASYNC_DELAY)
}

void wait_idle() noexcept {
  (void)cudaDeviceSynchronize();  // an asynchronous error is sticky: the next synchronize returns it again
  device_delay();
}

bool concurrent_managed_access() {
  ensure_ready();
  return g_concurrent_managed;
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
  const double mib = 1024. * 1024.;
  auto kernel_name = [&] {
    int st = 0;
    char* dm = abi::__cxa_demangle(kernel_type, nullptr, nullptr, &st);
    const std::string name = (st == 0 && dm) ? dm : kernel_type;
    std::free(dm);
    return name;
  };
  // several ranks on the device: a reservation past this process's share is refused before it is made (core/
  // gpu_budget.hpp stack_fits), where it would take the memory the other ranks' reservations need
  if (mi == cudaSuccess && !stack_fits(a.localSizeBytes, std::size_t(sms) * std::size_t(tpsm), total_b, g_ranks)) {
    char msg[768];
    std::snprintf(msg, sizeof msg,
                  "device memory too small for %d ranks on one device: the kernel %.200s keeps %zu bytes per thread "
                  "in local memory, which the GPU reserves for each of its %d x %d resident threads (%.0f MiB), more "
                  "than this rank's share of %.0f MiB (%.0f MiB / %d ranks)",
                  g_ranks, kernel_name().c_str(), std::size_t(a.localSizeBytes), sms, tpsm,
                  double(a.localSizeBytes) * sms * tpsm / mib, double(device_share(total_b, g_ranks)) / mib,
                  double(total_b) / mib, g_ranks);
    throw Error(msg);
  }
  const cudaError_t e = cudaDeviceSetLimit(cudaLimitStackSize, a.localSizeBytes);
  if (e != cudaSuccess) {
    (void)cudaGetLastError();
    const std::string name = kernel_name();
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
  device_delay();  // after the wait above (CPPMPAS_ASYNC_DELAY)
}

std::string memory_report() {
  ensure_ready();
  std::size_t stack = 0;
  if (cudaDeviceGetLimit(&stack, cudaLimitStackSize) != cudaSuccess) (void)cudaGetLastError();
  int sms = 0, tpsm = 0;
  if (cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, g_device) != cudaSuccess ||
      cudaDeviceGetAttribute(&tpsm, cudaDevAttrMaxThreadsPerMultiProcessor, g_device) != cudaSuccess)
    (void)cudaGetLastError();
  const std::size_t total = device_total_bytes();
  const ColumnStats c = column_stats();
  const double mib = 1024. * 1024.;
  char buf[640];
  std::snprintf(buf, sizeof buf,
                "rank %d: device memory: device %d, %d ranks on it, share %.0f MiB of %.0f MiB, column budget %.0f "
                "MiB, column work buffer %.3f MiB, %zu of %zu column calls chunked (%zu launches), buffer storage %s, "
                "stack %zu bytes per thread (%.0f MiB)",
                par::comm().rank(), g_device, g_ranks, double(device_share(total, g_ranks)) / mib, double(total) / mib,
                double(column_budget_bytes()) / mib, double(c.buffer) / mib, c.chunked, c.calls, c.launches,
                column_store_in_buffer() ? "yes" : "no", stack, double(stack) * sms * tpsm / mib);
  return buf;
}

}  // namespace gpu
}  // namespace cppmpas
