// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Single-source execution backend: a kernel is a lambda over one MPAS element index (a cell, edge or vertex, MPAS's
// 1-based numbering) that captures only trivially copyable views (core/views.hpp), so the same source runs on the CPU
// (a loop, OpenMP when CPPMPAS_OPENMP) and on the GPU (CUDA, one thread per element).
// Macro scheme and launch design taken from CPPWRF 7fac5bf src/core/gpu_runtime.hpp:20-30 and src/core/backend.hpp:
// 21-35, 647-722 (k3d / parallel_for / kred_seq; SHARED_WITH_CPPWRF.md); renamed CPPWRF_ -> CPPMPAS_. MPAS
// parameters: 1-based element ranges [first, last] instead of CPPWRF's half-open (i, j, k) boxes, one thread per
// element (the k loop and every neighbour loop stay inside the thread, in MPAS's order), and a one-thread launch
// (serial) for the loops MPAS runs as one sequence.
//
// Writing a kernel (the statements inside are MPAS's, unchanged):
//   parallel_for(1, m.nEdges, [=, m = view(m), f = view(f)] CPPMPAS_LAMBDA(int iEdge) { ... });
// The init-captures make the names the body uses (m.cellsOnEdge, f.u2, ...) views of the same arrays; CPPMPAS_LAMBDA
// is __device__ in the CUDA build (CUDA allows init-captures only in device lambdas) and empty in the CPU build.
// A kernel never throws: kernel_fail(msg) throws Error(msg) on the CPU and, on the GPU, records msg for the launch,
// which throws the same Error when it returns; the thread ends at the call (PTX exit), so no statement after a
// kernel_fail runs on either side.
#include <cstddef>
#include <exception>
#include <typeinfo>
#include <string>
#include <vector>

#include "core/error.hpp"

#if defined(CPPMPAS_USE_CUDA) || defined(CPPMPAS_USE_HIP)
#define CPPMPAS_USE_GPU 1
#endif
#if defined(__CUDACC__) || defined(__HIP__)
#define CPPMPAS_GPUCC 1
#endif
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define CPPMPAS_DEVICE_CODE 1
#endif
#if defined(CPPMPAS_USE_HIP)
#error "CPPMPAS_USE_HIP: there is no HIP port"
#endif

#if defined(CPPMPAS_GPUCC)
#define CPPMPAS_HD __host__ __device__
#define CPPMPAS_DEV __device__
#define CPPMPAS_FORCEINLINE __host__ __device__ __forceinline__
#else
#define CPPMPAS_HD
#define CPPMPAS_DEV
#define CPPMPAS_FORCEINLINE inline
#endif

#if defined(__GNUC__) || defined(__clang__) || defined(CPPMPAS_GPUCC)
#define CPPMPAS_RESTRICT __restrict__
#else
#define CPPMPAS_RESTRICT
#endif

// the annotation of a kernel lambda (see above)
#if defined(CPPMPAS_USE_CUDA) && defined(CPPMPAS_GPUCC)
#define CPPMPAS_LAMBDA __device__
#else
#define CPPMPAS_LAMBDA
#endif

// every source of a CUDA build is compiled by nvcc (CMakeLists.txt), as in CPPWRF
#if defined(CPPMPAS_USE_CUDA) && !defined(CPPMPAS_GPUCC)
#error "CPPMPAS_USE_CUDA: this source must be compiled by nvcc"
#endif
// and with relocatable device code (-rdc=true; CMake: CUDA_SEPARABLE_COMPILATION ON), device-linked with
// cppmpas_cuda: kernel_fail records its message in kernel_error_slot, which only backend_cuda.cu defines. A
// whole-program compilation gets a slot of its own that is never set (nvcc 12.4: warning #20044-D), and a
// kernel_fail there ends the thread without an Error: a launch that failed would look like one that ran.
#if defined(__CUDACC__) && !defined(__HIP__) && !defined(__CUDACC_RDC__)
#error "core/backend.hpp: compile CUDA sources with -rdc=true (CUDA_SEPARABLE_COMPILATION ON) and device-link them with cppmpas_cuda"
#endif

namespace cppmpas {

// ---- kernel errors ----
// The first failure of a launch: its message, with an optional integer between two parts (e.g. a column number).
struct KernelError {
  int set;
  int has_value;
  long value;
  char head[192];
  char tail[96];
};
namespace detail {
[[noreturn]] void throw_kernel_error(const char* head, bool has_value, long value, const char* tail);
#if defined(CPPMPAS_USE_CUDA)
extern __device__ KernelError* kernel_error_slot;  // managed memory, set once by the runtime (backend_cuda.cu)
#if defined(CPPMPAS_DEVICE_CODE)
__device__ inline void copy_message(char* dst, int cap, const char* src) {
  int i = 0;
  if (src)
    for (; i < cap - 1 && src[i] != '\0'; ++i) dst[i] = src[i];
  dst[i] = '\0';
}
__device__ inline void record_kernel_error(const char* head, bool has_value, long value, const char* tail) {
  KernelError* e = kernel_error_slot;
  if (e && atomicCAS(&e->set, 0, 1) == 0) {
    copy_message(e->head, int(sizeof e->head), head);
    copy_message(e->tail, int(sizeof e->tail), tail);
    e->has_value = has_value ? 1 : 0;
    e->value = value;
    __threadfence_system();
  }
}
#endif
#endif
}  // namespace detail

// Error(msg) on the CPU; on the GPU the message is recorded, the thread ends here (PTX exit: like the CPU's throw,
// nothing after the call runs, at any call depth) and the launch throws the Error.
#if defined(CPPMPAS_DEVICE_CODE)
__device__ inline void end_thread() {
  asm volatile("exit;");
  __builtin_unreachable();
}
#endif
CPPMPAS_HD inline void kernel_fail(const char* msg) {
#if defined(CPPMPAS_DEVICE_CODE)
  detail::record_kernel_error(msg, false, 0, "");
  end_thread();
#else
  detail::throw_kernel_error(msg, false, 0, "");
#endif
}
CPPMPAS_HD inline void kernel_fail(const char* head, long value, const char* tail) {
#if defined(CPPMPAS_DEVICE_CODE)
  detail::record_kernel_error(head, true, value, tail);
  end_thread();
#else
  detail::throw_kernel_error(head, true, value, tail);
#endif
}

// ---- device runtime (CUDA build; the CPU build has none) ----
#if defined(CPPMPAS_USE_CUDA)
namespace gpu {
// Exit status of a GPU executable when the machine has no CUDA device: CTest's SKIP_RETURN_CODE.
inline constexpr int kNoDeviceExit = 77;
// Selects the device (0 on one rank; on several, the rank's number on its node modulo the node's devices,
// par::Comm::local_rank) and sets the kernel error slot. false, with the reason, only when the machine has no CUDA device
// (cudaErrorNoDevice or a count of 0, core/gpu_probe.hpp); any other CUDA error (a driver older than the runtime, an
// initialisation error, no memory) throws Error with the runtime's message.
bool init(std::string& why_not);
// init() before a launch: every launch has the kernel error slot (Error when there is no usable device)
void ensure_ready();
// the ranks of this node that run on this process's device, this one included (core/gpu_budget.hpp
// ranks_on_device; 1 for cppmpas_gpu). With more than one, each rank keeps to its share of the device's memory
// (gpu_budget.hpp device_share) and the kernels with large frames keep their arrays in the column work buffer
// (core/column_work.hpp column_store_for)
int ranks_sharing_device();
// "rank r: device memory: ..." one line: the ranks on the device, the share, the column budget, the largest column
// work buffer, the column launches and how many were chunked, the stack reservation (bytes per thread, MiB in all)
std::string memory_report();
// "NVIDIA GeForce ..., compute capability 12.0, driver 13.x (CUDA driver API), runtime 13.1, ..."
std::string describe();
void* managed_alloc(std::size_t bytes);  // cudaMallocManaged; Error when the device memory is short
void managed_free(void* p) noexcept;
// true when a kernel may read p: managed or device memory (cudaPointerGetAttributes). false for null and for host
// memory (a std::vector's block, a static array), which a kernel reads as an invalid address.
bool device_visible(const void* p) noexcept;
// Error "<what>: ... not device memory" unless device_visible(p): the host's check of a kernel's arrays before its
// launch, so an array left in host memory is an Error naming it instead of a fault inside the kernel
void require_device_visible(const void* p, const char* what);
// The process's cache of managed blocks (core/field.hpp ManagedVector): managed_take returns a block of at least
// bytes, a cached one of the same size class when there is one, else a new one (managed_alloc; the cache is freed
// first when the new block would not fit the device beside it); managed_give puts it back in the cache. Error as
// managed_alloc.
// A block given back inside an AsyncRegion may still be read or written by a launch queued in the region. Until the
// region ends, only managed_take hands it out again, for an array whose first values are written on the device
// (cudaMemsetAsync, a fill kernel, cudaMemcpy: on the one stream, after those launches); managed_take_host, for an
// array whose first values the host writes (core/field.hpp: an element type set on the host, a fill value larger than
// a kernel parameter), takes a block given back before the region began, or a new one.
void* managed_take(std::size_t bytes);
void* managed_take_host(std::size_t bytes);
void managed_give(void* p, std::size_t bytes) noexcept;
// bytes zero on the device (cudaMemsetAsync on the one stream the launches use), and a copy between managed blocks
// (cudaMemcpy). Each is checked as a launch (after_launch): outside an AsyncRegion it returns after the device ran
// it, so the host may read the bytes next; inside one the zeroing is queued after the region's launches and the host
// has not waited for it (it neither reads nor writes the block before a synchronize: a host write would be zeroed
// after it). The copy may wait for the device or not, as the driver does it; the host treats it as the zeroing.
void managed_zero(void* p, std::size_t bytes);
void managed_copy(void* dst, const void* src, std::size_t bytes);
// the device's free memory (cudaMemGetInfo) plus the managed cache's unused blocks; 0 when it cannot be read
std::size_t device_free_bytes();
// cudaMemAdviseSetReadMostly on a managed range: a host read no longer moves its pages away from the device (each
// side keeps a copy until one writes). A hint only: every read and write sees the same bytes as without it.
void advise_read_mostly(const void* p, std::size_t bytes) noexcept;
// After every launch: wait for the device (managed memory is then the host's again: the GPUs this build targets
// may have no concurrent managed access), and throw Error for a launch failure or a kernel_fail.
void after_launch(const char* what);
// Wait for the device and throw Error for a failed launch or a kernel_fail (after_launch without the launch check).
void synchronize(const char* what);
// Wait for the device and throw nothing: a launch's failure or kernel_fail stays recorded for the next synchronize
// (an AsyncRegion's end). For a destructor that waits (core/timers.cpp), which must not take that Error away.
void wait_idle() noexcept;
// true when the device has concurrent managed access (cudaDevAttrConcurrentManagedAccess): only then may the host
// touch managed memory while a launch runs, and only then does an AsyncRegion leave its launches queued
bool concurrent_managed_access();
// A stretch of the host code in which nothing on the host reads or writes an array a launch may use: only launches,
// allocations from the managed cache (core/field.hpp, set on the device) and host scalars. Inside it after_launch
// checks the launch but does not wait for the device, so the launches queue on the one CUDA stream and run in the
// order the host issued them, as they did one at a time. The region waits for the device when it ends (end(), or the
// destructor) and throws there the Error of a failed launch or of a kernel_fail in it: the first such Error, as
// before, now raised at the end of the region instead of after its launch; no host code reads an array before. The
// regions nest; only the outermost waits.
// A host statement in a region that reads what a launch of the region writes (a size, a count, a flag the host
// branches on) calls synchronize first: the launch has otherwise not run yet when another process delays the device
// (a shared GPU), and the host reads what the block held before.
// CPPMPAS_ASYNC_DELAY=us (a test of the regions): the device waits us microseconds at the start of every region and
// after every wait for the device inside one, before the launches that follow, so such a host statement without its
// synchronize reads the block before the launch, as on a shared GPU. 0 or unset: no wait. The order of the launches
// and every value are unchanged.
// On a device without concurrent managed access (concurrent_managed_access() false: Windows WDDM, WSL, GPUs before
// Pascal) the host may not touch any managed array while any launch runs, also one no launch uses (the access
// faults), and the host statements of a region (the drivers' arguments, mesh and init data, the managed cache's
// lists) do. There a region is not opened: every launch in it waits for the device, as outside a region, and nothing
// else changes (the same launches in the same order, the same values; the Error of a kernel_fail at its launch).
class AsyncRegion {
 public:
  explicit AsyncRegion(const char* what);
  ~AsyncRegion() noexcept(false);
  void end();
  AsyncRegion(const AsyncRegion&) = delete;
  AsyncRegion& operator=(const AsyncRegion&) = delete;

 private:
  const char* what_;
  int uncaught_;
  bool open_;
};
// NVTX ranges for a profiler (nsys): no effect on the device or the arrays; core/timers.hpp marks its regions.
void range_push(const char* name) noexcept;
void range_pop() noexcept;
// Before the first launch of a kernel: raise the device's stack limit to the kernel's local memory when it is larger,
// never lowering it (CPPWRF 7fac5bf backend.cpp:384-428 reserve_local_memory), so a kernel with column work arrays
// does not fail at launch; Error when the device cannot reserve it.
void reserve_local_memory(const void* kernel, const char* kernel_type);
}  // namespace gpu
#else
namespace gpu {
// the CPU build runs every loop when it is called: nothing to wait for
class AsyncRegion {
 public:
  explicit AsyncRegion(const char*) {}
  void end() {}
};
}  // namespace gpu
#endif

#if defined(CPPMPAS_USE_CUDA) && defined(CPPMPAS_GPUCC)
namespace detail {
template <class K> __global__ void kfor(K k, int first, int last) {
  const long i = long(first) + long(blockIdx.x) * long(blockDim.x) + long(threadIdx.x);
  if (i <= long(last)) k(int(i));
}
template <class K> __global__ void kfor_n(K k, std::size_t n) {
  const std::size_t i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n) k(i);
}
template <class K> __global__ void kserial(K k) { k(); }
// once per kernel and process; an Error leaves it to the next launch
template <class Kern> void reserve_once(Kern* kernel) {
  gpu::ensure_ready();
  static const bool done =
      (gpu::reserve_local_memory(reinterpret_cast<const void*>(kernel), typeid(Kern).name()), true);
  (void)done;
}
inline constexpr int kBlock = 128;
}  // namespace detail

// k(i) for i = first..last (inclusive, MPAS 1-based element indices), elements independent: one GPU thread each.
template <class K> void parallel_for(int first, int last, const K& k) {
  if (last < first) return;
  detail::reserve_once(&detail::kfor<K>);
  const long n = long(last) - long(first) + 1;
  detail::kfor<K><<<unsigned((n + detail::kBlock - 1) / detail::kBlock), detail::kBlock>>>(k, first, last);
  gpu::after_launch("parallel_for");
}
// k(i) for i = 0..n-1 over the elements of a whole array (garbage element included), elements independent.
template <class K> void parallel_for_n(std::size_t n, const K& k) {
  if (n == 0) return;
  detail::reserve_once(&detail::kfor_n<K>);
  detail::kfor_n<K><<<unsigned((n + detail::kBlock - 1) / detail::kBlock), detail::kBlock>>>(k, n);
  gpu::after_launch("parallel_for_n");
}
namespace detail {
template <class K> __global__ void kfor_levels(K k, int first, long nelem, int nk) {
  const long t = long(blockIdx.x) * long(blockDim.x) + long(threadIdx.x);
  if (t >= nelem * long(nk)) return;
  k(first + int(t / nk), 1 + int(t % nk));
}
}  // namespace detail
// k(i, lev) for i = first..last and lev = 1..nk: a loop over elements with an inner loop over levels whose levels are
// independent (no level reads what another level of the loop writes, and nothing is carried from one level to the
// next), one GPU thread per (element, level). The levels of an element are consecutive threads, so a warp reads
// a(k, i) .. a(k + 31, i): MPAS's level-fastest arrays are read and written coalesced. Each (element, level) runs the
// same statements on the same operands as in the element's own level loop.
template <class K> void parallel_for_levels(int first, int last, int nk, const K& k) {
  if (last < first || nk < 1) return;
  detail::reserve_once(&detail::kfor_levels<K>);
  const long n = (long(last) - long(first) + 1) * long(nk);
  detail::kfor_levels<K><<<unsigned((n + detail::kBlock - 1) / detail::kBlock), detail::kBlock>>>(k, first,
                                                                                               long(last) - long(first) + 1, nk);
  gpu::after_launch("parallel_for_levels");
}
// k() once, on one GPU thread: a loop MPAS runs as one sequence (a carried dependence or a global order).
template <class K> void serial(const K& k) {
  detail::reserve_once(&detail::kserial<K>);
  detail::kserial<K><<<1, 1>>>(k);
  gpu::after_launch("serial");
}
#else
// k(i) for i = first..last (inclusive, MPAS 1-based element indices), elements independent.
// With OpenMP a kernel_fail (an exception) must not leave the parallel region: the first one is kept and rethrown.
template <class I, class K> void cpu_for(I first, I end, const K& k) {
#if defined(_OPENMP)
  std::exception_ptr err;
#pragma omp parallel for schedule(static)
  for (I i = first; i < end; ++i) {
    try {
      k(i);
    } catch (...) {
#pragma omp critical(cppmpas_kernel_fail)
      if (!err) err = std::current_exception();
    }
  }
  if (err) std::rethrow_exception(err);
#else
  for (I i = first; i < end; ++i) k(i);
#endif
}
template <class K> void parallel_for(int first, int last, const K& k) {
  if (last >= first) cpu_for<long>(long(first), long(last) + 1, [&](long i) { k(int(i)); });
}
template <class K> void parallel_for_n(std::size_t n, const K& k) { cpu_for<std::size_t>(0, n, k); }
template <class K> void serial(const K& k) { k(); }
// k(i, lev) for i = first..last, lev = 1..nk (the GPU's thread per element and level): the element loop, then the levels
template <class K> void parallel_for_levels(int first, int last, int nk, const K& k) {
  if (last >= first && nk >= 1)
    cpu_for<long>(long(first), long(last) + 1, [&](long i) {
      for (int lev = 1; lev <= nk; ++lev) k(int(i), lev);
    });
}
#endif

// Work array of a kernel, in place of MPAS's automatic arrays (std::vector on the CPU before): a[0..n-1] zero-filled
// as std::vector<T>(n) is.
// - CUDA build: the thread's own, capacity N (local memory). The host checks n <= N first (fits_column, the RBF's
//   maxEdges, the scalar count); a larger n is a kernel_fail, which ends the thread before the array is used.
// - CPU build: up to N elements in place, a larger n on the heap. The callers' checks (fits_column, the RBF's
//   maxEdges and pointCount, the scalar count) refuse the same inputs on both builds, so the two builds take the same
//   inputs and give the same bits or the same Error.
#if defined(CPPMPAS_USE_CUDA)
template <class T, int N> struct LocalArray {
  T v[N];
  int n_;
  CPPMPAS_HD explicit LocalArray(int n) : n_(n < 0 ? 0 : n) {
    if (n_ > N) kernel_fail("a kernel work array is larger than its capacity");
    for (int i = 0; i < n_; ++i) v[i] = T{};
  }
  CPPMPAS_HD T& operator[](int i) { return v[i]; }
  CPPMPAS_HD const T& operator[](int i) const { return v[i]; }
  CPPMPAS_HD T* data() { return v; }
  CPPMPAS_HD T* begin() { return v; }
  CPPMPAS_HD T* end() { return v + n_; }
  CPPMPAS_HD int size() const { return n_; }
};
#else
template <class T, int N> struct LocalArray {
  T small_[N];
  std::vector<T> big_;
  T* v;
  int n_;
  explicit LocalArray(int n) : n_(n < 0 ? 0 : n) {
    if (n_ > N) {
      big_.assign(static_cast<std::size_t>(n_), T{});
      v = big_.data();
    } else {
      v = small_;
      for (int i = 0; i < n_; ++i) v[i] = T{};
    }
  }
  LocalArray(const LocalArray& o) : big_(o.big_), n_(o.n_) {
    if (n_ > N) {
      v = big_.data();
    } else {
      v = small_;
      for (int i = 0; i < n_; ++i) v[i] = o.v[i];
    }
  }
  LocalArray& operator=(const LocalArray&) = delete;
  T& operator[](int i) { return v[i]; }
  const T& operator[](int i) const { return v[i]; }
  T* data() { return v; }
  T* begin() { return v; }
  T* end() { return v + n_; }
  int size() const { return n_; }
};
#endif
// the capacity of the GPU's vertical work arrays: nVertLevels + 2 elements (index 0 unused, 1..nVertLevels+1)
inline constexpr int kMaxColumn = 258;
template <class T> using Column = LocalArray<T, kMaxColumn>;
// Error naming the routine unless a column of nVertLevels levels (nVertLevels + 2 elements) fits a Column: on both
// builds (no case above 256 levels is verified on either; the GPU's work arrays end there).
void fits_column(int nVertLevels, const char* routine);

}  // namespace cppmpas
