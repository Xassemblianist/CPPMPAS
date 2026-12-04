// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Work arrays of a column kernel (one thread per column) in device memory instead of the thread's stack.
//
// The CUDA driver reserves a kernel's stack frame for every thread the GPU can hold at once (SMs x threads per SM,
// e.g. 108 x 2048 on an A100), whatever the launch: MYNN's column (bl_mynn.hpp, about 210 KB of level arrays)
// would reserve 46 GB there, Thompson's 120 KB and Grell-Freitas' 100 KB about half of that. With the macros below
// the arrays of a column live in one device buffer sized for the launch's columns only: column i owns the bytes
// [base + (i - first) bpc, base + (i - first + 1) bpc), and its arrays follow one another there, in the order the
// routine declares them, each from an 8-byte boundary. Only the storage moves: the same arrays hold the same
// values, every statement and its order are unchanged, and the CPU build (and the host pass of a CUDA build)
// declares the local arrays as before.
//
// After CPPWRF da6a672 src/core/column_work.hpp (ColumnWork / ColumnSlots, the X(type, name, n) declaration
// macros and a cursor passed down to the routines that have arrays of their own; SHARED_WITH_CPPWRF.md). CPPMPAS
// parameter: a column's arrays are contiguous (CPPWRF interleaves the 32 threads of a warp), so a routine keeps its
// `const real*` parameters and the device arrays are plain pointers.
//
// Writing a kernel:
//   column_for(its, ite, kWorkBytes, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
//     CPPMPAS_COLUMN_SLOTS(work, i)                 // once, the column's cursor (cppmpas_cw_)
//     CPPMPAS_COLUMN_ARRAY(real, a, KM)             // real a[KM];   (uninitialised, as the local array)
//     CPPMPAS_COLUMN_ARRAY0(real, b, KM)            // real b[KM] = {};
//     CPPMPAS_COLUMN_ARRAY2(real, c, KM, NUP + 1)   // real c[KM][NUP + 1];
//     CPPMPAS_COLUMN_OBJECT(Type, s)                // Type s;   (default-initialised)
//     helper(..., cppmpas_cw_);                     // a routine with arrays: last parameter CPPMPAS_COLUMN_CURSOR
//   });
// The cursor is passed by value: a routine's arrays follow its caller's and are free again when it returns (a
// stack). kWorkBytes is a bound of the bytes a column takes on its deepest call path (each array rounded up to 8
// bytes); a column whose arrays do not fit is a kernel_fail (an Error), never a write past its bytes. A
// declaration inside a loop body would take new bytes in every iteration: the macros are used at function scope
// or in blocks that run once per call.
#include <cstddef>
#include <new>
#include <string>
#include <type_traits>

#include "core/backend.hpp"

namespace cppmpas {

// One launch's buffer: column i at base + (i - first) * bpc (bpc bytes, a multiple of 8). Empty on the CPU.
// ncols > 0: the launch's columns interleaved (column_for_levels): the buffer is bpc / 8 rows of ncols 8-byte slots,
// column i owns slot (i - first) of every row.
struct ColumnWork {
  char* base = nullptr;
  std::size_t bpc = 0;
  int first = 0;
  int ncols = 0;
};

// A level array of a column kernel with interleaved columns (CPPMPAS_COLUMN_LEVELS): element k at b + k * s. In the
// interleaved buffer s is a row (ncols slots of 8 bytes), so the threads of a warp, consecutive columns, read and
// write consecutive slots of one row; elsewhere (the CPU build, the host pass, a plain T* argument) s = sizeof(T)
// and the array is contiguous. Only the storage differs: element k holds the same value either way.
template <class T> struct ColRef {
  char* b;
  std::ptrdiff_t s;
  CPPMPAS_HD ColRef(char* b_, std::ptrdiff_t s_) : b(b_), s(s_) {}
  CPPMPAS_HD ColRef(T* p) : b(reinterpret_cast<char*>(const_cast<std::remove_const_t<T>*>(p))), s(std::ptrdiff_t(sizeof(T))) {}
  template <class U, class = std::enable_if_t<std::is_same_v<const U, T> && !std::is_same_v<U, T>>>
  CPPMPAS_HD ColRef(const ColRef<U>& o) : b(o.b), s(o.s) {}
  CPPMPAS_HD T& operator[](long k) const { return *reinterpret_cast<T*>(b + std::ptrdiff_t(k) * s); }
};

// the bytes of n elements of T in the buffer: rounded up to 8, so every array starts aligned
constexpr std::size_t column_bytes(std::size_t n, std::size_t size) { return (n * size + 7) / 8 * 8; }
template <class T>
constexpr std::size_t column_bytes(std::size_t n) {
  return column_bytes(n, sizeof(T));
}

// a column's cursor: the next free byte of its bytes and their end
class ColumnSlots {
 public:
  CPPMPAS_HD ColumnSlots() : p_(nullptr), end_(nullptr) {}  // a host caller's (local arrays only)
  CPPMPAS_HD ColumnSlots(const ColumnWork& w, int i) : p_(nullptr), end_(nullptr) {
    if (w.base && w.ncols > 0) {
      p_ = w.base + std::size_t(i - w.first) * 8;
      rstride_ = std::ptrdiff_t(w.ncols) * 8;
      rows_ = w.bpc / 8;
    } else if (w.base) {
      p_ = w.base + std::size_t(i - w.first) * w.bpc;
      end_ = p_ + w.bpc;
    }
  }
  template <class T>
  CPPMPAS_HD T* take(std::size_t n) {
    const std::size_t b = column_bytes<T>(n);
    if (p_ == nullptr || rstride_ != 0 || b > std::size_t(end_ - p_))
      kernel_fail("a column kernel's work arrays do not fit its bytes in the column work buffer");
    T* r = reinterpret_cast<T*>(p_);
    p_ += b;
    return r;
  }
  // n elements of a level array, one row each (interleaved columns); in a contiguous buffer the bytes of take<T>
  template <class T>
  CPPMPAS_HD ColRef<T> take_levels(std::size_t n) {
    static_assert(sizeof(T) <= 8, "a level array's element fits a row slot");
    if (rstride_ == 0) return ColRef<T>(take<T>(n));
    if (p_ == nullptr || n > rows_ - row_)
      kernel_fail("a column kernel's work arrays do not fit its bytes in the column work buffer");
    const ColRef<T> r(p_ + std::ptrdiff_t(row_) * rstride_, rstride_);
    row_ += n;
    return r;
  }

 private:
  char* p_;
  char* end_;
  std::ptrdiff_t rstride_ = 0;  // interleaved: the bytes of a row
  std::size_t rows_ = 0, row_ = 0;
};

#if defined(CPPMPAS_DEVICE_CODE)
#define CPPMPAS_COLUMN_ARRAY(T, name, n) T* const name = cppmpas_cw_.take<T>(std::size_t(n));
#define CPPMPAS_COLUMN_ARRAY0(T, name, n)                                          \
  T* const name = cppmpas_cw_.take<T>(std::size_t(n));                             \
  for (int cppmpas_cw_k_ = 0; cppmpas_cw_k_ < int(n); ++cppmpas_cw_k_) name[cppmpas_cw_k_] = T();
#define CPPMPAS_COLUMN_ARRAY2(T, name, n1, n2) \
  T(*const name)[n2] = reinterpret_cast<T(*)[n2]>(cppmpas_cw_.take<T>(std::size_t(n1) * std::size_t(n2)));
#define CPPMPAS_COLUMN_OBJECT(T, name) T& name = *::new (cppmpas_cw_.take<T>(1)) T;
#define CPPMPAS_COLUMN_LEVELS(T, name, n) const ::cppmpas::ColRef<T> name = cppmpas_cw_.take_levels<T>(std::size_t(n));
#else
#define CPPMPAS_COLUMN_ARRAY(T, name, n) T name[n];
#define CPPMPAS_COLUMN_ARRAY0(T, name, n) T name[n] = {};
#define CPPMPAS_COLUMN_ARRAY2(T, name, n1, n2) T name[n1][n2];
#define CPPMPAS_COLUMN_OBJECT(T, name) T name;
#define CPPMPAS_COLUMN_LEVELS(T, name, n) \
  T name##_cw_[n];                        \
  const ::cppmpas::ColRef<T> name(reinterpret_cast<char*>(name##_cw_), std::ptrdiff_t(sizeof(T)));
#endif
// the bytes of an X(T, name, n) list's arrays in the buffer: 0 LIST(CPPMPAS_COLUMN_BYTES)
#define CPPMPAS_COLUMN_BYTES(T, name, n) +::cppmpas::column_bytes<T>(std::size_t(n))
// the column's cursor, once in the kernel
#define CPPMPAS_COLUMN_SLOTS(work, i) [[maybe_unused]] ::cppmpas::ColumnSlots cppmpas_cw_((work), (i));
// the last parameter of a routine with column arrays of its own (the caller passes its cppmpas_cw_)
#define CPPMPAS_COLUMN_CURSOR [[maybe_unused]] ::cppmpas::ColumnSlots cppmpas_cw_

// Storage chosen at compile time, for the kernels whose local arrays are the largest frames of a run (WSM6, YSU, the
// GWDO, the WSM6 reflectivity, the scalar transport, the convective diagnostics). The CUDA driver reserves the
// largest frame of a process's kernels for every thread the device can hold (WSM6: 49216 bytes x 108 x 2048 threads
// = 10382 MiB on an A100) and never gives it back, in every process: several ranks on one device each hold it. These
// kernels are instantiated twice: InBuffer = false declares the arrays as the routine always did (the thread's own
// arrays: local memory on the device, the stack on the CPU), InBuffer = true takes the same arrays from the
// column's bytes in the column work buffer, whose size follows the launch's columns and the process's budget
// (core/gpu_budget.hpp). column_store_in_buffer() chooses: one process on its device runs the local arrays, as
// before. Only the storage differs: the same arrays hold the same values, every statement and its order are
// unchanged. Both instantiations compile on both builds (CPPMPAS_COLUMN_BUDGET_MIB runs the buffer on the CPU too).
//   CPPMPAS_COLUMN_ARRAY_IN(B, T, name, n)        T name[n];  (uninitialised)
//   CPPMPAS_COLUMN_ARRAY2_IN(B, T, name, n1, n2)  T name[n1][n2];
//   CPPMPAS_COLUMN_OBJECT_IN(B, T, name)          T name;  (default-initialised)
//   CPPMPAS_COLUMN_LOCAL_IN(B, T, N, name, n)     LocalArray<T, N> name(n);  (n <= N elements, value-initialised)
// A block that runs more than once per column (a loop body) and declares arrays starts with
// CPPMPAS_COLUMN_RESET(mark) after a CPPMPAS_COLUMN_MARK(mark) before the loop: each pass takes the same bytes again,
// as a stack frame reuses its slots.
template <bool InBuffer, class T, std::size_t N>
struct ColumnStore {
  T a[N];
  CPPMPAS_HD explicit ColumnStore(ColumnSlots&) {}
  CPPMPAS_HD T* get() { return a; }
};
template <class T, std::size_t N>
struct ColumnStore<true, T, N> {
  T* a;
  CPPMPAS_HD explicit ColumnStore(ColumnSlots& c) : a(c.take<T>(N)) {}
  CPPMPAS_HD T* get() { return a; }
};
template <bool InBuffer, class T>
CPPMPAS_HD inline T* column_construct(T* p) {
  if constexpr (InBuffer)
    return ::new (p) T;
  else
    return p;
}
// LocalArray<T, N> (core/backend.hpp) with its n elements in the column's bytes: the same refusal of n > N, the same
// value-initialisation
template <bool InBuffer, class T, int N>
struct ColumnLocal : LocalArray<T, N> {
  CPPMPAS_HD ColumnLocal(ColumnSlots&, int n) : LocalArray<T, N>(n) {}
};
template <class T, int N>
struct ColumnLocal<true, T, N> {
  T* v;
  int n_;
  CPPMPAS_HD ColumnLocal(ColumnSlots& c, int n) : v(nullptr), n_(n < 0 ? 0 : n) {
    if (n_ > N) kernel_fail("a kernel work array is larger than its capacity");
    v = c.take<T>(std::size_t(n_));
    for (int i = 0; i < n_; ++i) v[i] = T{};
  }
  CPPMPAS_HD T& operator[](int i) { return v[i]; }
  CPPMPAS_HD const T& operator[](int i) const { return v[i]; }
  CPPMPAS_HD T* data() { return v; }
  CPPMPAS_HD T* begin() { return v; }
  CPPMPAS_HD T* end() { return v + n_; }
  CPPMPAS_HD int size() const { return n_; }
};
#define CPPMPAS_COLUMN_ARRAY_IN(B, T, name, n)                                     \
  ::cppmpas::ColumnStore<(B), T, std::size_t(n)> name##_cs_(cppmpas_cw_); \
  T* const name = name##_cs_.get();
#define CPPMPAS_COLUMN_ARRAY2_IN(B, T, name, n1, n2)                                                  \
  ::cppmpas::ColumnStore<(B), T, std::size_t(n1) * std::size_t(n2)> name##_cs_(cppmpas_cw_); \
  T(*const name)[n2] = reinterpret_cast<T(*)[n2]>(name##_cs_.get());
#define CPPMPAS_COLUMN_OBJECT_IN(B, T, name)                    \
  ::cppmpas::ColumnStore<(B), T, 1> name##_cs_(cppmpas_cw_); \
  T& name = *::cppmpas::column_construct<(B)>(name##_cs_.get());
#define CPPMPAS_COLUMN_LOCAL_IN(B, T, N, name, n) ::cppmpas::ColumnLocal<(B), T, (N)> name(cppmpas_cw_, (n));
#define CPPMPAS_COLUMN_MARK(mark) [[maybe_unused]] const ::cppmpas::ColumnSlots mark = cppmpas_cw_;
#define CPPMPAS_COLUMN_RESET(mark) [[maybe_unused]] ::cppmpas::ColumnSlots cppmpas_cw_ = (mark);

// CPPMPAS_COLUMN_BUDGET_MIB=n (n > 0): at most n MiB of column work buffer in this process, and the kernels of
// column_store_for keep their arrays in the buffer (a test of the chunked launches and of the buffer storage on any
// GPU, and on the CPU); unset or empty: 0, no budget of its own. Anything else is an Error.
std::size_t column_budget_bytes();
// column_store_for's choice: the buffer when several ranks share this process's device (CUDA build) or a budget is
// set (both builds); else the kernels' local arrays
bool column_store_in_buffer();
// the column launches of this process (column_for, column_for_levels, column_store_for with the buffer): calls,
// calls in more than one launch, launches, and the largest buffer they had
struct ColumnStats {
  std::size_t calls = 0, chunked = 0, launches = 0, buffer = 0;
};
ColumnStats column_stats();
void note_column_launches(std::size_t launches, std::size_t buffer);
// "rank r: column work: column budget .. MiB, column work buffer .. MiB, k of n column calls chunked (m launches),
// buffer storage yes|no" (the CPU build's; the CUDA build's gpu::memory_report adds the device)
std::string column_report();
namespace detail {
// the CPU build's column work buffer (column_store_for with the buffer): grown, never shrunk; its size follows
// core/gpu_budget.hpp column_buffer_bytes with the budget of CPPMPAS_COLUMN_BUDGET_MIB
char* host_column_buffer(std::size_t bytes, std::size_t min_bytes, std::size_t* have);
}  // namespace detail

#if defined(CPPMPAS_USE_CUDA)
namespace gpu {
// The process's column work buffer (device memory, cudaMalloc): at least bytes long when it can be, grown (never
// shrunk) outside a launch. Returns the buffer and its size; Error when not even min_bytes can be allocated.
char* column_work_buffer(std::size_t bytes, std::size_t min_bytes, std::size_t* have);
// CPPMPAS_COLUMN_CHUNK=n: at most n columns per launch (tests of the chunked launches); 0: no limit
std::size_t column_chunk_limit();
}  // namespace gpu
#endif

#if defined(CPPMPAS_USE_CUDA) && defined(CPPMPAS_GPUCC)
namespace detail {
template <class K>
struct ColumnLaunch {
  K k;
  ColumnWork w;
  __device__ void operator()(int i) const { k(i, w); }
};
}  // namespace detail
// k(i, work) for i = first..last, one GPU thread per column, with bytes_per_col bytes of the work buffer per
// column: one launch when the buffer holds every column, else launches of as many columns as it holds (every column
// is computed by itself, so the chunks change no value).
template <class K>
void column_for(int first, int last, std::size_t bytes_per_col, const K& k) {
  if (last < first) return;
  const std::size_t bpc = column_bytes(bytes_per_col > 0 ? bytes_per_col : 1, 1);
  const std::size_t n = std::size_t(long(last) - long(first) + 1);
  std::size_t have = 0;
  char* buf = gpu::column_work_buffer(n * bpc, bpc, &have);
  std::size_t cols = have / bpc < n ? have / bpc : n;
  const std::size_t lim = gpu::column_chunk_limit();
  if (lim > 0 && cols > lim) cols = lim;
  std::size_t launches = 0;
  for (long c0 = first; c0 <= long(last); c0 += long(cols)) {
    const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);
    parallel_for(int(c0), int(c1), detail::ColumnLaunch<K>{k, ColumnWork{buf, bpc, int(c0)}});
    ++launches;
  }
  note_column_launches(launches, have);
}
// column_for with the columns of each launch interleaved (ColumnWork::ncols), for kernels whose arrays are all
// CPPMPAS_COLUMN_LEVELS: rows_per_col rows of 8 bytes per column
template <class K>
void column_for_levels(int first, int last, std::size_t rows_per_col, const K& k) {
  if (last < first) return;
  const std::size_t bpc = (rows_per_col > 0 ? rows_per_col : 1) * 8;
  const std::size_t n = std::size_t(long(last) - long(first) + 1);
  std::size_t have = 0;
  char* buf = gpu::column_work_buffer(n * bpc, bpc, &have);
  std::size_t cols = have / bpc < n ? have / bpc : n;
  const std::size_t lim = gpu::column_chunk_limit();
  if (lim > 0 && cols > lim) cols = lim;
  std::size_t launches = 0;
  for (long c0 = first; c0 <= long(last); c0 += long(cols)) {
    const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);
    parallel_for(int(c0), int(c1), detail::ColumnLaunch<K>{k, ColumnWork{buf, bpc, int(c0), int(c1 - c0 + 1)}});
    ++launches;
  }
  note_column_launches(launches, have);
}
// column_store_for (above): the local arrays, one launch over every column (ColumnWork{}: no buffer); the buffer,
// column_for's launches
template <bool InBuffer, class K>
void column_store_for(int first, int last, std::size_t bytes_per_col, const K& k) {
  if constexpr (InBuffer)
    column_for(first, last, bytes_per_col, k);
  else if (last >= first)
    parallel_for(first, last, detail::ColumnLaunch<K>{k, ColumnWork{}});
}
#else
template <class K>
void column_for(int first, int last, std::size_t bytes_per_col, const K& k) {
  (void)bytes_per_col;
  parallel_for(first, last, [&](int i) { k(i, ColumnWork{}); });
}
template <class K>
void column_for_levels(int first, int last, std::size_t rows_per_col, const K& k) {
  (void)rows_per_col;
  parallel_for(first, last, [&](int i) { k(i, ColumnWork{}); });
}
// column_store_for (above) on the CPU: the local arrays, k(i, ColumnWork{}) for every column; the buffer, a host
// buffer of bytes_per_col bytes per column (detail::host_column_buffer) and launches of as many columns as it holds,
// as the device's column_for
template <bool InBuffer, class K>
void column_store_for(int first, int last, std::size_t bytes_per_col, const K& k) {
  if (last < first) return;
  if constexpr (!InBuffer) {
    (void)bytes_per_col;
    parallel_for(first, last, [&](int i) { k(i, ColumnWork{}); });
  } else {
    const std::size_t bpc = column_bytes(bytes_per_col > 0 ? bytes_per_col : 1, 1);
    const std::size_t n = std::size_t(long(last) - long(first) + 1);
    std::size_t have = 0;
    char* buf = detail::host_column_buffer(n * bpc, bpc, &have);
    const std::size_t cols = have / bpc < n ? have / bpc : n;
    std::size_t launches = 0;
    for (long c0 = first; c0 <= long(last); c0 += long(cols)) {
      const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);
      const ColumnWork w{buf, bpc, int(c0)};
      parallel_for(int(c0), int(c1), [&](int i) { k(i, w); });
      ++launches;
    }
    note_column_launches(launches, have);
  }
}
#endif

}  // namespace cppmpas
