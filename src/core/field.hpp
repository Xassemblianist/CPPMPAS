// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS arrays as MPAS holds them in memory: Fortran (column-major) order, 1-based indices, and the extents MPAS
// allocates, i.e. one garbage element on every nCells / nEdges / nVertices dimension
// (src/framework/mpas_domain_routines.F:251-265, src/framework/mpas_block_creator.F:1634-1635), so a(k, nCells+1)
// exists exactly as in MPAS. Fresh arrays hold the Registry default value everywhere, garbage element included
// (mpas_block_creator.F:1649, 1680).
#include <array>
#include <cstddef>
#include <cstring>
#include <iterator>
#include <limits>
#include <new>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "core/backend.hpp"
#include "core/error.hpp"

namespace cppmpas {

// Kernel view: trivially copyable, CPPMPAS_HD access, 1-based Fortran indexing. The offset is computed in 64 bits:
// on the NCAR x1.65536002 mesh (nEdges ~ 1.97e8) u(k, iEdge) with nVertLevels = 55 is ~1.1e10 elements in.
template <class T> struct FView {
  T* p = nullptr;
  int e0 = 1, e1 = 1, e2 = 1;  // extents of the first three dimensions
  CPPMPAS_HD std::ptrdiff_t offset(int i, int j = 1, int k = 1, int l = 1) const {
    using D = std::ptrdiff_t;
    return D(i - 1) + D(e0) * (D(j - 1) + D(e1) * (D(k - 1) + D(e2) * D(l - 1)));
  }
  CPPMPAS_HD T& operator()(int i) const { return p[i - 1]; }
  CPPMPAS_HD T& operator()(int i, int j) const { return p[offset(i, j)]; }
  CPPMPAS_HD T& operator()(int i, int j, int k) const { return p[offset(i, j, k)]; }
  CPPMPAS_HD T& operator()(int i, int j, int k, int l) const { return p[offset(i, j, k, l)]; }
  // element i counted from 0 (a work array that was a 0-based std::vector)
  CPPMPAS_HD T& operator[](std::ptrdiff_t i) const { return p[i]; }
  CPPMPAS_HD T* data() const { return p; }
};

// The storage of an FArray: host memory in the CPU build; CUDA managed memory in the CUDA build, so the reader, the
// writer and the host-side checks use the arrays the kernels use, and nothing is copied by hand.
#if defined(CPPMPAS_USE_CUDA)
// CUDA build: a vector of managed memory whose elements are given their first value on the device.
// - The memory comes from the process's cache of managed blocks (gpu::managed_take / managed_give): the drivers'
//   work arrays of every step reuse the blocks of the step before, with no cudaMallocManaged or cudaFree (which waits
//   for the device) per call.
// - A trivial element type is set on the device: value-initialisation (T{}, all bytes zero for such a type) by a
//   memset, a fill value by a kernel. A std::vector set the same values on the host, which moved every page to the
//   host and back to the device on the kernels' first touch. The values are the same bytes; only where they are
//   written changes. Both are checked as a launch (core/backend.hpp after_launch): outside an AsyncRegion they return
//   after the device wrote the values, so the host may read them next; inside one they are queued behind the region's
//   launches, and the host reads or writes the array only after a synchronize.
// - Any other element type is constructed on the host, as std::vector constructs it.
// The interface is the part of std::vector the sources use.
namespace detail {
#if defined(CPPMPAS_GPUCC)
template <class T> __global__ void kfill_value(T* p, std::size_t n, T v) {
  const std::size_t i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n) p[i] = v;
}
#endif
template <class T> inline constexpr bool kDeviceInit =
    std::is_trivially_default_constructible_v<T> && std::is_trivially_copyable_v<T> && std::is_trivially_destructible_v<T>;
}  // namespace detail

template <class T> class ManagedVector {
 public:
  using value_type = T;
  using size_type = std::size_t;
  using iterator = T*;
  using const_iterator = const T*;
  using reference = T&;
  using const_reference = const T&;

  ManagedVector() = default;
  explicit ManagedVector(std::size_t n) { value_init(n); }
  ManagedVector(std::size_t n, const T& v) { fill_init(n, v); }
  template <class It, class = std::enable_if_t<!std::is_integral_v<It>>> ManagedVector(It first, It last) {
    const std::size_t n = static_cast<std::size_t>(std::distance(first, last));
    take(n, true);
    std::size_t i = 0;
    for (; first != last; ++first, ++i) ::new (static_cast<void*>(p_ + i)) T(*first);
  }
  ManagedVector(const ManagedVector& o) {
    take(o.n_, !detail::kDeviceInit<T>);
    if constexpr (detail::kDeviceInit<T>) {
      if (n_) gpu::managed_copy(p_, o.p_, n_ * sizeof(T));
    } else {
      for (std::size_t i = 0; i < n_; ++i) ::new (static_cast<void*>(p_ + i)) T(o.p_[i]);
    }
  }
  ManagedVector(ManagedVector&& o) noexcept { swap(o); }
  ManagedVector& operator=(const ManagedVector& o) {
    if (this != &o) {
      ManagedVector t(o);
      swap(t);
    }
    return *this;
  }
  ManagedVector& operator=(ManagedVector&& o) noexcept {
    if (this != &o) {
      ManagedVector t(std::move(o));
      swap(t);
    }
    return *this;
  }
  ~ManagedVector() { release(); }

  void assign(std::size_t n, const T& v) {
    ManagedVector t(n, v);  // first: if it throws, this vector is unchanged
    swap(t);
  }
  // std::vector::resize(n): the first min(n, size()) elements kept, the others value-initialised
  void resize(std::size_t n) {
    if (n == n_) return;
    ManagedVector t(n);
    const std::size_t keep = n < n_ ? n : n_;
    if constexpr (detail::kDeviceInit<T>) {
      if (keep) gpu::managed_copy(t.p_, p_, keep * sizeof(T));
    } else {
      for (std::size_t i = 0; i < keep; ++i) t.p_[i] = p_[i];
    }
    swap(t);
  }
  void clear() noexcept { release(); }
  void swap(ManagedVector& o) noexcept {
    std::swap(p_, o.p_);
    std::swap(n_, o.n_);
  }
  std::size_t size() const noexcept { return n_; }
  bool empty() const noexcept { return n_ == 0; }
  std::size_t max_size() const noexcept { return std::numeric_limits<std::ptrdiff_t>::max() / sizeof(T); }
  T* data() noexcept { return p_; }
  const T* data() const noexcept { return p_; }
  T& operator[](std::size_t i) { return p_[i]; }
  const T& operator[](std::size_t i) const { return p_[i]; }
  T* begin() noexcept { return p_; }
  T* end() noexcept { return p_ + n_; }
  const T* begin() const noexcept { return p_; }
  const T* end() const noexcept { return p_ + n_; }

 private:
  // host_writes: the host writes the first values (gpu::managed_take_host: no block a launch queued in an open
  // AsyncRegion may still use), else the device does (gpu::managed_take)
  void take(std::size_t n, bool host_writes) {
    if (n > max_size()) throw Error("ManagedVector: the number of elements overflows");
    p_ = n ? static_cast<T*>(host_writes ? gpu::managed_take_host(n * sizeof(T)) : gpu::managed_take(n * sizeof(T)))
           : nullptr;
    n_ = n;
  }
  void value_init(std::size_t n) {
    take(n, !detail::kDeviceInit<T>);
    if constexpr (detail::kDeviceInit<T>) {
      if (n_) gpu::managed_zero(p_, n_ * sizeof(T));
    } else {
      for (std::size_t i = 0; i < n_; ++i) ::new (static_cast<void*>(p_ + i)) T();
    }
  }
  void fill_init(std::size_t n, const T& v) {
    if constexpr (detail::kDeviceInit<T>) {
      unsigned char b[sizeof(T)];
      std::memcpy(b, &v, sizeof(T));
      bool zero = true;
      for (unsigned char c : b) zero = zero && c == 0;
      // the host writes the values of a T larger than a kernel parameter (or of any T without the kernel)
      bool host = !zero;
#if defined(CPPMPAS_GPUCC)
      if constexpr (sizeof(T) <= 256) host = false;
#endif
      take(n, host);
      if (n_ == 0) return;
      if (zero) {
        gpu::managed_zero(p_, n_ * sizeof(T));
        return;
      }
#if defined(CPPMPAS_GPUCC)
      if constexpr (sizeof(T) <= 256) {  // a kernel parameter
        detail::kfill_value<T><<<unsigned((n_ + 255) / 256), 256>>>(p_, n_, v);
        gpu::after_launch("ManagedVector fill");
      } else {
        for (std::size_t i = 0; i < n_; ++i) p_[i] = v;
      }
#else
      for (std::size_t i = 0; i < n_; ++i) p_[i] = v;
#endif
    } else {
      take(n, true);
      for (std::size_t i = 0; i < n_; ++i) ::new (static_cast<void*>(p_ + i)) T(v);
    }
  }
  void release() noexcept {
    if (!p_) return;
    if constexpr (!std::is_trivially_destructible_v<T>)
      for (std::size_t i = 0; i < n_; ++i) p_[i].~T();
    gpu::managed_give(p_, n_ * sizeof(T));
    p_ = nullptr;
    n_ = 0;
  }
  T* p_ = nullptr;
  std::size_t n_ = 0;
};
template <class T> using FStorage = ManagedVector<T>;
#else
template <class T> using FStorage = std::vector<T>;
#endif

template <class T> class FArray {
 public:
  FArray() = default;
  // extents in Fortran order (fastest first), garbage elements included by the caller
  explicit FArray(std::vector<int> extents, T fill = T{}) { allocate(std::move(extents), fill); }
  void allocate(std::vector<int> extents, T fill = T{}) {
    if (extents.empty() || extents.size() > 4) throw Error("FArray: rank must be 1..4");
    std::size_t n = 1;
    for (int e : extents) {
      if (e < 0) throw Error("FArray: negative extent");
      // the bytes, not only the elements: a vector holds at most max_size() elements (PTRDIFF_MAX / sizeof(T))
      if (e != 0 && n > data_.max_size() / static_cast<std::size_t>(e))
        throw Error("FArray: the number of elements overflows");
      n *= static_cast<std::size_t>(e);
    }
    data_.assign(n, fill);  // first: if it throws (std::bad_alloc), the array keeps its old extents and data
    ext_ = std::move(extents);
  }
  int rank() const { return static_cast<int>(ext_.size()); }
  int extent(int d) const {  // d is 0-based
    if (d < 0) throw Error("FArray: negative dimension index");
    return d < rank() ? ext_[d] : 1;
  }
  const std::vector<int>& extents() const { return ext_; }
  std::size_t size() const { return data_.size(); }
  bool allocated() const { return !ext_.empty(); }
  T* data() { return data_.data(); }
  const T* data() const { return data_.data(); }
  T& operator()(int i) { return data_[i - 1]; }
  const T& operator()(int i) const { return data_[i - 1]; }
  T& operator()(int i, int j) { return data_[off(i, j, 1, 1)]; }
  const T& operator()(int i, int j) const { return data_[off(i, j, 1, 1)]; }
  T& operator()(int i, int j, int k) { return data_[off(i, j, k, 1)]; }
  const T& operator()(int i, int j, int k) const { return data_[off(i, j, k, 1)]; }
  T& operator()(int i, int j, int k, int l) { return data_[off(i, j, k, l)]; }
  const T& operator()(int i, int j, int k, int l) const { return data_[off(i, j, k, l)]; }
  FView<T> view() { return FView<T>{data_.data(), extent(0), extent(1), extent(2)}; }
  FView<const T> view() const { return FView<const T>{data_.data(), extent(0), extent(1), extent(2)}; }
  FView<const T> cview() const { return view(); }  // read-only, also of an array the caller may write

 private:
  std::size_t off(int i, int j, int k, int l) const {
    const std::size_t e0 = extent(0), e1 = extent(1), e2 = extent(2);
    return static_cast<std::size_t>(i - 1) +
           e0 * (static_cast<std::size_t>(j - 1) + e1 * (static_cast<std::size_t>(k - 1) + e2 * (l - 1)));
  }
  std::vector<int> ext_;
  FStorage<T> data_;
};

}  // namespace cppmpas
