// SPDX-License-Identifier: GPL-3.0-or-later
// The launch wrappers of src/core/backend.hpp on the GPU (CUDA build), each on a small array whose every element,
// the ones outside the range included, is checked afterwards:
//  1. a kernel_fail in the first launch of the process, before anything initialised the runtime, reaches the host
//     as its Error (the launch initialises the kernel error slot itself);
//  2. parallel_for(first, last) runs k(i) exactly once for each i in first..last, and for no other i;
//  3. parallel_for_n(n) runs k(i) exactly once for each i in 0..n-1 (the garbage element of an MPAS array included);
//  4. serial runs k once;
//  5. kernel_fail with a value: the launch throws "head<value>tail", and no statement after the call runs (the thread
//     ends there; a marker written after it stays untouched), also from a function the kernel calls;
//  6. a work array larger than its capacity is a kernel_fail before the array is used (no write past it);
//  7. after a failed launch the next launch runs normally;
//  8. the device's stack limit is never lowered by a launch (CPPWRF reserve_local_memory);
//  9. parallel_for_levels(first, last, nk) runs k(i, lev) exactly once for each i in first..last and lev in 1..nk;
// 10. an AsyncRegion: its launches run in the order issued and the host reads their results after end(); a
//     kernel_fail in it is the Error end() throws, and after it the next launch runs normally;
// 11. the managed cache (core/field.hpp FStorage): a fill value and value-initialisation reach every element, also
//     of a block the cache hands out again after it held other values, and two live vectors never share a block.
// 12. column_for_levels: each column's level arrays (CPPMPAS_COLUMN_LEVELS) are its own, in launches of every chunk
//     size (CPPMPAS_COLUMN_CHUNK is not set here: one launch).
// 13. the managed cache in an AsyncRegion: a vector filled on the host (a fill value larger than a kernel parameter,
//     as a KernelCopy of a scheme's tables) never gets the block another vector gave back in the region while a
//     queued kernel still reads it (the kernel waits 50 ms, then copies the block: it must copy the values it was
//     given); after the region the block is handed out again.
// 14. value-initialisation in an AsyncRegion (cudaMemsetAsync) is queued behind the region's launches: the host does
//     not wait for a queued 50 ms kernel there, and the zeroing of a block the region gave back runs after the
//     kernel that writes it (the CPPMPAS_ASYNC_DELAY tests rely on the first: a memset that drained the stream hid a
//     host read without its synchronize);
// 15. an AsyncRegion leaves its launches queued exactly when the device has concurrent managed access
//     (cudaDevAttrConcurrentManagedAccess); without it every launch waits, as outside a region;
// 16. with the region timers on (CPPMPAS_TIMERS, set by the test), a kernel_fail inside a timed region of an
//     AsyncRegion is still the Error of the region's end (the timer's wait at its end leaves it recorded).
// 17. device_visible / require_device_visible (the host's check of a kernel's arrays before its launch, as camrad's):
//     true for an FStorage block (also an element inside it) and device memory; false for null, a std::vector's
//     block and a static host array, for which require_device_visible is an Error naming the array.
// Checks 13-15's queued expectations need concurrent managed access; without it they print a skip.
//
// usage: test_gpu_backend    exit 0 ok, 1 failure, 77 no CUDA device
#include <cuda_runtime.h>

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "core/backend.hpp"
#include "core/column_work.hpp"
#include "core/field.hpp"
#include "core/timers.hpp"

using namespace cppmpas;

namespace {

int failures = 0;
void check(bool ok, const char* what) {
  std::printf("%s %s\n", ok ? "ok  " : "FAIL", what);
  if (!ok) ++failures;
}

// the Error message of f(), or "" when it does not throw
template <class F> std::string error_of(const F& f) {
  try {
    f();
  } catch (const Error& e) {
    return e.what();
  }
  return "";
}

// a function a kernel calls, which fails: the caller's statements after the call must not run either
CPPMPAS_HD int fails_deep(int i) {
  if (i == 3) kernel_fail("test_gpu_backend: element ", i, " failed");
  return i;
}

// a one-thread kernel's wait of ms milliseconds (globaltimer)
CPPMPAS_HD inline void spin_ms(long long ms) {
#if defined(CPPMPAS_DEVICE_CODE)
  long long t0, t1;
  asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(t0));
  do {
    asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(t1));
  } while (t1 - t0 < ms * 1000000LL);
#else
  (void)ms;
#endif
}

}  // namespace

int main() {
  setenv("CPPMPAS_TIMERS", "1", 1);  // check 16 (read by the timers once, at their first use: none before it)
  int ndev = 0;
  // only a machine without a device skips (77); any other CUDA error (a driver older than the runtime, an
  // initialisation error) is a failure
  const cudaError_t dev_err = cudaGetDeviceCount(&ndev);
  if (dev_err == cudaErrorNoDevice || (dev_err == cudaSuccess && ndev < 1)) {
    std::printf("SKIP: no usable CUDA device\n");
    return 77;
  }
  if (dev_err != cudaSuccess) {
    std::printf("FAIL cudaGetDeviceCount: %s\n", cudaGetErrorString(dev_err));
    return 1;
  }
  std::size_t stack0 = 0;
  if (cudaDeviceGetLimit(&stack0, cudaLimitStackSize) != cudaSuccess) {
    std::printf("FAIL cudaDeviceGetLimit\n");
    return 1;
  }

  // 1. the first launch of the process fails: its Error reaches the host
  check(error_of([] { serial([=] CPPMPAS_LAMBDA() { kernel_fail("test_gpu_backend: first launch"); }); }) ==
            "test_gpu_backend: first launch",
        "a kernel_fail in the first launch of the process is the launch's Error");

  constexpr int n = 300;  // more than two blocks of threads
  FArray<int> a({n}, 0);
  const FView<int> av = a.view();

  // 2. parallel_for over 1-based 2..n-1: each element of the range once, elements 1 and n untouched
  parallel_for(2, n - 1, [=] CPPMPAS_LAMBDA(int i) { av(i) = av(i) + i; });
  bool ok = a(1) == 0 && a(n) == 0;
  for (int i = 2; i <= n - 1; ++i) ok = ok && a(i) == i;
  check(ok, "parallel_for(first, last): every element of first..last once, none outside");

  // 3. parallel_for_n over the whole array, its last element included
  parallel_for_n(a.size(), [=] CPPMPAS_LAMBDA(std::size_t i) { av[i] = av[i] + 1000; });
  ok = a(1) == 1000 && a(n) == 1000;
  for (int i = 2; i <= n - 1; ++i) ok = ok && a(i) == i + 1000;
  check(ok, "parallel_for_n(n): every element 0..n-1 once, the last one included");

  // 4. serial: once
  serial([=] CPPMPAS_LAMBDA() { av(1) = av(1) + 1; });
  check(a(1) == 1001, "serial: the kernel runs once");

  // 5. kernel_fail with a value: the message, and nothing after the call runs (also after a failing callee)
  FArray<int> marker({8}, 0);
  const FView<int> mv = marker.view();
  const std::string msg = error_of([=] {
    parallel_for(1, 8, [=] CPPMPAS_LAMBDA(int i) {
      const int r = fails_deep(i);
      mv(i) = r;  // element 3: never written
    });
  });
  check(msg == "test_gpu_backend: element 3 failed", "kernel_fail(head, value, tail) is the launch's Error");
  check(marker(3) == 0, "no statement after a kernel_fail runs (the thread ends at the call)");
  check(marker(1) == 1 && marker(8) == 8, "the other threads of the failed launch ran");

  // 6. a work array beyond its capacity fails before it is used
  FArray<double> guard({4}, 0.0);
  const FView<double> gv = guard.view();
  const std::string cap = error_of([=] {
    serial([=] CPPMPAS_LAMBDA() {
      LocalArray<double, 4> w(16);
      for (int i = 0; i < 16; ++i) w[i] = 1.0;  // never reached
      gv(1) = w[0];
    });
  });
  check(cap == "a kernel work array is larger than its capacity", "a work array beyond its capacity: Error");
  check(guard(1) == 0.0, "a work array beyond its capacity is never written");

  // 7. the next launch runs normally
  parallel_for(1, n, [=] CPPMPAS_LAMBDA(int i) { av(i) = -i; });
  ok = true;
  for (int i = 1; i <= n; ++i) ok = ok && a(i) == -i;
  check(ok, "a launch after a failed one runs normally");

  // 8. a kernel with a small local frame (a work array indexed at run time) leaves the stack limit as it was or
  // raises it
  const int idx = n;  // not known to the compiler: the work array lives in local memory
  parallel_for(1, 4, [=] CPPMPAS_LAMBDA(int i) {
    LocalArray<double, 4> w(4);
    w[(i + idx) % 4] = double(i);
    av(i) = int(w[(i + idx) % 4]);
  });
  std::size_t stack1 = 0;
  check(cudaDeviceGetLimit(&stack1, cudaLimitStackSize) == cudaSuccess && stack1 >= stack0,
        "the device's stack limit is never lowered by a launch");
  std::printf("stack limit: %zu bytes before, %zu after\n", stack0, stack1);

  // 9. one thread per element and level: every (i, lev) of the range once, nothing outside it
  {
    const int nk = 5, ne = 9;
    FArray<int> lv({nk + 1, ne + 2}, 0);
    const FView<int> l = lv.view();
    parallel_for_levels(2, ne, nk, [=] CPPMPAS_LAMBDA(int i, int lev) { l(lev, i) = l(lev, i) + 100 * i + lev; });
    bool lok = true;
    for (int i = 1; i <= ne + 2; ++i)
      for (int lev = 1; lev <= nk + 1; ++lev)
        lok = lok && lv(lev, i) == (i >= 2 && i <= ne && lev <= nk ? 100 * i + lev : 0);
    check(lok, "parallel_for_levels runs each (element, level) of the range once, and no other");
  }

  // 10. an AsyncRegion: the launches in issue order, the results on the host after end(), a kernel_fail at end()
  {
    FArray<double> q({64}, 0.0);
    const FView<double> qv = q.view();
    {
      gpu::AsyncRegion region("test_gpu_backend");
      for (int r = 1; r <= 20; ++r) parallel_for(1, 64, [=] CPPMPAS_LAMBDA(int i) { qv(i) = qv(i) * 2.0 + double(r); });
      region.end();
    }
    double want = 0.0;
    for (int r = 1; r <= 20; ++r) want = want * 2.0 + double(r);
    bool qok = true;
    for (int i = 1; i <= 64; ++i) qok = qok && q(i) == want;
    check(qok, "an AsyncRegion runs its launches in the order issued; the host reads them after end()");
    const std::string amsg = error_of([=] {
      gpu::AsyncRegion region("test_gpu_backend");
      parallel_for(1, 8, [=] CPPMPAS_LAMBDA(int i) {
        if (i == 5) kernel_fail("test_gpu_backend: async element ", i, " failed");
      });
      parallel_for(1, 8, [=] CPPMPAS_LAMBDA(int i) { qv(i) = -1.0; });
      region.end();
    });
    check(amsg == "test_gpu_backend: async element 5 failed", "a kernel_fail in an AsyncRegion is the Error of end()");
    parallel_for(1, 4, [=] CPPMPAS_LAMBDA(int i) { qv(i) = double(i); });
    check(q(1) == 1.0 && q(4) == 4.0, "a launch after a failed AsyncRegion runs normally");
  }

  // 11. the managed cache: fill values and zeros on the device, also in a reused block; no block shared
  {
    const std::size_t nm = 100000;
    const double* first = nullptr;
    {
      FStorage<double> v(nm, 2.5);
      first = v.data();
      bool vok = true;
      for (std::size_t i = 0; i < nm; ++i) vok = vok && v[i] == 2.5;
      check(vok, "FStorage(n, v) holds v in every element");
    }
    FStorage<double> z(nm);  // the cache's block of the vector above, which held 2.5
    bool zok = true;
    for (std::size_t i = 0; i < nm; ++i) zok = zok && z[i] == 0.0;
    check(zok, "FStorage(n) is zero in every element, also in a block the cache hands out again");
    FStorage<double> z2(nm, -1.0);
    check(z.data() == first, "the cache hands out the block a vector of the same size gave back");
    check(z.data() != z2.data(), "two live vectors of one size class have blocks of their own");
    bool z2ok = true;
    for (std::size_t i = 0; i < nm; ++i) z2ok = z2ok && z2[i] == -1.0 && z[i] == 0.0;
    check(z2ok, "filling one live vector leaves the other unchanged");
  }

  // 12. interleaved column work arrays: two arrays per column, written and read back by the column's thread
  {
    const int nc = 300, nl = 40;
    FArray<double> out({nc}, 0.0);
    const FView<double> ov = out.view();
    column_for_levels(1, nc, std::size_t(2 * (nl + 1)), [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
      CPPMPAS_COLUMN_SLOTS(work, i)
      CPPMPAS_COLUMN_LEVELS(double, a, nl + 1)
      CPPMPAS_COLUMN_LEVELS(double, b, nl + 1)
      for (int k = 1; k <= nl; ++k) {
        a[k] = double(i) * 1000.0 + double(k);
        b[k] = -a[k];
      }
      double s = 0.0;
      for (int k = 1; k <= nl; ++k) s = s + (a[k] - b[k]);
      ov(i) = s;
    });
    bool cok = true;
    for (int i = 1; i <= nc; ++i) {
      double s = 0.0;
      for (int k = 1; k <= nl; ++k) s = s + 2.0 * (double(i) * 1000.0 + double(k));
      cok = cok && out(i) == s;
    }
    check(cok, "column_for_levels: every column's level arrays are its own");
  }

  int cma = 0;
  if (cudaDeviceGetAttribute(&cma, cudaDevAttrConcurrentManagedAccess, 0) != cudaSuccess) {
    std::printf("FAIL cudaDeviceGetAttribute(cudaDevAttrConcurrentManagedAccess)\n");
    return 1;
  }
  // 13. a block given back in an AsyncRegion while a queued kernel reads it, and a vector filled on the host after it
  if (!cma) {
    std::printf("skip 13: no concurrent managed access (no AsyncRegion opens)\n");
  } else {
    constexpr int nd = 2048;  // 16 KiB: the size class of Tables below
    struct Tables {
      double v[nd];
    };
    static_assert(sizeof(Tables) == nd * sizeof(double) && sizeof(Tables) > 256, "filled on the host, one class");
    static Tables t;  // static: 16 KiB off the stack
    for (int i = 0; i < nd; ++i) t.v[i] = 2.5;
    FArray<double> out({nd}, -1.0);
    const FView<double> ov = out.view();
    const double* given = nullptr;
    const double* host_block = nullptr;
    {
      gpu::AsyncRegion region("test_gpu_backend cache");
      {
        FStorage<double> a(nd, 1.5);  // the fill kernel (a kernel parameter)
        given = a.data();
        const double* ap = a.data();
        serial([=] CPPMPAS_LAMBDA() {
          long long t0, t1;
          asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(t0));
          do {
            asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(t1));
          } while (t1 - t0 < 50000000LL);
          constexpr int n = 2048;  // nd: a constant of the lambda's own (an extended lambda's captures, backend.hpp)
          for (int i = 0; i < n; ++i) ov(i + 1) = ap[i];
        });
      }  // a's block back to the cache, the kernel still queued
      FStorage<Tables> tables(1, t);  // filled on the host
      host_block = reinterpret_cast<const double*>(tables.data());
      region.end();
      FStorage<Tables> later(1, t);  // tables still live: the cache's last block of the class is a's
      check(reinterpret_cast<const double*>(later.data()) == given,
            "after the AsyncRegion the cache hands out the block given back in it");
    }
    bool hok = true;
    for (int i = 1; i <= nd; ++i) hok = hok && out(i) == 1.5;
    check(hok && host_block != given,
          "a vector filled on the host in an AsyncRegion does not get a block a queued kernel still reads");
  }

  // 14. value-initialisation in an AsyncRegion: not waited for by the host, run after the launches queued before it
  if (!cma) {
    std::printf("skip 14: no concurrent managed access (no AsyncRegion opens)\n");
  } else {
    constexpr int nz = 4096;
    FArray<int> flag({1}, 0);
    const FView<int> fv = flag.view();
    const double* given = nullptr;
    bool queued = false, zok = true;
    {
      gpu::AsyncRegion region("test_gpu_backend zero");
      {
        FStorage<double> a(static_cast<std::size_t>(nz));
        given = a.data();
        double* ap = a.data();
        serial([=] CPPMPAS_LAMBDA() {
          spin_ms(50);
          constexpr int n = 4096;  // nz (an extended lambda's captures, backend.hpp)
          for (int i = 0; i < n; ++i) ap[i] = 7.0;
          fv(1) = 1;
        });
      }  // a's block back to the cache, the kernel still queued
      FStorage<double> z(static_cast<std::size_t>(nz));  // a's block (device-initialised), zeroed behind the kernel
      queued = flag(1) == 0;  // the host did not wait for the kernel at the zeroing
      region.end();
      zok = z.data() == given;
      for (int i = 0; i < nz; ++i) zok = zok && z[std::size_t(i)] == 0.0;
    }
    check(queued, "value-initialisation in an AsyncRegion does not wait for the region's queued launches");
    check(zok && flag(1) == 1,
          "value-initialisation in an AsyncRegion zeroes a block given back in it after the kernel that writes it");
  }

  // 15. an AsyncRegion queues its launches exactly with concurrent managed access
  {
    check(gpu::concurrent_managed_access() == (cma != 0), "concurrent_managed_access() is the device's attribute");
    FArray<int> flag({1}, 0);
    const FView<int> fv = flag.view();
    bool done_at_once = false;
    {
      gpu::AsyncRegion region("test_gpu_backend cma");
      serial([=] CPPMPAS_LAMBDA() {
        spin_ms(50);
        fv(1) = 1;
      });
      done_at_once = flag(1) == 1;  // (a host read while a launch runs: only with concurrent managed access)
      region.end();
    }
    check(done_at_once == !cma, cma ? "with concurrent managed access an AsyncRegion leaves its launches queued"
                                    : "without concurrent managed access every launch in an AsyncRegion waits");
    check(flag(1) == 1, "the AsyncRegion's launch ran by its end");
  }

  // 16. the timers' wait at a timed region's end inside an AsyncRegion leaves a kernel_fail for the region's end
  {
    check(timers::enabled(), "CPPMPAS_TIMERS=1 turns the region timers on");
    const std::string tmsg = error_of([=] {
      gpu::AsyncRegion region("test_gpu_backend timers");
      {
        timers::Scope t("test_gpu_backend");
        parallel_for(1, 8, [=] CPPMPAS_LAMBDA(int i) {
          if (i == 3) kernel_fail("test_gpu_backend: timed element ", i, " failed");
        });
      }
      region.end();
    });
    check(tmsg == "test_gpu_backend: timed element 3 failed",
          "a kernel_fail in a timed region of an AsyncRegion is the Error of the region's end");
  }

  // 17. the device-visibility check of a kernel's arrays
  {
    FStorage<double> fs(64, 1.0);
    std::vector<double> hv(64, 1.0);
    static double hs[64] = {};
    void* dm = nullptr;
    const bool dm_ok = cudaMalloc(&dm, 256) == cudaSuccess;
    check(gpu::device_visible(fs.data()) && gpu::device_visible(fs.data() + 63),
          "device_visible: an FStorage block and an element inside it");
    check(dm_ok && gpu::device_visible(dm), "device_visible: device memory (cudaMalloc)");
    check(!gpu::device_visible(nullptr) && !gpu::device_visible(hv.data()) && !gpu::device_visible(hs),
          "device_visible: false for null, a std::vector's block and a static host array");
    check(error_of([&] { gpu::require_device_visible(fs.data(), "test_gpu_backend: fs"); }).empty(),
          "require_device_visible: no Error for an FStorage block");
    const std::string vmsg = error_of([&] { gpu::require_device_visible(hv.data(), "test_gpu_backend: hv"); });
    check(vmsg.rfind("test_gpu_backend: hv: ", 0) == 0 && vmsg.find("not device memory") != std::string::npos,
          "require_device_visible: a std::vector's block is an Error naming the array");
    check(!error_of([&] { gpu::require_device_visible(nullptr, "test_gpu_backend: null"); }).empty(),
          "require_device_visible: null is an Error");
    if (dm_ok) (void)cudaFree(dm);
  }

  std::printf("%s\n", failures ? "FAILED" : "all checks passed");
  return failures ? 1 : 0;
}
