// SPDX-License-Identifier: GPL-3.0-or-later
// core/timers.hpp: the region timers. One table per process; regions are keyed by their path (the names of the
// regions they run in, then their own), in the order they first ran.
#include "core/timers.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ostream>
#include <string>
#include <vector>

#include "core/backend.hpp"

namespace cppmpas::timers {
namespace {

struct Region {
  std::string path, name;
  int depth = 0;
  long calls = 0;
  double total = 0., min = 0., max = 0.;
};
std::vector<Region>& regions() {
  static std::vector<Region> r;
  return r;
}
std::vector<int>& stack() {
  static std::vector<int> s;
  return s;
}
double now() {
  using C = std::chrono::steady_clock;
  return std::chrono::duration<double>(C::now().time_since_epoch()).count();
}
void device_wait() {
#if defined(CPPMPAS_USE_CUDA)
  gpu::synchronize("timers");
#endif
}
// at a region's end (a destructor): wait, but leave a failed launch's Error recorded for the next synchronize (an
// AsyncRegion's end), which throws it; taking it here would drop it
void device_wait_end() noexcept {
#if defined(CPPMPAS_USE_CUDA)
  gpu::wait_idle();
#endif
}

}  // namespace

bool enabled() {
  static const bool on = [] {
    const char* e = std::getenv("CPPMPAS_TIMERS");
    return e && *e && std::strcmp(e, "0") != 0;
  }();
  return on;
}

Scope::Scope(const char* name) : index_(-1), t0_(0.) {
#if defined(CPPMPAS_USE_CUDA)
  gpu::range_push(name);
#endif
  if (!enabled()) return;
  device_wait();
  auto& st = stack();
  auto& rs = regions();
  std::string path = st.empty() ? std::string() : rs[std::size_t(st.back())].path;
  path += '/';
  path += name;
  for (std::size_t i = 0; i < rs.size(); ++i)
    if (rs[i].path == path) index_ = int(i);
  if (index_ < 0) {
    Region r;
    r.path = path;
    r.name = name;
    r.depth = int(st.size());
    rs.push_back(r);
    index_ = int(rs.size()) - 1;
  }
  st.push_back(index_);
  t0_ = now();
}

Scope::~Scope() {
  if (index_ >= 0) {
    device_wait_end();
    const double dt = now() - t0_;
    Region& r = regions()[std::size_t(index_)];
    if (r.calls == 0 || dt < r.min) r.min = dt;
    if (r.calls == 0 || dt > r.max) r.max = dt;
    r.total += dt;
    ++r.calls;
    stack().pop_back();
  }
#if defined(CPPMPAS_USE_CUDA)
  gpu::range_pop();
#endif
}

void report(std::ostream& os) {
  if (!enabled()) return;
  const auto& rs = regions();
  double top = 0.;
  for (const auto& r : rs)
    if (r.depth == 0) top += r.total;
  os << "CPPMPAS timers (CPPMPAS_TIMERS; the device is waited for at every region boundary)\n";
  char line[256];
  std::snprintf(line, sizeof line, "    %-48s %14s %11s %14s %14s %14s %9s\n", "timer_name", "total", "calls", "min",
                "max", "avg", "pct_tot");
  os << line;
  // children follow their parent: print in path order of first appearance, grouped under the parent
  std::vector<int> order;
  std::vector<bool> done(rs.size(), false);
  auto visit = [&](auto&& self, const std::string& parent, int depth) -> void {
    for (std::size_t i = 0; i < rs.size(); ++i) {
      if (done[i] || rs[i].depth != depth) continue;
      const std::string& p = rs[i].path;
      if (p.compare(0, parent.size(), parent) != 0 || p.find('/', parent.size() + 1) != std::string::npos) continue;
      done[i] = true;
      order.push_back(int(i));
      self(self, p, depth + 1);
    }
  };
  visit(visit, std::string(), 0);
  for (int i : order) {
    const Region& r = rs[std::size_t(i)];
    std::string name(std::size_t(r.depth), ' ');
    name += r.name;
    std::snprintf(line, sizeof line, "%3d %-48s %14.5f %11ld %14.5f %14.5f %14.5f %9.2f\n", r.depth + 1, name.c_str(),
                  r.total, r.calls, r.min, r.max, r.calls ? r.total / double(r.calls) : 0.,
                  top > 0. ? 100. * r.total / top : 0.);
    os << line;
  }
}

}  // namespace cppmpas::timers
