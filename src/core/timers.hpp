// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Wall-clock region timers of a run, under the names of MPAS's own timers (MPAS_NATIVE_TIMERS, mpas_timer.F; the
// table at the end of log.atmosphere.0000.out), so that the two tables can be read side by side.
//
// Off unless CPPMPAS_TIMERS is set to a value other than 0. When off, a Scope does nothing in the CPU build and, in
// the CUDA build, only marks an NVTX range for a profiler (no synchronisation, no clock). When on, the CUDA build
// waits for the device at the start and the end of every region, so each region holds the device work it launched;
// this adds synchronisations a run without timers does not have, and the regions' times are an upper bound of the
// run's. The timers never touch a model array: the arithmetic and its order are the same with and without them.
#include <iosfwd>

namespace cppmpas::timers {

bool enabled();

// a region; regions nest (the table indents a region under the one it runs in)
class Scope {
 public:
  explicit Scope(const char* name);
  ~Scope();
  Scope(const Scope&) = delete;
  Scope& operator=(const Scope&) = delete;

 private:
  int index_;
  double t0_;
};

// the table of every region that ran (MPAS's columns: total, calls, min, max, avg, pct_tot); nothing when off
void report(std::ostream& os);

}  // namespace cppmpas::timers
