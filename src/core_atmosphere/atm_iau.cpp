// SPDX-License-Identifier: GPL-3.0-or-later
// MPAS-Atmosphere's incremental analysis update: src/core_atmosphere/dynamics/mpas_atm_iau.F (IAU) and the 'iau'
// stream read of atm_core_init (mpas_atm_core.F:222-233); see atm_iau.hpp. Statement by statement in MPAS's operation
// order; each loop of atm_add_tend_anal_incr is a kernel (core/backend.hpp parallel_for) with one thread per edge or
// cell and the k loop inside it. MPAS's separate cell loops (IAU:244-279) touch only their own cell, so one thread
// runs them in MPAS's order for its cell. The reference object code has no FMA (gfortran 14.2 -O3, no -march).
#include "core_atmosphere/atm_iau.hpp"

#include <algorithm>
#include <cmath>

#include "core/backend.hpp"
#include "core/error.hpp"
#include "core/views.hpp"
#include "core_atmosphere/atm_dycore.hpp"
#include "io/mpas_reader.hpp"
#include "io/mpas_streams.hpp"
#include "io/netcdf_file.hpp"
#include "io/registry.hpp"

namespace cppmpas {

namespace {

// src/framework/mpas_constants.F:43-56 (rvord = rv / rgas, folded with one correctly rounded division as gfortran does)
constexpr real kRgas = real(287.0);
constexpr real kRv = real(461.6);
constexpr real kRvord = kRv / kRgas;

// The window RGIAU verifies (the Registry default, Registry.xml:428)
constexpr double kVerifiedWindow = 21600.0;

}  // namespace

// IAU:32-85
real atm_iau_coef(const std::string& iau_opt, real time_window_sec, int itimestep, real dt) {
  real wgt_iau = real(0.);  // IAU:60
  if (iau_opt == "on") {  // IAU:75 (trim(iau_opt) == 'on': the namelist value without trailing blanks)
    // IAU:77 nint(time_window_sec / dt): gfortran's nint of a real(8) is lround (half away from zero)
    const long nsteps_iau = std::lround(time_window_sec / dt);
    if (itimestep <= nsteps_iau) wgt_iau = real(1.0) / time_window_sec;  // IAU:80-82
  }
  return wgt_iau;
}

// IAU:151-284
void atm_add_tend_anal_incr(const IauFields& iau, const Mesh& m, const State& s, const Diag& d, DycoreFields& f,
                            int itimestep, real dt) {
  // IAU:186-190: the weight of this step; nothing to add when it is essentially zero
  const real wgt_iau = atm_iau_coef(iau.option, iau.window, itimestep, dt);
  if (wgt_iau <= real(1.0e-12)) return;
  const int nVertLevels = m.nVertLevels;
  const int moist_start = f.moist_start, moist_end = f.moist_end, index_qv = f.index_qv;
  // scalars_amb(moist_start:moist_end, k, i) (IAU:262-263) indexes the tend_iau var_array with the state's moist
  // indices: the same constituents in the same places (read_iau_stream checks it)
  if (moist_start != 1 || moist_end != static_cast<int>(iau.scalar_names.size()) || index_qv != 1)
    throw Error("atm_add_tend_anal_incr: scalars_amb does not hold the state's moist group from index 1");
  const auto rho_edge = d.rho_edge.cview(), zz = m.zz.cview();
  const auto theta_m = s.theta_m.cview(), scalars = s.scalars.cview();  // time level 1 (IAU:208-209)
  const auto rho_zz = f.rho_zz2.cview();                                // time level 2 (IAU:210)
  const auto u_amb = iau.u.cview(), rho_amb = iau.rho.cview(), theta_amb = iau.theta.cview(),
             scalars_amb = iau.scalars.cview();
  auto tend_ru = f.tend_ru_physics.view(), tend_rtheta = f.tend_rtheta_physics.view(),
       tend_rho = f.tend_rho_physics.view(), tend_scalars = f.tend_scalars.view();

  // IAU:238-242 the coupled tendency of u on the edges
  parallel_for(1, m.nEdgesSolve(), [=] CPPMPAS_LAMBDA(int i) {
    for (int k = 1; k <= nVertLevels; ++k) tend_ru(k, i) = tend_ru(k, i) + wgt_iau * rho_edge(k, i) * u_amb(k, i);
  });
  // IAU:245-249 rho_zz's tendency (rho_amb / zz)
  parallel_for(1, m.nCellsSolve(), [=] CPPMPAS_LAMBDA(int i) {
    for (int k = 1; k <= nVertLevels; ++k) tend_rho(k, i) = tend_rho(k, i) + wgt_iau * rho_amb(k, i) / zz(k, i);
  });
  // IAU:258-279 for cell i: theta (the local array of IAU:229), tend_th = 0 (IAU:233), the coupled tendencies of
  // theta and the moist scalars, then tend_th as a tendency of theta_m into tend_rtheta
  parallel_for(1, m.nCellsSolve(), [=] CPPMPAS_LAMBDA(int i) {
    for (int k = 1; k <= nVertLevels; ++k) {
      const real theta = theta_m(k, i) / (real(1.) + kRvord * scalars(index_qv, k, i));  // IAU:258-262
      real tend_th = real(0.);                                                            // IAU:233
      // IAU:266-270 (tend_th(k,i) + wgt * (...): 0 + x keeps MPAS's sign of zero)
      tend_th = tend_th + wgt_iau * (theta_amb(k, i) * rho_zz(k, i) + theta * rho_amb(k, i) / zz(k, i));
      for (int n = moist_start; n <= moist_end; ++n)
        tend_scalars(n, k, i) =
            tend_scalars(n, k, i) + wgt_iau * (scalars_amb(n, k, i) * rho_zz(k, i) + scalars(n, k, i) * rho_amb(k, i) / zz(k, i));
      // IAU:274-279 ((1. + rvord*qv) * tend_th + (rvord * theta) * tend_qv, with tend_qv just updated)
      tend_th = (real(1.) + kRvord * scalars(index_qv, k, i)) * tend_th + kRvord * theta * tend_scalars(index_qv, k, i);
      tend_rtheta(k, i) = tend_rtheta(k, i) + tend_th;
    }
  });
}

void check_iau_supported(const std::string& option, double window, const std::string& physics_suite, bool apply_lbcs) {
  auto no = [](const std::string& what) { throw Error("IAU: " + what + " has no verified port"); };
  if (option == "off") return;
  // mpas_atm_core_interface.F:151: any value other than 'off' reads the stream; only 'on' weights it (IAU:75)
  if (option != "on") no("config_IAU_option = '" + option + "'");
  if (window != kVerifiedWindow) no("config_IAU_window_length_s other than 21600 (RGIAU's window)");
  if (physics_suite != "mesoscale_reference")
    no("config_IAU_option = 'on' with config_physics_suite = '" + physics_suite + "' (RGIAU: mesoscale_reference)");
  if (apply_lbcs) no("config_IAU_option = 'on' with config_apply_lbcs = true");
}

void read_iau_stream(const std::string& streams_path, const std::string& dir, const Mesh& m,
                     const ActivePackages& packages, const std::vector<std::string>& scalar_names,
                     const std::string& now_stamp, IauFields& iau) {
  StreamSpec s;
  for (const auto& x : read_streams_file(streams_path, "iau"))
    if (x.name == "iau") s = x;
  // Registry.xml:1173-1183, as RG's generated streams.atmosphere has it
  if (s.name != "iau") throw Error("streams: " + streams_path + " has no 'iau' stream (config_IAU_option = 'on')");
  if (!s.immutable || !s.input || s.output || s.input_interval != "initial_only" || s.filename_interval != "none" ||
      s.packages != "iau" || !s.reference_time.empty())
    throw Error("streams: an 'iau' stream other than MPAS's immutable one (input, initial_only, filename_interval "
                "'none', packages 'iau') has no verified port");
  if (s.filename_template.empty()) throw Error("streams: the 'iau' stream has no filename_template");
  const std::string d =
      !dir.empty() ? dir
                   : (streams_path.find('/') == std::string::npos ? "." : streams_path.substr(0, streams_path.rfind('/')));
  // mpas_stream_manager.F:3688-3695: the template expanded at the read time
  const std::string path = stream_file_path(d, expand_filename(s.filename_template, now_stamp));
  const NcFile f = NcFile::open_read(path);
  // MPAS_STREAM_NEAREST (mpas_atm_core.F:227): the record whose xtime is nearest the read time; RGIAU's file has one
  if (!f.has_var("xtime") || !f.has_dim("Time") || f.dim_len("Time") != 1)
    throw Error("Error reading IAU files: " + path + " must hold xtime and exactly one record (NEAREST among several "
                "records, or a file without xtime, has no verified port)");
  // the stream's fields (Registry.xml:3972-4009): xtime, which atm_core_init overwrites with the start time
  // (mpas_atm_core.F:261-262), and the tend_iau increments; a field the file lacks would keep its zeros with a
  // warning in MPAS, a path no reference takes
  for (const char* n : {"u_amb", "rho_amb", "theta_amb"})
    if (!f.has_var(n)) throw Error("Error reading IAU files: " + path + " lacks " + n);
  read_registry_field_record(f, m, "u_amb", 0, iau.u);
  read_registry_field_record(f, m, "rho_amb", 0, iau.rho);
  read_registry_field_record(f, m, "theta_amb", 0, iau.theta);
  // var_array scalars_amb: its active constituents in Registry order (qv_amb has no packages)
  iau.scalar_names.clear();
  for (const auto& rv : registry_vars())
    if (rv.array == "scalars_amb" && packages.active(rv)) iau.scalar_names.push_back(rv.name);
  const int ns = static_cast<int>(iau.scalar_names.size());
  // IAU:262-263 uses the state's moist indices: the constituents must be the state's moist group, in order, from 1
  for (int n = 1; n <= ns; ++n) {
    const std::string& a = iau.scalar_names[static_cast<std::size_t>(n - 1)];
    if (static_cast<int>(scalar_names.size()) < n || a != scalar_names[static_cast<std::size_t>(n - 1)] + "_amb")
      throw Error("IAU: scalars_amb's constituent " + a + " is not the state's constituent " + std::to_string(n) +
                  " (a moist group that differs from the state's has no verified port)");
  }
  iau.scalars.allocate({ns, m.nVertLevels, m.nCells + 1}, real(0.0));
  for (int n = 1; n <= ns; ++n) {
    const std::string& a = iau.scalar_names[static_cast<std::size_t>(n - 1)];
    if (!f.has_var(a)) throw Error("Error reading IAU files: " + path + " lacks " + a);
    FArray<real> tmp;
    read_registry_field_record(f, m, a, 0, tmp);
    for (int i = 1; i <= m.nCells + 1; ++i)
      for (int k = 1; k <= m.nVertLevels; ++k) iau.scalars(n, k, i) = tmp(k, i);
  }
}

}  // namespace cppmpas
