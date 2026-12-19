// SPDX-License-Identifier: GPL-3.0-or-later
// mpas_atm_diagnostics_manager.F (MG) and the diagnostics without a port (cloud, PV): see mpas_atm_diagnostics.hpp.
#include <cstddef>
#include <string>

#include "core/error.hpp"
#include "core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp"

namespace cppmpas::diag {

namespace {

// The fields whose writing makes MPAS's cloud_diagnostics_compute and pv_diagnostics_compute run
// (MPAS_field_will_be_written: mpas_cloud_diagnostics.F; mpas_pv_diagnostics.F:93-150, where dtheta_dt_mp, a field of
// Registry.xml, sets need_any_diags and need_any_budget like the depv_dt_* fields, :123-125, so
// atm_compute_pv_diagnostics and atm_compute_pvBudget_diagnostics run) and the PV fields that only those routines
// compute (dtheta_dt_mix, inTropo: Registry_pv.xml, set in atm_compute_pvBudget_diagnostics and
// atm_compute_pv_diagnostics). Neither diagnostic has a port.
const char* const kCloudFields[] = {"cldfrac_low_UPP", "cldfrac_mid_UPP", "cldfrac_high_UPP", "cldfrac_tot_UPP"};
const char* const kPvFields[] = {"ertel_pv",        "u_pv",           "v_pv",         "theta_pv",     "vort_pv",
                                 "iLev_DT",         "depv_dt_lw",     "depv_dt_sw",   "depv_dt_bl",   "depv_dt_cu",
                                 "depv_dt_mix",     "dtheta_dt_mp",   "depv_dt_mp",   "depv_dt_diab", "depv_dt_fric",
                                 "depv_dt_diab_pv", "depv_dt_fric_pv"};
const char* const kPvOnlyFields[] = {"dtheta_dt_mix", "inTropo"};

// a diagnostic without a port must not be written
template <std::size_t N>
void refuse_unported(DiagnosticsContext& c, const char* what, const char* const (&fields)[N]) {
  for (const char* f : fields)
    if (c.field_will_be_written(f))
      throw Error(std::string(what) + ": the field " + f + " would be written; this diagnostic has no verified port");
}

}  // namespace

const char* unported_diagnostic_field(const std::string& name) {
  for (const char* f : kCloudFields)
    if (name == f) return "MPAS computes it in cloud_diagnostics_compute (mpas_cloud_diagnostics.F), which has no port";
  for (const char* f : kPvFields)
    if (name == f)
      return "writing it makes MPAS run pv_diagnostics_compute's atm_compute_pv_diagnostics and "
             "atm_compute_pvBudget_diagnostics (mpas_pv_diagnostics.F:93-150), which have no port";
  for (const char* f : kPvOnlyFields)
    if (name == f)
      return "MPAS computes it only in pv_diagnostics_compute's routines (mpas_pv_diagnostics.F), which have no port";
  // MPAS's pv_diagnostics_compute does not ask for tend_u_phys, but its budget adds tend_u_euler / rho_edge to it in
  // place when a budget field above is written (mpas_pv_diagnostics.F:1512-1516), and no reference writes it
  if (name == "tend_u_phys")
    return "no reference writes it (MPAS's atm_compute_pvBudget_diagnostics, which has no port, adds tend_u_euler / "
           "rho_edge to it when a PV budget field is written, mpas_pv_diagnostics.F:1512-1516)";
  return nullptr;
}

bool queried_by_diagnostics(const std::string& name) {
  for (const char* f : kCloudFields)
    if (name == f) return true;
  for (const char* f : kPvFields)
    if (name == f) return true;
  // IS:62-306 (mpas_isobaric_diagnostics.cpp isobaric_diagnostics_compute)
  static const char* const kIsoGroups[] = {"relhum", "dewpoint",    "temperature", "height",
                                           "uzonal", "umeridional", "w",           "vorticity"};
  static const char* const kIsoLevels[] = {"50", "100", "200", "250", "500", "700", "850", "925"};
  for (const char* g : kIsoGroups)
    for (const char* l : kIsoLevels)
      if (name == std::string(g) + "_" + l + "hPa") return true;
  // IS:62-306, CV:227-487 (convective_diagnostics_compute), CV:53-85 and 501-525 (setup's inclusion counts, reset)
  static const char* const kOther[] = {
      "mslp",           "t_isobaric",          "z_isobaric",      "meanT_500_300",       "cape",
      "cin",            "lcl",                 "lfc",             "srh_0_1km",           "srh_0_3km",
      "uzonal_surface", "uzonal_1km",          "uzonal_6km",      "umeridional_surface", "umeridional_1km",
      "umeridional_6km", "temperature_surface", "dewpoint_surface", "updraft_helicity_max", "w_velocity_max",
      "wind_speed_level1_max"};
  for (const char* f : kOther)
    if (name == f) return true;
  return false;
}

void mpas_atm_diag_setup(DiagnosticsContext& c, const std::string& config_sounding_interval) {
  // MG:51-61: diagnostic_template_setup and isobaric / cloud / pv_diagnostics_setup only keep pool pointers
  convective_diagnostics_setup(c);
  soundings_setup(c, config_sounding_interval);  // MG:61
}

void mpas_atm_diag_update(DiagnosticsContext& c) {
  // MG:84-85: diagnostic_template_update is empty
  convective_diagnostics_update(c);
}

void mpas_atm_diag_compute(DiagnosticsContext& c) {
  // MG:114-119 in this order; diagnostic_template_compute is empty
  isobaric_diagnostics_compute(c);
  refuse_unported(c, "cloud_diagnostics_compute (mpas_cloud_diagnostics.F)", kCloudFields);
  convective_diagnostics_compute(c);
  refuse_unported(c, "pv_diagnostics_compute (mpas_pv_diagnostics.F)", kPvFields);
  refuse_unported(c, "pv_diagnostics_compute (mpas_pv_diagnostics.F)", kPvOnlyFields);
  soundings_compute(c);
}

void mpas_atm_diag_reset(DiagnosticsContext& c) {
  // MG:143-144: diagnostic_template_reset is empty
  convective_diagnostics_reset(c);
}

}  // namespace cppmpas::diag
