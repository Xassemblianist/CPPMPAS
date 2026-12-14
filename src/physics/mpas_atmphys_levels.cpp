// SPDX-License-Identifier: GPL-3.0-or-later
// check_physics_levels and check_cam_co2_year: refusals of the drivers asked before a run starts.
#include <string>

#include "core/error.hpp"
#include "physics/bl_gwdo.hpp"
#include "physics/cam/cam_tables.hpp"
#include "physics/bl_mynn.hpp"
#include "physics/bl_ugwp.hpp"
#include "physics/bl_ysu.hpp"
#include "physics/cu_gf.hpp"
#include "physics/cu_kf.hpp"
#include "physics/cu_ntiedtke.hpp"
#include "physics/cu_tiedtke.hpp"
#include "physics/module_ra_rrtmg.hpp"
#include "physics/mp_thompson.hpp"
#include "physics/mp_thompson_cldfra3.hpp"
#include "physics/mp_wsm6.hpp"
#include "physics/mpas_atmphys_control.hpp"

namespace cppmpas::phys {

void check_physics_levels(const PhysicsConfig& c, int nVertLevels, int nOznLevels, const real* pin, bool gpu) {
  const int kte = nVertLevels;
  auto no = [](const std::string& what) {
    throw Error("physics: " + what + " has no verified port (refused before the run; the driver would stop at its "
                "first call)");
  };
  auto cap = [&](bool on, int lo, int hi, const std::string& what) {
    if (on && (kte < lo || kte > hi))
      no(what + " with nVertLevels = " + std::to_string(kte) + " (outside " + std::to_string(lo) + " .. " +
         std::to_string(hi) + ")");
  };
  // microphysics: module_mp_wsm6.cpp wsm6, mpas_atmphys_microphysics_thompson.cpp driver_microphysics
  cap(c.config_microp_scheme == "mp_wsm6", 1, wsm6::kMaxLevels, "config_microp_scheme = 'mp_wsm6'");
  cap(c.config_microp_scheme == "mp_thompson" || c.config_microp_scheme == "mp_thompson_aerosols", 3,
      thompson::kMaxLevels, "config_microp_scheme = '" + c.config_microp_scheme + "'");
  // convection: mpas_atmphys_convection.cpp driver_convection
  cap(c.config_convection_scheme == "cu_grell_freitas", 1, cu_gf::kMaxLevels,
      "config_convection_scheme = 'cu_grell_freitas'");
  cap(c.config_convection_scheme == "cu_kain_fritsch", 1, cu_kf::kMaxLevels,
      "config_convection_scheme = 'cu_kain_fritsch'");
  cap(c.config_convection_scheme == "cu_tiedtke", 1, cu_tiedtke::kMaxLevels, "config_convection_scheme = 'cu_tiedtke'");
  cap(c.config_convection_scheme == "cu_ntiedtke", 1, cu_ntiedtke::kMaxLevels,
      "config_convection_scheme = 'cu_ntiedtke'");
  // the boundary layer: mpas_atmphys_pbl.cpp driver_pbl
  cap(c.config_pbl_scheme == "bl_ysu", 1, ysu::kMaxLevels, "config_pbl_scheme = 'bl_ysu'");
  cap(c.config_pbl_scheme == "bl_mynn", 4, mynn::kMaxLevels, "config_pbl_scheme = 'bl_mynn'");
  // the gravity-wave drag: mpas_atmphys_gwdo.cpp driver_gwdo_ysu (bl_gwdo reads level kpblmin = 2),
  // mpas_atmphys_driver_ugwp.cpp driver_gwdo_ugwp (bl_ugwp_run and the NGW launch level)
  cap(c.config_gwdo_scheme == "bl_ysu_gwdo", 2, bl_gwdo::kMaxLevels, "config_gwdo_scheme = 'bl_ysu_gwdo'");
  cap(c.config_gwdo_scheme == "bl_ugwp_gwdo", 4, bl_ugwp::kMaxLevels, "config_gwdo_scheme = 'bl_ugwp_gwdo'");
  // the cloud fraction: mpas_atmphys_radiation.cpp driver_cloudiness (cal_cldfra3)
  cap(c.config_radt_cld_scheme == "cld_fraction_thompson", 1, cldfra3::kMaxLevels,
      "config_radt_cld_scheme = 'cld_fraction_thompson'");
  // RRTMG with the ozone climatology (o3input = 2): module_ra_rrtmg.cpp check_effective_radii (LW and SW) and the
  // o3vmr diagnostic of driver_radiation_lw, whose vinterp_ozn has a port for non-decreasing OZONE_PLEV.TBL
  // pressures only (pin, read by init_o3climatology before the run)
  const bool rrtmg = c.config_radt_lw_scheme == "rrtmg_lw" || c.config_radt_sw_scheme == "rrtmg_sw";
  if (rrtmg && c.config_o3climatology) {
    if (nOznLevels > kMaxOznLevels)
      no("RRTMG with config_o3climatology and nOznLevels = " + std::to_string(nOznLevels) + " (more than " +
         std::to_string(kMaxOznLevels) + " ozone levels)");
    if (c.config_radt_lw_scheme == "rrtmg_lw" && pin)
      for (int k = 1; k < nOznLevels; ++k)
        if (pin[k] < pin[k - 1])
          no("rrtmg_lw with config_o3climatology and OZONE_PLEV.TBL's pressures not ordered (vinterp_ozn's "
             "multi-column search in the o3vmr diagnostic)");
  }
  // the convective diagnostics' device loops (mpas_convective_diagnostics.cpp, GPU build): at most 256 layer
  // interfaces
  if (gpu && kte + 1 > 256) no("the GPU build with nVertLevels = " + std::to_string(kte) + " (more than 255)");
}

void check_cam_co2_year(const PhysicsConfig& c, int year) {
  if (c.config_radt_lw_scheme != "cam_lw" && c.config_radt_sw_scheme != "cam_sw") return;
  // mpas_atmphys_radiation_cam.cpp (RC:418-427): the co2 of the year and the next, yrdata(1) = 1869 .. yrdata(cyr)
  const int nyrm = year - cam::yrdata[0] + 1, nyrp = nyrm + 1;
  if (nyrm < 1 || nyrp > cam::cyr)
    throw Error("physics: the CAM radiation in the year " + std::to_string(year) + " (outside " +
                std::to_string(cam::yrdata[0]) + " .. " + std::to_string(cam::yrdata[cam::cyr - 2]) +
                ": the co2 data hold the year and the next, RC:418-427) has no verified port (refused before the run)");
}

}  // namespace cppmpas::phys
