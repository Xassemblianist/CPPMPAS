// SPDX-License-Identifier: GPL-3.0-or-later
// check_physics_levels and check_cam_co2_year: refusals of the drivers asked before a run starts.
#include <string>

#include "core/error.hpp"
#include "physics/cam/cam_tables.hpp"
#include "physics/mpas_atmphys_control.hpp"

namespace cppmpas::phys {

// The bounds are the drivers' (the kMaxLevels of each scheme's header, written out here: this file is compiled by
// nvcc too, and the scheme headers' device code belongs to their own sources); unit_physics_levels pins them
constexpr int kMaxOznLevels = 64;  // module_ra_rrtmg.hpp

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
  // microphysics: module_mp_wsm6.cpp wsm6, mpas_atmphys_microphysics_thompson.cpp driver_microphysics (WSM6's 2:
  // mpas_atmphys_microphysics.cpp, the surface pressure of PI:950-964)
  cap(c.config_microp_scheme == "mp_wsm6", 2, 128 /* wsm6::kMaxLevels */, "config_microp_scheme = 'mp_wsm6'");
  cap(c.config_microp_scheme == "mp_thompson" || c.config_microp_scheme == "mp_thompson_aerosols", 3,
      128 /* thompson::kMaxLevels */, "config_microp_scheme = '" + c.config_microp_scheme + "'");
  // convection: mpas_atmphys_convection.cpp driver_convection (module_cu_gf.cpp's 3 levels, module_cu_kfeta.cpp's 2,
  // module_cu_tiedtke.cpp's 12: cumastr_new's ktop0 = max(12, kctop)). Lower bounds below 4 are refused first by
  // check_dycore_supported (nVertLevels < 4); they are the drivers' all the same
  cap(c.config_convection_scheme == "cu_grell_freitas", 3, 100 /* cu_gf::kMaxLevels */,
      "config_convection_scheme = 'cu_grell_freitas'");
  cap(c.config_convection_scheme == "cu_kain_fritsch", 2, 128 /* cu_kf::kMaxLevels */,
      "config_convection_scheme = 'cu_kain_fritsch'");
  cap(c.config_convection_scheme == "cu_tiedtke", 12, 100 /* cu_tiedtke::kMaxLevels */, "config_convection_scheme = 'cu_tiedtke'");
  cap(c.config_convection_scheme == "cu_ntiedtke", 1, 100 /* cu_ntiedtke::kMaxLevels */,
      "config_convection_scheme = 'cu_ntiedtke'");
  // the boundary layer: mpas_atmphys_pbl.cpp driver_pbl
  cap(c.config_pbl_scheme == "bl_ysu", 1, 128 /* ysu::kMaxLevels */, "config_pbl_scheme = 'bl_ysu'");
  cap(c.config_pbl_scheme == "bl_mynn", 4, 100 /* mynn::kMaxLevels */, "config_pbl_scheme = 'bl_mynn'");
  // the gravity-wave drag: mpas_atmphys_gwdo.cpp driver_gwdo_ysu (bl_gwdo reads level kpblmin = 2),
  // mpas_atmphys_driver_ugwp.cpp driver_gwdo_ugwp (bl_ugwp_run and the NGW launch level)
  cap(c.config_gwdo_scheme == "bl_ysu_gwdo", 2, 128 /* bl_gwdo::kMaxLevels */, "config_gwdo_scheme = 'bl_ysu_gwdo'");
  cap(c.config_gwdo_scheme == "bl_ugwp_gwdo", 4, 128 /* bl_ugwp::kMaxLevels */, "config_gwdo_scheme = 'bl_ugwp_gwdo'");
  // the cloud fraction: mpas_atmphys_radiation.cpp driver_cloudiness (cal_cldfra3)
  cap(c.config_radt_cld_scheme == "cld_fraction_thompson", 1, 128 /* cldfra3::kMaxLevels */,
      "config_radt_cld_scheme = 'cld_fraction_thompson'");
  // radiation: module_ra_rrtmg.cpp rrtmg_swrad (nlay = kte + 1 <= 128) and rrtmg_lwrad (nlayers >= kte + 1 <= 128)
  cap(c.config_radt_sw_scheme == "rrtmg_sw", 1, 127 /* rrtmg::RRTMG_SW_COL_MAX - 1 */,
      "config_radt_sw_scheme = 'rrtmg_sw'");
  cap(c.config_radt_lw_scheme == "rrtmg_lw", 1, 127 /* rrtmg::RRTMG_LW_SWEEP_MAX - 1 */,
      "config_radt_lw_scheme = 'rrtmg_lw'");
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
  // CAM's radozn (module_ra_cam.F:7825-7866) searches the interval of every column from the smallest kupper of the
  // columns and stops when each has one (kount = ncol); cam/cam_rad.cpp Column::radozn searches each column from its
  // own kupper, which is the same interval for non-decreasing OZONE_PLEV.TBL pressures only (pin, read by
  // camradinit's init_o3climatology before the run)
  const bool cam = c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw";
  if (cam && pin)
    for (int k = 1; k < nOznLevels; ++k)
      if (pin[k] < pin[k - 1])
        no("CAM radiation with OZONE_PLEV.TBL's pressures not ordered (radozn's multi-column search)");
  // the convective diagnostics' device loops (mpas_convective_diagnostics.cpp, GPU build): at most 256 layer
  // interfaces
  if (gpu && kte + 1 > 256) no("the GPU build with nVertLevels = " + std::to_string(kte) + " (more than 255)");
}

void check_physics_column_heights(const PhysicsConfig& c, double max_bottom_dz, double min_h_ktem2) {
  auto no = [](const std::string& what) {
    throw Error("physics: " + what + " has no verified port (refused before the run; MPAS reads outside its arrays)");
  };
  // New Tiedtke's downdraft detrainment (cu_ntiedtke.F90:2616-2621): itopde is set only at a level within 60 hPa of
  // the surface and is undefined otherwise (read at :2643-2648). A lowest layer below 300 m is thinner than 60 hPa
  // (60 hPa in 300 m needs an air density above 2 kg/m3)
  if (c.config_convection_scheme == "cu_ntiedtke" && max_bottom_dz >= 300.0)
    no("config_convection_scheme = 'cu_ntiedtke' with a lowest layer 300 m or thicker (" +
       std::to_string(max_bottom_dz) + " m: itopde of the downdraft, cu_ntiedtke.F90:2616-2648, may be undefined)");
  // Kain-Fritsch's KLCL = 1 (module_cu_kfeta.F:646-668, 716-730: the LCL at or below the lowest level reads Z0(0)) needs
  // a lowest layer thicker than DPMIN = 50 hPa: 250 m or more at an air density of 2 kg/m3 at most; the column kernel
  // stops there (physics/cu_kf.hpp), refused here before the run
  if (c.config_convection_scheme == "cu_kain_fritsch" && max_bottom_dz >= 250.0)
    no("config_convection_scheme = 'cu_kain_fritsch' with a lowest layer 250 m or thicker (" +
       std::to_string(max_bottom_dz) + " m: KLCL = 1, module_cu_kfeta.F:646-730)");
  // YSU's get_pblh (bl_ysu.F90:1625-1686): kthv and ktke are levels with zw1d <= 500 m; the searches start one above
  // them and stop at the exit safeguard k = kte-1, which a start at or above kte-1 never meets (they then read past
  // the column). Reached only when interface kte-2 is at most 500 m above the ground; the margin covers zq's rounding
  if (c.config_pbl_scheme == "bl_ysu" && min_h_ktem2 <= 500.0 * (1.0 + 1.e-6))
    no("config_pbl_scheme = 'bl_ysu' with interface nVertLevels-2 at most 500 m above the ground (" +
       std::to_string(min_h_ktem2) + " m: get_pblh's searches pass its exit safeguard, bl_ysu.F90:1625-1686)");
}

void check_rrtmg_lw_layers(const PhysicsConfig& c, int max_lw_layers) {
  constexpr int kRrtmgLwSweepMax = 128;  // rrtmg/rrtmg_lw_rtrnmc.hpp RRTMG_LW_SWEEP_MAX
  if (c.config_radt_lw_scheme == "rrtmg_lw" && max_lw_layers > kRrtmgLwSweepMax)
    throw Error("physics: config_radt_lw_scheme = 'rrtmg_lw' with " + std::to_string(max_lw_layers) +
                " layers (more than " + std::to_string(kRrtmgLwSweepMax) +
                "; rrtmg_lwrad: more than 128 layers, refused before the run)");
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
