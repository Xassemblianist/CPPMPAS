// SPDX-License-Identifier: GPL-3.0-or-later
// unit_physics_levels: the drivers' refusals that a run asks before it starts (physics/mpas_atmphys_levels.cpp):
// every scheme's column bounds just inside and just outside, the ozone levels and table order (RRTMG and CAM), the
// GPU build's 255 levels and the CAM radiation's co2 years. No reference has a column or a year outside these bounds,
// so only this test reaches the refusals.
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "physics/bl_gwdo.hpp"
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
#include "physics/rrtmg/rrtmg_lw_rtrnmc.hpp"
#include "physics/rrtmg/rrtmg_sw_stages.hpp"

// the bounds mpas_atmphys_levels.cpp writes out are the drivers' (each scheme's kMaxLevels)
static_assert(cppmpas::phys::wsm6::kMaxLevels == 128 && cppmpas::phys::thompson::kMaxLevels == 128);
static_assert(cppmpas::phys::cu_gf::kMaxLevels == 100 && cppmpas::phys::cu_kf::kMaxLevels == 128);
static_assert(cppmpas::phys::cu_tiedtke::kMaxLevels == 100 && cppmpas::phys::cu_ntiedtke::kMaxLevels == 100);
static_assert(cppmpas::phys::ysu::kMaxLevels == 128 && cppmpas::phys::mynn::kMaxLevels == 100);
static_assert(cppmpas::phys::bl_gwdo::kMaxLevels == 128 && cppmpas::phys::bl_ugwp::kMaxLevels == 128);
static_assert(cppmpas::phys::cldfra3::kMaxLevels == 128 && cppmpas::phys::kMaxOznLevels == 64);
static_assert(cppmpas::phys::rrtmg::RRTMG_SW_COL_MAX == 128 && cppmpas::phys::rrtmg::RRTMG_LW_SWEEP_MAX == 128);

using namespace cppmpas;
using namespace cppmpas::phys;

namespace {
int failures = 0;

PhysicsConfig base() {  // no scheme with a column bound, no RRTMG
  PhysicsConfig c;
  c.config_microp_scheme = c.config_convection_scheme = c.config_pbl_scheme = c.config_gwdo_scheme = "off";
  c.config_radt_cld_scheme = c.config_radt_lw_scheme = c.config_radt_sw_scheme = "off";
  return c;
}

void expect(bool refused, const std::string& what, const std::function<void()>& f, const std::string& want = "") {
  std::string msg;
  try {
    f();
  } catch (const Error& e) {
    msg = e.what();
  }
  if (refused != !msg.empty() || (refused && !want.empty() && msg.find(want) == std::string::npos)) {
    std::printf("FAIL %s: %s\n", what.c_str(),
                !msg.empty() ? ("refused: " + msg + (want.empty() ? "" : " (want: " + want + ")")).c_str() : "accepted");
    ++failures;
  }
}

void levels(const PhysicsConfig& c, const std::string& what, int lo, int hi) {
  for (int k : {lo - 1, lo, hi, hi + 1}) {
    expect(k < lo || k > hi, what + " nVertLevels " + std::to_string(k),
           [&] { check_physics_levels(c, k, 59, nullptr, false); },
           what + "' with nVertLevels = " + std::to_string(k));
  }
}
}  // namespace

int main() {
  struct Case {
    std::string PhysicsConfig::*option;
    const char* value;
    int lo, hi;
  };
  const std::vector<Case> cases = {
      {&PhysicsConfig::config_microp_scheme, "mp_wsm6", 2, 128},
      {&PhysicsConfig::config_microp_scheme, "mp_thompson", 3, 128},
      {&PhysicsConfig::config_microp_scheme, "mp_thompson_aerosols", 3, 128},
      {&PhysicsConfig::config_convection_scheme, "cu_grell_freitas", 3, 100},
      {&PhysicsConfig::config_convection_scheme, "cu_kain_fritsch", 2, 128},
      {&PhysicsConfig::config_convection_scheme, "cu_tiedtke", 12, 100},
      {&PhysicsConfig::config_convection_scheme, "cu_ntiedtke", 1, 100},
      {&PhysicsConfig::config_pbl_scheme, "bl_ysu", 1, 128},
      {&PhysicsConfig::config_pbl_scheme, "bl_mynn", 4, 100},
      {&PhysicsConfig::config_gwdo_scheme, "bl_ysu_gwdo", 2, 128},
      {&PhysicsConfig::config_gwdo_scheme, "bl_ugwp_gwdo", 4, 128},
      {&PhysicsConfig::config_radt_cld_scheme, "cld_fraction_thompson", 1, 128},
      {&PhysicsConfig::config_radt_sw_scheme, "rrtmg_sw", 1, 127},
      {&PhysicsConfig::config_radt_lw_scheme, "rrtmg_lw", 1, 127},
  };
  for (const auto& x : cases) {
    PhysicsConfig c = base();
    c.*x.option = x.value;
    levels(c, x.value, x.lo, x.hi);
  }
  // RRTMG LW's layers (nVertLevels + the buffer layers above the model top, lw_nlayers)
  {
    PhysicsConfig c = base();
    c.config_radt_lw_scheme = "rrtmg_lw";
    expect(false, "rrtmg_lw 128 layers", [&] { check_rrtmg_lw_layers(c, 128); });
    expect(true, "rrtmg_lw 129 layers", [&] { check_rrtmg_lw_layers(c, 129); });
    expect(false, "rrtmg_lw off 129 layers", [&] { check_rrtmg_lw_layers(base(), 129); });
  }
  // no scheme with a bound: any column
  expect(false, "no scheme, 300 levels", [&] { check_physics_levels(base(), 300, 59, nullptr, false); });
  // RRTMG with the ozone climatology: 64 ozone levels at most (LW+SW, LW-only, SW-only), OZONE_PLEV.TBL ordered (LW)
  struct RadPair {
    const char *lw, *sw;
  };
  for (const RadPair rp : {RadPair{"rrtmg_lw", "rrtmg_sw"}, RadPair{"rrtmg_lw", "off"}, RadPair{"off", "rrtmg_sw"}}) {
    PhysicsConfig c = base();
    c.config_radt_lw_scheme = rp.lw;
    c.config_radt_sw_scheme = rp.sw;
    const std::string tag = std::string(rp.lw) + "+" + rp.sw;
    expect(false, tag + " 64 ozone levels", [&] { check_physics_levels(c, 55, 64, nullptr, false); });
    expect(true, tag + " 65 ozone levels", [&] { check_physics_levels(c, 55, 65, nullptr, false); },
           "more than 64 ozone levels");
    const std::vector<real> ordered = {10, 20, 20, 30}, unordered = {10, 30, 20, 40};
    expect(false, tag + " ordered pin", [&] { check_physics_levels(c, 55, 4, ordered.data(), false); });
    expect(std::string(rp.lw) == "rrtmg_lw", tag + " unordered pin",
           [&] { check_physics_levels(c, 55, 4, unordered.data(), false); },
           "OZONE_PLEV.TBL's pressures not ordered");
    c.config_o3climatology = false;
    expect(false, tag + " no ozone climatology",
           [&] { check_physics_levels(c, 55, 65, unordered.data(), false); });
  }
  // the GPU build: 255 levels at most
  expect(false, "GPU 255 levels", [&] { check_physics_levels(base(), 255, 59, nullptr, true); });
  expect(true, "GPU 256 levels", [&] { check_physics_levels(base(), 256, 59, nullptr, true); },
         "the GPU build with nVertLevels = 256");
  expect(false, "CPU 256 levels", [&] { check_physics_levels(base(), 256, 59, nullptr, false); });
  // the column heights: New Tiedtke's lowest layer below 300 m, KF's below 250 m, YSU's interface kte-2 above 500 m
  {
    PhysicsConfig c = base();
    c.config_convection_scheme = "cu_ntiedtke";
    expect(false, "cu_ntiedtke bottom 299 m", [&] { check_physics_column_heights(c, 299.0, 20000.0); });
    expect(true, "cu_ntiedtke bottom 301 m", [&] { check_physics_column_heights(c, 301.0, 20000.0); },
           "config_convection_scheme = 'cu_ntiedtke' with a lowest layer 300 m or thicker");
    c.config_convection_scheme = "cu_kain_fritsch";
    expect(false, "cu_kain_fritsch bottom 249 m", [&] { check_physics_column_heights(c, 249.0, 20000.0); });
    expect(true, "cu_kain_fritsch bottom 251 m", [&] { check_physics_column_heights(c, 251.0, 20000.0); },
           "config_convection_scheme = 'cu_kain_fritsch' with a lowest layer 250 m or thicker");
    PhysicsConfig y = base();
    y.config_pbl_scheme = "bl_ysu";
    expect(true, "bl_ysu interface kte-2 at 499 m", [&] { check_physics_column_heights(y, 50.0, 499.0); },
           "config_pbl_scheme = 'bl_ysu' with interface nVertLevels-2 at most 500 m");
    expect(false, "bl_ysu interface kte-2 at 501 m", [&] { check_physics_column_heights(y, 50.0, 501.0); });
    expect(false, "no scheme, 1000 m bottom, 100 m top", [&] { check_physics_column_heights(base(), 1000.0, 100.0); });
  }
  // CAM's radozn: OZONE_PLEV.TBL ordered (cam_lw or cam_sw, whatever config_o3climatology says)
  for (const char* which : {"lw", "sw"}) {
    PhysicsConfig c = base();
    if (std::string(which) == "lw") c.config_radt_lw_scheme = "cam_lw";
    else c.config_radt_sw_scheme = "cam_sw";
    c.config_o3climatology = false;
    const std::vector<real> ordered = {10, 20, 20, 30}, unordered = {10, 30, 20, 40};
    expect(false, std::string("cam_") + which + " ordered pin",
           [&] { check_physics_levels(c, 55, 4, ordered.data(), false); });
    expect(true, std::string("cam_") + which + " unordered pin",
           [&] { check_physics_levels(c, 55, 4, unordered.data(), false); },
           "CAM radiation with OZONE_PLEV.TBL's pressures not ordered");
  }
  // CAM's co2 years 1869 .. 2100 (cam_lw or cam_sw); RRTMG reads no year
  for (const char* which : {"lw", "sw"}) {
    PhysicsConfig c = base();
    if (std::string(which) == "lw") c.config_radt_lw_scheme = "cam_lw";
    else c.config_radt_sw_scheme = "cam_sw";
    for (int y : {1868, 1869, 2100, 2101})
      expect(y < 1869 || y > 2100, std::string("cam_") + which + " year " + std::to_string(y),
             [&] { check_cam_co2_year(c, y); }, "the CAM radiation in the year " + std::to_string(y));
  }
  expect(false, "RRTMG year 2101", [&] { check_cam_co2_year(base(), 2101); });
  if (failures == 0) std::printf("OK physics levels and CAM years\n");
  return failures == 0 ? 0 : 1;
}
