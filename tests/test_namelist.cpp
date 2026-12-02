// SPDX-License-Identifier: GPL-3.0-or-later
// Unit test of src/core/namelist.cpp on variants of a reference namelist.atmosphere: the values read_init_config
// gives (bit for bit, as gfortran's namelist read of MPAS gives them), and the forms that are errors.
//  * reals: d exponents, a value that underflows to +0.0 is the accepted 0.0 (gfortran reads it as +0.0), -0.0 and
//    one that underflows to -0.0 are not (the sign of zero reaches the results: dss = config_xnutr * ...);
//  * integers: a value outside a 32-bit integer is an error (gfortran's read fails, MPAS stops);
//  * logicals and names in any case; character values in ' or ", '' inside; at most StrKIND = 512 characters;
//  * a second group of the same name is an error (MPAS reads only the first, gen_inc.c:855-857);
//  * separators: what gfortran reads (a comment before =, ", ," between assignments) and where its read fails
//    (two commas before =, no separator after a character value); effective_namelist normalises reals;
//  * the line of an error is the line of the option's name;
//  * active_scalars of the accepted physics options;
//  * with the argument 'locale' only: reals read the same when the process's LC_NUMERIC has ',' as its decimal
//    point (a de_DE, fr_FR or tr_TR locale must be installed).
//
// usage: test_namelist <reference namelist.atmosphere (MW)> <scratch dir> [locale]
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <clocale>
#include <cstring>
#include <fstream>
#include <iterator>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/namelist.hpp"
#include "physics/mpas_atmphys_control.hpp"

using namespace cppmpas;

static int fails = 0;
static void expect(bool ok, const std::string& what) {
  if (!ok) {
    std::printf("FAIL %s\n", what.c_str());
    ++fails;
  }
}
static std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, 8);
  return b;
}

int main(int argc, char** argv) {
  if (argc != 3 && !(argc == 4 && std::string(argv[3]) == "locale")) {
    std::printf("usage: test_namelist <namelist.atmosphere> <scratch dir> [locale]\n");
    return 2;
  }
  const bool locale_only = argc == 4;  // the ',' locale check alone: it needs such a locale installed
  std::string ref;
  {
    std::ifstream in(argv[1]);
    std::stringstream ss;
    ss << in.rdbuf();
    ref = ss.str();
  }
  const std::string path = std::string(argv[2]) + "/test_namelist.nml";
  // the reference with one substitution (the pattern must match once)
  auto variant = [&](const std::string& pattern, const std::string& repl) {
    const std::regex re(pattern);
    const auto n = std::distance(std::sregex_iterator(ref.begin(), ref.end(), re), std::sregex_iterator());
    if (n != 1) {
      std::printf("test setup: %s matched %ld times\n", pattern.c_str(), static_cast<long>(n));
      std::exit(2);
    }
    std::ofstream(path) << std::regex_replace(ref, re, repl);
  };
  auto read = [&](const std::string& pattern, const std::string& repl) {
    variant(pattern, repl);
    return read_init_config(path);
  };
  auto error_of = [&](const std::string& pattern, const std::string& repl) -> std::string {
    variant(pattern, repl);
    try {
      (void)read_init_config(path);
    } catch (const Error& e) {
      return e.what();
    } catch (const std::exception& e) {
      return std::string("not a cppmpas::Error: ") + e.what();
    }
    return "(no error)";
  };
  auto refused = [&](const char* name, const std::string& pattern, const std::string& repl, const std::string& text) {
    const std::string e = error_of(pattern, repl);
    expect(e.find(text) != std::string::npos && e.rfind("not a cppmpas::Error", 0) != 0,
           std::string(name) + ": want '" + text + "', got: " + e);
  };

  if (!locale_only) {
  // --- the reference itself
  {
    const InitConfig c = read("config_zd = 10500.0", "config_zd = 10500.0");
    expect(c.config_zd == 10500.0 && c.config_xnutr == 0.1 && c.config_dt == 6.0 && c.config_len_disp == 577.35 &&
               !c.config_h_ScaleWithMesh && c.config_start_time == "0000-01-01_00:00:00" &&
               c.config_microp_scheme == "suite" && c.config_physics_suite == "none",
           "reference values");
  }
  // --- reals
  expect(bits(read("config_zd = 10500.0", "config_zd = 1.05d4").config_zd) == bits(10500.0), "1.05d4 is 10500.0");
  expect(bits(read("config_zd = 10500.0", "config_zd = 105D2").config_zd) == bits(10500.0), "105D2 is 10500.0");
  {
    const InitConfig c = read("config_xnutr = 0.1", "config_xnutr = 1e-400");
    expect(bits(c.config_xnutr) == 0, "1e-400 underflows to +0.0, the accepted 0.0");
  }
  expect(bits(read("config_xnutr = 0.1", "config_xnutr = 0.0e0").config_xnutr) == 0, "0.0e0 is +0.0");
  refused("negative zero", "config_xnutr = 0.1", "config_xnutr = -0.0", "config_xnutr = -0.0 has no verified port");
  refused("underflow to negative zero", "config_xnutr = 0.1", "config_xnutr = -1e-400",
          "config_xnutr = -1e-400 has no verified port");
  refused("real overflow", "config_xnutr = 0.1", "config_xnutr = 1e999", "config_xnutr = 1e999 has no verified port");
  // the value on the next line (gfortran reads it); a comment between '=' and the value is refused
  expect(bits(read("config_zd = 10500.0", "config_zd =\n      10500.0").config_zd) == bits(10500.0),
         "value on the line after '='");
  refused("comment after '='", "config_zd = 10500.0", "config_zd = ! c\n 10500.0", "config_zd has no value");
  // --- integers
  refused("integer above 2^31-1", "config_number_of_sub_steps = 6", "config_number_of_sub_steps = 2147483648",
          "config_number_of_sub_steps = 2147483648 is not a 32-bit integer");
  refused("integer below -2^31", "config_number_of_sub_steps = 6", "config_number_of_sub_steps = -2147483649",
          "is not a 32-bit integer");
  refused("integer beyond 64 bits", "config_number_of_sub_steps = 6",
          "config_number_of_sub_steps = 99999999999999999999", "is not a 32-bit integer");
  refused("integer in range, not a reference value", "config_number_of_sub_steps = 6",
          "config_number_of_sub_steps = 2147483647", "config_number_of_sub_steps = 2147483647 has no verified port");
  // --- logicals, names, characters
  expect(read("config_h_ScaleWithMesh = false", "CONFIG_H_SCALEWITHMESH = .t.").config_h_ScaleWithMesh,
         "CONFIG_H_SCALEWITHMESH = .t. is true");
  expect(read("config_h_ScaleWithMesh = false", "config_h_scalewithmesh = T").config_h_ScaleWithMesh,
         "config_h_scalewithmesh = T is true");
  expect(!read("config_h_ScaleWithMesh = false", "config_h_ScaleWithMesh = .FALSE.").config_h_ScaleWithMesh,
         ".FALSE. is false");
  expect(read("config_start_time = '0000-01-01_00:00:00'", "config_start_time = \"0000-01-01_00:00:00\"")
                 .config_start_time == "0000-01-01_00:00:00",
         "a double-quoted character value");
  refused("'' inside quotes", "config_physics_suite = 'none'", "config_physics_suite = 'no''ne'",
          "config_physics_suite = 'no'ne' has no verified port");
  refused("longer than StrKIND", "config_physics_suite = 'none'",
          "config_physics_suite = '" + std::string(513, 'x') + "'", "is not at most StrKIND = 512 characters long");
  // --- groups
  {
    // disjoint keys: config_zd in the first group, config_xnutr in the second (merged, they would read without error)
    variant("    config_xnutr = 0.1\n", "/\n&damping\n    config_xnutr = 0.1\n");
    std::string e = "(no error)";
    try {
      (void)read_namelist_file(path);
    } catch (const Error& x) {
      e = x.what();
    }
    expect(e.find("group &damping appears twice") != std::string::npos, "a second &damping group: " + e);
  }
  // --- the line of an error is the line of the name (here 2 lines above its '=')
  {
    variant("    config_xnutr = 0.1\n", "    config_xnutr = 0.1\n    config_not_an_option\n\n = 1\n");
    std::string e;
    try {
      (void)read_namelist_file(path);
    } catch (const Error& x) {
      e = x.what();
    }
    int line = 0;
    {
      std::ifstream in(path);
      std::string l;
      for (int n = 1; std::getline(in, l); ++n)
        if (l.find("config_not_an_option") != std::string::npos) line = n;
    }
    expect(e.find(path + ":" + std::to_string(line) + ": config_not_an_option is not an option") != std::string::npos,
           "error line: " + e);
  }
  // --- separators as gfortran reads them: a comment between the name and '=' and ', ,' between assignments are
  // read; two ',' before '=' and a character value followed by a name with no separator make gfortran's read fail
  expect(bits(read("config_zd = 10500.0", "config_zd ! c\n = 10500.0").config_zd) == bits(10500.0),
         "a comment between the name and '='");
  expect(bits(read("config_zd = 10500.0\n", "config_zd = 10500.0, ,").config_xnutr) == bits(0.1),
         "', ,' between assignments");
  refused("two commas before '='", "config_zd = 10500.0", "config_zd , , = 10500.0",
          "more than one ',' between config_zd and '='");
  refused("no separator after a character value", "config_physics_suite = 'none'",
          "config_physics_suite = 'none'config_microp_scheme = 'suite'",
          "no separator after the character value of config_physics_suite");
  // --- effective_namelist gives the normalised value: a real as the reference spells the same double
  {
    variant("config_zd = 10500.0", "config_zd = 1.05d4");
    expect(effective_namelist(path).at("config_zd") == "10500.0", "effective_namelist: 1.05d4 -> 10500.0");
  }
  // --- active scalars
  {
    InitConfig c;
    c.config_physics_suite = "none";
    expect(active_scalars(c) == std::vector<std::string>{"qv"}, "microphysics 'suite' of the suite 'none': qv");
    c.config_microp_scheme = "mp_kessler";
    expect(active_scalars(c) == std::vector<std::string>{"qv", "qc", "qr"}, "mp_kessler: qv, qc, qr");
    c.config_microp_scheme = "mp_wsm6";
    expect(active_scalars(c) == std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg"},
           "mp_wsm6: qv, qc, qr, qi, qs, qg");
    // the mesoscale_reference suite: mp_wsm6, cu_ntiedtke, bl_ysu (mpas_atmphys_control.F:157-166)
    InitConfig mr;
    mr.config_physics_suite = "mesoscale_reference";
    expect(active_scalars(mr) == std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg"},
           "mesoscale_reference: qv, qc, qr, qi, qs, qg");
    mr.config_microp_scheme = "off";
    expect(active_scalars(mr) == std::vector<std::string>{"qv", "qc", "qi"},
           "mesoscale_reference without microphysics: qc, qi of cu_ntiedtke_in / bl_ysu_in");
    // the convection_permitting suite: mp_thompson, cu_grell_freitas, bl_mynn (mpas_atmphys_control.F:143-153)
    InitConfig cp;
    cp.config_physics_suite = "convection_permitting";
    expect(active_scalars(cp) == std::vector<std::string>{"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr"},
           "convection_permitting: qv, qc, qr, qi, qs, qg, ni, nr");
    cp.config_microp_scheme = "off";
    expect(active_scalars(cp) == std::vector<std::string>{"qv", "qc", "qi", "qs", "ni"},
           "convection_permitting without microphysics: qc, qi, qs, ni of bl_mynn_in");
    {  // check_physics_supported: RGCP's convection_permitting options, then the same as a restart run (refused)
      phys::PhysicsConfig p;
      p.config_physics_suite = "convection_permitting";
      p.config_microp_scheme = "mp_thompson";
      p.config_convection_scheme = "cu_grell_freitas";
      p.config_pbl_scheme = "bl_mynn";
      p.config_gwdo_scheme = "bl_ysu_gwdo";
      p.config_radt_lw_scheme = "rrtmg_lw";
      p.config_radt_sw_scheme = "rrtmg_sw";
      p.config_radt_cld_scheme = "cld_fraction";
      p.config_sfclayer_scheme = "sf_mynn";
      p.config_lsm_scheme = "sf_noah";
      p.config_les_model = "none";
      p.config_bucket_update = p.config_conv_interval = p.config_pbl_interval = p.config_sounding_interval = "none";
      p.config_radtlw_interval = p.config_radtsw_interval = "00:30:00";
      bool ok = true;
      try {
        phys::check_physics_supported(p);
      } catch (const Error& e) {
        ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(ok, "check_physics_supported accepts RGCP's convection_permitting options");
      // a restart run with RGCP's options: RGCPR (mpas842-dbl-rgcpr-001)
      p.config_do_restart = true;
      ok = true;
      try {
        phys::check_physics_supported(p);
      } catch (const Error& e) {
        ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(ok, "check_physics_supported accepts a convection_permitting restart with RGCP's options");
      {  // a part of an override set stays refused in a restart run as well
        phys::PhysicsConfig q = p;
        q.config_conv_interval = "00:30:00";
        bool refused = false;
        try {
          phys::check_physics_supported(q);
        } catch (const Error& e) {
          refused = std::string(e.what()).find("a part of RGOV's cadences") != std::string::npos;
        }
        expect(refused, "check_physics_supported refuses config_conv_interval alone in a convection_permitting restart");
      }
      p.config_do_restart = false;
      auto refuses_cp = [&](phys::PhysicsConfig q, const std::string& text) {
        try {
          phys::check_physics_supported(q);
        } catch (const Error& e) {
          return std::string(e.what()).find(text) != std::string::npos;
        }
        return false;
      };
      auto accepts_cp = [&](const phys::PhysicsConfig& x) {
        try {
          phys::check_physics_supported(x);
        } catch (const Error& e) {
          std::printf("  unexpected: %s\n", e.what());
          return false;
        }
        return true;
      };
      // RGCPSST, RGCPOV and RGCPOFF: RGSST's, RGOV's and RGOFF's overrides with convection_permitting, each accepted
      // whole and alone, in a forecast and in a restart run; RGCPOFF's set has no config_ysu_pblmix (YSU's only)
      phys::PhysicsConfig cpsst = p, cpov = p, cpoff = p;
      cpsst.config_sst_update = cpsst.config_sstdiurn_update = cpsst.config_deepsoiltemp_update = true;
      cpov.config_radtlw_interval = "01:00:00";
      cpov.config_radtsw_interval = "00:20:00";
      cpov.config_bucket_update = "00:50:00";
      cpov.config_conv_interval = "00:30:00";
      cpov.config_pbl_interval = "00:24:00";
      cpoff.config_convection_scheme = cpoff.config_gwdo_scheme = "off";
      cpoff.config_radt_cld_scheme = "cld_incidence";
      cpoff.config_sfc_albedo = cpoff.config_sfc_snowalbedo = false;
      bool cp_sets = accepts_cp(cpsst) && accepts_cp(cpov) && accepts_cp(cpoff);
      for (phys::PhysicsConfig* x : {&cpsst, &cpov, &cpoff}) x->config_do_restart = true;
      cp_sets = cp_sets && accepts_cp(cpsst) && accepts_cp(cpov) && accepts_cp(cpoff);
      for (phys::PhysicsConfig* x : {&cpsst, &cpov, &cpoff}) x->config_do_restart = false;
      expect(cp_sets, "check_physics_supported accepts RGCPSST's, RGCPOV's and RGCPOFF's overrides each, also restarted");
      {  // the soundings (RGSND, mpas842-dbl-rgsnd-001): an interval of whole time steps on a cold start
        phys::PhysicsConfig snd = p;
        snd.config_dt = 600.0;
        snd.config_greeness_update = "24:00:00";  // the Registry defaults, as RGCPSND runs them
        snd.config_camrad_abs_update = "06:00:00";
        snd.config_radt_cld_overlap = "maximum_random";
        snd.config_radt_cld_dcorrlen = "constant";
        snd.config_bucket_radt = 1.0e9;
        snd.config_bucket_rainc = snd.config_bucket_rainnc = 100.0;
        snd.config_sounding_interval = "01:00:00";
        expect(accepts_cp(snd), "check_physics_supported accepts config_sounding_interval = '01:00:00' with dt 600 s");
        snd.config_sounding_interval = "1_00:00:00";
        expect(accepts_cp(snd), "check_physics_supported accepts config_sounding_interval = '1_00:00:00'");
        snd.config_sounding_interval = "00:15:00";
        expect(refuses_cp(snd, "not a whole number of time steps"),
               "check_physics_supported refuses a sounding interval of 15 min with dt 600 s");
        snd.config_sounding_interval = "01:00:00";
        snd.config_dt = 700.0;
        expect(refuses_cp(snd, "not a whole number of time steps"),
               "check_physics_supported refuses a sounding interval of 1 h with dt 700 s");
        snd.config_dt = 600.0;
        snd.config_do_restart = true;
        expect(refuses_cp(snd, "with config_do_restart = true"),
               "check_physics_supported refuses the soundings in a restart run");
      }
      phys::PhysicsConfig q = p;
      q.config_bucket_update = "00:50:00";
      expect(refuses_cp(q, "a part of RGOV's cadences"),
             "check_physics_supported refuses config_bucket_update alone with convection_permitting");
      q = cpov;
      q.config_radtsw_interval = "00:30:00";
      expect(refuses_cp(q, "a part of RGOV's cadences"),
             "check_physics_supported refuses RGCPOV without its SW interval");
      q = cpsst;
      q.config_sstdiurn_update = false;
      expect(refuses_cp(q, "a part of RGSST's surface updates"),
             "check_physics_supported refuses a part of RGCPSST");
      q = p;
      q.config_convection_scheme = "off";
      expect(refuses_cp(q, "a part of RGCPOFF's switches"),
             "check_physics_supported refuses only the convection off with convection_permitting");
      q = cpoff;
      q.config_sfc_snowalbedo = true;
      expect(refuses_cp(q, "a part of RGCPOFF's switches"),
             "check_physics_supported refuses RGCPOFF without config_sfc_snowalbedo = false");
      q = p;
      q.config_sfc_albedo = false;
      expect(refuses_cp(q, "a part of RGCPOFF's switches"),
             "check_physics_supported refuses config_sfc_albedo = false alone with convection_permitting");
      q = cpoff;
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "the overrides of RGSST, RGOV and RGOFF together"),
             "check_physics_supported refuses RGCPOFF with RGCPSST");
      q = cpov;
      q.config_convection_scheme = q.config_gwdo_scheme = "off";
      q.config_radt_cld_scheme = "cld_incidence";
      q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
      expect(refuses_cp(q, "the overrides of RGSST, RGOV and RGOFF together"),
             "check_physics_supported refuses RGCPOV with RGCPOFF");
      // Noah-MP is proven with mesoscale_reference only (RGNMP)
      q = p;
      q.config_lsm_scheme = "sf_noahmp";
      expect(refuses_cp(q, "config_lsm_scheme = 'sf_noahmp' (convection_permitting: 'sf_noah')"),
             "check_physics_supported refuses sf_noahmp with convection_permitting");
      phys::PhysicsConfig m = p;
      m.config_physics_suite = "mesoscale_reference";
      m.config_microp_scheme = "mp_wsm6";
      m.config_convection_scheme = "cu_ntiedtke";
      m.config_pbl_scheme = "bl_ysu";
      m.config_sfclayer_scheme = "sf_monin_obukhov_rev";
      m.config_lsm_scheme = "sf_noahmp";
      bool nmp_ok = true;
      try {
        phys::check_physics_supported(m);
      } catch (const Error& e) {
        nmp_ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(nmp_ok, "check_physics_supported accepts RGNMP's mesoscale_reference with sf_noahmp");
      // Noah-MP and Kain-Fritsch are each proven only as the single change to mesoscale_reference
      q = m;
      q.config_conv_interval = "00:30:00";
      expect(refuses_cp(q, "config_conv_interval = '00:30:00' with config_lsm_scheme = 'sf_noahmp'"),
             "check_physics_supported refuses an RGOV cadence with sf_noahmp");
      q = m;
      q.config_sst_update = true;
      expect(refuses_cp(q, "config_sst_update = true with config_lsm_scheme = 'sf_noahmp'"),
             "check_physics_supported refuses config_sst_update with sf_noahmp");
      q = m;
      q.config_convection_scheme = "cu_kain_fritsch";
      expect(refuses_cp(q, "config_lsm_scheme = 'sf_noahmp' with config_convection_scheme = 'cu_kain_fritsch'"),
             "check_physics_supported refuses sf_noahmp with cu_kain_fritsch");
      q.config_lsm_scheme = "sf_noah";
      q.config_sfc_albedo = false;
      expect(refuses_cp(q, "config_sfc_albedo = false with config_convection_scheme = 'cu_kain_fritsch'"),
             "check_physics_supported refuses config_sfc_albedo = false with cu_kain_fritsch");
      // RGSST, RGOV and RGOFF: each set of overrides is accepted whole and alone
      phys::PhysicsConfig r = m;
      r.config_lsm_scheme = "sf_noah";
      auto accepts = [&](const phys::PhysicsConfig& x) {
        try {
          phys::check_physics_supported(x);
        } catch (const Error& e) {
          std::printf("  unexpected: %s\n", e.what());
          return false;
        }
        return true;
      };
      phys::PhysicsConfig sst = r, ov = r, off = r;
      sst.config_sst_update = sst.config_sstdiurn_update = sst.config_deepsoiltemp_update = true;
      ov.config_radtlw_interval = "01:00:00";
      ov.config_radtsw_interval = "00:20:00";
      ov.config_bucket_update = "00:50:00";
      ov.config_conv_interval = "00:30:00";
      ov.config_pbl_interval = "00:24:00";
      off.config_convection_scheme = off.config_gwdo_scheme = "off";
      off.config_radt_cld_scheme = "cld_incidence";
      off.config_sfc_albedo = off.config_sfc_snowalbedo = false;
      off.config_ysu_pblmix = true;
      expect(accepts(r) && accepts(sst) && accepts(ov) && accepts(off),
             "check_physics_supported accepts mesoscale_reference and RGSST's, RGOV's and RGOFF's overrides each");
      {  // the soundings only with the configurations of RGSND (mesoscale_reference), RGKFSND (with cu_kain_fritsch)
         // and RGCPSND (convection_permitting): the suite's schemes, every other physics option at its default
        auto with_snd = [](phys::PhysicsConfig x) {
          x.config_dt = 600.0;
          x.config_sounding_interval = "01:00:00";
          x.config_greeness_update = "24:00:00";
          x.config_camrad_abs_update = "06:00:00";
          x.config_radt_cld_overlap = "maximum_random";
          x.config_radt_cld_dcorrlen = "constant";
          x.config_bucket_radt = 1.0e9;
          x.config_bucket_rainc = x.config_bucket_rainnc = 100.0;
          return x;
        };
        const std::string w = " with config_sounding_interval = '01:00:00'";
        // refused by check_physics_supported with this option named, or by check_soundings_configuration alone (an
        // option the other checks refuse before it today)
        auto refuses_snd = [&](const phys::PhysicsConfig& x, const std::string& text) {
          try {
            phys::check_physics_supported(x);
          } catch (const Error& e) {
            return std::string(e.what()).find(text + w + " has no verified port") != std::string::npos;
          }
          return false;
        };
        auto refuses_snd_only = [&](const phys::PhysicsConfig& x, const std::string& text) {
          try {
            phys::check_soundings_configuration(x);
          } catch (const Error& e) {
            return std::string(e.what()).find(text + w + " has no verified port") != std::string::npos;
          }
          return false;
        };
        const phys::PhysicsConfig rgsnd = with_snd(r), rgcpsnd = with_snd(p);
        phys::PhysicsConfig rgkfsnd = rgsnd;
        rgkfsnd.config_convection_scheme = "cu_kain_fritsch";
        expect(accepts(rgsnd), "check_physics_supported accepts RGSND's soundings");
        expect(accepts(rgcpsnd), "check_physics_supported accepts RGCPSND's soundings with convection_permitting");
        expect(accepts(rgkfsnd), "check_physics_supported accepts RGKFSND's soundings with cu_kain_fritsch");
        // the configurations check_physics_supported accepted with the soundings before RGCPSND's check
        expect(refuses_snd(with_snd(sst), "config_sst_update = true"), "the soundings refused with RGSST's set");
        expect(refuses_snd(with_snd(ov), "config_radtlw_interval = '01:00:00'"), "the soundings refused with RGOV's set");
        expect(refuses_snd(with_snd(off), "config_convection_scheme = 'off'"), "the soundings refused with RGOFF's set");
        expect(refuses_snd(with_snd(cpsst), "config_sst_update = true"), "the soundings refused with RGCPSST's set");
        expect(refuses_snd(with_snd(cpov), "config_radtlw_interval = '01:00:00'"),
               "the soundings refused with RGCPOV's set");
        expect(refuses_snd(with_snd(cpoff), "config_convection_scheme = 'off'"),
               "the soundings refused with RGCPOFF's set");
        phys::PhysicsConfig x = rgsnd;
        x.config_convection_scheme = "cu_tiedtke";
        expect(refuses_snd(x, "config_convection_scheme = 'cu_tiedtke'"), "the soundings refused with cu_tiedtke");
        x = rgsnd;
        x.config_lsm_scheme = "sf_noahmp";
        expect(refuses_snd(x, "config_lsm_scheme = 'sf_noahmp'"), "the soundings refused with sf_noahmp");
        x = rgsnd;
        x.config_radt_cld_scheme = "cld_fraction_thompson";
        expect(refuses_snd(x, "config_radt_cld_scheme = 'cld_fraction_thompson'"),
               "the soundings refused with cld_fraction_thompson");
        x = rgsnd;
        x.config_sfclayer_scheme = "sf_monin_obukhov";
        expect(refuses_snd(x, "config_sfclayer_scheme = 'sf_monin_obukhov'"), "the soundings refused with sf_monin_obukhov");
        x = rgsnd;
        x.config_microp_scheme = "mp_thompson_aerosols";
        expect(refuses_snd(x, "config_microp_scheme = 'mp_thompson_aerosols'"),
               "the soundings refused with mp_thompson_aerosols");
        x = rgsnd;
        x.config_radt_lw_scheme = "cam_lw";
        x.config_radt_sw_scheme = "cam_sw";
        x.camdim1 = 4;
        expect(refuses_snd(x, "config_radt_lw_scheme = 'cam_lw'"), "the soundings refused with the CAM radiation");
        x = rgsnd;
        x.config_microp_re = true;
        expect(refuses_snd(x, "config_microp_re = true"), "the soundings refused with config_microp_re (RGRE)");
        x = rgcpsnd;
        x.config_microp_re = true;
        expect(refuses_snd(x, "config_microp_re = true"), "the soundings refused with config_microp_re (RGCPRE)");
        x = rgsnd;
        x.config_o3climatology = false;
        expect(refuses_snd(x, "config_o3climatology = false"), "the soundings refused with config_o3climatology false");
        x = rgsnd;
        x.config_bucket_rainc = 2.0;
        expect(refuses_snd(x, "config_bucket_rainc /= 100"), "the soundings refused with another config_bucket_rainc");
        x = rgcpsnd;
        x.config_ysu_pblmix = true;
        expect(refuses_snd(x, "config_ysu_pblmix = true"),
               "the soundings refused with config_ysu_pblmix and convection_permitting (no effect without YSU)");
        // options that other checks refuse before it today, and that other runs may verify without the soundings
        x = rgcpsnd;
        x.config_mynn_closure = 3.0;
        expect(refuses_snd_only(x, "config_mynn_closure /= 2.5"), "the soundings refused with another MYNN option");
        x = rgsnd;
        x.config_mynn_edmf = 0;
        expect(refuses_snd_only(x, "config_mynn_edmf /= 1"), "the soundings refused with a MYNN option with YSU");
        x = rgcpsnd;
        x.config_gfconv_closure_deep = 1;
        expect(refuses_snd_only(x, "config_gfconv_closure_deep /= 0"), "the soundings refused with a GF closure");
        x = rgsnd;
        x.config_IAU_option = "on";
        expect(refuses_snd_only(x, "config_IAU_option = 'on'"), "the soundings refused with the IAU");
        x = rgsnd;
        x.config_oml1d = true;
        expect(refuses_snd_only(x, "config_oml1d = true"), "the soundings refused with the ocean mixed layer");
        x = rgsnd;
        x.config_gwdo_scheme = "bl_ugwp_gwdo";
        expect(refuses_snd_only(x, "config_gwdo_scheme = 'bl_ugwp_gwdo'"), "the soundings refused with the UGWP");
        x.config_gwdo_scheme = "bl_ysu_gwdo";
        x.config_ngw_scheme = true;
        expect(refuses_snd_only(x, "config_ngw_scheme = true"), "the soundings refused with config_ngw_scheme");
        x = rgsnd;
        x.config_radt_cld_overlap = "random";
        expect(refuses_snd_only(x, "config_radt_cld_overlap = 'random'"), "the soundings refused with another overlap");
        x = rgsnd;
        x.config_microphysics_top = 30000.0;
        expect(refuses_snd_only(x, "config_microphysics_top /= 45000"),
               "the soundings refused with another config_microphysics_top");
        x = rgsnd;
        x.config_n_microp = 2;
        expect(refuses_snd_only(x, "config_n_microp /= 1"), "the soundings refused with config_n_microp 2");
        x = rgsnd;
        x.config_greeness_update = "12:00:00";
        expect(refuses_snd_only(x, "config_greeness_update = '12:00:00'"),
               "the soundings refused with another config_greeness_update");
        x = rgcpsnd;
        x.config_convection_scheme = "cu_kain_fritsch";
        expect(refuses_snd_only(x, "config_convection_scheme = 'cu_kain_fritsch'"),
               "the soundings refused with cu_kain_fritsch and convection_permitting");
        x = rgsnd;
        x.config_physics_suite = "none";
        expect(refuses_snd_only(x, "config_physics_suite = 'none'"), "the soundings refused without the physics suite");
      }
      q = sst;
      q.config_deepsoiltemp_update = false;
      expect(refuses_cp(q, "a part of RGSST's surface updates"), "check_physics_supported refuses a part of RGSST");
      q = ov;
      q.config_pbl_interval = "none";
      expect(refuses_cp(q, "a part of RGOV's cadences"), "check_physics_supported refuses a part of RGOV");
      q = r;
      q.config_convection_scheme = "off";
      expect(refuses_cp(q, "a part of RGOFF's switches"), "check_physics_supported refuses only the convection off");
      q = off;
      q.config_ysu_pblmix = false;
      expect(refuses_cp(q, "a part of RGOFF's switches"), "check_physics_supported refuses a part of RGOFF");
      q = off;
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "the overrides of RGSST, RGOV and RGOFF together"),
             "check_physics_supported refuses RGOFF with RGSST");
      q = ov;
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "the overrides of RGSST, RGOV and RGOFF together"),
             "check_physics_supported refuses RGOV with RGSST");
      // the Thompson cloud fraction: the single change to mesoscale_reference (RGCFT)
      phys::PhysicsConfig t = m;
      t.config_lsm_scheme = "sf_noah";
      t.config_radt_cld_scheme = "cld_fraction_thompson";
      bool cft_ok = true;
      try {
        phys::check_physics_supported(t);
      } catch (const Error& e) {
        cft_ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(cft_ok, "check_physics_supported accepts RGCFT's mesoscale_reference with cld_fraction_thompson");
      q = p;
      q.config_radt_cld_scheme = "cld_fraction_thompson";
      expect(refuses_cp(q, "config_radt_cld_scheme = 'cld_fraction_thompson' (convection_permitting: 'cld_fraction')"),
             "check_physics_supported refuses cld_fraction_thompson with convection_permitting");
      q = t;
      q.config_lsm_scheme = "sf_noahmp";
      expect(refuses_cp(q, "config_radt_cld_scheme = 'cld_fraction_thompson' with another single change"),
             "check_physics_supported refuses cld_fraction_thompson with sf_noahmp");
      q = t;
      q.config_pbl_interval = "00:24:00";
      expect(refuses_cp(q, "config_pbl_interval = '00:24:00' with config_radt_cld_scheme = 'cld_fraction_thompson'"),
             "check_physics_supported refuses an RGOV cadence with cld_fraction_thompson");
      q = t;
      q.config_convection_scheme = "off";
      expect(refuses_cp(q, "config_convection_scheme = 'off' with config_radt_cld_scheme = 'cld_fraction_thompson'"),
             "check_physics_supported refuses convection 'off' with cld_fraction_thompson");
      // the MM5 surface layer: the single change to mesoscale_reference (RGSFC)
      phys::PhysicsConfig f = m;
      f.config_lsm_scheme = "sf_noah";
      f.config_sfclayer_scheme = "sf_monin_obukhov";
      bool sfc_ok = true;
      try {
        phys::check_physics_supported(f);
      } catch (const Error& e) {
        sfc_ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(sfc_ok, "check_physics_supported accepts RGSFC's mesoscale_reference with sf_monin_obukhov");
      q = p;
      q.config_sfclayer_scheme = "sf_monin_obukhov";
      expect(refuses_cp(q, "config_sfclayer_scheme = 'sf_monin_obukhov' (convection_permitting: 'sf_mynn')"),
             "check_physics_supported refuses sf_monin_obukhov with convection_permitting");
      q = f;
      q.config_radt_cld_scheme = "cld_fraction_thompson";
      expect(refuses_cp(q, "config_sfclayer_scheme = 'sf_monin_obukhov' with another single change"),
             "check_physics_supported refuses sf_monin_obukhov with cld_fraction_thompson");
      q = f;
      q.config_bucket_update = "00:50:00";
      expect(refuses_cp(q, "config_bucket_update = '00:50:00' with config_sfclayer_scheme = 'sf_monin_obukhov'"),
             "check_physics_supported refuses an RGOV bucket with sf_monin_obukhov");
      // the original Tiedtke (RGTDK) is proven only as the single change to mesoscale_reference
      phys::PhysicsConfig td = m;
      td.config_lsm_scheme = "sf_noah";
      td.config_convection_scheme = "cu_tiedtke";
      bool tdk_ok = true;
      try {
        phys::check_physics_supported(td);
      } catch (const Error& e) {
        tdk_ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(tdk_ok, "check_physics_supported accepts RGTDK's mesoscale_reference with cu_tiedtke");
      q = td;
      q.config_lsm_scheme = "sf_noahmp";
      expect(refuses_cp(q, "config_lsm_scheme = 'sf_noahmp' with config_convection_scheme = 'cu_tiedtke'"),
             "check_physics_supported refuses sf_noahmp with cu_tiedtke");
      q = td;
      q.config_conv_interval = "00:30:00";
      expect(refuses_cp(q, "config_conv_interval = '00:30:00' with config_convection_scheme = 'cu_tiedtke'"),
             "check_physics_supported refuses an RGOV cadence with cu_tiedtke");
      q = td;
      q.config_sst_update = true;
      expect(refuses_cp(q, "config_sst_update = true with config_convection_scheme = 'cu_tiedtke'"),
             "check_physics_supported refuses config_sst_update (RGSST) with cu_tiedtke");
      q = td;
      q.config_gwdo_scheme = "off";
      expect(refuses_cp(q, "a scheme switched off with config_convection_scheme = 'cu_tiedtke'"),
             "check_physics_supported refuses an RGOFF switch with cu_tiedtke");
      q = p;
      q.config_convection_scheme = "cu_tiedtke";
      expect(refuses_cp(q, "config_convection_scheme = 'cu_tiedtke' (convection_permitting: 'cu_grell_freitas')"),
             "check_physics_supported refuses cu_tiedtke with convection_permitting");
      // the aerosol-aware Thompson microphysics (RGTHA) is proven only as the single change to mesoscale_reference
      phys::PhysicsConfig th = m;
      th.config_lsm_scheme = "sf_noah";
      th.config_microp_scheme = "mp_thompson_aerosols";
      bool tha_ok = true;
      try {
        phys::check_physics_supported(th);
      } catch (const Error& e) {
        tha_ok = false;
        std::printf("  unexpected: %s\n", e.what());
      }
      expect(tha_ok, "check_physics_supported accepts RGTHA's mesoscale_reference with mp_thompson_aerosols");
      const char* other_change = "config_microp_scheme = 'mp_thompson_aerosols' with another single change";
      for (int s = 0; s < 5; ++s) {  // KF, Noah-MP, cu_tiedtke, RGCFT, RGSFC
        q = th;
        if (s == 0) q.config_convection_scheme = "cu_kain_fritsch";
        if (s == 1) q.config_lsm_scheme = "sf_noahmp";
        if (s == 2) q.config_convection_scheme = "cu_tiedtke";
        if (s == 3) q.config_radt_cld_scheme = "cld_fraction_thompson";
        if (s == 4) q.config_sfclayer_scheme = "sf_monin_obukhov";
        expect(refuses_cp(q, s == 1 ? "config_lsm_scheme = 'sf_noahmp' with config_microp_scheme" : other_change) ||
                   refuses_cp(q, other_change),
               "check_physics_supported refuses mp_thompson_aerosols with another single change");
      }
      q = th;
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "config_sst_update = true with config_microp_scheme = 'mp_thompson_aerosols'"),
             "check_physics_supported refuses RGSST's surface updates with mp_thompson_aerosols");
      q = th;
      q.config_radtlw_interval = "01:00:00";
      q.config_radtsw_interval = "00:20:00";
      q.config_bucket_update = "00:50:00";
      q.config_conv_interval = "00:30:00";
      q.config_pbl_interval = "00:24:00";
      expect(refuses_cp(q, "config_bucket_update = '00:50:00' with config_microp_scheme = 'mp_thompson_aerosols'"),
             "check_physics_supported refuses RGOV's cadences with mp_thompson_aerosols");
      q = th;
      q.config_convection_scheme = "off";
      q.config_gwdo_scheme = "off";
      q.config_radt_cld_scheme = "cld_incidence";
      q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
      q.config_ysu_pblmix = true;
      expect(refuses_cp(q, "config_sfc_albedo = false with config_microp_scheme = 'mp_thompson_aerosols'"),
             "check_physics_supported refuses RGOFF's switches with mp_thompson_aerosols");
      q = p;
      q.config_microp_scheme = "mp_thompson_aerosols";
      expect(refuses_cp(q, "config_microp_scheme = 'mp_thompson_aerosols' (convection_permitting: 'mp_thompson')"),
             "check_physics_supported refuses mp_thompson_aerosols with convection_permitting");
      // config_microp_re = true is proven as the single change to mesoscale_reference (RGRE) and to
      // convection_permitting (RGCPRE; its restart RGCPRRE)
      phys::PhysicsConfig re = th;
      re.config_microp_scheme = "mp_wsm6";
      re.config_microp_re = true;
      expect(accepts(re), "check_physics_supported accepts RGRE's mesoscale_reference with config_microp_re");
      q = re;
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGRE's restart with config_microp_re");
      q = p;
      q.config_microp_re = true;
      expect(accepts(q), "check_physics_supported accepts RGCPRE's convection_permitting with config_microp_re");
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGCPRRE's convection_permitting restart with config_microp_re");
      // the convection_permitting restart with the effective radii still refuses an override and another single change
      q.config_conv_interval = "00:30:00";
      expect(refuses_cp(q, "config_conv_interval = '00:30:00' with config_microp_re = true"),
             "check_physics_supported refuses a convection_permitting restart with config_microp_re and an override");
      q.config_conv_interval = "none";
      q.config_microp_scheme = "mp_thompson_aerosols";
      expect(refuses_cp(q, "config_microp_scheme = 'mp_thompson_aerosols' (convection_permitting: 'mp_thompson')"),
             "check_physics_supported refuses a convection_permitting restart with config_microp_re and another scheme");
      const char* re_other = "config_microp_re = true with another single change";
      for (int s = 0; s < 6; ++s) {  // KF, Noah-MP, cu_tiedtke, RGCFT, RGSFC, RGTHA
        q = re;
        if (s == 0) q.config_convection_scheme = "cu_kain_fritsch";
        if (s == 1) q.config_lsm_scheme = "sf_noahmp";
        if (s == 2) q.config_convection_scheme = "cu_tiedtke";
        if (s == 3) q.config_radt_cld_scheme = "cld_fraction_thompson";
        if (s == 4) q.config_sfclayer_scheme = "sf_monin_obukhov";
        if (s == 5) q.config_microp_scheme = "mp_thompson_aerosols";
        bool refused = false;
        try {
          phys::check_physics_supported(q);
        } catch (const Error& e) {
          refused = true;
          if (s == 5) refused = std::string(e.what()).find(re_other) != std::string::npos;
        }
        expect(refused, "check_physics_supported refuses config_microp_re with another single change");
      }
      q = re;
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "config_sst_update = true with config_microp_re = true"),
             "check_physics_supported refuses RGSST's surface updates with config_microp_re");
      q = re;
      q.config_radtlw_interval = "01:00:00";
      q.config_radtsw_interval = "00:20:00";
      q.config_bucket_update = "00:50:00";
      q.config_conv_interval = "00:30:00";
      q.config_pbl_interval = "00:24:00";
      expect(refuses_cp(q, "config_bucket_update = '00:50:00' with config_microp_re = true"),
             "check_physics_supported refuses RGOV's cadences with config_microp_re");
      q = re;
      q.config_convection_scheme = "off";
      q.config_gwdo_scheme = "off";
      q.config_radt_cld_scheme = "cld_incidence";
      q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
      q.config_ysu_pblmix = true;
      expect(refuses_cp(q, "config_sfc_albedo = false with config_microp_re = true"),
             "check_physics_supported refuses RGOFF's switches with config_microp_re");
      // the CAM radiation (cam_lw with cam_sw) is proven as the single change to mesoscale_reference (RGCAM, with its
      // restart from 12:00), on the CPU and in the CUDA build alike
      phys::PhysicsConfig cam = th;
      cam.config_microp_scheme = "mp_wsm6";
      cam.config_radt_lw_scheme = "cam_lw";
      cam.config_radt_sw_scheme = "cam_sw";
      cam.camdim1 = 4;
      cam.config_camrad_abs_update = "06:00:00";
      expect(accepts(cam), "check_physics_supported accepts RGCAM's mesoscale_reference with cam_lw and cam_sw");
      q = cam;
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGCAM's restart with cam_lw and cam_sw");
      q = cam;
      q.config_radt_sw_scheme = "rrtmg_sw";
      expect(refuses_cp(q, "config_radt_lw_scheme = 'cam_lw' (mesoscale_reference: 'rrtmg_lw')"),
             "check_physics_supported refuses cam_lw without cam_sw");
      q = cam;
      q.config_radt_lw_scheme = "rrtmg_lw";
      expect(refuses_cp(q, "config_radt_sw_scheme = 'cam_sw' (mesoscale_reference: 'rrtmg_sw')"),
             "check_physics_supported refuses cam_sw without cam_lw");
      q = cam;
      q.config_microp_re = true;
      expect(refuses_cp(q, "cam_lw / cam_sw with config_microp_re = true"),
             "check_physics_supported refuses the CAM radiation with config_microp_re");
      q = cam;
      q.config_lsm_scheme = "sf_noahmp";
      expect(refuses_cp(q, "cam_lw / cam_sw with another single change"),
             "check_physics_supported refuses the CAM radiation with another single change");
      q = cam;
      q.config_oml1d = true;
      expect(refuses_cp(q, "cam_lw / cam_sw with config_oml1d = true"),
             "check_physics_supported refuses the CAM radiation with the ocean mixed layer");
      q = cam;
      q.camdim1 = 5;
      expect(refuses_cp(q, "camdim1 /= 4"), "check_physics_supported refuses camdim1 /= 4");
      q = cam;
      q.config_camrad_abs_update = "03:00:00";
      expect(refuses_cp(q, "config_camrad_abs_update /= '06:00:00'"),
             "check_physics_supported refuses another config_camrad_abs_update");
      q = cam;
      q.config_conv_interval = "00:30:00";
      expect(refuses_cp(q, "config_conv_interval = '00:30:00' with cam_lw / cam_sw"),
             "check_physics_supported refuses an RGOV cadence with the CAM radiation");
      q = p;
      q.config_radt_lw_scheme = "cam_lw";
      q.config_radt_sw_scheme = "cam_sw";
      expect(refuses_cp(q, "config_radt_lw_scheme = 'cam_lw' (convection_permitting: 'rrtmg_lw')"),
             "check_physics_supported refuses the CAM radiation with convection_permitting");
      // config_oml1d = true (the 1-d ocean mixed layer) is proven as the single change to mesoscale_reference with the
      // Registry defaults of its options, with its restart (RGOML)
      phys::PhysicsConfig oml = re;
      oml.config_microp_re = false;
      oml.config_oml1d = true;
      expect(accepts(oml), "check_physics_supported accepts RGOML's mesoscale_reference with config_oml1d");
      q = oml;
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGOML's restart with config_oml1d");
      q = p;
      q.config_oml1d = true;
      expect(refuses_cp(q, "config_oml1d = true with convection_permitting"),
             "check_physics_supported refuses config_oml1d with convection_permitting");
      q = oml;
      q.config_oml_hml0 = 0.;
      expect(refuses_cp(q, "config_oml_hml0 /= 30 with config_oml1d = true"),
             "check_physics_supported refuses config_oml_hml0 = 0 (the input's mixed-layer depth)");
      q = oml;
      q.config_oml_gamma = 0.15;
      expect(refuses_cp(q, "config_oml_gamma /= 0.14 with config_oml1d = true"),
             "check_physics_supported refuses another config_oml_gamma");
      q = oml;
      q.config_oml_relaxation_time = 0.;
      expect(refuses_cp(q, "config_oml_relaxation_time /= 864000 with config_oml1d = true"),
             "check_physics_supported refuses config_oml_relaxation_time = 0 (no relaxation)");
      for (int s = 0; s < 7; ++s) {  // KF, Noah-MP, cu_tiedtke, RGCFT, RGSFC, RGTHA, RGRE
        q = oml;
        if (s == 0) q.config_convection_scheme = "cu_kain_fritsch";
        if (s == 1) q.config_lsm_scheme = "sf_noahmp";
        if (s == 2) q.config_convection_scheme = "cu_tiedtke";
        if (s == 3) q.config_radt_cld_scheme = "cld_fraction_thompson";
        if (s == 4) q.config_sfclayer_scheme = "sf_monin_obukhov";
        if (s == 5) q.config_microp_scheme = "mp_thompson_aerosols";
        if (s == 6) q.config_microp_re = true;
        expect(refuses_cp(q, "config_oml1d = true with another single change"),
               "check_physics_supported refuses config_oml1d with another single change");
      }
      q = oml;
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "config_sst_update = true with config_oml1d = true"),
             "check_physics_supported refuses RGSST's surface updates with config_oml1d");
      q = oml;
      q.config_radtlw_interval = "01:00:00";
      q.config_radtsw_interval = "00:20:00";
      q.config_bucket_update = "00:50:00";
      q.config_conv_interval = "00:30:00";
      q.config_pbl_interval = "00:24:00";
      expect(refuses_cp(q, "config_bucket_update = '00:50:00' with config_oml1d = true"),
             "check_physics_supported refuses RGOV's cadences with config_oml1d");
      q = oml;
      q.config_convection_scheme = "off";
      q.config_gwdo_scheme = "off";
      q.config_radt_cld_scheme = "cld_incidence";
      q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
      q.config_ysu_pblmix = true;
      expect(refuses_cp(q, "config_sfc_albedo = false with config_oml1d = true"),
             "check_physics_supported refuses RGOFF's switches with config_oml1d");
      q = oml;
      q.config_sounding_interval = "01:00:00";
      expect(refuses_cp(q, "config_oml1d = true with config_sounding_interval set"),
             "check_physics_supported refuses config_oml1d with the soundings");
      // the incremental analysis update (RGIAU, mpas842-dbl-rgiau-001): plain mesoscale_reference, forecast and
      // restart; nothing else with it
      phys::PhysicsConfig iau = re;
      iau.config_microp_re = false;
      iau.config_IAU_option = "on";
      expect(accepts(iau), "check_physics_supported accepts RGIAU's mesoscale_reference with config_IAU_option = 'on'");
      expect(phys::physics_packages(iau).on.count("iau") == 1 && phys::physics_packages(re).on.count("iau") == 0,
             "the package iau is active exactly when config_IAU_option is not 'off'");
      q = iau;
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGIAU's restart");
      q = p;
      q.config_IAU_option = "on";
      expect(refuses_cp(q, "config_physics_suite = 'convection_permitting' with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with convection_permitting");
      q = iau;
      q.config_convection_scheme = "cu_kain_fritsch";
      expect(refuses_cp(q, "a single scheme change of mesoscale_reference with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with a single scheme change");
      q = iau;
      q.config_radt_lw_scheme = "cam_lw";
      q.config_radt_sw_scheme = "cam_sw";
      q.camdim1 = 4;  // RGCAM's settings, so only the combination with the IAU is refused
      q.config_camrad_abs_update = "06:00:00";
      expect(refuses_cp(q, "cam_lw / cam_sw with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with the CAM radiation");
      q = iau;
      q.config_oml1d = true;
      expect(refuses_cp(q, "config_oml1d = true with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with the ocean mixed layer");
      q = iau;  // RGOV's whole set (accepted alone)
      q.config_radtlw_interval = "01:00:00";
      q.config_radtsw_interval = "00:20:00";
      q.config_bucket_update = "00:50:00";
      q.config_conv_interval = "00:30:00";
      q.config_pbl_interval = "00:24:00";
      expect(refuses_cp(q, "config_bucket_update = '00:50:00' with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with an override set");
      q = iau;
      q.config_microp_re = true;
      expect(refuses_cp(q, "config_microp_re = true with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with config_microp_re");
      q = iau;
      q.config_dt = 600.0;
      q.config_sounding_interval = "01:00:00";
      expect(refuses_cp(q, "config_sounding_interval = '01:00:00' with config_IAU_option = 'on'"),
             "check_physics_supported refuses the IAU with soundings");
    }
    // each of the other physics choices is an error
    auto refuses = [&](InitConfig x, const std::string& text) {
      try {
        (void)active_scalars(x);
      } catch (const Error& e) {
        return std::string(e.what()).find(text) != std::string::npos;
      }
      return false;
    };
    InitConfig d;
    d.config_physics_suite = "none";
    InitConfig x = d;
    x.config_physics_suite = "other";
    expect(refuses(x, "config_physics_suite = 'other' is not handled"), "a physics suite is not handled");
    x = d;
    x.config_les_model = "3d_smagorinsky";
    expect(refuses(x, "config_les_model = '3d_smagorinsky' is not handled"), "an LES model is not handled");
    x = d;
    x.config_convection_scheme = "cu_other";
    expect(refuses(x, "config_convection_scheme = 'cu_other' is not handled"), "a convection scheme is not handled");
    // cu_tiedtke activates cu_ntiedtke_in (mpas_atmphys_packages.F:134-136): qc and qi, as cu_ntiedtke
    x = d;
    x.config_convection_scheme = "cu_tiedtke";
    {
      const std::vector<std::string> want = {"qv", "qc", "qi"};
      expect(active_scalars(x) == want, "active_scalars of cu_tiedtke are qv, qc, qi (cu_ntiedtke_in)");
    }
    x = d;
    x.config_pbl_scheme = "bl_other";
    expect(refuses(x, "config_pbl_scheme = 'bl_other' is not handled"), "a PBL scheme is not handled");
    x = d;
    x.config_microp_scheme = "mp_other";
    expect(refuses(x, "config_microp_scheme = 'mp_other' is not handled"), "a microphysics scheme is not handled");
    // mp_thompson_aers_in: mp_thompson_in's scalars and nc, nifa, nwfa (Registry.xml:1704-1743), with YSU and Tiedtke
    x = d;
    x.config_physics_suite = "mesoscale_reference";
    x.config_microp_scheme = "mp_thompson_aerosols";
    {
      const std::vector<std::string> want = {"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr", "nc", "nifa", "nwfa"};
      expect(active_scalars(x) == want, "active_scalars of mp_thompson_aerosols add nc, nifa, nwfa after nr");
    }
  }
  }
  if (locale_only) {
  // --- a process locale whose decimal point is ',' (a library caller's setlocale): reals still read as gfortran
  // reads them (its transfer runs in the "C" locale), not cut at the '.'
  {
    const char* loc = nullptr;
    for (const char* l : {"de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "tr_TR.UTF-8", "de_DE", "fr_FR"})
      if (std::setlocale(LC_NUMERIC, l) && std::strcmp(std::localeconv()->decimal_point, ",") == 0) {
        loc = l;
        break;
      }
    if (!loc) {
      // No such locale on this machine: the check cannot run, so the test reports a skip (ctest SKIP_RETURN_CODE 77),
      // never a pass.
      std::printf("SKIP no locale with decimal point ',' is installed (de_DE, fr_FR or tr_TR)\n");
      std::remove(path.c_str());
      return 77;
    }
    {
      const InitConfig c = read("config_zd = 10500.0", "config_zd = 10500.0");
      expect(bits(c.config_len_disp) == bits(577.35) && bits(c.config_xnutr) == bits(0.1),
             std::string("reference reals in LC_NUMERIC=") + loc);
      // config_len_disp takes any real: 577.99, not 577 cut at the '.'
      expect(bits(read("config_len_disp = 577.35", "config_len_disp = 577.99").config_len_disp) == bits(577.99),
             std::string("577.99 in LC_NUMERIC=") + loc);
      refused("10500.5 in a ',' locale", "config_zd = 10500.0", "config_zd = 10500.5",
              "config_zd = 10500.5 has no verified port");
    }
    std::setlocale(LC_NUMERIC, "C");
  }
  }
  std::remove(path.c_str());
  if (fails == 0) std::printf("OK namelist unit test\n");
  return fails ? 1 : 0;
}
