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
// RGNMA ... RGNMH's whole config_noahmp_iopt_* sets (cppmpas-data ci/rgnm/README.md; physics/mpas_atmphys_control.cpp
// noahmp_options_refused): set k of dveg crs btr runsrf runsub sfc frz inf rad alb snf tksno tbot stc gla rsf soil
static void rgnm_set(phys::NoahmpIopt& o, int k) {
  static const int sets[8][17] = {{1, 2, 2, 1, 1, 2, 2, 2, 1, 2, 2, 2, 1, 2, 2, 1, 2}, {2, 1, 3, 2, 2, 1, 1, 1, 2, 1, 3, 3, 2, 3, 1, 2, 3},
                                  {3, 2, 1, 4, 4, 2, 2, 1, 3, 2, 4, 4, 1, 1, 2, 3, 1}, {5, 1, 2, 5, 3, 1, 1, 2, 1, 1, 5, 5, 2, 2, 1, 4, 2},
                                  {6, 2, 3, 6, 6, 1, 2, 1, 2, 2, 2, 2, 1, 3, 2, 1, 3}, {7, 1, 1, 7, 7, 2, 1, 2, 1, 1, 3, 3, 2, 1, 1, 2, 1},
                                  {8, 2, 2, 3, 8, 1, 2, 2, 2, 2, 4, 4, 1, 2, 2, 3, 2}, {9, 1, 3, 1, 1, 2, 1, 1, 1, 1, 5, 5, 2, 3, 1, 1, 3}};
  int* f[17] = {&o.dveg, &o.crs, &o.btr, &o.runsrf, &o.runsub, &o.sfc, &o.frz, &o.inf, &o.rad,
                &o.alb,  &o.snf, &o.tksno, &o.tbot, &o.stc,  &o.gla, &o.rsf, &o.soil};
  for (int i = 0; i < 17; ++i) *f[i] = sets[k][i];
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
  // --- an explicit config_radt_cld_scheme = 'cld_incidence' (RGOSCLD's scheme, which its namelist spells 'off') kept
  // as spelt: MPAS logs the switch to cld_incidence for 'off' only (mpas_atmphys_control.F:255-267)
  for (const char* cld : {"cld_incidence", "off"}) {
    std::ofstream(path) << "&physics\n    config_physics_suite = 'mesoscale_reference'\n    config_radt_cld_scheme = '"
                        << cld << "'\n/\n";
    expect(effective_namelist(path).at("config_radt_cld_scheme") == cld,
           std::string("effective_namelist keeps config_radt_cld_scheme = '") + cld + "'");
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
      p.config_dt = 720.0;  // RG's and RGCP's (RGOV's cadences are proven at it only)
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
      {  // a cadence no reference runs stays refused in a restart run as well (RGCPCDCU's '00:30:00' is verified)
        phys::PhysicsConfig q = p;
        q.config_conv_interval = "01:00:00";
        bool refused = false;
        try {
          phys::check_physics_supported(q);
        } catch (const Error& e) {
          refused = std::string(e.what()).find("the physics cadences and bucket sizes config_conv_interval = '01:00:00'") !=
                    std::string::npos;
        }
        expect(refused, "check_physics_supported refuses config_conv_interval = '01:00:00' in a convection_permitting restart");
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
      cpov.config_bucket_radt = 5.0e6;  // RGOV's bucket sizes belong to its set
      cpov.config_bucket_rainc = cpov.config_bucket_rainnc = 2.0;
      cpoff.config_convection_scheme = cpoff.config_gwdo_scheme = "off";
      cpoff.config_radt_cld_scheme = "cld_incidence";
      cpoff.config_sfc_albedo = cpoff.config_sfc_snowalbedo = false;
      bool cp_sets = accepts_cp(cpsst) && accepts_cp(cpov) && accepts_cp(cpoff);
      for (phys::PhysicsConfig* x : {&cpsst, &cpov, &cpoff}) x->config_do_restart = true;
      cp_sets = cp_sets && accepts_cp(cpsst) && accepts_cp(cpov) && accepts_cp(cpoff);
      for (phys::PhysicsConfig* x : {&cpsst, &cpov, &cpoff}) x->config_do_restart = false;
      expect(cp_sets, "check_physics_supported accepts RGCPSST's, RGCPOV's and RGCPOFF's overrides each, also restarted");
      {  // the MYNN options (RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT, RGMY2): each set whole and only whole; edmf_dd refused
        auto set = [&](std::initializer_list<const char*> opts) {
          phys::PhysicsConfig q = p;
          for (std::string o : opts) {
            const auto eq = o.find('=');
            const std::string n = o.substr(0, eq), v = o.substr(eq + 1);
            if (n == "tkeadvect") q.config_mynn_tkeadvect = v == "1";
            if (n == "tkebudget") q.config_mynn_tkebudget = std::stoi(v);
            if (n == "closure") q.config_mynn_closure = std::stod(v);
            if (n == "cloudpdf") q.config_mynn_cloudpdf = std::stoi(v);
            if (n == "mixlength") q.config_mynn_mixlength = std::stoi(v);
            if (n == "stfunc") q.config_mynn_stfunc = std::stoi(v);
            if (n == "topdown") q.config_mynn_topdown = std::stoi(v);
            if (n == "scaleaware") q.config_mynn_scaleaware = std::stoi(v);
            if (n == "dheat_opt") q.config_mynn_dheat_opt = std::stoi(v);
            if (n == "edmf") q.config_mynn_edmf = std::stoi(v);
            if (n == "edmf_dd") q.config_mynn_edmf_dd = std::stoi(v);
            if (n == "edmf_mom") q.config_mynn_edmf_mom = std::stoi(v);
            if (n == "edmf_tke") q.config_mynn_edmf_tke = std::stoi(v);
            if (n == "edmf_output") q.config_mynn_edmf_output = std::stoi(v);
            if (n == "mixscalars") q.config_mynn_mixscalars = std::stoi(v);
            if (n == "mixclouds") q.config_mynn_mixclouds = std::stoi(v);
            if (n == "mixqt") q.config_mynn_mixqt = std::stoi(v);
          }
          return q;
        };
        const phys::PhysicsConfig myl = set({"closure=3.0"});
        const phys::PhysicsConfig myp = set({"cloudpdf=0", "scaleaware=0", "dheat_opt=0", "mixscalars=0"});
        const phys::PhysicsConfig mym = set({"mixlength=0", "stfunc=0"});
        const phys::PhysicsConfig myb = set({"cloudpdf=1", "mixlength=1", "topdown=1", "edmf_mom=1", "edmf_tke=1",
                                             "edmf_output=1", "mixqt=1", "tkebudget=1"});
        const phys::PhysicsConfig myc = set({"edmf=0", "mixclouds=0"});
        phys::PhysicsConfig myt = set({"tkeadvect=1"});
        bool sets = accepts_cp(myl) && accepts_cp(myp) && accepts_cp(mym) && accepts_cp(myb) && accepts_cp(myc) &&
                    accepts_cp(myt);
        myt.config_do_restart = true;
        sets = sets && accepts_cp(myt);
        expect(sets, "check_physics_supported accepts each MYNN set of RGMYL .. RGMYT whole (RGMYT also restarted)");
        // a value of a set of several alone: no reference runs it (strict sets; RGMYL's, RGMYT's and RGMY2's sets are
        // one value each)
        bool singles = true;
        for (const char* o : {"tkebudget=1", "cloudpdf=0", "cloudpdf=1", "mixlength=0", "mixlength=1", "stfunc=0",
                              "topdown=1", "scaleaware=0", "dheat_opt=0", "edmf=0", "edmf_mom=1", "edmf_tke=1",
                              "edmf_output=1", "mixscalars=0", "mixclouds=0", "mixqt=1"}) {
          const bool r = refuses_cp(set({o}), "(verified: exactly one whole set of RGMYL .. RGMYT or RGMY2)");
          if (!r) std::printf("  accepted alone: %s\n", o);
          singles = r && singles;
        }
        expect(singles, "check_physics_supported refuses each value of a MYNN set of several values alone");
        expect(refuses_cp(set({"closure=3.0", "mixlength=0"}), "the MYNN options config_mynn_closure = 3.0"),
               "check_physics_supported refuses MYNN values of two sets together");
        expect(refuses_cp(set({"cloudpdf=1", "mixqt=1"}), "the MYNN options"),
               "check_physics_supported refuses a part of RGMYB's set");
        expect(accepts_cp(set({"closure=2.0"})), "check_physics_supported accepts RGMY2's config_mynn_closure = 2.0");
        expect(refuses_cp(set({"closure=2.0", "mixlength=0"}), "the MYNN options config_mynn_closure = 2.0"),
               "check_physics_supported refuses closure 2.0 with another MYNN value");
        expect(refuses_cp(set({"closure=2.6"}), "config_mynn_closure not 2.0, 2.5 or 3.0"),
               "check_physics_supported refuses config_mynn_closure = 2.6");
        expect(refuses_cp(set({"cloudpdf=-1"}), "the MYNN options config_mynn_cloudpdf = -1"),
               "check_physics_supported refuses config_mynn_cloudpdf = -1");
        expect(refuses_cp(set({"edmf=0", "edmf_dd=1"}), "the MYNN options"),
               "check_physics_supported refuses the EDMF downdrafts without EDMF");
        phys::PhysicsConfig q = myl;
        q.config_do_restart = true;
        expect(refuses_cp(q, "config_do_restart = true with config_mynn_closure = 3.0"),
               "check_physics_supported refuses a restart with RGMYL's set");
        q = myc;
        q.config_microp_re = true;
        expect(refuses_cp(q, "with another change to convection_permitting"),
               "check_physics_supported refuses RGMYC's set with config_microp_re");
        expect(refuses_cp(set({"edmf_dd=1"}), "the MYNN options config_mynn_edmf_dd = 1"),
               "check_physics_supported refuses config_mynn_edmf_dd = 1 (DDMF_JPL reads an unset value in MPAS)");
        q = myt;
        q.config_do_restart = false;
        q.config_conv_interval = "00:30:00";
        q.config_radtlw_interval = "01:00:00";
        q.config_radtsw_interval = "00:20:00";
        q.config_bucket_update = "00:50:00";
        q.config_pbl_interval = "00:24:00";
        expect(refuses_cp(q, "config_mynn_tkeadvect = true with another change to convection_permitting"),
               "check_physics_supported refuses RGMYT's set with RGCPOV's cadences");
      }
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
      {  // UGWP (RGUGWP, mpas842-dbl-rgugwp-001; RGNGW, mpas842-dbl-rgngw-001): mesoscale_reference with
         // config_gwdo_scheme = 'bl_ugwp_gwdo', the NGW and the diagnostics both off or both on, also restarted
        phys::PhysicsConfig u = p;
        u.config_physics_suite = "mesoscale_reference";
        u.config_microp_scheme = "mp_wsm6";
        u.config_convection_scheme = "cu_ntiedtke";
        u.config_pbl_scheme = "bl_ysu";
        u.config_sfclayer_scheme = "sf_monin_obukhov_rev";
        u.config_gwdo_scheme = "bl_ugwp_gwdo";
        expect(accepts_cp(u), "check_physics_supported accepts RGUGWP's bl_ugwp_gwdo");
        u.config_do_restart = true;
        expect(accepts_cp(u), "check_physics_supported accepts RGUGWP's restart");
        u.config_ngw_scheme = u.config_ugwp_diags = true;
        expect(accepts_cp(u), "check_physics_supported accepts RGNGW's restart");
        u.config_do_restart = false;
        expect(accepts_cp(u), "check_physics_supported accepts RGNGW's bl_ugwp_gwdo with the NGW and the diagnostics");
        phys::PhysicsConfig x = u;
        x.config_ugwp_diags = false;
        expect(refuses_cp(x, "config_ngw_scheme = true and config_ugwp_diags = false"),
               "check_physics_supported refuses the NGW without the UGWP diagnostics");
        x = u;
        x.config_ngw_scheme = false;
        expect(refuses_cp(x, "config_ngw_scheme = false and config_ugwp_diags = true"),
               "check_physics_supported refuses the UGWP diagnostics without the NGW");
        x = u;
        x.config_knob_ugwp_tauamp = 0.2e-3;
        expect(refuses_cp(x, "config_knob_ugwp_tauamp /= 0.13e-3"),
               "check_physics_supported refuses another config_knob_ugwp_tauamp");
        x = u;
        x.config_gwdo_scheme = "bl_ysu_gwdo";
        expect(refuses_cp(x, "config_ngw_scheme = true without config_gwdo_scheme = 'bl_ugwp_gwdo'"),
               "check_physics_supported refuses the NGW with YSU's GWDO");
        x.config_ngw_scheme = false;
        expect(refuses_cp(x, "config_ugwp_diags = true without config_gwdo_scheme = 'bl_ugwp_gwdo'"),
               "check_physics_supported refuses the UGWP diagnostics with YSU's GWDO");
        x = u;
        x.config_convection_scheme = "cu_kain_fritsch";
        expect(refuses_cp(x, "another scheme or option than RG24's"),
               "check_physics_supported refuses bl_ugwp_gwdo with Kain-Fritsch");
        x = u;
        x.config_sst_update = x.config_sstdiurn_update = x.config_deepsoiltemp_update = true;
        expect(refuses_cp(x, "another scheme or option than RG24's"),
               "check_physics_supported refuses bl_ugwp_gwdo with RGSST's surface updates");
        x = p;
        x.config_gwdo_scheme = "bl_ugwp_gwdo";
        expect(refuses_cp(x, "config_gwdo_scheme = 'bl_ugwp_gwdo' (convection_permitting: 'bl_ysu_gwdo')"),
               "check_physics_supported refuses bl_ugwp_gwdo with convection_permitting");
        // the other single changes and options, each verified without UGWP only
        const std::string w = " with config_gwdo_scheme = 'bl_ugwp_gwdo' has no verified port";
        x = u;
        x.config_radt_lw_scheme = "cam_lw";
        x.config_radt_sw_scheme = "cam_sw";
        expect(refuses_cp(x, "config_radt_lw_scheme = 'cam_lw', config_radt_sw_scheme = 'cam_sw'" + w),
               "check_physics_supported refuses bl_ugwp_gwdo with the CAM radiation (RGCAM)");
        x = u;
        x.config_IAU_option = "on";
        expect(refuses_cp(x, "config_IAU_option = 'on'" + w), "check_physics_supported refuses bl_ugwp_gwdo with the IAU (RGIAU)");
        {
          bool all = true;
          for (int s = 0; s < 6; ++s) {  // RGOVLX, RGOVLEL, RGMPT, RGNMIC, RGGRN (and its restart)
            x = u;
            x.config_do_restart = s == 5;
            if (s == 0) x.config_radt_cld_overlap = "exponential_random";
            if (s == 1) x.config_radt_cld_overlap = "exponential", x.config_radt_cld_dcorrlen = "latitude_varying";
            if (s == 2) x.config_microphysics_top = 15000.;
            if (s == 3) x.config_n_microp = 3;
            if (s >= 4) x.config_greeness_update = "05:00:00";
            all = refuses_cp(x, "config_n_microp or config_greeness_update change" + w) && all;
          }
          expect(all, "check_physics_supported refuses bl_ugwp_gwdo with RGOVL*'s, RGMPT's, RGNMIC's and RGGRN's options");
        }
        x = u;
        x.config_mynn_closure = 3.0;
        expect(refuses_cp(x, "the MYNN option config_mynn_closure = 3.0" + w),
               "check_physics_supported refuses bl_ugwp_gwdo with a config_mynn_* option (RGMYL)");
        // refused before these: urban physics (Noah-MP), mp_thompson_aerosols (RGTHA, the GOCART init RGTHAG), OML,
        // config_microp_re, the soundings, RGOV's and RGOFF's sets
        {
          bool all = true;
          for (int s = 0; s < 6; ++s) {
            x = u;
            if (s == 0) x.config_lsm_scheme = "sf_noahmp", x.config_urban_physics = true;
            if (s == 1) x.config_microp_scheme = "mp_thompson_aerosols";
            if (s == 2) x.config_oml1d = true;
            if (s == 3) x.config_microp_re = true;
            if (s == 4) x.config_sounding_interval = "01:00:00";
            if (s == 5)
              x.config_radtlw_interval = x.config_radtsw_interval = "01:00:00", x.config_bucket_update = "00:50:00",
              x.config_conv_interval = x.config_pbl_interval = "00:20:00";
            all = refuses_cp(x, "another scheme or option than RG24's") && all;
          }
          expect(all, "check_physics_supported refuses bl_ugwp_gwdo with urban, RGTHA, OML, microp_re, soundings, RGOV");
        }
      }
      phys::PhysicsConfig q = p;
      q.config_bucket_update = "00:40:00";
      expect(refuses_cp(q, "the physics cadences and bucket sizes config_bucket_update = '00:40:00'"),
             "check_physics_supported refuses config_bucket_update = '00:40:00' with convection_permitting");
      q = cpov;
      q.config_radtsw_interval = "00:30:00";
      expect(refuses_cp(q, "the physics cadences and bucket sizes config_radtlw_interval = '01:00:00', "
                           "config_bucket_update = '00:50:00'"),
             "check_physics_supported refuses RGCPOV without its SW interval");
      q = cpsst;
      q.config_sstdiurn_update = false;
      expect(accepts_cp(q) && phys::surface_set(q) == "RGSUST",
             "check_physics_supported accepts RGCPSUST's part of RGCPSST in a restart run");
      {  // RGCPOS*: each of RGCPOFF's five switches alone is accepted; two of them together are refused
        phys::PhysicsConfig one[5] = {p, p, p, p, p};
        one[0].config_convection_scheme = "off";
        one[1].config_gwdo_scheme = "off";
        one[2].config_radt_cld_scheme = "cld_incidence";
        one[3].config_sfc_albedo = false;
        one[4].config_sfc_snowalbedo = false;
        bool all = true;
        for (const phys::PhysicsConfig& x : one) all = accepts_cp(x) && all;
        expect(all, "check_physics_supported accepts each of RGCPOFF's switches alone (RGCPOS*)");
        q = p;
        q.config_convection_scheme = q.config_gwdo_scheme = "off";
        expect(refuses_cp(q, "a part of RGCPOFF's switches"),
               "check_physics_supported refuses the convection and the GWDO off with convection_permitting");
        q = p;
        q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
        expect(refuses_cp(q, "a part of RGCPOFF's switches"),
               "check_physics_supported refuses both albedo switches alone with convection_permitting");
      }
      q = cpoff;
      q.config_sfc_snowalbedo = true;
      expect(refuses_cp(q, "a part of RGCPOFF's switches"),
             "check_physics_supported refuses RGCPOFF without config_sfc_snowalbedo = false");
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
      // Noah-MP: RGNMP with mesoscale_reference, RGCPNMP with convection_permitting (below, with the other single
      // scheme changes of convection_permitting)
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
      {  // the config_noahmp_iopt_* values of RGNMA ... RGNMH (cppmpas-data ci/rgnm/README.md), each case accepted
        const int sets[8][17] = {{1, 2, 2, 1, 1, 2, 2, 2, 1, 2, 2, 2, 1, 2, 2, 1, 2}, {2, 1, 3, 2, 2, 1, 1, 1, 2, 1, 3, 3, 2, 3, 1, 2, 3},
                                 {3, 2, 1, 4, 4, 2, 2, 1, 3, 2, 4, 4, 1, 1, 2, 3, 1}, {5, 1, 2, 5, 3, 1, 1, 2, 1, 1, 5, 5, 2, 2, 1, 4, 2},
                                 {6, 2, 3, 6, 6, 1, 2, 1, 2, 2, 2, 2, 1, 3, 2, 1, 3}, {7, 1, 1, 7, 7, 2, 1, 2, 1, 1, 3, 3, 2, 1, 1, 2, 1},
                                 {8, 2, 2, 3, 8, 1, 2, 2, 2, 2, 4, 4, 1, 2, 2, 3, 2}, {9, 1, 3, 1, 1, 2, 1, 1, 1, 1, 5, 5, 2, 3, 1, 1, 3}};
        bool all_ok = true;
        for (const auto& s : sets) {
          q = m;
          phys::NoahmpIopt& o = q.noahmp;
          int* f[17] = {&o.dveg, &o.crs, &o.btr, &o.runsrf, &o.runsub, &o.sfc, &o.frz, &o.inf, &o.rad,
                        &o.alb,  &o.snf, &o.tksno, &o.tbot, &o.stc,  &o.gla,    &o.rsf, &o.soil};
          for (int k = 0; k < 17; ++k) *f[k] = s[k];
          try {
            phys::check_physics_supported(q);
          } catch (const Error& e) {
            all_ok = false;
            std::printf("  unexpected: %s\n", e.what());
          }
        }
        expect(all_ok, "check_physics_supported accepts the Noah-MP options of RGNMA ... RGNMH");
        // a value of a set alone, a part of a set, or values of two sets together: no run verifies them (strict sets)
        q = m;
        q.noahmp.dveg = 1;
        expect(refuses_cp(q, "this combination of config_noahmp_iopt_* values (verified: exactly one whole set"),
               "check_physics_supported refuses RGNMA's config_noahmp_iopt_dveg = 1 alone");
        q = m;
        q.noahmp.soil = 3;  // RGNMB's
        expect(refuses_cp(q, "this combination of config_noahmp_iopt_* values"),
               "check_physics_supported refuses RGNMB's config_noahmp_iopt_soil = 3 alone");
        q = m;
        q.noahmp.dveg = 1;
        q.noahmp.runsrf = 2;  // RGNMA's dveg with RGNMB's runsrf
        expect(refuses_cp(q, "this combination of config_noahmp_iopt_* values"),
               "check_physics_supported refuses Noah-MP values of two sets together");
        q = m;
        q.noahmp.dveg = 1;
        q.noahmp.crs = 2;  // a part of RGNMA's set
        expect(refuses_cp(q, "this combination of config_noahmp_iopt_* values"),
               "check_physics_supported refuses a part of RGNMA's Noah-MP set");
        // MPAS's own stops (mpas_atmphys_lsm_noahmpinit.F:208-212) and the values with no verified port
        auto nmp_refuses = [&](void (*set)(phys::NoahmpIopt&), const std::string& text, const char* what) {
          q = m;
          set(q.noahmp);
          expect(refuses_cp(q, text), what);
        };
        nmp_refuses([](phys::NoahmpIopt& o) { o.soil = 4; }, "config_noahmp_iopt_soil = 4",
                    "check_physics_supported refuses config_noahmp_iopt_soil = 4");
        nmp_refuses([](phys::NoahmpIopt& o) { o.crop = 1; }, "config_noahmp_iopt_crop > 0",
                    "check_physics_supported refuses config_noahmp_iopt_crop = 1");
        nmp_refuses([](phys::NoahmpIopt& o) { o.irr = 1; }, "config_noahmp_iopt_irr > 0",
                    "check_physics_supported refuses config_noahmp_iopt_irr = 1");
        nmp_refuses([](phys::NoahmpIopt& o) { o.irrm = 2; }, "config_noahmp_iopt_irrm > 0",
                    "check_physics_supported refuses config_noahmp_iopt_irrm = 2");
        nmp_refuses([](phys::NoahmpIopt& o) { o.tdrn = 1; }, "config_noahmp_iopt_tdrn > 0",
                    "check_physics_supported refuses config_noahmp_iopt_tdrn = 1");
        nmp_refuses([](phys::NoahmpIopt& o) { o.runsrf = 8; }, "config_noahmp_iopt_runsrf = 8",
                    "check_physics_supported refuses config_noahmp_iopt_runsrf = 8 (dynamic VIC)");
        nmp_refuses([](phys::NoahmpIopt& o) { o.runsub = 5; }, "config_noahmp_iopt_runsub = 5",
                    "check_physics_supported refuses config_noahmp_iopt_runsub = 5 (MMF groundwater)");
        nmp_refuses([](phys::NoahmpIopt& o) { o.infdv = 2; }, "this value of config_noahmp_iopt_infdv",
                    "check_physics_supported refuses config_noahmp_iopt_infdv = 2");
        nmp_refuses([](phys::NoahmpIopt& o) { o.pedo = 2; }, "this value of config_noahmp_iopt_pedo",
                    "check_physics_supported refuses config_noahmp_iopt_pedo = 2");
        nmp_refuses([](phys::NoahmpIopt& o) { o.dveg = 10; }, "this value of config_noahmp_iopt_dveg",
                    "check_physics_supported refuses config_noahmp_iopt_dveg = 10");
        nmp_refuses([](phys::NoahmpIopt& o) { o.crs = 3; }, "this value of config_noahmp_iopt_crs",
                    "check_physics_supported refuses config_noahmp_iopt_crs = 3");
        nmp_refuses([](phys::NoahmpIopt& o) { o.runsrf = 0; }, "this value of config_noahmp_iopt_runsrf",
                    "check_physics_supported refuses config_noahmp_iopt_runsrf = 0");
        nmp_refuses([](phys::NoahmpIopt& o) { o.runsub = 9; }, "this value of config_noahmp_iopt_runsub",
                    "check_physics_supported refuses config_noahmp_iopt_runsub = 9");
        nmp_refuses([](phys::NoahmpIopt& o) { o.snf = 6; }, "this value of config_noahmp_iopt_snf",
                    "check_physics_supported refuses config_noahmp_iopt_snf = 6");
        nmp_refuses([](phys::NoahmpIopt& o) { o.alb = 3; }, "this value of config_noahmp_iopt_alb",
                    "check_physics_supported refuses config_noahmp_iopt_alb = 3 (SNICAR, not in MPAS's revision)");
        // config_urban_physics = true: RGURB (Noah-MP with the Registry defaults, its restart from 12:00)
        bool urb_ok = true;
        for (const bool restart : {false, true}) {
          q = m;
          q.config_urban_physics = true;
          q.config_do_restart = restart;
          try {
            phys::check_physics_supported(q);
          } catch (const Error& e) {
            urb_ok = false;
            std::printf("  unexpected: %s\n", e.what());
          }
        }
        expect(urb_ok, "check_physics_supported accepts RGURB's config_urban_physics = true with sf_noahmp");
        q = m;
        q.config_urban_physics = true;
        q.config_lsm_scheme = "sf_noah";
        expect(refuses_cp(q, "config_urban_physics = true without config_lsm_scheme = 'sf_noahmp'"),
               "check_physics_supported refuses config_urban_physics = true with Noah");
        q.config_lsm_scheme = "sf_noahmp";
        rgnm_set(q.noahmp, 0);
        expect(refuses_cp(q, "config_urban_physics = true with non-default config_noahmp_iopt_* values"),
               "check_physics_supported refuses config_urban_physics = true with RGNMA's set");
        q.noahmp = phys::NoahmpIopt{};
        rgnm_set(q.noahmp, 7);
        expect(refuses_cp(q, "config_urban_physics = true with non-default config_noahmp_iopt_* values"),
               "check_physics_supported refuses config_urban_physics = true with RGNMH's set");
      }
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
      ov.config_bucket_radt = 5.0e6;
      ov.config_bucket_rainc = ov.config_bucket_rainnc = 2.0;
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
          x.config_radt_cld_dcorrlen = "constant";  // the bucket sizes: PhysicsConfig's Registry defaults, or RGOV's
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
        // RGOV's set with the soundings' config_dt 600: refused for its dt first (INT121 review), and by the
        // soundings' check alone
        expect(refuses_snd_only(with_snd(ov), "config_radtlw_interval = '01:00:00'"),
               "the soundings refused with RGOV's set");
        expect(refuses_snd(with_snd(off), "config_convection_scheme = 'off'"), "the soundings refused with RGOFF's set");
        expect(refuses_snd(with_snd(cpsst), "config_sst_update = true"), "the soundings refused with RGCPSST's set");
        expect(refuses_snd_only(with_snd(cpov), "config_radtlw_interval = '01:00:00'"),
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
        x.config_bucket_rainc = 2.0;  // a part of RGOV's set, refused by check_physics_supported before the soundings
        expect(refuses_snd_only(x, "config_bucket_rainc /= 100"),
               "the soundings refused with another config_bucket_rainc");
        x = rgcpsnd;
        x.config_ysu_pblmix = true;
        expect(refuses_snd(x, "config_ysu_pblmix = true"),
               "the soundings refused with config_ysu_pblmix and convection_permitting (no effect without YSU)");
        // options that other checks refuse before it today, and that other runs may verify without the soundings
        x = rgsnd;
        x.config_o3climatology = false;  // check_physics_supported: "config_o3climatology = false with a physics suite"
        expect(refuses_snd_only(x, "config_o3climatology = false"), "the soundings refused with config_o3climatology false");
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
      {  // RGSST's surface updates one or two at a time (RGSU*, RGCPSU*: surface_set), with either suite, cold or
         // restarted; a part with another override set refused
        const char* names[] = {"", "RGSUS", "RGSUD", "RGSUSD", "RGSUT", "RGSUST", "RGSUDT", "RGSST"};
        phys::PhysicsConfig cp24 = cpsst;
        cp24.config_do_restart = false;
        cp24.config_sst_update = cp24.config_sstdiurn_update = cp24.config_deepsoiltemp_update = false;
        bool every = true;
        for (int k = 0; k < 8; ++k)
          for (const phys::PhysicsConfig& base : {r, cp24})
            for (bool restart : {false, true}) {
              phys::PhysicsConfig x = base;
              x.config_sst_update = k & 1;
              x.config_sstdiurn_update = k & 2;
              x.config_deepsoiltemp_update = k & 4;
              x.config_do_restart = restart;
              every = phys::surface_set(x) == names[k] && accepts(x) && every;
            }
        expect(every, "check_physics_supported accepts RGSST's updates whole or one or two at a time, either suite");
        q = ov;
        q.config_sst_update = q.config_sstdiurn_update = true;
        expect(refuses_cp(q, "the overrides of RGSST, RGOV and RGOFF together"),
               "check_physics_supported refuses RGSUSD's part with RGOV's set");
        expect(phys::surface_changes(q) == "config_sst_update = true, config_sstdiurn_update = true",
               "surface_changes names the updates that are on");
      }
      q = ov;
      q.config_pbl_interval = "none";
      expect(refuses_cp(q, "the physics cadences and bucket sizes"),
             "check_physics_supported refuses RGOV without its PBL interval (no RGCD* part)");
      {  // RGOV's parts RGCD* / RGCPCD* (cadence_set): each accepted with either suite, cold or restarted, exactly at
         // RGOV's values with the set's other options at their defaults; other values, other combinations and the
         // bucket sizes without RGOV's bucket alarm refused
        auto part = [](phys::PhysicsConfig x, int k) {
          if (k == 0 || k == 2) x.config_radtlw_interval = "01:00:00";
          if (k == 2) x.config_radtsw_interval = "00:20:00";
          if (k == 3) x.config_conv_interval = "00:30:00";
          if (k == 4) x.config_pbl_interval = "00:24:00";
          if (k == 5 || k == 6) x.config_bucket_update = "00:50:00";
          if (k == 6) x.config_bucket_radt = 5.0e6, x.config_bucket_rainc = x.config_bucket_rainnc = 2.0;
          return x;
        };
        const char* names[] = {"RGCDLW", "", "RGCDRAD", "RGCDCU", "RGCDPBL", "RGCDBK", "RGCDBS"};
        auto verified = [](int k) { return k != 1 && k != 5; };  // no RGCDSW (below), no RGCDBK (INT121 review)
        phys::PhysicsConfig cp24 = p;
        cp24.config_do_restart = false;
        bool every = phys::cadence_set(r).empty() && phys::cadence_set(ov) == "RGOV" && phys::cadence_set(cpov) == "RGOV";
        for (int k = 0; k < 7; ++k)
          if (verified(k))  // (no RGCDSW: MPAS stops on an LW step without SW, cadence_set)
          for (const phys::PhysicsConfig& base : {r, cp24})
            for (bool restart : {false, true}) {
              phys::PhysicsConfig x = part(base, k);
              x.config_do_restart = restart;
              every = phys::cadence_set(x) == names[k] && accepts(x) && every;
            }
        expect(every, "check_physics_supported accepts RGCDLW ... RGCDBS and RGCPCDLW ... RGCPCDBS but RGCDBK and "
                      "RGCPCDBK, also restarted");
        // RGCDBK / RGCPCDBK: the bucket alarm with the Registry bucket sizes, where no bucket fills in the reference
        // runs (the run without the alarm writes the same files: not verified), refused with either suite
        bool bk = true;
        for (const phys::PhysicsConfig& base : {r, cp24}) {
          phys::PhysicsConfig x = part(base, 5);
          bk = phys::cadence_set(x) == "?" &&
               refuses_cp(x, "the physics cadences and bucket sizes config_bucket_update = '00:50:00' (verified:") && bk;
        }
        expect(bk, "check_physics_supported refuses RGCDBK's and RGCPCDBK's bucket alarm with the Registry sizes");
        q = r;
        q.config_radtsw_interval = "00:20:00";  // RGCDSW: MPAS 8.4.2 stops at 00:36 (LW without SW)
        bool sw = refuses_cp(q, "the physics cadences and bucket sizes config_radtsw_interval = '00:20:00'");
        q = p;
        q.config_do_restart = false;
        q.config_radtsw_interval = "00:20:00";
        sw = refuses_cp(q, "the physics cadences and bucket sizes config_radtsw_interval = '00:20:00'") && sw;
        expect(sw, "check_physics_supported refuses RGOV's SW interval alone with either suite");
        q = part(r, 0);
        q.config_radtlw_interval = "02:00:00";
        bool refused = refuses_cp(q, "the physics cadences and bucket sizes config_radtlw_interval = '02:00:00'");
        q = ov;
        q.config_radtlw_interval = "02:00:00";  // RGOV's set at another value
        refused = refuses_cp(q, "the physics cadences and bucket sizes config_radtlw_interval = '02:00:00'") && refused;
        q = part(r, 5);
        q.config_bucket_rainc = 2.0;  // a part of RGCDBS's sizes
        refused = refuses_cp(q, "config_bucket_update = '00:50:00', config_bucket_rainc = 2") && refused;
        q = r;
        q.config_bucket_radt = 5.0e6, q.config_bucket_rainc = q.config_bucket_rainnc = 2.0;  // sizes without the alarm
        refused = refuses_cp(q, "the physics cadences and bucket sizes config_bucket_radt = 5e+06") && refused;
        q = part(r, 3);
        q.config_pbl_interval = "00:24:00";  // two parts together (RGCDCU's and RGCDPBL's)
        refused = refuses_cp(q, "config_conv_interval = '00:30:00', config_pbl_interval = '00:24:00'") && refused;
        expect(refused, "check_physics_supported refuses other cadence values, parts together and sizes alone");
        // at a time step other than the references' 720 s, and on a variable-resolution mesh
        bool dt = true;
        for (int k = 0; k < 8; ++k)
          if (k == 7 || verified(k))
            for (const phys::PhysicsConfig& base : {r, cp24}) {
              phys::PhysicsConfig x = k == 7 ? (base.config_physics_suite == "convection_permitting" ? cpov : ov)
                                             : part(base, k);
              const std::string n = phys::cadence_set(x);
              for (real d : {600.0, 360.0, 721.0}) {
                x.config_dt = d;
                dt = refuses_cp(x, "the physics cadences and bucket sizes of " + n + " with a config_dt other than 720") &&
                     dt;
              }
              x.config_dt = 720.0;
              if (base.config_physics_suite == "convection_permitting") continue;  // refused there as a whole
              std::string e;
              try {
                phys::check_physics_on_mesh(x, true, 48000.0);
              } catch (const Error& err) {
                e = err.what();
              }
              dt = !n.empty() && accepts(x) &&
                   e.find("the physics cadences and bucket sizes of " + n + " on a variable-resolution mesh") !=
                       std::string::npos && dt;
            }
        phys::PhysicsConfig d = r;
        d.config_dt = 600.0;  // the Registry defaults at any time step
        expect(dt && accepts(d), "check_physics_supported refuses RGOV and its parts at another config_dt, "
                                 "check_physics_on_mesh on a variable-resolution mesh");
      }
      {  // RGOS*: each of RGOFF's six switches alone is accepted; two of them together are refused
        phys::PhysicsConfig one[6] = {r, r, r, r, r, r};
        one[0].config_convection_scheme = "off";
        one[1].config_gwdo_scheme = "off";
        one[2].config_radt_cld_scheme = "cld_incidence";
        one[3].config_sfc_albedo = false;
        one[4].config_sfc_snowalbedo = false;
        one[5].config_ysu_pblmix = true;
        bool all = true;
        for (const phys::PhysicsConfig& x : one) all = accepts(x) && all;
        expect(all, "check_physics_supported accepts each of RGOFF's switches alone (RGOS*)");
        q = r;
        q.config_convection_scheme = q.config_gwdo_scheme = "off";
        expect(refuses_cp(q, "a part of RGOFF's switches"),
               "check_physics_supported refuses the convection and the GWDO off (no run verifies the pair)");
        q = r;
        q.config_sfc_albedo = false;
        q.config_ysu_pblmix = true;
        expect(refuses_cp(q, "a part of RGOFF's switches"),
               "check_physics_supported refuses config_sfc_albedo = false with config_ysu_pblmix = true");
      }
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
      // and as the single change to convection_permitting (RGCPTHA, with its restart from the 12:10 checkpoint)
      phys::PhysicsConfig cth = p;
      cth.config_microp_scheme = "mp_thompson_aerosols";
      expect(accepts(cth), "check_physics_supported accepts RGCPTHA's convection_permitting with mp_thompson_aerosols");
      q = cth;
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGCPTHA's convection_permitting restart");
      q = cth;
      q.config_radtlw_interval = "01:00:00";
      q.config_radtsw_interval = "00:20:00";
      q.config_bucket_update = "00:50:00";
      q.config_conv_interval = "00:30:00";
      q.config_pbl_interval = "00:24:00";
      expect(refuses_cp(q, "config_bucket_update = '00:50:00' with config_microp_scheme = 'mp_thompson_aerosols'"),
             "check_physics_supported refuses RGCPOV's cadences with convection_permitting and mp_thompson_aerosols");
      q = cth;
      q.config_convection_scheme = "off";
      expect(refuses_cp(q, "a scheme switched off with config_microp_scheme = 'mp_thompson_aerosols'") ||
                 refuses_cp(q, "config_convection_scheme = 'off' with config_microp_scheme = 'mp_thompson_aerosols'"),
             "check_physics_supported refuses a scheme off with convection_permitting and mp_thompson_aerosols");
      q = cth;
      q.config_sounding_interval = "01:00:00";
      expect(refuses_cp(q, "config_microp_scheme = 'mp_thompson_aerosols' with convection_permitting and "
                           "config_sounding_interval set"),
             "check_physics_supported refuses RGCPSND's soundings with convection_permitting and mp_thompson_aerosols");
      q = cth;
      q.config_microp_re = true;
      expect(refuses_cp(q, "config_microp_re = true with another single change"),
             "check_physics_supported refuses config_microp_re with convection_permitting and mp_thompson_aerosols");
      {  // RGCPTHA with a MYNN set (RGMYC's mixclouds 0 turns the aerosol mixing off, RGMYP's mixscalars 0 too; RGMYL's
         // closure only changes khdz): no reference runs the pair
        bool all = true;
        for (int s = 0; s < 4; ++s) {
          q = cth;
          if (s == 0) q.config_mynn_closure = 3.0;
          if (s == 1) q.config_mynn_edmf = q.config_mynn_mixclouds = 0;
          if (s == 2) {  // RGMYP's whole set
            q.config_mynn_cloudpdf = q.config_mynn_scaleaware = q.config_mynn_dheat_opt = 0;
            q.config_mynn_mixscalars = 0;
          }
          if (s == 3) q.config_mynn_tkeadvect = true;
          all = refuses_cp(q, "with config_microp_scheme = 'mp_thompson_aerosols' (RGCPTHA has MYNN's defaults only)") && all;
        }
        expect(all, "check_physics_supported refuses the MYNN options with convection_permitting and mp_thompson_aerosols");
      }
      {  // the single scheme changes of convection_permitting (RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM), each
         // alone and with its restart; not two together, with mp_thompson_aerosols, an override set, config_microp_re,
         // the soundings or a MYNN option
        auto accepts_quiet = [&](const phys::PhysicsConfig& x) {
          try {
            phys::check_physics_supported(x);
          } catch (const Error&) {
            return false;
          }
          return true;
        };
        auto change = [&](int s) {
          phys::PhysicsConfig x = p;
          if (s == 0) x.config_convection_scheme = "cu_kain_fritsch";
          if (s == 1) x.config_convection_scheme = "cu_tiedtke";
          if (s == 2) x.config_convection_scheme = "cu_ntiedtke";
          if (s == 3) x.config_lsm_scheme = "sf_noahmp";
          if (s == 4) x.config_radt_cld_scheme = "cld_fraction_thompson";
          if (s == 5) {  // with RGCAM's camdim1 and absorptivity cadence
            x.config_radt_lw_scheme = "cam_lw";
            x.config_radt_sw_scheme = "cam_sw";
            x.camdim1 = 4;
            x.config_camrad_abs_update = "06:00:00";
          }
          return x;
        };
        const char* name[] = {"cu_kain_fritsch", "cu_tiedtke", "cu_ntiedtke", "sf_noahmp", "cld_fraction_thompson",
                              "cam_lw / cam_sw"};
        bool ok = true, pairs = true, others = true;
        for (int s = 0; s < 6; ++s) {
          const std::string w = std::string(" with convection_permitting and ") + name[s];
          q = change(s);
          q.config_do_restart = false;
          ok = accepts(q) && ok;
          q.config_do_restart = true;
          ok = accepts(q) && ok;
          for (int t = s + 1; t < 6; ++t) {
            if (s < 3 && t < 3) continue;  // one option
            q = change(s);
            const phys::PhysicsConfig y = change(t);
            q.config_convection_scheme = s < 3 ? q.config_convection_scheme : y.config_convection_scheme;
            q.config_lsm_scheme = s == 3 ? q.config_lsm_scheme : y.config_lsm_scheme;
            q.config_radt_cld_scheme = s == 4 ? q.config_radt_cld_scheme : y.config_radt_cld_scheme;
            q.config_radt_lw_scheme = y.config_radt_lw_scheme;
            q.config_radt_sw_scheme = y.config_radt_sw_scheme;
            pairs = !accepts_quiet(q) && pairs;
          }
          q = change(s);
          q.config_microp_scheme = "mp_thompson_aerosols";
          pairs = !accepts_quiet(q) && pairs;
          q = change(s);
          q.config_microp_re = true;
          others = !accepts_quiet(q) && others;
          q = change(s);
          q.config_sounding_interval = "01:00:00";
          others = !accepts_quiet(q) && others;
          q = change(s);
          q.config_radtlw_interval = "01:00:00";
          q.config_radtsw_interval = "00:20:00";
          q.config_bucket_update = "00:50:00";
          q.config_conv_interval = "00:30:00";
          q.config_pbl_interval = "00:24:00";
          others = !accepts_quiet(q) && others;
          q = change(s);
          q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
          others = !accepts_quiet(q) && others;
          q = change(s);
          q.config_mynn_tkeadvect = true;
          others = refuses_cp(q, "the MYNN option config_mynn_tkeadvect = true" + w) && others;
          q = change(s);
          q.config_gwdo_scheme = "off";
          others = !accepts_quiet(q) && others;
        }
        expect(ok, "check_physics_supported accepts each single scheme change of convection_permitting and its restart");
        expect(pairs, "check_physics_supported refuses two scheme changes of convection_permitting together");
        expect(others, "check_physics_supported refuses a single scheme change of convection_permitting with another "
                       "change (override set, config_microp_re, soundings, MYNN option, GWDO off)");
        q = change(2);
        q.config_microp_re = true;
        expect(refuses_cp(q, "config_microp_re = true with convection_permitting and cu_ntiedtke"),
               "check_physics_supported refuses config_microp_re with convection_permitting and cu_ntiedtke");
        q = change(2);
        q.config_sounding_interval = "01:00:00";
        expect(refuses_cp(q, "config_sounding_interval = '01:00:00' with convection_permitting and cu_ntiedtke"),
               "check_physics_supported refuses the soundings with convection_permitting and cu_ntiedtke");
        q = change(2);
        q.config_lsm_scheme = "sf_noahmp";
        expect(refuses_cp(q, "two scheme changes of convection_permitting together"),
               "check_physics_supported refuses cu_ntiedtke with sf_noahmp with convection_permitting");
        q = change(2);
        q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
        expect(refuses_cp(q, "config_sst_update = true with convection_permitting and cu_ntiedtke"),
               "check_physics_supported refuses RGCPSST's updates with convection_permitting and cu_ntiedtke");
        q = change(5);
        q.config_microp_scheme = "mp_thompson_aerosols";
        expect(refuses_cp(q, "two scheme changes of convection_permitting together") ||
                   refuses_cp(q, "cam_lw / cam_sw with another single change"),
               "check_physics_supported refuses the CAM radiation with mp_thompson_aerosols with convection_permitting");
        q = change(4);
        q.config_microp_re = true;
        expect(refuses_cp(q, "config_microp_re = true with another single change") ||
                   refuses_cp(q, "config_microp_re = true with convection_permitting and cld_fraction_thompson"),
               "check_physics_supported refuses config_microp_re with convection_permitting and cld_fraction_thompson");
        q = p;
        q.config_sfclayer_scheme = "sf_monin_obukhov";
        expect(refuses_cp(q, "config_sfclayer_scheme = 'sf_monin_obukhov' (convection_permitting: 'sf_mynn')"),
               "check_physics_supported refuses sf_monin_obukhov with convection_permitting");
        q = p;
        q.config_microp_scheme = "mp_wsm6";
        expect(refuses_cp(q, "config_microp_scheme = 'mp_wsm6' (convection_permitting: 'mp_thompson')"),
               "check_physics_supported refuses mp_wsm6 with convection_permitting");
        // Noah-MP with convection_permitting (RGCPNMP): the Registry defaults of config_noahmp_iopt_* only, and no urban
        // physics (RGNMA ... RGNMH and RGURB run mesoscale_reference)
        q = change(3);
        rgnm_set(q.noahmp, 0);
        expect(refuses_cp(q, "a config_noahmp_iopt_* value other than the Registry default with convection_permitting "
                             "and sf_noahmp"),
               "check_physics_supported refuses RGNMA's set with convection_permitting and sf_noahmp");
        q = change(3);
        rgnm_set(q.noahmp, 3);
        q.config_do_restart = true;
        expect(refuses_cp(q, "a config_noahmp_iopt_* value other than the Registry default with convection_permitting "
                             "and sf_noahmp"),
               "check_physics_supported refuses RGNMD's set with convection_permitting and sf_noahmp on a restart");
        q = change(3);
        q.config_urban_physics = true;
        expect(refuses_cp(q, "config_urban_physics = true with convection_permitting"),
               "check_physics_supported refuses config_urban_physics with convection_permitting and sf_noahmp");
      }
      {  // the PBL / surface-layer pairs no suite runs (RGCPYSU, RGCPYSO, RGMYNN; cppmpas-data ci/rgpbl/README.md), each
         // alone and with its restart; not with another scheme change, an override set, config_microp_re, the
         // soundings, OML, the IAU, a MYNN option, config_ysu_pblmix, a single-option change or DA cycling
        auto accepts_quiet = [&](const phys::PhysicsConfig& x) {
          try {
            phys::check_physics_supported(x);
          } catch (const Error&) {
            return false;
          }
          return true;
        };
        phys::PhysicsConfig ysu = p, yso = p, mynn = p;
        ysu.config_pbl_scheme = yso.config_pbl_scheme = "bl_ysu";
        ysu.config_sfclayer_scheme = ysu.config_sfclayer_scheme_namelist = "sf_monin_obukhov_rev";
        yso.config_sfclayer_scheme = yso.config_sfclayer_scheme_namelist = "sf_monin_obukhov";
        mynn.config_physics_suite = "mesoscale_reference";
        mynn.config_microp_scheme = "mp_wsm6";
        mynn.config_convection_scheme = "cu_ntiedtke";
        mynn.config_pbl_scheme = "bl_mynn";
        mynn.config_sfclayer_scheme = "sf_mynn";
        mynn.config_sfclayer_scheme_namelist = "suite";
        const phys::PhysicsConfig pairs[] = {ysu, yso, mynn};
        const char* w[] = {" with convection_permitting and config_pbl_scheme = 'bl_ysu'",
                           " with convection_permitting and config_pbl_scheme = 'bl_ysu'",
                           " with mesoscale_reference and config_pbl_scheme = 'bl_mynn'"};
        bool ok = true, others = true;
        auto other = [&](bool good, int s, const char* what) {
          if (!good) std::printf("  pair %d accepted or refused otherwise with %s\n", s, what);
          others = good && others;
        };
        for (int s = 0; s < 3; ++s) {
          q = pairs[s];
          q.config_do_restart = false;
          ok = accepts(q) && ok;
          q.config_do_restart = true;
          ok = accepts(q) && ok;
          q = pairs[s];
          q.config_convection_scheme = "cu_kain_fritsch";
          other(!accepts_quiet(q), s, "config_convection_scheme = 'cu_kain_fritsch'");
          q = pairs[s];
          q.config_lsm_scheme = "sf_noahmp";
          other(!accepts_quiet(q), s, "config_lsm_scheme = 'sf_noahmp'");
          q = pairs[s];
          q.config_radt_cld_scheme = "cld_fraction_thompson";
          other(!accepts_quiet(q), s, "config_radt_cld_scheme = 'cld_fraction_thompson'");
          q = pairs[s];
          q.config_microp_scheme = "mp_thompson_aerosols";
          other(!accepts_quiet(q), s, "config_microp_scheme = 'mp_thompson_aerosols'");
          q = pairs[s];
          q.config_radt_lw_scheme = "cam_lw";
          q.config_radt_sw_scheme = "cam_sw";
          q.camdim1 = 4;
          q.config_camrad_abs_update = "06:00:00";
          other(refuses_cp(q, std::string("another scheme change") + w[s]), s, "cam_lw / cam_sw");
          q = pairs[s];
          q.config_gwdo_scheme = "off";
          other(!accepts_quiet(q), s, "config_gwdo_scheme = 'off'");
          q = pairs[s];
          q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
          other(refuses_cp(q, std::string("config_sst_update = true") + w[s]), s, "the three surface updates");
          q = pairs[s];
          q.config_microp_re = true;
          other(refuses_cp(q, std::string("config_microp_re = true") + w[s]), s, "config_microp_re = true");
          q = pairs[s];
          q.config_sounding_interval = "01:00:00";
          other(!accepts_quiet(q), s, "config_sounding_interval = '01:00:00'");
          q = pairs[s];
          q.config_oml1d = true;
          other(!accepts_quiet(q), s, "config_oml1d = true");
          q = pairs[s];
          q.config_IAU_option = "on";
          other(!accepts_quiet(q), s, "config_IAU_option = 'on'");
          q = pairs[s];
          q.config_mynn_tkeadvect = true;
          other(!accepts_quiet(q), s, "config_mynn_tkeadvect = true");
          q = pairs[s];
          q.config_ysu_pblmix = true;
          other(refuses_cp(q, std::string("config_ysu_pblmix = true") + w[s]), s, "config_ysu_pblmix = true");
          q = pairs[s];
          q.config_radt_cld_overlap = "random";
          other(refuses_cp(q, std::string("a cloud overlap, config_microphysics_top, config_n_microp or "
                                           "config_greeness_update change") + w[s]),
                s, "config_radt_cld_overlap = 'random'");
          q = pairs[s];
          q.config_do_DAcycling = true;
          other(!accepts_quiet(q), s, "config_do_DAcycling = true");
          q = pairs[s];  // RGCPOFF's whole set (RGOFF's, config_ysu_pblmix included, with mesoscale_reference)
          q.config_convection_scheme = q.config_gwdo_scheme = "off";
          q.config_radt_cld_scheme = "cld_incidence";
          q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
          q.config_ysu_pblmix = s == 2;
          other(!accepts_quiet(q), s, "RGCPOFF's / RGOFF's switches");
          q.config_ysu_pblmix = true;
          other(!accepts_quiet(q), s, "RGCPOFF's / RGOFF's switches and config_ysu_pblmix = true");
          for (std::string phys::PhysicsConfig::*f : {&phys::PhysicsConfig::config_radt_lw_scheme,
                                                       &phys::PhysicsConfig::config_microp_scheme,
                                                       &phys::PhysicsConfig::config_lsm_scheme}) {
            q = pairs[s];
            q.*f = "off";
            other(!accepts_quiet(q), s, "a scheme 'off' (RGX*, RGCPX*)");
          }
          q = pairs[s];
          q.config_mynn_closure = 2.0;
          other(!accepts_quiet(q), s, "config_mynn_closure = 2.0");
        }
        expect(ok, "check_physics_supported accepts RGCPYSU's, RGCPYSO's and RGMYNN's PBL and surface layer and their "
                   "restarts");
        expect(others, "check_physics_supported refuses a PBL / surface-layer pair with another change");
        q = mynn;
        q.config_mynn_closure = 3.0;
        expect(refuses_cp(q, "the MYNN option config_mynn_closure = 3"),
               "check_physics_supported refuses a MYNN option with mesoscale_reference and bl_mynn");
        q = mynn;
        q.config_sfclayer_scheme_namelist = "off";
        expect(refuses_cp(q, "sf_mynn without the sfclayer package"),
               "check_physics_supported refuses bl_mynn with mesoscale_reference and the sfclayer package off");
        q = ysu;
        q.config_sfclayer_scheme = "sf_mynn";
        expect(refuses_cp(q, "config_sfclayer_scheme = 'sf_mynn' (convection_permitting: 'sf_monin_obukhov_rev')"),
               "check_physics_supported refuses bl_ysu with sf_mynn with convection_permitting");
        q = mynn;
        q.config_sfclayer_scheme = "sf_monin_obukhov_rev";
        expect(refuses_cp(q, "config_sfclayer_scheme = 'sf_monin_obukhov_rev' (mesoscale_reference: 'sf_mynn')"),
               "check_physics_supported refuses bl_mynn without sf_mynn with mesoscale_reference");
        q = p;
        q.config_pbl_scheme = "bl_ysu";
        q.config_sfclayer_scheme = "sf_mynn";
        expect(!accepts_quiet(q), "check_physics_supported refuses bl_ysu with convection_permitting's sf_mynn");
        q = p;
        q.config_pbl_scheme = "off";
        expect(refuses_cp(q, "config_pbl_scheme = 'off' (convection_permitting: 'bl_mynn')"),
               "check_physics_supported refuses the PBL off with convection_permitting");
      }
      {  // check_physics_supported_on_ranks: options accepted on one rank without an N-rank run are refused on several
        auto refuses_n = [&](const phys::PhysicsConfig& x, const std::string& text) {
          try {
            phys::check_physics_supported_on_ranks(x, 4);
          } catch (const Error& e) {
            return std::string(e.what()).find(text + " on 4 ranks has no verified port") != std::string::npos;
          }
          return false;
        };
        auto accepts_n = [&](const phys::PhysicsConfig& x, int n) {
          try {
            phys::check_physics_supported_on_ranks(x, n);
          } catch (const Error& e) {
            std::printf("  unexpected: %s\n", e.what());
            return false;
          }
          return true;
        };
        phys::PhysicsConfig rg = m, rgcp = p;
        rg.config_lsm_scheme = "sf_noah";
        rgcp.config_do_restart = false;
        expect(accepts_n(rg, 4) && accepts_n(rgcp, 4),
               "check_physics_supported_on_ranks accepts RG's and RGCP's options on 4 ranks");
        bool all = true;
        for (int s = 0; s < 6; ++s) {  // RGMYL, RGMYP's mixscalars, RGMYC, RGMYB's mixqt, RGMYM's stfunc, RGMYT
          q = rgcp;
          if (s == 0) q.config_mynn_closure = 3.0;
          if (s == 1) q.config_mynn_mixscalars = 0;
          if (s == 2) q.config_mynn_edmf = q.config_mynn_mixclouds = 0;
          if (s == 3) q.config_mynn_mixqt = 1;
          if (s == 4) q.config_mynn_stfunc = 0;
          if (s == 5) q.config_mynn_tkeadvect = true;
          const char* first[] = {"closure = 3.0", "mixscalars = 0", "edmf = 0", "mixqt = 1", "stfunc = 0", "tkeadvect = true"};
          all = refuses_n(q, std::string("the MYNN option config_mynn_") + first[s]) && all;
          expect(accepts_n(q, 1), "check_physics_supported_on_ranks accepts every option on one rank");
        }
        expect(all, "check_physics_supported_on_ranks refuses the config_mynn_* options on several ranks");
        q = rg;
        q.config_radt_cld_overlap = "exponential_random";
        expect(refuses_n(q, "config_radt_cld_overlap = 'exponential_random'"),
               "check_physics_supported_on_ranks refuses a cloud overlap (RGOVLX) on several ranks");
        q = rg;
        q.config_radt_cld_dcorrlen = "latitude_varying";
        expect(refuses_n(q, "config_radt_cld_dcorrlen = 'latitude_varying'"),
               "check_physics_supported_on_ranks refuses the latitude-varying decorrelation length on several ranks");
        q = rg;
        q.config_microphysics_top = 15000.0;
        expect(refuses_n(q, "config_microphysics_top /= 45000"),
               "check_physics_supported_on_ranks refuses config_microphysics_top (RGMPT) on several ranks");
        q = rg;
        q.config_n_microp = 3;
        expect(refuses_n(q, "config_n_microp = 3"), "check_physics_supported_on_ranks refuses config_n_microp (RGNMIC) on several ranks");
        {  // RGOS*, RGCPOS*: one of RGOFF's switches alone on one rank only (RGOFFP4, RGCPOFFP4: the whole sets)
          bool refused = true;
          for (int s = 0; s < 11; ++s) {
            q = s < 6 ? rg : rgcp;
            const int k = s < 6 ? s : s - 6;
            if (k == 0) q.config_convection_scheme = "off";
            if (k == 1) q.config_gwdo_scheme = "off";
            if (k == 2) q.config_radt_cld_scheme = "cld_incidence";
            if (k == 3) q.config_sfc_albedo = false;
            if (k == 4) q.config_sfc_snowalbedo = false;
            if (k == 5) q.config_ysu_pblmix = true;
            refused = refuses_n(q, "one of RGOFF's switches alone (the convection, the GWDO or the cloud fraction off, an albedo "
                                    "switch false or config_ysu_pblmix true)") && accepts_n(q, 1) && refused;
          }
          expect(refused, "check_physics_supported_on_ranks refuses each of RGOFF's switches alone on several ranks");
          phys::PhysicsConfig off4 = rg, cpoff4 = rgcp;
          off4.config_convection_scheme = off4.config_gwdo_scheme = cpoff4.config_convection_scheme =
              cpoff4.config_gwdo_scheme = "off";
          off4.config_radt_cld_scheme = cpoff4.config_radt_cld_scheme = "cld_incidence";
          off4.config_sfc_albedo = off4.config_sfc_snowalbedo = cpoff4.config_sfc_albedo =
              cpoff4.config_sfc_snowalbedo = false;
          off4.config_ysu_pblmix = true;
          expect(accepts_n(off4, 4) && accepts_n(cpoff4, 4),
                 "check_physics_supported_on_ranks accepts RGOFF's and RGCPOFF's whole sets on 4 ranks");
        }
        q = rg;
        q.config_greeness_update = "05:00:00";
        expect(refuses_n(q, "config_greeness_update = '05:00:00'"),
               "check_physics_supported_on_ranks refuses the greenness cadence (RGGRN) on several ranks");
        {  // RGSST's parts (RGSU*, RGCPSU*: one rank only); RGSST's and RGCPSST's three on 4 ranks (RGSSTP4, RGCPSSTP4)
          phys::PhysicsConfig a = rg, b = rgcp, w = rg;
          a.config_sstdiurn_update = true;
          b.config_sst_update = b.config_deepsoiltemp_update = true;
          w.config_sst_update = w.config_sstdiurn_update = w.config_deepsoiltemp_update = true;
          expect(refuses_n(a, "the surface updates config_sstdiurn_update = true (RGSUD's part of RGSST's)") &&
                     accepts_n(a, 1) &&
                     refuses_n(b, "the surface updates config_sst_update = true, config_deepsoiltemp_update = true "
                                  "(RGCPSUST's part of RGSST's)") &&
                     accepts_n(b, 1) && accepts_n(w, 4),
                 "check_physics_supported_on_ranks refuses RGSUD's and RGCPSUST's parts on several ranks, not RGSST's");
        }
        expect(refuses_n(cth, "config_microp_scheme = 'mp_thompson_aerosols'"),
               "check_physics_supported_on_ranks refuses RGCPTHA on several ranks");
        // RGOV's parts (RGCD*, RGCPCD*: one rank only); RGOV's and RGCPOV's whole set on 4 ranks (RGOVP4, RGCPOVP4)
        {
          phys::PhysicsConfig a = rg, b = rgcp;
          a.config_conv_interval = "00:30:00";
          b.config_pbl_interval = "00:24:00";
          phys::PhysicsConfig w = rg;
          w.config_radtlw_interval = "01:00:00", w.config_radtsw_interval = "00:20:00";
          w.config_bucket_update = "00:50:00", w.config_conv_interval = "00:30:00", w.config_pbl_interval = "00:24:00";
          w.config_bucket_radt = 5.0e6, w.config_bucket_rainc = w.config_bucket_rainnc = 2.0;
          expect(refuses_n(a, "config_conv_interval = '00:30:00' (RGCDCU's part of RGOV's set)") && accepts_n(a, 1) &&
                     refuses_n(b, "config_pbl_interval = '00:24:00' (RGCDPBL's part of RGOV's set)") &&
                     accepts_n(b, 1) && accepts_n(w, 4),
                 "check_physics_supported_on_ranks refuses RGCDCU's and RGCPCDPBL's parts on several ranks, not RGOV's set");
          // every part with either suite on 2 and 4 ranks (INT121 review: opm139rev M3), accepted on one; RGCPOV's
          // whole set on 4 ranks (RGCPOVP4)
          const char* parts[] = {"RGCDLW", "", "RGCDRAD", "RGCDCU", "RGCDPBL", "RGCDBK", "RGCDBS"};
          bool all = true;
          for (int k : {0, 2, 3, 4, 6})
            for (int cpk = 0; cpk < 2; ++cpk) {
              phys::PhysicsConfig x = cpk ? rgcp : rg;
              if (k == 0 || k == 2) x.config_radtlw_interval = "01:00:00";
              if (k == 2) x.config_radtsw_interval = "00:20:00";
              if (k == 3) x.config_conv_interval = "00:30:00";
              if (k == 4) x.config_pbl_interval = "00:24:00";
              if (k == 6) x.config_bucket_update = "00:50:00";
              if (k == 6) x.config_bucket_radt = 5.0e6, x.config_bucket_rainc = x.config_bucket_rainnc = 2.0;
              for (int n : {2, 4}) {
                bool refused = false;
                try {
                  phys::check_physics_supported_on_ranks(x, n);
                } catch (const Error& e) {
                  refused = std::string(e.what()).find(std::string("(") + parts[k] + "'s part of RGOV's set) on " +
                                                       (n == 2 ? "2" : "4") + " ranks has no verified port") !=
                            std::string::npos;
                }
                if (!refused) std::printf("  not refused: %s%s on %d ranks\n", parts[k], cpk ? " (cp)" : "", n);
                all = all && refused;
              }
              all = all && accepts_n(x, 1);
            }
          phys::PhysicsConfig wc = rgcp;
          wc.config_radtlw_interval = "01:00:00", wc.config_radtsw_interval = "00:20:00";
          wc.config_bucket_update = "00:50:00", wc.config_conv_interval = "00:30:00", wc.config_pbl_interval = "00:24:00";
          wc.config_bucket_radt = 5.0e6, wc.config_bucket_rainc = wc.config_bucket_rainnc = 2.0;
          expect(all && accepts_n(wc, 4),
                 "check_physics_supported_on_ranks refuses every RGCD* and RGCPCD* part on 2 and 4 ranks, accepts each "
                 "on one and RGCPOV's set on 4");
        }
        // config_urban_physics = true (RGURB: one rank only)
        q = rg;
        q.config_lsm_scheme = "sf_noahmp";
        q.config_urban_physics = true;
        expect(refuses_n(q, "config_urban_physics = true") && accepts_n(q, 1),
               "check_physics_supported_on_ranks refuses RGURB's config_urban_physics = true on several ranks");
        // RGUGWP's and RGNGW's bl_ugwp_gwdo (one rank only)
        q = rg;
        q.config_gwdo_scheme = "bl_ugwp_gwdo";
        expect(refuses_n(q, "config_gwdo_scheme = 'bl_ugwp_gwdo'") && accepts_n(q, 1),
               "check_physics_supported_on_ranks refuses RGUGWP's bl_ugwp_gwdo on several ranks");
        // the config_noahmp_iopt_* options other than the Registry defaults (RGNMA ... RGNMH: one rank only), with
        // Noah-MP or not; RGNMP's defaults accepted
        q = rg;
        q.config_lsm_scheme = "sf_noahmp";
        expect(accepts_n(q, 4), "check_physics_supported_on_ranks accepts RGNMP's Noah-MP defaults on several ranks");
        {
          const char* name[] = {"dveg = 1", "runsrf = 5", "soil = 2", "snf = 5", "tdrn = 1"};
          bool every = true;
          for (int s = 0; s < 5; ++s) {
            q = rg;
            q.config_lsm_scheme = s % 2 ? "sf_noah" : "sf_noahmp";
            if (s == 0) q.noahmp.dveg = 1;
            if (s == 1) q.noahmp.runsrf = 5;
            if (s == 2) q.noahmp.soil = 2;
            if (s == 3) q.noahmp.snf = 5;
            if (s == 4) q.noahmp.tdrn = 1;
            every = refuses_n(q, std::string("config_noahmp_iopt_") + name[s]) && accepts_n(q, 1) && every;
          }
          expect(every, "check_physics_supported_on_ranks refuses every non-default config_noahmp_iopt_* on several ranks");
        }
        // the soundings on several ranks: RGSND and RGCPSND (rgsndp4, rgcpsndp4); not RGKFSND's Kain-Fritsch
        {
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
          const phys::PhysicsConfig rgsnd = with_snd(rg), rgcpsnd = with_snd(rgcp);
          phys::PhysicsConfig rgkfsnd = rgsnd;
          rgkfsnd.config_convection_scheme = "cu_kain_fritsch";
          expect(accepts(rgsnd) && accepts(rgcpsnd) && accepts(rgkfsnd),
                 "check_physics_supported accepts RGSND's, RGCPSND's and RGKFSND's soundings on one rank");
          expect(accepts_n(rgsnd, 4) && accepts_n(rgcpsnd, 4) && accepts_n(rgkfsnd, 1),
                 "check_physics_supported_on_ranks accepts RGSND's and RGCPSND's soundings on several ranks");
          expect(refuses_n(rgkfsnd, "config_convection_scheme = 'cu_kain_fritsch' with config_sounding_interval = '01:00:00'"),
                 "check_physics_supported_on_ranks refuses RGKFSND's soundings on several ranks");
        }
        {  // RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM: one-rank runs only
          bool all = true;
          const char* what[] = {"config_convection_scheme = 'cu_kain_fritsch'", "config_convection_scheme = 'cu_tiedtke'",
                                "config_convection_scheme = 'cu_ntiedtke'", "config_lsm_scheme = 'sf_noahmp'",
                                "config_radt_cld_scheme = 'cld_fraction_thompson'",
                                "config_radt_lw_scheme = 'cam_lw' with convection_permitting"};
          for (int s = 0; s < 6; ++s) {
            q = rgcp;
            if (s == 0) q.config_convection_scheme = "cu_kain_fritsch";
            if (s == 1) q.config_convection_scheme = "cu_tiedtke";
            if (s == 2) q.config_convection_scheme = "cu_ntiedtke";
            if (s == 3) q.config_lsm_scheme = "sf_noahmp";
            if (s == 4) q.config_radt_cld_scheme = "cld_fraction_thompson";
            if (s == 5) q.config_radt_lw_scheme = "cam_lw", q.config_radt_sw_scheme = "cam_sw";
            all = refuses_n(q, what[s]) && accepts_n(q, 1) && all;
          }
          expect(all, "check_physics_supported_on_ranks refuses the single scheme changes of convection_permitting on "
                      "several ranks");
        }
        {  // RGCPYSU, RGCPYSO, RGMYNN: one-rank runs only
          q = rgcp;
          q.config_pbl_scheme = "bl_ysu";
          q.config_sfclayer_scheme = "sf_monin_obukhov_rev";
          bool all = refuses_n(q, "config_pbl_scheme = 'bl_ysu'") && accepts_n(q, 1);
          q.config_sfclayer_scheme = "sf_monin_obukhov";
          all = refuses_n(q, "config_pbl_scheme = 'bl_ysu'") && all;
          q = rg;
          q.config_pbl_scheme = "bl_mynn";
          q.config_sfclayer_scheme = "sf_mynn";
          all = refuses_n(q, "config_pbl_scheme = 'bl_mynn'") && accepts_n(q, 1) && all;
          expect(all, "check_physics_supported_on_ranks refuses the PBL / surface-layer pairs on several ranks");
        }
        {  // one scheme off (RGXLW, RGXMP, RGXLSM, RGCPXLW, RGCPXMP, RGCPXLSM): each alone with either suite on a cold
           // start, one rank; not two together, not restarted, not with another change, not on several ranks. The
           // shortwave radiation and the PBL off stop MPAS (RGXSW, RGXPBL, RGCPXSW, RGCPXPBL): refused
          auto x_off = [](phys::PhysicsConfig x, int s) {
            std::string* f[] = {&x.config_radt_lw_scheme, &x.config_microp_scheme, &x.config_lsm_scheme};
            *f[s] = "off";
            return x;
          };
          const char* name[] = {"config_radt_lw_scheme", "config_microp_scheme", "config_lsm_scheme"};
          bool acc = true, two = true, rst = true, other = true, ranks = true, crash = true;
          for (const phys::PhysicsConfig* base : {&rg, &rgcp}) {
            q = *base;
            q.config_radt_sw_scheme = "off";
            crash = refuses_cp(q, "config_radt_sw_scheme = 'off'") && crash;
            q = *base;
            q.config_pbl_scheme = "off";
            crash = refuses_cp(q, "config_pbl_scheme = 'off'") && crash;
            for (int s = 0; s < 3; ++s) {
              const std::string w = std::string(" with ") + name[s] + " = 'off'";
              q = x_off(*base, s);
              acc = accepts(q) && acc;
              ranks = refuses_n(q, std::string(name[s]) + " = 'off'") && ranks;
              two = refuses_cp(x_off(q, (s + 1) % 3), "'off' together") && two;
              q.config_do_restart = true;
              rst = refuses_cp(q, "config_do_restart = true" + w) && rst;
              q = x_off(*base, s);
              q.config_convection_scheme = "off";
              q.config_gwdo_scheme = "off";
              q.config_radt_cld_scheme = "cld_incidence";
              q.config_sfc_albedo = q.config_sfc_snowalbedo = false;
              q.config_ysu_pblmix = base == &rg;
              other = refuses_cp(q, "config_sfc_albedo = false" + w) && other;
              q = x_off(*base, s);
              q.config_microp_re = true;
              other = refuses_cp(q, "config_microp_re = true" + w) && other;
              q = x_off(*base, s);
              q.config_convection_scheme = "cu_kain_fritsch";
              other = refuses_cp(q, "another scheme change" + w) && other;
              q = x_off(*base, s);
              q.config_sounding_interval = "01:00:00";
              other = refuses_cp(q, w) && other;
              if (base == &rg) {
                q = x_off(*base, s);
                q.config_microphysics_top = 15000.;
                other = refuses_cp(q, "config_microphysics_top") && other;
              } else {
                q = x_off(*base, s);
                q.config_mynn_closure = 2.0;
                other = refuses_cp(q, "the MYNN option config_mynn_closure = 2.0" + w) && other;
              }
            }
          }
          expect(crash, "check_physics_supported refuses the shortwave radiation and the PBL 'off' (MPAS stops)");
          expect(acc, "check_physics_supported accepts each of the longwave radiation, microphysics, land surface 'off' alone");
          expect(two, "check_physics_supported refuses two schemes 'off' together");
          expect(rst, "check_physics_supported refuses a restart with one scheme 'off'");
          expect(other, "check_physics_supported refuses one scheme 'off' with another change");
          expect(ranks, "check_physics_supported_on_ranks refuses one scheme 'off' on several ranks");
          // RGMY2: closure 2.0 on one rank only, not restarted
          q = rgcp;
          q.config_mynn_closure = 2.0;
          expect(accepts(q) && refuses_n(q, "the MYNN option config_mynn_closure = 2.0"),
                 "check_physics_supported accepts closure 2.0 on one rank and refuses it on several");
          q.config_do_restart = true;
          expect(refuses_cp(q, "config_do_restart = true with config_mynn_closure = 2.0"),
                 "check_physics_supported refuses a restart with closure 2.0");
        }
        // without the physics suite: MW / JW / SC and MW's restart accepted; an LES model and SC's Kessler restart not
        phys::PhysicsConfig dy;
        dy.config_physics_suite = "none";
        dy.config_les_model = "none";
        dy.config_microp_scheme = "mp_kessler";
        bool dy_ok = accepts_n(dy, 4);
        q = dy;
        q.config_microp_scheme = "off";
        q.config_do_restart = true;
        dy_ok = accepts_n(q, 4) && dy_ok;
        expect(dy_ok, "check_physics_supported_on_ranks accepts SC's run and a restart without Kessler on several ranks");
        q = dy;
        q.config_do_restart = true;
        expect(refuses_n(q, "config_do_restart = true with config_microp_scheme = 'mp_kessler'"),
               "check_physics_supported_on_ranks refuses SC's Kessler restart on several ranks");
        expect(accepts_n(q, 1), "check_physics_supported_on_ranks accepts SC's Kessler restart on one rank");
        q = dy;
        q.config_les_model = "prognostic_1.5_order";
        expect(refuses_n(q, "an LES model (config_les_model = 'prognostic_1.5_order')"),
               "check_physics_supported_on_ranks refuses an LES model (SCTKE) on several ranks");
        // 2 ranks: RG's options only (the *p2 references: MW, JW, SC, RG, RGR24); the GPU build: what
        // tests/mpi_gpu.cmake runs (RG's options on 2 and 4 ranks, RGCP's on 4 from an init file, MW / JW / SC from
        // an init file)
        {
          auto defaults = [](phys::PhysicsConfig x) {  // the Registry defaults RG's and RGCP's namelists keep
            x.config_greeness_update = "24:00:00";
            x.config_camrad_abs_update = "06:00:00";
            x.config_radt_cld_overlap = "maximum_random";
            x.config_radt_cld_dcorrlen = "constant";
            x.config_bucket_radt = 1.0e9;
            x.config_bucket_rainc = x.config_bucket_rainnc = 100.0;
            return x;
          };
          auto refuses_at = [&](const phys::PhysicsConfig& x, int n, bool gpu, const std::string& text) {
            try {
              phys::check_physics_supported_on_ranks(x, n, false, gpu);
            } catch (const Error& e) {
              if (std::string(e.what()).find(text) != std::string::npos) return true;
              std::printf("  unexpected: %s\n", e.what());
              return false;
            }
            return false;
          };
          auto accepts_at = [&](const phys::PhysicsConfig& x, int n, bool gpu) {
            try {
              phys::check_physics_supported_on_ranks(x, n, false, gpu);
            } catch (const Error& e) {
              std::printf("  unexpected: %s\n", e.what());
              return false;
            }
            return true;
          };
          const phys::PhysicsConfig rg2 = defaults(rg), rgcp2 = defaults(rgcp);
          phys::PhysicsConfig rgr = rg2;
          rgr.config_do_restart = true;
          expect(accepts_at(rg2, 2, false) && accepts_at(rgr, 2, false),
                 "check_physics_supported_on_ranks accepts RG's options and RGR24's restart on 2 ranks");
          expect(refuses_at(rgcp2, 2, false, "config_physics_suite = 'convection_permitting' on 2 ranks"),
                 "check_physics_supported_on_ranks refuses convection_permitting on 2 ranks (RGCPP4 only)");
          q = rg2;
          q.config_convection_scheme = "cu_kain_fritsch";
          expect(accepts_at(q, 4, false) && refuses_at(q, 2, false, "config_convection_scheme = 'cu_kain_fritsch' on 2 ranks"),
                 "check_physics_supported_on_ranks refuses RGKF's change on 2 ranks (RGKFP4 only)");
          q = rg2;
          q.config_radt_lw_scheme = "cam_lw";
          q.config_radt_sw_scheme = "cam_sw";
          expect(accepts_at(q, 4, false) && refuses_at(q, 2, false, "config_radt_lw_scheme = 'cam_lw' on 2 ranks"),
                 "check_physics_supported_on_ranks refuses RGCAM's change on 2 ranks (RGCAMP4 only)");
          q = rg2;
          q.config_oml1d = true;
          expect(accepts_at(q, 4, false) && refuses_at(q, 2, false, "config_oml1d = true on 2 ranks"),
                 "check_physics_supported_on_ranks refuses RGOML's change on 2 ranks (RGOMLP4 only)");
          q = rg2;
          q.config_microp_scheme = "mp_thompson_aerosols";
          expect(accepts_at(q, 4, false) && refuses_at(q, 2, false, "config_microp_scheme = 'mp_thompson_aerosols' on 2 ranks"),
                 "check_physics_supported_on_ranks refuses RGTHA's change on 2 ranks (RGTHAP4, RGTHAGP4 only)");
          // the GPU build
          expect(accepts_at(rg2, 2, true) && accepts_at(rg2, 4, true) && accepts_at(rgr, 4, true) &&
                     accepts_at(rgcp2, 4, true),
                 "check_physics_supported_on_ranks accepts RG's (also restarted) and RGCP's options on the GPU build");
          q = rgcp2;
          q.config_do_restart = true;
          expect(accepts_at(q, 4, false) &&
                     refuses_at(q, 4, true, "config_do_restart = true with convection_permitting on 4 ranks of the GPU build"),
                 "check_physics_supported_on_ranks refuses RGCPRP4's restart on the GPU build");
          q = rg2;
          q.config_convection_scheme = "cu_kain_fritsch";
          expect(refuses_at(q, 4, true, "config_convection_scheme = 'cu_kain_fritsch' on 4 ranks of the GPU build"),
                 "check_physics_supported_on_ranks refuses RGKFP4's change on the GPU build");
          q = rg2;
          q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
          expect(accepts_at(q, 4, false) && refuses_at(q, 4, true, "config_sst_update = true on 4 ranks of the GPU build"),
                 "check_physics_supported_on_ranks refuses RGSSTP4's override on the GPU build");
          q = dy;
          q.config_microp_scheme = "off";
          q.config_do_restart = true;
          expect(accepts_at(q, 2, false) &&
                     refuses_at(q, 2, true, "config_do_restart = true without the physics suite on 2 ranks of the GPU build"),
                 "check_physics_supported_on_ranks refuses MW's restart on the GPU build (CPU build only)");
          expect(accepts_at(dy, 4, true), "check_physics_supported_on_ranks accepts SC's run on the GPU build");
        }
      }
      {  // check_physics_on_mesh: a variable-resolution mesh with RGV48's schemes only; New Tiedtke's dx < 15 km
        auto mesh_err = [&](const phys::PhysicsConfig& x, bool varres, real min_dx) -> std::string {
          try {
            phys::check_physics_on_mesh(x, varres, min_dx);
          } catch (const Error& e) {
            return e.what();
          }
          return "";
        };
        phys::PhysicsConfig v = m;
        v.config_lsm_scheme = "sf_noah";
        v.config_gwdo_scheme = "bl_ysu_gwdo";
        v.config_radt_cld_scheme = "cld_fraction";
        expect(mesh_err(v, true, 48000.0).empty() && mesh_err(v, false, 120000.0).empty(),
               "check_physics_on_mesh accepts RGV48's schemes on a variable-resolution mesh");
        const std::string w = " on a variable-resolution mesh (meshDensity other than 1) has no verified port";
        q = v;
        q.config_radt_cld_scheme = "cld_fraction_thompson";
        expect(mesh_err(q, true, 48000.0).find("config_radt_cld_scheme = 'cld_fraction_thompson'" + w) !=
                       std::string::npos &&
                   mesh_err(q, false, 48000.0).empty(),
               "check_physics_on_mesh refuses cld_fraction_thompson on a variable-resolution mesh only");
        bool all = true;
        for (const auto& [opt, val] : std::vector<std::pair<std::string, std::string>>{
                 {"config_convection_scheme", "cu_kain_fritsch"}, {"config_convection_scheme", "cu_grell_freitas"},
                 {"config_pbl_scheme", "bl_mynn"}, {"config_sfclayer_scheme", "sf_mynn"},
                 {"config_sfclayer_scheme", "sf_monin_obukhov"}, {"config_gwdo_scheme", "bl_ugwp_gwdo"}}) {
          q = v;
          if (opt == "config_convection_scheme") q.config_convection_scheme = val;
          if (opt == "config_pbl_scheme") q.config_pbl_scheme = val;
          if (opt == "config_sfclayer_scheme") q.config_sfclayer_scheme = val;
          if (opt == "config_gwdo_scheme") q.config_gwdo_scheme = val;
          all = mesh_err(q, true, 48000.0).find(opt + " = '" + val + "'" + w) != std::string::npos && all;
        }
        expect(all, "check_physics_on_mesh refuses KF, GF, MYNN, the MM5 and MYNN surface layers and UGWP there");
        expect(mesh_err(p, true, 48000.0).find("config_physics_suite = 'convection_permitting'" + w) != std::string::npos,
               "check_physics_on_mesh refuses convection_permitting on a variable-resolution mesh");
        q = v;
        q.config_convection_scheme = "cu_tiedtke";
        expect(mesh_err(q, true, 48000.0).empty(), "check_physics_on_mesh accepts the old Tiedtke scheme (no dx)");
        expect(mesh_err(v, false, 14999.0).find("below 15 km") != std::string::npos &&
                   mesh_err(v, false, 15000.0).find("below 15 km") != std::string::npos &&
                   mesh_err(v, false, 15000.1).empty(),
               "check_physics_on_mesh refuses New Tiedtke with a cell of dx below 15 km (and within rounding of it)");
        q = v;
        q.config_convection_scheme = "cu_kain_fritsch";
        expect(mesh_err(q, false, 240000.0).empty() && mesh_err(q, false, 480000.0).empty() &&
                   mesh_err(q, false, 239999.0).find("is below 240 km (the closure time") != std::string::npos &&
                   mesh_err(q, false, 120000.0).find("is below 240 km (the closure time") != std::string::npos,
               "check_physics_on_mesh refuses KF below RGKF's 240 km");
        q.config_convection_scheme = "cu_tiedtke";
        // (5 km and below: the surface layer's subgrid wind, refused for every surface layer)
        expect(mesh_err(q, false, 6000.0).empty() && mesh_err(q, false, 5000.0).find("5 km or below") != std::string::npos,
               "check_physics_on_mesh lets Tiedtke have dx below 15 km on x1 meshes (above the surface layers' 5 km)");
      }
      {  // config_o3climatology = false with a physics suite (no physics reference has it)
        q = m;
        q.config_lsm_scheme = "sf_noah";
        q.config_o3climatology = false;
        expect(refuses_cp(q, "config_o3climatology = false with a physics suite"),
               "check_physics_supported refuses config_o3climatology = false with mesoscale_reference");
        q = p;
        q.config_do_restart = false;
        q.config_o3climatology = false;
        expect(refuses_cp(q, "config_o3climatology = false with a physics suite"),
               "check_physics_supported refuses config_o3climatology = false with convection_permitting");
      }
      {  // options MPAS reads only for a scheme the run does not use (no reference has them there), RGOV's bucket sizes
         // as a part of its set, and the physics options without a physics suite (MW's, JW's and SC's values only)
        phys::PhysicsConfig rg = m;
        rg.config_lsm_scheme = "sf_noah";
        expect(accepts(rg), "check_physics_supported accepts RG's mesoscale_reference");
        q = rg;
        q.config_mynn_closure = 3.0;
        expect(refuses_cp(q, "config_mynn_closure = 3.0 with config_pbl_scheme = 'bl_ysu'"),
               "check_physics_supported refuses a config_mynn_* option with YSU");
        q = rg;
        q.config_mynn_tkeadvect = true;
        q.config_do_restart = true;
        expect(refuses_cp(q, "config_mynn_tkeadvect = true with config_pbl_scheme = 'bl_ysu'"),
               "check_physics_supported refuses RGMYT's option with YSU in a restart");
        q = rg;
        q.noahmp.dveg = 1;
        expect(refuses_cp(q, "a config_noahmp_iopt_* value other than the Registry default with config_lsm_scheme = "
                             "'sf_noah'"),
               "check_physics_supported refuses a config_noahmp_iopt_* option with Noah (mesoscale_reference)");
        q = p;
        q.config_do_restart = false;
        q.noahmp.rsf = 1;
        expect(refuses_cp(q, "a config_noahmp_iopt_* value other than the Registry default with config_lsm_scheme = "
                             "'sf_noah'"),
               "check_physics_supported refuses a config_noahmp_iopt_* option with Noah (convection_permitting)");
        q = p;
        q.config_do_restart = false;
        q.config_ysu_pblmix = true;
        expect(refuses_cp(q, "config_ysu_pblmix = true with config_pbl_scheme = 'bl_mynn'"),
               "check_physics_supported refuses config_ysu_pblmix with convection_permitting");
        q = cpoff;
        q.config_ysu_pblmix = true;  // RGOFF's mesoscale_reference set with convection_permitting
        expect(refuses_cp(q, "config_ysu_pblmix = true with config_pbl_scheme = 'bl_mynn'"),
               "check_physics_supported refuses RGCPOFF's set with config_ysu_pblmix");
        q = rg;
        q.config_bucket_rainc = 2.0;
        expect(refuses_cp(q, "the physics cadences and bucket sizes"), "check_physics_supported refuses config_bucket_rainc alone");
        q = p;
        q.config_do_restart = false;
        q.config_bucket_radt = 5.0e6;
        q.config_bucket_rainc = q.config_bucket_rainnc = 2.0;
        expect(refuses_cp(q, "the physics cadences and bucket sizes"), "check_physics_supported refuses RGOV's bucket sizes alone");
        q = ov;
        q.config_bucket_radt = 1.0e9;
        expect(refuses_cp(q, "the physics cadences and bucket sizes"),
               "check_physics_supported refuses RGOV's cadences with the default radiation bucket");
        q = cpov;
        q.config_bucket_rainnc = 100.0;
        expect(refuses_cp(q, "the physics cadences and bucket sizes"),
               "check_physics_supported refuses RGCPOV's cadences with the default rainnc bucket");
        // config_physics_suite = 'none': MW's, JW's and SC's &physics values (the Registry defaults, but
        // config_o3climatology false)
        phys::PhysicsConfig none;
        none.config_physics_suite = "none";
        none.config_microp_scheme = none.config_convection_scheme = none.config_pbl_scheme = none.config_gwdo_scheme =
            none.config_radt_lw_scheme = none.config_radt_sw_scheme = none.config_radt_cld_scheme =
                none.config_sfclayer_scheme = none.config_lsm_scheme = "off";
        none.config_les_model = "none";
        none.config_o3climatology = false;
        none.config_radtlw_interval = none.config_radtsw_interval = "00:30:00";
        none.config_bucket_update = none.config_conv_interval = none.config_pbl_interval = "none";
        none.config_sounding_interval = "none";
        none.config_camrad_abs_update = "06:00:00";
        expect(accepts(none), "check_physics_supported accepts MW's physics options without a physics suite");
        q = none;
        q.config_microp_scheme = "mp_kessler";
        expect(accepts(q), "check_physics_supported accepts SC's physics options without a physics suite");
        const std::string wn = " other than MW's, JW's and SC's value with config_physics_suite = 'none'";
        q = none;
        q.config_o3climatology = true;
        bool ok_none = refuses_cp(q, "config_o3climatology = true" + wn);
        q = none;
        q.config_microp_re = true;
        ok_none = refuses_cp(q, "config_microp_re" + wn) && ok_none;
        q = none;
        q.config_radtlw_interval = "01:00:00";
        ok_none = refuses_cp(q, "config_radtlw_interval" + wn) && ok_none;
        q = none;
        q.config_bucket_rainc = 2.0;
        ok_none = refuses_cp(q, "config_bucket_rainc" + wn) && ok_none;
        q = none;
        q.config_greeness_update = "05:00:00";
        ok_none = refuses_cp(q, "config_greeness_update" + wn) && ok_none;
        q = none;
        q.config_radt_cld_overlap = "random";
        ok_none = refuses_cp(q, "config_radt_cld_overlap" + wn) && ok_none;
        q = none;
        q.config_ysu_pblmix = true;
        ok_none = refuses_cp(q, "config_ysu_pblmix" + wn) && ok_none;
        q = none;
        q.config_mynn_edmf = 0;
        ok_none = refuses_cp(q, "a config_mynn_* option" + wn) && ok_none;
        q = none;
        q.noahmp.soil = 2;
        ok_none = refuses_cp(q, "a config_noahmp_iopt_* option" + wn) && ok_none;
        expect(ok_none, "check_physics_supported refuses the physics options off MW's, JW's and SC's values without a "
                        "physics suite");
      }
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
      expect(refuses_cp(q, "config_microp_re = true with another single change"),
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
      expect(refuses_cp(q, "config_radt_lw_scheme = 'cam_lw' (convection_permitting: 'rrtmg_lw')"),
             "check_physics_supported refuses cam_lw without cam_sw with convection_permitting");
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
      q.config_bucket_radt = 5.0e6;
      q.config_bucket_rainc = q.config_bucket_rainnc = 2.0;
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
      // the single-option cases of mesoscale_reference: each RRTMG cloud overlap (RGOVL*), the latitude-varying
      // decorrelation length with the exponential overlaps, config_microphysics_top = 15000 (RGMPT),
      // config_n_microp = 3 (RGNMIC), config_greeness_update = '05:00:00' (RGGRN, also its restart); each alone
      phys::PhysicsConfig mr = oml;
      mr.config_oml1d = false;
      expect(accepts(mr), "check_physics_supported accepts mesoscale_reference with RG24's options");
      for (const char* o : {"none", "random", "maximum", "exponential", "exponential_random"}) {
        q = mr;
        q.config_radt_cld_overlap = o;
        expect(accepts(q), std::string("check_physics_supported accepts config_radt_cld_overlap = '") + o + "'");
      }
      for (const char* o : {"exponential", "exponential_random"}) {
        q = mr;
        q.config_radt_cld_overlap = o;
        q.config_radt_cld_dcorrlen = "latitude_varying";
        expect(accepts(q), std::string("check_physics_supported accepts 'latitude_varying' with '") + o + "'");
      }
      q = mr;
      q.config_radt_cld_overlap = "maximum_rand";
      expect(refuses_cp(q, "config_radt_cld_overlap = 'maximum_rand' has no verified port"),
             "check_physics_supported refuses an overlap that is not an MPAS value");
      q = mr;
      q.config_radt_cld_dcorrlen = "latitude_varying";
      expect(refuses_cp(q, "config_radt_cld_dcorrlen = 'latitude_varying' with config_radt_cld_overlap = 'maximum_random'"),
             "check_physics_supported refuses 'latitude_varying' with the maximum-random overlap");
      q = mr;
      q.config_radt_cld_overlap = "random";
      q.config_radt_cld_dcorrlen = "latitude_varying";
      expect(refuses_cp(q, "config_radt_cld_dcorrlen = 'latitude_varying' with config_radt_cld_overlap = 'random'"),
             "check_physics_supported refuses 'latitude_varying' with the random overlap");
      q = mr;
      q.config_radt_cld_overlap = "exponential";
      q.config_radt_cld_dcorrlen = "other";
      expect(refuses_cp(q, "config_radt_cld_dcorrlen = 'other'"), "check_physics_supported refuses another dcorrlen");
      q = mr;
      q.config_microphysics_top = 15000.;
      expect(accepts(q), "check_physics_supported accepts RGMPT's config_microphysics_top = 15000");
      q.config_microphysics_top = 20000.;
      expect(refuses_cp(q, "config_microphysics_top /= 45000 or 15000"),
             "check_physics_supported refuses another config_microphysics_top");
      q = mr;
      q.config_n_microp = 3;
      expect(accepts(q), "check_physics_supported accepts RGNMIC's config_n_microp = 3");
      q.config_n_microp = 2;
      expect(refuses_cp(q, "config_n_microp /= 1 or 3"), "check_physics_supported refuses another config_n_microp");
      q = mr;
      q.config_greeness_update = "05:00:00";
      expect(accepts(q), "check_physics_supported accepts RGGRN's config_greeness_update = '05:00:00'");
      q.config_do_restart = true;
      expect(accepts(q), "check_physics_supported accepts RGGRN's restart");
      q = mr;
      q.config_greeness_update = "none";
      expect(refuses_cp(q, "config_greeness_update = 'none'"), "check_physics_supported refuses greenness 'none'");
      q = mr;
      q.config_radt_cld_overlap = "random";
      q.config_do_restart = true;
      expect(refuses_cp(q, "config_do_restart = true with config_radt_cld_overlap = 'random'"),
             "check_physics_supported refuses a restart with another overlap");
      q = mr;
      q.config_radt_cld_overlap = "random";
      q.config_microphysics_top = 15000.;
      expect(refuses_cp(q, "two of the cloud overlap, config_microphysics_top"),
             "check_physics_supported refuses two single options together");
      q = mr;
      q.config_n_microp = 3;
      q.config_lsm_scheme = "sf_noahmp";
      expect(refuses_cp(q, "a single scheme change of mesoscale_reference with config_n_microp /= 1"),
             "check_physics_supported refuses a single option with a single scheme change");
      q = mr;
      q.config_microphysics_top = 15000.;
      q.config_oml1d = true;
      expect(refuses_cp(q, "config_oml1d = true with config_microphysics_top /= 45000"),
             "check_physics_supported refuses a single option with the ocean mixed layer");
      q = mr;
      q.config_greeness_update = "05:00:00";
      q.config_sst_update = q.config_sstdiurn_update = q.config_deepsoiltemp_update = true;
      expect(refuses_cp(q, "config_sst_update = true with config_greeness_update = '05:00:00'"),
             "check_physics_supported refuses a single option with an override set");
      q = mr;
      q.config_radt_cld_overlap = "maximum";
      q.config_microp_re = true;
      expect(refuses_cp(q, "config_microp_re = true with config_radt_cld_overlap = 'maximum'"),
             "check_physics_supported refuses a single option with config_microp_re");
      q = iau;
      q.config_radt_cld_overlap = "none";
      expect(refuses_cp(q, "config_IAU_option = 'on' with config_radt_cld_overlap = 'none'"),
             "check_physics_supported refuses a single option with the IAU");
      q = p;
      q.config_radt_cld_overlap = "exponential_random";
      expect(refuses_cp(q, "config_physics_suite = 'convection_permitting' with config_radt_cld_overlap"),
             "check_physics_supported refuses a single option with convection_permitting");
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
    // an LES model activates the les package's tke after the other scalars (Registry.xml:485-487, 1745-1747); the
    // dycore refuses the models and combinations it has not verified (unit_dycore)
    x = d;
    x.config_microp_scheme = "mp_kessler";
    x.config_les_model = "3d_smagorinsky";
    {
      const std::vector<std::string> want = {"qv", "qc", "qr", "tke"};
      expect(active_scalars(x) == want, "active_scalars of Kessler with 3d_smagorinsky are qv, qc, qr, tke");
      x.config_les_model = "prognostic_1.5_order";
      expect(active_scalars(x) == want, "active_scalars of Kessler with prognostic_1.5_order are qv, qc, qr, tke");
    }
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
