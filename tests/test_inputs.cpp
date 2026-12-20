// SPDX-License-Identifier: GPL-3.0-or-later
// unit_inputs (and unit_fp32_inputs, the same source against the FP32 library): input forms a valid MPAS run may have
// that CPPMPAS either reads as MPAS does (the exact value MPAS / gfortran 14.2.0 / ezxml gives) or refuses before the
// run:
//  * an output stream whose packages are all inactive but whose alarm MPAS's diagnostics still answer to (the
//    'diagnostics' and 'restart' streams, a diagnostic field such as mslp): refused; diag_ugwp's form accepted;
//    package names MPAS does not define are ignored as MPAS ignores them (pinned against the Registry);
//  * OZONE_*.TBL records (read_list_real_record): D / Q exponents, a sign for the exponent letter and repeat counts
//    read as gfortran reads them, the rest of the record ignored, blank records skipped; null values, slashes, text,
//    hexadecimal, Inf / NaN and \v / \f refused;
//  * NoahmpTable.TBL (noahmp_table_as_read): null values, repeated assignments, several assignments on a record and
//    real forms merged and written as gfortran's namelist read assigns them; MPAS's INTEGER variables in integer
//    form only (pinned against NoahmpReadTableMod.F90); NROOT as its truncation; read end to end from the stock
//    table (the MPAS source, argument 2), which itself is read as it is;
//  * an input that differs between the ranks (par::check_same_on_ranks), files and directories, with a two-rank
//    communicator that plays back the other rank's values;
//  * a character namelist value with trailing blanks: the same value without them (Fortran pads);
//  * filename templates as mpas_expand_string expands them, one-file stream names trimmed, absolute input paths and
//    <file> lists used as they are, absolute or empty output templates refused, stream attribute values decoded as
//    ezxml decodes them ('>' inside a quoted value included; references above 2^31 - 1 refused);
//  * an lbc_in record whose xtime goes on after the seconds: refused; blank or NUL padding accepted;
//  * time intervals as mpas_set_timeInterval reads them (each part a list-directed integer read; "10:00:" refused as
//    MPAS's read fails);
//  * the GOCART restart check at hgt(1) = 2500 m: the profile's nwfa(1) as the cold start rounds it.
//
// usage: test_inputs <scratch dir> [MPAS source tree]
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <regex>
#include <set>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core/namelist.hpp"
#include "core/par.hpp"
#include "core_atmosphere/atm_boundaries.hpp"
#include "io/mpas_streams.hpp"
#include "physics/fortran_list_read.hpp"
#include "physics/mpas_atmphys_driver_lsm_noahmp.hpp"
#include "physics/mpas_atmphys_microphysics.hpp"
#include "physics/mpas_atmphys_radiation.hpp"
#include "physics/noahmp/noahmp_tables.hpp"

using namespace cppmpas;

static int fails = 0;
static void expect(bool ok, const std::string& what) {
  if (!ok) {
    std::printf("FAIL %s\n", what.c_str());
    ++fails;
  }
}
template <class F> static bool throws_with(F f, const std::string& text) {
  try {
    f();
  } catch (const Error& e) {
    if (std::string(e.what()).find(text) != std::string::npos) return true;
    std::printf("  unexpected error: %s\n", e.what());
    return false;
  }
  return false;
}
template <class F> static bool runs(F f) {
  try {
    f();
  } catch (const Error& e) {
    std::printf("  error: %s\n", e.what());
    return false;
  }
  return true;
}

static std::string dir;
// the value strtod (strtof in the FP32 build) gives in the C locale: gfortran's for the 'e' spelling
static real ref(const std::string& t) {
  real x = 0;
  phys::c_strtoreal_whole(t, x);
  return x;
}
static std::string slurp(const std::string& p) {
  std::ifstream f(p);
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}
static std::string write(const std::string& name, const std::string& text) {
  const std::string p = dir + "/" + name;
  std::ofstream(p) << text;
  return p;
}
static std::string streams(const std::string& name, const std::string& body) {
  return write(name, "<streams>\n" + body + "</streams>\n");
}

// two ranks: the other rank's values of check_same_on_ranks, recorded from one call and played back in the next
struct PlaybackComm : par::Comm {
  bool recording = true;
  std::vector<int> other;
  std::size_t at = 0;
  int size() const override { return 2; }
  int min_int(int v) override {
    if (recording) {
      other.push_back(v);
      return v;
    }
    return std::min(v, other.at(at));
  }
  int max_int(int v) override {
    if (recording) return v;
    return std::max(v, other.at(at++));
  }
};

int main(int argc, char** argv) {
  if (argc < 2) {
    std::printf("usage: test_inputs <scratch dir> [MPAS source tree]\n");
    return 2;
  }
#if defined(CPPMPAS_SINGLE_PRECISION)
  dir = std::string(argv[1]) + "/unit_fp32_inputs";
#else
  dir = std::string(argv[1]) + "/unit_inputs";
#endif
  const std::string mpas = argc > 2 ? argv[2] : "";
  if (!mpas.empty() && !std::filesystem::is_directory(mpas)) {
    std::printf("FAIL the MPAS source tree %s is not there\n", mpas.c_str());
    return 1;
  }
  (void)std::system(("mkdir -p '" + dir + "'").c_str());

  {  // inactive-package output streams that MPAS's diagnostics still answer to
    ActivePackages pk;  // no package active
    const std::string out = "<stream name=\"output\" type=\"output\" filename_template=\"history.$Y-$M-$D_$h.$m.$s.nc\" "
                            "output_interval=\"6:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    const std::string dia = "<stream name=\"diagnostics\" type=\"output\" filename_template=\"diag.$Y.nc\" "
                            "packages=\"mp_thompson_in\" output_interval=\"3:00:00\" >\n<var name=\"u10\"/>\n</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g1a.xml", out + dia)), pk, {"qv"}, false); },
                       "the 'diagnostics' stream with its packages 'mp_thompson_in' all inactive"),
           "an inactive 'diagnostics' stream is refused");
    const std::string ext = "<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y.nc\" "
                            "packages=\"ugwp_diags_stream\" output_interval=\"6:00:00\" >\n<var name=\"mslp\"/>\n"
                            "</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g1b.xml", out + ext)), pk, {"qv"}, false); },
                       "lists the diagnostic field 'mslp'"),
           "an inactive stream listing mslp is refused");
    const std::string ugwp = "<stream name=\"diag_ugwp\" type=\"output\" filename_template=\"diag_ugwp.$Y.nc\" "
                             "packages=\"ugwp_diags_stream\" output_interval=\"6:00:00\" >\n<var name=\"dusfc_ls\"/>\n"
                             "</stream>\n";
    expect(runs([&] { make_stream_manager(read_streams_file(streams("g1c.xml", out + ugwp)), pk, {"qv"}, false); }),
           "an inactive diag_ugwp stream (no diagnostic field) is accepted");
    const std::string none = "<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y.nc\" "
                             "packages=\"ugwp_diags_stream\" output_interval=\"none\" >\n<var name=\"mslp\"/>\n"
                             "</stream>\n";
    expect(runs([&] { make_stream_manager(read_streams_file(streams("g1d.xml", out + none)), pk, {"qv"}, false); }),
           "an inactive stream listing mslp without an output alarm is accepted");
    const std::string rst = "<stream name=\"restart\" type=\"output\" filename_template=\"restart.$Y.nc\" "
                            "packages=\"iau\" output_interval=\"6:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g1e.xml", out + rst)), pk, {"qv"}, false); },
                       "the 'restart' stream with its packages 'iau' all inactive"),
           "an inactive 'restart' stream is refused");
    // package names MPAS does not define: left out of the stream's packages (xml_stream_parser.c:1697-1716), and a
    // stream without a recognised package is active (stream_active_pkg_check)
    const std::string unk = "<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y.nc\" "
                            "packages=\"no_such_package\" output_interval=\"6:00:00\" >\n<var name=\"mslp\"/>\n"
                            "</stream>\n";
    StreamManager sm;
    expect(runs([&] { sm = make_stream_manager(read_streams_file(streams("g1f.xml", out + unk)), pk, {"qv"}, false); }) &&
               sm.find("extra") && sm.find("extra")->active,
           "a stream whose only package MPAS does not define is active");
    const std::string mix = "<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y.nc\" "
                            "packages=\"no_such_package;mp_thompson_in\" output_interval=\"6:00:00\" >\n"
                            "<var name=\"mslp\"/>\n</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g1g.xml", out + mix)), pk, {"qv"}, false); },
                       "lists the diagnostic field 'mslp'"),
           "a stream with an undefined and an inactive package is inactive");
    // a package name with trailing blanks (a line break in the attribute) is that package (Fortran trim); with leading
    // blanks it is no package MPAS defines
    const std::string trail = "<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y.nc\" "
                              "packages=\"ugwp_diags_stream\n\" output_interval=\"6:00:00\" >\n<var name=\"mslp\"/>\n"
                              "</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g1h.xml", out + trail)), pk, {"qv"}, false); },
                       "lists the diagnostic field 'mslp'"),
           "a package name with a trailing line break is that (inactive) package");
    const std::string lead = "<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y.nc\" "
                             "packages=\" ugwp_diags_stream\" output_interval=\"6:00:00\" >\n<var name=\"mslp\"/>\n"
                             "</stream>\n";
    expect(runs([&] { sm = make_stream_manager(read_streams_file(streams("g1i.xml", out + lead)), pk, {"qv"}, false); }) &&
               sm.find("extra") && sm.find("extra")->active,
           "a package name with a leading blank is no package (the stream active)");
    if (!mpas.empty()) {  // the package list against the Registry files
      std::set<std::string> reg;
      const std::regex re("<package\\s+name=\"([^\"]+)\"");
      for (const char* f : {"Registry.xml", "diagnostics/Registry_diagnostics.xml", "physics/Registry_noahmp.xml"}) {
        const std::string t = slurp(mpas + "/src/core_atmosphere/" + f);
        for (std::sregex_iterator it(t.begin(), t.end(), re), e; it != e; ++it) reg.insert((*it)[1]);
      }
      const auto mine = atmosphere_packages();
      expect(reg.size() == 19 && std::set<std::string>(mine.begin(), mine.end()) == reg,
             "the package list is the Registry's (" + std::to_string(reg.size()) + " there)");
    }
  }

  {  // OZONE_*.TBL records: gfortran's value (strtod / strtof of the constant with 'e' as its exponent letter: the bits
     // gfortran 14.2.0 reads, 3EB0C6F7A0B5ED8D / 358637BD for 1.0D-6), the first copy of a repeat count, the rest of
     // the record unread; null values, slashes, text, hexadecimal, Inf / NaN and \v / \f refused
    auto rd = [](const std::string& text) {
      std::istringstream f(text);
      return phys::read_list_real_record(f, "OZONE_DAT.TBL");
    };
    const real v6 = ref("1.0e-6"), v7 = ref("2.5E-07");
    real x = 0;
    expect(runs([&] { x = rd("1.0D-6\n"); }) && x == v6, "OZONE: 1.0D-6 read as 1.0e-6");
    expect(runs([&] { x = rd("1.0d-6\n"); }) && x == v6, "OZONE: 1.0d-6 read as 1.0e-6");
    expect(runs([&] { x = rd("1.0Q-6\n"); }) && x == v6, "OZONE: 1.0Q-6 read as 1.0e-6");
    expect(runs([&] { x = rd("1.0-6\n"); }) && x == v6, "OZONE: 1.0-6 (a sign for the letter) read as 1.0e-6");
    expect(runs([&] { x = rd("3*1.0E-6 9.\n"); }) && x == v6, "OZONE: 3*1.0E-6 read as 1.0e-6");
    expect(runs([&] { x = rd("\n   \n  2.5E-07  9.0\n"); }) && x == v7,
           "OZONE: blank records skipped, the rest of the record ignored");
    expect(runs([&] { x = rd("3.0,4.0\n"); }) && x == real(3.0), "OZONE: a comma after the value");
    for (const char* bad : {"abc\n", ", 1.0\n", "2* 1.0\n", "/\n", "0x1p3\n", "NaN(123)\n", "-Infinity\n", "1.0e500\n",
                            "\v1.0\n", "\f1.0\n", "1.0\f\n"})
      expect(throws_with([&] { rd(bad); }, "does not start with a finite real value"),
             std::string("OZONE: refused: ") + bad);
  }

  {  // NoahmpTable.TBL as gfortran's namelist read assigns it (checked against gfortran 14.2.0: a null value keeps the
     // element and moves to the next, a later assignment overrides the elements it gives, r* are r null values)
    auto tbl = [&](const std::string& name, const std::string& rec) {
      return write(name, "&noahmp_usgs_veg_categories\n VEG_DATASET_DESCRIPTION = \"USGS\"   ! comment\n NVEG = 27\n/\n"
                         "&noahmp_global_parameters\n" + rec + "\n/\n");
    };
    auto as_read = [&](const std::string& name, const std::string& rec) {
      return phys::noahmp_table_as_read(tbl(name, rec));
    };
    auto has = [](const std::string& got, const std::string& line) { return got.find(line) != std::string::npos; };
    std::string got;
    expect(runs([&] { got = as_read("nm1.TBL", " CSOIL_DATA = 2.00D+6 ! c"); }) && has(got, " CSOIL_DATA = 2.00e+6\n"),
           "Noah-MP: 2.00D+6 written as 2.00e+6 (got: " + got + ")");
    expect(runs([&] { got = as_read("nm2.TBL", " SLOPE_DATA = 2*0.1, 0.6"); }) && has(got, " SLOPE_DATA = 0.1, 0.1, 0.6\n"),
           "Noah-MP: 2*0.1 written as two copies (got: " + got + ")");
    expect(runs([&] { got = as_read("nm3.TBL", " SLOPE_DATA = 0.1, 0.2, 0.3\n SLOPE_DATA = 0.9, , 0.5"); }) &&
               has(got, " SLOPE_DATA = 0.9, 0.2, 0.5\n"),
           "Noah-MP: a later assignment with a null value merged (got: " + got + ")");
    expect(runs([&] { got = as_read("nm4.TBL", " SLOPE_DATA = 0.1, 0.2, 0.3\n SLOPE_DATA = 0.9,\n , 0.5"); }) &&
               has(got, " SLOPE_DATA = 0.9, 0.2, 0.5\n"),
           "Noah-MP: a null value across records merged (got: " + got + ")");
    expect(runs([&] { got = as_read("nm5.TBL", " CSOIL_DATA = 1.0E+6\n CSOIL_DATA = 2.00D+6"); }) &&
               has(got, " CSOIL_DATA = 2.00e+6\n") && !has(got, "1.0E+6"),
           "Noah-MP: a repeated assignment takes the last value (got: " + got + ")");
    expect(runs([&] { got = as_read("nm6.TBL", " ZBOT_DATA = -8.0, CSOIL_DATA = 2.E6"); }) &&
               has(got, " ZBOT_DATA = -8.0\n") && has(got, " CSOIL_DATA = 2.E6\n"),
           "Noah-MP: two assignments on one record written apart (got: " + got + ")");
    expect(runs([&] { got = as_read("nm7.TBL", " NROOT = 0.4D+1, 40-1, 3.9, 2*1"); }) && has(got, " NROOT = 4, 4, 3, 1, 1\n"),
           "Noah-MP: NROOT (REAL in MPAS, used truncated) written as its truncation (got: " + got + ")");
    expect(throws_with([&] { as_read("nm8.TBL", " SLOPE_DATA = 0.1, , 0.6"); }, "a null value of SLOPE_DATA (element 2)"),
           "Noah-MP: a null value no assignment sets refused");
    expect(throws_with([&] { as_read("nm9.TBL", " SLOPE_DATA = 2*, 0.6"); }, "a null value of SLOPE_DATA (element 1)"),
           "Noah-MP: a null repeat no assignment sets refused");
    expect(throws_with([&] { as_read("nm10.TBL", " MAXSMC(1) = 0.32"); }, "the name 'MAXSMC(1)'"),
           "Noah-MP: subscripted name refused");
    expect(throws_with([&] { as_read("nm11.TBL", " SLCATS = 19.0"); }, "of the INTEGER SLCATS"),
           "Noah-MP: a real form of an INTEGER refused (gfortran stops)");
    expect(throws_with([&] { as_read("nm12.TBL", " SLOPE_DATA = 0.1, NaN"); }, "the value 'NaN'"),
           "Noah-MP: NaN refused");
    expect(throws_with([&] { as_read("nm13.TBL", " CSOIL_DATA = \v2.0E6"); }, "a vertical tab or form feed"),
           "Noah-MP: a vertical tab refused");
    // the forms the shared reader (noahmp_tables.cpp, a line-wise find('=')) takes otherwise than gfortran 14.2.0
    // (INT121 review: probe p1.f90 g1, g2, cat1, cat2, A""B, a quoted REAL, a second group, an INTEGER overflow)
    expect(runs([&] { got = as_read("nm15.TBL", " SLOPE_DATA = 0.1,\n 0.2, CSOIL_DATA = 2.0E6"); }) &&
               has(got, " SLOPE_DATA = 0.1, 0.2\n") && has(got, " CSOIL_DATA = 2.0E6\n"),
           "Noah-MP: a name after values on a continuation record written apart (got: " + got + ")");
    expect(runs([&] { got = as_read("nm16.TBL", " CSOIL_DATA\n = 2.0E6"); }) && has(got, " CSOIL_DATA = 2.0E6\n"),
           "Noah-MP: a name with its '=' on the next record written on one (got: " + got + ")");
    auto soil = [&](const std::string& name, const std::string& rec) {
      return phys::noahmp_table_as_read(write(name, "&noahmp_stas_soil_categories\n" + rec + "\n/\n"));
    };
    expect(runs([&] { got = soil("nm17.TBL", " SLTYPE = 1*\"STAS\"\n SLCATS = 19"); }) &&
               has(got, " SLTYPE = \"STAS\"\n") && !has(got, "1*"),
           "Noah-MP: r* before a quoted value written as its copies (got: " + got + ")");
    expect(runs([&] { got = soil("nm18.TBL", " SLTYPE =\n \"A=B\"\n SLCATS = 19"); }) && has(got, " SLTYPE = \"A=B\"\n"),
           "Noah-MP: a quoted value with an '=' on its own record written after its name (got: " + got + ")");
    expect(throws_with([&] { soil("nm19.TBL", " SLTYPE = \"ST\"\"AS\""); }, "a doubled quote in a quoted value"),
           "Noah-MP: a doubled quote refused");
    expect(throws_with([&] { as_read("nm20.TBL", " CSOIL_DATA = \"2.0E6\""); }, "the quoted value \"2.0E6\" of CSOIL_DATA"),
           "Noah-MP: a quoted REAL refused (gfortran stops)");
    expect(throws_with([&] { as_read("nm21.TBL", " CSOIL_DATA = 2.0E6\n/\n&noahmp_global_parameters\n CSOIL_DATA = 3.0E6"); },
                       "a second group &noahmp_global_parameters"),
           "Noah-MP: a second group of one name refused (MPAS reads the first)");
    expect(throws_with([&] { soil("nm22.TBL", " SLCATS = 2147483648"); }, "(outside a default INTEGER)"),
           "Noah-MP: an INTEGER above HUGE refused (gfortran stops)");
    expect(throws_with([&] { soil("nm23.TBL", " SLCATS = 4294967315"); }, "(outside a default INTEGER)"),
           "Noah-MP: an INTEGER that would wrap refused");
    expect(runs([&] { got = soil("nm24.TBL", " SLCATS = -2147483648"); }) && has(got, " SLCATS = -2147483648\n"),
           "Noah-MP: the default INTEGER's least value kept (got: " + got + ")");
    expect(runs([&] { got = soil("nm25.TBL", " SLCATS = 0002147483647"); }) && has(got, "2147483647"),
           "Noah-MP: leading zeros before HUGE kept (got: " + got + ")");
    const std::string plain = tbl("nm14.TBL", " CSOIL_DATA = 2.00E+6\n Z0SNO = 0.002,\n RSURF_EXP = 5.0");
    expect(phys::noahmp_table_as_read(plain) == slurp(plain), "Noah-MP: the reader's own forms stay as they are");
    if (!mpas.empty()) {
      // the INTEGER namelist variables against NoahmpReadTableMod.F90's declarations
      const std::string mod =
          slurp(mpas + "/src/core_atmosphere/physics/physics_noahmp/drivers/mpas/NoahmpReadTableMod.F90");
      std::set<std::string> decl;
      std::istringstream ml(mod);
      std::string l;
      const std::regex re(R"(^\s*integer\s*(,\s*dimension\([^)]*\))?\s*::\s*(.*)$)", std::regex::icase);
      std::smatch m;
      while (std::getline(ml, l))
        if (std::regex_match(l, m, re)) {
          std::string names = m[2];
          names = names.substr(0, names.find('!'));
          std::stringstream ns(names);
          std::string nm;
          while (std::getline(ns, nm, ',')) {
            nm.erase(std::remove(nm.begin(), nm.end(), ' '), nm.end());
            for (auto& ch : nm) ch = char(std::toupper(static_cast<unsigned char>(ch)));
            if (!nm.empty() && nm != "IERR" && nm != "IK" && nm != "IM") decl.insert(nm);
          }
        }
      const auto mine = phys::noahmp_integer_keys();
      expect(std::set<std::string>(mine.begin(), mine.end()) == decl,
             "Noah-MP: the INTEGER keys are NoahmpReadTableMod.F90's (" + std::to_string(decl.size()) + " there)");
      // the stock table read as it is, and end to end through the shared reader with the forms above
      const std::string stock_path = mpas + "/src/core_atmosphere/physics/physics_noahmp/parameters/NoahmpTable.TBL";
      const std::string stock = slurp(stock_path);
      expect(runs([&] { got = phys::noahmp_table_as_read(stock_path); }) && got == stock,
             "Noah-MP: the stock NoahmpTable.TBL is read as it is");
      std::string edited;
      std::istringstream lines(stock);
      bool nroot_done = false;
      while (std::getline(lines, l)) {
        if (!nroot_done && l.rfind(" NROOT    =     1,", 0) == 0) {
          l.replace(0, std::string(" NROOT    =     1,").size(), " NROOT    =     0.1D+1,");
          nroot_done = true;
        }
        if (l.rfind(" CSOIL_DATA", 0) == 0) l = " CSOIL_DATA   = 1.0E+6   ! c\n CSOIL_DATA = 2.00D+6";
        edited += l + "\n";
        if (l.rfind(" SLOPE_DATA", 0) == 0) edited += " SLOPE_DATA = 0.2, , 0.4\n";
      }
      expect(nroot_done, "Noah-MP: the stock table's first NROOT record found");
      const std::string ed = write("NoahmpTable_edited.TBL", edited);
      const std::string rdir = dir + "/noahmp_read";
      std::filesystem::create_directories(rdir);
      std::ofstream(rdir + "/NoahmpTable.TBL") << phys::noahmp_table_as_read(ed);
      auto t = std::make_unique<phys::noahmp::NoahmpTables>();
      auto s0 = std::make_unique<phys::noahmp::NoahmpTables>();
      const bool ok = phys::noahmp::read_noahmp_tables(rdir, "USGS", *t) &&
                      phys::noahmp::read_noahmp_tables(stock_path, "USGS", *s0);
      expect(ok && t->csoil == ref("2.00e+6"), "Noah-MP: CSOIL_DATA = 1.0E+6 then 2.00D+6 read as 2.0e6");
      expect(ok && t->slope[1] == ref("0.2") && t->slope[2] == s0->slope[2] && t->slope[3] == ref("0.4") &&
                 t->slope[4] == s0->slope[4],
             "Noah-MP: SLOPE_DATA = 0.2, , 0.4 after the stock record read as 0.2, stock, 0.4, stock ...");
      expect(ok && t->nroot[1] == real(1) && t->nroot[2] == s0->nroot[2], "Noah-MP: NROOT 0.1D+1 read as 1");
    }
  }

  {  // an input that differs between the ranks
    const std::string a = write("rank_a.txt", "  40.0  -105.0  BOULDER\n");
    const std::string b = write("rank_b.txt", "  41.0  -105.0  BOULDER\n");
    auto two = [&](const std::string& mine, const std::string& others) {
      auto c = std::make_unique<PlaybackComm>();
      PlaybackComm* pc = c.get();
      par::set_comm(std::move(c));
      par::check_same_on_ranks(others, "x");  // the other rank's values
      pc->recording = false;
      try {
        par::check_same_on_ranks(mine, "the sounding file");
      } catch (...) {
        par::set_comm(std::make_unique<par::Comm>());
        throw;
      }
      par::set_comm(std::make_unique<par::Comm>());
    };
    expect(throws_with([&] { two(a, b); }, "the sounding file is missing on some ranks or differs between them"),
           "ranks: different files refused");
    expect(throws_with([&] { two(a, dir + "/no_such_file"); }, "is missing on some ranks"),
           "ranks: a file missing on one rank refused");
    expect(runs([&] { two(a, a); }), "ranks: the same file accepted");
    expect(runs([&] { two(dir + "/no_such_file", dir + "/no_such_file"); }), "ranks: missing everywhere accepted");
    namespace fs = std::filesystem;
    for (const char* d : {"rd1", "rd2", "rd3", "rd_empty"}) fs::create_directories(dir + "/" + d);
    write("rd1/T.TBL", "1 2 3\n");
    write("rd2/T.TBL", "1 2 3\n");
    write("rd3/T.TBL", "1 2 4\n");
    write("rd_empty_file", "");
    expect(runs([&] { two(dir + "/rd1", dir + "/rd2"); }), "ranks: directories with the same files accepted");
    expect(throws_with([&] { two(dir + "/rd1", dir + "/rd3"); }, "differs between them"),
           "ranks: directories whose files differ refused");
    expect(throws_with([&] { two(dir + "/rd_empty", dir + "/rd_empty_file"); }, "differs between them"),
           "ranks: an empty directory and an empty file told apart");
    expect(throws_with([&] { two(dir + "/rd_empty", dir + "/no_such_file"); }, "differs between them"),
           "ranks: an empty directory and a missing path told apart");
    // without each file's length the names and contents of {a: "x", b: "y"} and {a: "xb\0Fy"} hash alike
    fs::create_directories(dir + "/rd4");
    fs::create_directories(dir + "/rd5");
    write("rd4/a", "x");
    write("rd4/b", "y");
    std::ofstream(dir + "/rd5/a", std::ios::binary) << std::string("xb\0Fy", 5);
    expect(throws_with([&] { two(dir + "/rd4", dir + "/rd5"); }, "differs between them"),
           "ranks: file boundaries inside a directory told apart");
  }

  {  // a character namelist value with trailing blanks
    const std::string p =
        write("nml_blank", "&decomposition\n config_block_decomp_file_prefix = 'x1.10242.graph.info.part. '\n/\n");
    std::string v;
    const bool ok = runs([&] { v = effective_namelist(p).at("config_block_decomp_file_prefix"); });
    expect(ok && v == "x1.10242.graph.info.part.",
           "namelist: trailing blanks of a character value dropped (got '" + v + "')");
  }

  {  // filename templates, input paths and stream attributes
    const std::string t = "2026-10-12_06:00:00";
    expect(expand_filename("inc $Y.nc", t) == "inc2026.nc", "expand: a blank before $Y dropped");
    expect(expand_filename("a b.$h.nc", t) == "a b.06.nc", "expand: a blank between literals kept");
    expect(expand_filename("x.nc$", t) == "x.nc", "expand: a '$' at the end expands to nothing");
    expect(expand_filename("x.$Y.nc  ", t) == "x.2026.nc", "expand: trailing blanks dropped");
    expect(stream_file_path("/run", "/abs/inc.nc") == "/abs/inc.nc", "an absolute input path used as it is");
    expect(stream_file_path("/run", "inc.nc") == "/run/inc.nc", "a relative input path under the run directory");
    ActivePackages pk;
    const std::string abs_out = "<stream name=\"output\" type=\"output\" filename_template=\"/tmp/history.$Y.nc\" "
                                "output_interval=\"6:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g5a.xml", abs_out)), pk, {"qv"}, false); },
                       "with the absolute filename_template"),
           "an absolute output template refused");
    // attribute values as ezxml decodes them
    expect(ezxml_decode_attribute("a&amp;b.$Y.nc") == "a&b.$Y.nc", "ezxml: &amp; decoded");
    expect(ezxml_decode_attribute("&lt;&gt;&quot;&apos;") == "<>\"'", "ezxml: the other default entities decoded");
    expect(ezxml_decode_attribute("&#65;&#x42;") == "AB", "ezxml: character references decoded");
    expect(ezxml_decode_attribute("&#233;") == "\xC3\xA9", "ezxml: a character reference above 0x7F as UTF-8");
    expect(ezxml_decode_attribute("a\tb\r\nc\rd") == "a b c d", "ezxml: tab, CR LF and CR become blanks");
    expect(ezxml_decode_attribute("&foo;&#0;&amp") == "&foo;&#0;&amp", "ezxml: unknown references stay");
    expect(ezxml_decode_attribute("&amp;lt;") == "&lt;", "ezxml: a replacement is not decoded twice");
    expect(throws_with([&] { ezxml_decode_attribute("&#2147483648;"); }, "is above 2^31 - 1"),
           "ezxml: a reference above 2^31 - 1 refused");
    expect(ezxml_decode_attribute("&#-1;") == "\xFF", "ezxml: a negative reference as its byte (ezxml.c:187)");
    const std::string gt = "<stream name=\"output\" type=\"output\" filename_template=\"a>b.$Y.nc\" "
                           "output_interval=\"6:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    std::vector<StreamSpec> sg;
    expect(runs([&] { sg = read_streams_file(streams("g5c.xml", gt)); }) && !sg.empty() &&
               sg[0].filename_template == "a>b.$Y.nc",
           "a '>' inside a quoted attribute value");
    const std::string empty_out = "<stream name=\"output\" type=\"output\" filename_template=\" $\" "
                                  "output_interval=\"6:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("g5d.xml", empty_out)), pk, {"qv"}, false); },
                       "names no file"),
           "an output template that expands to no name refused");
    expect(untimed_file_name("sfc_update.nc  ") == "sfc_update.nc", "a one-file stream's name trimmed");
    expect(throws_with([&] { untimed_file_name("sfc.$Y.nc"); }, "a $-token where one file is read"),
           "a one-file stream's $-token refused");
    std::filesystem::create_directories(dir + "/lists");
    std::filesystem::create_directories(dir + "/sub");
    write("lists/abs_list.txt", "u\n");
    const std::string fl = "<stream name=\"output\" type=\"output\" filename_template=\"h.$Y.nc\" "
                           "output_interval=\"6:00:00\" >\n<file name=\"" +
                           std::filesystem::absolute(dir + "/lists/abs_list.txt").string() + "\"/>\n</stream>\n";
    std::vector<StreamSpec> sf;
    expect(runs([&] { sf = read_streams_file(write("sub/g5e.xml", "<streams>\n" + fl + "</streams>\n")); }) &&
               !sf.empty() && sf[0].fields == std::vector<std::string>{"u"},
           "an absolute <file> list read as it is");
    const std::string amp = "<stream name=\"output\" type=\"output\" filename_template=\"a&amp;b.$Y.nc\" "
                            "output_interval=\"6:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    std::vector<StreamSpec> sp;
    expect(runs([&] { sp = read_streams_file(streams("g5b.xml", amp)); }) && !sp.empty() &&
               sp[0].filename_template == "a&b.$Y.nc",
           "a streams file's &amp; read as '&'");
  }

  {  // an lbc_in record's xtime
    const std::string s = "2026-10-12_06:00:00";
    expect(throws_with([&] { check_lbc_record_time(s + ".5" + std::string(43, ' '), s, "lbc.nc"); },
                       "goes on after the seconds"),
           "lbc: a fraction of a second refused");
    expect(runs([&] { check_lbc_record_time(s + std::string(45, ' '), s, "lbc.nc"); }), "lbc: blank padding accepted");
    expect(runs([&] { check_lbc_record_time(s + std::string(45, '\0'), s, "lbc.nc"); }), "lbc: NUL padding accepted");
    expect(throws_with([&] { check_lbc_record_time("2026-10-12_12:00:00", s, "lbc.nc"); }, "the lbc_in stream reads"),
           "lbc: another time refused");
  }

  {  // time intervals
    expect(throws_with([&] { interval_seconds("10:00:"); }, "is not of the form"), "interval: '10:00:' refused");
    expect(throws_with([&] { interval_seconds("1_"); }, "is not of the form"), "interval: '1_' refused");
    long long v = 0;
    expect(runs([&] { v = interval_seconds("10:00"); }) && v == 600, "interval: '10:00' is 600 s");
    expect(runs([&] { v = interval_seconds("1_00:00:01"); }) && v == 86401, "interval: '1_00:00:01' is 86401 s");
    // each part a list-directed integer read (mpas_timekeeping.F:1531-1559), the string trimmed first
    expect(runs([&] { v = interval_seconds(" 6: 00 :00 "); }) && v == 21600, "interval: ' 6: 00 :00 ' is 21600 s");
    expect(runs([&] { v = interval_seconds("6:0 9:00"); }) && v == 21600, "interval: '6:0 9:00' reads 0 minutes");
    expect(runs([&] { v = interval_seconds("+5"); }) && v == 5, "interval: '+5' is 5 s");
    expect(throws_with([&] { interval_seconds("10:00: "); }, "is not of the form"), "interval: '10:00: ' refused");
    expect(throws_with([&] { interval_seconds("6: :00"); }, "is not of the form"), "interval: a blank part refused");
    expect(throws_with([&] { interval_seconds("6:,5:00"); }, "is not of the form"), "interval: a null value refused");
    // MPAS splits the date part at '-' (months and days, or years, months and days) and errs on two '_'
    // (mpas_timekeeping.F:1505-1570): refused, not read as days
    expect(throws_with([&] { interval_seconds("1 -2_00:00:00"); }, "a date part with '-'"),
           "interval: '1 -2_00:00:00' (1 month 2 days in MPAS) refused");
    expect(throws_with([&] { interval_seconds("1_2 _00:00:00"); }, "more than one '_'"),
           "interval: '1_2 _00:00:00' (an error in MPAS) refused");
    expect(throws_with([&] { interval_seconds("1_00:00:00 _x"); }, "more than one '_'"),
           "interval: '1_00:00:00 _x' (an error in MPAS) refused");
    expect(throws_with([&] { interval_seconds("99999999999999999999"); }, "a part above 999999999"),
           "interval: a part beyond a default INTEGER refused");
    expect(runs([&] { v = interval_seconds("000000000000086400"); }) && v == 86400,
           "interval: leading zeros of a part are no digits of its value");
  }

  {  // the GOCART restart check at hgt(1) = 2500 m: zgrid(1) + zgrid(2) = 4999.999755859375 is 5000 in float (h_01 =
     // 0.01 in MPAS single) and below 5000 in double; the check's profile nwfa(1) is the cold start's in either build
    FArray<real> zgrid({4, 1}), zz({3, 1}), area({1}), rho({3, 1}), sc({2, 3, 1}), nw2({1}), ni2({1});
    zgrid(1, 1) = real(2474.999755859375);
    zgrid(2, 1) = real(2525.0);
    zgrid(3, 1) = real(2580.0);
    zgrid(4, 1) = real(2700.0);
    for (int k = 1; k <= 3; ++k) {
      zz(k, 1) = real(1.0);
      rho(k, 1) = real(1.1);
    }
    area(1) = real(1.0e10);
    std::vector<std::string> log;
    phys::init_thompson_aerosols_forMPAS(1, 3, zgrid.cview(), zz.cview(), area.cview(), rho.cview(), sc.view(), 1, 2,
                                         nw2.view(), ni2.view(), log);
    double rmin = 0, rmax = 0;
    phys::aerosol_emission_profile_ratio(1, zgrid.cview(), zz.cview(), area.cview(), rho.cview(), nw2.cview(), rmin, rmax);
    expect(std::fabs(rmin - 1.0) < 1e-5 && std::fabs(rmax - 1.0) < 1e-5,
           "GOCART restart check: the profile's own checkpoint at hgt(1) = 2500 m gives 1 (got " + std::to_string(rmin) +
               ")");
    nw2(1) = std::nan("");
    phys::aerosol_emission_profile_ratio(1, zgrid.cview(), zz.cview(), area.cview(), rho.cview(), nw2.cview(), rmin, rmax);
    expect(!(rmin >= 0.5 && rmax <= 2.), "GOCART restart check: a NaN nwfa2d is outside the bounds");
  }

  if (fails == 0) std::printf("OK inputs\n");
  return fails == 0 ? 0 : 1;
}
