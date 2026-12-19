// SPDX-License-Identifier: GPL-3.0-or-later
// unit_inputs: input forms a valid MPAS run may have that CPPMPAS either reads as MPAS does or refuses before the run:
//  * an output stream whose packages are all inactive but whose alarm MPAS's diagnostics still answer to (the
//    'diagnostics' and 'restart' streams, a diagnostic field such as mslp): refused; diag_ugwp's form accepted;
//  * OZONE_*.TBL records (read_list_real_record): D / Q exponents, a sign for the exponent letter and repeat counts
//    read as gfortran reads them (the exact value), the rest of the record ignored, blank records skipped; null
//    values, slashes, text and hexadecimal refused;
//  * NoahmpTable.TBL records (noahmp_table_as_read): D exponents and repeat counts rewritten for the shared reader
//    and read end to end to gfortran's values from the stock table (argument 2, when given), which itself is read as
//    it is; two assignments on a record, a subscripted name and a null repeat refused;
//  * an input that differs between the ranks (par::check_same_on_ranks), with a two-rank communicator that plays
//    back the other rank's values: refused when the files differ, accepted when they are the same;
//  * a character namelist value with trailing blanks: the same value without them (Fortran pads);
//  * filename templates as mpas_expand_string expands them (a blank before a $-token dropped, a '$' at the end
//    expanding to nothing), absolute input paths used as they are, absolute output templates refused, and stream
//    attribute values decoded as ezxml decodes them (references, line ends, blanks);
//  * an lbc_in record whose xtime goes on after the seconds: refused; blank or NUL padding accepted;
//  * time intervals with an empty last part ("10:00:"): refused as MPAS's read of it fails.
//
// usage: test_inputs <scratch dir> [NoahmpTable.TBL]
#include <algorithm>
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
#include "physics/mpas_atmphys_driver_lsm_noahmp.hpp"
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
    std::printf("usage: test_inputs <scratch dir> [NoahmpTable.TBL]\n");
    return 2;
  }
  dir = std::string(argv[1]) + "/unit_inputs";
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
  }

  {  // OZONE_*.TBL records: gfortran's value (strtod of the constant with 'e' as its exponent letter), the first copy
     // of a repeat count, the rest of the record unread; null values, slashes, text and hexadecimal refused
    auto rd = [](const std::string& text) {
      std::istringstream f(text);
      return phys::read_list_real_record(f, "OZONE_DAT.TBL");
    };
    const real v6 = real(std::strtod("1.0e-6", nullptr)), v7 = real(std::strtod("2.5E-07", nullptr));
    real x = 0;
    expect(runs([&] { x = rd("1.0D-6\n"); }) && x == v6, "OZONE: 1.0D-6 read as 1.0e-6");
    expect(runs([&] { x = rd("1.0d-6\n"); }) && x == v6, "OZONE: 1.0d-6 read as 1.0e-6");
    expect(runs([&] { x = rd("1.0Q-6\n"); }) && x == v6, "OZONE: 1.0Q-6 read as 1.0e-6");
    expect(runs([&] { x = rd("1.0-6\n"); }) && x == v6, "OZONE: 1.0-6 (a sign for the letter) read as 1.0e-6");
    expect(runs([&] { x = rd("3*1.0E-6 9.\n"); }) && x == v6, "OZONE: 3*1.0E-6 read as 1.0e-6");
    expect(runs([&] { x = rd("\n   \n  2.5E-07  9.0\n"); }) && x == v7,
           "OZONE: blank records skipped, the rest of the record ignored");
    expect(runs([&] { x = rd("3.0,4.0\n"); }) && x == real(3.0), "OZONE: a comma after the value");
    expect(throws_with([&] { rd("abc\n"); }, "does not start with a real value"), "OZONE: text refused");
    expect(throws_with([&] { rd(", 1.0\n"); }, "does not start with a real value"), "OZONE: null value refused");
    expect(throws_with([&] { rd("2* 1.0\n"); }, "does not start with a real value"), "OZONE: null repeat refused");
    expect(throws_with([&] { rd("/\n"); }, "does not start with a real value"), "OZONE: slash refused");
    expect(throws_with([&] { rd("0x1p3\n"); }, "does not start with a real value"), "OZONE: hexadecimal refused");
  }

  {  // NoahmpTable.TBL records as the namelist read takes them, rewritten for the shared reader; read end to end from
     // the stock table with CSOIL_DATA = 2.00D+6 and SLOPE_DATA's first two values as 2*0.1
    auto tbl = [&](const std::string& name, const std::string& rec) {
      return write(name, "&noahmp_usgs_veg_categories\n VEG_DATASET_DESCRIPTION = \"USGS\"   ! comment\n NVEG = 27\n/\n"
                         "&noahmp_global_parameters\n" + rec + "\n/\n");
    };
    const std::string tail = "\n/\n";
    std::string got;
    expect(runs([&] { got = phys::noahmp_table_as_read(tbl("nm1.TBL", " CSOIL_DATA = 2.00D+6 ! c")); }) &&
               got.find(" CSOIL_DATA = 2.00e+6 ! c\n") != std::string::npos,
           "Noah-MP: 2.00D+6 written as 2.00e+6 (got: " + got + ")");
    expect(runs([&] { got = phys::noahmp_table_as_read(tbl("nm2.TBL", " SLOPE_DATA = 2*0.1, 0.6")); }) &&
               got.find(" SLOPE_DATA = 0.1, 0.1, 0.6\n") != std::string::npos,
           "Noah-MP: 2*0.1 written as two copies (got: " + got + ")");
    expect(throws_with([&] { phys::noahmp_table_as_read(tbl("nm3.TBL", " A = 1, CSOIL_DATA = 2.E6")); },
                       "a second assignment on one record"),
           "Noah-MP: two assignments on a record refused");
    expect(throws_with([&] { phys::noahmp_table_as_read(tbl("nm4.TBL", " MAXSMC(1) = 0.32")); },
                       "the name 'MAXSMC(1)'"),
           "Noah-MP: subscripted name refused");
    expect(throws_with([&] { phys::noahmp_table_as_read(tbl("nm6.TBL", " SLOPE_DATA = 2*, 0.6")); }, "the value '2*'"),
           "Noah-MP: null repeat refused");
    const std::string plain = tbl("nm5.TBL", " CSOIL_DATA = 2.00E+6\n Z0SNO = 0.002");
    std::ifstream pf(plain);
    std::stringstream ps;
    ps << pf.rdbuf();
    expect(phys::noahmp_table_as_read(plain) == ps.str(), "Noah-MP: plain records stay as they are");
    if (argc > 2) {
      std::ifstream sf(argv[2]);
      std::stringstream ss;
      ss << sf.rdbuf();
      const std::string stock = ss.str();
      expect(runs([&] { got = phys::noahmp_table_as_read(argv[2]); }) && got == stock,
             "Noah-MP: the stock NoahmpTable.TBL is read as it is");
      std::string edited;
      std::istringstream lines(stock);
      std::string l;
      while (std::getline(lines, l)) {
        if (l.rfind(" SLOPE_DATA", 0) == 0) l = " SLOPE_DATA   = 2*0.1, 0.6, 1.0, 0.35, 0.55, 0.8, 0.63, 0.0    ! c";
        if (l.rfind(" CSOIL_DATA", 0) == 0) l = " CSOIL_DATA   = 2.00D+6   ! c";
        edited += l + "\n";
      }
      const std::string ed = write("NoahmpTable_edited.TBL", edited);
      const std::string rdir = dir + "/noahmp_read";
      (void)std::system(("mkdir -p '" + rdir + "'").c_str());
      std::ofstream(rdir + "/NoahmpTable.TBL") << phys::noahmp_table_as_read(ed);
      auto t = std::make_unique<phys::noahmp::NoahmpTables>();
      const bool ok = phys::noahmp::read_noahmp_tables(rdir, "USGS", *t);
      expect(ok && t->csoil == real(std::strtod("2.00e+6", nullptr)), "Noah-MP: CSOIL_DATA = 2.00D+6 read as 2.0e6");
      expect(ok && t->slope[1] == real(std::strtod("0.1", nullptr)) && t->slope[2] == t->slope[1] &&
                 t->slope[3] == real(std::strtod("0.6", nullptr)) && t->slope[9] == real(0.0),
             "Noah-MP: SLOPE_DATA = 2*0.1, 0.6, ... read as 0.1, 0.1, 0.6, ...");
    }
    (void)tail;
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
  }

  if (fails == 0) std::printf("OK inputs\n");
  return fails == 0 ? 0 : 1;
}
