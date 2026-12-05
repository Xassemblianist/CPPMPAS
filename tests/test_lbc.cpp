// SPDX-License-Identifier: GPL-3.0-or-later
// Unit tests of the lbc_in stream's set-up, input alarm and record times (src/core_atmosphere/atm_boundaries.cpp) and
// of the reference_time attribute (src/io/mpas_streams.cpp):
//  * a cold start: the reference time is the start; the alarm rings at the start and every interval after it; the first
//    read is the start's record, the later ones the next record (RGL);
//  * a restart between two records with reference_time at the forecast's start (RGLR: 09:00, records every 6 h from
//    00:00): the alarm rings at the start, then at 12:00, 18:00, ...; the first read is 06:00, then 12:00, 18:00;
//  * a restart without reference_time: the reference time is the restart time (MPAS's 'initial_time');
//  * the refusals: reference_time after the start, not a whole multiple of config_dt before it, other than the start
//    on a cold start, not a time stamp, empty, and on any stream other than lbc_in (output streams, 'surface');
//  * check_lbc_restart_supported: a limited-area restart with mesoscale_reference or convection_permitting only;
//  * check_lbc_physics_supported: a limited-area run with either suite and its own schemes and scalars only;
//  * seconds_between across month, year and leap-day boundaries, against add_seconds.
//  * a stream 'invariant' read at 'initial_only' (MPAS's no_invariant_stream off) refused, of any type;
//  * latest_record_before: the 'surface' stream's record search with MPAS's 10000-day window and its xtime forms.
//
// usage: test_lbc <scratch dir>
#include <cstdio>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

#include "core/error.hpp"
#include "core_atmosphere/atm_boundaries.hpp"
#include "core_atmosphere/atm_dycore.hpp"
#include "io/mpas_streams.hpp"

using namespace cppmpas;

static int fails = 0;
static void expect(bool ok, const char* what) {
  if (!ok) {
    std::printf("FAIL %s\n", what);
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
// a streams file with the lbc_in stream of RGL (6 h) and the attribute text extra
static std::string streams(const std::string& name, const std::string& extra, const std::string& more = "") {
  const std::string path = dir + "/" + name;
  std::ofstream f(path);
  f << "<streams>\n<immutable_stream name=\"lbc_in\"\n type=\"input\"\n filename_template=\"lbc.$Y-$M-$D_$h.$m.$s.nc\"\n"
       " filename_interval=\"input_interval\"\n packages=\"limited_area\"\n input_interval=\"6:00:00\" "
    << extra << " />\n"
    << more << "</streams>\n";
  return path;
}

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: test_lbc <scratch dir>\n");
    return 2;
  }
  dir = argv[1];
  const long long dt = 720, h = 3600;

  {  // a cold start (RGL)
    LbcFields l;
    expect(runs([&] { setup_lbc_stream(l, streams("cold.xml", ""), "2026-10-12_00:00:00", dt, false); }),
           "a cold start is accepted");
    expect(l.reference == "2026-10-12_00:00:00" && l.ref_off == 0 && l.interval == 6 * h, "cold start: reference");
    expect(lbc_alarm_ringing(l, 0) && !lbc_alarm_ringing(l, dt) && lbc_alarm_ringing(l, 6 * h) &&
               !lbc_alarm_ringing(l, 3 * h) && lbc_alarm_ringing(l, 12 * h),
           "cold start: the alarm rings at the start and every 6 h");
    expect(lbc_read_time(l, 0, true) == 0 && lbc_read_time(l, 0, false) == 6 * h &&
               lbc_read_time(l, 6 * h, false) == 12 * h,
           "cold start: the records read");
    LbcFields l2;
    expect(runs([&] {
             setup_lbc_stream(l2, streams("cold_ref.xml", "reference_time=\"2026-10-12_00:00:00\""),
                              "2026-10-12_00:00:00", dt, false);
           }) && l2.ref_off == 0,
           "a cold start with reference_time at the start is accepted");
  }
  {  // RGLR: the restart at 09:00, reference_time at the forecast's start
    LbcFields l;
    expect(runs([&] {
             setup_lbc_stream(l, streams("rglr.xml", "reference_time=\"2026-10-12_00:00:00\""), "2026-10-12_09:00:00",
                              dt, true);
           }),
           "the restart between two records with reference_time is accepted");
    expect(l.reference == "2026-10-12_00:00:00" && l.ref_off == 9 * h && l.start == "2026-10-12_09:00:00",
           "restart: reference time and offset");
    expect(lbc_alarm_ringing(l, 0), "restart: the alarm rings at the restart time (its ring time 06:00 is past)");
    bool rings_ok = true;
    for (long long s = dt; s <= 15 * h; s += dt)
      rings_ok = rings_ok && lbc_alarm_ringing(l, s) == (s == 3 * h || s == 9 * h || s == 15 * h);
    expect(rings_ok, "restart: the alarm rings at 12:00, 18:00 and 24:00 only after the start");
    expect(lbc_read_time(l, 0, true) == -3 * h, "restart: the first read is the 06:00 record");
    expect(lbc_read_time(l, 0, false) == 3 * h, "restart: the first step reads the 12:00 record");
    expect(lbc_read_time(l, 3 * h, false) == 9 * h, "restart: at 12:00 the 18:00 record");
    expect(lbc_read_time(l, 9 * h, false) == 15 * h, "restart: at 18:00 the 24:00 record");
  }
  {  // a restart on a record time without reference_time: the reference is the restart time
    LbcFields l;
    expect(runs([&] { setup_lbc_stream(l, streams("r12.xml", ""), "2026-10-12_12:00:00", dt, true); }),
           "a restart without reference_time is accepted");
    expect(l.reference == "2026-10-12_12:00:00" && l.ref_off == 0 && lbc_read_time(l, 0, true) == 0 &&
               lbc_read_time(l, 0, false) == 6 * h,
           "restart without reference_time: the restart time is the reference");
  }
  {  // the refusals of reference_time
    LbcFields l;
    expect(throws_with([&] {
             setup_lbc_stream(l, streams("after.xml", "reference_time=\"2026-10-12_12:00:00\""),
                              "2026-10-12_09:00:00", dt, true);
           }, "reference_time after the start time has no verified port"),
           "reference_time after the start is refused");
    expect(throws_with([&] {
             setup_lbc_stream(l, streams("off.xml", "reference_time=\"2026-10-12_00:05:00\""),
                              "2026-10-12_09:00:00", dt, true);
           }, "not a whole multiple of config_dt"),
           "reference_time off the step grid is refused");
    expect(throws_with([&] {
             setup_lbc_stream(l, streams("coldoff.xml", "reference_time=\"2026-10-11_18:00:00\""),
                              "2026-10-12_00:00:00", dt, false);
           }, "other than the start time of a cold start"),
           "reference_time before the start of a cold start is refused");
    expect(throws_with([&] {
             setup_lbc_stream(l, streams("bad.xml", "reference_time=\"2026-10-12\""), "2026-10-12_09:00:00", dt, true);
           }, "is not YYYY-MM-DD_hh:mm:ss"),
           "a reference_time that is not a time stamp is refused");
    expect(throws_with([&] {
             setup_lbc_stream(l, streams("empty.xml", "reference_time=\"\""), "2026-10-12_09:00:00", dt, true);
           }, "has an empty reference_time"),
           "an empty reference_time is refused");
    const std::string out =
        "<stream name=\"output\" type=\"output\" filename_template=\"history.$Y-$M-$D_$h.$m.$s.nc\" "
        "output_interval=\"6:00:00\" reference_time=\"2026-10-12_00:00:00\" >\n<var name=\"u\"/>\n</stream>\n";
    ActivePackages pk;
    pk.on.insert("limited_area");
    expect(throws_with([&] { make_stream_manager(read_streams_file(streams("out.xml", "", out)), pk, {"qv"}, true); },
                       "reference_time (stream 'output') has no verified port"),
           "reference_time on an output stream is refused");
    expect(runs([&] {
             make_stream_manager(read_streams_file(streams("lbcref.xml", "reference_time=\"2026-10-12_00:00:00\"")), pk,
                                 {"qv"}, true);
           }),
           "reference_time on the lbc_in stream passes the stream manager");
    const std::string sfc = "<stream name=\"surface\" type=\"input\" filename_template=\"sfc.nc\" filename_interval=\"none\" "
                            "input_interval=\"6:00:00\" reference_time=\"2026-10-12_00:00:00\" >\n<var name=\"sst\"/>\n"
                            "</stream>\n";
    expect(throws_with([&] { make_surface_stream(streams("sfc.xml", "", sfc), dir, pk, dt); },
                       "reference_time (stream 'surface') has no verified port"),
           "reference_time on the surface stream is refused");
  }
  {  // a stream 'invariant' with input_interval 'initial_only' turns MPAS's no_invariant_stream off, whatever its type
    ActivePackages pk;
    for (const char* type : {"none", "output", "input"}) {
      const std::string inv = std::string("<immutable_stream name=\"invariant\" type=\"") + type +
                              "\" filename_template=\"x.static.nc\" input_interval=\"initial_only\" />\n";
      expect(throws_with([&] { make_stream_manager(read_streams_file(streams("inv.xml", "", inv)), pk, {"qv"}, false); },
                         "a stream 'invariant' with input_interval 'initial_only'"),
             "a stream 'invariant' read at initial_only is refused, of any type");
    }
    const std::string inv_none = "<immutable_stream name=\"invariant\" type=\"none\" filename_template=\"x.static.nc\" "
                                 "input_interval=\"none\" />\n";
    expect(runs([&] { make_stream_manager(read_streams_file(streams("inv_none.xml", "", inv_none)), pk, {"qv"}, false); }),
           "a stream 'invariant' with input_interval 'none' passes (no_invariant_stream stays on)");
  }
  {  // the 'surface' stream's record (MPAS_seekStream, MPAS_STREAM_LATEST_BEFORE): the latest at or before the time and
     // less than 10000 days before it, the first of equal ones; xtime only as YYYY-MM-DD_hh:mm:ss, blank-padded
    std::string when;
    const std::string pad(45, ' ');
    const std::vector<std::string> x = {"2026-10-12_00:00:00" + pad, "2026-10-12_06:00:00" + pad,
                                        "2026-10-12_06:00:00" + pad, "2026-10-12_12:00:00" + pad};
    expect(latest_record_before(x, "2026-10-12_09:00:00", when) == 1 && when == "2026-10-12_06:00:00",
           "the latest record at or before the time, the first of two equal ones");
    expect(latest_record_before(x, "2026-10-12_12:00:00", when) == 3, "a record at the time itself");
    expect(latest_record_before(x, "2026-10-11_23:59:59", when) == -1, "no record at or before the time");
    // 1999-01-01 to 2026-10-12 is 10146 days: MPAS's minTimeDiff (10000 days) finds no record
    expect(latest_record_before({"1999-01-01_00:00:00" + pad}, "2026-10-12_00:00:00", when) == -1,
           "a record 10000 days or more before the time is not found");
    expect(latest_record_before({"1999-01-01_00:00:00" + pad, "2026-09-30_00:00:00" + pad}, "2026-10-12_00:00:00",
                                when) == 1,
           "a record less than 10000 days before the time is found");
    // 10000 days exactly (2026-10-12 - 10000 days = 1999-05-27): not found; one second less: found
    expect(latest_record_before({"1999-05-27_00:00:00" + pad}, "2026-10-12_00:00:00", when) == -1 &&
               latest_record_before({"1999-05-27_00:00:01" + pad}, "2026-10-12_00:00:00", when) == 0,
           "the 10000-day window is strict, as MPAS's timeDiff < minTimeDiff");
    expect(throws_with([&] { latest_record_before({"2026-10-12 00:00:00" + pad}, "2026-10-12_09:00:00", when); },
                       "is not YYYY-MM-DD_hh:mm:ss"),
           "a non-canonical xtime is refused");
    expect(throws_with([&] { latest_record_before({"2026-10-12_00:00:00.5" + pad}, "2026-10-12_09:00:00", when); },
                       "is not YYYY-MM-DD_hh:mm:ss"),
           "an xtime with a fraction is refused");
  }
  {  // the suites of a limited-area restart
    expect(runs([&] { check_lbc_restart_supported(true, "mesoscale_reference"); }),
           "a limited-area restart with mesoscale_reference is accepted");
    expect(runs([&] { check_lbc_restart_supported(true, "convection_permitting"); }),
           "a limited-area restart with convection_permitting is accepted");
    expect(throws_with([&] { check_lbc_restart_supported(true, "none"); }, "has no verified port"),
           "a limited-area restart without physics is refused");
    expect(runs([&] { check_lbc_restart_supported(false, "convection_permitting"); }),
           "a limited-area cold start is not restricted here");
  }
  {  // the physics of a limited-area run: each suite with its own schemes and scalars, nothing else
    using Schemes = std::vector<std::pair<std::string, std::string>>;
    const Schemes mr = {{"config_microp_scheme", "mp_wsm6"},          {"config_convection_scheme", "cu_ntiedtke"},
                        {"config_pbl_scheme", "bl_ysu"},              {"config_gwdo_scheme", "bl_ysu_gwdo"},
                        {"config_radt_lw_scheme", "rrtmg_lw"},        {"config_radt_sw_scheme", "rrtmg_sw"},
                        {"config_radt_cld_scheme", "cld_fraction"},   {"config_sfclayer_scheme", "sf_monin_obukhov_rev"},
                        {"config_lsm_scheme", "sf_noah"}};
    const Schemes cp = {{"config_microp_scheme", "mp_thompson"},      {"config_convection_scheme", "cu_grell_freitas"},
                        {"config_pbl_scheme", "bl_mynn"},             {"config_gwdo_scheme", "bl_ysu_gwdo"},
                        {"config_radt_lw_scheme", "rrtmg_lw"},        {"config_radt_sw_scheme", "rrtmg_sw"},
                        {"config_radt_cld_scheme", "cld_fraction"},   {"config_sfclayer_scheme", "sf_mynn"},
                        {"config_lsm_scheme", "sf_noah"}};
    const std::vector<std::string> wsm6 = {"qv", "qc", "qr", "qi", "qs", "qg"};
    const std::vector<std::string> thom = {"qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr"};
    expect(runs([&] { check_lbc_physics_supported("mesoscale_reference", mr, wsm6); }),
           "a limited-area run with mesoscale_reference (RGL) is accepted");
    expect(runs([&] { check_lbc_physics_supported("convection_permitting", cp, thom); }),
           "a limited-area run with convection_permitting (RGCPL) is accepted");
    Schemes off(9);
    for (int i = 0; i < 9; ++i) off[i] = {mr[i].first, "off"};
    expect(throws_with([&] { check_lbc_physics_supported("none", off, {"qv"}); }, "config_physics_suite = 'none'"),
           "a limited-area run without physics is refused");
    expect(throws_with([&] { check_lbc_physics_supported("convection_permitting", mr, wsm6); },
                       "config_microp_scheme = 'mp_wsm6'"),
           "convection_permitting with mesoscale_reference's schemes is refused");
    {  // RGUGWP's and RGNGW's bl_ugwp_gwdo: verified on the global mesh only
      Schemes u = mr;
      u[3].second = "bl_ugwp_gwdo";
      expect(throws_with([&] { check_lbc_physics_supported("mesoscale_reference", u, wsm6); },
                         "config_gwdo_scheme = 'bl_ugwp_gwdo'"),
             "a limited-area run with the UGWP drag is refused");
    }
    expect(runs([&] { check_lbc_options_supported({{"config_oml1d = true", false}, {"config_microp_re = true", false}}); }),
           "a limited-area run with the suite's defaults is accepted");
    expect(throws_with([&] { check_lbc_options_supported({{"config_oml1d = true", true}}); },
                       "config_apply_lbcs = true with config_oml1d = true"),
           "a limited-area run with the ocean mixed layer is refused");
    expect(throws_with([&] { check_lbc_options_supported({{"config_oml1d = true", false}, {"config_conv_interval /= 'none'", true}}); },
                       "config_conv_interval /= 'none'"),
           "a limited-area run with an RGOV cadence is refused");
    for (int i = 0; i < 9; ++i) {  // each override of each suite
      Schemes a = mr, b = cp;
      a[i].second = "off";
      b[i].second = "off";
      expect(throws_with([&] { check_lbc_physics_supported("mesoscale_reference", a, wsm6); }, a[i].first + " = 'off'"),
             "a scheme override of mesoscale_reference is refused");
      expect(throws_with([&] { check_lbc_physics_supported("convection_permitting", b, thom); }, b[i].first + " = 'off'"),
             "a scheme override of convection_permitting is refused");
    }
    Schemes missing(cp.begin(), cp.end() - 1);
    expect(throws_with([&] { check_lbc_physics_supported("convection_permitting", missing, thom); }, "(not given)"),
           "a scheme not given is refused");
    expect(throws_with([&] { check_lbc_physics_supported("convection_permitting", cp, wsm6); }, "other scalars"),
           "convection_permitting without ni and nr is refused");
    expect(throws_with([&] { check_lbc_physics_supported("mesoscale_reference", mr, thom); }, "other scalars"),
           "mesoscale_reference with ni and nr is refused");
  }
  {  // seconds_between
    expect(seconds_between("2026-10-12_00:00:00", "2026-10-12_09:00:00") == 9 * h, "seconds_between: same day");
    expect(seconds_between("2024-02-28_00:00:00", "2024-03-01_00:00:00") == 2 * 86400, "seconds_between: leap day");
    expect(seconds_between("2025-12-31_23:59:59", "2026-01-01_00:00:01") == 2, "seconds_between: new year");
    expect(seconds_between("2026-10-12_09:00:00", "2026-10-12_00:00:00") == -9 * h, "seconds_between: negative");
    const long long s = 400LL * 86400 + 12345;
    expect(seconds_between("2023-11-30_06:00:00", add_seconds("2023-11-30_06:00:00", s)) == s,
           "seconds_between agrees with add_seconds");
  }
  if (fails) {
    std::printf("%d failures\n", fails);
    return 1;
  }
  std::printf("all lbc tests passed\n");
  return 0;
}
