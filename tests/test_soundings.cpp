// SPDX-License-Identifier: GPL-3.0-or-later
// Unit tests of the soundings (src/core_atmosphere/diagnostics/mpas_soundings.cpp, mpas_soundings.F):
//  * read_sounding_locations: RGSND's sounding_locations.txt (mpas842-dbl-rgsnd-001), each value's bits and name as
//    gfortran 14.2's list-directed reads give them (the two passes of mpas_soundings.F:149-196, -O3
//    -fdefault-real-8), an empty file and trailing blank lines (no station / skipped), and every refused spelling;
//  * fortran_f / fortran_i: gfortran's F10.2, F9.2, F6.2, F7.2, F4.2 and F3.2 output of doubles (zeros of both signs,
//    ties, values that round to zero, the optional zero, overflow to asterisks, NaN, infinities) and Iw.m;
//  * sounding_level: the level loop (SD:289-317) on given values, its six results' bits and its F10.2 / F9.2 line,
//    against the same statements compiled by gfortran 14.2 (-O3 -fdefault-real-8) and run with glibc 2.41's FMA libm;
//  * sounding_file_name and sounding_text's header lines (SD:275-286);
//  * nearest_cell: the walk from the start cell, ties kept by the current cell (strict <), neighbours above nCells
//    skipped (SD:393);
//  * soundings_setup / soundings_compute on a three-cell mesh: the alarm rings at the start and every interval
//    after it (and only then), each owned station's file, the missing file (MPAS's log line, no soundings), an empty
//    file (no log line, no soundings).
//
// usage: test_soundings <scratch dir>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp"
#include "core_atmosphere/diagnostics/mpas_soundings.hpp"

using namespace cppmpas;
using namespace cppmpas::diag;

static int fails = 0;
static void expect(bool ok, const std::string& what) {
  if (!ok) {
    std::printf("FAIL %s\n", what.c_str());
    ++fails;
  }
}
static double from_bits(std::uint64_t b) {
  double d;
  std::memcpy(&d, &b, sizeof d);
  return d;
}
static std::uint64_t bits(double d) {
  std::uint64_t b;
  std::memcpy(&b, &d, sizeof b);
  return b;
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

struct FmtCase {
  std::uint64_t v;
  const char *f10, *f9, *f6, *f7, *f4, *f3;
};
struct LevCase {
  std::uint64_t in[9];
  std::uint64_t out[6];
  const char* line;
};

// gfortran 14.2 (-O3 -fdefault-real-8): write(*,'(f10.2,f9.2,f6.2,f7.2,f4.2,f3.2)') of the double with these bits
const FmtCase kFmt[] = {
    {0x0000000000000000ULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0x8000000000000000ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0x3f747ae147ae147bULL, "      0.01", "     0.01", "  0.01", "   0.01", "0.01", ".01"},
    {0xbf747ae147ae147bULL, "     -0.01", "    -0.01", " -0.01", "  -0.01", "-.01", "***"},
    {0x3f8eb851eb851eb8ULL, "      0.01", "     0.01", "  0.01", "   0.01", "0.01", ".01"},
    {0x3fc0000000000000ULL, "      0.12", "     0.12", "  0.12", "   0.12", "0.12", ".12"},
    {0xbfc0000000000000ULL, "     -0.12", "    -0.12", " -0.12", "  -0.12", "-.12", "***"},
    {0x4003000000000000ULL, "      2.38", "     2.38", "  2.38", "   2.38", "2.38", "***"},
    {0x3fe0000000000000ULL, "      0.50", "     0.50", "  0.50", "   0.50", "0.50", ".50"},
    {0xbfe0000000000000ULL, "     -0.50", "    -0.50", " -0.50", "  -0.50", "-.50", "***"},
    {0x3fefced916872b02ULL, "      0.99", "     0.99", "  0.99", "   0.99", "0.99", ".99"},
    {0x3fefd70a3d70a3d7ULL, "      0.99", "     0.99", "  0.99", "   0.99", "0.99", ".99"},
    {0x3fefdf3b645a1cacULL, "      1.00", "     1.00", "  1.00", "   1.00", "1.00", "***"},
    {0xbfefced916872b02ULL, "     -0.99", "    -0.99", " -0.99", "  -0.99", "-.99", "***"},
    {0xbfefd70a3d70a3d7ULL, "     -0.99", "    -0.99", " -0.99", "  -0.99", "-.99", "***"},
    {0xbfefdf3b645a1cacULL, "     -1.00", "    -1.00", " -1.00", "  -1.00", "****", "***"},
    {0x01a56e1fc2f8f359ULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0x81a56e1fc2f8f359ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0x4023fd70a3d70a3dULL, "      9.99", "     9.99", "  9.99", "   9.99", "9.99", "***"},
    {0x4058ffae147ae148ULL, "    100.00", "   100.00", "100.00", " 100.00", "****", "***"},
    {0x408f3ff5c28f5c29ULL, "   1000.00", "  1000.00", "******", "1000.00", "****", "***"},
    {0xc058ffae147ae148ULL, "   -100.00", "  -100.00", "******", "-100.00", "****", "***"},
    {0xc08f3ff5c28f5c29ULL, "  -1000.00", " -1000.00", "******", "*******", "****", "***"},
    {0x40c387ff5c28f5c3ULL, "  10000.00", " 10000.00", "******", "*******", "****", "***"},
    {0x40f869ffeb851eb8ULL, "  99999.99", " 99999.99", "******", "*******", "****", "***"},
    {0x412e847ffd70a3d7ULL, " 999999.99", "999999.99", "******", "*******", "****", "***"},
    {0x412e848000000000ULL, "1000000.00", "*********", "******", "*******", "****", "***"},
    {0xc12e848000000000ULL, "**********", "*********", "******", "*******", "****", "***"},
    {0x416312d000000000ULL, "**********", "*********", "******", "*******", "****", "***"},
    {0xc16312d000000000ULL, "**********", "*********", "******", "*******", "****", "***"},
    {0x40fe240c8f5c28f6ULL, " 123456.79", "123456.79", "******", "*******", "****", "***"},
    {0x7e37e43c8800759cULL, "**********", "*********", "******", "*******", "****", "***"},
    {0xfe37e43c8800759cULL, "**********", "*********", "******", "*******", "****", "***"},
    {0x7ff8000000000000ULL, "       NaN", "      NaN", "   NaN", "    NaN", " NaN", "NaN"},
    {0x7ff0000000000000ULL, "  Infinity", " Infinity", "   Inf", "    Inf", " Inf", "Inf"},
    {0xfff0000000000000ULL, " -Infinity", "-Infinity", "  -Inf", "   -Inf", "-Inf", "***"},
    {0xbf7479d4d834091cULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0x3f7479d4d834091cULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0x408faa0000000000ULL, "   1013.25", "  1013.25", "******", "1013.25", "****", "***"},
    {0xc071126666666666ULL, "   -273.15", "  -273.15", "******", "-273.15", "****", "***"},
    {0x40767feb851eb852ULL, "    360.00", "   360.00", "360.00", " 360.00", "****", "***"},
    {0x4076800000000000ULL, "    360.00", "   360.00", "360.00", " 360.00", "****", "***"},
    {0xc066800000000000ULL, "   -180.00", "  -180.00", "******", "-180.00", "****", "***"},
    {0x4066800000000000ULL, "    180.00", "   180.00", "180.00", " 180.00", "****", "***"},
    {0xc056800000000000ULL, "    -90.00", "   -90.00", "-90.00", " -90.00", "****", "***"},
    {0x4056800000000000ULL, "     90.00", "    90.00", " 90.00", "  90.00", "****", "***"},
    {0xc036e7ae147ae148ULL, "    -22.91", "   -22.91", "-22.91", " -22.91", "****", "***"},
    {0x4073cd3333333333ULL, "    316.82", "   316.82", "316.82", " 316.82", "****", "***"},
    {0x404401eb851eb852ULL, "     40.02", "    40.02", " 40.02", "  40.02", "****", "***"},
    {0xc05a5147ae147ae1ULL, "   -105.27", "  -105.27", "******", "-105.27", "****", "***"},
    {0x0000000000000001ULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0x8000000000000001ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0x3fa70a3d70a3d70aULL, "      0.04", "     0.04", "  0.04", "   0.04", "0.04", ".04"},
    {0x3fac28f5c28f5c29ULL, "      0.06", "     0.06", "  0.06", "   0.06", "0.06", ".06"},
    {0xbfa70a3d70a3d70aULL, "     -0.04", "    -0.04", " -0.04", "  -0.04", "-.04", "***"},
    {0x3ff0147ae147ae14ULL, "      1.00", "     1.00", "  1.00", "   1.00", "1.00", "***"},
    {0x4005666666666666ULL, "      2.67", "     2.67", "  2.67", "   2.67", "2.67", "***"},
    {0xc005666666666666ULL, "     -2.67", "    -2.67", " -2.67", "  -2.67", "****", "***"},
    {0x4132d68700000000ULL, "1234567.00", "*********", "******", "*******", "****", "***"},
    {0xc0fe240000000000ULL, "-123456.00", "*********", "******", "*******", "****", "***"},
    {0x416312cfffced917ULL, "9999999.99", "*********", "******", "*******", "****", "***"},
    {0xbeaccd724d0ab862ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0xbe99fd516e8202c0ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0x3ebb86dca682fc46ULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0x3f18c7f5778d8b0bULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0xbf34e59455073483ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0x3f4a0c282e5c1f6fULL, "      0.00", "     0.00", "  0.00", "   0.00", "0.00", ".00"},
    {0xbf602b7adac796b8ULL, "     -0.00", "    -0.00", " -0.00", "  -0.00", "-.00", "***"},
    {0xbfadf55de274391aULL, "     -0.06", "    -0.06", " -0.06", "  -0.06", "-.06", "***"},
    {0x3fea7a325b7e62a2ULL, "      0.83", "     0.83", "  0.83", "   0.83", "0.83", ".83"},
    {0x3fd6b16d8e190838ULL, "      0.35", "     0.35", "  0.35", "   0.35", "0.35", ".35"},
    {0x3ffa58b58089a7d0ULL, "      1.65", "     1.65", "  1.65", "   1.65", "1.65", "***"},
    {0x403741400a4fe5e1ULL, "     23.25", "    23.25", " 23.25", "  23.25", "****", "***"},
    {0x408ae25c5879b8fbULL, "    860.30", "   860.30", "860.30", " 860.30", "****", "***"},
    {0x4073ab86010998d4ULL, "    314.72", "   314.72", "314.72", " 314.72", "****", "***"},
    {0x40b4d74367d1c48eULL, "   5335.26", "  5335.26", "******", "5335.26", "****", "***"},
    {0xc0f79dbbd90abe59ULL, " -96731.74", "-96731.74", "******", "*******", "****", "***"},
    {0xc120c390bfdc60d1ULL, "-549320.37", "*********", "******", "*******", "****", "***"},
    {0x411a8f05500b1f07ULL, " 435137.33", "435137.33", "******", "*******", "****", "***"},
    {0x415f50fcc202fc62ULL, "8209395.03", "*********", "******", "*******", "****", "***"},
    {0xc183cec8118926fcULL, "**********", "*********", "******", "*******", "****", "***"},
    {0x411675d780000000ULL, " 367989.88", "367989.88", "******", "*******", "****", "***"},
    {0xc117e7c280000000ULL, "-391664.62", "*********", "******", "*******", "****", "***"},
    {0xc103d0d500000000ULL, "-162330.62", "*********", "******", "*******", "****", "***"},
    {0xc1313bd4e0000000ULL, "**********", "*********", "******", "*******", "****", "***"},
    {0x4116004600000000ULL, " 360465.50", "360465.50", "******", "*******", "****", "***"},
    {0x4120c74e00000000ULL, " 549799.00", "549799.00", "******", "*******", "****", "***"},
    {0xc10cd78a00000000ULL, "-236273.25", "*********", "******", "*******", "****", "***"},
    {0x41006ba900000000ULL, " 134517.12", "134517.12", "******", "*******", "****", "***"},
    {0x411d1c5380000000ULL, " 476948.88", "476948.88", "******", "*******", "****", "***"},
    {0x4128b9d800000000ULL, " 810220.00", "810220.00", "******", "*******", "****", "***"},
    {0x40ec0c3e147ae148ULL, "  57441.94", " 57441.94", "******", "*******", "****", "***"},
    {0x40ae9e2e147ae148ULL, "   3919.09", "  3919.09", "******", "3919.09", "****", "***"},
    {0x40e9c2030a3d70a4ULL, "  52752.10", " 52752.10", "******", "*******", "****", "***"},
    {0x40dbd577ef9db22dULL, "  28501.87", " 28501.87", "******", "*******", "****", "***"},
    {0x40f539d69ba5e354ULL, "  86941.41", " 86941.41", "******", "*******", "****", "***"},
    {0x40c76059374bc6a8ULL, "  11968.70", " 11968.70", "******", "*******", "****", "***"},
    {0xc0ed3aed4fdf3b64ULL, " -59863.42", "-59863.42", "******", "*******", "****", "***"},
    {0xc0f80c893b645a1dULL, " -98504.58", "-98504.58", "******", "*******", "****", "***"},
    {0x40e3d2f395810625ULL, "  40599.61", " 40599.61", "******", "*******", "****", "***"},
    {0x40f0b58ae978d4feULL, "  68440.68", " 68440.68", "******", "*******", "****", "***"},
};
const LevCase kLev[] = {
    {{0x4072c00000000000ULL, 0x3f8eb851eb851eb8ULL, 0x3ff0000000000000ULL, 0x40f86a0000000000ULL, 0xc094500000000000ULL, 0x4014000000000000ULL, 0xc008000000000000ULL, 0x0000000000000000ULL, 0x404e000000000000ULL},
     {0x408ed80000000000ULL, 0x403e000000000000ULL, 0x4033c869f8c08a20ULL, 0x4033c869f8c08a21ULL, 0x4072cf6b8bf828ffULL, 0x401752e50db3a3a2ULL},
     "    987.00     30.00    19.78    19.78   300.96     5.83"},
    {{0x4075e00000000000ULL, 0x3eb0c6f7a0b5ed8dULL, 0x3fe3333333333333ULL, 0x40d3880000000000ULL, 0x4024000000000000ULL, 0xc034000000000000ULL, 0x0000000000000000ULL, 0x40c57c0000000000ULL, 0x40c6760000000000ULL},
     {0x4069033333333333ULL, 0x40c5f90000000000ULL, 0xc04f933e447fbadcULL, 0xc055d623f3703a73ULL, 0x4056800000000000ULL, 0x4034000000000000ULL},
     "    200.10  11250.00   -63.15   -87.35    90.00    20.00"},
    {{0x407c200000000000ULL, 0x0000000000000000ULL, 0x3fd999999999999aULL, 0x40b3880000000000ULL, 0xc008000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL, 0x40d3880000000000ULL, 0x40d4820000000000ULL},
     {0x4048fc28f5c28f5cULL, 0x40d4050000000000ULL, 0xc057499999999998ULL, 0xc062fcba576e37f5ULL, 0x0000000000000000ULL, 0x0000000000000000ULL},
     "     49.97  20500.00   -93.15  -151.90     0.00     0.00"},
    {{0x4072200000000000ULL, 0xbe112e0be826d695ULL, 0x3ff028f5c28f5c29ULL, 0x40f8bb4000000000ULL, 0x406f400000000000ULL, 0x0000000000000000ULL, 0x401e000000000000ULL, 0x0000000000000000ULL, 0x4044000000000000ULL},
     {0x408fbc0000000000ULL, 0x4034000000000000ULL, 0x4033c00007e75040ULL, 0xc05deacdcecbf40cULL, 0x4066800000000000ULL, 0x401e000000000000ULL},
     "   1015.50     20.00    19.75  -119.67   180.00     7.50"},
    {{0x4071800000000000ULL, 0x3f9eb851eb851eb8ULL, 0x3ff0000000000000ULL, 0x40f86a0000000000ULL, 0x0000000000000000ULL, 0x3f50624dd2f1a9fcULL, 0xbf50624dd2f1a9fcULL, 0x0000000000000000ULL, 0x4024000000000000ULL},
     {0x408f400000000000ULL, 0x4014000000000000ULL, 0xc018274a2bc4de40ULL, 0xc018274a2bc4de3fULL, 0x4073b00000000000ULL, 0x3f572ba43fff3717ULL},
     "   1000.00      5.00    -6.04    -6.04   315.00     0.00"},
    {{0x4089000000000000ULL, 0x3d719799812dea11ULL, 0x3fc999999999999aULL, 0x407f400000000000ULL, 0x3fb999999999999aULL, 0x403e000000000000ULL, 0x403e000000000000ULL, 0x40dd4c0000000000ULL, 0x40ddc90000000000ULL},
     {0x4014010624dd2f1bULL, 0x40dd8a8000000000ULL, 0xc05c49999999e052ULL, 0xc063f66b1685e6e5ULL, 0x406c200000000000ULL, 0x4045369480174810ULL},
     "      5.00  30250.00  -113.15  -159.70   225.00    42.43"},
    {{0x40820386b437ebd4ULL, 0x3f91ceb7c8be9e9aULL, 0x3fe0bf63e214dab6ULL, 0x40c2b99b0941bb79ULL, 0x40650d784880d4c0ULL, 0xc0432745761870dfULL, 0xc0406d254aaab2b1ULL, 0x40d830c8128630f5ULL, 0x40d8ab55bf249dedULL},
     {0x4058639ac59e64dcULL, 0x40d86e0ee8d56771ULL, 0x4034544cec313890ULL, 0xc02c495162e3c67cULL, 0x4048b10404e86ca3ULL, 0x40493b838f394356ULL},
     "     97.56  25016.23    20.33   -14.14    49.38    50.46"},
    {{0x407fffc379ffbdf8ULL, 0x3f8124973daa024aULL, 0x3fec45838a09f002ULL, 0x40e71a36385646f7ULL, 0x406fd16c86cf2a20ULL, 0xc04706eca2101fb6ULL, 0xc037c45bb6fc167aULL, 0x40bb72a918e7d30eULL, 0x40bd821437d60447ULL},
     {0x407dbaeb10772691ULL, 0x40bc7a5ea85eebaaULL, 0x4065a58734a94786ULL, 0xc057767ab1d292acULL, 0x404f5a02c752c515ULL, 0x4049e9a01f0ff6a1ULL},
     "    475.68   7290.37   173.17   -93.85    62.70    51.83"},
    {{0x40755c0f46c13153ULL, 0x3f91d599476b26d7ULL, 0x3fe137b7e9f0884eULL, 0x40f65cace20e142eULL, 0xc0386b1a21ed5840ULL, 0xc04bb80b3c39426fULL, 0xc001fedec5784780ULL, 0x40d2beb81a5258cdULL, 0x40d356599311f19cULL},
     {0x408c9da185a8e81fULL, 0x40d30a88d6b22534ULL, 0xc05791e1294b5b24ULL, 0xc05791e1294b5b23ULL, 0x4055eb4ac4f9eb7aULL, 0x404bbde20c7bfbd9ULL},
     "    915.70  19498.14   -94.28   -94.28    87.68    55.48"},
    {{0x4082403a66224700ULL, 0x3f85fdfca0b81d0aULL, 0x3fe8086ee7aec9d6ULL, 0x40dde70d0226e336ULL, 0x4091b3de39576692ULL, 0xc044515bbdbbd6d6ULL, 0xc0446961fad8a4b0ULL, 0x40b216a842963b0aULL, 0x40b3655199fc20e3ULL},
     {0x4073d881dab5fbebULL, 0x40b2bdfcee492df6ULL, 0x4063c0d29dcbe4a2ULL, 0xc057f6022775b95cULL, 0x40466f1a1ccf749bULL, 0x404cccd6c29769d4ULL},
     "    317.53   4797.99   158.03   -95.84    44.87    57.60"},
    {{0x40752cfac9ce097cULL, 0x3f8fdcae971e953fULL, 0x3fe358710fa3f9b1ULL, 0x40e8c2554138ee81ULL, 0x4081fb6389930f5cULL, 0x403643e29f750330ULL, 0x402a1e2111faacf8ULL, 0x40bd3aef6062d520ULL, 0x40bd4b02e0a31d38ULL},
     {0x40800691288eddeaULL, 0x40bd42f92082f92cULL, 0xc05254ae15cc3edaULL, 0xc05254ae15cc3edaULL, 0x406df372ce82a4ccULL, 0x4039cfeebc01e385ULL},
     "    512.82   7490.97   -73.32   -73.32   239.61    25.81"},
    {{0x407bd12bd15c79bdULL, 0x3f86ba2990731128ULL, 0x3fe218ab0c04f469ULL, 0x40eaf17226903015ULL, 0xc060aecbe8899378ULL, 0x40462b7b405bb8a6ULL, 0xc041919a26f4eb03ULL, 0x40d6b2d0a04179c8ULL, 0x40d736ef930f9091ULL},
     {0x408133b03a04e572ULL, 0x40d6f4e019a8852cULL, 0xc039dea249851c90ULL, 0xc039dea249851c91ULL, 0x40734653e273f2e6ULL, 0x404c49836790e107ULL},
     "    550.46  23507.50   -25.87   -25.87   308.40    56.57"},
    {{0x4080b6edb1d56405ULL, 0x3f832d25befb3e75ULL, 0x3feec216d065c338ULL, 0x40f24e733f753e59ULL, 0xc09dee5cde1da1c2ULL, 0x400c1f4b8e51b7b0ULL, 0x4029675a053286e0ULL, 0x40bf80473cf55f43ULL, 0x40c0be369ec97433ULL},
     {0x4086d568b32f1440ULL, 0x40c03f2d1ea211eaULL, 0x406d2a9d85c42254ULL, 0xc055b1c7e474c357ULL, 0x40686f06f8ecbbdeULL, 0x402a5bcf852310efULL},
     "    730.68   8318.35   233.33   -86.78   195.47    13.18"},
    {{0x40816d418906f69cULL, 0x3f743b84be6f411fULL, 0x3fe11e11a133aeedULL, 0x40dd4daa9da48910ULL, 0x408bcaad90922cecULL, 0x4030bbb8b9ab267cULL, 0xc0496e24afea08e0ULL, 0x40ca00385a0400f1ULL, 0x40cb6524ded9a9a6ULL},
     {0x40734f5c2f767757ULL, 0x40cab2ae9c6ed54cULL, 0x4036cd0b1b3503b0ULL, 0xc02a4dfa58a3805eULL, 0x40755c9e220c9253ULL, 0x404ac56ea7b49f30ULL},
     "    308.96  13669.36    22.80   -13.15   341.79    53.54"},
    {{0x40795be5a56c4a64ULL, 0x3f785afaeed2edd5ULL, 0x3fe4256df23ff7daULL, 0x40cd0a324979300fULL, 0x407b4504b00be398ULL, 0x403daf3d4def3c38ULL, 0x403fd476da02a9bcULL, 0x40c7626fa953efc1ULL, 0x40c77f4c724048efULL},
     {0x406321818eb432acULL, 0x40c770de0dca1c58ULL, 0xc034205022175668ULL, 0xc034205022175668ULL, 0x406be014c0d3fb73ULL, 0x4045c30a0802f647ULL},
     "    153.05  12001.73   -20.13   -20.13   223.00    43.52"},
    {{0x407f2168c4fe9276ULL, 0x3f8f9a411b94061eULL, 0x3fe07a1245c55d34ULL, 0x40ee0cb72a3f0d30ULL, 0xc0862b15e90f54d6ULL, 0x4049908f5a708348ULL, 0x400cfe87f2159b10ULL, 0x40cbf333ba1afdb0ULL, 0x40cd23fcd157f41eULL},
     {0x408302964958d6f4ULL, 0x40cc8b9845b978e7ULL, 0xc036e50fe26f79f0ULL, 0xc036e50fe26f79f0ULL, 0x40709f2057e28dc7ULL, 0x4049a0fb38ac2a7bULL},
     "    608.32  14615.19   -22.89   -22.89   265.95    51.26"},
};

// RGSND's ci/rgsnd/sounding_locations.txt (cppmpas-data), and what gfortran reads from it
static const char* kRgsnd =
    "40.015 -105.27 BOULDER\n"
    "44.498929309383684 10.255284403828686 EDGE\n"
    "30.61832501052206 179.97450218664193 'VERTEX'\n"
    "89.99 45.0 NPOLE\n"
    "-89.95, -170.5, SPOLE\n"
    "40.7128 -74.0060 'NEW YORK'\n"
    "-33.8688\t151.2093\t\"SYDNEY\"\n"
    "61.2181d0 -1.499003E2 ANCHORAGE_\n"
    "-22.905 316.825 RIO\n"
    "51.5074 -0.1278 LONDON extra words\n"
    "-0.0 0.0 EQUATOR\n";
struct Want {
  std::uint64_t lat, lon;
  const char* name;
  const char* slat;  // SD:284's line
};
static const Want kRgsndWant[] = {
    {0x404401EB851EB852ULL, 0xC05A5147AE147AE1ULL, "BOULDER", " SLAT =  40.02      SLON = -105.27     SELV =    -999"},
    {0x40463FDCEA6568CEULL, 0x402482B4A32B3F02ULL, "EDGE", " SLAT =  44.50      SLON =   10.26     SELV =    -999"},
    {0x403E9E4A8C427DB9ULL, 0x40667F2F1F35B03EULL, "VERTEX", " SLAT =  30.62      SLON =  179.97     SELV =    -999"},
    {0x40567F5C28F5C28FULL, 0x4046800000000000ULL, "NPOLE", " SLAT =  89.99      SLON =   45.00     SELV =    -999"},
    {0xC0567CCCCCCCCCCDULL, 0xC065500000000000ULL, "SPOLE", " SLAT = -89.95      SLON = -170.50     SELV =    -999"},
    {0x40445B3D07C84B5EULL, 0xC05280624DD2F1AAULL, "NEW YORK", " SLAT =  40.71      SLON =  -74.01     SELV =    -999"},
    {0xC040EF34D6A161E5ULL, 0x4062E6B295E9E1B1ULL, "SYDNEY", " SLAT = -33.87      SLON =  151.21     SELV =    -999"},
    {0x404E9BEAB367A0F9ULL, 0xC062BCCF41F212D7ULL, "ANCHORAGE_", " SLAT =  61.22      SLON = -149.90     SELV =    -999"},
    {0xC036E7AE147AE148ULL, 0x4073CD3333333333ULL, "RIO", " SLAT = -22.91      SLON =  316.82     SELV =    -999"},
    {0x4049C0F27BB2FEC5ULL, 0xBFC05BC01A36E2EBULL, "LONDON", " SLAT =  51.51      SLON =   -0.13     SELV =    -999"},
    {0x8000000000000000ULL, 0x0000000000000000ULL, "EQUATOR", " SLAT =  -0.00      SLON =    0.00     SELV =    -999"},
};

static std::string dir;

static std::string read_file(const std::string& p) {
  std::ifstream in(p, std::ios::binary);
  std::stringstream s;
  s << in.rdbuf();
  return s.str();
}

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: test_soundings <scratch dir>\n");
    return 2;
  }
  dir = std::string(argv[1]) + "/soundings";
  std::filesystem::remove_all(dir);
  std::filesystem::create_directories(dir);

  // --- the stations file
  {
    const auto s = snd::read_sounding_locations(kRgsnd, "rgsnd");
    expect(s.size() == 11, "RGSND: 11 stations");
    for (std::size_t i = 0; i < s.size() && i < 11; ++i) {
      const Want& w = kRgsndWant[i];
      expect(bits(s[i].lat) == w.lat && bits(s[i].lon) == w.lon, std::string("RGSND bits of ") + w.name);
      expect(s[i].name == w.name, std::string("RGSND name ") + w.name + " got '" + s[i].name + "'");
      const std::string t = snd::sounding_text(s[i], "2026-10-12_03:00:00", {});
      expect(t.find(std::string("\n") + w.slat + "\n") != std::string::npos, std::string("RGSND SLAT line of ") + w.name);
    }
    expect(snd::read_sounding_locations("", "x").empty(), "an empty file: no station");
    expect(snd::read_sounding_locations("\n \n\t\n", "x").empty(), "blank lines only: no station");
    expect(snd::read_sounding_locations("1 2 A\n\n  \n", "x").size() == 1, "trailing blank lines are skipped");
    expect(snd::read_sounding_locations("1 2 A", "x").size() == 1, "a last line without a newline");
    const auto q = snd::read_sounding_locations("1,2,'it''s'\n+1.5 -2.5E+1 \"a\"\"b\"\n1.5+2 3. B\n.5 7d-1 'x y z'  ,rest\n",
                                                "x");
    expect(q.size() == 4 && q[0].name == "it's" && q[1].name == "a\"b" && q[1].lat == 1.5 && q[1].lon == -25.0 &&
               q[2].lat == 150.0 && q[2].lon == 3.0 && q[3].lat == 0.5 && q[3].lon == 0.7 && q[3].name == "x y z",
           "doubled delimiters, signs, exponents without a letter, a quoted name followed by a comma");
    expect(snd::read_sounding_locations("1 2 ' AB  '\n", "x")[0].name == " AB", "trim keeps leading blanks");
    const char* refused[][2] = {
        {"1 2 A\n\n3 4 B\n", "a blank line before a station"},
        {"1 2\n3 4 B\n", "fewer than three values"},
        {"1 2 A\r\n", "a carriage return"},
        {"1 2 A/B\n", "a slash"},
        {"1 2 A /\n", "a slash"},
        {"1,,2 A\n", "a null value"},
        {",1 2 A\n", "a null value"},
        {"2*1 A\n", "a repeat count"},
        {"1 2 3*A\n", "a repeat count"},
        {"1 2 'AB\n", "a quoted name that does not end on its line"},
        {"1 2 'A'B\n", "a character after the closing delimiter"},
        {"1 2 ''\n", "an empty station name"},
        {"1 2 ABCDEFGHIJK\n", "longer than 10 characters"},
        {"lat lon name\n", "is not a real of the ported form"},
        {"1 2e A\n", "is not a real of the ported form"},
        {"1 nan A\n", "is not a real of the ported form"},
        {"1 inf A\n", "is not a real of the ported form"},
        {"1 1e999 A\n", "is not a real of the ported form"},
        {"1. 2. A\n1 x B\n", "is not a real of the ported form"},
    };
    for (const auto& r : refused)
      expect(throws_with([&] { snd::read_sounding_locations(r[0], "f"); }, r[1]),
             std::string("refused: ") + r[1] + " in '" + r[0] + "'");
    expect(throws_with([&] { snd::read_sounding_locations("1 2 A\n" + std::string(512, ' ') + "x\n", "f"); },
                       "longer than StrKIND"),
           "refused: a line longer than 512 characters");
    expect(throws_with([&] { snd::read_sounding_locations("1 2 A\n", "where.txt"); }, "where.txt") == false,
           "an accepted file throws nothing");
  }

  // --- gfortran's F and I output
  for (const FmtCase& c : kFmt) {
    const double v = from_bits(c.v);
    char hex[32];
    std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(c.v));
    expect(snd::fortran_f(v, 10, 2) == c.f10 && snd::fortran_f(v, 9, 2) == c.f9 && snd::fortran_f(v, 6, 2) == c.f6 &&
               snd::fortran_f(v, 7, 2) == c.f7 && snd::fortran_f(v, 4, 2) == c.f4 && snd::fortran_f(v, 3, 2) == c.f3,
           std::string("F edit of ") + hex + ": '" + snd::fortran_f(v, 10, 2) + "' '" + snd::fortran_f(v, 6, 2) + "' '" +
               snd::fortran_f(v, 3, 2) + "'");
  }
  expect(snd::fortran_i(2026, 4, 4) == "2026" && snd::fortran_i(7, 4, 4) == "0007" && snd::fortran_i(5, 2, 2) == "05" &&
             snd::fortran_i(26, 2, 2) == "26" && snd::fortran_i(0, 2, 2) == "00" && snd::fortran_i(123, 2, 2) == "**" &&
             snd::fortran_i(10000, 4, 4) == "****",
         "I edit");

  // --- the level loop
  for (const LevCase& c : kLev) {
    double in[9];
    for (int i = 0; i < 9; ++i) in[i] = from_bits(c.in[i]);
    const snd::Level L = snd::sounding_level(in[0], in[1], in[2], in[3], in[4], in[5], in[6], in[7], in[8]);
    const double got[6] = {L.pres, L.hght, L.tmpc, L.tdpc, L.dir, L.spd};
    bool ok = true;
    for (int i = 0; i < 6; ++i) ok = ok && bits(got[i]) == c.out[i];
    expect(ok, std::string("level values of ") + c.line);
    const std::string t = snd::sounding_text(snd::Station{0, 0, "S"}, "2026-10-12_00:00:00", {L});
    expect(t.size() > 57 && t.substr(t.size() - 57) == std::string(c.line) + "\n", std::string("level line ") + c.line);
  }
  expect(bits(snd::rslf(100000.0, 300.0)) != 0, "rslf runs");

  // --- names and header
  {
    const snd::Station ny{40.7128, -74.006, "NEW YORK"};
    expect(snd::sounding_file_name(ny, "2026-10-12_03:00:00") == "NEW YORK.202610120300.snd", "file name");
    expect(snd::sounding_file_name(ny, "0007-01-02_23:59:00") == "NEW YORK.000701022359.snd", "file name, year 7");
    const std::string t = snd::sounding_text(ny, "2026-10-12_03:00:00", {});
    expect(t == "  SNPARM = PRES;HGHT;TMPC;DWPC;DRCT;SPED;\n\n"
                " STID = NEW YORK    STNM = 99999       TIME = 261012/0300\n"
                " SLAT =  40.71      SLON =  -74.01     SELV =    -999\n\n"
                "      PRES      HGHT     TMPC     DWPC     DRCT     SPED\n",
           "header lines: " + t);
    expect(snd::sounding_text(ny, "2100-01-02_04:05:00", {}).find("TIME = 000102/0405\n") != std::string::npos,
           "TIME: the year mod 100");
  }

  // --- nearest_cell on 4 cells (+ the garbage element 5) along the equator, each with neighbours i-1 and i+1
  {
    const int n = 4;
    FArray<int> nE({n + 1}, 0), coc({2, n + 1}, n + 1);
    FArray<double> lat({n + 1}, 0.0), lon({n + 1}, 0.0);
    for (int i = 1; i <= n; ++i) {
      nE(i) = 2;
      lon(i) = 0.1 * i;
      coc(1, i) = i > 1 ? i - 1 : n + 1;  // n + 1: no neighbour (skipped, SD:393)
      coc(2, i) = i < n ? i + 1 : n + 1;
    }
    lon(n + 1) = 0.25;  // the garbage element's position: closest to 0.25 but never visited
    expect(snd::nearest_cell(0.0, 0.11, n, n, nE, coc, lat, lon) == 1, "walk from the last cell to the first");
    expect(snd::nearest_cell(0.0, 0.29, 1, n, nE, coc, lat, lon) == 3, "walk from the first cell");
    expect(snd::nearest_cell(0.0, 0.41, 4, n, nE, coc, lat, lon) == 4, "the start cell is the nearest");
    // the midpoint of cells 2 and 3: equal distances; the walk keeps the cell it reaches first
    const double mid = 0.5 * (lon(2) + lon(3));
    const double d2 = snd::sphere_distance(0.0, lon(2), 0.0, mid, 1.0), d3 = snd::sphere_distance(0.0, lon(3), 0.0, mid, 1.0);
    if (d2 == d3) {
      expect(snd::nearest_cell(0.0, mid, 1, n, nE, coc, lat, lon) == 2 &&
                 snd::nearest_cell(0.0, mid, 4, n, nE, coc, lat, lon) == 3,
             "a tie keeps the current cell");
    }
    expect(snd::nearest_cell(0.0, 0.25, 4, n, nE, coc, lat, lon) != n + 1, "the garbage element is never returned");
  }

  // --- setup and compute on three cells, two levels: the alarm and the files
  {
    Mesh m;
    m.nCells = 3;
    m.nVertLevels = 2;
    m.nEdgesOnCell = FArray<int>({4}, 2);
    m.cellsOnCell = FArray<int>({2, 4}, 4);
    m.cellsOnCell(1, 1) = 2;
    m.cellsOnCell(1, 2) = 1;
    m.cellsOnCell(2, 2) = 3;
    m.cellsOnCell(1, 3) = 2;
    m.latCell = FArray<double>({4}, 0.0);
    m.lonCell = FArray<double>({4}, 0.0);
    for (int i = 1; i <= 3; ++i) m.lonCell(i) = 0.2 * i;
    m.zgrid = FArray<double>({3, 4}, 0.0);
    for (int i = 1; i <= 3; ++i) m.zgrid(2, i) = 100.0, m.zgrid(3, i) = 300.0;
    State st;
    st.scalar_names = {"qv", "qc"};
    st.scalars = FArray<double>({2, 2, 4}, 0.001);
    st.theta_m = FArray<double>({2, 4}, 300.0);
    Diag dg;
    dg.exner = FArray<double>({2, 4}, 0.99);
    dg.pressure_base = FArray<double>({2, 4}, 95000.0);
    dg.pressure_p = FArray<double>({2, 4}, 10.0);
    dg.uReconstructZonal = FArray<double>({2, 4}, 3.0);
    dg.uReconstructMeridional = FArray<double>({2, 4}, -4.0);
    dg.uReconstructZonal(1, 3) = -7.0;  // cell 3, level 1: a different line
    auto ctx = [&](const std::string& sub, long long* clock, std::vector<std::string>* log) {
      DiagnosticsContext c;
      c.mesh = &m;
      c.state = &st;
      c.diag = &dg;
      c.sounding_dir = dir + "/" + sub;
      c.output_dir = dir + "/" + sub + "/out";
      c.start_time = "2026-10-12_00:00:00";
      c.clock_s = clock;
      c.log = log;
      std::filesystem::create_directories(c.output_dir);
      return c;
    };
    long long clock = 0;
    std::vector<std::string> log;
    {
      DiagnosticsContext c = ctx("run", &clock, &log);
      std::ofstream(c.sounding_dir + "/sounding_locations.txt") << "0 34.3775 EAST\n0 11.4592 WEST\n";
      soundings_setup(c, "00:20:00");
      expect(log.size() == 1 && log[0] == "Read 2 sounding locations from 'sounding_locations.txt'", "setup log line");
      expect(c.soundings_on && c.station_cells.size() == 2 && c.station_cells[0] == 3 && c.station_cells[1] == 1,
             "the stations' cells (34.38 deg = 0.6 rad: cell 3; 11.46 deg = 0.2 rad: cell 1)");
      // dt 600 s: the alarm rings at 0, 1200, 2400, ... (every second step)
      std::vector<std::string> written;
      for (long long s = 0; s <= 3600; s += 600) {
        clock = s;
        soundings_compute(c);
      }
      for (const auto& e : std::filesystem::directory_iterator(c.output_dir)) written.push_back(e.path().filename());
      std::sort(written.begin(), written.end());
      const std::vector<std::string> want = {"EAST.202610120000.snd", "EAST.202610120020.snd", "EAST.202610120040.snd",
                                             "EAST.202610120100.snd", "WEST.202610120000.snd", "WEST.202610120020.snd",
                                             "WEST.202610120040.snd", "WEST.202610120100.snd"};
      expect(written == want, "the alarm rings at the start and every 20 min");
      const std::string east = read_file(c.output_dir + "/EAST.202610120020.snd");
      const snd::Level L1 = snd::sounding_level(300.0, 0.001, 0.99, 95000.0, 10.0, -7.0, -4.0, 0.0, 100.0);
      const snd::Level L2 = snd::sounding_level(300.0, 0.001, 0.99, 95000.0, 10.0, 3.0, -4.0, 100.0, 300.0);
      expect(east == snd::sounding_text(snd::Station{0, 34.3775, "EAST"}, "2026-10-12_00:20:00", {L1, L2}),
             "EAST's file: cell 3's two levels");
      expect(east.find(" SLAT =   0.00      SLON =   34.38     SELV =    -999\n") != std::string::npos, "EAST's SLAT / SLON");
    }
    {
      log.clear();
      clock = 0;
      DiagnosticsContext c = ctx("nofile", &clock, &log);
      soundings_setup(c, "01:00:00");
      soundings_compute(c);
      expect(!c.soundings_on && log.size() == 1 && log[0] == "Sounding location file 'sounding_locations.txt' not found." &&
                 std::filesystem::is_empty(c.output_dir),
             "no file: MPAS's log line and no soundings");
    }
    {
      log.clear();
      DiagnosticsContext c = ctx("empty", &clock, &log);
      std::ofstream(c.sounding_dir + "/sounding_locations.txt") << "";
      soundings_setup(c, "01:00:00");
      soundings_compute(c);
      expect(!c.soundings_on && log.empty() && std::filesystem::is_empty(c.output_dir), "an empty file: no soundings");
    }
    {
      log.clear();
      DiagnosticsContext c = ctx("none", &clock, &log);
      std::ofstream(c.sounding_dir + "/sounding_locations.txt") << "0 0 A\n";
      soundings_setup(c, "none");
      soundings_compute(c);
      expect(!c.soundings_on && log.empty() && std::filesystem::is_empty(c.output_dir), "'none': no soundings");
    }
  }

  if (fails) {
    std::printf("%d failures\n", fails);
    return 1;
  }
  std::printf("soundings: all checks passed\n");
  return 0;
}
