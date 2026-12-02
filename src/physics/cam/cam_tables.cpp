// SPDX-License-Identifier: GPL-3.0-or-later
// See cam_tables.hpp. CI = physics/mpas_atmphys_camrad_init.F, CS = physics_wrf/module_ra_cam_support.F (MPAS v8.4.2).
// Host code (the tables are built once, before the first step) but estblf, which the column kernel calls.
#include "physics/cam/cam_tables.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <vector>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::phys::cam {

using namespace cppmpas::physics_constants;

// CS:310-344 yrdata(cyr)
const int yrdata[cyr] = {
    1869, 1870, 1871, 1872, 1873, 1874, 1875, 1876, 1877, 1878,
    1879, 1880, 1881, 1882, 1883, 1884, 1885, 1886, 1887, 1888,
    1889, 1890, 1891, 1892, 1893, 1894, 1895, 1896, 1897, 1898,
    1899, 1900, 1901, 1902, 1903, 1904, 1905, 1906, 1907, 1908,
    1909, 1910, 1911, 1912, 1913, 1914, 1915, 1916, 1917, 1918,
    1919, 1920, 1921, 1922, 1923, 1924, 1925, 1926, 1927, 1928,
    1929, 1930, 1931, 1932, 1933, 1934, 1935, 1936, 1937, 1938,
    1939, 1940, 1941, 1942, 1943, 1944, 1945, 1946, 1947, 1948,
    1949, 1950, 1951, 1952, 1953, 1954, 1955, 1956, 1957, 1958,
    1959, 1960, 1961, 1962, 1963, 1964, 1965, 1966, 1967, 1968,
    1969, 1970, 1971, 1972, 1973, 1974, 1975, 1976, 1977, 1978,
    1979, 1980, 1981, 1982, 1983, 1984, 1985, 1986, 1987, 1988,
    1989, 1990, 1991, 1992, 1993, 1994, 1995, 1996, 1997, 1998,
    1999, 2000, 2001, 2002, 2003, 2004, 2005, 2006, 2007, 2008,
    2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
    2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026, 2027, 2028,
    2029, 2030, 2031, 2032, 2033, 2034, 2035, 2036, 2037, 2038,
    2039, 2040, 2041, 2042, 2043, 2044, 2045, 2046, 2047, 2048,
    2049, 2050, 2051, 2052, 2053, 2054, 2055, 2056, 2057, 2058,
    2059, 2060, 2061, 2062, 2063, 2064, 2065, 2066, 2067, 2068,
    2069, 2070, 2071, 2072, 2073, 2074, 2075, 2076, 2077, 2078,
    2079, 2080, 2081, 2082, 2083, 2084, 2085, 2086, 2087, 2088,
    2089, 2090, 2091, 2092, 2093, 2094, 2095, 2096, 2097, 2098,
    2099, 2100, 2101,
};
// CS:310-344 co2(cyr) (ppmv), with -fdefault-real-8 double literals
const double co2_ppmv[cyr] = {
    289.263, 289.263, 289.416, 289.577, 289.745, 289.919, 290.102, 290.293,
    290.491, 290.696, 290.909, 291.129, 291.355, 291.587, 291.824, 292.066,
    292.313, 292.563, 292.815, 293.071, 293.328, 293.586, 293.843, 294.098,
    294.35, 294.598, 294.842, 295.082, 295.32, 295.558, 295.797, 296.038,
    296.284, 296.535, 296.794, 297.062, 297.338, 297.62, 297.91, 298.204,
    298.504, 298.806, 299.111, 299.419, 299.729, 300.04, 300.352, 300.666,
    300.98, 301.294, 301.608, 301.923, 302.237, 302.551, 302.863, 303.172,
    303.478, 303.779, 304.075, 304.366, 304.651, 304.93, 305.206, 305.478,
    305.746, 306.013, 306.28, 306.546, 306.815, 307.087, 307.365, 307.65,
    307.943, 308.246, 308.56, 308.887, 309.228, 309.584, 309.956, 310.344,
    310.749, 311.172, 311.614, 312.077, 312.561, 313.068, 313.599, 314.154,
    314.737, 315.347, 315.984, 316.646, 317.328, 318.026, 318.742, 319.489,
    320.282, 321.133, 322.045, 323.021, 324.06, 325.155, 326.299, 327.484,
    328.698, 329.933, 331.194, 332.499, 333.854, 335.254, 336.69, 338.15,
    339.628, 341.125, 342.65, 344.206, 345.797, 347.397, 348.98, 350.551,
    352.1, 354.3637, 355.7772, 357.1601, 358.5306, 359.9046, 361.4157, 363.0445,
    364.7761, 366.6064, 368.5322, 370.534, 372.5798, 374.6564, 376.7656, 378.9087,
    381.0864, 383.2994, 385.548, 387.8326, 390.1536, 392.523, 394.9625, 397.4806,
    400.075, 402.7444, 405.4875, 408.3035, 411.1918, 414.1518, 417.1831, 420.2806,
    423.4355, 426.6442, 429.9076, 433.2261, 436.6002, 440.0303, 443.5168, 447.06,
    450.6603, 454.3059, 457.9756, 461.6612, 465.3649, 469.0886, 472.8335, 476.6008,
    480.3916, 484.2069, 488.0473, 491.9184, 495.8295, 499.7849, 503.7843, 507.8278,
    511.9155, 516.0476, 520.2243, 524.4459, 528.7127, 533.0213, 537.3655, 541.7429,
    546.1544, 550.6005, 555.0819, 559.5991, 564.1525, 568.7429, 573.3701, 578.0399,
    582.7611, 587.5379, 592.3701, 597.2572, 602.1997, 607.1975, 612.2507, 617.3596,
    622.524, 627.7528, 633.0616, 638.457, 643.9384, 649.505, 655.1568, 660.8936,
    666.7153, 672.6219, 678.6133, 684.6945, 690.8745, 697.1569, 703.5416, 710.0284,
    716.6172, 723.308, 730.1008, 736.9958, 743.993, 751.0975, 758.3183, 765.6594,
    773.1207, 780.702, 788.4033, 796.2249, 804.1667, 812.2289, 820.4118, 828.6444,
    828.6444,
};
// CS:364-383 retab(95)
const double retab[95] = {
    5.92779, 6.26422, 6.61973, 6.99539, 7.39234, 7.81177, 8.25496, 8.72323,
    9.21800, 9.74075, 10.2930, 10.8765, 11.4929, 12.1440, 12.8317, 13.5581,
    14.2319, 15.0351, 15.8799, 16.7674, 17.6986, 18.6744, 19.6955, 20.7623,
    21.8757, 23.0364, 24.2452, 25.5034, 26.8125, 27.7895, 28.6450, 29.4167,
    30.1088, 30.7306, 31.2943, 31.8151, 32.3077, 32.7870, 33.2657, 33.7540,
    34.2601, 34.7892, 35.3442, 35.9255, 36.5316, 37.1602, 37.8078, 38.4720,
    39.1508, 39.8442, 40.5552, 41.2912, 42.0635, 42.8876, 43.7863, 44.7853,
    45.9170, 47.2165, 48.7221, 50.4710, 52.4980, 54.8315, 57.4898, 60.4785,
    63.7898, 65.5604, 71.2885, 75.4113, 79.7368, 84.2351, 88.8833, 93.6658,
    98.5739, 103.603, 108.752, 114.025, 119.424, 124.954, 130.630, 136.457,
    142.446, 148.608, 154.956, 161.503, 168.262, 175.248, 182.473, 189.952,
    197.699, 205.728, 214.055, 222.694, 231.661, 240.971, 250.639,
};

// CS:2964-3089. The table builds call it with t a whole number of kelvin (radaeini) or tmin - 1 + n (gestbl).
void gffgch(double t, double& es, int& itype, double tmelt) {
  double tr;
  int itypo;
  if (itype < 0) {  // CS:3011-3018
    tr = __builtin_fabs(double(itype));
    itypo = itype;
    itype = 1;
  } else {
    tr = 0.0;
    itypo = itype;
  }
  if (tr > 40.0) throw Error("gffgch: transition range for water to ice saturation vapor pressure exceeds 40 C");
  double eswtr = 0.0;
  if (!(t < (tmelt - tr) && itype == 1)) {  // CS:3031 (go to 10)
    const double ps = 1013.246, ts = 373.16;
    const double e1 = 11.344 * (1.0 - t / ts);
    const double e2 = -3.49149 * (ts / t - 1.0);
    const double f1 = -7.90298 * (ts / t - 1.0);
    const double f2 = 5.02808 * libm::log10(ts / t);
    const double f3 = -1.3816 * (libm::pow(10.0, e1) - 1.0) / 10000000.0;
    const double f4 = 8.1328 * (libm::pow(10.0, e2) - 1.0) / 1000.0;
    // log10(ps) of a constant: gfortran folds it at compile time (no log10 call for it in gffgch's object code),
    // correctly rounded. The literal is GCC's fold of __builtin_log10(1013.246) (checked by the static_assert in the
    // g++ build; nvcc's front end cannot evaluate the builtin in a constant expression)
    constexpr double f5 = 0x1.80bb4409e541bp+1;
#if !defined(__CUDACC__)
    static_assert(__builtin_log10(1013.246) == f5, "log10(1013.246) as gfortran / GCC fold it");
#endif
    (void)ps;
    const double f = f1 + f2 + f3 + f4 + f5;
    es = (libm::pow(10.0, f)) * 100.0;
    eswtr = es;
    if (t >= tmelt || itype == 0) {  // CS:3063 (go to 20)
      itype = itypo;
      return;
    }
  }
  // 10 continue (CS:3065-3083)
  const double t0 = tmelt;
  const double term1 = 2.01889049 / (t0 / t);
  const double term2 = 3.56654 * libm::log(t0 / t);
  const double term3 = 20.947031 * (t0 / t);
  es = 575.185606e10 * libm::exp(-(term1 + term2 + term3));
  if (!(t < (tmelt - tr))) {
    const double weight = sel_lt((tmelt - t) / tr, 1.0);  // min((tmelt - t)/tr, 1.0_r8)
    es = weight * es + (1.0 - weight) * eswtr;
  }
  itype = itypo;  // 20 continue
}

// CS:3091-3107
CPPMPAS_HD double CamTables::estblf(double td) const {
  const double e = sel_gt(sel_lt(td, tmax), tmin);  // max(min(td,tmax),tmin)
  const int i = int(e - tmin) + 1;
  const double ai = std::trunc(e - tmin);  // aint
  return (tmin + ai - e + 1.) * estbl[i - 1] - (tmin + ai - e) * estbl[i];
}

// CS:2391-2435
double exp_interpol(const double* x, const double* f, double y, int n) {
  int k;
  if (y <= x[0]) {
    k = 1;
  } else if (y >= x[n - 1]) {
    k = n - 1;
  } else {
    k = 1;
    while (y > x[k] && k < n) k = k + 1;  // x(k+1)
  }
  const double a = (libm::log(f[k] / f[k - 1])) / (x[k] - x[k - 1]);
  return f[k - 1] * libm::exp(a * (y - x[k - 1]));
}

// CS:2437-2481
double lin_interpol(const double* x, const double* f, double y, int n) {
  int k;
  if (y <= x[0]) {
    k = 1;
  } else if (y >= x[n - 1]) {
    k = n - 1;
  } else {
    k = 1;
    while (y > x[k] && k < n) k = k + 1;
  }
  const double a = (f[k] - f[k - 1]) / (x[k] - x[k - 1]);
  return f[k - 1] + a * (y - x[k - 1]);
}

namespace {

// A big-endian Fortran unformatted sequential file (MPAS's build: -fconvert=big-endian), one record per READ
struct BeRecords {
  std::ifstream f;
  std::string name;
  BeRecords(const std::string& path, const std::string& fatal) : f(path, std::ios::binary), name(path) {
    if (!f) throw Error(fatal);  // physics_error_fatal (CI:346-351, 614-619)
  }
  static std::uint32_t be32(const unsigned char* b) {
    return (std::uint32_t(b[0]) << 24) | (std::uint32_t(b[1]) << 16) | (std::uint32_t(b[2]) << 8) | b[3];
  }
  void read(double* a, std::size_t n) {
    unsigned char m[4];
    if (!f.read(reinterpret_cast<char*>(m), 4) || be32(m) != n * 8)
      throw Error("camradinit: " + name + ": a record is not " + std::to_string(n) + " doubles");
    std::vector<unsigned char> b(n * 8);
    if (!f.read(reinterpret_cast<char*>(b.data()), std::streamsize(b.size()))) throw Error("camradinit: " + name + ": short record");
    for (std::size_t i = 0; i < n; ++i) {
      std::uint64_t u = 0;
      for (int c = 0; c < 8; ++c) u = (u << 8) | b[i * 8 + c];
      std::memcpy(&a[i], &u, 8);
    }
    if (!f.read(reinterpret_cast<char*>(m), 4) || be32(m) != n * 8)
      throw Error("camradinit: " + name + ": record end marker");
  }
};

}  // namespace

void camradinit_tables(const std::string& dir, CamTables& t, CamTableStore& store) {
  for (int i = 0; i < 95; ++i) t.retab[i] = retab[i];
  // camradinit (CI:70-136)
  const double pstd = 101325.0;
  t.mwdry = 28.966;
  t.mwco2 = 44.;
  t.mwh2o = 18.016;
  t.mwch4 = 16.;
  t.mwn2o = 44.;
  t.mwf11 = 136.;
  t.mwf12 = 120.;
  t.cappa = R_d / cp;
  t.rair = R_d;
  t.tmelt = 273.16;
  t.r_universal = 6.02214e26 * stbolt;
  t.latvap = 2.501e6;
  t.latice = 3.336e5;
  t.zvir = R_v / R_d - 1.;
  const double rh2o = R_v;
  const double cpair_si = cp;  // camradinit's local cpair (CI:128), passed to esinti
  t.epsqs = ep_2;
  t.ixcldliq = 2;
  t.ixcldice = 3;

  // radini(dminfo, gravity, cp, ep_2, stbolt, pstd*10.0) (CI:156-249)
  {
    const double gravx = gravity, cpairx = cp, epsilox = ep_2, stebolx = stbolt, pstdx = pstd * 10.0;
    t.gravit = 100. * gravx;
    t.rga = 1. / t.gravit;
    t.gravmks = gravx;
    t.cpair = 1.e4 * cpairx;
    t.epsilo = epsilox;
    t.sslp = 1.013250e6;
    t.stebol = 1.e3 * stebolx;
    t.rgsslp = 0.5 / (t.gravit * t.sslp);
    t.dpfo3 = 2.5e-3;
    t.dpfco2 = 5.0e-3;
    t.dayspy = 365.;
    t.pie = 4. * libm::atan(1.);
    const double v0 = 22.4136, p0 = 0.1 * t.sslp, amd = 28.9644, goz = gravx;
    t.cplos = v0 / (amd * goz) * 100.0;
    t.cplol = v0 / (amd * goz * p0) * 0.5 * 100.0;
    t.ntoplw = 1;

    // radaeini(dminfo, pstdx, mwdry, mwco2) (CI:252-390)
    t.p0 = pstdx;
    t.amd = t.mwdry;
    t.amco2 = t.mwco2;
    t.c16 = coefj[0][2] / coefj[0][1];
    t.c17 = coefk[0][2] / coefk[0][1];
    t.c26 = coefj[1][2] / coefj[1][1];
    t.c27 = coefk[1][2] / coefk[1][1];
    t.c28 = .5;
    t.c29 = .002053;
    t.c30 = .1;
    t.c31 = 3.0e-5;
    t.fwcoef = .1;
    t.fwc1 = .30;
    t.fwc2 = 4.5;
    t.fc1 = 2.6;
    const std::size_t n5 = n_h2o;
    BeRecords abs(dir + "/CAM_ABS_DATA.DBL", "module_ra_cam: error reading CAM_ABS_DATA (CAM_ABS_DATA.DBL)");
    store.h2o.assign(7 * n5, 0.0);
    const double** h2o[7] = {&t.ah2onw, &t.eh2onw, &t.ah2ow, &t.cn_ah2ow, &t.cn_eh2ow, &t.ln_ah2ow, &t.ln_eh2ow};
    for (int a = 0; a < 7; ++a) {
      double* d = store.h2o.data() + std::size_t(a) * n5;
      abs.read(d, n5);
      *h2o[a] = d;
    }
    const int tmin = int(__builtin_lround(min_tp_h2o)), tmax = int(__builtin_lround(max_tp_h2o)) + 1;  // nint
    int itype = 0;
    for (int tt = tmin; tt <= tmax; ++tt) {
      const double tdbl = tt;
      gffgch(tdbl, t.estblh2o[tt - tmin], itype, t.tmelt);
    }
    (void)epsilox;
  }

  // esinti(epsqs, latvap, latice, rh2o, cpair, tmelt) -> gestbl (CS:2780-2962)
  {
    const double tmn = 173.16, tmx = 375.16, trice = 20.00;
    const bool ip = true;
    t.tmin = tmn;
    t.tmax = tmx;
    const double ttrice = trice;
    (void)rh2o;
    (void)cpair_si;
    const int lentbl = int(t.tmax - t.tmin + 2.000001);
    if (lentbl > plenest) throw Error("GESTBL: TMAX AND TMIN REQUIRE A LARGER DIMENSION OF ESTBL");
    int itype;
    if (ip) {
      if (ttrice != 0.0) {
        itype = int(-ttrice);
      } else {
        itype = 1;
      }
    } else {
      itype = 0;
    }
    double tt = t.tmin - 1.0;
    for (int n = 1; n <= lentbl; ++n) {
      tt = tt + 1.0;
      gffgch(tt, t.estbl[n - 1], itype, t.tmelt);
    }
    for (int n = lentbl + 1; n <= plenest; ++n) t.estbl[n - 1] = -99999.0;
    t.pcf[0] = 5.04469588506e-01;
    t.pcf[1] = -5.47288442819e+00;
    t.pcf[2] = -3.67471858735e-01;
    t.pcf[3] = -8.95963532403e-03;
    t.pcf[4] = -7.78053686625e-05;
  }

  // aer_optics_initialize (CI:557-736)
  {
    constexpr int irh = 8;
    const double wgt_sscm = 6.0 / 7.0;
    double rh_opac[irh], dummy[nspint];
    std::vector<double> ksul_opac(irh * nspint), wsul_opac(irh * nspint), gsul_opac(irh * nspint),
        kssam_opac(irh * nspint), wssam_opac(irh * nspint), gssam_opac(irh * nspint), ksscm_opac(irh * nspint),
        wsscm_opac(irh * nspint), gsscm_opac(irh * nspint), kcphil_opac(irh * nspint), wcphil_opac(irh * nspint),
        gcphil_opac(irh * nspint), ksslt_opac(irh * nspint), wsslt_opac(irh * nspint), gsslt_opac(irh * nspint);
    BeRecords aer(dir + "/CAM_AEROPT_DATA.DBL", "module_ra_cam: error reading CAM_AEROPT_DATA (CAM_AEROPT_DATA.DBL)");
    aer.read(dummy, nspint);
    aer.read(rh_opac, irh);
    for (std::vector<double>* a : {&ksul_opac, &wsul_opac, &gsul_opac, &kssam_opac, &wssam_opac, &gssam_opac,
                                   &ksscm_opac, &wsscm_opac, &gsscm_opac, &kcphil_opac, &wcphil_opac, &gcphil_opac})
      aer.read(a->data(), a->size());
    aer.read(t.kcb, nspint);
    aer.read(t.wcb, nspint);
    aer.read(t.gcb, nspint);
    aer.read(&t.kdst[0][0], std::size_t(ndstsz) * nspint);
    aer.read(&t.wdst[0][0], std::size_t(ndstsz) * nspint);
    aer.read(&t.gdst[0][0], std::size_t(ndstsz) * nspint);
    aer.read(t.kbg, nspint);
    aer.read(t.wbg, nspint);
    aer.read(t.gbg, nspint);
    aer.read(t.kvolc, nspint);
    aer.read(t.wvolc, nspint);
    aer.read(t.gvolc, nspint);
    // CI:684-692 (element by element, (irh, nspint) in Fortran order)
    for (int e = 0; e < irh * nspint; ++e)
      ksslt_opac[e] = (1.0 - wgt_sscm) * kssam_opac[e] + wgt_sscm * ksscm_opac[e];
    for (int e = 0; e < irh * nspint; ++e)
      wsslt_opac[e] = ((1.0 - wgt_sscm) * kssam_opac[e] * wssam_opac[e] + wgt_sscm * ksscm_opac[e] * wsscm_opac[e]) /
                      ksslt_opac[e];
    for (int e = 0; e < irh * nspint; ++e)
      gsslt_opac[e] = ((1.0 - wgt_sscm) * kssam_opac[e] * wssam_opac[e] * gssam_opac[e] +
                       wgt_sscm * ksscm_opac[e] * wsscm_opac[e] * gsscm_opac[e]) /
                      (ksslt_opac[e] * wsslt_opac[e]);
    for (int i = 1; i <= nspint; ++i) {  // CI:694-698
      t.kcphob[i - 1] = kcphil_opac[0 + irh * (i - 1)];
      t.wcphob[i - 1] = wcphil_opac[0 + irh * (i - 1)];
      t.gcphob[i - 1] = gcphil_opac[0 + irh * (i - 1)];
    }
    store.opt.assign(9 * n_opt, 0.0);
    double* const ksul = store.opt.data();
    double* const wsul = ksul + n_opt;
    double* const gsul = wsul + n_opt;
    double* const ksslt = gsul + n_opt;
    double* const wsslt = ksslt + n_opt;
    double* const gsslt = wsslt + n_opt;
    double* const kcphil = gsslt + n_opt;
    double* const wcphil = kcphil + n_opt;
    double* const gcphil = wcphil + n_opt;
    t.ksul = ksul;
    t.wsul = wsul;
    t.gsul = gsul;
    t.ksslt = ksslt;
    t.wsslt = wsslt;
    t.gsslt = gsslt;
    t.kcphil = kcphil;
    t.wcphil = wcphil;
    t.gcphil = gcphil;
    const int nbnd = nspint;
    double tmp[irh];
    // the argument f(:) of exp_interpol / lin_interpol: the array temporary opac(:,kbnd) / opac(1,kbnd)
    auto ratio = [&](const std::vector<double>& o, int kbnd) {
      for (int r = 0; r < irh; ++r) tmp[r] = o[r + irh * (kbnd - 1)] / o[0 + irh * (kbnd - 1)];
      return static_cast<const double*>(tmp);
    };
    auto first = [&](const std::vector<double>& o, int kbnd) { return o[0 + irh * (kbnd - 1)]; };
    for (int krh = 1; krh <= nrh; ++krh) {  // CI:701-732
      const double rh = 1.0 / nrh * (krh - 1);
      for (int kbnd = 1; kbnd <= nbnd; ++kbnd) {
        const std::size_t e = std::size_t(krh - 1) + std::size_t(nrh) * (kbnd - 1);
        ksul[e] = exp_interpol(rh_opac, ratio(ksul_opac, kbnd), rh, irh) * first(ksul_opac, kbnd);
        wsul[e] = lin_interpol(rh_opac, ratio(wsul_opac, kbnd), rh, irh) * first(wsul_opac, kbnd);
        gsul[e] = lin_interpol(rh_opac, ratio(gsul_opac, kbnd), rh, irh) * first(gsul_opac, kbnd);
        ksslt[e] = exp_interpol(rh_opac, ratio(ksslt_opac, kbnd), rh, irh) * first(ksslt_opac, kbnd);
        wsslt[e] = lin_interpol(rh_opac, ratio(wsslt_opac, kbnd), rh, irh) * first(wsslt_opac, kbnd);
        gsslt[e] = lin_interpol(rh_opac, ratio(gsslt_opac, kbnd), rh, irh) * first(gsslt_opac, kbnd);
        kcphil[e] = exp_interpol(rh_opac, ratio(kcphil_opac, kbnd), rh, irh) * first(kcphil_opac, kbnd);
        wcphil[e] = lin_interpol(rh_opac, ratio(wcphil_opac, kbnd), rh, irh) * first(wcphil_opac, kbnd);
        gcphil[e] = lin_interpol(rh_opac, ratio(gcphil_opac, kbnd), rh, irh) * first(gcphil_opac, kbnd);
      }
    }
  }
}

}  // namespace cppmpas::phys::cam
