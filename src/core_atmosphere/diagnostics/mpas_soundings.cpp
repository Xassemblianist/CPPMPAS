// SPDX-License-Identifier: GPL-3.0-or-later
// mpas_soundings.F (SD): see mpas_soundings.hpp.
//
// The reference executable's object code (objdump -d of bin/atmosphere_model, __mpas_soundings_MOD_soundings_setup
// and _compute): nearest_cell and sphere_distance are inlined into soundings_setup and call the scalar sin, cos and
// asin (0x2558aa..0x255a03; cos(target_lat) once per distance); soundings_compute's level loop calls the scalar log
// and acos (0x254ae9, 0x254c1e): nothing is vectorised (the loop writes a record per level). No FMA (no -march).
// gfortran's MIN / MAX are minsd / maxsd (0x254a16, 0x254ad9, 0x254ae1): sel_lt / sel_gt.
#include "core_atmosphere/diagnostics/mpas_soundings.hpp"

#include <locale.h>
#include <sys/stat.h>

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "core_atmosphere/atm_dycore.hpp"
#include "core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp"
#include "io/mpas_streams.hpp"
#include "physics/mpas_atmphys_constants.hpp"

namespace cppmpas::diag {

namespace snd {

namespace {

// SD:33 pi_const = 2.0_RKIND * asin(1.0_RKIND): gfortran folds it to the double nearest pi
constexpr real pi_const = 3.141592653589793;

bool blank(char c) { return c == ' ' || c == '\t'; }

// the "C" locale: the reals are read and written with a '.' whatever locale a library caller set (as
// namelist.cpp's c_strtod)
locale_t c_locale() {
  static const locale_t c = newlocale(LC_ALL_MASK, "C", static_cast<locale_t>(nullptr));
  if (c == static_cast<locale_t>(nullptr)) throw Error("soundings: cannot create the \"C\" locale");
  return c;
}

// a real of list-directed input as gfortran's read_real takes it (digits, '.', an exponent letter e E d D q Q or a
// signed exponent without one), converted as its convert_real does (strtod); false when the token is not of that form
bool fortran_real(const std::string& t, real& out) {
  std::size_t i = 0;
  std::string c;  // the C spelling for strtod
  if (i < t.size() && (t[i] == '+' || t[i] == '-')) {
    if (t[i] == '-') c += '-';
    ++i;
  }
  std::size_t digits = 0;
  while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) c += t[i++], ++digits;
  if (i < t.size() && t[i] == '.') {
    c += t[i++];
    while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) c += t[i++], ++digits;
  }
  if (digits == 0) return false;
  if (i < t.size()) {
    const char e = t[i];
    if (e == 'e' || e == 'E' || e == 'd' || e == 'D' || e == 'q' || e == 'Q') {
      ++i;
    } else if (e != '+' && e != '-') {
      return false;
    }
    c += 'e';
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) c += t[i++];
    std::size_t ed = 0;
    while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) c += t[i++], ++ed;
    if (ed == 0) return false;
  }
  if (i != t.size()) return false;
  char* end = nullptr;
  out = strtod_l(c.c_str(), &end, c_locale());
  return end == c.c_str() + c.size() && std::isfinite(out);
}

}  // namespace

std::vector<Station> read_sounding_locations(const std::string& text, const std::string& where) {
  std::vector<std::string> lines;
  {
    std::size_t b = 0;
    while (b < text.size()) {
      std::size_t e = text.find('\n', b);
      if (e == std::string::npos) e = text.size();
      lines.push_back(text.substr(b, e - b));
      b = e + 1;
    }
  }
  auto is_blank = [](const std::string& l) {
    for (char c : l)
      if (!blank(c)) return false;
    return true;
  };
  std::size_t last = lines.size();  // one past the last line that is not blank
  while (last > 0 && is_blank(lines[last - 1])) --last;
  std::vector<Station> out;
  for (std::size_t n = 0; n < last; ++n) {
    const std::string& l = lines[n];
    const std::string at = where + ":" + std::to_string(n + 1) + ": ";
    auto no = [&](const std::string& why) {
      throw Error(at + why + " (mpas_soundings.F:149-196 reads this line differently in its two passes, or stops; "
                  "not ported)");
    };
    if (l.find('\r') != std::string::npos) no("a carriage return");
    if (l.size() > 512) no("a line longer than StrKIND = 512 characters");
    if (l.find('/') != std::string::npos) no("a slash");
    if (is_blank(l)) no("a blank line before a station");
    std::size_t i = 0;
    auto skip = [&] {
      while (i < l.size() && blank(l[i])) ++i;
    };
    // a value separator after a value: blanks, at most one comma, blanks
    auto separator = [&] {
      skip();
      if (i < l.size() && l[i] == ',') {
        ++i;
        skip();
        if (i < l.size() && l[i] == ',') no("a null value (two commas)");
      }
    };
    auto token = [&] {
      const std::size_t b = i;
      while (i < l.size() && !blank(l[i]) && l[i] != ',') ++i;
      return l.substr(b, i - b);
    };
    Station s;
    skip();
    if (i < l.size() && l[i] == ',') no("a null value");
    for (real* v : {&s.lat, &s.lon}) {
      if (i >= l.size()) no("fewer than three values");
      const std::string t = token();
      if (t.find('*') != std::string::npos) no("a repeat count");
      if (!fortran_real(t, *v)) no("'" + t + "' is not a real of the ported form");
      separator();
    }
    if (i >= l.size()) no("fewer than three values");
    std::string name;
    if (l[i] == '\'' || l[i] == '"') {
      const char q = l[i++];
      for (;;) {
        if (i >= l.size()) no("a quoted name that does not end on its line");
        if (l[i] == q) {
          if (i + 1 < l.size() && l[i + 1] == q) {
            name += q;
            i += 2;
            continue;
          }
          ++i;
          break;
        }
        name += l[i++];
      }
      if (i < l.size() && !blank(l[i]) && l[i] != ',') no("a character after the closing delimiter of the name");
    } else {
      name = token();
      std::size_t d = 0;
      while (d < name.size() && std::isdigit(static_cast<unsigned char>(name[d]))) ++d;
      if (d > 0 && d < name.size() && name[d] == '*') no("a repeat count");
    }
    // SD:275, 279: trim(stationNames(iStn)) (trailing blanks)
    while (!name.empty() && name.back() == ' ') name.pop_back();
    if (name.empty()) no("an empty station name");
    if (name.size() > 10)
      no("the station name '" + name + "' is longer than 10 characters (MPAS writes it into character(len=10) stid, "
         "mpas_soundings.F:279, and stops with an end-of-record error)");
    if (name.find('\0') != std::string::npos) no("a NUL character in the station name");
    s.name = name;
    out.push_back(s);
  }
  return out;
}

std::string fortran_f(double v, int w, int d) {
  std::string s;
  if (std::isnan(v)) {
    s = "NaN";
  } else if (std::isinf(v)) {
    s = v > 0 ? (w >= 8 ? "Infinity" : "Inf") : (w >= 9 ? "-Infinity" : "-Inf");
  } else {
    char buf[512];
    const locale_t old = uselocale(c_locale());
    std::snprintf(buf, sizeof buf, "%.*f", d, v);
    uselocale(old);
    s = buf;
    if (static_cast<int>(s.size()) > w) {  // the optional zero before the decimal point
      if (s.compare(0, 2, "0.") == 0)
        s.erase(0, 1);
      else if (s.compare(0, 3, "-0.") == 0)
        s.erase(1, 1);
    }
  }
  if (static_cast<int>(s.size()) > w) return std::string(static_cast<std::size_t>(w), '*');
  return std::string(static_cast<std::size_t>(w) - s.size(), ' ') + s;
}

std::string fortran_i(long long v, int w, int m) {
  std::string s = std::to_string(v < 0 ? -v : v);
  if (static_cast<int>(s.size()) < m) s.insert(0, static_cast<std::size_t>(m) - s.size(), '0');
  if (v < 0) s.insert(0, 1, '-');
  if (static_cast<int>(s.size()) > w) return std::string(static_cast<std::size_t>(w), '*');
  return std::string(static_cast<std::size_t>(w) - s.size(), ' ') + s;
}

real sphere_distance(real lat1, real lon1, real lat2, real lon2, real radius) {
  // SD:417-418
  const real s1 = libm::sin(0.5 * (lat2 - lat1)), s2 = libm::sin(0.5 * (lon2 - lon1));
  const real arg1 = std::sqrt(s1 * s1 + libm::cos(lat1) * libm::cos(lat2) * (s2 * s2));
  return 2.0 * radius * libm::asin(arg1);
}

int nearest_cell(real target_lat, real target_lon, int start_cell, int nCells, const FArray<int>& nEdgesOnCell,
                 const FArray<int>& cellsOnCell, const FArray<real>& latCell, const FArray<real>& lonCell) {
  // SD:382-401
  int nearest = start_cell, current = -1;
  while (nearest != current) {
    current = nearest;
    const real current_distance =
        sphere_distance(latCell(current), lonCell(current), target_lat, target_lon, 1.0);
    nearest = current;
    real nearest_distance = current_distance;
    for (int i = 1; i <= nEdgesOnCell(current); ++i) {
      const int iCell = cellsOnCell(i, current);
      if (iCell <= nCells) {
        const real d = sphere_distance(latCell(iCell), lonCell(iCell), target_lat, target_lon, 1.0);
        if (d < nearest_distance) {
          nearest = iCell;
          nearest_distance = d;
        }
      }
    }
  }
  return nearest;
}

real rslf(real p, real t) {
  // SD:438-452
  constexpr real C0 = .611583699E03, C1 = .444606896E02, C2 = .143177157E01, C3 = .264224321E-1,
                 C4 = .299291081E-3, C5 = .203154182E-5, C6 = .702620698E-8, C7 = .379534310E-11,
                 C8 = -.321582393E-13;
  const real x = sel_gt(t - 273.16, -80.);  // MAX(-80., T-273.16): maxsd (0x254a16)
  const real esl = C0 + x * (C1 + x * (C2 + x * (C3 + x * (C4 + x * (C5 + x * (C6 + x * (C7 + x * C8)))))));
  return .622 * esl / (p - esl);
}

Level sounding_level(real theta_m, real qv, real exner, real pressure_base, real pressure_p, real uzonal, real umerid,
                     real zgrid_k, real zgrid_kp1) {
  using physics_constants::rvord;
  Level L{};
  // SD:289-317
  real tmpc = theta_m / (1.0 + rvord * qv) * exner;
  real pres = pressure_base + pressure_p;
  const real qvs = rslf(pres, tmpc);
  const real rh = sel_gt(sel_lt(qv / qvs, real(1.0)), real(1.0e-8));  // max(real(1.0e-8), min(real(1.0), ...)): minsd, maxsd
  const real log_rh = libm::log(rh);
  tmpc = tmpc - 273.15;
  pres = pres * 0.01;
  const real tdpc =
      243.04 * (log_rh + (17.625 * tmpc / (243.04 + tmpc))) / (17.625 - log_rh - ((17.625 * tmpc) / (243.04 + tmpc)));
  const real spd = std::sqrt(uzonal * uzonal + umerid * umerid);
  real dir;
  if (spd == 0.0) {
    dir = 0.0;
  } else {
    dir = libm::acos(-umerid / spd);
    if (uzonal > 0.0) dir = 2.0 * pi_const - dir;
    dir = dir * 180.0 / pi_const;
  }
  L.pres = pres;
  L.hght = 0.5 * (zgrid_k + zgrid_kp1);  // SD:313 average to the layer midpoint
  L.tmpc = tmpc;
  L.tdpc = tdpc;
  L.dir = dir;
  L.spd = spd;
  return L;
}

namespace {

struct Stamp {
  int yyyy, mm, dd, h, m;
};
// mpas_get_time(now, YYYY, MM, DD, H, M) of a YYYY-MM-DD_hh:mm:ss time (SD:256)
Stamp stamp_of(const std::string& now) {
  if (now.size() < 16) throw Error("soundings: bad time '" + now + "'");
  return {std::stoi(now.substr(0, 4)), std::stoi(now.substr(5, 2)), std::stoi(now.substr(8, 2)),
          std::stoi(now.substr(11, 2)), std::stoi(now.substr(14, 2))};
}

}  // namespace

std::string sounding_file_name(const Station& s, const std::string& now) {
  // SD:275 write(fname,'(a,i4.4,i2.2,i2.2,i2.2,i2.2,a)') trim(stationNames(iStn))//'.', yyyy, mm, dd, h, m, '.snd'
  const Stamp t = stamp_of(now);
  return s.name + "." + fortran_i(t.yyyy, 4, 4) + fortran_i(t.mm, 2, 2) + fortran_i(t.dd, 2, 2) +
         fortran_i(t.h, 2, 2) + fortran_i(t.m, 2, 2) + ".snd";
}

std::string sounding_text(const Station& s, const std::string& now, const std::vector<Level>& levels) {
  const Stamp t = stamp_of(now);
  std::string stid = s.name;  // SD:279 write(stid,'(a)'): blank-padded to character(len=10)
  stid.resize(10, ' ');
  std::string o;
  o += "  SNPARM = PRES;HGHT;TMPC;DWPC;DRCT;SPED;\n";  // SD:281
  o += "\n";                                           // SD:282
  // SD:283 (a,i2.2,i2.2,i2.2,a,i2.2,i2.2)
  o += " STID = " + stid + "  STNM = 99999       TIME = " + fortran_i(t.yyyy % 100, 2, 2) + fortran_i(t.mm, 2, 2) +
       fortran_i(t.dd, 2, 2) + "/" + fortran_i(t.h, 2, 2) + fortran_i(t.m, 2, 2) + "\n";
  // SD:284 (a,f6.2,a,f7.2,a)
  o += " SLAT = " + fortran_f(s.lat, 6, 2) + "      SLON = " + fortran_f(s.lon, 7, 2) + "     SELV =    -999\n";
  o += "\n";                                                            // SD:285
  o += "      PRES      HGHT     TMPC     DWPC     DRCT     SPED\n";  // SD:286
  for (const Level& L : levels)  // SD:311 (f10.2,f10.2,f9.2,f9.2,f9.2,f9.2)
    o += fortran_f(L.pres, 10, 2) + fortran_f(L.hght, 10, 2) + fortran_f(L.tmpc, 9, 2) + fortran_f(L.tdpc, 9, 2) +
         fortran_f(L.dir, 9, 2) + fortran_f(L.spd, 9, 2) + "\n";
  return o;
}

}  // namespace snd

void soundings_setup(DiagnosticsContext& c, const std::string& config_sounding_interval) {
  // SD:116-118: 'none' (trim, compared as written): no soundings
  if (config_sounding_interval == "none") return;
  if (!c.clock_s) throw Error("soundings_setup: no clock");
  const std::string path = (c.sounding_dir.empty() ? std::string(".") : c.sounding_dir) + "/sounding_locations.txt";
  auto log = [&](const std::string& l) {
    if (c.log) c.log->push_back(l);
  };
  // SD:120-128: no file, no soundings (MPAS's log line); inquire(exist=) is true for a directory too
  struct stat sb;
  if (stat(path.c_str(), &sb) != 0) {
    log("Sounding location file 'sounding_locations.txt' not found.");
    return;
  }
  // SD:130-132: the alarm, recurring every interval from now (mpas_add_clock_alarm: prevRingTime = now - interval,
  // mpas_timekeeping.F:546-552)
  const long long intv = interval_seconds(config_sounding_interval);
  if (intv <= 0) throw Error("config_sounding_interval = '" + config_sounding_interval + "': not a positive interval");
  c.sounding_interval = intv;
  c.sounding_prev_ring = *c.clock_s - intv;
  // SD:137-147 open(..., status='old', iostat=ierr): an error is logged and there are no soundings
  std::ifstream in(path, std::ios::binary);
  if (!in || S_ISDIR(sb.st_mode)) {
    log("Error opening sounding location file 'sounding_locations.txt'");
    return;
  }
  std::stringstream all;
  all << in.rdbuf();
  c.stations = snd::read_sounding_locations(all.str(), path);
  const int nSoundings = static_cast<int>(c.stations.size());
  if (nSoundings == 0) return;  // SD:161-167
  log("Read " + std::to_string(nSoundings) + " sounding locations from 'sounding_locations.txt'");  // SD:169
  // SD:181-205: the nearest cell of each station, each search starting from the one before (the first from nCells)
  const Mesh& m = *c.mesh;
  const int nCells = m.nCells, nCellsSolve = m.nCellsSolve();
  int nearestCell = nCells;
  c.station_cells.assign(static_cast<std::size_t>(nSoundings), 0);
  c.station_owned.assign(static_cast<std::size_t>(nSoundings), false);
  for (int i = 0; i < nSoundings; ++i) {
    const snd::Station& s = c.stations[static_cast<std::size_t>(i)];
    nearestCell = snd::nearest_cell((s.lat * snd::pi_const / 180.0), (s.lon * snd::pi_const / 180.0), nearestCell,
                                    nCells, m.nEdgesOnCell, m.cellsOnCell, m.latCell, m.lonCell);
    if (nearestCell <= nCellsSolve) {
      c.station_owned[static_cast<std::size_t>(i)] = true;
      c.station_cells[static_cast<std::size_t>(i)] = nearestCell;
    }
  }
  c.soundings_on = true;
}

void soundings_compute(DiagnosticsContext& c) {
  if (!c.soundings_on) return;  // nSoundings = 0: the loop writes nothing; no alarm without the file
  const long long now_s = *c.clock_s;
  // mpas_is_alarm_ringing (mpas_timekeeping.F:876-921): prevRingTime + interval <= now
  if (!(c.sounding_prev_ring + c.sounding_interval <= now_s)) return;
  const std::string now = add_seconds(c.start_time, now_s);
  const Mesh& m = *c.mesh;
  const State& st = *c.state;
  const Diag& dg = *c.diag;
  const int nVertLevels = m.nVertLevels;
  int index_qv = 0;
  for (std::size_t q = 0; q < st.scalar_names.size(); ++q)
    if (st.scalar_names[q] == "qv") index_qv = static_cast<int>(q) + 1;
  if (index_qv == 0) throw Error("soundings_compute: no qv in scalars");
  for (std::size_t iStn = 0; iStn < c.stations.size(); ++iStn) {
    if (!c.station_owned[iStn]) continue;
    const int cell = c.station_cells[iStn];
    std::vector<snd::Level> levels;
    levels.reserve(static_cast<std::size_t>(nVertLevels));
    for (int k = 1; k <= nVertLevels; ++k)
      levels.push_back(snd::sounding_level(st.theta_m(k, cell), st.scalars(index_qv, k, cell), dg.exner(k, cell),
                                           dg.pressure_base(k, cell), dg.pressure_p(k, cell),
                                           dg.uReconstructZonal(k, cell), dg.uReconstructMeridional(k, cell),
                                           m.zgrid(k, cell), m.zgrid(k + 1, cell)));
    const snd::Station& s = c.stations[iStn];
    // SD:277 open(status='replace'), in MPAS's run directory
    const std::string fname = (c.output_dir.empty() ? std::string(".") : c.output_dir) + "/" +
                              snd::sounding_file_name(s, now);
    std::FILE* f = std::fopen(fname.c_str(), "wb");
    if (!f) throw Error("soundings: cannot write " + fname);
    const std::string text = snd::sounding_text(s, now, levels);
    const bool ok = std::fwrite(text.data(), 1, text.size(), f) == text.size();
    if (std::fclose(f) != 0 || !ok) throw Error("soundings: cannot write " + fname);
  }
  // SD:325 MPAS_reset_clock_alarm (mpas_timekeeping.F:925-985): prevRingTime = now - mod(now - prevRingTime, interval)
  c.sounding_prev_ring = now_s - (now_s - c.sounding_prev_ring) % c.sounding_interval;
}

}  // namespace cppmpas::diag
