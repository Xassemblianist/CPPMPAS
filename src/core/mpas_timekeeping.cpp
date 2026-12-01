// SPDX-License-Identifier: GPL-3.0-or-later
#include "core/mpas_timekeeping.hpp"

#include <cstdio>
#include <fstream>
#include <sstream>

#include "core/error.hpp"

namespace cppmpas {

namespace {

// the fields of an "YYYY-MM-DD_hh:mm:ss" stamp in ASCII digits and separators, or false
bool stamp_fields(const std::string& ts, int f[6]) {
  if (ts.size() != 19) return false;
  for (std::size_t i = 0; i < 19; ++i) {
    const char want = i == 4 || i == 7 ? '-' : i == 10 ? '_' : i == 13 || i == 16 ? ':' : '0';
    if (want == '0' ? !(ts[i] >= '0' && ts[i] <= '9') : ts[i] != want) return false;
  }
  const std::size_t pos[6] = {0, 5, 8, 11, 14, 17}, len[6] = {4, 2, 2, 2, 2, 2};
  for (int k = 0; k < 6; ++k) {
    int v = 0;
    for (std::size_t i = pos[k]; i < pos[k] + len[k]; ++i) v = v * 10 + (ts[i] - '0');
    f[k] = v;
  }
  return true;
}

bool valid_fields(const int f[6]) {
  return f[1] >= 1 && f[1] <= 12 && f[2] >= 1 && f[2] <= days_in_month(f[0], f[1]) && f[3] <= 23 && f[4] <= 59 &&
         f[5] <= 59;
}

// days from 0000-03-01 of the proleptic gregorian calendar (the civil-date day count; a year starting in March puts
// the leap day last), for seconds_between
long long day_number(int y, int m, int d) {
  if (m <= 2) --y;
  const long long era = (y >= 0 ? y : y - 399) / 400;
  const long long yoe = y - era * 400;
  const long long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const long long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + doe;
}

void checked_fields(const std::string& ts, int f[6]) {
  if (!stamp_fields(ts, f)) throw Error("time stamp '" + ts + "' is not YYYY-MM-DD_hh:mm:ss");
  if (!valid_fields(f)) throw Error("time stamp '" + ts + "' is not a valid date");
}

}  // namespace

bool is_leap_year(int year) {
  const int lyear = year < 0 ? -year : year;  // :483
  bool leap = false;
  if (lyear % 4 == 0) {
    leap = true;
    if (lyear % 100 == 0) {
      leap = false;
      if (lyear % 400 == 0) leap = true;
    }
  }
  return leap;
}

int days_in_month(int year, int month) {
  static const int mday[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  static const int mdayleap[12] = {31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  if (month < 1 || month > 12) throw Error("days_in_month: month out of range");
  return is_leap_year(year) ? mdayleap[month - 1] : mday[month - 1];
}

bool is_time_stamp(const std::string& ts) {
  int f[6];
  return stamp_fields(ts, f) && valid_fields(f);
}

std::string add_seconds(const std::string& ts, long long seconds) {
  int f[6];
  checked_fields(ts, f);
  if (seconds < 0) throw Error("add_seconds: negative interval");
  // at most 9999 years of 366 days: no overflow, a bounded day loop, and the year stays below 10000 or is refused
  if (seconds > 9999LL * 366 * 86400) throw Error("add_seconds: interval longer than 9999 years");
  int Y = f[0], M = f[1], D = f[2];
  long long t = static_cast<long long>(f[3]) * 3600 + f[4] * 60 + f[5] + seconds % 86400;
  long long days = seconds / 86400 + t / 86400;
  t %= 86400;
  while (days-- > 0) {
    if (++D > days_in_month(Y, M)) {
      D = 1;
      if (++M > 12) {
        M = 1;
        ++Y;
      }
    }
  }
  if (Y > 9999) throw Error("add_seconds: the time is after the year 9999 (YYYY)");
  char buf[32];
  std::snprintf(buf, sizeof buf, "%04d-%02d-%02d_%02d:%02d:%02d", Y, M, D, static_cast<int>(t / 3600),
                static_cast<int>(t / 60 % 60), static_cast<int>(t % 60));
  return buf;
}

long long seconds_between(const std::string& a, const std::string& b) {
  int fa[6], fb[6];
  checked_fields(a, fa);
  checked_fields(b, fb);
  auto s = [](const int f[6]) {
    return day_number(f[0], f[1], f[2]) * 86400 + f[3] * 3600LL + f[4] * 60LL + f[5];
  };
  return s(fb) - s(fa);
}

int day_of_year(const std::string& ts) {
  int f[6];
  checked_fields(ts, f);
  int doy = f[2];
  for (int k = 1; k < f[1]; ++k) doy += days_in_month(f[0], k);
  return doy;
}

std::string read_restart_timestamp(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in)
    throw Error("config_start_time = 'file': cannot open the restart_timestamp file '" + path +
                "' (mpas_atm_core.F:331 opens it with status='old')");
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  const std::string line = text.substr(0, text.find('\n'));
  std::size_t b = line.find_first_not_of(' ');
  std::size_t e = b == std::string::npos ? b : line.find(' ', b);
  const std::string value = b == std::string::npos ? "" : line.substr(b, e == std::string::npos ? e : e - b);
  const bool blanks_after = e == std::string::npos || line.find_first_not_of(' ', e) == std::string::npos;
  if (value.empty() || !blanks_after || !is_time_stamp(value))
    throw Error("config_start_time = 'file': the first line of '" + path +
                "' is not blanks, a YYYY-MM-DD_hh:mm:ss time stamp and blanks, the form atm_core_run writes "
                "(other list-directed input has no verified port)");
  return value;
}

}  // namespace cppmpas
