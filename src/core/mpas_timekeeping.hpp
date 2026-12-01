// SPDX-License-Identifier: GPL-3.0-or-later
// The calendar of MPAS's clock (framework/mpas_timekeeping.F over external/esmf_time_f90, config_calendar_type =
// 'gregorian', the only calendar with a verified port): time stamps "YYYY-MM-DD_hh:mm:ss" as mpas_get_time's
// dateTimeString writes them, the gregorian leap-year rule, date arithmetic, the day of the year, and the
// restart_timestamp file. Every date computation of CPPMPAS goes through here (the clock's xtime and alarms, the
// output and lbc file names, the physics' julian day).
#pragma once

#include <string>

namespace cppmpas {

// ESMF_CalendarMod.F90:475-499 isleap, ESMF_CALKIND_GREGORIAN: every 4th year, except every 100th, except every 400th
// (year 0 is a leap year)
bool is_leap_year(int year);
// ESMF_CalendarMod.F90:349-365 ndaysinmonth (mday / mdayleap, :52-55)
int days_in_month(int year, int month);

// A time stamp exactly "YYYY-MM-DD_hh:mm:ss" (ASCII digits, no sign or blank) whose fields are a gregorian date and a
// time of day: the form of every time CPPMPAS's clock takes (mpas_set_time's dateTimeString without a fraction of a
// second; other spellings and out-of-range fields, which ESMF_TimeSet normalises or refuses, have no verified port).
bool is_time_stamp(const std::string& ts);

// ts + seconds (seconds >= 0, at most 9999 years; the result must stay before the year 10000): the clock's time after
// a whole number of seconds (ESMF_TimeInc). Errors name the reason.
std::string add_seconds(const std::string& timestamp, long long seconds);
// Seconds from time stamp a to time stamp b (b - a, negative when b is earlier)
long long seconds_between(const std::string& a, const std::string& b);
// mpas_get_time(..., DoY=) (mpas_timekeeping.F:1321, ESMF_TimeGet dayOfYear): 1 on January 1, 61 on March 1 of a leap
// year
int day_of_year(const std::string& ts);

// atm_simulation_clock_init with config_start_time = 'file' (mpas_atm_core.F:329-334): the start time read from the
// restart_timestamp file, "open(..., form='formatted', status='old'); read(iounit,*) startTimeStamp", a list-directed
// read of one character value. Only the form atm_core_run writes (:893-902, a list-directed write: a blank, the time
// stamp, the end of the record) is handled: leading blanks, a valid time stamp, then blanks and the end of the line;
// anything else (a missing file, quotes, separators, other text) is an error.
std::string read_restart_timestamp(const std::string& path);

}  // namespace cppmpas
