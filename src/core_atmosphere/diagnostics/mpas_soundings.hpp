// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// mpas_soundings.F (SD), statement by statement: soundings_setup (SD:51-213), soundings_compute (SD:228-330),
// nearest_cell (SD:364-403), sphere_distance (SD:410-420) and rslf (SD:433-462), with the text MPAS's gfortran
// formatted writes put in each sounding file, byte for byte (gfortran 14.2 libgfortran, as the reference build).
//
// The stations come from sounding_locations.txt in MPAS's run directory: SD:149-158 counts the lines with a
// list-directed read of (latitude, longitude, name), SD:191-196 reads each line as a string of StrKIND = 512
// characters and then reads the three values from it. read_sounding_locations takes the part of list-directed
// input whose result is the same in both passes and refuses every other spelling with an Error:
//  * a line holds, separated by blanks, tabs or one comma, a latitude, a longitude and a name, and anything after the
//    name (SD:151 and SD:196 read three values and ignore the rest of the record);
//  * the reals: [sign] digits [. digits] [exponent with e, E, d, D, q or Q, or a signed exponent without a letter],
//    converted as gfortran converts them (strtod: the nearest double, -0.0 kept);
//  * the name: an undelimited word, or one in apostrophes or quotation marks (a doubled delimiter is one character
//    of the name), at most 10 characters after trim (soundings_compute writes it into character(len=10) stid,
//    SD:279: a longer one stops MPAS with an end-of-record error), not empty, without '/';
//  * trailing blank lines are skipped (the count's read meets the end of the file).
// Refused, because MPAS's two passes would disagree or MPAS would stop: a blank line before a station, a line with
// fewer than three values (the count's read continues on the next line), null values, repeat counts, a slash, a
// quoted name that does not end on its line, a carriage return, a line longer than 512 characters, a value gfortran
// rejects (MPAS stops counting there: a hard error here), NaN and infinities.
#include <string>
#include <vector>

#include "core/field.hpp"
#include "core/precision.hpp"

namespace cppmpas::diag::snd {

struct Station {
  real lat = 0, lon = 0;  // degrees, as read (stationLats, stationLons)
  std::string name;       // trim(stationNames(i))
};

// SD:149-196: the stations of sounding_locations.txt's text; `where` names the file in errors. An empty list when the
// file holds no station (SD:161-167: no soundings).
std::vector<Station> read_sounding_locations(const std::string& text, const std::string& where);

// gfortran's Fw.d output edit of a real(8) (write_float.def: the decimal digits of the exact binary value rounded to
// nearest, ties to even, by glibc's printf; '-' for a negative value, -0.0 and a negative value that rounds to zero
// included (-fsign-zero, the default); the optional leading zero dropped when the field is full; w asterisks when
// the value does not fit; NaN and Infinity right-justified)
std::string fortran_f(double v, int w, int d);
// gfortran's Iw.m output edit of a nonnegative integer: at least m digits, right-justified in w; w asterisks when
// it does not fit
std::string fortran_i(long long v, int w, int m);

// SD:410-420 sphere_distance
real sphere_distance(real lat1, real lon1, real lat2, real lon2, real radius);
// SD:364-403 nearest_cell (1-based cells, MPAS's local order)
int nearest_cell(real target_lat, real target_lon, int start_cell, int nCells, const FArray<int>& nEdgesOnCell,
                 const FArray<int>& cellsOnCell, const FArray<real>& latCell, const FArray<real>& lonCell);
// SD:433-462 RSLF(P, T)
real rslf(real p, real t);

// One line of a sounding (SD:288-317) from the cell's values at level k.
struct Level {
  real pres, hght, tmpc, tdpc, dir, spd;
};
Level sounding_level(real theta_m, real qv, real exner, real pressure_base, real pressure_p, real uzonal, real umerid,
                     real zgrid_k, real zgrid_kp1);
// SD:281-317: the file's text for the time YYYY-MM-DD_hh:mm:ss
std::string sounding_text(const Station& s, const std::string& now, const std::vector<Level>& levels);
// SD:275: trim(name)//'.'//YYYYMMDDhhmm//'.snd'
std::string sounding_file_name(const Station& s, const std::string& now);

}  // namespace cppmpas::diag::snd
