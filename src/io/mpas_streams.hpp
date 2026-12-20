// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// MPAS's stream manager for the output streams of a run, as atm_core_run drives it (mpas_atm_core.F:625-919):
//  * the streams.atmosphere file (xml_stream_parser.c: <immutable_stream> / <stream> with their attributes, the
//    fields of a <stream> from <var>, <var_array> and <file> lists, read from the directory of the streams file) and
//    the immutable streams' fields from the Registry (Registry.xml:602-925, io/registry.hpp);
//  * a stream is active when it has no packages attribute or one of its packages is active
//    (mpas_stream_manager.F:MPAS_stream_mgr_ringing_alarms / stream % active_stream); a field of a stream is active
//    when its own packages are (mpas_stream_manager.F:3430-3480, the field's isActive);
//  * the output alarm of a stream with an output_interval other than 'none' rings at the start time and every
//    interval after it (mpas_stream_manager.F:604-640, reference_time = the start time); a reset moves it past now;
//  * the file name: filename_template with $Y $M $D $h $m $s of the valid time (mpas_timekeeping.F
//    mpas_expand_string), one file per output time (filename_interval = output_interval, the default of an output
//    stream, mpas_stream_manager.F:550-560).
// One rank, one block. Anything else the stream manager can do (input streams other than the initial 'input' and
// 'restart' reads, clobber modes, precision, reference_time other than the lbc_in stream's, io_type, filename_interval for output streams, output
// at 'initial_only', 'none'-interval streams with active packages that something would write) is an error naming
// the stream and the attribute.
#include <string>
#include <vector>

#include "core/mesh.hpp"
#include "io/registry_pools.hpp"

namespace cppmpas {

struct StreamSpec {
  std::string name;
  bool immutable = false, input = false, output = false;
  std::string filename_template, filename_interval, input_interval = "none", output_interval = "none", packages;
  // reference_time (xml_stream_parser.c:1112, 1291-1296; empty: 'initial_time', the clock's start time): handled for
  // the lbc_in stream only (core_atmosphere/atm_boundaries.hpp setup_lbc_stream); any other stream refuses it
  std::string reference_time;
  std::vector<std::string> fields;  // as listed (var_array names unexpanded); immutable streams: the Registry's
};

// Reads streams.atmosphere (and the <file> lists it names, relative to its directory). only: read that stream alone
// (the others are skipped unchecked, e.g. a reference run's added streams when only the lbc_in stream is needed).
std::vector<StreamSpec> read_streams_file(const std::string& path, const std::string& only = "");

// An MPAS time interval string ("D_hh:mm:ss", "hh:mm:ss", "mm:ss", "ss", optional ".fraction" refused) in seconds.
long long interval_seconds(const std::string& s);

// mpas_expand_string for $Y $M $D $h $m $s; stamp is "YYYY-MM-DD_hh:mm:ss".
std::string expand_filename(const std::string& filename_template, const std::string& stamp);
// the path of an input stream's file: MPAS opens the expanded filename_template as given, relative to the run
// directory or absolute (mpas_stream_manager.F:3697-3714, MPAS_createStream); CPPMPAS's run directory for an input
// stream is dir (the streams file's directory or the --*-dir option), so an absolute name is used as it is
std::string stream_file_path(const std::string& dir, const std::string& name);
// the file name of a stream read from one file (filename_interval 'none': 'surface', the UGWP streams): MPAS expands
// the template all the same (mpas_stream_manager.F:3695-3699, mpas_expand_string: trailing blanks dropped) and opens
// the trimmed name; a $-token (a name that changes with the read time) is refused
std::string untimed_file_name(const std::string& tmpl);
// the package names MPAS-Atmosphere's Registry defines (a stream's other package names are ignored, as MPAS does)
std::vector<std::string> atmosphere_packages();
// an attribute value of a streams file as ezxml decodes it (references, line ends, blanks; mpas_streams.cpp)
std::string ezxml_decode_attribute(std::string value);

struct OutputStream {
  StreamSpec spec;
  bool active = false;
  long long interval = 0;  // seconds
  long long ring = 0;      // the next ring time, seconds after the start
  std::vector<std::string> fields;  // active fields, var_arrays expanded to their active constituents
  bool ringing(long long now) const { return active && interval > 0 && now >= ring; }
  void reset(long long now) {  // mpas_reset_clock_alarm: the next ring time after now
    if (interval > 0)
      while (ring <= now) ring += interval;
  }
};

struct StreamManager {
  std::vector<OutputStream> outputs;
  // UT:79-121 MPAS_field_will_be_written at time now
  bool field_will_be_written(const std::string& field, long long now) const;
  // UT:130-213 mpas_stream_inclusion_count(field, direction=MPAS_STREAM_OUTPUT)
  int output_inclusion_count(const std::string& field) const;
  bool any_ringing(long long now) const;
  const OutputStream* find(const std::string& name) const;
  OutputStream* find(const std::string& name);
};

// The output streams of a run: every stream of the file is checked (an input stream other than 'input' and 'restart'
// that is active with an input interval, or an unsupported attribute, is an error; with surface_input the periodic
// 'surface' stream is allowed, read by SurfaceStream below); scalar_names: the var_array scalars' constituents of the
// run. The restart stream's output alarm is reset at the start (mpas_atm_core.F:667), and with do_restart the
// 'output' and 'diagnostics' alarms too (:669-673).
StreamManager make_stream_manager(const std::vector<StreamSpec>& specs, const ActivePackages& packages,
                                  const std::vector<std::string>& scalar_names, bool do_restart,
                                  bool surface_input = false);

// The 'surface' input stream (Registry.xml:1160-1171: sst and xice, filename_interval 'none') with an input_interval,
// as atm_core_run reads it: when its input alarm rings at the start of a step (it rings at the clock's start time,
// reference_time = the start, and every interval after it; on a restart run the start is the restart time), the
// record of its one file at or before the clock time is read (MPAS_stream_mgr_read, whence=MPAS_STREAM_LATEST_BEFORE,
// mpas_atm_core.F:785-812), then the alarm is reset. Only that definition is handled: a template with $-tokens,
// packages or a filename_interval other than 'none' is an error. An interval that is not a whole multiple of
// config_dt rings at the first step at or after each ring time (RGSSTYE).
struct SurfaceStream {
  StreamSpec spec;
  std::string dir;  // the directory of its file (MPAS's run directory)
  long long interval = 0, ring = 0;
  std::vector<std::string> fields;  // the stream's active fields (sst, xice)
  bool ringing(long long now) const { return interval > 0 && now >= ring; }
  void reset(long long now) {
    while (ring <= now) ring += interval;
  }
};
// MPAS_seekStream with MPAS_STREAM_LATEST_BEFORE over the records' xtime values: the index of the latest record at or
// before now_stamp and less than 10000 days before it (its stamp in when), or -1; an xtime that is not
// YYYY-MM-DD_hh:mm:ss (blank- or NUL-padded) is an error.
long latest_record_before(const std::vector<std::string>& xtimes, const std::string& now_stamp, std::string& when);
// The surface stream of streams_path (its <file> list read from that directory); dir: where its file is (default:
// the directory of streams_path).
SurfaceStream make_surface_stream(const std::string& streams_path, const std::string& dir, const ActivePackages& packages,
                                  long long dt_s);
// Reads the stream's fields from the record at or before now_stamp ("YYYY-MM-DD_hh:mm:ss") into the pools: cells
// 1..nCells, the garbage element unchanged (MPAS reads into the block's arrays). log: MPAS's message.
void read_surface_stream(const SurfaceStream& s, const Mesh& m, RegistryPools& p, const std::string& now_stamp,
                         std::vector<std::string>& log);
// Every read the run will make from the 'surface' stream (mpas_atm_core.F:785-812), checked before step 0 is written
// without changing the stream's alarm or the pools (a missing file, bad xtime, missing record within 10000 days or
// wrong sst/xice variable is refused here, not after step 0).
void check_surface_reads(const SurfaceStream& s, const Mesh& m, const RegistryPools& p, const std::string& start_stamp,
                         long long steps, long long dt_s);

}  // namespace cppmpas
