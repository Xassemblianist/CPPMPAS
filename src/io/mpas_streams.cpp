// SPDX-License-Identifier: GPL-3.0-or-later
// MPAS's stream manager for the output streams of a run: see mpas_streams.hpp.
#include "io/mpas_streams.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

#include "core/error.hpp"
#include "core/mpas_timekeeping.hpp"
#include "core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp"
#include "io/mpas_reader.hpp"
#include "io/netcdf_file.hpp"
#include "io/registry.hpp"

namespace cppmpas {

// the packages of MPAS-Atmosphere's Registry (Registry.xml with Registry_diagnostics.xml and Registry_noahmp.xml;
// unit_inputs pins the list against the MPAS source)
const char* const kAtmospherePackages[] = {
    "bl_mynn_in",     "bl_ysu_in",      "cu_grell_freitas_in", "cu_kain_fritsch_in", "cu_ntiedtke_in",
    "iau",            "jedi_da",        "les",                 "limited_area",       "mp_kessler_in",
    "mp_thompson_aers_in", "mp_thompson_in", "mp_wsm6_in",     "no_invariant_stream", "sfclayer",
    "sf_noahmp_in",   "ugwp_diags_stream", "ugwp_ngw_stream",  "ugwp_orog_stream"};

std::vector<std::string> atmosphere_packages() {
  return std::vector<std::string>(std::begin(kAtmospherePackages), std::end(kAtmospherePackages));
}

// ezxml_decode(s, root->ent, ' ') (ezxml.c:165-224) of an attribute value, as ezxml_parse_str passes every attribute
// of a file without a DTD (ezxml.c:532-533): CR and CR LF become LF; a character reference &#N; or &#xN; (strtol, so
// leading blanks and a sign are taken; 0 or no ';' leaves the '&') becomes its byte (below 0x80) or its UTF-8 bytes; an
// entity reference of the default list (ezxml.c:843-844: lt, gt, quot, apos, amp) becomes its replacement character
// reference, decoded in turn, and any other '&' stays; every isspace character becomes a blank
std::string ezxml_decode_attribute(std::string v) {
  for (std::size_t i = 0; i < v.size(); ++i)  // normalise line endings
    while (i < v.size() && v[i] == '\r') {
      v[i++] = '\n';
      if (i < v.size() && v[i] == '\n') v.erase(i, 1);
    }
  static const char* const kEnt[] = {"lt;", "&#60;", "gt;", "&#62;", "quot;", "&#34;", "apos;", "&#39;", "amp;", "&#38;"};
  std::size_t i = 0;
  while (true) {
    while (i < v.size() && v[i] != '&' && !std::isspace(static_cast<unsigned char>(v[i]))) ++i;
    if (i >= v.size()) break;
    if (v.compare(i, 2, "&#") == 0) {  // a character reference
      const char* p = v.c_str() + i;
      char* e = nullptr;
      const long c = p[2] == 'x' ? std::strtol(p + 3, &e, 16) : std::strtol(p + 2, &e, 10);
      if (!c || *e != ';') {
        ++i;
        continue;
      }
      // above 2^31 - 1 ezxml's UTF-8 shifts (0xFF << (7 - b), c >> (6 * b)) leave their defined range: refused
      if (c > 0x7FFFFFFFL)
        throw Error("streams: the character reference " + v.substr(i, std::size_t(e - p) + 1) +
                    " is above 2^31 - 1 (ezxml's decoding is undefined there)");
      const std::size_t semi = std::size_t(e - v.c_str());
      std::string bytes;
      if (c < 0x80) {
        bytes += static_cast<char>(c);
      } else {  // a multi-byte UTF-8 sequence
        long b = 0;
        for (long d = c; d; d /= 2) ++b;
        b = (b - 2) / 5;
        bytes += static_cast<char>((0xFF << (7 - b)) | (c >> (6 * b)));
        while (b) bytes += static_cast<char>(0x80 | ((c >> (6 * --b)) & 0x3F));
      }
      v.replace(i, semi + 1 - i, bytes);
      i += bytes.size();
    } else if (v[i] == '&') {  // an entity reference
      bool found = false;
      for (std::size_t k = 0; k < std::size(kEnt); k += 2)
        if (v.compare(i + 1, std::strlen(kEnt[k]), kEnt[k]) == 0) {
          v.replace(i, 1 + std::strlen(kEnt[k]), kEnt[k + 1]);  // decoded at i on the next pass
          found = true;
          break;
        }
      if (!found) ++i;
    } else {
      v[i++] = ' ';  // attribute normalisation
    }
  }
  return v;
}

namespace {

std::string slurp(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw Error("streams: cannot read " + path);
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

struct Tag {
  std::string name;
  bool closing = false, self_closing = false;
  std::map<std::string, std::string> attrs;
};

// The tags of the XML file, comments skipped (xml_stream_parser.c reads it with ezxml).
std::vector<Tag> tags_of(const std::string& text, const std::string& path) {
  std::vector<Tag> out;
  std::size_t i = 0;
  while ((i = text.find('<', i)) != std::string::npos) {
    if (text.compare(i, 4, "<!--") == 0) {
      const std::size_t e = text.find("-->", i);
      if (e == std::string::npos) throw Error("streams: unterminated comment in " + path);
      i = e + 3;
      continue;
    }
    if (text.compare(i, 2, "<?") == 0) {
      i = text.find("?>", i);
      if (i == std::string::npos) throw Error("streams: bad declaration in " + path);
      continue;
    }
    // the tag ends at the first '>' outside a quoted attribute value (ezxml.c:522-532 reads a value to its quote)
    std::size_t e = i + 1;
    for (char q = 0; e < text.size(); ++e) {
      if (q) {
        if (text[e] == q) q = 0;
      } else if (text[e] == '"' || text[e] == '\'') {
        q = text[e];
      } else if (text[e] == '>') {
        break;
      }
    }
    if (e >= text.size()) throw Error("streams: unterminated tag in " + path);
    std::string body = text.substr(i + 1, e - i - 1);
    i = e + 1;
    Tag t;
    if (!body.empty() && body[0] == '/') {
      t.closing = true;
      body.erase(0, 1);
    }
    if (!body.empty() && body.back() == '/') {
      t.self_closing = true;
      body.pop_back();
    }
    std::size_t p = 0;
    while (p < body.size() && !std::isspace(static_cast<unsigned char>(body[p]))) ++p;
    t.name = body.substr(0, p);
    while (p < body.size()) {
      while (p < body.size() && std::isspace(static_cast<unsigned char>(body[p]))) ++p;
      if (p >= body.size()) break;
      const std::size_t eq = body.find('=', p);
      if (eq == std::string::npos) throw Error("streams: bad attribute in <" + t.name + "> of " + path);
      std::string key = body.substr(p, eq - p);
      while (!key.empty() && std::isspace(static_cast<unsigned char>(key.back()))) key.pop_back();
      std::size_t q = eq + 1;
      while (q < body.size() && std::isspace(static_cast<unsigned char>(body[q]))) ++q;
      if (q >= body.size() || (body[q] != '"' && body[q] != '\''))
        throw Error("streams: unquoted attribute " + key + " in " + path);
      const char quote = body[q];
      const std::size_t qe = body.find(quote, q + 1);
      if (qe == std::string::npos) throw Error("streams: unterminated attribute " + key + " in " + path);
      const std::string value = ezxml_decode_attribute(body.substr(q + 1, qe - q - 1));
      if (!t.attrs.emplace(key, value).second)
        throw Error("streams: attribute " + key + " given twice in " + path);
      p = qe + 1;
    }
    out.push_back(std::move(t));
  }
  return out;
}

// the field names of a <file> list: one name per line (xml_stream_parser.c:parse_xml_tag_name ... fgets per line,
// blanks trimmed)
std::vector<std::string> read_field_list(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw Error("streams: cannot read the field list " + path);
  std::vector<std::string> out;
  std::string line;
  while (std::getline(f, line)) {
    const auto b = line.find_first_not_of(" \t\r");
    if (b == std::string::npos) continue;
    const auto e = line.find_last_not_of(" \t\r");
    out.push_back(line.substr(b, e - b + 1));
  }
  return out;
}

// a stream's packages attribute: each name strsep gives that the core defines is added to the stream's package pool,
// an unrecognized one only warned about (xml_stream_parser.c:1697-1716, stream_mgr_add_pkg_c); the stream is active
// when one of its recognized packages is, or when it has none (mpas_stream_manager.F stream_active_pkg_check,
// npkgs == 0)
bool any_active(const std::string& packages, const ActivePackages& ap) {
  std::stringstream ss(packages);
  std::string p;
  bool any = false;
  while (std::getline(ss, p, ';')) {
    // stream_mgr_add_pkg_c takes trim(package)//'Active' (mpas_stream_manager.F:6319-6320): trailing blanks (a tab or
    // a line break is one after ezxml's decoding) do not count; leading ones do
    while (!p.empty() && p.back() == ' ') p.pop_back();
    if (!std::count(std::begin(kAtmospherePackages), std::end(kAtmospherePackages), p)) continue;
    any = true;
    if (ap.on.count(p)) return true;
  }
  return !any;
}

}  // namespace

std::vector<StreamSpec> read_streams_file(const std::string& path, const std::string& only) {
  const std::string dir = path.find('/') == std::string::npos ? "." : path.substr(0, path.rfind('/'));
  const auto tags = tags_of(slurp(path), path);
  std::vector<StreamSpec> out;
  StreamSpec* cur = nullptr;
  bool in_streams = false, skipping = false;
  static const std::set<std::string> kKnown = {"name", "type", "filename_template", "filename_interval",
                                               "input_interval", "output_interval", "packages",
                                               "reference_time"};
  for (const auto& t : tags) {
    if (t.name == "streams") {
      in_streams = !t.closing;
      continue;
    }
    if (!in_streams) throw Error("streams: <" + t.name + "> outside <streams> in " + path);
    if (t.name == "immutable_stream" || t.name == "stream") {
      if (t.closing) {
        cur = nullptr;
        skipping = false;
        continue;
      }
      if (!only.empty() && (!t.attrs.count("name") || t.attrs.at("name") != only)) {  // another stream: not read
        skipping = !t.self_closing;
        continue;
      }
      StreamSpec s;
      s.immutable = t.name == "immutable_stream";
      for (const auto& [k, v] : t.attrs)
        if (!kKnown.count(k))
          throw Error("streams: the stream attribute " + k + " (stream '" +
                      (t.attrs.count("name") ? t.attrs.at("name") : "?") + "') has no verified port");
      auto get = [&](const char* k) { return t.attrs.count(k) ? t.attrs.at(k) : std::string(); };
      s.name = get("name");
      if (s.name.empty()) throw Error("streams: a stream without a name in " + path);
      const std::string type = get("type");
      if (type == "input") s.input = true;
      else if (type == "output") s.output = true;
      else if (type == "input;output" || type == "output;input") s.input = s.output = true;
      else if (type != "none") throw Error("streams: stream '" + s.name + "' has type '" + type + "'");
      s.filename_template = get("filename_template");
      s.filename_interval = get("filename_interval");
      if (t.attrs.count("input_interval")) s.input_interval = get("input_interval");
      if (t.attrs.count("output_interval")) s.output_interval = get("output_interval");
      s.packages = get("packages");
      s.reference_time = get("reference_time");
      if (t.attrs.count("reference_time") && s.reference_time.empty())
        throw Error("streams: stream '" + s.name + "' has an empty reference_time");
      if (s.immutable) {
        if (s.name == "input") s.fields = input_stream_vars();
        else if (s.name == "restart") s.fields = restart_stream_vars();
        // the other immutable streams (iau, lbc_in, ugwp_*, da_state) hold Registry fields CPPMPAS does not list;
        // they must be inactive or never ring (checked in make_stream_manager)
      }
      out.push_back(std::move(s));
      cur = t.self_closing ? nullptr : &out.back();
      continue;
    }
    if (t.closing || skipping) continue;
    if (!cur) throw Error("streams: <" + t.name + "> outside a stream in " + path);
    if (cur->immutable) throw Error("streams: immutable stream '" + cur->name + "' lists fields");
    // xml_stream_parser.c:1728-1775 hands every <var>, <var_array> and <file> entry to MPAS_stream_mgr_add_field,
    // which looks the name up among the block's fields (mpas_pool_get_field_info on allFields,
    // mpas_stream_manager.F:883-889): gen_inc.c adds a var_array there under its own name only (:1634), never its
    // constituents, so a constituent named alone (<var name="qv"/>, <var name="sul"/>) is 'Requested field ... not
    // available' and the stream file is rejected (:1757-1761, status 1). The tag does not matter (<var
    // name="scalars"/> is the var_array)
    auto add_field = [&](const std::string& f) {
      if (const RegistryVar* rv = find_registry_var(f); rv && !rv->array.empty())
        throw Error("streams: field '" + f + "' of stream '" + cur->name + "' is a constituent of the var_array '" +
                    rv->array + "': MPAS's stream manager has no field of that name ('Requested field " + f +
                    " not available', mpas_stream_manager.F:883-889) and rejects the streams file");
      cur->fields.push_back(f);
    };
    if (t.name == "var" || t.name == "var_array") {
      if (t.attrs.size() != 1 || !t.attrs.count("name"))
        throw Error("streams: <" + t.name + "> of stream '" + cur->name + "' needs exactly a name");
      add_field(t.attrs.at("name"));
    } else if (t.name == "file") {
      if (t.attrs.size() != 1 || !t.attrs.count("name"))
        throw Error("streams: <file> of stream '" + cur->name + "' needs exactly a name");
      // fopen(varfile) on the name as given: relative to the run directory or absolute (xml_stream_parser.c:1729)
      for (auto& f : read_field_list(stream_file_path(dir, t.attrs.at("name")))) add_field(f);
    } else {
      throw Error("streams: <" + t.name + "> in stream '" + cur->name + "' has no verified port");
    }
  }
  return out;
}

long long interval_seconds(const std::string& s) {
  // mpas_timekeeping.F mpas_set_timeInterval(timeString): [D_]h:m:s, [D_]m:s? -- MPAS reads "DD_hh:mm:ss",
  // "hh:mm:ss", "mm:ss" and "ss" (mpas_timekeeping.F:1435-1520)
  // each part is read with a list-directed integer READ (read(subStrings(i),*), :1531-1559): blanks around the
  // value are skipped, the value ends at a blank, comma or slash and the rest of the part is not read; a part with
  // no value (blank) is a read error and MPAS stops. Negative values and a null value (a leading comma) are refused
  auto num = [&](const std::string& x) {
    const std::size_t b = x.find_first_not_of(" \t");
    const std::size_t e = b == std::string::npos ? b : x.find_first_of(" \t,/", b);
    std::string v = b == std::string::npos ? std::string() : x.substr(b, e == std::string::npos ? e : e - b);
    if (!v.empty() && v[0] == '+') v.erase(0, 1);
    if (v.empty() || v.find_first_not_of("0123456789") != std::string::npos)
      throw Error("time interval '" + s + "' is not of the form [D_]hh:mm:ss");
    // a default INTEGER read: 9 digits stay below its 2^31 - 1 (a longer value stops gfortran or has no run)
    if (v.find_first_not_of('0') != std::string::npos && v.size() - v.find_first_not_of('0') > 9)
      throw Error("time interval '" + s + "': a part above 999999999 has no verified port");
    return std::stoll(v);
  };
  if (s.find('.') != std::string::npos) throw Error("time interval '" + s + "': fractions have no verified port");
  // mpas_split_string trims the string's trailing blanks first (mpas_string_utils.F:49)
  std::string t = s;
  while (!t.empty() && t.back() == ' ') t.pop_back();
  long long days = 0;
  std::string rest = t;
  if (const auto u = t.find('_'); u != std::string::npos) {
    // more than one '_' is an error in MPAS (mpas_set_timeInterval: size(subStrings) /= 2, :1505-1570); a date part
    // with '-' is months and days, or years, months and days (:1513-1530): no run has one
    if (t.find('_', u + 1) != std::string::npos)
      throw Error("time interval '" + s + "' is not of the form [D_]hh:mm:ss (more than one '_')");
    if (t.substr(0, u).find('-') != std::string::npos)
      throw Error("time interval '" + s + "': a date part with '-' (months or years) has no verified port");
    days = num(t.substr(0, u));
    rest = t.substr(u + 1);
  }
  // the parts between the colons, an empty last one included (mpas_split_string, mpas_string_utils.F:60-67, keeps
  // it: "10:00:" has three, the last blank, and mpas_set_timeInterval's read of it fails, mpas_timekeeping.F:1549-1552)
  std::vector<std::string> parts;
  for (std::size_t b = 0;;) {
    const std::size_t c = rest.find(':', b);
    parts.push_back(rest.substr(b, c == std::string::npos ? std::string::npos : c - b));
    if (c == std::string::npos) break;
    b = c + 1;
  }
  if (parts.empty() || parts.size() > 3) throw Error("time interval '" + s + "' is not of the form [D_]hh:mm:ss");
  long long h = 0, m = 0, sec = 0;
  if (parts.size() == 3) {
    h = num(parts[0]);
    m = num(parts[1]);
    sec = num(parts[2]);
  } else if (parts.size() == 2) {
    m = num(parts[0]);
    sec = num(parts[1]);
  } else {
    sec = num(parts[0]);
  }
  return ((days * 24 + h) * 60 + m) * 60 + sec;
}

// mpas_expand_string (mpas_timekeeping.F:2251-2322), character by character over len_trim(inString): a literal is
// stored after the last one (outString(curLen+1:curLen+1)), an expansion is appended to trim(outString), so blanks
// right before a $-token are dropped; a '$' sets the expansion flag, so '$' at the end expands to nothing. The file
// name is used trimmed (trim(temp_filename), mpas_stream_manager.F:3700-3714)
std::string expand_filename(const std::string& tmpl, const std::string& stamp) {
  if (stamp.size() < 19) throw Error("expand_filename: bad time stamp '" + stamp + "'");
  auto rtrim = [](std::string& x) {
    while (!x.empty() && x.back() == ' ') x.pop_back();
  };
  std::string in = tmpl;
  rtrim(in);  // len_trim(inString)
  std::string out;
  bool expand = false;
  for (std::size_t i = 0; i < in.size(); ++i) {
    if (in[i] == '$') {
      expand = true;
      continue;
    }
    if (!expand) {
      out += in[i];
      continue;
    }
    expand = false;
    const char c = in[i];
    rtrim(out);  // outString = trim(outString) // trim(timePart)
    switch (c) {
      case 'Y': out += stamp.substr(0, 4); break;
      case 'M': out += stamp.substr(5, 2); break;
      case 'D': out += stamp.substr(8, 2); break;
      case 'h': out += stamp.substr(11, 2); break;
      case 'm': out += stamp.substr(14, 2); break;
      case 's': out += stamp.substr(17, 2); break;
      default: throw Error("filename_template '" + tmpl + "': $" + std::string(1, c) + " has no verified port");
    }
  }
  rtrim(out);
  return out;
}

std::string stream_file_path(const std::string& dir, const std::string& name) {
  if (!name.empty() && name[0] == '/') return name;
  return dir + "/" + name;
}

std::string untimed_file_name(const std::string& tmpl) {
  if (tmpl.find('$') != std::string::npos)
    throw Error("filename_template '" + tmpl + "': a $-token where one file is read has no verified port");
  return expand_filename(tmpl, "0000-01-01_00:00:00");
}

bool StreamManager::field_will_be_written(const std::string& field, long long now) const {
  for (const auto& s : outputs)
    if (s.ringing(now) && std::find(s.fields.begin(), s.fields.end(), field) != s.fields.end()) return true;
  return false;
}

int StreamManager::output_inclusion_count(const std::string& field) const {
  int n = 0;
  for (const auto& s : outputs)
    if (s.active && s.interval > 0 && std::find(s.fields.begin(), s.fields.end(), field) != s.fields.end()) ++n;
  return n;
}

bool StreamManager::any_ringing(long long now) const {
  for (const auto& s : outputs)
    if (s.ringing(now)) return true;
  return false;
}

const OutputStream* StreamManager::find(const std::string& name) const {
  for (const auto& s : outputs)
    if (s.spec.name == name) return &s;
  return nullptr;
}

OutputStream* StreamManager::find(const std::string& name) {
  for (auto& s : outputs)
    if (s.spec.name == name) return &s;
  return nullptr;
}

StreamManager make_stream_manager(const std::vector<StreamSpec>& specs, const ActivePackages& packages,
                                  const std::vector<std::string>& scalar_names, bool do_restart, bool surface_input) {
  StreamManager sm;
  std::set<std::string> names;
  for (const auto& s : specs) {
    if (!names.insert(s.name).second) throw Error("streams: stream '" + s.name + "' defined twice");
    // the package no_invariant_stream (mpas_atm_core_interface.F:196-201): off when the streams file has a stream named
    // 'invariant' with input_interval 'initial_only', whatever its type and packages; MPAS then takes the mesh fields
    // out of the input and restart streams (Registry.xml:608, 657). CPPMPAS keeps the package on (no reference has
    // such a stream), so the stream is refused here
    if (s.name == "invariant" && s.input_interval == "initial_only")
      throw Error("streams: a stream 'invariant' with input_interval 'initial_only' (the package no_invariant_stream "
                  "off) has no verified port");
    const bool active = any_active(s.packages, packages);
    // the limited-area 'lbc_in' stream (packages="limited_area") is read by mpas_atm_update_bdy_tend
    // (core_atmosphere/atm_boundaries.hpp setup_lbc_stream checks it), not by the stream loop of atm_core_run
    // (mpas_atm_core.F:779-781 resets its alarm first)
    const bool lbc_in = s.name == "lbc_in" && s.immutable && !s.output && s.packages == "limited_area";
    // the 'iau' stream (packages="iau", active with config_IAU_option /= 'off') is read once by atm_core_init
    // (mpas_atm_core.F:227; core_atmosphere/atm_iau.hpp read_iau_stream checks it), then its alarm is reset (:233)
    const bool iau_in = s.name == "iau" && s.immutable && !s.output && s.packages == "iau";
    // the stream's alarms and file names start at its reference_time (mpas_stream_manager.F:6254-6280): ported for
    // the lbc_in stream only
    if (!s.reference_time.empty() && !lbc_in)
      throw Error("streams: the stream attribute reference_time (stream '" + s.name + "') has no verified port");
    if (s.input && active && !lbc_in && !iau_in) {
      // atm_core_init reads 'input' (a cold start) and atm_core_run reads every input stream whose input alarm
      // rings (mpas_atm_core.F:779-812): only initial_only / none intervals of 'input' and 'restart' are handled
      const bool initial = s.input_interval == "initial_only" || s.input_interval == "none";
      // the periodic 'surface' stream: read by read_surface_stream (make_surface_stream checks it)
      const bool surface = surface_input && s.name == "surface" && !s.immutable && !initial;
      // the UGWP streams ugwp_oro_data_in and ugwp_ngw_in: read once by physics_init (mpas_atmphys_init.F:454-472;
      // physics/mpas_atmphys_driver_ugwp.cpp ugwp_physics_init)
      const bool ugwp = s.immutable && s.input_interval == "initial_only" &&
                        ((s.name == "ugwp_oro_data_in" && s.packages == "ugwp_orog_stream") ||
                         (s.name == "ugwp_ngw_in" && s.packages == "ugwp_ngw_stream"));
      if (!surface && !ugwp && (!initial || (s.name != "input" && s.name != "restart" && s.input_interval != "none")))
        throw Error("streams: input stream '" + s.name + "' with input_interval '" + s.input_interval +
                    "' has no verified port");
    }
    if (!s.output) continue;
    OutputStream o;
    o.spec = s;
    o.active = active;
    if (s.output_interval != "none") {
      if (s.output_interval == "initial_only")
        throw Error("streams: output stream '" + s.name + "' at 'initial_only' has no verified port");
      o.interval = interval_seconds(s.output_interval);
      if (o.interval <= 0) throw Error("streams: stream '" + s.name + "' has a zero output interval");
    }
    // a stream whose packages are all inactive keeps its output alarm (xml_stream_parser.c:1671-1693 adds it before
    // the packages are looked at) and only its write is skipped (mpas_stream_manager.F:3135-3138). MPAS's tests of a
    // ringing alarm do not look at the packages: MPAS_field_will_be_written and mpas_stream_inclusion_count
    // (mpas_atm_diagnostics_utils.F:107-119, 192-209) make the diagnostics compute and reset the fields such a stream
    // lists, and atm_core_run resets refl10cm_1km_max when the 'diagnostics' alarm rings and writes restart_timestamp
    // when the 'restart' alarm rings (mpas_atm_core.F:879-906). CPPMPAS keeps no alarm for such a stream: refused
    if (!o.active && o.interval > 0) {
      if (s.name == "diagnostics" || s.name == "restart")
        throw Error("streams: the '" + s.name + "' stream with its packages '" + s.packages +
                    "' all inactive and output_interval '" + s.output_interval +
                    "' has no verified port (MPAS's atm_core_run still acts on its ringing alarm)");
      for (const auto& f : s.fields) {
        const RegistryVar* rv = find_registry_var(f);
        if (rv && packages.active(*rv) && diag::queried_by_diagnostics(f))
          throw Error("streams: stream '" + s.name + "' with its packages '" + s.packages +
                      "' all inactive lists the diagnostic field '" + f +
                      "', which MPAS's diagnostics still compute or reset at its alarm; no verified port");
      }
    }
    if (!o.active || o.interval == 0) {
      sm.outputs.push_back(std::move(o));
      continue;
    }
    if (s.filename_interval != "" && s.filename_interval != "output_interval")
      throw Error("streams: output stream '" + s.name + "' with filename_interval '" + s.filename_interval +
                  "' has no verified port");
    if (s.immutable && s.name != "restart")
      throw Error("streams: immutable output stream '" + s.name + "' has no verified port");
    if (s.filename_template.empty()) throw Error("streams: output stream '" + s.name + "' has no filename_template");
    // MPAS creates the file at the template's path, relative to the run directory or absolute; CPPMPAS writes every
    // output file in the run's output directory (its second argument), so an absolute template has no port
    // a template that expands to no name (blank, '$' alone): MPAS would create a file named '' (no port)
    if (expand_filename(s.filename_template, "0000-01-01_00:00:00").empty())
      throw Error("streams: output stream '" + s.name + "' with the filename_template '" + s.filename_template +
                  "' names no file; no verified port");
    if (s.filename_template[0] == '/')
      throw Error("streams: output stream '" + s.name + "' with the absolute filename_template '" +
                  s.filename_template + "' has no verified port (the files are written in the output directory)");
    std::set<std::string> seen;
    for (const auto& f : s.fields) {
      const RegistryVar* rv = find_registry_var(f);
      std::vector<std::string> expanded;
      if (!rv) {
        // a var_array: its constituents (Registry.xml:1701-1748: the scalars the packages activate)
        if (f != "scalars") {
          // the other var_arrays (aerosols, scalars_tend, lbc_scalars, scalars_amb), which MPAS accepts (their
          // constituents named alone it rejects, read_streams_file): no reference stream writes one
          for (const auto& v : registry_vars())
            if (v.array == f)
              throw Error("streams: the var_array '" + f + "' of stream '" + s.name +
                          "' has no verified port (only the var_array scalars is written)");
          throw Error("streams: field '" + f + "' of stream '" + s.name + "' is not in the Registry");
        }
        expanded = scalar_names;
      } else {
        if (!packages.active(*rv)) continue;  // an inactive field is skipped
        expanded.push_back(f);
      }
      for (auto& e : expanded)
        if (seen.insert(e).second) o.fields.push_back(e);
    }
    sm.outputs.push_back(std::move(o));
  }
  // mpas_atm_core.F:667: no restart file at the initial time
  if (OutputStream* r = sm.find("restart")) r->reset(0);
  // mpas_atm_core.F:669-673: a restart run writes no history or diagnostics at its start either (the files of the
  // run it continues). The alarms start at the clock's start, the restart time (reference_time 'initial_time',
  // xml_stream_parser.c:1291-1296), so they first ring one interval after it.
  if (do_restart)
    for (const char* n : {"output", "diagnostics"})
      if (OutputStream* o = sm.find(n)) o->reset(0);
  return sm;
}

SurfaceStream make_surface_stream(const std::string& streams_path, const std::string& dir, const ActivePackages& packages,
                                  long long dt_s) {
  SurfaceStream ss;
  for (const auto& x : read_streams_file(streams_path, "surface"))
    if (x.name == "surface") ss.spec = x;
  const StreamSpec& s = ss.spec;
  if (s.name != "surface") throw Error("streams: " + streams_path + " has no 'surface' stream");
  if (!s.input || s.output || s.immutable) throw Error("streams: the 'surface' stream must be a (mutable) input stream");
  if (s.input_interval == "none" || s.input_interval == "initial_only")
    throw Error("streams: the 'surface' stream reads at '" + s.input_interval + "', not periodically");
  if (s.filename_interval != "none")
    throw Error("streams: the 'surface' stream with filename_interval '" + s.filename_interval +
                "' has no verified port ('none': one file)");
  if (!s.packages.empty()) throw Error("streams: the 'surface' stream with packages has no verified port");
  if (!s.reference_time.empty())
    throw Error("streams: the stream attribute reference_time (stream 'surface') has no verified port");
  if (s.filename_template.empty() || s.filename_template.find('$') != std::string::npos)
    throw Error("streams: the 'surface' stream's filename_template '" + s.filename_template +
                "' has no verified port (a file name without $-tokens)");
  ss.interval = interval_seconds(s.input_interval);
  // an interval that is not a multiple of dt: the alarm rings at the first step at or after each ring time and the
  // read takes the latest record before that step's time (RGSSTYE: dt 595 s, the 'surface' stream every 6 h)
  if (ss.interval <= 0 || dt_s <= 0)
    throw Error("streams: a 'surface' input_interval that is not positive has no verified port");
  ss.ring = 0;
  for (const auto& f : s.fields) {
    const RegistryVar* rv = find_registry_var(f);
    if (!rv) throw Error("streams: field '" + f + "' of stream 'surface' is not in the Registry");
    if (!packages.active(*rv)) continue;
    if (f != "sst" && f != "xice")
      throw Error("streams: field '" + f + "' of the 'surface' stream has no verified port (sst and xice do)");
    if (std::find(ss.fields.begin(), ss.fields.end(), f) == ss.fields.end()) ss.fields.push_back(f);
  }
  if (!dir.empty())
    ss.dir = dir;
  else
    ss.dir = streams_path.find('/') == std::string::npos ? "." : streams_path.substr(0, streams_path.rfind('/'));
  return ss;
}

long latest_record_before(const std::vector<std::string>& xtimes, const std::string& now_stamp, std::string& when) {
  // MPAS_seekStream, MPAS_STREAM_LATEST_BEFORE (mpas_io_streams.F:271-295): minTimeDiff starts at 10000 days, and a
  // record at or before the time whose distance to it is smaller than minTimeDiff becomes the record (the first of
  // equal ones); none: 0, a read error (mpas_atm_core.F:797-801 stops the run). Each xtime is parsed by mpas_set_time:
  // only the form YYYY-MM-DD_hh:mm:ss, blank- or NUL-padded, has a verified port
  constexpr long long kWindow = 10000LL * 86400;
  long record = -1;
  long long best = kWindow;
  for (std::size_t k = 0; k < xtimes.size(); ++k) {
    const std::string& x = xtimes[k];
    const std::string xt = x.substr(0, 19);
    if (!is_time_stamp(xt) || x.find_first_not_of(std::string(" \0", 2), 19) != std::string::npos)
      throw Error("streams: the 'surface' file's xtime '" + x.substr(0, x.find_last_not_of(std::string(" \0", 2)) + 1) +
                  "' is not YYYY-MM-DD_hh:mm:ss (mpas_set_time's other forms have no verified port)");
    const long long d = seconds_between(xt, now_stamp);
    if (d >= 0 && d < best) {
      record = static_cast<long>(k);
      best = d;
      when = xt;
    }
  }
  return record;
}

void read_surface_stream(const SurfaceStream& s, const Mesh& m, RegistryPools& p, const std::string& now_stamp,
                         std::vector<std::string>& log) {
  const std::string path = stream_file_path(s.dir, untimed_file_name(s.spec.filename_template));
  const NcFile f = NcFile::open_read(path);
  const std::size_t nrec = f.dim_len("Time");
  std::vector<std::string> xtimes;
  for (std::size_t k = 0; k < nrec; ++k) {
    const std::vector<char> x = f.get_char("xtime", static_cast<long>(k));
    xtimes.emplace_back(x.begin(), x.end());
  }
  std::string when;
  const long record = latest_record_before(xtimes, now_stamp, when);
  if (record < 0)
    throw Error("Error reading input stream surface: " + path + " has no record at or before " + now_stamp +
                " and less than 10000 days before it");
  for (const auto& name : s.fields) {
    FArray<real> tmp;
    read_registry_field_record(f, m, name, record, tmp);
    FArray<real>& dst = p.R(name);
    if (dst.size() != tmp.size()) throw Error("read_surface_stream: " + name + " has another extent in the pools");
    for (int iCell = 1; iCell <= m.nCells; ++iCell) dst(iCell) = tmp(iCell);
  }
  log.push_back("----------------------------------------------------------------------");
  log.push_back("  Read 'surface' input stream valid at " + when);
  log.push_back("----------------------------------------------------------------------");
}

void check_surface_reads(const SurfaceStream& s, const Mesh& m, const RegistryPools& p, const std::string& start_stamp,
                         long long steps, long long dt_s) {
  SurfaceStream cur = s;
  std::vector<std::string> times;
  for (long long n = 1; n <= steps; ++n) {
    const long long now_s = (n - 1) * dt_s;
    if (cur.ringing(now_s)) {
      times.push_back(add_seconds(start_stamp, now_s));
      cur.reset(now_s);
    }
  }
  if (times.empty()) return;
  const std::string path = stream_file_path(s.dir, untimed_file_name(s.spec.filename_template));
  const NcFile f = NcFile::open_read(path);
  const std::size_t nrec = f.dim_len("Time");
  std::vector<std::string> xtimes;
  for (std::size_t k = 0; k < nrec; ++k) {
    const std::vector<char> x = f.get_char("xtime", static_cast<long>(k));
    xtimes.emplace_back(x.begin(), x.end());
  }
  long first_record = -1;
  for (const auto& now_stamp : times) {
    std::string when;
    const long record = latest_record_before(xtimes, now_stamp, when);
    if (record < 0)
      throw Error("Error reading input stream surface: " + path + " has no record at or before " + now_stamp +
                  " and less than 10000 days before it");
    if (first_record < 0) first_record = record;
  }
  for (const auto& name : s.fields) {
    FArray<real> tmp;
    read_registry_field_record(f, m, name, first_record, tmp);
    const auto it = p.r.find(name);
    if (it != p.r.end() && it->second.allocated() && it->second.size() != tmp.size())
      throw Error("read_surface_stream: " + name + " has another extent in the pools");
  }
}

}  // namespace cppmpas
