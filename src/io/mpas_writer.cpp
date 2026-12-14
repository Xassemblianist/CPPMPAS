// SPDX-License-Identifier: GPL-3.0-or-later
#include "io/mpas_writer.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <map>
#include <random>
#include <set>

#include "core/namelist.hpp"
#include "core/par.hpp"
#include "io/registry.hpp"

namespace cppmpas {

namespace {

constexpr std::size_t kStrLen = 64;  // ShortStrKIND (mpas_io_streams.F:1518-1519)

bool is_element_dim(const std::string& d) { return d == "nCells" || d == "nEdges" || d == "nVertices"; }
Element element_of(const std::string& d) {
  if (d == "nCells") return Element::Cell;
  if (d == "nEdges") return Element::Edge;
  return Element::Vertex;
}

constexpr std::size_t kUnhandledDim = static_cast<std::size_t>(-1);

// the length of a dimension in the written file; kUnhandledDim: a dimension the writer does not handle
std::size_t file_dim_or_unhandled(const Mesh& m, const std::string& d) {
  if (d == "nCells") return m.nCellsFile();
  if (d == "nEdges") return m.nEdgesFile();
  if (d == "nVertices") return m.nVerticesFile();
  if (d == "maxEdges") return m.maxEdges;
  if (d == "maxEdges2") return m.maxEdges2;
  if (d == "vertexDegree") return m.vertexDegree;
  if (d == "TWO") return 2;
  if (d == "R3") return 3;
  if (d == "FIFTEEN") return 15;
  if (d == "nVertLevels" && m.nVertLevels > 0) return m.nVertLevels;
  if (d == "nVertLevelsP1" && m.nVertLevels > 0) return m.nVertLevels + 1;
  if (d == "StrLen") return kStrLen;
  if (d == "nVertLevelsP2" && m.nVertLevels > 0) return m.nVertLevels + 2;
  if (d == "THREE") return 3;
  if (d == "TWENTYONE") return 21;
  if (const auto it = m.extra_dims.find(d); it != m.extra_dims.end()) return it->second;
  return kUnhandledDim;
}

std::size_t file_dim(const Mesh& m, const std::string& d) {
  const std::size_t n = file_dim_or_unhandled(m, d);
  if (n == kUnhandledDim) throw Error("dimension '" + d + "' is not handled by CPPMPAS");
  return n;
}

std::vector<std::string> file_dims(const RegistryVar& rv) {
  std::vector<std::string> d;
  if (rv.has_time()) d.push_back("Time");
  auto sp = rv.space_dims();
  for (auto it = sp.rbegin(); it != sp.rend(); ++it) d.push_back(*it);
  if (rv.type == "text") d.push_back("StrLen");
  return d;
}

// Defines the dimensions of a field not yet defined, in the order MPAS defines them: Fortran order (StrLen first for
// character fields, mpas_io_streams.F:1518-1519, 1610-1611), the inner dimensions, the outer dimension, then Time
// (mpas_io_streams.F:1700-1745). dims is the C-order list of file_dims(). len(d) gives the length of d.
template <class Len>
void define_dims(NcFile& f, const std::vector<std::string>& dims, std::vector<std::string>& defined, Len len) {
  for (auto it = dims.rbegin(); it != dims.rend(); ++it) {
    if (std::find(defined.begin(), defined.end(), *it) != defined.end()) continue;
    f.def_dim(*it, len(*it));
    defined.push_back(*it);
  }
}

// gen_random (random_id.c:35-46) with idLength = 10 (mpas_stream_manager.F:4263, 4306-4310): ten characters of
// [0-9a-z]. MPAS seeds rand() with time(NULL) (random_id.c:21), so the id is not reproducible from run to run.
std::string random_file_id() {
  static const char alphanum[] = "0123456789abcdefghijklmnopqrstuvwxyz";
  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_int_distribution<int> pick(0, static_cast<int>(sizeof(alphanum)) - 2);
  std::string id;
  for (int i = 0; i < 10; ++i) id += alphanum[pick(gen)];
  return id;
}

// prewrite_reindex (mpas_stream_manager.F:4894-5210): local connectivity -> global IDs, still in local element order.
std::vector<int> prewrite_reindex(const Mesh& m, const std::string& name, const FArray<int>& a) {
  const int inner = a.extent(0);
  const int outer = a.extent(1) - 1;
  std::vector<int> out(static_cast<std::size_t>(inner) * outer, 0);
  auto put = [&](int j, int i, int v) { out[(j - 1) + static_cast<std::size_t>(inner) * (i - 1)] = v; };
  if (name == "cellsOnCell" || name == "edgesOnCell" || name == "verticesOnCell") {
    const FArray<int>& id = name == "cellsOnCell" ? m.indexToCellID
                            : name == "edgesOnCell" ? m.indexToEdgeID
                                                    : m.indexToVertexID;
    for (int i = 1; i <= m.nCellsSolve(); ++i) {  // 5047-5054, 5068-5075, 5089-5096
      for (int j = 1; j <= m.nEdgesOnCell(i); ++j) put(j, i, id(a(j, i)));
      for (int j = m.nEdgesOnCell(i) + 1; j <= m.maxEdges; ++j) put(j, i, 0);  // UNUSED_CELL/EDGE/VERTEX = 0
    }
  } else if (name == "cellsOnEdge" || name == "verticesOnEdge") {
    const FArray<int>& id = name == "cellsOnEdge" ? m.indexToCellID : m.indexToVertexID;
    for (int i = 1; i <= m.nEdgesSolve(); ++i) {  // 5110-5113, 5128-5131
      put(1, i, id(a(1, i)));
      put(2, i, id(a(2, i)));
    }
  } else if (name == "edgesOnEdge") {
    for (int i = 1; i <= m.nEdgesSolve(); ++i) {  // 5146-5153
      for (int j = 1; j <= m.nEdgesOnEdge(i); ++j) put(j, i, m.indexToEdgeID(a(j, i)));
      for (int j = m.nEdgesOnEdge(i) + 1; j <= m.maxEdges2; ++j) put(j, i, 0);
    }
  } else if (name == "cellsOnVertex" || name == "edgesOnVertex") {
    const FArray<int>& id = name == "cellsOnVertex" ? m.indexToCellID : m.indexToEdgeID;
    for (int i = 1; i <= m.nVerticesSolve(); ++i)  // 5167-5171, 5185-5189
      for (int j = 1; j <= m.vertexDegree; ++j) put(j, i, id(a(j, i)));
  } else {
    for (int i = 1; i <= outer; ++i)
      for (int j = 1; j <= inner; ++j) put(j, i, a(j, i));
  }
  return out;
}

const std::set<std::string> kConnectivity = {"cellsOnCell", "edgesOnCell", "verticesOnCell", "cellsOnEdge",
                                             "verticesOnEdge", "edgesOnEdge", "cellsOnVertex", "edgesOnVertex"};

// a real field's values in MPAS's real kind (kNcReal)
void put_real(NcFile& f, const std::string& name, const std::vector<float>& v, long record) {
  f.put_float(name, v, record);
}
void put_real(NcFile& f, const std::string& name, const std::vector<double>& v, long record) {
  f.put_double(name, v, record);
}

// An element field (inner values per element, local order) in file order. On one rank every element is the
// block's. On several ranks the I/O decomposition is the owned elements 1..n*Solve with their global IDs
// indexTo*ID (add_field_indices.inc:1-74, MPAS_io_set_var_indices, mpas_io.F:1677-1750): every rank sends them to
// rank 0, which places each at its global record and writes the file (one writer; SMIOL's I/O tasks write the same
// records, smiol_utils.c:124-368, 496-525). The result is empty on the other ranks; every rank calls it.
template <class T> std::vector<T> element_file_values(const Mesh& m, Element e, std::size_t inner,
                                                      const std::vector<T>& local_values) {
  const ElementOrder& o = m.order(e);
  if (par::size() == 1) {
    std::vector<T> out(inner * o.n());
    local_to_file(o, inner, local_values.data(), out.data());
    return out;
  }
  const int nOwned = e == Element::Cell ? m.nCellsSolve() : e == Element::Edge ? m.nEdgesSolve() : m.nVerticesSolve();
  const int nFile = e == Element::Cell ? m.nCellsFile() : e == Element::Edge ? m.nEdgesFile() : m.nVerticesFile();
  // each owned element: its global ID, then its inner values
  std::vector<char> mine(static_cast<std::size_t>(nOwned) * (sizeof(int) + inner * sizeof(T)));
  char* w = mine.data();
  for (int i = 1; i <= nOwned; ++i) {
    const int g = o.local_to_file[i];
    std::memcpy(w, &g, sizeof g);
    w += sizeof g;
    std::memcpy(w, local_values.data() + static_cast<std::size_t>(i - 1) * inner, inner * sizeof(T));
    w += inner * sizeof(T);
  }
  std::vector<std::vector<char>> all;
  par::comm().gather_bytes(mine, all);
  if (!par::root()) return {};
  std::vector<T> out(inner * static_cast<std::size_t>(nFile));
  std::vector<char> placed(static_cast<std::size_t>(nFile) + 1, 0);
  const std::size_t rec = sizeof(int) + inner * sizeof(T);
  for (const auto& part : all) {
    if (part.size() % rec != 0) throw Error("write: a rank sent a partial element");
    for (const char* r = part.data(); r != part.data() + part.size(); r += rec) {
      int g = 0;
      std::memcpy(&g, r, sizeof g);
      if (g < 1 || g > nFile || placed[g]) throw Error("write: global ID " + std::to_string(g) + " sent twice or outside the mesh");
      placed[g] = 1;
      std::memcpy(out.data() + static_cast<std::size_t>(g - 1) * inner, r + sizeof g, inner * sizeof(T));
    }
  }
  for (int g = 1; g <= nFile; ++g)
    if (!placed[g]) throw Error("write: no rank owns global ID " + std::to_string(g));
  return out;
}

// The values of one field in file order (element records by global ID), without the garbage element. A field
// without an element dimension is rank 0's (SMIOL writes a non-decomposed variable from rank 0 only, smiol.c:
// 2555-2557).
template <class T> std::vector<T> file_values(const Mesh& m, const RegistryVar& rv, const FArray<T>& a,
                                              const std::vector<T>& local_values) {
  const auto sp = rv.space_dims();
  std::size_t inner = 1;
  for (std::size_t k = 0; k + 1 < sp.size(); ++k) inner *= file_dim(m, sp[k]);
  if (!sp.empty() && is_element_dim(sp.back())) return element_file_values(m, element_of(sp.back()), inner, local_values);
  (void)a;
  std::size_t n = inner * (sp.empty() ? 1 : file_dim(m, sp.back()));
  return std::vector<T>(local_values.begin(), local_values.begin() + n);
}

// f: the file (rank 0), or null on the other ranks of a multi-rank run, which only send their owned elements
void write_values(NcFile* f, MpasInput& in, const std::string& name) {
  const RegistryVar& rv = registry_var(name);
  const FieldRef ref = field_ref(in, name);
  const Mesh& m = in.mesh;
  const long record = rv.has_time() ? 0 : -1;
  if (ref.c) {
    if (ref.c->size() > kStrLen) throw Error("write " + name + ": value longer than StrLen = 64");
    std::vector<char> v(ref.c->begin(), ref.c->end());
    v.resize(kStrLen, ' ');
    if (f) f->put_char(name, v, record);
  } else if (ref.i) {
    if (!ref.i->allocated()) throw Error("write " + name + ": the field was neither read nor computed");
    std::vector<int> local = kConnectivity.count(name)
                                 ? prewrite_reindex(m, name, *ref.i)
                                 : std::vector<int>(ref.i->data(), ref.i->data() + ref.i->size());
    const std::vector<int> out = file_values(m, rv, *ref.i, local);
    if (f) f->put_int(name, out, record);
  } else if (ref.scalar_slot > 0) {
    const FArray<real>& s = *ref.r;
    std::vector<real> local(static_cast<std::size_t>(m.nVertLevels) * m.nCells);
    for (int i = 1; i <= m.nCells; ++i)
      for (int k = 1; k <= m.nVertLevels; ++k)
        local[static_cast<std::size_t>(i - 1) * m.nVertLevels + (k - 1)] = s(ref.scalar_slot, k, i);
    const std::vector<real> out = element_file_values(m, Element::Cell, m.nVertLevels, local);
    if (f) put_real(*f, name, out, record);
  } else {
    if (!ref.r->allocated()) throw Error("write " + name + ": the field was neither read nor computed");
    std::vector<real> local(ref.r->data(), ref.r->data() + ref.r->size());
    const std::vector<real> out = file_values(m, rv, *ref.r, local);
    if (f) put_real(*f, name, out, record);
  }
}

nc_type nc_type_of(const RegistryVar& rv) {
  return rv.type == "real" ? kNcReal : rv.type == "integer" ? NC_INT : NC_CHAR;
}

int cmode_of(int format) {
  switch (format) {
    case NC_FORMAT_CLASSIC: return 0;
    case NC_FORMAT_64BIT_OFFSET: return NC_64BIT_OFFSET;
    case NC_FORMAT_CDF5: return NC_64BIT_DATA;
  }
  throw Error("output format not handled");
}

std::string yes_no(bool b) { return b ? "YES" : "NO"; }

// MPAS_io_put_att_text (mpas_io.F:6036-6045, 6208-6210): trim, cut at StrKIND, trim; SMIOL then writes
// strlen of the C string (smiol.c:1731), which ends at the first NUL
std::string trimmed(std::string s) {
  while (!s.empty() && s.back() == ' ') s.pop_back();
  s = s.substr(0, 512);
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s.substr(0, s.find('\0'));
}

// One attribute of a field as an output stream writes it: text, an int or a real (RKIND)
struct FieldAtt {
  std::string name;
  char kind = 't';
  std::string text;
  int i = 0;
  real r = 0;
};

// The attributes MPAS writes for field n: its Registry attribute list (gen_inc.c, in Registry order; missing_value
// becomes _FillValue, a number of the field's type, gen_inc.c:39-41, 55-58). For a field the input stream read (the
// mesh and state fields, and the physics fields read into the pools) put_get_field_atts (mpas_io_streams.F:4315-4363)
// replaced the value of each attribute of the list that the input file has by the file's (x1.10242.init.nc's dvEdge
// has units '-'; the restart of mpas842-dbl-rg-004 holds init_atmosphere's 'dominate soil category' for isltyp; a
// restart's _FillValue, read by MPAS_io_get_att_real0d, mpas_io.F:4653-4841, as a float or a double converted to
// RKIND): an attribute of the file outside the list is not written, one the file lacks keeps the Registry's value.
// A file attribute of another kind than the Registry's (a number for a text attribute; text, an integer or several
// values for a real _FillValue), or text MPAS would cut (a NUL, more than StrKIND characters), has no verified port.
std::vector<FieldAtt> field_atts(const MpasInput& in, const std::string& n, const RegistryVar& rv) {
  const auto& vr = in.source.vars_read;
  const auto va = in.source.var_atts.find(n);
  const bool read_in = std::find(vr.begin(), vr.end(), n) != vr.end() && va != in.source.var_atts.end();
  std::vector<FieldAtt> out;
  for (const auto& [k, v0] : rv.attrs) {
    const RawAttribute* file_att = nullptr;
    if (read_in)
      for (const auto& fa : va->second)
        if (fa.name == k) file_att = &fa;
    auto refuse = [&](const std::string& why) {
      throw Error("history: attribute " + n + ":" + k + " of the input file " + why + ": no verified port");
    };
    FieldAtt a;
    a.name = k;
    if (k != "_FillValue") {
      // MPAS trims these too (mpas_io_streams.F:4341); no Registry attribute ends in a blank
      a.text = v0;
      if (file_att) {
        if (file_att->type != NC_CHAR) refuse("is not text (the Registry's is)");
        const std::string t = file_att->text();
        if (t.find('\0') != std::string::npos || t.size() > 512) refuse("holds a NUL or more than 512 characters");
        a.text = trimmed(t);
      }
    } else if (rv.type == "integer") {
      a.kind = 'i';
      a.i = std::stoi(v0);
      if (file_att) {
        if (file_att->type != NC_INT || file_att->len != 1 || file_att->bytes.size() != sizeof(int))
          refuse("is not one int");
        std::memcpy(&a.i, file_att->bytes.data(), sizeof(int));
      }
    } else {
      a.kind = 'r';
      a.r = c_strtoreal(v0);
      if (file_att) {  // mpas_io.F:4812-4841: a float or a double, converted to RKIND
        if (file_att->len != 1) refuse("has other than one value");
        if (file_att->type == NC_DOUBLE && file_att->bytes.size() == sizeof(double)) {
          double d;
          std::memcpy(&d, file_att->bytes.data(), sizeof(double));
          a.r = static_cast<real>(d);
        } else if (file_att->type == NC_FLOAT && file_att->bytes.size() == sizeof(float)) {
          float g;
          std::memcpy(&g, file_att->bytes.data(), sizeof(float));
          a.r = static_cast<real>(g);
        } else {
          refuse("is not a float or a double");
        }
      }
    }
    out.push_back(a);
  }
  return out;
}

}  // namespace

bool writer_handles_dim(const Mesh& m, const std::string& d) { return file_dim_or_unhandled(m, d) != kUnhandledDim; }

void write_round_trip(MpasInput& in, const std::string& path, std::vector<std::string> fields) {
  if (par::size() > 1) throw Error("round trip: a multi-rank run writes history streams only (not ported)");
  if (fields.empty()) fields = in.source.vars_read;
  for (const auto& n : fields) {
    if (std::find(in.source.vars_read.begin(), in.source.vars_read.end(), n) == in.source.vars_read.end())
      throw Error("round trip: field " + n + " was not read from " + in.source.path);
  }
  NcFile f = NcFile::create(path, cmode_of(in.source.format));
  std::vector<std::string> defined;
  for (const auto& n : fields) {
    const RegistryVar& rv = registry_var(n);
    const auto dims = file_dims(rv);
    define_dims(f, dims, defined, [&](const std::string& d) {
      const auto it = in.source.dims.find(d);
      if (it == in.source.dims.end()) throw Error("round trip: dimension " + d + " not in the source");
      return it->second.second ? NC_UNLIMITED : it->second.first;
    });
    f.def_var(n, nc_type_of(rv), dims);
    for (const auto& a : in.source.var_atts[n]) f.put_att(n, a);
  }
  for (const auto& a : in.source.global_atts) f.put_att("", a);
  f.enddef();
  for (const auto& n : fields) write_values(&f, in, n);
  f.close();
}

void check_history_request(MpasInput& in, const std::vector<std::string>& fields, const HistoryOptions& opt) {
  if (fields.empty()) throw Error("history: no fields to write");
  const Mesh& m = in.mesh;
  if (std::find(fields.begin(), fields.end(), "Time") != fields.end()) {
    std::string t = in.state.initial_time;
    while (!t.empty() && t.back() == ' ') t.pop_back();
    if (t.empty()) throw Error("write Time: initial_time was not read");
  }
  std::set<std::string> names;
  for (const auto& n : fields) {
    if (!names.insert(n).second) throw Error("history: field " + n + " is listed twice");
    check_field_writable(in, n);  // a name the Registry does not define, or one without a port, is an error
    const RegistryVar& rv = registry_var(n);
    for (const auto& d : file_dims(rv))
      if (d != "Time") (void)file_dim(m, d);  // a dimension CPPMPAS does not handle is an error
    for (const auto& kv : rv.attrs)
      if (kv.first == "_FillValue" && rv.type != "real" && rv.type != "integer")
        throw Error("history: a _FillValue of a " + rv.type + " field is not handled (" + n + ")");
    (void)field_atts(in, n, rv);  // an input attribute without a verified port: refused before the file exists
  }
  if (opt.nprocs < 1 || opt.nprocs > 9) throw Error("history: nprocs outside 1..9 is not handled");
  if (opt.nprocs != par::size())
    throw Error("history: nprocs = " + std::to_string(opt.nprocs) + " but the run has " + std::to_string(par::size()) +
                " ranks");
}

void write_history(MpasInput& in, const std::string& path, const std::vector<std::string>& fields,
                   const HistoryOptions& opt) {
  // every field is checked before the file is created: no partial file is left behind, and a file already at path
  // is not lost to a refused request. A run asks check_history_request for every write it will make before it starts
  check_history_request(in, fields, opt);
  const Mesh& m = in.mesh;
  // mpas_atm_core.F:271-274: Time's units are 'seconds since ' // initial_time with '_' -> ' ' (written trimmed)
  std::string time_units;
  if (std::find(fields.begin(), fields.end(), "Time") != fields.end()) {
    std::string t = in.state.initial_time;
    while (!t.empty() && t.back() == ' ') t.pop_back();
    std::replace(t.begin(), t.end(), '_', ' ');
    time_units = trimmed("seconds since " + t);
  }
  for (const auto& n : fields) {
    const FieldRef ref = field_ref(in, n);
    // a character field MPAS writes always holds a value (xtime from the clock, initial_time from the init file)
    const bool held = ref.c ? !ref.c->empty() : ref.i ? ref.i->allocated() : ref.r->allocated();
    if (!held) throw Error("write " + n + ": the field was neither read nor computed");
    if (ref.c && ref.c->size() > kStrLen) throw Error("write " + n + ": value longer than StrLen = 64");
  }
  if (!par::root()) {  // the other ranks of a multi-rank run send their owned elements to rank 0, which writes
    for (const auto& n : fields) write_values(nullptr, in, n);
    return;
  }
  NcFile f = NcFile::create(path, NC_64BIT_DATA);
  try {  // an error the checks above do not foresee (a NetCDF error, ...) removes the file
    std::vector<std::string> defined;
    for (const auto& n : fields) {
      const RegistryVar& rv = registry_var(n);
      const auto dims = file_dims(rv);
      define_dims(f, dims, defined,
                  [&](const std::string& d) { return d == "Time" ? NC_UNLIMITED : file_dim(m, d); });
      f.def_var(n, nc_type_of(rv), dims);
      // the field's attributes (field_atts, checked above)
      for (const FieldAtt& fa : field_atts(in, n, rv)) {
        // mpas_atm_core.F:271-274: Time's units are 'seconds since ' // initial_time with '_' -> ' ' (written trimmed)
        if (n == "Time" && fa.name == "units") f.put_att_text(n, fa.name, time_units);
        else if (fa.kind == 'i') f.put_att_int(n, fa.name, fa.i);
        else if (fa.kind == 'r') f.put_att_real(n, fa.name, fa.r);
        else f.put_att_text(n, fa.name, fa.text);
      }
    }
    // mpas_subdriver.F:497-530 (character values are written trimmed, mpas_io.F:6036, 6208-6210)
    f.put_att_text("", "model_name", "mpas");
    f.put_att_text("", "core_name", "atmosphere");
    f.put_att_text("", "version", "8.4.2");
    f.put_att_text("", "source", "MPAS");        // mpas_atm_core_interface.F:56
    f.put_att_text("", "Conventions", "MPAS");   // mpas_atm_core_interface.F:55
    f.put_att_text("", "git_version", trimmed(opt.git_version));
    f.put_att_text("", "on_a_sphere", yes_no(m.on_a_sphere));
    f.put_att_real("", "sphere_radius", m.sphere_radius);
    f.put_att_text("", "is_periodic", yes_no(m.is_periodic));
    f.put_att_real("", "x_period", m.x_period);
    f.put_att_real("", "y_period", m.y_period);
    f.put_att_text("", "history", "mpirun -n " + std::to_string(opt.nprocs) + " ./atmosphere_model");
    f.put_att_text("", "parent_id", trimmed(m.parent_id));
    f.put_att_text("", "mesh_spec", trimmed(m.mesh_spec));
    for (const auto& [name, tv] : opt.config_atts) {  // mpas_subdriver.F:532-557
      const auto& [type, value] = tv;
      if (type == "real") {
        std::size_t used = 0;
        (void)std::stod(value, &used);
        if (used != value.size()) throw Error("history: real attribute " + name + " = '" + value + "'");
        f.put_att_real("", name, c_strtoreal(value));  // an RKIND attribute (mpas_subdriver.F:532-557)
      } else if (type == "integer") {
        std::size_t used = 0;
        const int i = std::stoi(value, &used);
        if (used != value.size()) throw Error("history: integer attribute " + name + " = '" + value + "'");
        f.put_att_int("", name, i);
      } else if (type == "logical") {
        if (value != "true" && value != "false") throw Error("history: logical attribute " + name + " = " + value);
        f.put_att_text("", name, yes_no(value == "true"));
      } else if (type == "character") {
        f.put_att_text("", name, trimmed(value));
      } else {
        throw Error("history: attribute " + name + " of type " + type);
      }
    }
    f.put_att_text("", "file_id", trimmed(opt.file_id.empty() ? random_file_id() : opt.file_id));
    f.enddef();
    for (const auto& n : fields) write_values(&f, in, n);
    f.close();
  } catch (...) {
    std::remove(path.c_str());
    throw;
  }
}

}  // namespace cppmpas
