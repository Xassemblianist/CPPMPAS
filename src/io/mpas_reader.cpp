// SPDX-License-Identifier: GPL-3.0-or-later
#include "io/mpas_reader.hpp"

#include <algorithm>
#include <cstring>
#include <limits>
#include <set>

#include "core/decomp.hpp"
#include "core/namelist.hpp"
#include "core/par.hpp"
#include "core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp"
#include "io/mpas_writer.hpp"
#include "io/registry.hpp"

namespace cppmpas {

namespace {

// ShortStrKIND: the length of the StrLen dimension of character fields (mpas_io_streams.F:1518-1519, 1610-1611)
constexpr std::size_t kStrLen = 64;
// StrKIND (mpas_kind_types.F:32): the length of the character variables MPAS reads the global attributes into
// (mpas_bootstrapping.F:103) and of domain % parent_id / mesh_spec (mpas_domain_types.inc:32-33)
constexpr std::size_t kStrKIND = 512;

const std::vector<std::string> kMeshRequired = {
    "latCell", "lonCell", "xCell", "yCell", "zCell", "indexToCellID", "latEdge", "lonEdge", "xEdge", "yEdge",
    "zEdge", "indexToEdgeID", "latVertex", "lonVertex", "xVertex", "yVertex", "zVertex", "indexToVertexID",
    "cellsOnEdge", "nEdgesOnCell", "nEdgesOnEdge", "edgesOnCell", "edgesOnEdge", "weightsOnEdge", "dvEdge",
    "dcEdge", "angleEdge", "areaCell", "areaTriangle", "cellsOnCell", "verticesOnCell", "verticesOnEdge",
    "edgesOnVertex", "cellsOnVertex", "kiteAreasOnVertex", "meshDensity"};
// in the invariant stream (Registry.xml:499-566) but not always in a grid file (the x1.40962 grid has no fEdge /
// fVertex: init_atmosphere computes them); required in an init file, read from a grid file when present
const std::vector<std::string> kMeshInitOnly = {
    "fEdge", "fVertex", "edgeNormalVectors", "localVerticalUnitVectors", "cellTangentPlane", "nominalMinDc", "bdyMaskCell",
    "bdyMaskEdge", "bdyMaskVertex", "cf1", "cf2", "cf3", "zgrid", "rdzw", "dzu", "rdzu", "fzm", "fzp", "zxu", "zz",
    "zb", "zb3", "dss", "deriv_two", "coeffs_reconstruct"};
const std::vector<std::string> kState = {"initial_time", "xtime", "u_init", "v_init", "t_init", "u", "w", "rho",
                                         "theta", "rho_base", "theta_base", "surface_pressure", "Time"};
// Variables of the atmosphere input stream that MPAS reads but the dycore does not use in the verified cases
// (physics suite none, SC with Kessler microphysics only): the DO_PHYSICS fields of the invariant and
// input streams (Registry.xml:567-597, 625-646) and the diagnostic "relhum". (Time, Registry.xml:615, is read:
// it is time level 1 of the state's CF time, mpas_atm_core.F:137.)
const std::set<std::string> kInputNotUsed = {
    "relhum", "isltyp", "ivgtyp", "mminlu", "isice_lu", "iswater_lu", "landmask", "shdmin", "shdmax",
    "snoalb", "albedo12m", "greenfrac", "var2d", "con", "oa1", "oa2", "oa3", "oa4", "ol1", "ol2", "ol3", "ol4",
    "soilcomp", "soilcl1", "soilcl2", "soilcl3", "soilcl4", "sfc_albbck", "skintemp", "snow", "snowc", "snowh",
    "sst", "tmn", "vegfra", "seaice", "xice", "xland", "u10", "v10", "q2", "t2m", "precipw", "dzs", "sh2o", "smois",
    "tslb", "h_oml_initial"};

bool is_element_dim(const std::string& d) { return d == "nCells" || d == "nEdges" || d == "nVertices"; }
Element element_of(const std::string& d) {
  if (d == "nCells") return Element::Cell;
  if (d == "nEdges") return Element::Edge;
  return Element::Vertex;
}

// Dimension length in the file (garbage == false: the global mesh) or in memory (garbage == true: the block, +1 on
// element dimensions).
std::size_t dim_size(const Mesh& m, const std::string& d, bool garbage) {
  if (d == "nCells") return garbage ? m.nCells + 1 : m.nCellsFile();
  if (d == "nEdges") return garbage ? m.nEdges + 1 : m.nEdgesFile();
  if (d == "nVertices") return garbage ? m.nVertices + 1 : m.nVerticesFile();
  if (d == "maxEdges") return m.maxEdges;
  if (d == "maxEdges2") return m.maxEdges2;
  if (d == "vertexDegree") return m.vertexDegree;
  if (d == "TWO") return 2;
  if (d == "R3") return 3;
  if (d == "FIFTEEN") return 15;
  if (d == "nVertLevels" && m.nVertLevels > 0) return m.nVertLevels;
  if (d == "nVertLevelsP1" && m.nVertLevels > 0) return m.nVertLevels + 1;
  throw Error("dimension '" + d + "' is not handled by CPPMPAS");
}

std::string join(const std::vector<std::string>& v) {
  std::string s;
  for (const auto& x : v) s += (s.empty() ? "" : ", ") + x;
  return s;
}

// The file layout MPAS defines for a Registry variable: Time first, then the Fortran dimensions reversed, then StrLen
// for character variables.
std::vector<std::string> file_dims(const RegistryVar& rv) {
  std::vector<std::string> d;
  if (rv.has_time()) d.push_back("Time");
  auto sp = rv.space_dims();
  for (auto it = sp.rbegin(); it != sp.rend(); ++it) d.push_back(*it);
  if (rv.type == "text") d.push_back("StrLen");
  return d;
}

// The single-precision build reads a real variable stored as float or as double (mpas_io.F:1933-1948 converts a
// double variable to RKIND); the double-precision port takes only double variables, as the references write them
bool real_converted(const RegistryVar& rv, nc_type type) {
  return kNcReal == NC_FLOAT && rv.type == "real" && type == NC_FLOAT;
}

// Checks name, type and dimensions of a variable against the Registry and returns the record to read (-1: none).
// want_record >= 0: a file of several time records (an input stream read at one of its times, e.g. the 'surface'
// stream's sfc_update file); that record is read
long check_var(const NcFile& f, const Mesh& m, const RegistryVar& rv, const std::string& fileName,
               long want_record = -1) {
  const VarInfo vi = f.var(fileName);
  const nc_type want = rv.type == "real" ? NC_DOUBLE : rv.type == "integer" ? NC_INT : NC_CHAR;
  if (vi.type != want && !real_converted(rv, vi.type)) {
    throw Error(f.path() + ": variable " + fileName + " has NetCDF type " + std::to_string(vi.type) +
                ", MPAS-Atmosphere (" + rv.type + ", PRECISION=" + (kNcReal == NC_FLOAT ? "single" : "double") +
                ") needs " + (want == NC_DOUBLE ? "double" : want == NC_INT ? "int" : "char") +
                (kNcReal == NC_FLOAT && want == NC_DOUBLE ? " or float" : "") + " (conversion on read is not handled)");
  }
  const std::vector<std::string> want_dims = file_dims(rv);
  if (vi.dims != want_dims)
    throw Error(f.path() + ": variable " + fileName + " has dimensions (" + join(vi.dims) + "), MPAS expects (" +
                join(want_dims) + ")");
  long record = -1;
  for (std::size_t k = 0; k < vi.dims.size(); ++k) {
    const std::string& d = vi.dims[k];
    if (d == "Time" && want_record >= 0) {
      if (want_record >= static_cast<long>(vi.shape[k]))
        throw Error(f.path() + ": variable " + fileName + " has " + std::to_string(vi.shape[k]) +
                    " time records, record " + std::to_string(want_record + 1) + " is read");
      record = want_record;
    } else if (d == "Time") {
      if (vi.shape[k] != 1)
        throw Error(f.path() + ": variable " + fileName + " has " + std::to_string(vi.shape[k]) +
                    " time records; reading an init file with more than one record is not handled");
      record = 0;
    } else if (d == "StrLen") {
      if (vi.shape[k] != kStrLen)
        throw Error(f.path() + ": StrLen = " + std::to_string(vi.shape[k]) + ", MPAS writes 64");
    } else if (vi.shape[k] != dim_size(m, d, false)) {
      throw Error(f.path() + ": variable " + fileName + ": dimension " + d + " = " + std::to_string(vi.shape[k]) +
                  ", expected " + std::to_string(dim_size(m, d, false)));
    }
  }
  return record;
}

template <class T> T default_of(const RegistryVar& rv) {
  if (rv.default_value.empty()) return T{0};  // src/tools/registry/gen_inc.c:615-630
  if constexpr (std::is_same_v<T, int>)
    return std::stoi(rv.default_value);
  else
    return static_cast<T>(c_strtoreal(rv.default_value));  // T is real
}

// Allocates a with MPAS's memory extents (garbage element included), fills it with the Registry default
// (mpas_block_creator.F:1649, 1680, ...) and reads the file values into it in MPAS local order.
template <class T>
void read_into(const NcFile& f, const Mesh& m, const RegistryVar& rv, FArray<T>& a, long want_record = -1) {
  const long record = check_var(f, m, rv, rv.name, want_record);
  const auto sp = rv.space_dims();
  std::vector<int> ext;
  for (const auto& d : sp) ext.push_back(static_cast<int>(dim_size(m, d, true)));
  if (ext.empty()) ext.push_back(1);
  a.allocate(ext, default_of<T>(rv));
  std::vector<T> buf;
  if constexpr (std::is_same_v<T, int>)
    buf = f.get_int(rv.name, record);
  else
    buf = f.get_real(rv.name, record);
  if (!sp.empty() && is_element_dim(sp.back())) {
    std::size_t inner = 1;
    for (std::size_t k = 0; k + 1 < sp.size(); ++k) inner *= dim_size(m, sp[k], false);
    file_to_local(m.order(element_of(sp.back())), inner, buf.data(), a.data());
  } else {
    std::copy(buf.begin(), buf.end(), a.data());
  }
}

void read_text(const NcFile& f, const Mesh& m, const RegistryVar& rv, std::string& s) {
  const long record = check_var(f, m, rv, rv.name);
  const std::vector<char> buf = f.get_char(rv.name, record);
  s.assign(buf.begin(), buf.end());
}

std::vector<int> raw_int(const NcFile& f, const Mesh& m, const std::string& name) {
  const RegistryVar& rv = registry_var(name);
  const long record = check_var(f, m, rv, name);
  return f.get_int(name, record);
}

std::string text_att(const NcFile& f, const std::string& name) {
  const RawAttribute a = f.att("", name);
  if (a.type != NC_CHAR) throw Error(f.path() + ": global attribute " + name + " is not text");
  if (a.len > kStrKIND)
    throw Error(f.path() + ": global attribute " + name + " has " + std::to_string(a.len) +
                " characters; MPAS reads it into a character(len=StrKIND = 512) variable (mpas_bootstrapping.F:103): "
                "longer values are not handled");
  return a.text();
}

double real_att(const NcFile& f, const std::string& name) {
  const RawAttribute a = f.att("", name);
  if (a.len != 1) throw Error(f.path() + ": global attribute " + name + " is not a scalar");
  if (a.type == NC_DOUBLE) {
    double v;
    std::memcpy(&v, a.bytes.data(), sizeof v);
    return v;
  }
  if (a.type == NC_FLOAT) {
    float v;
    std::memcpy(&v, a.bytes.data(), sizeof v);
    return v;
  }
  throw Error(f.path() + ": global attribute " + name + " is not a real number");
}

// Fortran's trim: trailing blanks only (SMIOLf_inquire_att copies every byte of the attribute, NULs included,
// smiolf.F90:1632-1633)
std::string rtrim(std::string s) {
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s;
}

// A mesh dimension: MPAS holds it as a default (32-bit) integer and allocates one garbage element more
// (mpas_domain_routines.F:251-265), and an empty mesh is not a mesh.
int mesh_dim(const NcFile& f, const char* d) {
  const std::size_t n = f.dim_len(d);
  const std::size_t max = static_cast<std::size_t>(std::numeric_limits<int>::max()) - 1;
  if (n < 1 || n > max)
    throw Error(f.path() + ": dimension " + d + " = " + std::to_string(n) + " outside 1.." + std::to_string(max));
  return static_cast<int>(n);
}

void read_dims_and_attributes(const NcFile& f, MpasInput& in) {
  Mesh& m = in.mesh;
  const int fmt = f.format();
  // The reference reads through SMIOL (PnetCDF): CDF-1, CDF-2 and CDF-5 files only.
  if (fmt != NC_FORMAT_CLASSIC && fmt != NC_FORMAT_64BIT_OFFSET && fmt != NC_FORMAT_CDF5)
    throw Error(f.path() + ": NetCDF format " + NcFile::format_name(fmt) +
                " is not handled (the reference MPAS build reads through SMIOL/PnetCDF: CDF-1, CDF-2, CDF-5)");
  in.source.path = f.path();
  in.source.format = fmt;
  for (const char* d : {"nCells", "nEdges", "nVertices", "maxEdges", "maxEdges2", "vertexDegree"})
    if (!f.has_dim(d)) throw Error(f.path() + ": required dimension " + std::string(d) + " is missing");
  m.nCells = mesh_dim(f, "nCells");
  m.nEdges = mesh_dim(f, "nEdges");
  m.nVertices = mesh_dim(f, "nVertices");
  m.maxEdges = mesh_dim(f, "maxEdges");
  m.maxEdges2 = mesh_dim(f, "maxEdges2");
  m.vertexDegree = mesh_dim(f, "vertexDegree");
  if (f.has_dim("TWO") && f.dim_len("TWO") != 2) throw Error(f.path() + ": dimension TWO is not 2");

  // mpas_bootstrapping.F:287-299
  if (!f.has_att("", "on_a_sphere")) {
    in.warnings.push_back("Attribute on_a_sphere not found; setting on_a_sphere to 'YES' (mpas_bootstrapping.F:289-291)");
    m.on_a_sphere = true;
  } else {
    m.on_a_sphere = text_att(f, "on_a_sphere").find("YES") != std::string::npos;
  }
  // mpas_bootstrapping.F:301-308
  if (!f.has_att("", "sphere_radius")) {
    in.warnings.push_back("Attribute sphere_radius not found; setting sphere_radius to 1.0 (mpas_bootstrapping.F:303-305)");
    m.sphere_radius = 1.0;
  } else {
    m.sphere_radius = static_cast<real>(real_att(f, "sphere_radius"));  // RKIND: a double attribute rounded
  }
  // mpas_bootstrapping.F:313-339: file_id, parent_id, mesh_spec (a missing one is a warning)
  std::string file_id, parent_id;
  if (f.has_att("", "file_id")) {
    file_id = text_att(f, "file_id");
  } else {
    in.warnings.push_back("Attribute file_id not found; using '' for the previous file_id (mpas_bootstrapping.F:313-318)");
  }
  if (f.has_att("", "parent_id")) {
    parent_id = text_att(f, "parent_id");
  } else {
    in.warnings.push_back("Attribute parent_id not found; setting parent_id to '' (mpas_bootstrapping.F:320-325)");
  }
  m.file_id = file_id;
  // domain % parent_id is character(len=StrKIND): the assignment cuts the joined value at 512 characters
  m.parent_id = rtrim(file_id).empty() ? parent_id : (rtrim(file_id) + "\n" + rtrim(parent_id)).substr(0, kStrKIND);
  if (f.has_att("", "mesh_spec")) {
    m.mesh_spec = text_att(f, "mesh_spec");
  } else {
    in.warnings.push_back("Attribute mesh_spec not found; setting mesh_spec to '0.0' (mpas_bootstrapping.F:333-337)");
    m.mesh_spec = "0.0";
  }
  // mpas_bootstrapping.F:346-379
  if (!m.on_a_sphere) {
    if (!f.has_att("", "is_periodic")) {
      in.warnings.push_back("is_periodic attribute not found; setting is_periodic to .false. (mpas_bootstrapping.F:349-351)");
      m.is_periodic = false;
    } else {
      m.is_periodic = text_att(f, "is_periodic").find("YES") != std::string::npos;
    }
  } else {
    m.is_periodic = false;
  }
  if (m.is_periodic)
    throw Error(f.path() + ": is_periodic = YES: the periodic-plane paths (mpas_fix_periodicity in "
                "mpas_initialize_vectors and mpas_init_reconstruct, x_period / y_period) are not ported "
                "(only the is_periodic = .false. branches are)");
  m.x_period = 0.0;
  m.y_period = 0.0;

  for (const auto& a : f.atts("")) in.source.global_atts.push_back(a);
}

void check_identity_ids(const NcFile& f, const Mesh& m) {
  // The I/O decomposition reads local element i from file record indexTo*ID(i) (add_field_indices.inc), while the
  // bootstrapping builds those IDs from the connectivity values; both agree only when the file's indexTo*ID is
  // 1..n.
  for (const char* name : {"indexToCellID", "indexToEdgeID", "indexToVertexID"}) {
    const std::vector<int> v = raw_int(f, m, name);
    for (std::size_t i = 0; i < v.size(); ++i)
      if (v[i] != static_cast<int>(i) + 1)
        throw Error(f.path() + ": " + name + "(" + std::to_string(i + 1) + ") = " + std::to_string(v[i]) +
                    ": files whose global IDs are not 1..n are not handled");
  }
}

// Every used slot of the connectivity must hold a global ID 1..n. postread_reindex maps anything else to the garbage
// element n+1 (mpas_stream_manager.F:5627-5636). MPAS marks a missing neighbour across a mesh boundary with 0 (the
// regional meshes of MPAS-Limited-Area: cellsOnCell, cellsOnEdge, cellsOnVertex, edgesOnEdge, edgesOnVertex): such a
// slot is accepted on a limited-area mesh (bdyMaskCell > 0 somewhere, run with config_apply_lbcs = true, whose
// regional branches handle the garbage element), and is an error on any other mesh (a non-periodic planar mesh's
// boundary is not verified). Unused slots (j > nEdgesOnCell(i), j > nEdgesOnEdge(i)) may hold anything: they are
// reindexed and written back as 0.
void check_slots(const NcFile& f, const char* name, const std::vector<int>& a, int inner, int outer,
                 const std::vector<int>* used, int n, const char* boundary_element, bool limited_area) {
  for (int i = 1; i <= outer; ++i) {
    const int nu = used ? (*used)[i - 1] : inner;
    for (int j = 1; j <= nu; ++j) {
      const int v = a[static_cast<std::size_t>(j - 1) + static_cast<std::size_t>(inner) * (i - 1)];
      if (v == 0 && limited_area) continue;
      if (v == 0 && boundary_element)
        throw Error(f.path() + ": " + boundary_element + " " + std::to_string(i) + " lies on the mesh boundary (" +
                    name + " = 0): meshes with boundaries (limited-area or non-periodic planar) are not handled; "
                    "their boundary branches (cell == nCells+1) are not ported");
      if (v < 1 || v > n)
        throw Error(f.path() + ": " + name + "(" + std::to_string(j) + ", " + std::to_string(i) + ") = " +
                    std::to_string(v) + " outside 1.." + std::to_string(n) +
                    ": MPAS would turn it into the garbage element (mesh not handled)");
    }
  }
}

void check_count(const NcFile& f, const char* name, const std::vector<int>& c, int lo, int hi, const char* bound) {
  for (std::size_t i = 0; i < c.size(); ++i)
    if (c[i] < lo || c[i] > hi)
      throw Error(f.path() + ": " + name + "(" + std::to_string(i + 1) + ") = " + std::to_string(c[i]) + " outside " +
                  std::to_string(lo) + ".." + bound);
}

// Connectivity fields and the element kind their values index (mpas_stream_manager.F:5455-5610)
struct ConnInfo {
  const char* name;
  Element space;
};
const ConnInfo kConn[] = {{"cellsOnCell", Element::Cell},    {"edgesOnCell", Element::Edge},
                          {"verticesOnCell", Element::Vertex}, {"cellsOnEdge", Element::Cell},
                          {"verticesOnEdge", Element::Vertex}, {"edgesOnEdge", Element::Edge},
                          {"cellsOnVertex", Element::Cell},   {"edgesOnVertex", Element::Edge}};

const FArray<int>& index_array(const Mesh& m, Element e) {
  return e == Element::Cell ? m.indexToCellID : e == Element::Edge ? m.indexToEdgeID : m.indexToVertexID;
}

void read_field(const NcFile& f, MpasInput& in, const std::string& name) {
  FieldRef ref = field_ref(in, name);
  const RegistryVar& rv = registry_var(name);
  if (name == "indexToCellID" || name == "indexToEdgeID" || name == "indexToVertexID") {
    // read through the decomposition: equal to the bootstrapped list (identity checked), garbage element 0
    check_var(f, in.mesh, rv, name);
  } else if (ref.r) {
    read_into(f, in.mesh, rv, *ref.r);
  } else if (ref.i) {
    read_into(f, in.mesh, rv, *ref.i);
    for (const auto& c : kConn) {
      if (name == c.name) {
        // postread_reindex (mpas_stream_manager.F:5413-5645), all innerDim slots of elements 1..outerDim
        const Mesh& m = in.mesh;
        const int outer = static_cast<int>(ref.i->extent(1)) - 1;
        const int space = c.space == Element::Cell ? m.nCells : c.space == Element::Edge ? m.nEdges : m.nVertices;
        postread_reindex(*ref.i, ref.i->extent(0), outer, index_array(m, c.space), space);
      }
    }
  } else {
    read_text(f, in.mesh, rv, *ref.c);
  }
  in.source.vars_read.push_back(name);
  in.source.var_atts[name] = f.atts(name);
}

void read_mesh(const NcFile& f, MpasInput& in, bool init) {
  read_dims_and_attributes(f, in);
  Mesh& m = in.mesh;
  for (const auto& n : kMeshRequired)
    if (!f.has_var(n)) throw Error(f.path() + ": required mesh variable " + n + " is missing");
  check_identity_ids(f, m);
  const std::vector<int> nEdgesOnCell = raw_int(f, m, "nEdgesOnCell");
  const std::vector<int> cellsOnCell = raw_int(f, m, "cellsOnCell");
  const std::vector<int> edgesOnCell = raw_int(f, m, "edgesOnCell");
  const std::vector<int> verticesOnCell = raw_int(f, m, "verticesOnCell");
  const std::vector<int> cellsOnEdge = raw_int(f, m, "cellsOnEdge");
  const std::vector<int> cellsOnVertex = raw_int(f, m, "cellsOnVertex");
  // a limited-area mesh: bdyMaskCell (Registry.xml:1643, input stream) has a nonzero entry
  bool limited_area = false;
  // the limited-area masks: 0 (interior), 1 .. nRelaxZone (5) and nRelaxZone + 1 .. nRelaxZone + nSpecZone (7)
  // (mpas_atm_boundaries.F:36-37); a negative value would pass mpas_atm_run_compatibility's maxval tests both ways
  // (atm_init.cpp) and no reference has one outside 0 .. 7
  if (f.has_var("bdyMaskCell"))
    for (const int v : raw_int(f, m, "bdyMaskCell")) {
      if (v < 0 || v > 7)
        throw Error(f.path() + ": bdyMaskCell = " + std::to_string(v) + " outside 0 .. 7 has no verified port");
      limited_area |= v != 0;
    }
  {
    const std::vector<int> nEdgesOnEdge = raw_int(f, m, "nEdgesOnEdge");
    check_count(f, "nEdgesOnCell", nEdgesOnCell, 1, m.maxEdges, "maxEdges");
    check_count(f, "nEdgesOnEdge", nEdgesOnEdge, 0, m.maxEdges2, "maxEdges2");
    check_slots(f, "cellsOnCell", cellsOnCell, m.maxEdges, m.nCells, &nEdgesOnCell, m.nCells, "cell", limited_area);
    check_slots(f, "cellsOnEdge", cellsOnEdge, 2, m.nEdges, nullptr, m.nCells, "edge", limited_area);
    check_slots(f, "cellsOnVertex", cellsOnVertex, m.vertexDegree, m.nVertices, nullptr, m.nCells, "vertex", limited_area);
    check_slots(f, "edgesOnCell", edgesOnCell, m.maxEdges, m.nCells, &nEdgesOnCell, m.nEdges, nullptr, limited_area);
    check_slots(f, "verticesOnCell", verticesOnCell, m.maxEdges, m.nCells, &nEdgesOnCell, m.nVertices, nullptr, limited_area);
    check_slots(f, "verticesOnEdge", raw_int(f, m, "verticesOnEdge"), 2, m.nEdges, nullptr, m.nVertices, nullptr, limited_area);
    check_slots(f, "edgesOnEdge", raw_int(f, m, "edgesOnEdge"), m.maxEdges2, m.nEdges, &nEdgesOnEdge, m.nEdges,
                nullptr, limited_area);
    check_slots(f, "edgesOnVertex", raw_int(f, m, "edgesOnVertex"), m.vertexDegree, m.nVertices, nullptr, m.nEdges,
                nullptr, limited_area);
  }
  if (par::size() == 1) {
    build_one_rank_order(m, nEdgesOnCell, edgesOnCell, verticesOnCell, cellsOnEdge, cellsOnVertex);
  } else {
    // mpas_block_decomp_cells_for_proc reads config_block_decomp_file_prefix + N (mpas_block_decomp.F:107-250), then
    // the block with its halos (mpas_bootstrapping.F:236-283)
    if (par::partition_file().empty())
      throw Error(f.path() + ": a run on " + std::to_string(par::size()) + " ranks needs the partition file "
                  "config_block_decomp_file_prefix + N (cppmpas run --partition)");
    const std::vector<int> block = read_block_decomp_file(par::partition_file(), m.nCells, par::size());
    build_rank_order(m, block, par::rank(), par::size(), nEdgesOnCell, cellsOnCell, edgesOnCell, verticesOnCell,
                     cellsOnEdge, cellsOnVertex);
  }

  if (init) {
    if (!f.has_dim("nVertLevels")) throw Error(f.path() + ": dimension nVertLevels is missing (not an init file?)");
    m.nVertLevels = mesh_dim(f, "nVertLevels");
    if (f.has_dim("nVertLevelsP1") && f.dim_len("nVertLevelsP1") != static_cast<std::size_t>(m.nVertLevels) + 1)
      throw Error(f.path() + ": nVertLevelsP1 != nVertLevels + 1");
  }
  for (const auto& n : kMeshRequired) read_field(f, in, n);
  for (const auto& n : kMeshInitOnly) {
    const RegistryVar& rv = registry_var(n);
    bool vertical = false;
    for (const auto& d : rv.dims) vertical |= (d == "nVertLevels" || d == "nVertLevelsP1");
    if (f.has_var(n)) {
      if (!init && vertical) continue;  // vertical fields, read as a grid without a vertical mesh: not read
      read_field(f, in, n);
    } else if (init) {
      throw Error(f.path() + ": required variable " + n + " of the input stream is missing");
    } else {
      // allocate with the Registry default, as MPAS allocates every mesh-pool field
      if (vertical) continue;
      FieldRef ref = field_ref(in, n);
      std::vector<int> ext;
      for (const auto& d : rv.space_dims()) ext.push_back(static_cast<int>(dim_size(m, d, true)));
      if (ext.empty()) ext.push_back(1);
      if (ref.r) ref.r->allocate(ext, default_of<real>(rv));
      if (ref.i) ref.i->allocate(ext, default_of<int>(rv));
    }
  }
  // a limited-area mesh (bdyMask* /= 0) runs with config_apply_lbcs = true (mpas_atm_bdy_checks, atm_init.hpp
  // mpas_atm_run_compatibility, and core_atmosphere/atm_boundaries.hpp)
}

void record_dims(const NcFile& f, SourceInfo& s) {
  for (const auto& v : s.vars_read)
    for (const auto& d : f.var(v).dims) s.dims[d] = {f.dim_len(d), f.dim_unlimited(d)};
}

}  // namespace

std::vector<std::string> handled_mesh_fields() {
  std::vector<std::string> v = kMeshRequired;
  v.insert(v.end(), kMeshInitOnly.begin(), kMeshInitOnly.end());
  return v;
}
std::vector<std::string> handled_init_fields() {
  std::vector<std::string> v = handled_mesh_fields();
  v.insert(v.end(), kState.begin(), kState.end());
  return v;
}

namespace {

// the pool fields outside MPAS's default streams that a run writes: those a reference's custom stream writes
// (MYNN's TKE budget dqke, qbuoy, qdiss, qshear, qwt: the RGMY* history streams, cppmpas-data ci/cases.py
// MYNN_HISTORY_FIELDS; MYNN's other history fields are in the restart stream), the UGWP orographic statistics (the
// values the run reads from the file the init's ugwp_oro_data stream writes: RGUGWP, RGNGW), and the others CPPMPAS
// 1.1.0 wrote (port_pool_field, without tend_u_phys and dtheta_dt_mp, now refused as diagnostics without a port). No
// other pool field is written: the pool registration (physics_register_pool_fields) holds more (Noah-MP's
// output_noahmp, CAM's aerosols, the NGW indices, east / north), which no reference stream writes
const std::set<std::string> kPoolFieldsOutsideDefaultStreams = {
    "cldfrac", "conls", "conss", "coszr", "dqke", "exch_h", "kzh", "kzm", "kzq", "lwcf", "lwdnb", "lwdnbc", "lwdnt",
    "lwdntc", "lwupb", "lwupbc", "lwupt", "lwuptc", "m_hybi", "m_ps", "oa1ls", "oa1ss", "oa2ls", "oa2ss", "oa3ls",
    "oa3ss", "oa4ls", "oa4ss", "ol1ls", "ol1ss", "ol2ls", "ol2ss", "ol3ls", "ol3ss", "ol4ls", "ol4ss", "plrad",
    "q2mxy", "qbuoy", "qdiss", "qshear", "qwt", "refl10cm", "rre_cloud", "rre_ice", "rre_snow", "rublten_Edge",
    "rucuten_Edge", "swcf", "swddif", "swddir", "swddni", "swdnb", "swdnbc", "swdnt", "swdntc", "swupb", "swupbc",
    "swupt", "swuptc", "t2mxy", "taod5502d", "taod5503d", "var2dls", "var2dss"};

// a variable of MPAS's default input, restart, output or diagnostics stream (io/registry.hpp)
bool in_default_streams(const std::string& name) {
  static const std::set<std::string> s = [] {
    std::set<std::string> x;
    for (const auto* v : {&input_stream_vars(), &restart_stream_vars(), &default_output_stream_vars()})
      x.insert(v->begin(), v->end());
    return x;
  }();
  return s.count(name) != 0;
}

// field_ref; allocate = false: the same lookup and refusals, without allocating a pool field with its Registry
// default (an empty FieldRef then)
FieldRef field_ref_impl(MpasInput& in, const std::string& name, bool allocate) {
  Mesh& m = in.mesh;
  State& s = in.state;
  FieldRef r;
  r.name = name;
#define CPPMPAS_R(x) \
  if (name == #x) { r.r = &m.x; return r; }
#define CPPMPAS_I(x) \
  if (name == #x) { r.i = &m.x; return r; }
#define CPPMPAS_S(x) \
  if (name == #x) { r.r = &s.x; return r; }
#define CPPMPAS_D(x) \
  if (name == #x) { r.r = &in.diag.x; return r; }
  CPPMPAS_I(indexToCellID) CPPMPAS_I(indexToEdgeID) CPPMPAS_I(indexToVertexID)
  CPPMPAS_I(nEdgesOnCell) CPPMPAS_I(nEdgesOnEdge) CPPMPAS_I(cellsOnCell) CPPMPAS_I(edgesOnCell)
  CPPMPAS_I(verticesOnCell) CPPMPAS_I(cellsOnEdge) CPPMPAS_I(verticesOnEdge) CPPMPAS_I(edgesOnEdge)
  CPPMPAS_I(cellsOnVertex) CPPMPAS_I(edgesOnVertex) CPPMPAS_I(bdyMaskCell) CPPMPAS_I(bdyMaskEdge)
  CPPMPAS_I(bdyMaskVertex)
  CPPMPAS_R(latCell) CPPMPAS_R(lonCell) CPPMPAS_R(xCell) CPPMPAS_R(yCell) CPPMPAS_R(zCell)
  CPPMPAS_R(latEdge) CPPMPAS_R(lonEdge) CPPMPAS_R(xEdge) CPPMPAS_R(yEdge) CPPMPAS_R(zEdge)
  CPPMPAS_R(latVertex) CPPMPAS_R(lonVertex) CPPMPAS_R(xVertex) CPPMPAS_R(yVertex) CPPMPAS_R(zVertex)
  CPPMPAS_R(weightsOnEdge) CPPMPAS_R(dvEdge) CPPMPAS_R(dcEdge) CPPMPAS_R(angleEdge) CPPMPAS_R(areaCell)
  CPPMPAS_R(areaTriangle) CPPMPAS_R(kiteAreasOnVertex) CPPMPAS_R(fEdge) CPPMPAS_R(fVertex) CPPMPAS_R(meshDensity)
  CPPMPAS_R(nominalMinDc) CPPMPAS_R(edgeNormalVectors) CPPMPAS_R(localVerticalUnitVectors)
  CPPMPAS_R(cellTangentPlane) CPPMPAS_R(cf1) CPPMPAS_R(cf2) CPPMPAS_R(cf3) CPPMPAS_R(zgrid) CPPMPAS_R(rdzw)
  CPPMPAS_R(dzu) CPPMPAS_R(rdzu) CPPMPAS_R(fzm) CPPMPAS_R(fzp) CPPMPAS_R(zxu) CPPMPAS_R(zz) CPPMPAS_R(zb)
  CPPMPAS_R(zb3) CPPMPAS_R(dss) CPPMPAS_R(deriv_two) CPPMPAS_R(coeffs_reconstruct)
  CPPMPAS_S(u_init) CPPMPAS_S(v_init) CPPMPAS_S(t_init) CPPMPAS_S(u) CPPMPAS_S(w) CPPMPAS_S(rho)
  CPPMPAS_S(theta) CPPMPAS_S(rho_base) CPPMPAS_S(theta_base) CPPMPAS_S(surface_pressure)
  // computed by atm_mpas_init_block (core_atmosphere/atm_init.hpp); allocated only after it ran
  CPPMPAS_R(invAreaCell) CPPMPAS_R(invDvEdge) CPPMPAS_R(invDcEdge) CPPMPAS_R(invAreaTriangle)
  CPPMPAS_R(edgesOnCell_sign) CPPMPAS_R(edgesOnVertex_sign) CPPMPAS_R(zb_cell) CPPMPAS_R(zb3_cell)
  CPPMPAS_I(kiteForCell) CPPMPAS_I(advCellsForEdge) CPPMPAS_I(nAdvCellsForEdge) CPPMPAS_R(adv_coefs)
  CPPMPAS_R(adv_coefs_3rd) CPPMPAS_R(deformation_coef_c2) CPPMPAS_R(deformation_coef_s2)
  CPPMPAS_R(deformation_coef_cs) CPPMPAS_R(deformation_coef_c) CPPMPAS_R(deformation_coef_s)
  CPPMPAS_R(meshScalingDel2) CPPMPAS_R(meshScalingDel4) CPPMPAS_R(meshScalingRegionalCell)
  CPPMPAS_R(meshScalingRegionalEdge) CPPMPAS_R(etp) CPPMPAS_R(etm) CPPMPAS_R(ewp) CPPMPAS_R(ewm)
  CPPMPAS_R(specZoneMaskCell) CPPMPAS_R(specZoneMaskEdge) CPPMPAS_R(specZoneMaskVertex)
  CPPMPAS_I(nearestRelaxationCell)
  CPPMPAS_S(theta_m) CPPMPAS_S(rho_zz) CPPMPAS_S(Time)
  CPPMPAS_D(ru) CPPMPAS_D(rw) CPPMPAS_D(rho_p) CPPMPAS_D(rtheta_base) CPPMPAS_D(rtheta_p) CPPMPAS_D(exner)
  CPPMPAS_D(exner_base) CPPMPAS_D(pressure_p) CPPMPAS_D(pressure_base)
  CPPMPAS_D(v) CPPMPAS_D(rho_edge) CPPMPAS_D(vorticity) CPPMPAS_D(divergence) CPPMPAS_D(ke) CPPMPAS_D(pv_edge)
  CPPMPAS_D(pv_vertex) CPPMPAS_D(pv_cell) CPPMPAS_D(gradPVt) CPPMPAS_D(gradPVn) CPPMPAS_D(uReconstructX)
  CPPMPAS_D(uReconstructY) CPPMPAS_D(uReconstructZ) CPPMPAS_D(uReconstructZonal) CPPMPAS_D(uReconstructMeridional) CPPMPAS_D(pressure)
#undef CPPMPAS_D
#undef CPPMPAS_R
#undef CPPMPAS_I
#undef CPPMPAS_S
  if (name == "xtime") { r.c = &s.xtime; return r; }
  if (name == "initial_time") { r.c = &s.initial_time; return r; }
  for (std::size_t k = 0; k < s.scalar_names.size(); ++k) {
    if (name == s.scalar_names[k]) {
      r.r = &s.scalars;
      r.scalar_slot = static_cast<int>(k) + 1;
      return r;
    }
  }
  if (auto it = in.held.find(name); it != in.held.end()) { r.r = it->second; return r; }
  // the diagnostics without a port (core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp): refused before the run,
  // although a physics port keeps dtheta_dt_mp and tend_u_phys in the pools
  if (const char* why = diag::unported_diagnostic_field(name))
    throw Error("variable '" + name + "': " + why + ": writing it has no verified port");
  // a persistence="scratch" field MPAS leaves out of every stream (mpas_io_streams.F:1044-1046) instead of writing it
  if (is_scratch_var(name))
    throw Error("variable '" + name + "' has persistence=\"scratch\" (MPAS leaves it out of every stream, "
                "mpas_io_streams.F:1044-1046): writing it has no verified port");
  // the other var_structs (io/registry_pools.hpp): the fields the input or restart stream read and those the run's
  // ports read or write, all allocated before the run (physics_core_init's physics_register_pool_fields): MPAS's
  // values where the port computes them, the Registry default (MPAS's too) where nothing does
  if (auto it = in.pools.r.find(name); it != in.pools.r.end()) { r.r = &it->second; return r; }
  if (auto it = in.pools.i.find(name); it != in.pools.i.end()) { r.i = &it->second; return r; }
  if (auto it = in.pools.c.find(name); it != in.pools.c.end()) { r.c = &it->second; return r; }
  if (!find_registry_var(name)) throw Error("variable '" + name + "' is not defined in MPAS-Atmosphere's Registry");
  const RegistryVar* rv = find_registry_var(name);
  static const std::set<std::string> kPoolStructs = {"sfc_input", "diag_physics", "tend_physics", "atm_input",
                                                     "diag",      "tend",         "diag_physics_noahmp", "output_noahmp"};
  // in a run with the physics pools (read_input_pools), another field of an active package of the var_structs the
  // pools hold is MPAS's allocated field with its Registry default
  if (!in.pools.dims.empty()) {
    // qv_init (mesh): not in the input stream, set by no routine of MPAS v8.4.2 (io/mpas_restart.cpp), so the
    // restart stream writes its Registry default
    const bool mesh_default = rv && rv->name == "qv_init";
    if ((kPoolStructs.count(rv->var_struct) || mesh_default) && in.pools.packages.active(*rv) && rv->array.empty()) {
      // only the fields of MPAS's default streams (input, restart, output, diagnostics), which the verified stream
      // runs compare variable by variable both ways (tools/mpas_compare.py): there MPAS's value is its Registry
      // default unless a port computed it into the pools. Another field of these var_structs that no port of the
      // run allocated may be one MPAS computes and the port keeps elsewhere (the dycore's diag / tend arrays such as
      // ruAvg, cqu, tend_u; mp_top_level; CAM's abstot) or one MPAS leaves at its default (swdnflx): a run would
      // write zeros for the first, and no reference writes the second
      if (!in_default_streams(name))
        throw Error("variable '" + name + "' (var_struct " + rv->var_struct +
                    ") is in none of MPAS's default streams and no port holds it: writing it has no verified port");
      if (!allocate) return r;
      if (rv->type == "real") r.r = &in.pools.R(name);
      else if (rv->type == "integer") r.i = &in.pools.I(name);
      else r.c = &in.pools.C(name);
      return r;
    }
    if (!in.pools.packages.active(*rv))
      throw Error("variable '" + name + "' belongs to the package(s) " + rv->packages +
                  ", inactive in this run (MPAS does not allocate it): writing it has no verified port");
  } else if (kPoolStructs.count(rv->var_struct)) {
    // without the physics suite's pools (a run with config_physics_suite = 'none', which also skips the diagnostics
    // manager; the history command) none of these var_structs is held
    throw Error("variable '" + name + "' has no CPPMPAS port without the physics suite's Registry pools (var_struct " +
                rv->var_struct + "; a run with config_physics_suite = 'none' holds none and runs no diagnostics)");
  }
  if (!rv->array.empty())
    throw Error("variable '" + name + "' is a constituent of the var_array " + rv->array +
                ", which no port of this run holds: writing it has no verified port");
  throw Error("variable '" + name + "' has no CPPMPAS port (not read or written)");
}

}  // namespace

FieldRef field_ref(MpasInput& in, const std::string& name) { return field_ref_impl(in, name, true); }

void check_field_writable(MpasInput& in, const std::string& name) {
  const FieldRef r = field_ref_impl(in, name, false);
  // a dimension the writer does not define (ngw_input's lat and days: LATS, DAYS, ABSMF, read from the
  // ugwp_ngw_in stream's file by ugwp_physics_init): refused here, not when the file is written
  const RegistryVar* rv = find_registry_var(name);
  if (rv)
    for (const auto& d : rv->space_dims())
      if (!writer_handles_dim(in.mesh, d))
        throw Error("variable '" + name + "' has the dimension '" + d +
                    "', which CPPMPAS writes in no file: writing it has no verified port");
  // the edge tendencies of the PBL and the convection on a limited-area mesh: tend_toEdges (TD:534-550) averages the two
  // cells of an edge, at the outer edges the missing one (cell nCells + 1) included, and
  // atm_bdy_adjust_dynamics_speczone_tend (TI:7902-7966) replaces the tendencies they go into, so the state of the
  // limited-area runs does not show their values in the specified zone
  if (name == "rublten_Edge" || name == "rucuten_Edge") {
    const FArray<int>& mask = in.mesh.bdyMaskCell;
    for (int i = 1; i <= in.mesh.nCells; ++i)
      if (mask(i) != 0)
        throw Error("variable '" + name + "' on a limited-area mesh (no limited-area reference writes it): writing it has "
                    "no verified port");
  }
  if (in.pools.one_rank_output.count(name))
    throw Error("variable '" + name + "' on " + std::to_string(par::size()) +
                " ranks: no reference on several ranks writes it with this run's schemes: writing it has no verified port");
  // a field the pools hold (a port allocated it before the run, physics_register_pool_fields) outside MPAS's default
  // streams, which the stream runs compare variable by variable: written only when it is one of
  // kPoolFieldsOutsideDefaultStreams. The others (Noah-MP's output_noahmp, CAM's aerosols, the NGW indices, east /
  // north, ...) no reference stream writes: MPAS's value is that of the port, but no case compares it
  if (rv && !in_default_streams(name) && !kPoolFieldsOutsideDefaultStreams.count(name)) {
    const auto ir = in.pools.r.find(name);
    const auto ii = in.pools.i.find(name);
    const auto ic = in.pools.c.find(name);
    const bool pool = (r.r && ir != in.pools.r.end() && r.r == &ir->second) ||
                      (r.i && ii != in.pools.i.end() && r.i == &ii->second) ||
                      (r.c && ic != in.pools.c.end() && r.c == &ic->second);
    if (pool && !rv->array.empty())
      throw Error("variable '" + name + "' is a constituent of the var_array " + rv->array +
                  " (MPAS's streams write it only through <var_array name=\"" + rv->array +
                  "\"/>), which no reference stream writes: writing it has no verified port");
    if (pool)
      throw Error("variable '" + name + "' (var_struct " + rv->var_struct +
                  ") is held by a port of this run but is in none of MPAS's default streams and no reference stream "
                  "writes it (no case compares it with MPAS's output): writing it has no verified port");
  }
}

void read_registry_field(const NcFile& f, const Mesh& m, const std::string& name, FArray<real>& a) {
  read_into(f, m, registry_var(name), a);
}

void read_registry_field_record(const NcFile& f, const Mesh& m, const std::string& name, long record,
                                FArray<real>& a) {
  if (record < 0) throw Error("read_registry_field_record: negative record");
  read_into(f, m, registry_var(name), a, record);
}

void read_field_ref(const NcFile& f, MpasInput& in, const std::string& name) { read_field(f, in, name); }

MpasInput read_mpas_grid(const std::string& path) {
  const NcFile f = NcFile::open_read(path);
  MpasInput in;
  read_mesh(f, in, false);
  record_dims(f, in.source);
  return in;
}

MpasInput read_mpas_init(const std::string& path, const std::vector<std::string>& scalars) {
  const NcFile f = NcFile::open_read(path);
  MpasInput in;
  read_mesh(f, in, true);
  Mesh& m = in.mesh;
  for (const auto& n : kState) {
    if (!f.has_var(n)) throw Error(f.path() + ": required variable " + n + " of the input stream is missing");
    read_field(f, in, n);
  }
  // var_array scalars: (num_scalars, nVertLevels, nCells+1), constituents in Registry order
  // (Registry.xml:1700-1749); each active constituent is read from its own NetCDF variable
  std::vector<std::string> order;
  for (const auto& rv : registry_vars())
    if (rv.array == "scalars") order.push_back(rv.name);
  for (auto it = scalars.begin(); it != scalars.end(); ++it) {
    if (std::find(order.begin(), order.end(), *it) == order.end())
      throw Error("scalar '" + *it + "' is not a constituent of MPAS's var_array scalars");
    if (std::find(scalars.begin(), it, *it) != it) throw Error("scalar '" + *it + "' is given twice");
  }
  for (const auto& s : order)
    if (std::find(scalars.begin(), scalars.end(), s) != scalars.end()) in.state.scalar_names.push_back(s);
  // qv belongs to no package (Registry.xml:1701-1703): every MPAS-Atmosphere run has it
  if (std::find(scalars.begin(), scalars.end(), "qv") == scalars.end())
    throw Error("qv is not among the active scalars; MPAS-Atmosphere always has qv (Registry.xml:1701-1703)");
  const int ns = static_cast<int>(in.state.scalar_names.size());
  in.state.scalars.allocate({ns, m.nVertLevels, m.nCells + 1}, 0.0);
  for (int k = 1; k <= ns; ++k) {
    const std::string& n = in.state.scalar_names[k - 1];
    // a constituent the file lacks keeps its default 0 with MPAS's warning (mpas_io_streams.F; the RG input has no
    // qi, qs, qg for WSM6); qv is required
    if (!f.has_var(n)) {
      if (n == "qv") throw Error(f.path() + ": active scalar " + n + " is missing from the input file");
      in.warnings.push_back("Variable " + n + " not in input file.");
      continue;
    }
    const RegistryVar& rv = registry_var(n);
    const long record = check_var(f, m, rv, n);
    const std::vector<real> buf = f.get_real(n, record);  // (nCells, nVertLevels) in file order
    for (int i = 1; i <= m.nCells; ++i) {
      const int g = m.cell_order.local_to_file[i];
      for (int lev = 1; lev <= m.nVertLevels; ++lev)
        in.state.scalars(k, lev, i) = buf[static_cast<std::size_t>(g - 1) * m.nVertLevels + (lev - 1)];
    }
    in.source.vars_read.push_back(n);
    in.source.var_atts[n] = f.atts(n);
  }
  // every other variable of the input stream present in the file must be one the port knows it does not need
  const std::vector<std::string> handled = handled_init_fields();
  for (const auto& n : input_stream_vars()) {
    if (n == "scalars") continue;
    if (std::find(handled.begin(), handled.end(), n) != handled.end()) continue;
    if (!f.has_var(n)) continue;
    if (kInputNotUsed.count(n)) continue;
    throw Error(f.path() + ": MPAS reads variable " + n + " from the input stream; CPPMPAS has no port for it");
  }
  in.has_state = true;
  record_dims(f, in.source);
  return in;
}

namespace {
bool find_mesh_dim(const std::string& d) {
  for (const char* x : {"nCells", "nEdges", "nVertices", "maxEdges", "maxEdges2", "vertexDegree", "TWO", "THREE", "R3",
                        "FIFTEEN", "TWENTYONE", "nVertLevels", "nVertLevelsP1", "nVertLevelsP2"})
    if (d == x) return true;
  return false;
}
}  // namespace

namespace {
// read_input_pools / read_restart_pools: the pool fields of one stream (stream_vars) with the skip test
template <class Skip>
void read_stream_pools(const std::string& path, MpasInput& in, const ActivePackages& packages,
                       const std::map<std::string, int>& dims, const std::string& stream,
                       const std::vector<std::string>& stream_vars, const Skip& skip) {
  const NcFile f = NcFile::open_read(path);
  const Mesh& m = in.mesh;
  RegistryPools& p = in.pools;
  // mpas_bootstrapping.F:563-643 (mpas_bootstrap_framework_phase1, before any field is read): every dimension of
  // every active field of an active input stream must be a dimension of the stream's file, or MPAS stops
  // (MPAS_LOG_CRIT). A field the file lacks is then read with a warning and keeps its default (below); a dimension the
  // file lacks never reaches that point
  for (const auto& n : stream_vars) {
    if (n == "scalars") continue;  // the var_array's dimensions (nVertLevels, nCells) are the mesh's
    const RegistryVar& rv = registry_var(n);
    if (!packages.active(rv)) continue;
    for (const auto& d : rv.space_dims())
      if (!f.has_dim(d))
        throw Error("At least one fields to be read from the '" + stream + "' stream is dimensioned by '" + d +
                    "', but the '" + d + "' dimension is not defined in the file " + path +
                    ". Please check the input file(s) to be read by the '" + stream +
                    "' input stream. (mpas_bootstrapping.F:629-640, MPAS_LOG_CRIT)");
  }
  p.packages = packages;
  p.set_mesh_dims(m);
  for (const auto& [d, n] : dims) p.dims[d] = n;
  for (const char* d : {"nSoilLevels", "nMonths"})  // mpas_bootstrapping: dimensions the input stream defines
    if (f.has_dim(d)) p.dims[d] = static_cast<int>(f.dim_len(d));
  for (const auto& [d, n] : p.dims)
    if (!find_mesh_dim(d)) in.mesh.extra_dims[d] = n;
  for (const auto& n : stream_vars) {
    if (n == "scalars") continue;
    if (skip(n)) continue;
    const RegistryVar& rv = registry_var(n);
    // the reader's own (handled above), except qv_init: a mesh field of the restart stream the mesh reader does not
    // hold: no routine of the atmosphere core sets it, so MPAS writes back what the restart stream read
    // (Registry.xml:661, 1591; it is not in the input stream, so a cold start keeps the Registry default)
    // and the soil composition of Noah-MP (soilcomp, soilcl1-4: mesh fields of the sf_noahmp_in package, which the
    // input and restart streams read and the restart stream writes back; with config_noahmp_iopt_soil = 1 no routine
    // reads them, mpas_atmphys_lsm_noahmpinit.F:309-320)
    const bool noahmp_mesh = n == "soilcomp" || n == "soilcl1" || n == "soilcl2" || n == "soilcl3" || n == "soilcl4";
    if ((rv.var_struct == "mesh" && n != "qv_init" && !noahmp_mesh) || rv.var_struct == "state") continue;
    if (!packages.active(rv)) continue;  // "deactivated due to packages"
    if (!f.has_var(n)) {  // as for a scalar above
      // a restart: a field of the restart stream the file lacks keeps its Registry default
      // (mpas_block_creator.F:1634-1680); with the default of a category such as isltyp, ivgtyp (0)
      // or isnowxy (-9999) the restart's first physics step indexes the land-surface tables out of bounds (the
      // range checks of lsminit / noahmp_init run on a cold start only). Every restart file MPAS writes holds all
      // the active fields of its restart stream: a file without one has no verified port
      if (stream == "restart")
        throw Error(f.path() + ": the restart stream reads " + n + ", which the file lacks (MPAS keeps its Registry "
                    "default, which a category index such as isltyp, ivgtyp or isnowxy reads out of bounds): no "
                    "verified port");
      in.warnings.push_back(std::string("Variable ") + n + " not in input file.");
      // MPAS allocated the field with its package (its Registry default, mpas_block_creator.F:1634-1680) and the
      // read leaves it so; the streams that write it write that default (Noah-MP's soilcomp and soilcl1-4 of a cold
      // start whose init file lacks them but has nSoilComps, config_noahmp_iopt_soil = 1 reading neither). Its
      // dimensions are the file's (checked above)
      if (rv.type == "real") (void)p.R(n);
      else if (rv.type == "integer") (void)p.I(n);
      else (void)p.C(n);
      continue;
    }
    const VarInfo vi = f.var(n);
    const nc_type want = rv.type == "real" ? NC_DOUBLE : rv.type == "integer" ? NC_INT : NC_CHAR;
    if (vi.type != want && !real_converted(rv, vi.type))
      throw Error(f.path() + ": variable " + n + " has a NetCDF type other than MPAS's");
    const std::vector<std::string> want_dims = file_dims(rv);
    if (want_dims != vi.dims)
      throw Error(f.path() + ": variable " + n + " has dimensions (" + join(vi.dims) + "), MPAS expects (" +
                  join(want_dims) + ")");
    long record = -1;
    // the file's length of a dimension: the global mesh's for an element dimension (the block's on one rank)
    auto file_len = [&](const std::string& d) {
      if (d == "nCells") return m.nCellsFile();
      if (d == "nEdges") return m.nEdgesFile();
      if (d == "nVertices") return m.nVerticesFile();
      return p.dim(d, false);
    };
    for (std::size_t k = 0; k < vi.dims.size(); ++k) {
      if (vi.dims[k] == "Time") {
        if (1 != vi.shape[k]) throw Error(f.path() + ": variable " + n + " has more than one time record");
        record = 0;
      } else if (vi.dims[k] == "StrLen") {
        if (kStrLen != vi.shape[k]) throw Error(f.path() + ": StrLen != 64");
      } else if (static_cast<int>(vi.shape[k]) != file_len(vi.dims[k])) {
        throw Error(f.path() + ": variable " + n + ": dimension " + vi.dims[k] + " = " +
                    std::to_string(vi.shape[k]) + ", expected " + std::to_string(file_len(vi.dims[k])));
      }
    }
    const auto sp = rv.space_dims();
    auto place = [&](auto& a, const auto& buf) {
      if (!sp.empty() && is_element_dim(sp.back())) {
        std::size_t inner = 1;
        for (std::size_t k = 0; k + 1 < sp.size(); ++k) inner *= static_cast<std::size_t>(p.dim(sp[k], false));
        file_to_local(m.order(element_of(sp.back())), inner, buf.data(), a.data());
      } else {
        std::copy(buf.begin(), buf.end(), a.data());
      }
    };
    if (rv.type == "real") {
      place(p.R(n), f.get_real(n, record));
    } else if (rv.type == "integer") {
      place(p.I(n), f.get_int(n, record));
    } else {
      const std::vector<char> buf = f.get_char(n, record);
      std::string& c = p.C(n);
      c.assign(buf.begin(), buf.end());
    }
    p.read_from_input.push_back(n);
    in.source.vars_read.push_back(n);
    in.source.var_atts[n] = f.atts(n);
  }
}
}  // namespace

void read_input_pools(const std::string& path, MpasInput& in, const ActivePackages& packages,
                      const std::map<std::string, int>& dims) {
  const std::vector<std::string> handled = handled_init_fields();
  read_stream_pools(path, in, packages, dims, "input", input_stream_vars(), [&](const std::string& n) {
    return std::find(handled.begin(), handled.end(), n) != handled.end();
  });
}

void read_restart_pools(const std::string& path, MpasInput& in, const ActivePackages& packages,
                        const std::map<std::string, int>& dims, const std::vector<std::string>& held) {
  const std::vector<std::string> done = in.source.vars_read;  // what read_mpas_restart read (mesh, state, diag)
  read_stream_pools(path, in, packages, dims, "restart", restart_stream_vars(), [&](const std::string& n) {
    return std::find(done.begin(), done.end(), n) != done.end() ||
           std::find(held.begin(), held.end(), n) != held.end();
  });
}

}  // namespace cppmpas
