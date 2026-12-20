// SPDX-License-Identifier: GPL-3.0-or-later AND LicenseRef-UCAR-NoahMP
// MPAS-Atmosphere's Noah-MP path; see mpas_atmphys_driver_lsm_noahmp.hpp. Abbreviations: DL =
// mpas_atmphys_driver_lsm_noahmp.F, LI = mpas_atmphys_lsm_noahmpinit.F, DM = drivers/mpas/NoahmpDriverMainMod.F90,
// IM = drivers/mpas/NoahmpInitMainMod.F90, SI = drivers/mpas/NoahmpSnowInitMod.F90, CI / FI / EI / WI / BI and
// CO / FO / EO / WO / BO = drivers/mpas/{Config,Forcing,Energy,Water,Biochem}Var{In,Out}TransferMod.F90.
#include "physics/mpas_atmphys_driver_lsm_noahmp.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <map>
#include <optional>
#include <set>
#include <vector>
#include <iterator>
#include <string>

#include "core/column_work.hpp"
#include "core/error.hpp"
#include "core/libm.hpp"
#include "core/minmax.hpp"
#include "physics/fortran_list_read.hpp"
#include "physics/mpas_atmphys_constants.hpp"
#include "physics/noahmp/noahmp_glacier.hpp"
#include "physics/noahmp/noahmp_water.hpp"

namespace cppmpas::phys {

namespace nm = noahmp;
namespace pc = physics_constants;

namespace {

// NINT of a REAL(8) to the default integer: the reference calls lround (ConfigVarInTransfer, CI:117-120)
CPPMPAS_HD inline int nint_lround(real x) {
#if defined(__CUDA_ARCH__)
  return static_cast<int>(::lround(x));
#else
  return static_cast<int>(std::lround(x));
#endif
}

// drivers/mpas/PedoTransferSR2006Mod.F90:13-208 PedoTransferSR2006 (WI:230-231, soil 3 with pedo 1): the soil
// parameters of each layer from its sand and clay fractions (Sand, Clay, Orgm: 1..4 at [k - 1], intent inout). The
// array statements over 1:NSOIL are elemental; MPAS's -O3 object vectorises the two logs of bexp (_ZGVbN2v_log) and the
// power of dksat (_ZGVbN2vv_pow) with a scalar call for an odd last layer and a 1-trip loop (vm:: lane rule; NSOIL = 4)
CPPMPAS_HD inline void pedotransfer_sr2006(const nm::NoahmpTables& tb, nm::NoahmpType& noahmp, int nsoil, real* Sand,
                                           real* Clay, real* Orgm) {
  real smcmax[4], smcref[4], smcwlt[4], smcdry[4], bexp[4], psisat[4], dksat[4], dwsat[4], quartz[4];
  for (int k = 0; k < nsoil; ++k) {  // PT:116-124 (do k = 1,4)
    if (Sand[k] <= 0 || Clay[k] <= 0) {
      Sand[k] = real(0.41);
      Clay[k] = real(0.18);
    }
    if (Orgm[k] <= 0) Orgm[k] = real(0.0);
  }
  for (int k = 0; k < nsoil; ++k) {  // PT:127-183
    const real theta_1500t = tb.sr2006_theta_1500t_a * Sand[k] + tb.sr2006_theta_1500t_b * Clay[k] +
                             tb.sr2006_theta_1500t_c * Orgm[k] + tb.sr2006_theta_1500t_d * Sand[k] * Orgm[k] +
                             tb.sr2006_theta_1500t_e * Clay[k] * Orgm[k] + tb.sr2006_theta_1500t_f * Sand[k] * Clay[k] +
                             tb.sr2006_theta_1500t_g;
    const real theta_1500 = theta_1500t + tb.sr2006_theta_1500_a * theta_1500t + tb.sr2006_theta_1500_b;
    const real theta_33t = tb.sr2006_theta_33t_a * Sand[k] + tb.sr2006_theta_33t_b * Clay[k] +
                           tb.sr2006_theta_33t_c * Orgm[k] + tb.sr2006_theta_33t_d * Sand[k] * Orgm[k] +
                           tb.sr2006_theta_33t_e * Clay[k] * Orgm[k] + tb.sr2006_theta_33t_f * Sand[k] * Clay[k] +
                           tb.sr2006_theta_33t_g;
    const real theta_33 = theta_33t + tb.sr2006_theta_33_a * theta_33t * theta_33t + tb.sr2006_theta_33_b * theta_33t +
                          tb.sr2006_theta_33_c;
    const real theta_s33t = tb.sr2006_theta_s33t_a * Sand[k] + tb.sr2006_theta_s33t_b * Clay[k] +
                            tb.sr2006_theta_s33t_c * Orgm[k] + tb.sr2006_theta_s33t_d * Sand[k] * Orgm[k] +
                            tb.sr2006_theta_s33t_e * Clay[k] * Orgm[k] + tb.sr2006_theta_s33t_f * Sand[k] * Clay[k] +
                            tb.sr2006_theta_s33t_g;
    const real theta_s33 = theta_s33t + tb.sr2006_theta_s33_a * theta_s33t + tb.sr2006_theta_s33_b;
    const real psi_et = tb.sr2006_psi_et_a * Sand[k] + tb.sr2006_psi_et_b * Clay[k] + tb.sr2006_psi_et_c * theta_s33 +
                        tb.sr2006_psi_et_d * Sand[k] * theta_s33 + tb.sr2006_psi_et_e * Clay[k] * theta_s33 +
                        tb.sr2006_psi_et_f * Sand[k] * Clay[k] + tb.sr2006_psi_et_g;
    const real psi_e = psi_et + tb.sr2006_psi_e_a * psi_et * psi_et + tb.sr2006_psi_e_b * psi_et + tb.sr2006_psi_e_c;
    smcwlt[k] = theta_1500;  // PT:186-198
    smcref[k] = theta_33;
    smcmax[k] = theta_33 + theta_s33 + tb.sr2006_smcmax_a * Sand[k] + tb.sr2006_smcmax_b;
    bexp[k] = real(3.816712826) / (nm::vm::log(theta_33, k, nsoil) - nm::vm::log(theta_1500, k, nsoil));
    psisat[k] = psi_e;
    dksat[k] = real(1930.0) * nm::vm::pow(smcmax[k] - theta_33, real(3.0) - real(1.0) / bexp[k], k, nsoil);
    quartz[k] = Sand[k];
    psisat[k] = sel_max(real(0.1), psisat[k]);  // PT:192-197
    psisat[k] = real(0.101997) * psisat[k];
    dksat[k] = dksat[k] / real(3600000.0);
    dwsat[k] = dksat[k] * psisat[k] * bexp[k] / smcmax[k];
    smcdry[k] = smcwlt[k];
    // PT:200-208. The reference's object clamps each array with minpd / maxpd: max(lo, min(x, hi)) is
    // (x < hi ? x : hi) then (y > lo ? y : lo), so a NaN (bexp, dksat, dwsat where theta_1500 <= 0 and its log is
    // NaN: very sandy layers) becomes hi; min(x, smcmax) / min(x, smcref) take the array bound when x is NaN
    // (minpd with x as the source operand)
    smcmax[k] = sel_max(real(0.32), sel_lt(smcmax[k], real(0.50)));
    smcref[k] = sel_max(real(0.17), sel_min(smcref[k], smcmax[k]));
    smcwlt[k] = sel_max(real(0.01), sel_min(smcwlt[k], smcref[k]));
    smcdry[k] = sel_max(real(0.01), sel_min(smcdry[k], smcref[k]));
    bexp[k] = sel_max(real(2.50), sel_lt(bexp[k], real(12.0)));
    psisat[k] = sel_max(real(0.03), sel_lt(psisat[k], real(1.00)));
    dksat[k] = sel_max(real(5.e-7), sel_lt(dksat[k], real(1.e-5)));
    dwsat[k] = sel_max(real(1.e-6), sel_lt(dwsat[k], real(3.e-5)));
    quartz[k] = sel_max(real(0.05), sel_lt(quartz[k], real(0.95)));
  }
  auto& wp = noahmp.water.param;  // PT:210-218
  for (int k = 1; k <= nsoil; ++k) {
    wp.SoilMoistureWilt(k) = smcwlt[k - 1];
    wp.SoilMoistureFieldCap(k) = smcref[k - 1];
    wp.SoilMoistureSat(k) = smcmax[k - 1];
    wp.SoilMoistureDry(k) = smcdry[k - 1];
    wp.SoilExpCoeffB(k) = bexp[k - 1];
    wp.SoilMatPotentialSat(k) = psisat[k - 1];
    wp.SoilWatConductivitySat(k) = dksat[k - 1];
    wp.SoilWatDiffusivitySat(k) = dwsat[k - 1];
    noahmp.energy.param.SoilQuartzFrac(k) = quartz[k - 1];
  }
}

// The values of one step that NoahmpDriverMain and lsm_noahmp_fromMPAS compute once (DM:53-123, DL:120-130)
struct StepScalars {
  int itimestep = 0, soil_update_steps = 1, yearlen = 365, nsoil = 0, nsnow = 0;
  bool calculate_soil = false;
  real julian = 0, dtbl = 0, xice_threshold = 0;
  real zsoil[nm::kMaxSoilLayers] = {};
};

constexpr std::size_t kNoahmpColumnBytes = column_bytes<nm::NoahmpType>(1);

// the tables where the kernels read them: init_lsm_noahmp's managed copy (CUDA build), io.tables (CPU build)
const nm::NoahmpTables* noahmp_tables_ptr(const NoahmpIoState& io) {
#if defined(CPPMPAS_USE_CUDA)
  return io.tables_k.get();
#else
  return &io.tables;
#endif
}

}  // namespace

// ---------------------------------------------------------------------------------------------------------------
// LI:33-104 init_lsm_noahmp, with LI:107-216 (dimensions, namelist), NoahmpIOVarInitDefault, NoahmpReadTable and
// LI:219-544 noahmp_init
namespace {

// NoahmpReadTableMod.F90's INTEGER namelist variables (:46-47, 85, 125, 131-132, 172-173), upper case: gfortran's
// integer read takes [sign]digits only (a real form such as 4.0 or 1.2D+2 is a read error, MPAS stops)
const char* const kNoahmpIntegerKeys[] = {
    "NVEG",  "ISURBAN", "ISWATER", "ISBARREN", "ISICE",  "ISCROP", "EBLFOREST", "NATURAL",     "URBTYPE_BEG",
    "LCZ_1", "LCZ_2",   "LCZ_3",   "LCZ_4",    "LCZ_5",  "LCZ_6",  "LCZ_7",     "LCZ_8",       "LCZ_9",
    "LCZ_10", "LCZ_11", "SLCATS",  "IRR_HAR",  "DEFAULT_CROP", "PLTDAY", "HSDAY", "NSOILTYPE", "DRAIN_LAYER_OPT",
    "TD_DEPTH"};

std::string upper(std::string x) {
  for (auto& c : x) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return x;
}

// a record of the shared reader's own form (noahmp_tables.cpp parse_table_file): '&group' or '/' alone, or at most one
// 'NAME =' followed by values, with no '/' among them (comments already removed)
bool reader_form(const std::string& rec) {
  const std::size_t b = rec.find_first_not_of(" \t\r");
  if (b == std::string::npos) return true;
  const std::size_t e = rec.find_last_not_of(" \t\r");
  const std::string w = rec.substr(b, e + 1 - b);
  if (w[0] == '&') return w.find_first_of(" \t,=/") == std::string::npos;
  if (w == "/") return true;
  int eq = 0;
  for (std::size_t i = 0; i < w.size(); ++i) {
    if (w[i] == '"' || w[i] == '\'') {
      const std::size_t e = w.find(w[i], i + 1);
      if (e == std::string::npos || w.find('=', i) < e) return false;  // the shared reader's find('=') is not quote-aware
      i = e;
    } else if (w[i] == '=') {
      ++eq;
    } else if (w[i] == '/') {
      return false;
    }
  }
  return eq <= 1;
}

}  // namespace

std::vector<std::string> noahmp_integer_keys() {
  return std::vector<std::string>(std::begin(kNoahmpIntegerKeys), std::end(kNoahmpIntegerKeys));
}

std::string noahmp_table_as_read(const std::string& path) {
  std::ifstream in(path);
  if (!in) return std::string();  // a missing table: read_noahmp_tables refuses it
  std::stringstream raw;
  raw << in.rdbuf();
  std::string orig = raw.str();
  if (!orig.empty() && orig.back() != '\n') orig += '\n';
  int n = 0;  // the record (line) being read
  auto no = [&](const std::string& why) {
    throw Error("init_lsm_noahmp: " + path + " line " + std::to_string(n) + ": " + why +
                " has no verified port (the Fortran namelist read of NoahmpReadTableMod.F90 differs or stops)");
  };
  // the records without their comments ('!' outside quotes, the reader's rule), joined by '\n'
  std::string text;
  std::vector<int> rec_of;  // the record of each character of text
  bool rewrite = false;
  {
    std::istringstream ls(orig);
    std::string line;
    bool in_group = false;
    while (std::getline(ls, line)) {
      ++n;
      char q = 0;
      std::size_t cut = line.size();
      for (std::size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (q) {
          if (c == q) q = 0;
        } else if (c == '"' || c == '\'') {
          q = c;
        } else if (c == '!') {
          cut = i;
          break;
        }
      }
      if (q) no("an unterminated quoted value");
      const std::string rec = line.substr(0, cut);
      const std::size_t b = rec.find_first_not_of(" \t\r");
      if (b != std::string::npos && rec[b] == '&') in_group = true;
      if (in_group && !reader_form(rec)) rewrite = true;  // the reader would take this record differently
      if (b != std::string::npos && rec.substr(b, rec.find_last_not_of(" \t\r") + 1 - b) == "/") in_group = false;
      text += rec + "\n";
      rec_of.insert(rec_of.end(), rec.size() + 1, n);
    }
  }
  // the groups as gfortran's namelist read assigns them (libgfortran io/list_read.c namelist_read, checked against
  // gfortran 14.2.0): items separated by blanks or a comma; a comma right after '=' or after another comma is a null
  // value (the element keeps its value, the next item goes to the next element); r* is r null values; r*c is r
  // copies; a later assignment of a name overrides only the elements it gives
  struct Group {
    std::string name;
    std::vector<std::string> order;
    std::map<std::string, std::vector<std::optional<std::string>>> v;
  };
  std::vector<Group> groups;
  Group* g = nullptr;
  std::string cur;
  std::size_t idx = 0;
  char last = 0;  // '=', ',' or 'v' (a value) since the last name
  const std::set<std::string> ints(std::begin(kNoahmpIntegerKeys), std::end(kNoahmpIntegerKeys));
  auto put = [&](const std::string& val) {
    auto& vec = g->v[cur];
    if (vec.size() <= idx) vec.resize(idx + 1);
    vec[idx++] = val;
  };
  for (std::size_t p = 0; p < text.size();) {
    n = rec_of[p];
    const char c = text[p];
    if (!g) {  // outside a group: only a group start counts
      if (c == '&') {
        std::size_t e = p + 1;
        while (e < text.size() && (std::isalnum(static_cast<unsigned char>(text[e])) || text[e] == '_')) ++e;
        // NoahmpReadTableMod.F90 reads each group from the file's start (open, read, close: :819-838), so only the
        // first of two groups of one name; the shared reader would merge them
        for (const Group& o : groups)
          if (upper(o.name) == upper(text.substr(p + 1, e - p - 1)))
            no("a second group &" + text.substr(p + 1, e - p - 1));
        groups.push_back(Group{text.substr(p + 1, e - p - 1), {}, {}});
        g = &groups.back();
        cur.clear();
        last = 0;
        p = e;
      } else {
        ++p;
      }
      continue;
    }
    if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
      ++p;
      continue;
    }
    if (c == '\v' || c == '\f') no("a vertical tab or form feed (a read error in gfortran)");
    if (c == '/') {  // the end of the group
      g = nullptr;
      ++p;
      continue;
    }
    if (c == '&') no("a group start inside a group");
    if (c == ',') {
      if (cur.empty()) no("a value separator before the first name");
      if (last == '=' || last == ',') {  // a null value
        ++idx;
        rewrite = true;
      }
      last = ',';
      ++p;
      continue;
    }
    std::string word;
    bool quoted = false;
    const std::size_t p0 = p;  // the item's start
    if (c == '"' || c == '\'') {
      const std::size_t e = text.find(c, p + 1);
      // a doubled delimiter is one quote character in the value (gfortran: "A""B" is A"B); the shared reader ends
      // the value there
      if (e + 1 < text.size() && text[e + 1] == c) no("a doubled quote in a quoted value");
      word = text.substr(p, e + 1 - p);
      quoted = true;
      p = e + 1;
    } else {
      std::size_t e = p;
      while (e < text.size() && std::string(" \t\n\r,/=\"'\v\f").find(text[e]) == std::string::npos) ++e;
      word = text.substr(p, e - p);
      p = e;
    }
    if (!quoted) {  // a name when '=' follows
      std::size_t q = p;
      while (q < text.size() && (text[q] == ' ' || text[q] == '\t' || text[q] == '\n' || text[q] == '\r')) ++q;
      if (q < text.size() && text[q] == '=') {
        static const char* const kNameChars = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_";
        if (word.empty() || !std::isalpha(static_cast<unsigned char>(word[0])) ||
            word.find_first_not_of(kNameChars) != std::string::npos)
          no("the name '" + word + "' (a subscript, a component or another form)");
        cur = upper(word);
        // the shared reader takes the name from a record that starts with it and has its '=' (noahmp_tables.cpp
        // parse_table_file: line.find('=')); a name after values on its record, or its '=' on the next record, is
        // written out in that form
        const std::size_t bol = p0 == 0 ? 0 : text.rfind('\n', p0 - 1) + 1;
        if (text.find_first_not_of(" \t\r", bol) != p0 || rec_of[p0] != rec_of[q]) rewrite = true;
        if (g->v.count(cur)) rewrite = true;  // a second assignment: merged below, the later values win
        else g->order.push_back(cur);
        g->v[cur];
        idx = 0;
        last = '=';
        p = q + 1;
        continue;
      }
      if (word.empty()) no("an '=' without a name");
    }
    if (cur.empty()) no("a value before the first name");
    last = 'v';
    // the CHARACTER variables of the namelists (NoahmpReadTableMod.F90:42-43, 84); a quoted value of a REAL or an
    // INTEGER stops gfortran's read
    const bool chr = cur == "DATASET_IDENTIFIER" || cur == "VEG_DATASET_DESCRIPTION" || cur == "SLTYPE";
    if (quoted) {
      if (!chr) no("the quoted value " + word + " of " + cur);
      put(word);
      continue;
    }
    // r* alone: r null values; r* right before a quoted value: r copies of it (gfortran: SLTYPE = 1*"STAS")
    if (const std::size_t star = word.find('*'); star + 1 == word.size() && star > 0 &&
                                                  word.find_first_not_of("0123456789") == star) {
      const long r = std::strtol(word.c_str(), nullptr, 10);
      if (r <= 0 || r > 100000) no("the value '" + word + "'");
      rewrite = true;
      if (p < text.size() && (text[p] == '"' || text[p] == '\'')) {
        const char d = text[p];
        const std::size_t e = text.find(d, p + 1);
        if (e + 1 < text.size() && text[e + 1] == d) no("a doubled quote in a quoted value");
        const std::string qv = text.substr(p, e + 1 - p);
        if (!chr) no("the quoted value " + qv + " of " + cur);
        p = e + 1;
        for (long k = 0; k < r; ++k) put(qv);
        continue;
      }
      idx += std::size_t(r);
      continue;
    }
    std::string val;
    long repeat = 1;
    if (!list_directed_real_text(word, val, repeat) || repeat > 100000) no("the value '" + word + "'");
    const std::string cpart = word.substr(word.find('*') == std::string::npos ? 0 : word.find('*') + 1);
    if (ints.count(cur)) {
      // an INTEGER: [sign]digits only
      const std::size_t d0 = (cpart[0] == '+' || cpart[0] == '-') ? 1 : 0;
      if (d0 == cpart.size() || cpart.find_first_not_of("0123456789", d0) != std::string::npos)
        no("the value '" + word + "' of the INTEGER " + cur);
      // a default INTEGER: a value outside it stops gfortran's read (Integer overflow); the shared reader would wrap
      std::size_t nz0 = cpart.find_first_not_of('0', d0);
      if (nz0 == std::string::npos) nz0 = cpart.size();
      if (cpart.size() - nz0 > 10 ||
          (cpart.size() - nz0 == 10 && cpart.compare(nz0, 10, cpart[0] == '-' ? "2147483648" : "2147483647") > 0))
        no("the value '" + word + "' of the INTEGER " + cur + " (outside a default INTEGER)");
      val = cpart;
    } else {
      real x = 0;
      if (!c_strtoreal_whole(val, x)) no("the value '" + word + "'");
      if (cur == "NROOT") {
        // NROOT is REAL in MPAS (NoahmpReadTableMod.F90:55) and used only through an integer assignment, which
        // truncates (WaterVarInTransferMod.F90:146 NumSoilLayerRoot = NROOT_TABLE(VegType)); the shared reader
        // takes it with strtol: written as that integer
        if (!(std::fabs(double(x)) < 2147483648.0)) no("the value '" + word + "' of NROOT");
        val = std::to_string(static_cast<long>(std::trunc(double(x))));
      }
    }
    if (repeat != 1 || val != word) rewrite = true;
    for (long r = 0; r < repeat; ++r) put(val);
  }
  if (g) no("a group without its closing '/'");
  if (!rewrite) return orig;  // the reader takes the file as it is
  std::string out;
  for (const auto& gr : groups) {
    out += "&" + gr.name + "\n";
    for (const auto& k : gr.order) {
      const auto& vec = gr.v.at(k);
      std::string line = " " + k + " =";
      for (std::size_t i = 0; i < vec.size(); ++i) {
        if (!vec[i])
          no("a null value of " + k + " (element " + std::to_string(i + 1) + ") that no earlier assignment set");
        line += (i ? ", " : " ") + *vec[i];
      }
      out += line + "\n";
    }
    out += "/\n";
  }
  return out;
}

void init_lsm_noahmp(bool config_do_restart, const std::string& mminlu, const std::string& table_dir, real dt,
                     NoahmpPools& p, NoahmpIoState& io) {
  // LI:107-141 noahmp_read_dimensions
  const int its = 1, ite = p.nCellsSolve;
  io.nsoil = p.nSoilLevels;
  io.nsnow = p.nSnowLevels;
  if (io.nsoil != nm::kMaxSoilLayers || io.nsnow != nm::kMaxSnowLayers)
    throw Error("init_lsm_noahmp: Noah-MP is ported for nSoilLevels = " + std::to_string(nm::kMaxSoilLayers) +
                " and nSnowLevels = " + std::to_string(nm::kMaxSnowLayers) + " (the run has " +
                std::to_string(io.nsoil) + " and " + std::to_string(io.nsnow) + ")");
  // LI:208-212: the options MPAS stops on (soil 4, crop, irr, irrm, tdrn > 0) and the others without a verified port
  // are refused by check_physics_supported (noahmp_options_refused)
  // NoahmpIOVarInitDefault (NoahmpIOVarInitMod.F90:466-480): t2mvxy, t2mbxy, t2mxy, q2mvxy, q2mbxy, q2mxy are
  // undefined_real until noahmp_init or a land step sets them
  for (WorkArray* a : {&io.t2mvxy, &io.t2mbxy, &io.t2mxy, &io.q2mvxy, &io.q2mbxy, &io.q2mxy})
    a->assign(std::size_t(ite - its + 1), nm::undefined_real);
  // LI:71-74: llanduse = mminlu; NoahmpReadTable
  // the table as the namelist read takes it, in the forms CPPWRF's reader reads the same way: when it differs from the
  // file (a D exponent, a repeat count, ...), the reader reads that rewritten copy
  std::string read_dir = table_dir;
  std::filesystem::path tmp;
  {
    const std::string file = table_dir + "/NoahmpTable.TBL";
    const std::string as_read = noahmp_table_as_read(file);
    std::ifstream f(file);
    std::stringstream raw;
    raw << f.rdbuf();
    std::string orig = raw.str();
    if (!orig.empty() && orig.back() != '\n') orig += '\n';
    if (!as_read.empty() && as_read != orig) {
      std::string t = (std::filesystem::temp_directory_path() / "cppmpas_noahmp_XXXXXX").string();
      if (!mkdtemp(t.data())) throw Error("init_lsm_noahmp: cannot make a scratch directory for NoahmpTable.TBL");
      tmp = t;
      std::ofstream(tmp / "NoahmpTable.TBL") << as_read;
      read_dir = tmp.string();
    }
  }
  const bool table_read = nm::read_noahmp_tables(read_dir, mminlu, io.tables);
  if (!tmp.empty()) std::filesystem::remove_all(tmp);
  if (!table_read)
    throw Error("init_lsm_noahmp: NoahmpReadTable: cannot read " + table_dir +
                "/NoahmpTable.TBL for the land-use data set '" + mminlu + "' (USGS or MODIFIED_IGBP_MODIS_NOAH)");
  const nm::NoahmpTables& tb = io.tables;
#if defined(CPPMPAS_USE_CUDA)
  io.tables_k.set(io.tables);  // where the kernels read them (NoahmpIoState); the tables do not change after this
#endif

  // LI:259-265: restart_flag, sf_urban_physics, fndsnowh = .true., dtbl = the time step
  io.restart_flag = config_do_restart;
  io.dtbl = dt;
  // LI:293-305: areaxy, xlat, xlong (xlat from latCell, read in the kernel); LI:309-320: with iopt_soil > 1 the soil
  // composition soilcl1-4, soilcomp (the mesh pool's, read in the kernel: NoahmpPools)
  // LI:310-321: isltyp, ivgtyp (the pools'), dzs(1:nsoil) of the first cell
  for (int ns = 1; ns <= io.nsoil; ++ns) io.dzs[ns - 1] = p.dzs(ns, its);
  if (p.iopt.soil == 2) {  // CI:117-120 index the soil tables with nint(soilcl1-4): a category NoahmpTable.TBL has
    for (int i = its; i <= ite; ++i)
      for (const FView<const real>* cl : {&p.soilcl1, &p.soilcl2, &p.soilcl3, &p.soilcl4})
        if (!((*cl)(i) >= real(0.5) && (*cl)(i) < nm::kMaxSoilCats + real(0.5)))
          throw Error("init_lsm_noahmp: config_noahmp_iopt_soil = 2 with a soil texture class (soilcl1-4) outside "
                      "NoahmpTable.TBL at cell " + std::to_string(i));
  }
  if (io.restart_flag) return;  // LI:336

  for (int i = its; i <= ite; ++i) {
    if (p.isltyp(i) < 1 || p.isltyp(i) > nm::kMaxSoilCats || p.ivgtyp(i) < 1 || p.ivgtyp(i) > tb.nveg)
      throw Error("init_lsm_noahmp: a soil or vegetation category outside NoahmpTable.TBL at cell " +
                  std::to_string(i) + " (isltyp " + std::to_string(p.isltyp(i)) + ", ivgtyp " +
                  std::to_string(p.ivgtyp(i)) + ")");
  }

  const NoahmpPools P = p;
  const nm::NoahmpTables* T = noahmp_tables_ptr(io);
  const int nsoil = io.nsoil, nsnow = io.nsnow;
  real dzs[4];
  for (int k = 0; k < 4; ++k) dzs[k] = io.dzs[k];
  real* t2mvxy = io.t2mvxy.data();
  real* t2mbxy = io.t2mbxy.data();
  real* t2mxy = io.t2mxy.data();
  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {
    const nm::NoahmpTables& tb = *T;
    constexpr real hlice = real(3.335E5);  // LI:254
    // LI:391-425: the soil liquid water content, on the pool arrays (gravity, svpt0 of mpas_atmphys_constants)
    if (P.ivgtyp(i) == tb.isice && P.xice(i) <= real(0.)) {
      for (int ns = 1; ns <= nsoil; ++ns) {
        P.smois(ns, i) = real(1.);
        P.sh2o(ns, i) = real(0.);
        P.tslb(ns, i) = sel_min(P.tslb(ns, i), real(263.15));
      }
    } else {
      const real bexp = tb.bexp[P.isltyp(i)];
      const real smcmax = tb.smcmax[P.isltyp(i)];
      const real psisat = tb.psisat[P.isltyp(i)];
      for (int ns = 1; ns <= nsoil; ++ns)
        if (P.smois(ns, i) > smcmax) P.smois(ns, i) = smcmax;
      if (bexp > real(0.) && smcmax > real(0.) && psisat > real(0.)) {
        for (int ns = 1; ns <= nsoil; ++ns) {
          if (P.tslb(ns, i) < real(273.149)) {
            real fk = libm::pow((hlice / (pc::gravity * (-psisat))) * ((P.tslb(ns, i) - pc::svpt0) / P.tslb(ns, i)),
                                -1 / bexp) *
                      smcmax;
            fk = sel_max(fk, real(0.02));
            P.sh2o(ns, i) = sel_min(fk, P.smois(ns, i));
          } else {
            P.sh2o(ns, i) = P.smois(ns, i);
          }
        }
      } else {
        for (int ns = 1; ns <= nsoil; ++ns) P.sh2o(ns, i) = P.smois(ns, i);
      }
    }

    // LI:428-440: the NoahmpIO copies NoahmpInitMain reads (lai is not copied: NoahmpIOVarInitDefault's
    // undefined_real)
    real tsk = P.skintemp(i), snow = P.snow(i), snowh = P.snowh(i), lai = nm::undefined_real;
    const real xice = P.xice(i);
    real sh2o[4], smois[4], tslb[4];
    for (int ns = 1; ns <= nsoil; ++ns) {
      sh2o[ns - 1] = P.sh2o(ns, i);
      smois[ns - 1] = P.smois(ns, i);
      tslb[ns - 1] = P.tslb(ns, i);
    }
    const int ivgtyp = P.ivgtyp(i), isltyp = P.isltyp(i);

    // NoahmpInitMain (IM:13-252), restart_flag = .false., fndsnowh = .true.
    constexpr real grav0 = real(9.81), t0 = real(273.15);  // IM:24-26
    if (snow < real(0.0)) snow = real(0.0);  // IM:44-55
    if (snowh < real(0.0)) snowh = real(0.0);
    if ((snow > real(0.0)) && (snowh == real(0.0))) snowh = snow * real(0.005);
    if ((snowh > real(0.0)) && (snow == real(0.0))) snow = snowh / real(0.005);
    if (snow > real(2000.0)) {
      snowh = snowh * real(2000.0) / snow;
      snow = real(2000.0);
    }
    // IM:57-64: isltyp >= 1 (checked on the host above)
    if ((ivgtyp == tb.isice) && (xice <= real(0.0))) {  // IM:66-96
      for (int ns = 0; ns < nsoil; ++ns) {
        smois[ns] = real(1.0);
        sh2o[ns] = real(0.0);
        tslb[ns] = sel_min(tslb[ns], real(263.15));
      }
      snow = sel_max(snow, real(10.0));
      snowh = snow * real(0.01);
    } else {
      const real bexp = tb.bexp[isltyp];
      const real smcmax = tb.smcmax[isltyp];
      const real psisat = tb.psisat[isltyp];
      for (int ns = 0; ns < nsoil; ++ns)
        if (smois[ns] > smcmax) smois[ns] = smcmax;
      if ((bexp > real(0.0)) && (smcmax > real(0.0)) && (psisat > real(0.0))) {
        for (int ns = 0; ns < nsoil; ++ns) {
          if (tslb[ns] < real(273.149)) {
            real fk = libm::pow(((hlice / (grav0 * (-psisat))) * ((tslb[ns] - t0) / tslb[ns])), -1 / bexp) * smcmax;
            fk = sel_max(fk, real(0.02));
            sh2o[ns] = sel_min(fk, smois[ns]);
          } else {
            sh2o[ns] = smois[ns];
          }
        }
      } else {
        for (int ns = 0; ns < nsoil; ++ns) sh2o[ns] = smois[ns];
      }
    }

    // IM:98-218
    real qtdrain = real(0.0);
    real tvxy = tsk, tgxy = tsk;
    if ((snow > real(0.0)) && (CPPMPAS_GT32(tsk, t0))) tvxy = t0;
    if ((snow > real(0.0)) && (CPPMPAS_GT32(tsk, t0))) tgxy = t0;
    real canwat = real(0.0);
    const real canliqxy = canwat, canicexy = real(0.0), eahxy = real(2000.0);
    real tahxy = tsk, t2mv = tsk, t2mb = tsk, t2m = tsk;
    if ((snow > real(0.0)) && (CPPMPAS_GT32(tsk, t0))) tahxy = t0;
    if ((snow > real(0.0)) && (CPPMPAS_GT32(tsk, t0))) t2mv = t0;
    if ((snow > real(0.0)) && (CPPMPAS_GT32(tsk, t0))) t2mb = t0;
    if ((snow > real(0.0)) && (CPPMPAS_GT32(tsk, t0))) t2m = t0;
    const real cmxy = real(0.0), chxy = real(0.0), fwetxy = real(0.0), sneqvoxy = real(0.0), alboldxy = real(0.65), qsnowxy = real(0.0), qrainxy = real(0.0),
               wslakexy = real(0.0);
    real waxy, wtxy, zwtxy;  // iopt_runsub /= 5 (IM:145-152; 5 is refused)
    waxy = real(4900.0);
    wtxy = waxy;
    zwtxy = (real(25.0) + real(2.0)) - waxy / 1000 / real(0.2);
    const bool urbanpt_flag = (ivgtyp == tb.isurban) || (ivgtyp > tb.urbtype_beg);  // IM:139-143
    real xsaixy, lfmassxy, stmassxy, rtmassxy, woodxy, stblcpxy, fastcpxy, grainxy, gddxy;
    if ((ivgtyp == tb.isbarren) || (ivgtyp == tb.isice) || ((P.sf_urban_physics == 0) && urbanpt_flag) ||
        (ivgtyp == tb.iswater)) {  // IM:145-160 (cropcat = 0: NoahmpIO only)
      lai = real(0.0);
      xsaixy = real(0.0);
      lfmassxy = real(0.0);
      stmassxy = real(0.0);
      rtmassxy = real(0.0);
      woodxy = real(0.0);
      stblcpxy = real(0.0);
      fastcpxy = real(0.0);
      grainxy = real(1.0e-10);
      gddxy = 0;
    } else {  // IM:161-176 (iopt_crop = 0, iopt_irr = 0: IM:178-218 do not run)
      if ((lai > 100) || (lai < 0)) lai = real(0.0);
      lai = sel_max(lai, real(0.05));
      xsaixy = sel_max(real(0.1) * lai, real(0.05));
      lfmassxy = lai * real(1000.0) / sel_max(tb.sla[ivgtyp], real(1.0));
      stmassxy = xsaixy * real(1000.0) / real(3.0);
      rtmassxy = real(500.0);
      woodxy = real(500.0);
      stblcpxy = real(1000.0);
      fastcpxy = real(1000.0);
      grainxy = real(1.0e-10);
      gddxy = 0;
    }
    real zsoil[4];  // IM:222-225
    zsoil[0] = -dzs[0];
    for (int ns = 2; ns <= nsoil; ++ns) zsoil[ns - 1] = zsoil[ns - 2] - dzs[ns - 1];

    // NoahmpSnowInitMain (SI:13-82) for this cell; zsnsoxy keeps NoahmpIOVarInitDefault's undefined_real above the
    // top snow layer (SI:73-76 set isnowxy+1..nsoil only)
    int isnowxy = 0;
    real dzsno[3] = {nm::undefined_real, nm::undefined_real, nm::undefined_real};  // (-2:0) at [iz + 2]
    real dzsnso[7];                                                                // (-2:4) at [iz + 2]
    if (snowh < real(0.025)) {
      isnowxy = 0;
      for (int iz = 0; iz < 3; ++iz) dzsno[iz] = real(0.0);
    } else {
      if ((snowh >= real(0.025)) && (snowh <= real(0.05))) {
        isnowxy = -1;
        dzsno[2] = snowh;
      } else if ((snowh > real(0.05)) && (snowh <= real(0.10))) {
        isnowxy = -2;
        dzsno[1] = snowh / real(2.0);
        dzsno[2] = snowh / real(2.0);
      } else if ((snowh > real(0.10)) && (snowh <= real(0.25))) {
        isnowxy = -2;
        dzsno[1] = real(0.05);
        dzsno[2] = snowh - dzsno[1];
      } else if ((snowh > real(0.25)) && (snowh <= real(0.45))) {
        isnowxy = -3;
        dzsno[0] = real(0.05);
        dzsno[1] = real(0.5) * (snowh - dzsno[0]);
        dzsno[2] = real(0.5) * (snowh - dzsno[0]);
      } else if (snowh > real(0.45)) {
        isnowxy = -3;
        dzsno[0] = real(0.05);
        dzsno[1] = real(0.20);
        dzsno[2] = snowh - dzsno[1] - dzsno[0];
      } else {
        kernel_fail("NoahmpSnowInitMain: problem with the logic assigning snow layers.");  // SI:51-53 (stop)
      }
    }
    real tsno[3] = {real(0.0), real(0.0), real(0.0)}, snice[3] = {real(0.0), real(0.0), real(0.0)}, snliq[3] = {real(0.0), real(0.0), real(0.0)};
    for (int iz = isnowxy + 1; iz <= 0; ++iz) {
      tsno[iz + 2] = tgxy;
      snliq[iz + 2] = real(0.0);
      snice[iz + 2] = real(1.0) * dzsno[iz + 2] * (snow / snowh);
    }
    for (int iz = isnowxy + 1; iz <= 0; ++iz) dzsnso[iz + 2] = -dzsno[iz + 2];
    dzsnso[1 + 2] = zsoil[0];
    for (int iz = 2; iz <= nsoil; ++iz) dzsnso[iz + 2] = zsoil[iz - 1] - zsoil[iz - 2];
    real zsnso[7];
    for (int iz = 0; iz < 7; ++iz) zsnso[iz] = nm::undefined_real;
    zsnso[isnowxy + 1 + 2] = dzsnso[isnowxy + 1 + 2];
    for (int iz = isnowxy + 2; iz <= nsoil; ++iz) zsnso[iz + 2] = zsnso[iz - 1 + 2] + dzsnso[iz + 2];

    // LI:446-538: the time-varying Noah-MP variables back to the pools
    P.isnowxy(i) = isnowxy;
    P.snow(i) = snow;
    P.snowh(i) = snowh;
    P.snowc(i) = real(0.);
    if (P.snow(i) > real(0.)) P.snowc(i) = real(1.);
    for (int ns = 1; ns <= nsoil; ++ns) {
      P.sh2o(ns, i) = sh2o[ns - 1];
      P.smois(ns, i) = smois[ns - 1];
      P.tslb(ns, i) = tslb[ns - 1];
    }
    for (int ns = 1; ns <= nsnow; ++ns) {  // n = ns - nsnow: -2..0 at [ns - 1]
      P.tsnoxy(ns, i) = tsno[ns - 1];
      P.snicexy(ns, i) = snice[ns - 1];
      P.snliqxy(ns, i) = snliq[ns - 1];
      P.zsnsoxy(ns, i) = zsnso[ns - 1];
    }
    for (int ns = nsnow + 1; ns <= nsoil + nsnow; ++ns) P.zsnsoxy(ns, i) = zsnso[ns - 1];
    P.canwat(i) = canwat;
    P.lai(i) = lai;
    P.alboldxy(i) = alboldxy;
    P.canicexy(i) = canicexy;
    P.canliqxy(i) = canliqxy;
    P.chxy(i) = chxy;
    P.cmxy(i) = cmxy;
    P.eahxy(i) = eahxy;
    P.fastcpxy(i) = fastcpxy;
    P.fwetxy(i) = fwetxy;
    P.gddxy(i) = gddxy;
    P.grainxy(i) = grainxy;
    P.lfmassxy(i) = lfmassxy;
    P.qrainxy(i) = qrainxy;
    P.qsnowxy(i) = qsnowxy;
    P.rtmassxy(i) = rtmassxy;
    P.sneqvoxy(i) = sneqvoxy;
    P.stblcpxy(i) = stblcpxy;
    P.stmassxy(i) = stmassxy;
    P.tahxy(i) = tahxy;
    P.tgxy(i) = tgxy;
    P.tvxy(i) = tvxy;
    P.waxy(i) = waxy;
    P.woodxy(i) = woodxy;
    P.wslakexy(i) = wslakexy;
    P.wtxy(i) = wtxy;
    P.xsaixy(i) = xsaixy;
    P.zwtxy(i) = zwtxy;
    P.qtdrain(i) = qtdrain;
    P.t2mbxy(i) = t2mb;
    P.t2mvxy(i) = t2mv;
    P.t2mxy(i) = t2m;
    t2mbxy[i - 1] = t2mb;  // NoahmpIO keeps them (lsm_noahmp_toMPAS writes them back every step)
    t2mvxy[i - 1] = t2mv;
    t2mxy[i - 1] = t2m;
    // LI:527-538: the irrigation fields (NoahmpIOVarInitDefault's zeros; iopt_irr = 0 leaves them)
    P.irnumsi(i) = 0;
    P.irwatsi(i) = real(0.0);
    P.ireloss(i) = real(0.0);
    P.irrsplh(i) = real(0.0);
    P.irnummi(i) = 0;
    P.irwatmi(i) = real(0.0);
    P.irmivol(i) = real(0.0);
    P.irnumfi(i) = 0;
    P.irwatfi(i) = real(0.0);
    P.irfivol(i) = real(0.0);
  });
}

// ---------------------------------------------------------------------------------------------------------------
// DL:1048-1083 driver_lsm_noahmp
void driver_lsm_noahmp(int itimestep, int year, int month, int day, real curr_julday, real xice_threshold,
                       NoahmpPools& p, NoahmpIoState& io, int its, int ite) {
  (void)month;
  (void)day;  // jmonth, jday: the urban irrigation only (DM:186-197; iri_urban is never 1, see the header)
  StepScalars s;
  s.itimestep = itimestep;  // DL:120-130 (soiltstep = 0)
  s.julian = curr_julday;
  s.xice_threshold = xice_threshold;
  s.dtbl = io.dtbl;
  s.nsoil = io.nsoil;
  s.nsnow = io.nsnow;
  // DM:53-61: soil_update_steps = max(nint(soiltstep / dtbl), 1), soiltstep = 0
  s.soil_update_steps = int(std::lround(real(0.0) / s.dtbl));  // NINT: lround
  s.soil_update_steps = s.soil_update_steps > 1 ? s.soil_update_steps : 1;
  s.calculate_soil = (s.itimestep % s.soil_update_steps == 0);  // DM:89
  s.yearlen = 365;  // DM:107-117
  if (year % 4 == 0) {
    s.yearlen = 366;
    if (year % 100 == 0) {
      s.yearlen = 365;
      if (year % 400 == 0) s.yearlen = 366;
    }
  }
  s.zsoil[0] = -io.dzs[0];  // DM:129-132
  for (int k = 2; k <= s.nsoil; ++k) s.zsoil[k - 1] = -io.dzs[k - 1] + s.zsoil[k - 2];

  const NoahmpPools* PP = kernel_ptr_kept(p, io.pools_k);
  const nm::NoahmpTables* T = noahmp_tables_ptr(io);
  real* io_t2mvxy = io.t2mvxy.data();
  real* io_t2mbxy = io.t2mbxy.data();
  real* io_t2mxy = io.t2mxy.data();
  real* io_q2mvxy = io.q2mvxy.data();
  real* io_q2mbxy = io.q2mbxy.data();
  real* io_q2mxy = io.q2mxy.data();
  const int first = its;
  column_for(its, ite, kNoahmpColumnBytes, [=] CPPMPAS_LAMBDA(int i, const ColumnWork& work) {
    CPPMPAS_COLUMN_SLOTS(work, i)
    const NoahmpPools& P = *PP;
    const nm::NoahmpTables& tb = *T;
    const int nsoil = s.nsoil, nsnow = s.nsnow;
    const int io_i = i - first;

    // DM:62-87: the accumulators of the soil time step (soil_update_steps = 1: every step, every cell); the
    // acc_etranixy layers are NoahmpIO's only
    P.acc_ssoilxy(i) = real(0.0);
    P.acc_qinsurxy(i) = real(0.0);
    P.acc_qsevaxy(i) = real(0.0);
    P.acc_dwaterxy(i) = real(0.0);
    P.acc_prcpxy(i) = real(0.0);
    P.acc_ecanxy(i) = real(0.0);
    P.acc_etranxy(i) = real(0.0);
    P.acc_edirxy(i) = real(0.0);

    if (s.itimestep == 1) {  // DM:135-155: initialisation over the ocean
      if ((P.xland(i) - real(1.5)) >= real(0.0)) {  // open water point
        P.smstav(i) = real(1.0);
        P.smstot(i) = real(1.0);
        for (int k = 1; k <= nsoil; ++k) {
          P.smois(k, i) = real(1.0);
          P.tslb(k, i) = real(273.16);
        }
      } else {
        if (P.xice(i) == real(1.0)) {  // sea-ice case
          P.smstav(i) = real(1.0);
          P.smstot(i) = real(1.0);
          for (int k = 1; k <= nsoil; ++k) P.smois(k, i) = real(1.0);
        }
      }
    }

    // DM:157-226 (iloop)
    bool land = false;
    if (P.xice(i) >= s.xice_threshold) {  // sea-ice point (ice = 1: NoahmpIO only)
      for (int k = 1; k <= nsoil; ++k) P.sh2o(k, i) = real(1.0);
      P.lai(i) = real(0.01);
    } else if (!((P.xland(i) - real(1.5)) >= real(0.0))) {  // not an open water point
      land = true;
    }

    if (land) {
      CPPMPAS_COLUMN_OBJECT(nm::NoahmpType, noahmp)
      // ConfigVarInitDefault, ForcingVarInitDefault, EnergyVarInitDefault, WaterVarInitDefault,
      // BiochemVarInitDefault (physics_noahmp/src/*VarInitMod.F90, MPAS's revision: EnergyVarInitMod.F90:216-217
      // leaves AlbedoSoilDir / AlbedoSoilDif undefined_real)
      noahmp.InitDefault();
      noahmp.energy.state.AlbedoSoilDir.fill(nm::undefined_real);
      noahmp.energy.state.AlbedoSoilDif.fill(nm::undefined_real);
      auto& dom = noahmp.config.domain;
      auto& nml = noahmp.config.nmlist;
      dom.MpasRevision = true;

      // lsm_noahmp_sounding_fromMPAS (DL:595-640) at k = kts (and p8w at k = 2): the levels the transfers read
      const real qv1 = P.scalars(P.index_qv, 1, i);
      const real dz8w = P.zgrid(2, i) - P.zgrid(1, i);
      const real t_phy = (P.theta_m(1, i) / (real(1.) + pc::R_v / pc::R_d * qv1)) * P.exner(1, i);
      const real u_phy = P.uReconstructZonal(1, i), v_phy = P.uReconstructMeridional(1, i);
      real p8w1, p8w2;
      {
        const real z0 = P.zgrid(1, i);
        const real z1 = real(0.5) * (P.zgrid(1, i) + P.zgrid(2, i));
        const real z2 = real(0.5) * (P.zgrid(2, i) + P.zgrid(3, i));
        const real w1 = (z0 - z2) / (z1 - z2);
        const real w2 = real(1.) - w1;
        real totm = P.pressure_p(1, i) + P.pressure_base(1, i);
        real totp = P.pressure_p(2, i) + P.pressure_base(2, i);
        p8w1 = w1 * totm + w2 * totp;
        const int k = 2;
        totm = P.pressure_p(k - 1, i) + P.pressure_base(k - 1, i);
        totp = P.pressure_p(k, i) + P.pressure_base(k, i);
        const real mult = real(1.) / (P.zgrid(k + 1, i) - P.zgrid(k - 1, i));
        const real fzm = mult * (P.zgrid(k, i) - P.zgrid(k - 1, i));
        const real fzp = mult * (P.zgrid(k + 1, i) - P.zgrid(k, i));
        p8w2 = fzm * totp + fzp * totm;
      }
      // lsm_noahmp_fromMPAS (DL:209-245): swdown and the precipitation of the step
      const real swdown = P.gsw(i) / (real(1.) - P.sfc_albedo(i));
      real rainbl = real(0.);
      real sr = real(0.), mp_rainnc = real(0.), mp_snow = real(0.), mp_graup = real(0.), mp_rainc = real(0.);
      if (P.microp) {
        sr = P.sr(i);
        rainbl = rainbl + P.rainncv(i);
        mp_rainnc = P.rainncv(i);
        mp_snow = P.snowncv(i);
        mp_graup = P.graupelncv(i);
      }
      if (P.convection) {
        rainbl = rainbl + P.raincv(i);
        mp_rainc = P.raincv(i);
      }
      const real mp_shcv = real(0.), mp_hail = real(0.);
      real vegfra = P.vegfra(i), gvfmax = P.shdmax(i);

      // ConfigVarInTransfer (CI:16-163)
      nml.OptDynamicVeg = P.iopt.dveg;
      nml.OptRainSnowPartition = P.iopt.snf;
      nml.OptSoilWaterTranspiration = P.iopt.btr;
      nml.OptGroundResistanceEvap = P.iopt.rsf;
      nml.OptSurfaceDrag = P.iopt.sfc;
      nml.OptStomataResistance = P.iopt.crs;
      nml.OptSnowAlbedo = P.iopt.alb;
      nml.OptCanopyRadiationTransfer = P.iopt.rad;
      nml.OptSnowSoilTempTime = P.iopt.stc;
      nml.OptSnowThermConduct = P.iopt.tksno;
      nml.OptSoilTemperatureBottom = P.iopt.tbot;
      nml.OptSoilSupercoolWater = P.iopt.frz;
      nml.OptSoilPermeabilityFrozen = P.iopt.inf;
      nml.OptDynVicInfiltration = P.iopt.infdv;
      nml.OptTileDrainage = P.iopt.tdrn;
      nml.OptIrrigation = P.iopt.irr;
      nml.OptIrrigationMethod = P.iopt.irrm;
      nml.OptCropModel = P.iopt.crop;
      nml.OptSoilProperty = P.iopt.soil;
      nml.OptPedotransfer = P.iopt.pedo;
      nml.OptRunoffSurface = P.iopt.runsrf;
      nml.OptRunoffSubsurface = P.iopt.runsub;
      nml.OptGlacierTreatment = P.iopt.gla;
      // MPAS's revision has no OptSnowCompaction / OptSnowCoverGround / OptWetlandModel: its code is option 1 /
      // option 1 / off (SnowWaterMainMod.F90: SnowpackCompaction; EnergyMainMod.F90:196: SnowCoverGroundNiu07)
      nml.OptSnowCompaction = 1;
      nml.OptSnowCoverGround = 1;
      nml.OptWetlandModel = 0;
      dom.SurfaceType = 1;
      dom.NumSwRadBand = 2;
      dom.SoilColor = 4;
      dom.NumCropGrowStage = 8;
      dom.FlagSoilProcess = s.calculate_soil;
      dom.NumSoilTimeStep = s.soil_update_steps;
      dom.NumSnowLayerMax = nsnow;
      dom.NumSnowLayerNeg = P.isnowxy(i);
      dom.NumSoilLayer = nsoil;
      dom.GridIndexI = i;
      dom.GridIndexJ = 1;
      dom.MainTimeStep = s.dtbl;
      dom.SoilTimeStep = s.dtbl * s.soil_update_steps;
      dom.GridSize = nm::undefined_real;  // NoahmpIO%DX: set nowhere in MPAS (NoahmpIOVarInitDefault)
      dom.IsModisLanduse = tb.is_modis_landuse;  // LandUseDataName = llanduse
      dom.VegType = P.ivgtyp(i);
      dom.CropType = nm::undefined_int;  // cropcat: NoahmpInitMain leaves it undefined on a vegetated point
      dom.IndicatorIceSfc = 0;
      dom.DayJulianInYear = s.julian;
      dom.NumDayInYear = s.yearlen;
      dom.Latitude = P.latCell(i);  // LI:296-300 (radians)
      dom.RefHeightAboveSfc = dz8w * real(0.5);
      dom.ThicknessAtmosBotLayer = dz8w;
      dom.CosSolarZenithAngle = P.coszr(i);
      dom.IndexWaterPoint = tb.iswater;
      dom.IndexBarrenPoint = tb.isbarren;
      dom.IndexIcePoint = tb.isice;
      dom.IndexCropPoint = tb.iscrop;
      dom.IndexEBLForest = tb.eblforest;
      dom.RunoffSlopeType = 1;  // NoahmpIO%slopetyp (NoahmpIOVarInitMod.F90:838)
      dom.DepthSoilTempBottom = tb.zbot;
      if (P.iopt.soil == 1) {  // CI:114-123
        for (int k = 1; k <= nsoil; ++k) dom.SoilType(k) = P.isltyp(i);  // soil type same in all layers
      } else if (P.iopt.soil == 2) {
        dom.SoilType(1) = nint_lround(P.soilcl1(i));
        dom.SoilType(2) = nint_lround(P.soilcl2(i));
        dom.SoilType(3) = nint_lround(P.soilcl3(i));
        dom.SoilType(4) = nint_lround(P.soilcl4(i));
      } else if (P.iopt.soil == 3) {
        for (int k = 1; k <= nsoil; ++k) dom.SoilType(k) = P.isltyp(i);  // to initialize with default
      }
      for (int k = 1; k <= nsoil; ++k) dom.DepthSoilLayer(k) = s.zsoil[k - 1];
      for (int iz = -nsnow + 1; iz <= nsoil; ++iz) dom.DepthSnowSoilLayer(iz) = P.zsnsoxy(iz + nsnow, i);
      if ((P.ivgtyp(i) == tb.isurban) || (P.ivgtyp(i) > tb.urbtype_beg)) {  // CI:130-139
        dom.FlagUrban = true;
        if (P.sf_urban_physics == 0) {
          dom.VegType = tb.isurban;
        } else {
          dom.VegType = tb.natural;
          gvfmax = real(0.96) * real(100.0);
        }
      }
      dom.CropType = 0;  // CI:141-150 (iopt_crop = 0)
      bool any_water_soil = false;  // CI:153-157
      for (int k = 1; k <= nsoil; ++k)
        if (dom.SoilType(k) == 14) any_water_soil = true;
      if (any_water_soil && (P.xice(i) == real(0.0)))
        for (int k = 1; k <= nsoil; ++k) dom.SoilType(k) = 7;

      // ForcingVarInTransfer (FI:33-61)
      auto& frc = noahmp.forcing;
      frc.TemperatureAirRefHeight = t_phy;
      frc.WindEastwardRefHeight = u_phy;
      frc.WindNorthwardRefHeight = v_phy;
      frc.SpecHumidityRefHeight = qv1 / (real(1.0) + qv1);
      frc.PressureAirRefHeight = (p8w1 + p8w2) * real(0.5);
      frc.PressureAirSurface = p8w1;
      frc.RadLwDownRefHeight = P.glw(i);
      frc.RadSwDownRefHeight = swdown;
      frc.TemperatureSoilBottom = P.tmn(i);
      const real PrecipTotalRefHeight = rainbl / s.dtbl;
      frc.PrecipConvRefHeight = mp_rainc / s.dtbl;
      frc.PrecipNonConvRefHeight = mp_rainnc / s.dtbl;
      frc.PrecipShConvRefHeight = mp_shcv / s.dtbl;
      frc.PrecipSnowRefHeight = mp_snow / s.dtbl;
      frc.PrecipGraupelRefHeight = mp_graup / s.dtbl;
      frc.PrecipHailRefHeight = mp_hail / s.dtbl;
      real PrecipOtherRefHeight = PrecipTotalRefHeight - frc.PrecipConvRefHeight - frc.PrecipNonConvRefHeight -
                                  frc.PrecipShConvRefHeight;
      PrecipOtherRefHeight = sel_max(real(0.0), PrecipOtherRefHeight);
      frc.PrecipNonConvRefHeight = frc.PrecipNonConvRefHeight + PrecipOtherRefHeight;
      frc.PrecipSnowRefHeight = frc.PrecipSnowRefHeight + PrecipOtherRefHeight * sr;
      // RadSwDirFrac / RadSwVisFrac: not in MPAS's revision (ForcingVarInitDefault's undefined_real): AtmosForcing
      // uses its fixed fractions 0.7 / 0.5 (AtmosForcingMod.F90:80-83)
      frc.RadSwDirFrac = nm::undefined_real;
      frc.RadSwVisFrac = nm::undefined_real;

      // EnergyVarInTransfer (EI:46-126)
      auto& es = noahmp.energy.state;
      auto& ef = noahmp.energy.flux;
      auto& ep = noahmp.energy.param;
      const int vt = dom.VegType;
      es.LeafAreaIndex = P.lai(i);
      es.StemAreaIndex = P.xsaixy(i);
      es.SpecHumiditySfcMean = P.qsfc(i);
      es.TemperatureGrd = P.tgxy(i);
      es.TemperatureCanopy = P.tvxy(i);
      es.SnowAgeNondim = P.taussxy(i);
      es.AlbedoSnowPrev = P.alboldxy(i);
      es.PressureVaporCanAir = P.eahxy(i);
      es.TemperatureCanopyAir = P.tahxy(i);
      es.ExchCoeffShSfc = P.chxy(i);
      es.ExchCoeffMomSfc = P.cmxy(i);
      for (int iz = -nsnow + 1; iz <= 0; ++iz) es.TemperatureSoilSnow(iz) = P.tsnoxy(iz + nsnow, i);
      for (int k = 1; k <= nsoil; ++k) es.TemperatureSoilSnow(k) = P.tslb(k, i);
      es.PressureAtmosCO2 = tb.co2 * frc.PressureAirRefHeight;
      es.PressureAtmosO2 = tb.o2 * frc.PressureAirRefHeight;
      if ((vt == 25) || (vt == 26) || (vt == 27)) {
        es.VegFrac = real(0.0);
        es.LeafAreaIndex = real(0.0);
      }
      ef.HeatGroundTotAcc = P.acc_ssoilxy(i);
      ep.SoilHeatCapacity = tb.csoil;
      ep.SnowAgeFacBats = tb.tau0;
      ep.SnowGrowVapFacBats = tb.grain_growth;
      ep.SnowSootFacBats = tb.dirt_soot;
      ep.SnowGrowFrzFacBats = tb.extra_growth;
      ep.SolarZenithAdjBats = tb.bats_cosz;
      ep.FreshSnoAlbVisBats = tb.bats_vis_new;
      ep.FreshSnoAlbNirBats = tb.bats_nir_new;
      ep.SnoAgeFacDifVisBats = tb.bats_vis_age;
      ep.SnoAgeFacDifNirBats = tb.bats_nir_age;
      ep.SzaFacDirVisBats = tb.bats_vis_dir;
      ep.SzaFacDirNirBats = tb.bats_nir_dir;
      ep.SnowAlbRefClass = tb.class_alb_ref;
      ep.SnowAgeFacClass = tb.class_sno_age;
      ep.SnowAlbFreshClass = tb.class_alb_new;
      ep.UpscatterCoeffSnowDir = tb.betads;
      ep.UpscatterCoeffSnowDif = tb.betais;
      ep.ZilitinkevichCoeff = tb.czil;
      ep.EmissivitySnow = tb.snow_emis;
      for (int ib = 1; ib <= 2; ++ib) ep.EmissivitySoilLake(ib) = tb.eg[ib];
      for (int ib = 1; ib <= nm::kNumRadBands; ++ib) ep.AlbedoLandIce(ib) = tb.albice[ib];
      ep.RoughLenMomSnow = tb.z0sno;
      ep.RoughLenMomSoil = tb.z0soil;
      ep.RoughLenMomLake = tb.z0lake;
      ep.EmissivityIceSfc = tb.eice;
      ep.ResistanceSoilExp = tb.rsurf_exp;
      ep.ResistanceSnowSfc = tb.rsurf_snow;
      ep.VegFracAnnMax = gvfmax / real(100.0);
      ep.VegFracGreen = vegfra / real(100.0);
      ep.TreeCrownRadius = tb.rc[vt];
      ep.HeightCanopyTop = tb.hvt[vt];
      ep.HeightCanopyBot = tb.hvb[vt];
      ep.RoughLenMomVeg = tb.z0mvt[vt];
      ep.CanopyWindExtFac = tb.cwpvt[vt];
      ep.TreeDensity = tb.den[vt];
      ep.CanopyOrientIndex = tb.xl[vt];
      ep.ConductanceLeafMin = tb.bp[vt];
      ep.Co2MmConst25C = tb.kc25[vt];
      ep.O2MmConst25C = tb.ko25[vt];
      ep.Co2MmConstQ10 = tb.akc[vt];
      ep.O2MmConstQ10 = tb.ako[vt];
      ep.RadiationStressFac = tb.rgl[vt];
      ep.ResistanceStomataMin = tb.rs[vt];
      ep.ResistanceStomataMax = tb.rsmax[vt];
      ep.AirTempOptimTransp = tb.topt[vt];
      ep.VaporPresDeficitFac = tb.hs[vt];
      ep.LeafDimLength = tb.dleaf[vt];
      ep.HeatCapacCanFac = tb.cbiom[vt];
      for (int m = 1; m <= 12; ++m) {
        ep.LeafAreaIndexMon(m) = tb.laim[vt][m];
        ep.StemAreaIndexMon(m) = tb.saim[vt][m];
      }
      for (int ib = 1; ib <= nm::kNumRadBands; ++ib) {
        ep.ReflectanceLeaf(ib) = tb.rhol[vt][ib];
        ep.ReflectanceStem(ib) = tb.rhos[vt][ib];
        ep.TransmittanceLeaf(ib) = tb.taul[vt][ib];
        ep.TransmittanceStem(ib) = tb.taus[vt][ib];
        ep.AlbedoSoilSat(ib) = tb.albsat[dom.SoilColor][ib];
        ep.AlbedoSoilDry(ib) = tb.albdry[dom.SoilColor][ib];
        ep.AlbedoLakeFrz(ib) = tb.alblak[ib];
        ep.ScatterCoeffSnow(ib) = tb.omegas[ib];
      }
      for (int k = 1; k <= nsoil; ++k) ep.SoilQuartzFrac(k) = tb.quartz[dom.SoilType(k)];
      if (dom.FlagUrban) ep.SoilHeatCapacity = real(3.0e6);
      // CropType = 0: no crop parameters (EI:120-126)

      // WaterVarInTransfer (WI:46-226), with NoahmpIO's irrigation, groundwater and tile-drainage arrays of
      // NoahmpIOVarInitDefault (0, or undefined_real for smcwtdxy, td_fraction, smoiseq)
      auto& ws = noahmp.water.state;
      auto& wf = noahmp.water.flux;
      auto& wp = noahmp.water.param;
      ws.CanopyLiqWater = P.canliqxy(i);
      ws.CanopyIce = P.canicexy(i);
      ws.CanopyWetFrac = P.fwetxy(i);
      ws.SnowWaterEquiv = P.snow(i);
      ws.SnowWaterEquivPrev = P.sneqvoxy(i);
      ws.SnowDepth = P.snowh(i);
      ws.IrrigationFracFlood = real(0.0);
      ws.IrrigationAmtFlood = real(0.0);
      ws.IrrigationFracMicro = real(0.0);
      ws.IrrigationAmtMicro = real(0.0);
      ws.IrrigationFracSprinkler = real(0.0);
      ws.IrrigationAmtSprinkler = real(0.0);
      ws.WaterTableDepth = P.zwtxy(i);
      ws.SoilMoistureToWT = nm::undefined_real;
      ws.TileDrainFrac = nm::undefined_real;
      ws.WaterStorageAquifer = P.waxy(i);
      ws.WaterStorageSoilAqf = P.wtxy(i);
      ws.WaterStorageLake = P.wslakexy(i);
      ws.IrrigationFracGrid = real(0.0);
      ws.IrrigationCntSprinkler = 0;
      ws.IrrigationCntMicro = 0;
      ws.IrrigationCntFlood = 0;
      for (int iz = -nsnow + 1; iz <= 0; ++iz) {
        ws.SnowIce(iz) = P.snicexy(iz + nsnow, i);
        ws.SnowLiqWater(iz) = P.snliqxy(iz + nsnow, i);
      }
      for (int k = 1; k <= nsoil; ++k) {
        ws.SoilLiqWater(k) = P.sh2o(k, i);
        ws.SoilMoisture(k) = P.smois(k, i);
        ws.SoilMoistureEqui(k) = nm::undefined_real;
      }
      ws.RechargeGwDeepWT = real(0.0);
      ws.RechargeGwShallowWT = real(0.0);
      wf.EvapSoilSfcLiqAcc = P.acc_qsevaxy(i);
      wf.SoilSfcInflowAcc = P.acc_qinsurxy(i);
      wf.SfcWaterTotChgAcc = P.acc_dwaterxy(i);
      wf.PrecipTotAcc = P.acc_prcpxy(i);
      wf.EvapCanopyNetAcc = P.acc_ecanxy(i);
      wf.TranspirationAcc = P.acc_etranxy(i);
      wf.EvapGroundNetAcc = P.acc_edirxy(i);
      for (int k = 1; k <= nsoil; ++k) wf.TranspWatLossSoilAcc(k) = real(0.0);  // acc_etranixy (zeroed above)
      wp.DrainSoilLayerInd = tb.drain_layer_opt;
      wp.CanopyLiqHoldCap = tb.ch2op[vt];
      wp.SnowCompactBurdenFac = tb.c2_snowcompact;
      wp.SnowCompactAgingFac1 = tb.c3_snowcompact;
      wp.SnowCompactAgingFac2 = tb.c4_snowcompact;
      wp.SnowCompactAgingFac3 = tb.c5_snowcompact;
      wp.SnowCompactAgingMax = tb.dm_snowcompact;
      wp.SnowViscosityCoeff = tb.eta0_snowcompact;
      wp.SnowLiqFracMax = tb.snliqmaxfrac;
      wp.SnowLiqHoldCap = tb.ssi;
      wp.SnowLiqReleaseFac = tb.snow_ret_fac;
      wp.IrriFloodRateFac = tb.firtfac;
      wp.IrriMicroRate = tb.micir_rate;
      wp.SoilConductivityRef = tb.refdk;
      wp.SoilInfilFacRef = tb.refkdt;
      wp.GroundFrzCoeff = tb.frzk;
      wp.GridTopoIndex = tb.timean;
      wp.SoilSfcSatFracMax = tb.fsatmx;
      wp.SpecYieldGw = tb.rous;
      wp.MicroPoreContent = tb.cmic;
      wp.WaterStorageLakeMax = tb.wslmax;
      wp.SnoWatEqvMaxGlacier = tb.swemaxgla;
      wp.IrriStopDayBfHarvest = tb.irr_har;
      wp.IrriTriggerLaiMin = tb.irr_lai;
      wp.SoilWatDeficitAllow = tb.irr_mad;
      wp.IrriFloodLossFrac = tb.filoss;
      wp.IrriSprinklerRate = tb.sprir_rate;
      wp.IrriFracThreshold = tb.irr_frac;
      wp.IrriStopPrecipThr = tb.ir_rain;
      wp.SnowfallDensityMax = tb.snowden_max;
      wp.SnowMassFullCoverOld = tb.swemx;
      wp.SoilMatPotentialWilt = tb.psiwlt;
      wp.SnowMeltFac = tb.mfsno[vt];
      wp.SnowCoverFac = tb.scffac[vt];
      const int st1 = dom.SoilType(1);
      wp.InfilFacVic = tb.bvic[st1];
      wp.TensionWatDistrInfl = tb.axaj[st1];
      wp.TensionWatDistrShp = tb.bxaj[st1];
      wp.FreeWatDistrShp = tb.xxaj[st1];
      wp.InfilHeteroDynVic = tb.bbvic[st1];
      wp.InfilCapillaryDynVic = tb.gdvic[st1];
      wp.InfilFacDynVic = tb.bdvic[st1];
      wp.TileDrainCoeffSp = tb.td_dc[st1];
      wp.TileDrainTubeDepth = tb.td_depth[st1];
      wp.DrainFacSoilWat = tb.tdsmc_fac[st1];
      wp.TileDrainCoeff = tb.td_dcoef[st1];
      wp.DrainDepthToImperv = tb.td_adepth[st1];
      wp.LateralWatCondFac = tb.klat_fac[st1];
      wp.TileDrainDepth = tb.td_ddrain[st1];
      wp.DrainTubeDist = tb.td_spac[st1];
      wp.DrainTubeRadius = tb.td_radi[st1];
      wp.DrainWatDepToImperv = tb.td_d[st1];
      wp.NumSoilLayerRoot = static_cast<int>(tb.nroot[vt]);
      wp.SoilDrainSlope = tb.slope[dom.RunoffSlopeType];
      for (int k = 1; k <= nsoil; ++k) {
        const int st_k = dom.SoilType(k);
        wp.SoilMoistureSat(k) = tb.smcmax[st_k];
        wp.SoilMoistureWilt(k) = tb.smcwlt[st_k];
        wp.SoilMoistureFieldCap(k) = tb.smcref[st_k];
        wp.SoilMoistureDry(k) = tb.smcdry[st_k];
        wp.SoilWatDiffusivitySat(k) = tb.dwsat[st_k];
        wp.SoilWatConductivitySat(k) = tb.dksat[st_k];
        wp.SoilExpCoeffB(k) = tb.bexp[st_k];
        wp.SoilMatPotentialSat(k) = tb.psisat[st_k];
      }
      wp.SoilInfilMaxCoeff = wp.SoilInfilFacRef * wp.SoilWatConductivitySat(1) / wp.SoilConductivityRef;
      if (dom.FlagUrban) {
        wp.SoilMoistureSat.fill(real(0.45));
        wp.SoilMoistureFieldCap.fill(real(0.42));
        wp.SoilMoistureWilt.fill(real(0.40));
        wp.SoilMoistureDry.fill(real(0.40));
      }
      if (st1 != 14)
        wp.SoilImpervFracCoeff =
            wp.GroundFrzCoeff * ((wp.SoilMoistureSat(1) / wp.SoilMoistureFieldCap(1)) * (real(0.412) / real(0.468)));
      ws.SnowIceFracPrev.fill(real(0.0));
      for (int iz = dom.NumSnowLayerNeg + 1; iz <= 0; ++iz)
        ws.SnowIceFracPrev(iz) =
            P.snicexy(iz + nsnow, i) / (P.snicexy(iz + nsnow, i) + P.snliqxy(iz + nsnow, i));
      if ((P.iopt.soil == 3) && (!dom.FlagUrban)) {  // WI:223-235: soilcomp's sand (1:4) and clay (5:8), in percent
        real SoilSand[4], SoilClay[4], SoilOrg[4];
        for (int k = 1; k <= nsoil; ++k) {
          SoilSand[k - 1] = real(0.01) * P.soilcomp(k, i);
          SoilClay[k - 1] = real(0.01) * P.soilcomp(nsoil + k, i);
          SoilOrg[k - 1] = real(0.0);
        }
        if (P.iopt.pedo == 1) pedotransfer_sr2006(tb, noahmp, nsoil, SoilSand, SoilClay, SoilOrg);
      }

      // BiochemVarInTransfer (BI:31-73): pgsxy is NoahmpIOVarInitDefault's undefined_int
      auto& bs = noahmp.biochem.state;
      auto& bp = noahmp.biochem.param;
      bs.PlantGrowStage = nm::undefined_int;
      bs.LeafMass = P.lfmassxy(i);
      bs.RootMass = P.rtmassxy(i);
      bs.StemMass = P.stmassxy(i);
      bs.WoodMass = P.woodxy(i);
      bs.CarbonMassDeepSoil = P.stblcpxy(i);
      bs.CarbonMassShallowSoil = P.fastcpxy(i);
      bs.GrainMass = P.grainxy(i);
      bs.GrowDegreeDay = P.gddxy(i);
      bs.NitrogenConcFoliage = real(1.0);
      bp.NitrogenConcFoliageMax = tb.folnmx[vt];
      bp.QuantumEfficiency25C = tb.qe25[vt];
      bp.CarboxylRateMax25C = tb.vcmx25[vt];
      bp.CarboxylRateMaxQ10 = tb.avcmx[vt];
      bp.PhotosynPathC3 = tb.c3psn[vt];
      bp.SlopeConductToPhotosyn = tb.mp[vt];
      bp.RespMaintQ10 = tb.arm[vt];
      bp.RespMaintLeaf25C = tb.rmf25[vt];
      bp.RespMaintStem25C = tb.rms25[vt];
      bp.RespMaintRoot25C = tb.rmr25[vt];
      bp.WoodToRootRatio = tb.wrrat[vt];
      bp.WoodPoolIndex = tb.wdpool[vt];
      bp.TurnoverCoeffLeafVeg = tb.ltovrc[vt];
      bp.TemperaureLeafFreeze = tb.tdlef[vt];
      bp.LeafDeathWaterCoeffVeg = tb.dilefw[vt];
      bp.LeafDeathTempCoeffVeg = tb.dilefc[vt];
      bp.GrowthRespFrac = tb.fragr[vt];
      bp.MicroRespCoeff = tb.mrp[vt];
      bp.TemperatureMinPhotosyn = tb.tmin[vt];
      bp.LeafAreaPerMass1side = tb.sla[vt];
      bp.StemAreaIndexMin = tb.xsamin[vt];
      bp.WoodAllocFac = tb.bf[vt];
      bp.WaterStressCoeff = tb.wstrc[vt];
      bp.LeafAreaIndexMin = tb.laimin[vt];
      bp.TurnoverCoeffRootVeg = tb.rtovrc[vt];
      bp.WoodRespCoeff = tb.rswoodc[vt];

      // DM:186-197: the urban irrigation needs sf_urban_physics > 0 and iri_urban == 1; MPAS never sets iri_urban
      // (it stays 0: see the header), so it does not run
      if (dom.VegType == dom.IndexIcePoint) {  // DM:200-207
        dom.IndicatorIceSfc = -1;  // land-ice point
        frc.TemperatureSoilBottom = sel_min(frc.TemperatureSoilBottom, real(263.15));
        nm::NoahmpMainGlacier(noahmp);
      } else {
        dom.IndicatorIceSfc = 0;  // land soil point
        nm::NoahmpMain(noahmp);
      }

      const int ice = dom.IndicatorIceSfc;
      // ConfigVarOutTransfer (CO:30-38)
      P.isnowxy(i) = dom.NumSnowLayerNeg;
      for (int iz = -nsnow + 1; iz <= nsoil; ++iz) P.zsnsoxy(iz + nsnow, i) = dom.DepthSnowSoilLayer(iz);
      P.forczlsm(i) = dom.RefHeightAboveSfc;
      // ForcingVarOutTransfer (FO:30-35)
      P.forctlsm(i) = frc.TemperatureAirRefHeight;
      P.forcqlsm(i) = frc.SpecHumidityRefHeight;
      P.forcplsm(i) = frc.PressureAirRefHeight;
      P.forcwlsm(i) = std::sqrt(frc.WindEastwardRefHeight * frc.WindEastwardRefHeight +
                                frc.WindNorthwardRefHeight * frc.WindNorthwardRefHeight);
      // EnergyVarOutTransfer (EO:43-175)
      if (ice == -1) {
        es.VegFrac = real(0.0);
        es.RoughLenMomSfcToAtm = real(0.002);
        ef.RadSwAbsVeg = real(0.0);
        ef.RadLwNetCanopy = real(0.0);
        ef.RadLwNetVegGrd = real(0.0);
        ef.HeatSensibleCanopy = real(0.0);
        ef.HeatSensibleVegGrd = real(0.0);
        ef.HeatLatentVegGrd = real(0.0);
        ef.HeatGroundVegGrd = real(0.0);
        ef.HeatCanStorageChg = real(0.0);
        ef.HeatLatentCanTransp = real(0.0);
        ef.HeatLatentCanEvap = real(0.0);
        ef.HeatPrecipAdvCanopy = real(0.0);
        ef.HeatPrecipAdvVegGrd = real(0.0);
        ef.HeatLatentCanopy = real(0.0);
        ef.HeatLatentTransp = real(0.0);
        ef.RadLwNetBareGrd = ef.RadLwNetSfc;
        ef.HeatSensibleBareGrd = ef.HeatSensibleSfc;
        ef.HeatLatentBareGrd = ef.HeatLatentGrd;
        ef.HeatGroundBareGrd = ef.HeatGroundTot;
        es.TemperatureGrdBare = es.TemperatureGrd;
        es.ExchCoeffShBare = es.ExchCoeffShSfc;
        P.lh(i) = ef.HeatLatentGrd;
      }
      if (ice == 0)
        P.lh(i) = ef.HeatLatentGrd + ef.HeatLatentCanopy + ef.HeatLatentTransp + ef.HeatLatentIrriEvap;
      P.hfx(i) = ef.HeatSensibleSfc;
      P.grdflx(i) = ef.HeatGroundTot;
      P.fsaxy(i) = ef.RadSwAbsSfc;
      P.firaxy(i) = ef.RadLwNetSfc;
      P.aparxy(i) = ef.RadPhotoActAbsCan;
      P.savxy(i) = ef.RadSwAbsVeg;
      P.sagxy(i) = ef.RadSwAbsGrd;
      P.ircxy(i) = ef.RadLwNetCanopy;
      P.irgxy(i) = ef.RadLwNetVegGrd;
      P.shcxy(i) = ef.HeatSensibleCanopy;
      P.shgxy(i) = ef.HeatSensibleVegGrd;
      P.evgxy(i) = ef.HeatLatentVegGrd;
      P.ghvxy(i) = ef.HeatGroundVegGrd;
      P.irbxy(i) = ef.RadLwNetBareGrd;
      P.shbxy(i) = ef.HeatSensibleBareGrd;
      P.evbxy(i) = ef.HeatLatentBareGrd;
      P.ghbxy(i) = ef.HeatGroundBareGrd;
      P.trxy(i) = ef.HeatLatentCanTransp;
      P.evcxy(i) = ef.HeatLatentCanEvap;
      P.canhsxy(i) = ef.HeatCanStorageChg;
      P.pahxy(i) = ef.HeatPrecipAdvSfc;
      P.pahgxy(i) = ef.HeatPrecipAdvVegGrd;
      P.pahvxy(i) = ef.HeatPrecipAdvCanopy;
      P.pahbxy(i) = ef.HeatPrecipAdvBareGrd;
      P.acc_ssoilxy(i) = ef.HeatGroundTotAcc;
      P.eflxbxy(i) = ef.HeatFromSoilBot;
      P.skintemp(i) = es.TemperatureRadSfc;
      P.sfc_emiss(i) = es.EmissivitySfc;
      P.qsfc(i) = es.SpecHumiditySfcMean;
      P.tvxy(i) = es.TemperatureCanopy;
      P.tgxy(i) = es.TemperatureGrd;
      P.eahxy(i) = es.PressureVaporCanAir;
      P.tahxy(i) = es.TemperatureCanopyAir;
      P.cmxy(i) = es.ExchCoeffMomSfc;
      P.chxy(i) = es.ExchCoeffShSfc;
      P.alboldxy(i) = es.AlbedoSnowPrev;
      P.lai(i) = es.LeafAreaIndex;
      P.xsaixy(i) = es.StemAreaIndex;
      P.taussxy(i) = es.SnowAgeNondim;
      P.z0(i) = es.RoughLenMomSfcToAtm;
      P.znt(i) = es.RoughLenMomSfcToAtm;
      io_t2mvxy[io_i] = es.TemperatureAir2mVeg;
      io_t2mbxy[io_i] = es.TemperatureAir2mBare;
      io_t2mxy[io_i] = es.TemperatureAir2m;
      P.tradxy(i) = es.TemperatureRadSfc;
      P.fvegxy(i) = es.VegFrac;
      P.rssunxy(i) = es.ResistanceStomataSunlit;
      P.rsshaxy(i) = es.ResistanceStomataShade;
      P.bgapxy(i) = es.GapBtwCanopy;
      P.wgapxy(i) = es.GapInCanopy;
      P.tgvxy(i) = es.TemperatureGrdVeg;
      P.tgbxy(i) = es.TemperatureGrdBare;
      P.chvxy(i) = es.ExchCoeffShAbvCan;
      P.chbxy(i) = es.ExchCoeffShBare;
      P.chleafxy(i) = es.ExchCoeffShLeaf;
      P.chucxy(i) = es.ExchCoeffShUndCan;
      P.chv2xy(i) = es.ExchCoeffSh2mVeg;
      P.chb2xy(i) = es.ExchCoeffSh2mBare;
      io_q2mvxy[io_i] = es.SpecHumidity2mVeg / (real(1.0) - es.SpecHumidity2mVeg);
      io_q2mbxy[io_i] = es.SpecHumidity2mBare / (real(1.0) - es.SpecHumidity2mBare);
      io_q2mxy[io_i] = io_q2mbxy[io_i] * (1 - P.fvegxy(i)) + io_q2mvxy[io_i] * P.fvegxy(i);
      P.irrsplh(i) = P.irrsplh(i) + (ef.HeatLatentIrriEvap * dom.MainTimeStep);
      for (int k = 1; k <= nsoil; ++k) P.tslb(k, i) = es.TemperatureSoilSnow(k);
      for (int iz = -nsnow + 1; iz <= 0; ++iz) P.tsnoxy(iz + nsnow, i) = es.TemperatureSoilSnow(iz);
      if (es.AlbedoSfc > -999) P.sfc_albedo(i) = es.AlbedoSfc;
      {
        const real LeafAreaIndSunlit = sel_max(es.LeafAreaIndSunlit, real(0.0));
        const real LeafAreaIndShade = sel_max(es.LeafAreaIndShade, real(0.0));
        const real ResistanceLeafBoundary = sel_max(es.ResistanceLeafBoundary, real(0.0));
        if ((es.ResistanceStomataSunlit <= real(0.0)) || (es.ResistanceStomataShade <= real(0.0)) ||
            (LeafAreaIndSunlit == real(0.0)) || (LeafAreaIndShade == real(0.0)) ||
            (es.ResistanceStomataSunlit == nm::undefined_real) ||
            (es.ResistanceStomataShade == nm::undefined_real)) {
          P.rs(i) = real(0.0);
        } else {
          P.rs(i) = ((real(1.0) / (es.ResistanceStomataSunlit + ResistanceLeafBoundary) * es.LeafAreaIndSunlit) +
                     ((real(1.0) / (es.ResistanceStomataShade + ResistanceLeafBoundary)) * es.LeafAreaIndShade));
          P.rs(i) = real(1.0) / P.rs(i);
        }
      }
      P.snowenergy(i) = real(0.0);
      P.soilenergy(i) = real(0.0);
      for (int LoopInd = dom.NumSnowLayerNeg + 1; LoopInd <= nsoil; ++LoopInd) {
        const real ThicknessSnowSoilLayer = LoopInd == dom.NumSnowLayerNeg + 1
                                                ? -dom.DepthSnowSoilLayer(LoopInd)
                                                : dom.DepthSnowSoilLayer(LoopInd - 1) - dom.DepthSnowSoilLayer(LoopInd);
        if (LoopInd >= 1)
          P.soilenergy(i) = P.soilenergy(i) + ThicknessSnowSoilLayer * es.HeatCapacSoilSnow(LoopInd) *
                                                  (es.TemperatureSoilSnow(LoopInd) - real(273.16)) * real(0.001);
        else
          P.snowenergy(i) = P.snowenergy(i) + ThicknessSnowSoilLayer * es.HeatCapacSoilSnow(LoopInd) *
                                                  (es.TemperatureSoilSnow(LoopInd) - real(273.16)) * real(0.001);
      }
      // WaterVarOutTransfer (WO:44-146)
      if (ice == -1) {
        ws.SnowCoverFrac = real(1.0);
        wf.EvapCanopyNet = real(0.0);
        wf.Transpiration = real(0.0);
        wf.InterceptCanopySnow = real(0.0);
        wf.InterceptCanopyRain = real(0.0);
        wf.DripCanopySnow = real(0.0);
        wf.DripCanopyRain = real(0.0);
        wf.ThroughfallSnow = wf.SnowfallRefHeight;
        wf.ThroughfallRain = wf.RainfallRefHeight;
        wf.SublimCanopyIce = real(0.0);
        wf.FrostCanopyIce = real(0.0);
        wf.FreezeCanopyLiq = real(0.0);
        wf.MeltCanopyIce = real(0.0);
        wf.EvapCanopyLiq = real(0.0);
        wf.DewCanopyLiq = real(0.0);
        ws.CanopyIce = real(0.0);
        ws.CanopyLiqWater = real(0.0);
        wf.TileDrain = real(0.0);
        wf.RunoffSurface = wf.RunoffSurface * dom.MainTimeStep;
        wf.RunoffSubsurface = wf.RunoffSubsurface * dom.MainTimeStep;
        P.qfx(i) = wf.EvapGroundNet;
      }
      if (ice == 0) P.qfx(i) = wf.EvapCanopyNet + wf.EvapGroundNet + wf.Transpiration + wf.EvapIrriSprinkler;
      P.smstav(i) = real(0.0);
      P.smstot(i) = real(0.0);
      P.sfcrunoff(i) = P.sfcrunoff(i) + wf.RunoffSurface;
      P.udrunoff(i) = P.udrunoff(i) + wf.RunoffSubsurface;
      P.qtdrain(i) = P.qtdrain(i) + wf.TileDrain;
      P.snowc(i) = ws.SnowCoverFrac;
      P.snow(i) = ws.SnowWaterEquiv;
      P.snowh(i) = ws.SnowDepth;
      P.canwat(i) = ws.CanopyLiqWater + ws.CanopyIce;
      P.acsnow(i) = P.acsnow(i) + (rainbl * ws.FrozenPrecipFrac);
      P.acsnom(i) = P.acsnom(i) + (wf.MeltGroundSnow * s.dtbl) + ws.PondSfcThinSnwMelt + ws.PondSfcThinSnwComb +
                    ws.PondSfcThinSnwTrans;
      P.canliqxy(i) = ws.CanopyLiqWater;
      P.canicexy(i) = ws.CanopyIce;
      P.fwetxy(i) = ws.CanopyWetFrac;
      P.sneqvoxy(i) = ws.SnowWaterEquivPrev;
      P.qsnowxy(i) = wf.SnowfallGround;
      P.qrainxy(i) = wf.RainfallGround;
      P.wslakexy(i) = ws.WaterStorageLake;
      P.zwtxy(i) = ws.WaterTableDepth;
      P.waxy(i) = ws.WaterStorageAquifer;
      P.wtxy(i) = ws.WaterStorageSoilAqf;
      P.runsfxy(i) = wf.RunoffSurface;
      P.runsbxy(i) = wf.RunoffSubsurface;
      P.ecanxy(i) = wf.EvapCanopyNet;
      P.edirxy(i) = wf.EvapGroundNet;
      P.etranxy(i) = wf.Transpiration;
      P.qintsxy(i) = wf.InterceptCanopySnow;
      P.qintrxy(i) = wf.InterceptCanopyRain;
      P.qdripsxy(i) = wf.DripCanopySnow;
      P.qdriprxy(i) = wf.DripCanopyRain;
      P.qthrosxy(i) = wf.ThroughfallSnow;
      P.qthrorxy(i) = wf.ThroughfallRain;
      P.qsnsubxy(i) = wf.SublimSnowSfcIce;
      P.qsnfroxy(i) = wf.FrostSnowSfcIce;
      P.qsubcxy(i) = wf.SublimCanopyIce;
      P.qfrocxy(i) = wf.FrostCanopyIce;
      P.qevacxy(i) = wf.EvapCanopyLiq;
      P.qdewcxy(i) = wf.DewCanopyLiq;
      P.qfrzcxy(i) = wf.FreezeCanopyLiq;
      P.qmeltcxy(i) = wf.MeltCanopyIce;
      P.qsnbotxy(i) = wf.SnowBotOutflow;
      P.qmeltxy(i) = wf.MeltGroundSnow;
      P.pondingxy(i) = ws.PondSfcThinSnwTrans + ws.PondSfcThinSnwComb + ws.PondSfcThinSnwMelt;
      P.fpicexy(i) = ws.FrozenPrecipFrac;
      P.rainlsm(i) = wf.RainfallRefHeight;
      P.snowlsm(i) = wf.SnowfallRefHeight;
      P.acc_qinsurxy(i) = wf.SoilSfcInflowAcc;
      P.acc_qsevaxy(i) = wf.EvapSoilSfcLiqAcc;
      P.acc_dwaterxy(i) = wf.SfcWaterTotChgAcc;
      P.acc_prcpxy(i) = wf.PrecipTotAcc;
      P.acc_ecanxy(i) = wf.EvapCanopyNetAcc;
      P.acc_etranxy(i) = wf.TranspirationAcc;
      P.acc_edirxy(i) = wf.EvapGroundNetAcc;
      P.rechxy(i) = P.rechxy(i) + (ws.RechargeGwShallowWT * real(1.0e3));
      P.deeprechxy(i) = P.deeprechxy(i) + ws.RechargeGwDeepWT;
      for (int k = 1; k <= nsoil; ++k) {
        P.smois(k, i) = ws.SoilMoisture(k);
        P.sh2o(k, i) = ws.SoilLiqWater(k);
      }
      for (int iz = -nsnow + 1; iz <= 0; ++iz) {
        P.snicexy(iz + nsnow, i) = ws.SnowIce(iz);
        P.snliqxy(iz + nsnow, i) = ws.SnowLiqWater(iz);
      }
      // the irrigation counters and amounts (WO:126-133): NoahmpIO only, unchanged without irrigation; irsivol,
      // irmivol, irfivol, ireloss add zero rates (NoahmpIO only)
      // BiochemVarOutTransfer (BO:26-38): gddxy, pgsxy (NoahmpIO only), grainxy and the masses
      P.lfmassxy(i) = bs.LeafMass;
      P.rtmassxy(i) = bs.RootMass;
      P.stmassxy(i) = bs.StemMass;
      P.woodxy(i) = bs.WoodMass;
      P.stblcpxy(i) = bs.CarbonMassDeepSoil;
      P.fastcpxy(i) = bs.CarbonMassShallowSoil;
      P.gddxy(i) = bs.GrowDegreeDay;
      P.grainxy(i) = bs.GrainMass;
      auto& bf = noahmp.biochem.flux;
      P.neexy(i) = bf.NetEcoExchange;
      P.gppxy(i) = bf.GrossPriProduction;
      P.nppxy(i) = bf.NetPriProductionTot;
      P.psnxy(i) = bf.PhotosynTotal;
    }

    // lsm_noahmp_toMPAS (DL:837-843): the 2-m fields NoahmpIO keeps, on every cell
    P.t2mvxy(i) = io_t2mvxy[io_i];
    P.t2mbxy(i) = io_t2mbxy[io_i];
    P.t2mxy(i) = io_t2mxy[io_i];
    P.q2mvxy(i) = io_q2mvxy[io_i];
    P.q2mbxy(i) = io_q2mbxy[io_i];
    P.q2mxy(i) = io_q2mxy[io_i];
  });
}

}  // namespace cppmpas::phys
