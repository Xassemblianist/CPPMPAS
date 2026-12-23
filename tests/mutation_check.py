#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Show that every test can fail: apply one deliberate one-line bug at a time to the source, rebuild, run the tests
it must break, require each of them to fail, restore the source. The tests must pass on the unmutated source first
(a test that already fails proves nothing). Run it through the workstation gate.

usage: mutation_check.py <source dir> <build dir> [first | i,j,...]   (index of the first mutant to apply, default 0,
       or a comma-separated list of two or more distinct mutant indices; anything else is refused)

CTest runs one test at a time (-j 1, whatever CTEST_PARALLEL_LEVEL says): tests that share a scratch file must not race in
the check of the unmutated source. A test that times out or is skipped does not kill a mutant. After the last mutant
the source is rebuilt and every test that killed one must pass again, else no kill of the run is trusted. A retired
mutant (RETIRED: the check it broke is gone) keeps its index and is skipped with its reason.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

R, W = "src/io/mpas_reader.cpp", "src/io/mpas_writer.cpp"
N, X = "src/io/netcdf_file.cpp", "tools/cppmpas.cpp"
A, V = "src/core_atmosphere/atm_init.cpp", "src/operators/vector_operations.cpp"
NL, L = "src/core/namelist.cpp", "src/core/libm.hpp"
S, RC = "src/core_atmosphere/atm_solve_diagnostics.cpp", "src/operators/vector_reconstruct.cpp"


def D(fields, cases="MW SC JW"):
    """initdump tests (tests/CMakeLists.txt) of the given fields and cases"""
    return [f"initdump_{c}_{f}" for c in cases.split() for f in fields.split()]


ALL3 = "MW SC JW"
RS = "src/io/mpas_restart.cpp"
CV = "src/core_atmosphere/diagnostics/mpas_convective_diagnostics.cpp"


def CV0(fields):
    """t = 0 convective diagnostics tests of RG (tests/CMakeLists.txt)"""
    return [f"diag_RG_conv0_{f}" for f in fields.split()]


def CV24(fields, hours="03 06"):
    """3 h / 6 h convective diagnostics tests of RG24 (label long)"""
    return [f"diag_RG24_conv_2026-10-12_{h}.00.00_{f}" for h in hours.split() for f in fields.split()]
RAD, RDRV = "src/physics/module_ra_rrtmg.cpp", "src/physics/mpas_atmphys_radiation.cpp"
RADH = "src/physics/module_ra_rrtmg.hpp"
MC, RF, RD = "src/physics/mpas_atmphys_microphysics.cpp", "src/physics/mp_wsm6_refl.hpp", "src/physics/mp_radar.hpp"


def RST0(fields):
    """step-0 tests of the restart run (tests/CMakeLists.txt): the state written is the restart stream's"""
    return [f"dycore_restart0_MW_{f}" for f in fields.split()]

# (file, original line fragment, mutated fragment, tests that must fail)
MUTATIONS = [
    ("src/core/decomp.cpp", "    for (int j = 1; j <= nEdgesOnCell[i - 1]; ++j) {\n      const int e",
     "    for (int j = nEdgesOnCell[i - 1]; j >= 1; --j) {\n      const int e",
     ["unit_decomp", "order_MW", "order_SC", "order_JW", "order_init_MW"]),
    ("src/core/decomp.cpp", "        field(j, i) = sortedID[k - 1].second;", "        field(j, i) = sortedID[k - 1].first;",
     ["unit_decomp", "order_MW", "order_SC", "order_JW", "order_init_MW"]),
    (W, "      for (int j = m.nEdgesOnCell(i) + 1; j <= m.maxEdges; ++j) put(j, i, 0);",
     "      for (int j = m.nEdgesOnCell(i) + 1; j <= m.maxEdges; ++j) put(j, i, id(a(j, i)));", ["roundtrip_grid_JW"]),
    (W, "    local_to_file(o, inner, local_values.data(), out.data());",
     "    file_to_local(o, inner, local_values.data(), out.data());",
     ["roundtrip_grid_MW", "roundtrip_grid_SC", "roundtrip_grid_JW", "roundtrip_init_MW", "roundtrip_init_SC",
      "history_MW", "history_SC"]),
    (W, "  NcFile f = NcFile::create(path, NC_64BIT_DATA);", "  NcFile f = NcFile::create(path, NC_64BIT_OFFSET);",
     ["history_MW", "history_SC"]),
    (W, "          f.put_att_text(n, k, v);\n        }",
     "          f.put_att_text(n, k == \"long_name\" ? \"description\" : k, v);\n        }",
     ["history_MW", "history_SC"]),
    (R, "  if (m.is_periodic)\n", "  if (false && m.is_periodic)\n", ["err_periodic"]),
    (R, "    if (!f.has_var(n)) throw Error(f.path() + \": required mesh variable \"",
     "    if (false) throw Error(f.path() + \": required mesh variable \"", ["err_missing_var"]),
    (R, "  if (vi.type != want) {", "  if (false) {", ["err_float_var"]),
    (R, "fmt != NC_FORMAT_CDF5)", "fmt != NC_FORMAT_CDF5 && fmt != NC_FORMAT_NETCDF4)", ["err_netcdf4"]),
    (R, "      if (v[i] != static_cast<int>(i) + 1)", "      if (false)", ["err_index_ids"]),
    (R, "      if (v == 0 && boundary_element)", "      if (false && boundary_element)",
     ["err_boundary", "err_boundary_edge", "err_boundary_vertex"]),
    (R, "      if (a->data()[k] != 0)", "      if (false)", ["err_bdymask"]),
    (R, "      if (vi.shape[k] != 1)", "      if (false)", ["err_two_records"]),
    (R, "    } else if (init) {", "    } else if (false) {", ["err_missing_init_var"]),
    (R, '      in.warnings.push_back("Variable " + n + " not in input file.");',
     '      in.warnings.push_back("Variable " + n + " is not in the input file.");', ["err_missing_scalar"]),
    (R, "  if (vi.dims != want_dims)", "  if (false)", ["err_bad_dims"]),
    (R, "    if (std::find(order.begin(), order.end(), *it) == order.end())", "    if (false)", ["err_unknown_scalar"]),
    (R, "  throw Error(\"variable '\" + name + \"' has no CPPMPAS port (not read or written)\");", "  return r;",
     ["err_unported_field", "unit_io_core"]),
    # a name the Registry does not define: write_history meets field_ref's check first (the message of the CLI,
    # err_unknown_field; without it, field_ref says "has no CPPMPAS port"), registry_var's is tested on its own
    ("src/io/registry.cpp", "  if (!r) throw Error(\"variable '\" + name + \"' is not defined in MPAS-Atmosphere's Registry\");",
     "  if (false) throw Error(\"variable '\" + name + \"' is not defined in MPAS-Atmosphere's Registry\");",
     ["unit_io_core"]),
    (R, "  if (!find_registry_var(name)) throw", "  if (false) throw", ["unit_io_core", "err_unknown_field"]),
    # --- reader on the reference files, atm_mpas_init_block against the references, libm ports
    (R, "    if (kInputNotUsed.count(n)) continue;", "    if (false) continue;",
     ["readrestart_MW", "readrestart_SC", "readrestart_JW", "roundtrip_refinit_MW", "roundtrip_refinit_SC",
      "roundtrip_refinit_JW", "order_refinit_MW", "order_refinit_SC", "order_refinit_JW"]),
    (W, "    local_to_file(o, inner, local_values.data(), out.data());",
     "    file_to_local(o, inner, local_values.data(), out.data());",
     ["roundtrip_refinit_MW", "roundtrip_refinit_SC", "roundtrip_refinit_JW", "init_restart_MW"]),  # cells keep file order
    ("src/core/libm.hpp", "    *sinx = g::copysign(g::do_cos(a, da), x);", "    *sinx = g::do_cos(a, da);",
     ["unit_libm"]),
    ("src/core/libm.hpp", "  return ::cppwrf::glibc::mvec::pow(arg(x), arg(y));",
     "  return ::cppwrf::glibc::pow(arg(x), arg(y));", ["unit_libm"]),
    (A, "      d.exner(k, iCell) = vector ? libm::mvec_pow(xe, rcv) : libm::pow(xe, rcv);",
     "      d.exner(k, iCell) = libm::pow(xe, rcv);", ["init_step0_MW", "init_step0_SC", "init_step0_JW"]),
    (A, "      d.exner_base(k, iCell) = vector ? libm::mvec_pow(xb, rcv) : libm::pow(xb, rcv);",
     "      d.exner_base(k, iCell) = libm::pow(xb, rcv);", ["init_restart_MW", "init_restart_SC", "init_restart_JW"]),
    (A, "      rho_zz(k, iCell) = s.rho(k, iCell) / zz(k, iCell);", "      rho_zz(k, iCell) = s.rho(k, iCell) * (1.0 / zz(k, iCell));",
     ["init_step0_MW"]),  # SC: zz = 1
    (A, "      theta_m(k, iCell) = s.theta(k, iCell) * (1. + rvord * s.scalars(index_qv, k, iCell));",
     "      theta_m(k, iCell) = s.theta(k, iCell) + s.theta(k, iCell) * rvord * s.scalars(index_qv, k, iCell);",
     ["init_step0_SC"]),
    (A, "    for (int k = 1; k <= nVertLevels; ++k) d.rtheta_base(k, iCell) = s.theta_base(k, iCell) * s.rho_base(k, iCell);",
     "    for (int k = 1; k <= nVertLevels; ++k) d.rtheta_base(k, iCell) = s.rho_base(k, iCell) * s.theta_base(k, iCell) * 1.0000000000000002;",
     ["init_restart_MW"]),
    (A, "        m.dss(k, iCell) = config_xnutr * (s * s);", "        m.dss(k, iCell) = config_xnutr * s * s;",
     ["init_restart_MW"]),
    (A, "        const real s = libm::sin(0.5 * pii * (z - config_zd) / (zt - config_zd));",
     "        const real s = libm::sin(0.5 * pii * ((z - config_zd) / (zt - config_zd)));", ["init_restart_MW"]),
    (V, "  xin[2] = xin[2] / mag;", "  xin[2] = xin[2] * (1.0 / mag);",
     ["init_restart_JW"]),  # MW, SC planar: xin[2] = 0
    (V, "      mpas_unit_vec_in_r3(v);\n      for (int d = 1; d <= 3; ++d) lvu(d, iCell) = v[d - 1];",
     "      for (int d = 1; d <= 3; ++d) lvu(d, iCell) = v[d - 1];", ["init_restart_JW"]),
    (V, "    for (int d = 1; d <= 3; ++d) normalDotRHat = normalDotRHat + env(d, iEdge) * rHat[d - 1];",
     "    for (int d = 3; d >= 1; --d) normalDotRHat = normalDotRHat + env(d, iEdge) * rHat[d - 1];",
     ["init_restart_JW"]),  # MW, SC planar: two of the three terms are 0
    (V, "    alpha = alpha / static_cast<real>(pointCount);", "    alpha = alpha * (1.0 / static_cast<real>(pointCount));",
     ["init_restart_MW", "init_restart_JW"]),
    (V, "      for (int d = 1; d <= 3; ++d) s = s + SP(i, d) * PB(r, d);",
     "      for (int d = 3; d >= 1; --d) s = s + SP(i, d) * PB(r, d);", ["init_restart_JW"]),
    (V, "    X[I - 1] = X[I - 1] / a(INDX[I - 1], I);", "    X[I - 1] = X[I - 1] * (1.0 / a(INDX[I - 1], I));",
     ["init_restart_MW"]),
    (NL, "    if (!ok) {", "    if (false) {", ["namelist_MW"]),
    (NL, "    if (c == '/') {", "    if (c == '#') {", ["namelist_MW", "init_run_MW", "init_run_SC", "init_run_JW"]),
    # --- review fixes: index arithmetic, NetCDF wrapper, reader checks, writer layout, CLI, build flags
    ("src/core/field.hpp", "    return D(i - 1) + D(e0) * (D(j - 1) + D(e1) * (D(k - 1) + D(e2) * D(l - 1)));",
     "    return (i - 1) + e0 * ((j - 1) + e1 * ((k - 1) + e2 * (l - 1)));", ["unit_io_core"]),
    ("src/core/mesh.hpp", "  int n() const { return local_to_file.empty() ? 0 : static_cast<int>(local_to_file.size()) - 1; }",
     "  int n() const { return static_cast<int>(local_to_file.size()) - 1; }", ["unit_io_core"]),
    (N, "long record) {\n  std::vector<std::size_t> s, c;\n  record_range(name, record, s, c);  // record >= 0 needs a variable whose first dimension is the record dimension\n  if (product(c, path_ + \": write \" + name) != v.size())\n    throw Error(path_ + \": write \" + name + \": size mismatch\");\n  check(nc_put_vara_double(",
     "long record) {\n  std::vector<std::size_t> s, c;\n  record_range(name, -1, s, c); if (record >= 0) { s[0] = record; c[0] = 1; }\n  if (product(c, path_ + \": write \" + name) != v.size())\n    throw Error(path_ + \": write \" + name + \": size mismatch\");\n  check(nc_put_vara_double(",
     ["unit_io_core"]),
    (N, "  if (st == NC_EBADDIM) return false;", "  if (st != NC_NOERR) return false;", ["unit_io_core"]),
    (N, "  f.check(nc_set_fill(id, NC_NOFILL, &old), \"set_fill\");", "  (void)old;", ["unit_io_core"]),
    (R, "    check_count(f, \"nEdgesOnEdge\", nEdgesOnEdge, 0, m.maxEdges2, \"maxEdges2\");", "", ["err_nEdgesOnEdge"]),
    (R, "    check_count(f, \"nEdgesOnCell\", nEdgesOnCell, 1, m.maxEdges, \"maxEdges\");", "", ["err_nEdgesOnCell"]),
    (R, "      if (v < 1 || v > n)", "      if (false)",
     ["err_cellsOnEdge_range", "err_cellsOnCell_neg", "err_verticesOnEdge_zero", "err_edgesOnVertex_range",
      "err_edgesOnEdge_range"]),
    (R, "    const int nu = used ? (*used)[i - 1] : inner;", "    const int nu = inner;", ["order_JW", "roundtrip_grid_JW"]),
    (R, "  if (n < 1 || n > max)", "  if (n > max)", ["err_zero_dim"]),
    (R, "    for (const auto& d : rv.dims) vertical |= (d == \"nVertLevels\" || d == \"nVertLevelsP1\");",
     "    for (const auto& d : rv.dims) vertical |= (d == \"nVertLevels\");", ["grid_read_of_init"]),
    (R, "    if (std::find(scalars.begin(), it, *it) != it) throw", "    if (false) throw", ["err_dup_scalar"]),
    (R, "  if (std::find(scalars.begin(), scalars.end(), \"qv\") == scalars.end())", "  if (false)", ["err_no_qv"]),
    # the reader's cut of parent_id at StrKIND (domain % parent_id) is not visible in the output since the writer
    # cuts every text attribute at StrKIND as MPAS_io_put_att_text does: that cut is the one mutated
    (W, "    s = s.substr(0, 512);\n", "", ["global_atts"]),
    (R, "    in.warnings.push_back(\"Attribute file_id not found;", "    if (false) in.warnings.push_back(\"Attribute file_id not found;",
     ["global_atts"]),
    (R, "  if (a.len > kStrKIND)", "  if (false)", ["err_long_att"]),
    (W, "  for (auto it = dims.rbegin(); it != dims.rend(); ++it) {", "  for (auto it = dims.begin(); it != dims.end(); ++it) {",
     ["history_MW", "history_SC", "history_JW"]),
    (W, "opt.file_id.empty() ? random_file_id() : opt.file_id", "opt.file_id", ["history_SC", "history_JW"]),
    (W, "    if (!held) throw", "    if (false) throw", ["unit_io_core", "err_unheld_field"]),
    (W, "  for (const auto& a : in.source.global_atts) f.put_att(\"\", a);",
     "  for (const auto& a : in.source.global_atts) if (a.name != \"parent_id\") f.put_att(\"\", a);",
     ["roundtrip_init_MW", "roundtrip_init_SC", "roundtrip_refinit_MW", "roundtrip_refinit_SC", "roundtrip_refinit_JW"]),
    (X, "    if (r.scalar_slot > 0) continue;", "    if (r.c || r.scalar_slot > 0) continue;",
     ["order_init_MW", "order_init_SC", "order_refinit_MW", "order_refinit_SC", "order_refinit_JW"]),
    (X, "f.put_double(\"scalars\", std::vector<double>(sc.data(), sc.data() + sc.size()));",
     "f.put_double(\"scalars\", std::vector<double>(sc.size(), 0.0));",
     ["order_init_MW", "order_init_SC", "order_refinit_SC"]),  # MW, JW reference init files: qv = 0
    (X, "    if (x.empty()) throw", "    if (x.empty()) continue; else if (false) throw", ["err_empty_name"]),
    (X, "  if (v.empty() || s.back() == ',')", "  if (false)", ["err_empty_list", "err_trailing_comma"]),
    ("CMakeLists.txt", "add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)\n",
     "add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)\nset(CMAKE_CXX_FLAGS_RELEASE \"-O3\")\n",
     ["cmake_rejects_Ofast", "cmake_rejects_ffast-math"]),
    ("tools/gen_registry_table.py", "        return \"\"\n    if mv == \"FILLVAL\"", "        return \"\"\n    return \"\"\n    if mv == \"FILLVAL\"",
     ["registry_table_current"]),
    ("tools/mpas_compare.py", "if ra.tobytes() != rb.tobytes():", "if False:", ["compare_unit"]),
    # compare_mutants fails when a unit test of the comparator is weakened so that one of its mutants survives
    ("tests/compare/test_mpas_compare.py", "        self.assertEqual(code, 2)", "        self.assertIn(code, (0, 1, 2))",
     ["compare_mutants"]),
    ("src/core/decomp.cpp", "    for (int j = 1; j <= nEdgesOnCell[i - 1]; ++j) h.insert(",
     "    for (int j = 1; j <= maxEdges; ++j) h.insert(", ["unit_decomp"]),
    ("src/core/decomp.cpp", "  int result = n2 + 1;", "  int result = n2;", ["unit_decomp"]),
    # --- review fixes of the init block: namelist, atm_core_init, guards, unverified switch, writer, tests, libm
    (NL, "    if (!find_option(record, name))", "    if (false)", ["namelist_MW"]),
    (NL, "    if (kv.count(name)) throw", "    if (false) throw", ["namelist_MW"]),
    (NL, "    if (c == '&' || c == '$') throw", "    if (false) throw", ["namelist_MW"]),
    (NL, "      if (k == j || k >= s.size() || s[k] != '=')", "      if (false)", ["namelist_MW"]),
    (NL, "      if (v.text.find('*') != std::string::npos) throw", "      if (false) throw", ["namelist_MW"]),
    (NL, "    if (!std::regex_match(v.text, kReal)) throw", "    if (false) throw", ["namelist_MW"]),
    (NL, "    if (!std::regex_match(v.text, kInt)) throw", "    if (false) throw", ["namelist_MW"]),
    (NL, "    if (!v.quoted) throw", "    if (false) throw", ["namelist_MW"]),
    (NL, "  if (v.quoted) throw", "  if (false) throw", ["namelist_MW"]),
    (NL, "      if (!is_record(record)) throw", "      if (false) throw", ["namelist_MW"]),
    (NL, "      if (c != '&') throw", "      if (false) throw", ["namelist_MW"]),
    (NL, "  if (!record.empty()) throw", "  if (false) throw", ["namelist_MW"]),
    (NL, "  if (l == \"f\" || l == \".f.\" ||", "  if (l == \"f\" ||", ["namelist_MW"]),
    (NL, "  r(\"config_len_disp\", c.config_len_disp);", "", ["init_run_MW", "init_run_SC", "init_run_JW"]),
    # without config_start_time the clock starts at the Registry default (2010-10-23_00:00:00), which is not the
    # time of the init file: cppmpas run refuses it (check_stream_time, mpas_stream_manager.F:3776-3786) before it
    # writes a step file, so the run fixtures fail and the xtime tests do not run; the xtime values are broken by
    # the value mutants of the writer and of atm_timestep instead
    (NL, "  t(\"config_start_time\", c.config_start_time);", "",
     ["init_step0_MW", "init_step0_SC", "init_step0_JW", "dycore_run_MW", "dycore_run_JW"]),
    ("tools/gen_namelist_table.py", "            if v not in acc:", "            if True:", ["namelist_table_current"]),
    # the reference init files already hold xtime = config_start_time: the init_step0_* comparison cannot see it
    (A, "  s.xtime = stamp;", "", ["unit_init_guards"]),
    (A, "    nominalMinDc = cfg.config_len_disp;", "", ["unit_init_guards", "init_restart_MW", "init_restart_SC"]),
    (A, "    cfg.config_len_disp = nominalMinDc;", "", ["unit_init_guards"]),
    (A, "  if (!std::regex_match(cfg.config_start_time, f, canonical))", "  if (false)", ["unit_init_guards"]),
    (A, "  if (!cfg.config_apply_lbcs && maxmask > 0)", "  if (false)", ["unit_init_guards"]),
    (A, "  if (cfg.config_apply_lbcs && maxmask == 0)", "  if (false)", ["unit_init_guards"]),
    (A, "  if (cfg.config_epssm != 0.0)", "  if (false)", ["unit_init_guards"]),
    (A, "  if (cfg.config_positive_definite)", "  if (false)", ["unit_init_guards"]),
    (A, "    if (n > 25) return kernel_fail", "    if (n > 26) return kernel_fail", ["unit_init_guards"]),
    (A, "  if (m.is_periodic)\n    throw Error(\"atm_initialize_deformation_weights", "  if (false)\n    throw Error(\"atm_initialize_deformation_weights",
     ["unit_init_guards"]),
    (A, "      if (a->data()[k] != 0) throw Error(\"mpas_atm_setup_bdy_masks", "      if (false) throw Error(\"mpas_atm_setup_bdy_masks",
     ["unit_init_guards"]),
    (V, "    if (m.cellsOnEdge(1, iEdge) == nCells + 1 || m.cellsOnEdge(2, iEdge) == nCells + 1)",
     "    if (m.cellsOnEdge(1, iEdge) == nCells + 1)", ["unit_init_guards"]),
    (R, "    buf = f.get_double(rv.name, record);", "    buf = f.get_double(rv.name, record), buf[0] = buf[0] * 0.5;",
     ["readrestart_MW", "readrestart_SC", "readrestart_JW"] + [f"dycore_restart0_MW_{f}" for f in "u w rho theta".split()]),
    # (attributes of a classic file come from tools/mpas_compare.py's raw header reader: name, type, bytes)
    ("tests/compare_arrays.py", "            if atts_x != atts_y:", "            if [t[::2] for t in atts_x] != [t[::2] for t in atts_y]:",
     ["compare_arrays_unit"]),
    ("tests/compare_arrays.py", "            if atts_x != atts_y:", "            if False:", ["compare_arrays_unit"]),
    (L, "double cos(double x) { return ::cppwrf::glibc::cos(arg(x)); }",
     "double cos(double x) { return ::cppwrf::glibc::mvec::cos(arg(x)); }", ["unit_libm"]),
    (L, "    *sinx = g::copysign(g::do_cos(a, da), x);", "    *sinx = g::copysign(g::do_cos(y, hp1), x);", ["unit_libm"]),
    (L, "1.0 ? __builtin_nan(\"\") : ::cppwrf::glibc::asin(x);", "1.0 ? -__builtin_nan(\"\") : ::cppwrf::glibc::asin(x);",
     ["unit_libm"]),
    # --- every initdump field (atm_mpas_init_block at t = 0) against mpas842-dbl-mw-003 / sc-002 / jw-002
    # atm_compute_solve_diagnostics
    (S, "h_edge(k, iEdge) = 0.5 * (h(k, cell1) + h(k, cell2));", "h_edge(k, iEdge) = 0.5 * (h(k, cell1) + h(k, cell1));",
     D("rho_edge", "MW SC JW")),
    (S, "ke_edge(k, iEdge) = efac * (u(k, iEdge) * u(k, iEdge));", "ke_edge(k, iEdge) = (efac * u(k, iEdge)) * u(k, iEdge);",
     D("ke", "SC JW")),
    (S, "    for (int i = 1; i <= vertexDegree; ++i) {", "    for (int i = vertexDegree; i >= 1; --i) {",
     D("vorticity pv_vertex", "SC JW")),
    (S, "divergence(k, iCell) = div * r;", "divergence(k, iCell) = div / m.areaCell(iCell);",
     D("divergence", "SC JW")),
    (S, "(ke_edge(k, e1) + ke_edge(k, e2) + ke_edge(k, e3)) * r;", "(ke_edge(k, e3) + ke_edge(k, e2) + ke_edge(k, e1)) * r;",
     D("ke", "SC JW")),
    (S, "(1. - ke_fact) * m.kiteAreasOnVertex(j, iVertex) * ke_vertex(k, iVertex) * r;",
     "(1. - ke_fact) * m.kiteAreasOnVertex(j, iVertex) * (ke_vertex(k, iVertex) * r);", D("ke", "SC JW")),
    (S, "      for (int i = 1; i <= m.nEdgesOnEdge(iEdge); ++i) {", "      for (int i = m.nEdgesOnEdge(iEdge); i >= 1; --i) {",
     D("v", "MW SC JW")),
    (S, "pv_edge(k, iEdge) = 0.5 * (pv_vertex(k, m.verticesOnEdge(1, iEdge)) + pv_vertex(k, m.verticesOnEdge(2, iEdge)));",
     "pv_edge(k, iEdge) = 0.5 * (pv_vertex(k, m.verticesOnEdge(1, iEdge)) + pv_vertex(k, m.verticesOnEdge(1, iEdge)));",
     D("pv_edge", "MW SC JW")),
    (S, "pvc = pvc + m.kiteAreasOnVertex(j, iVertex) * pv_vertex(k, iVertex) * r;",
     "pvc = pvc + m.kiteAreasOnVertex(j, iVertex) * (pv_vertex(k, iVertex) * r);", D("pv_cell gradPVn", "SC JW")),
    (S, "    gradPVt(k, iEdge) = (pv_vertex(k, v2) - pv_vertex(k, v1)) * r1;",
     "    gradPVt(k, iEdge) = (pv_vertex(k, v2) - pv_vertex(k, v1)) * r2;", D("gradPVt", "MW SC JW")),
    (S, "  const real r = config_apvm_upwinding * dt;", "  const real r = config_apvm_upwinding;", D("pv_edge", "MW SC JW")),
    (S, "  if (!(config_apvm_upwinding > 0.0))", "  if (!(config_apvm_upwinding > 1.0))",
     ["initdump_run_MW", "initdump_run_SC", "initdump_run_JW"]),
    # MW: u is horizontally uniform (vorticity = +-1.26e-17, pv_cell = gradPVn = 0, ke = 50, divergence = 1.6e-18),
    # so the reorderings above are exact there; these bugs change the MW values
    (S, "      const real s = m.edgesOnVertex_sign(i, iVertex) * m.dcEdge(iEdge);",
     "      const real s = m.edgesOnVertex_sign(i, iVertex) * m.dvEdge(iEdge);", D("vorticity pv_vertex", "MW SC JW")),
    (S, "      const real s = m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge);",
     "      const real s = m.edgesOnCell_sign(i, iCell) * m.dcEdge(iEdge);", D("divergence", "MW SC JW")),
    (S, "kec = kec + 0.25 * ke_edge(k, iEdge);", "kec = kec + 0.5 * ke_edge(k, iEdge);",
     D("ke", "MW SC JW")),
    (S, "real pvc = 0.0;\n    const real r = m.invAreaCell(iCell);\n    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n      const int iVertex = m.verticesOnCell(i, iCell);",
     "real pvc = 0.0;\n    const real r = m.invAreaCell(iCell);\n    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n      const int iVertex = m.verticesOnCell(1, iCell);",
     D("pv_cell gradPVn", "SC JW") + D("pv_cell", "MW")),  # MW gradPVn: neighbouring cells change alike
    (S, "    gradPVn(k, iEdge) = (pv_cell(k, c2) - pv_cell(k, c1)) * r2;",
     "    gradPVn(k, iEdge) = (pv_vertex(k, c2) - pv_vertex(k, c1)) * r2;", D("gradPVn", "MW SC JW")),
    (S, "  if (!(config_apvm_upwinding > 0.0))", "  if (false)", ["unit_init_guards"]),
    (A, "    if ((nVertLevels % 2 != 0 || nVertLevels <= 2) && std::find(pow_tail.begin(), pow_tail.end(), n) != pow_tail.end()) continue;",
     "    if (false && std::find(pow_tail.begin(), pow_tail.end(), n) != pow_tail.end()) continue;", ["unit_init_guards"]),
    (A, "    if ((nVertLevels % 2 != 0 || nVertLevels <= 2) && std::find(pow_tail.begin(), pow_tail.end(), n) != pow_tail.end()) continue;",
     "    if ((nVertLevels % 2 != 0) && std::find(pow_tail.begin(), pow_tail.end(), n) != pow_tail.end()) continue;", ["unit_init_guards"]),
    # The scalar pow loop for nVertLevels <= 2 (atm_init_coupled_diagnostics) has no mutant: every reference has
    # nVertLevels >= 26, so no test can tell it from the vector loop; the fields it feeds are refused unless
    # --unverified (the two mutants above).
    # mpas_reconstruct
    (RC, "uReconstructX(k, iCell) + coeffs_reconstruct(1, i, iCell) * u(k, iEdge);",
     "uReconstructX(k, iCell) + coeffs_reconstruct(2, i, iCell) * u(k, iEdge);", D("uReconstructX uReconstructZonal", "MW SC JW")),
    (RC, "uReconstructY(k, iCell) + coeffs_reconstruct(2, i, iCell) * u(k, iEdge);",
     "uReconstructY(k, iCell) + coeffs_reconstruct(1, i, iCell) * u(k, iEdge);", D("uReconstructY uReconstructMeridional", "MW SC JW")),
    (RC, "uReconstructZ(k, iCell) + coeffs_reconstruct(3, i, iCell) * u(k, iEdge);",
     "uReconstructZ(k, iCell) + coeffs_reconstruct(1, i, iCell) * u(k, iEdge);", D("uReconstructZ", "MW SC JW")),
    (RC, "        uReconstructZonal(k, iCell) = uReconstructX(k, iCell);", "        uReconstructZonal(k, iCell) = uReconstructY(k, iCell);",
     D("uReconstructZonal", "MW SC")),
    (RC, "        uReconstructMeridional(k, iCell) = uReconstructY(k, iCell);",
     "        uReconstructMeridional(k, iCell) = uReconstructX(k, iCell);", D("uReconstructMeridional", "MW SC")),
    # sincos versus sin / cos of latCell (VR:310-311): no difference on any JW cell, an equivalent mutant there
    (RC, "            -((uReconstructX(k, iCell) * clon + uReconstructY(k, iCell) * slon) * slat) + uReconstructZ(k, iCell) * clat;",
     "            -(uReconstructX(k, iCell) * clon * slat + uReconstructY(k, iCell) * slon * slat) + uReconstructZ(k, iCell) * clat;",
     D("uReconstructMeridional", "JW")),
    (RC, "      libm::sincos(m.lonCell(iCell), &slon, &clon);", "      libm::sincos(m.lonCell(iCell), &clon, &slon);",
     D("uReconstructZonal uReconstructMeridional", "JW")),
    # the init-block arrays the restart and step files do not hold (initdump only)
    (A, "m.invAreaCell(iCell) = 1.0 / m.areaCell(iCell);",
     "m.invAreaCell(iCell) = 1.0 / std::sqrt(m.areaCell(iCell)) / std::sqrt(m.areaCell(iCell));", D("invAreaCell", "MW SC JW")),
    (A, "m.invDvEdge(iEdge) = 1.0 / m.dvEdge(iEdge);",
     "m.invDvEdge(iEdge) = 1.0 / std::sqrt(m.dvEdge(iEdge)) / std::sqrt(m.dvEdge(iEdge));", D("invDvEdge", "SC JW")),
    (A, "m.invDcEdge(iEdge) = 1.0 / m.dcEdge(iEdge);",
     "m.invDcEdge(iEdge) = 1.0 / std::sqrt(m.dcEdge(iEdge)) / std::sqrt(m.dcEdge(iEdge));", D("invDcEdge", "SC JW")),
    (A, "m.invAreaTriangle(iVertex) = 1.0 / m.areaTriangle(iVertex);",
     "m.invAreaTriangle(iVertex) = 1.0 / std::sqrt(m.areaTriangle(iVertex)) / std::sqrt(m.areaTriangle(iVertex));",
     D("invAreaTriangle", "MW SC JW")),
    (A, "m.invDvEdge(iEdge) = 1.0 / m.dvEdge(iEdge);", "m.invDvEdge(iEdge) = 1.0 / m.dcEdge(iEdge);", D("invDvEdge", "MW SC JW")),
    (A, "m.invDcEdge(iEdge) = 1.0 / m.dcEdge(iEdge);", "m.invDcEdge(iEdge) = 1.0 / m.dvEdge(iEdge);", D("invDcEdge", "MW SC JW")),
    (A, "          m.zb3_cell(k, i, iCell) = m.zb3(k, side, e);", "          m.zb3_cell(k, i, iCell) = m.zb(k, side, e);",
     D("zb3_cell", "MW SC JW")),
    (A, "        d.rw(k, iCell) = d.rw(k, iCell) - m.edgesOnCell_sign(i, iCell) *",
     "        d.rw(k, iCell) = d.rw(k, iCell) - ", D("rw", "MW SC JW")),
    (A, "        m.edgesOnCell_sign(i, iCell) = side == 1 ? 1.0 : -1.0;", "        m.edgesOnCell_sign(i, iCell) = 1.0;",
     D("edgesOnCell_sign", "MW SC JW")),
    (A, "          m.edgesOnVertex_sign(i, iVtx) = -1.0;", "          m.edgesOnVertex_sign(i, iVtx) = 1.0;",
     D("edgesOnVertex_sign", "MW SC JW")),
    (A, "          m.zb_cell(k, i, iCell) = m.zb(k, side, e);", "          m.zb_cell(k, i, iCell) = m.zb(k, 1, e);",
     D("zb_cell", "MW SC JW")),
    (A, "          m.zb3_cell(k, i, iCell) = m.zb3(k, side, e);", "          m.zb3_cell(k, i, iCell) = m.zb3(k, 1, e);",
     D("zb3_cell", "SC JW")),
    (A, "            m.kiteForCell(i, iCell) = j;", "            m.kiteForCell(i, iCell) = 1;", D("kiteForCell", "MW SC JW")),
    (A, "    for (int iCell = 1; iCell <= n; ++iCell) m.advCellsForEdge(iCell, iEdge) = cell_list[iCell];",
     "    for (int iCell = 1; iCell <= n; ++iCell) m.advCellsForEdge(iCell, iEdge) = cell_list[1];", D("advCellsForEdge", "MW SC JW")),
    (A, "    m.nAdvCellsForEdge(iEdge) = n;", "    m.nAdvCellsForEdge(iEdge) = n - 1;", D("nAdvCellsForEdge", "MW SC JW")),
    (A, "    j_in = slot(cell1);  // :1513-1517\n    adv(j_in, iEdge) = adv(j_in, iEdge) + 0.5;",
     "    j_in = slot(cell1);  // :1513-1517\n    adv(j_in, iEdge) = adv(j_in, iEdge) + 0.25;", D("adv_coefs", "MW SC JW")),
    (A, "m.adv_coefs_3rd.data()[k] = c * m.adv_coefs_3rd.data()[k];", "m.adv_coefs_3rd.data()[k] = m.adv_coefs_3rd.data()[k];",
     D("adv_coefs_3rd", "MW SC")),  # JW: config_coef_3rd_order = 1
    (A, "    adv3(j_in, iEdge) = adv3(j_in, iEdge) - m.deriv_two(1, 2, iEdge);",
     "    adv3(j_in, iEdge) = adv3(j_in, iEdge) + m.deriv_two(1, 2, iEdge);", D("adv_coefs_3rd", "MW SC JW")),
    # JW: config_h_ScaleWithMesh = true overwrites the fills; meshDensity = 1, so the bug must change the argument
    (A, "m.meshScalingDel2(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 2.0, 0.25);",
     "m.meshScalingDel2(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 4.0, 0.25);",
     D("meshScalingDel2", "SC JW")),
    (A, "m.meshScalingDel4(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 2.0, 0.75);",
     "m.meshScalingDel4(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 4.0, 0.75);",
     D("meshScalingDel4", "SC JW")),
    (A, "m.meshScalingRegionalEdge(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 2.0, 0.25);",
     "m.meshScalingRegionalEdge(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 4.0, 0.25);",
     D("meshScalingRegionalEdge", "SC JW")),
    (A, "      m.meshScalingRegionalCell(iCell) = 1.0 / libm::mvec_pow(m.meshDensity(iCell), 0.25);",
     "      m.meshScalingRegionalCell(iCell) = 1.0 / libm::mvec_pow(0.5 * m.meshDensity(iCell), 0.25);",
     D("meshScalingRegionalCell", "SC JW")),
    (A, "      if (m.cellsOnEdge(1, m.edgesOnCell(i, iCell)) != iCell) {", "      if (false) {",
     D("deformation_coef_c2 deformation_coef_s2 deformation_coef_cs", "MW SC JW")),
    (A, "      thetat[i] = libm::atan2(dy, dx) - pii / 2.;", "      thetat[i] = libm::atan2(dy, dx) + pii / 2.;",
     D("deformation_coef_c deformation_coef_s", "MW SC JW")),
    (A, "  fill_all(m.meshScalingDel2, 1.0);", "  fill_all(m.meshScalingDel2, 0.5);", D("meshScalingDel2", "MW SC")),
    (A, "  fill_all(m.meshScalingDel4, 1.0);", "  fill_all(m.meshScalingDel4, 0.5);", D("meshScalingDel4", "MW SC")),
    (A, "  fill_all(m.meshScalingRegionalCell, 1.0);", "  fill_all(m.meshScalingRegionalCell, 0.5);",
     D("meshScalingRegionalCell", "MW SC")),
    (A, "  fill_all(m.meshScalingRegionalEdge, 1.0);", "  fill_all(m.meshScalingRegionalEdge, 0.5);",
     D("meshScalingRegionalEdge", "MW SC")),
    (A, "      epssm_coeff_u[k] = min_coeff;", "      epssm_coeff_u[k] = max_coeff;", D("etp etm", "MW SC JW")),
    (A, "      epssm_coeff_w[k] = min_coeff;", "      epssm_coeff_w[k] = max_coeff;", D("ewp ewm", "MW SC JW")),
    (A, "    if (m.bdyMaskCell.data()[k] > nRelaxZone)", "    if (m.bdyMaskCell.data()[k] >= 0)", D("specZoneMaskCell", "MW SC JW")),
    (A, "    if (m.bdyMaskEdge.data()[k] > nRelaxZone)", "    if (m.bdyMaskEdge.data()[k] >= 0)", D("specZoneMaskEdge", "MW SC JW")),
    (A, "    if (m.bdyMaskVertex.data()[k] > nRelaxZone)", "    if (m.bdyMaskVertex.data()[k] >= 0)", D("specZoneMaskVertex", "MW SC JW")),
    (A, "  fill_all(m.nearestRelaxationCell, nCells + 1);", "  fill_all(m.nearestRelaxationCell, nCells);",
     D("nearestRelaxationCell", "MW SC JW")),
    (A, "      theta_m(k, iCell) = s.theta(k, iCell) * (1. + rvord * s.scalars(index_qv, k, iCell));",
     "      theta_m(k, iCell) = s.theta_base(k, iCell) * (1. + rvord * s.scalars(index_qv, k, iCell));", D("theta_m rtheta_p", "MW SC JW")),
    (A, "      rho_zz(k, iCell) = s.rho(k, iCell) / zz(k, iCell);", "      rho_zz(k, iCell) = s.rho(k, iCell) * (1.0 / zz(k, iCell));",
     D("rho_zz ru rho_p", "MW SC JW")),
    (A, "      d.ru(k, iEdge) = 0.5 * s.u(k, iEdge) * (rho_zz(k, cell1) + rho_zz(k, cell2));",
     "      d.ru(k, iEdge) = 0.5 * s.u(k, iEdge) * (rho_zz(k, cell1) + rho_zz(k, cell1));", D("ru", "MW SC JW")),
    (A, "(m.zb_cell(k, i, iCell) + std::copysign(1.0, flux) * m.zb3_cell(k, i, iCell))",
     "(m.zb_cell(k, i, iCell) + m.zb3_cell(k, i, iCell))", D("rw", "SC JW")),
    (A, "d.rho_p(k, iCell) = rho_zz(k, iCell) - s.rho_base(k, iCell);", "d.rho_p(k, iCell) = s.rho(k, iCell) - s.rho_base(k, iCell);",
     D("rho_p", "MW SC JW")),
    (A, "      d.exner(k, iCell) = vector ? libm::mvec_pow(xe, rcv) : libm::pow(xe, rcv);",
     "      d.exner(k, iCell) = libm::pow(xe, rcv);", D("exner pressure_p", "MW SC JW")),
    (A, "      d.exner_base(k, iCell) = vector ? libm::mvec_pow(xb, rcv) : libm::pow(xb, rcv);",
     "      d.exner_base(k, iCell) = libm::pow(xb, rcv);", D("exner_base pressure_base", "MW SC JW")),
    (A, "    for (int k = 1; k <= nVertLevels; ++k) d.rtheta_base(k, iCell) = s.theta_base(k, iCell) * s.rho_base(k, iCell);",
     "    for (int k = 1; k <= nVertLevels; ++k) d.rtheta_base(k, iCell) = s.rho_base(k, iCell) * s.theta_base(k, iCell) * 1.0000000000000002;",
     D("rtheta_base", "MW SC JW")),
    # SC: zb = zb3 = w = 0, zz = 1 and one areaTriangle, so divergence = rw = zb_cell = zb3_cell = 0 there; these
    # bugs (wrong array, missing sign) change them on every case
    (S, "      const real s = m.edgesOnCell_sign(i, iCell) * m.dvEdge(iEdge);", "      const real s = m.dvEdge(iEdge);",
     D("divergence", "MW SC JW")),
    (A, "m.invAreaTriangle(iVertex) = 1.0 / m.areaTriangle(iVertex);",
     "m.invAreaTriangle(iVertex) = 1.0 / m.kiteAreasOnVertex(1, iVertex);", D("invAreaTriangle", "MW SC JW")),
    (A, "      rho_zz(k, iCell) = s.rho(k, iCell) / zz(k, iCell);", "      rho_zz(k, iCell) = s.rho_base(k, iCell) / zz(k, iCell);",
     D("rho_zz rho_p", "MW SC JW")),
    (A, "    d.rw(1, iCell) = 0.0;", "    d.rw(1, iCell) = 1.0;", D("rw", "MW SC JW")),
    (A, "          m.zb_cell(k, i, iCell) = m.zb(k, side, e);", "          m.zb_cell(k, i, iCell) = m.zgrid(k, iCell);",
     D("zb_cell", "MW SC JW")),
    (A, "          m.zb3_cell(k, i, iCell) = m.zb3(k, side, e);", "          m.zb3_cell(k, i, iCell) = m.zgrid(k, iCell);",
     D("zb3_cell", "MW SC JW")),
    (W, "    std::vector<char> v(ref.c->begin(), ref.c->end());", "    std::vector<char> v(ref.c->rbegin(), ref.c->rend());",
     D("xtime", "MW SC JW")),
    ("tests/CMakeLists.txt", "  xtime\n  invAreaCell", "  invAreaCell", ["initdump_vars_MW", "initdump_vars_SC", "initdump_vars_JW"]),
    # --- review fixes of the review fixes: namelist values, integers, groups; atm_core_init; guards; writer; libm NaNs
    (NL, "    return bx == by;", "    return x == y;", ["unit_namelist"]),
    (NL, "    while (i < s.size() && (s[i] == ' ' || s[i] == '\\t' || s[i] == '\\r' || s[i] == '\\n')) {",
     "    while (i < s.size() && (s[i] == ' ' || s[i] == '\\t')) {", ["unit_namelist"]),
    (NL, "    if (errno == ERANGE || x < INT_MIN || x > INT_MAX) throw", "    if (false) throw", ["unit_namelist"]),
    (NL, "    if (v.text.size() > 512) throw", "    if (false) throw", ["unit_namelist"]),
    (NL, "      if (!groups.insert(record).second)", "      if (false)", ["unit_namelist"]),
    (NL, "    const auto at = [&] { return path + \":\" + std::to_string(name_line); };",
     "    const auto at = [&] { return path + \":\" + std::to_string(line); };", ["unit_namelist"]),
    (NL, "  if (kessler || thompson || wsm6) v.push_back(\"qr\");",
     "  if (thompson || wsm6) v.push_back(\"qr\");", ["unit_namelist", "err_scalars_missing"]),
    (NL, "  t(\"config_microp_scheme\", c.config_microp_scheme);", "", ["err_scalars_missing"]),
    (X, "    if (a.scalars != want) {", "    if (false) {", ["err_scalars_extra", "err_scalars_missing"]),
    (A, "  if (mo < 1 || mo > 12 || v(3) < 1 || v(3) > days[mo] || v(4) > 23 || v(5) > 59 || v(6) > 59)", "  if (false)",
     ["unit_init_guards"]),
    (A, "  const std::string stamp = atm_start_time_stamp(cfg);  // :238-239\n  atm_core_init_len_disp(m, cfg, log);                // :155-201",
     "  atm_core_init_len_disp(m, cfg, log);                // :155-201\n  const std::string stamp = atm_start_time_stamp(cfg);  // :238-239",
     ["unit_init_guards"]),
    (A, "  atm_core_init_len_disp(m, cfg, log);                // :155-201",
     "  { InitConfig c = cfg; atm_core_init_len_disp(m, c, log); }", ["unit_init_guards"]),
    (A, "  if (!m.bdyMaskCell.allocated()) throw", "  if (false) throw", ["unit_init_guards"]),
    (A, "  if (cfg.config_apply_lbcs)\n    throw Error(\"mpas_atm_run_compatibility: config_apply_lbcs = true (limited-area",
     "  if (false)\n    throw Error(\"mpas_atm_run_compatibility: config_apply_lbcs = true (limited-area", ["unit_init_guards"]),
    (A, "    if (m.meshDensity(iCell) != 1.0) return true;", "    if (false) return true;", ["unit_init_guards"]),
    (A, "    if (scaled_mesh && std::find(scaling.begin(), scaling.end(), n) != scaling.end()) continue;",
     "    if (false && std::find(scaling.begin(), scaling.end(), n) != scaling.end()) continue;", ["unit_init_guards"]),
    (A, "    if (n > 25) return kernel_fail", "    if (n >= 25) return kernel_fail", ["unit_init_guards"]),
    (V, "  if (N < 1) return kernel_fail(\"mpas_legs: N < 1\");", "", ["unit_init_guards"]),
    (W, "  if (opt.nprocs < 1 || opt.nprocs > 9) throw", "  if (false) throw", ["unit_io_core"]),
    (W, "    std::remove(path.c_str());", "    (void)path;", ["unit_io_core"]),
    ("src/core/decomp.cpp",
     "  return static_cast<std::size_t>(j - 1) + static_cast<std::size_t>(dim1) * static_cast<std::size_t>(i - 1);",
     "  return static_cast<std::size_t>((j - 1) + dim1 * (i - 1));", ["unit_decomp"]),
    ("src/core/decomp.cpp", "    if (nEdgesOnCell[i - 1] < 0 || nEdgesOnCell[i - 1] > maxEdges)", "    if (false)", ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (nCellsGlobal < 0) throw", "  if (false) throw", ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (nCells < 0 || maxCells < 0 || nEdges < 0) throw", "  if (false) throw", ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (n2 < 0 || static_cast<std::size_t>(n2) > sorted.size())", "  if (false)", ["unit_decomp"]),
    ("src/core/decomp.cpp", "      innerDim > ext(field, 0) || outerDim > ext(field, 1))", "      false)", ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (innerDim < 0 || outerDim < 0 || indexSpaceDim < 0 || indexSpaceDim > ext(indexToID, 0) ||",
     "  if (innerDim < 0 || outerDim < 0 || indexSpaceDim < 0 ||", ["unit_decomp"]),
    ("src/core/field.hpp", "      if (e != 0 && n > data_.max_size() / static_cast<std::size_t>(e))",
     "      if (false)", ["unit_decomp"]),
    ("src/core/field.hpp", "    if (d < 0) throw Error(\"FArray: negative dimension index\");", "", ["unit_decomp"]),
    ("tests/compare_arrays.py", "            if atts_x != atts_y:", "            if sorted(atts_x) != sorted(atts_y):",
     ["compare_arrays_unit"]),
    # (an empty name would also fail as a missing variable: the mutant restores the old filter)
    ("tests/compare_arrays.py", "    names = a.vars.split(\",\")\n", "    names = [v for v in a.vars.split(\",\") if v]\n",
     ["compare_arrays_unit"]),
    ("tools/gen_namelist_table.py", "        if key in out:", "        if False:", ["namelist_gen_errors"]),
    ("tools/gen_namelist_table.py", "            if typ != \"character\" and quoted:", "            if False:", ["namelist_gen_errors"]),
    ("tools/gen_namelist_table.py", "        if not -2**31 <= int(text) <= 2**31 - 1:", "        if False:", ["namelist_gen_errors"]),
    ("tools/gen_namelist_table.py", "        if not math.isfinite(x):", "        if False:", ["namelist_gen_errors"]),
    ("tools/gen_namelist_table.py",
     "        t = re.match(r\"(?:[^!'\\\"]|'[^']*'|\\\"[^\\\"]*\\\")*\", line).group(0).strip()",
     "        t = line.split(\"!\")[0].strip()", ["namelist_gen_errors"]),
    (W, "    return s.substr(0, s.find('\\0'));", "      return s;", ["global_atts"]),
    (R, "  while (!s.empty() && s.back() == ' ') s.pop_back();\n  return s;\n}",
     "  while (!s.empty() && (s.back() == ' ' || s.back() == '\\0')) s.pop_back();\n  return s;\n}", ["global_atts"]),
    # NaN arguments: without the barrier GCC folds the caller's -x into the ports' x / x, x + y
    (L, "  asm(\"\" : \"+x\"(x));", "", ["unit_libm"]),
    (L, "1.0 ? __builtin_nan(\"\") : ::cppwrf::glibc::acos(x);", "1.0 ? -__builtin_nan(\"\") : ::cppwrf::glibc::acos(x);",
     ["unit_libm"]),
    # tests no mutant killed so far
    (R, "    if (!f.has_dim(\"nVertLevels\")) throw", "    if (false) throw", ["err_missing_nvl"]),
    (R, "    if (f.has_dim(\"nVertLevelsP1\") && f.dim_len", "    if (false && f.dim_len", ["err_nvlp1"]),
    (R, "      if (vi.shape[k] != kStrLen)", "      if (false)", ["err_strlen"]),
    (R, "  if (f.has_dim(\"TWO\") && f.dim_len(\"TWO\") != 2) throw", "  if (false) throw", ["err_two"]),
    # --- the two routines on arrays that hold values (unit_solve_diag): each zeroing of an accumulation
    (S, "    real vort = 0.0;", "    real vort = vorticity(k, iVertex);", ["unit_solve_diag"]),
    (S, "    real div = 0.0;", "    real div = divergence(k, iCell);", ["unit_solve_diag"]),
    (S, "    real kec = 0.0;", "    real kec = ke(k, iCell);", ["unit_solve_diag"]),
    (S, "      real ve = 0.0;", "      real ve = v(k, iEdge);", ["unit_solve_diag"]),
    (S, "    real pvc = 0.0;", "    real pvc = pv_cell(k, iCell);", ["unit_solve_diag"]),
    (RC, "      uReconstructX(k, iCell) = 0.0;\n", "", ["unit_solve_diag"]),
    (RC, "      uReconstructY(k, iCell) = 0.0;\n", "", ["unit_solve_diag"]),
    (RC, "      uReconstructZ(k, iCell) = 0.0;\n", "", ["unit_solve_diag"]),
    # rk_step (TI:7307-7310): always recomputing v, never, inverted, the absent case, the range check
    (S, "    if (*rk_step != 3) reconstruct_v = false;", "    if (*rk_step == 0) reconstruct_v = false;", ["unit_solve_diag"]),
    (S, "    if (*rk_step != 3) reconstruct_v = false;", "    if (*rk_step != 1) reconstruct_v = false;", ["unit_solve_diag"]),
    (S, "  if (rk_step.has_value()) {", "  if (true) {", ["unit_solve_diag"]),
    (S, "  if (rk_step && (*rk_step < 1 || *rk_step > 3))", "  if (rk_step && (*rk_step < 0 || *rk_step > 3))",
     ["unit_solve_diag"]),
    (S, "  if (rk_step && (*rk_step < 1 || *rk_step > 3))", "  if (rk_step && (*rk_step < 1 || *rk_step > 4))",
     ["unit_solve_diag"]),
    # one thread's ranges, extents, kiteForCell, vertexDegree, APVM, nVertLevels
    (S, "  if (cellStart != 1 || cellEnd != m.nCells ||", "  if (cellEnd != m.nCells ||", ["unit_solve_diag"]),
    (S, "vertexEnd != m.nVertices || edgeStart != 1 ||", "vertexEnd != m.nVertices ||", ["unit_solve_diag"]),
    (S, "  if (a.rank() != 2 || a.extent(0) != nL || a.extent(1) != n1)\n    fail(", "  if (a.rank() != 2 || a.extent(0) != nL)\n    fail(",
     ["unit_solve_diag"]),
    (S, "      if (m.kiteForCell(i, iCell) < 1 || m.kiteForCell(i, iCell) > vertexDegree)",
     "      if (m.kiteForCell(i, iCell) < 1)", ["unit_solve_diag"]),
    (S, "      if (m.kiteForCell(i, iCell) < 1 || m.kiteForCell(i, iCell) > vertexDegree)",
     "      if (m.kiteForCell(i, iCell) > vertexDegree)", ["unit_solve_diag"]),
    (S, "  if (vertexDegree != 3) fail(", "  if (false) fail(", ["unit_solve_diag"]),
    (S, "  if (!(config_apvm_upwinding > 0.0))", "  if (config_apvm_upwinding == 0.0)", ["unit_solve_diag"]),
    (S, "  if (nL < 1) throw Error(\"allocate_solve_diag_work", "  if (false) throw Error(\"allocate_solve_diag_work",
     ["unit_solve_diag"]),
    (S, "  if (nL < 1) throw Error(\"allocate_solve_diag_fields", "  if (false) throw Error(\"allocate_solve_diag_fields",
     ["unit_solve_diag"]),
    (S, "  w.ke_vertex.allocate({nL, m.nVertices + 1}, 0.0);", "  w.ke_vertex.allocate({nL, m.nVertices + 2}, 0.0);",
     ["unit_solve_diag"]),
    (S, "  for (auto* a : {&d.vorticity, &d.pv_vertex}) a->allocate({nL, nV}, 0.0);",
     "  for (auto* a : {&d.vorticity, &d.pv_vertex}) a->allocate({nL, nV + 1}, 0.0);", ["unit_solve_diag"]),
    # mpas_reconstruct_2d: Fortran's -a*b is -(a*b) (no negation of a NaN); sincos, not sin / cos; its checks
    (RC, "-(uReconstructX(k, iCell) * slon) + uReconstructY(k, iCell) * clon;",
     "-uReconstructX(k, iCell) * slon + uReconstructY(k, iCell) * clon;", ["unit_solve_diag"]),
    (RC, "-((uReconstructX(k, iCell) * clon + uReconstructY(k, iCell) * slon) * slat) + uReconstructZ(k, iCell) * clat;",
     "-(uReconstructX(k, iCell) * clon + uReconstructY(k, iCell) * slon) * slat + uReconstructZ(k, iCell) * clat;",
     ["unit_solve_diag"]),
    # (sincos -> sin / cos of latCell is not here: on |lat| < pi/2 no value is known where they differ, see
    # tests/test_solve_diag.cpp)
    (RC, "      libm::sincos(m.lonCell(iCell), &slon, &clon);",
     "      slon = libm::sin(m.lonCell(iCell)), clon = libm::cos(m.lonCell(iCell));", ["unit_solve_diag"]),
    (RC, "  if (a.rank() != 2 || a.extent(0) != nL || a.extent(1) != n1)\n    throw",
     "  if (a.rank() != 2 || a.extent(0) != nL)\n    throw", ["unit_solve_diag"]),
    (RC, "coeffs_reconstruct.extent(2) < nCells)\n    throw Error(",
     "coeffs_reconstruct.extent(2) < nCells)\n    (void)0;\n  if (false) throw Error(", ["unit_solve_diag"]),
    # the harness itself: a test that was not run is not a kill; a test that fails without the mutant is not a kill
    ("tests/mutation_check.py", "    return {t for t in tests if test_status(out, t) != \"Passed\"}",
     "    return {t for t in tests if test_status(out, t) is None}", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "status != \"Passed\" and \"Not Run\" not in status and", "status != \"Passed\" and",
     ["mutation_check_unit"]),
    # --unverified on the CLI (sc_init.nc: nVertLevels = 3) and the exact verified lists
    (X, "    else if (s == \"--unverified\") a.unverified = true;", "    else if (s == \"--unverified\") a.unverified = false;",
     ["init_unverified_SC"]),
    (X, "      if (is_computed && !a.unverified && std::find(verified.begin(), verified.end(), f) == verified.end())",
     "      if (false)", ["err_unverified"]),
    (A, "  const std::vector<std::string> pow_tail = {\"exner\", \"exner_base\", \"pressure_p\", \"pressure_base\"};",
     "  const std::vector<std::string> pow_tail = {\"exner\", \"pressure_p\", \"pressure_base\"};", ["unit_init_guards"]),
    # --- hardening: guards, refusals before the file is created, the separators gfortran
    # fails on, the C locale, the libm barrier of every port
    ("src/core/decomp.cpp", "  const auto ext = [](const FArray<int>& a, int d) { return a.allocated() ? a.extent(d) : 0; };",
     "  const auto ext = [](const FArray<int>& a, int d) { return a.extent(d); };", ["unit_decomp"]),
    ("src/core/decomp.cpp", "      innerDim > ext(field, 0) || outerDim > ext(field, 1))", "      innerDim > ext(field, 0))",
     ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (nCellsGlobal == INT_MAX) throw", "  if (false) throw", ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (maxEdges == INT_MAX || nCells == INT_MAX) throw", "  if (maxEdges == INT_MAX) throw",
     ["unit_decomp"]),
    ("src/core/decomp.cpp", "  if (nCells == INT_MAX || maxCells == INT_MAX || nEdges == INT_MAX)",
     "  if (nCells == INT_MAX || maxCells == INT_MAX)", ["unit_decomp"]),
    ("src/core/field.hpp", "      if (e != 0 && n > data_.max_size() / static_cast<std::size_t>(e))",
     "      if (e != 0 && n > std::numeric_limits<std::size_t>::max() / static_cast<std::size_t>(e))", ["unit_decomp"]),
    ("src/core/field.hpp", "    data_.assign(n, fill);  // first:", "    ext_ = extents;\n    data_.assign(n, fill);  // first:",
     ["unit_decomp"]),
    (N, "    if (n > std::numeric_limits<std::size_t>::max() / x)\n      throw", "    if (false)\n      throw", ["unit_io_core"]),
    (A, "    if (ne < 1 || ne > m.maxEdges)", "    if (ne < 1)", ["unit_init_guards"]),
    (A, "    if (ne < 1 || ne > m.maxEdges)", "    if (ne > m.maxEdges)", ["unit_init_guards"]),
    (A, "  if (!m.meshDensity.allocated() || m.meshDensity.extent(0) < m.nCells)\n    throw", "  if (false)\n    throw",
     ["unit_init_guards"]),
    # the CLI's scaled-mesh flag: the verified scaling of an even nCells is written without --unverified (no input
    # has an odd nCells; the refusal is unit_init_guards')
    (X, "init_block_verified_fields(in.mesh.nVertLevels, mesh_scaling_unverified(in.mesh, cfg));",
     "init_block_verified_fields(in.mesh.nVertLevels, true);", ["init_scaled_mesh"]),
    (NL, "  return strtod_l(s.c_str(), nullptr, c);", "  return (void)c, std::strtod(s.c_str(), nullptr);", ["unit_namelist_locale"]),
    (NL, "    if (commas > 1) throw", "    if (false) throw", ["unit_namelist"]),
    (NL, "    if (v.quoted && i < s.size() && !std::isspace", "    if (false && i < s.size() && !std::isspace", ["unit_namelist"]),
    (NL, "    out[key] = match;", "    out[key] = v;", ["unit_namelist"]),
    (NL, "  } else {\n    throw Error(\"active scalars: config_physics_suite", "  } else if (false) {\n    throw Error(\"active scalars: config_physics_suite", ["unit_namelist"]),
    (NL, "  if (c.config_les_model != \"none\") throw", "  if (false) throw", ["unit_namelist"]),
    (NL, "  if (cu != \"off\" && cu != \"cu_ntiedtke\" && cu != \"cu_grell_freitas\")\n    throw", "  if (false)\n    throw",
     ["unit_namelist"]),
    (NL, "  if (pbl != \"off\" && pbl != \"bl_ysu\" && pbl != \"bl_mynn\")\n    throw", "  if (false)\n    throw",
     ["unit_namelist"]),
    ("tools/gen_namelist_table.py", "            if rec in seen:", "            if False:", ["namelist_gen_errors"]),
    (W, "    if (!names.insert(n).second) throw", "    if (false) throw", ["unit_io_core"]),
    (W, "    if (ref.c && ref.c->size() > kStrLen) throw", "    if (false) throw", ["unit_io_core"]),
    (W, "      if (d != \"Time\") (void)file_dim(m, d);", "      (void)d;", ["unit_io_core"]),
    (W, "    f.put_att_text(\"\", \"git_version\", trimmed(opt.git_version));",
     "    f.put_att_text(\"\", \"git_version\", opt.git_version);", ["unit_io_core"]),
    (W, "    while (!s.empty() && s.back() == ' ') s.pop_back();\n    return s.substr(0, s.find('\\0'));",
     "      return s.substr(0, s.find('\\0'));", ["global_atts"]),
    # an empty parent_id not written at all: only a check of NetCDF's status finds the attribute missing
    (W, "    f.put_att_text(\"\", \"parent_id\", trimmed(m.parent_id));",
     "    if (!trimmed(m.parent_id).empty()) f.put_att_text(\"\", \"parent_id\", trimmed(m.parent_id));", ["global_atts"]),
    (R, "rtrim(file_id).empty() ? parent_id :", "false ? parent_id :", ["global_atts"]),
    (R, "(rtrim(file_id) + \"\\n\" + rtrim(parent_id)).substr(0, kStrKIND);", "(rtrim(file_id) + \"\\n\" + rtrim(parent_id));",
     ["unit_io_core"]),
    (L, "CPPMPAS_FORCEINLINE double sin(double x) { return ::cppwrf::glibc::sin(arg(x)); }",
     "CPPMPAS_FORCEINLINE double sin(double x) { return ::cppwrf::glibc::sin(x); }", ["unit_libm"]),
    (L, "CPPMPAS_FORCEINLINE double cos(double x) { return ::cppwrf::glibc::cos(arg(x)); }",
     "CPPMPAS_FORCEINLINE double cos(double x) { return ::cppwrf::glibc::cos(x); }", ["unit_libm"]),
    # removing arg() from asin, acos, atan2, pow or mvec_pow (either argument) changes no bit under g++ 14.2 -O3,
    # even with -x written at the call (unit_libm calls every port so): g++ does not fold the negation there, so those
    # mutants are equivalent today; unit_libm would fail on a compiler that folds it
    (L, "  x = arg(x);\n  constexpr double hp0", "  constexpr double hp0", ["unit_libm"]),
    # --- the harness: what kills, the selection, the baseline in one process at a time, the restored
    # source checked again (unit tests of main() with a simulated cmake / ctest)
    ("tests/mutation_check.py", " and \"Skipped\" not in status\n", "\n", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "            and \"Timeout\" not in status)", "            )", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "\n    return rc != 0 and killed(status) and t not in broken",
     "\n    return rc != 0 and killed(status)", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "\n    return rc != 0 and killed(status) and t not in broken",
     "\n    return killed(status) and t not in broken", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "    if not re.fullmatch(r\"[0-9]+(,[0-9]+)+\", sel):", "    if not re.match(r\"[0-9]+(,[0-9]+)+\", sel):",
     ["mutation_check_unit"]),
    ("tests/mutation_check.py", "\n    if len(set(idx)) != len(idx):", "\n    if False:", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "        if i >= n:\n", "        if i > n:\n", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "\n        if int(sel) >= n:", "\n        if int(sel) > n:", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "[\"ctest\", \"--test-dir\", str(build), \"-j\", \"1\", \"-R\"", "[\"ctest\", \"--test-dir\", str(build), \"-R\"",
     ["mutation_check_unit"]),
    ("tests/mutation_check.py", "    return \"^(\" + \"|\".join(re.escape(t) for t in tests) + \")$\"",
     "    return \"^(\" + \"|\".join(tests) + \")$\"", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "\n        for t in sorted(not_passing(r.stdout, covered)):", "\n        for t in []:",
     ["mutation_check_unit"]),
]


# ---------------------------------------------------------------------------------------------------------------
# the dycore (src/core_atmosphere/atm_dycore.cpp, atm_dissipation.cpp) against the MW step files, its checks and the
# run command
DY, DS = "src/core_atmosphere/atm_dycore.cpp", "src/core_atmosphere/atm_dissipation.cpp"


def ST(steps, fields="u w rho_zz theta_m rho theta pressure_p"):
    """dycore_MW_step<n>_<field> tests (tests/CMakeLists.txt)"""
    return [f"dycore_MW_step{n}_{f}" for n in steps for f in fields.split()]


def JST(steps, fields="u w rho_zz theta_m rho theta pressure_p"):
    """dycore_JW_step<n>_<field> tests (tests/CMakeLists.txt)"""
    return [f"dycore_JW_step{n}_{f}" for n in steps for f in fields.split()]


S1 = ST([1])
ALLDYN = ST(range(1, 11)) + ["dycore_MW_mpas_compare"]
LONG_R = "u w rho_zz theta_m pressure_p rho theta exner ru rw rtheta_p rho_p".split()
LONG_O = "u w pressure rho theta divergence vorticity ke uReconstructZonal uReconstructMeridional".split()
LONG = ([f"dycore_MW_restart_{f}" for f in LONG_R] + [f"dycore_MW_output30_{f}" for f in LONG_O] +
        [f"dycore_MW_output60_{f}" for f in LONG_O])
J1 = JST([1])
JALLDYN = JST(range(1, 11)) + ["dycore_JW_mpas_compare"]
JLONG = [f"dycore_JW_restart_{f}" for f in LONG_R] + [f"dycore_JW_output24h_{f}" for f in LONG_O]
MUTATIONS += [
    # atm_rk_integration_setup, moist coefficients, physics_get_tend, atm_compute_vert_imp_coefs
    (DY, "    f.u2(k, iEdge) = s.u(k, iEdge);", "    f.u2(k, iEdge) = 0.999 * s.u(k, iEdge);", S1),
    (DY, "// :3165-3171\n    f.rw_save(k, iCell) = d.rw(k, iCell);",
     "// :3165-3171\n    f.rw_save(k, iCell) = 0.0;", S1),
    (DY, "      f.cqu(k, iEdge) = 1.0 / (1.0 + qtotal);", "      f.cqu(k, iEdge) = 1.0 / (1.01 + qtotal);", S1),
    (DY, "      f.cqw(k, iCell) = 1.0 / (1.0 + qtotal);", "      f.cqw(k, iCell) = 1.0 / (1.01 + qtotal);", S1),
    (DY, "      f.tend_rtheta_physics(k, i) = f.tend_rtheta_physics(k, i) + tend_th;",
     "      f.tend_rtheta_physics(k, i) = f.tend_rtheta_physics(k, i) + tend_th + 1.0e-9;", S1),
    (DY, "      alpha_tri(k, iCell) = 1. / (1.0 + (dts * dts) *", "      alpha_tri(k, iCell) = 1. / (1.0 + (dts * 2.0) *", S1),
    (DY, "      gamma_tri(k, iCell) = (dts * dts) * c_tri[k] * alpha_tri(k, iCell);",
     "      gamma_tri(k, iCell) = (dts * dts) * c_tri[k] * alpha_tri(k - 1, iCell);", S1),
    # (etp and ewp are 0.5 * (1 + epssm) on every level of MW: a mutant of their level index is exact there)
    (DY, "etp(k - 1) * rdzw(k - 1) * zz(k - 1, iCell))", "etp(k - 1) * rdzw(k - 1) * zz(k, iCell))", S1),
    (DY, "cofwt(k, iCell) * coftz(k + 1, iCell) * rdzw(k);", "cofwt(k, iCell) * coftz(k, iCell) * rdzw(k);", S1),
    (DY, "cofwr(k, iCell) * cofrz(k - 1) - cofwt(k - 1, iCell) * coftz(k - 1, iCell) * rdzw(k - 1);",
     "cofwr(k, iCell) * cofrz(k - 1) - cofwt(k, iCell) * coftz(k - 1, iCell) * rdzw(k - 1);", S1),
    (DY, "* rb(k, iCell) / (1. + qtotal) * p(k, iCell) /", "* rb(k, iCell) / (1.1 + qtotal) * p(k, iCell) /", S1),
    (DY, "      coftz(k, iCell) = (fzm(k) * t(k, iCell) + fzp(k) * t(k - 1, iCell));",
     "      coftz(k, iCell) = (fzm(k) * t(k, iCell) + fzp(k) * t(k, iCell));", S1),
    (DY, "cofwr(k, iCell) = .5 * gravity *", "cofwr(k, iCell) = .25 * gravity *", S1),
    # atm_compute_dyn_tend
    (DY, "hd = hd + edge_sign * ru(k, iEdge);",
     "hd = hd + edge_sign * u(k, iEdge);", S1),
    (DY, "tend_rho(k, iCell) = -h_divergence(k, iCell) - rdzw(k) * (rw(k + 1, iCell) - rw(k, iCell)) +",
     "tend_rho(k, iCell) = -h_divergence(k, iCell) - rdzw(k) * (rw(k + 1, iCell) + rw(k, iCell)) +", S1),
    (DY, "rr_save(k, iCell) * (1. + f.qtot(k, iCell))", "rr_save(k, iCell) * (1.5 + f.qtot(k, iCell))", S1),
    (DY, "0.5 * m.zxu(k, iEdge) * (dpdz(k, cell1) + dpdz(k, cell2))));",
     "0.25 * m.zxu(k, iEdge) * (dpdz(k, cell1) + dpdz(k, cell2))));", S1),
    (DY, "        return 0.5 * (rw(kk, cell1) + rw(kk, cell2)) * (fzm(kk) * u(kk, iEdge) + fzp(kk) * u(kk - 1, iEdge));", "        return (kk == 2 ? 0.25 : 0.5) * (rw(kk, cell1) + rw(kk, cell2)) * (fzm(kk) * u(kk, iEdge) + fzp(kk) * u(kk - 1, iEdge));", S1),
    (DY, "const real tu = -(rdzw(k) * (wduz(k + 1) - wduz(k)));",
     "const real tu = -(rdzw(k) * (wduz(k + 1) + wduz(k)));", S1),
    (DY, "const real workpv = 0.5 * (pv_edge(k, iEdge) + pv_edge(k, eoe));",
     "const real workpv = 0.5 * (pv_edge(k, iEdge) + pv_edge(k, iEdge));", S1),
    (DY, "(q - (ke(k, cell2) - ke(k, cell1)) * m.invDcEdge(iEdge))", "(q - (ke(k, cell2) + ke(k, cell1)) * m.invDcEdge(iEdge))", S1),
    (DY, "tend_u(k, iEdge) = tend_u(k, iEdge) + tend_u_euler(k, iEdge) + f.tend_ru_physics(k, iEdge);",
     "tend_u(k, iEdge) = tend_u(k, iEdge) + f.tend_ru_physics(k, iEdge);", S1),
    (DY, "const real scalar_weight = m.adv_coefs(j, iEdge) + sign1(ru_edge_w) * m.adv_coefs_3rd(j, iEdge);",
     "const real scalar_weight = m.adv_coefs(j, iEdge) - sign1(ru_edge_w) * m.adv_coefs_3rd(j, iEdge);", S1),
    (DY, "tend_w(k, iCell) = tend_w(k, iCell) * m.invAreaCell(iCell) - rdzu(k) * (wdwz(k + 1) - wdwz(k));",
     "tend_w(k, iCell) = tend_w(k, iCell) * m.invAreaCell(iCell) + rdzu(k) * (wdwz(k + 1) - wdwz(k));", S1),
    (DY, "tend_w_euler(k, iCell) - f.cqw(k, iCell) * (rdzu(k) * (pp(k, iCell) - pp(k - 1, iCell)) -",
     "tend_w_euler(k, iCell) - f.cqw(k, iCell) * (rdzu(k) * (pp(k, iCell) - pp(k, iCell)) -", S1),
    (DY, "tend_w(k, iCell) = tend_w(k, iCell) + tend_w_euler(k, iCell);  // :6797-6803",
     "tend_w(k, iCell) = tend_w(k, iCell);  // :6797-6803", S1),
    (DY, "const real scalar_weight = m.adv_coefs(j, iEdge) + sign1(ru(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
     "const real scalar_weight = m.adv_coefs(j, iEdge) - sign1(ru(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);", S1),
    (DY, "(ru_save(k, iEdge) - ru(k, iEdge)) * 0.5 *", "(ru_save(k, iEdge) - ru(k, iEdge)) * 0.25 *", S1),
    (DY, "rw(kk, iCell),\n                  coef_3rd_order);", "rw(kk, iCell),\n                  2.0 * coef_3rd_order);", S1),
    (DY, "if (kk == nVertLevels) return rw_save(kk, iCell) * (fzm(kk) * theta_m(kk, iCell) + fzp(kk) * theta_m(kk - 1, iCell));",
     "if (kk == nVertLevels) return rw(kk, iCell) * (fzm(kk) * theta_m(kk, iCell) + fzp(kk) * theta_m(kk - 1, iCell));", S1),
    (DY, "tend_theta(k, iCell) = tend_theta(k, iCell) + tend_theta_euler(k, iCell) + f.tend_rtheta_physics(k, iCell);",
     "tend_theta(k, iCell) = tend_theta(k, iCell) + f.tend_rtheta_physics(k, iCell);", S1),
    # dissipation
    (DS, "      const real kdiffu = 0.5 * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2));",
     "      const real kdiffu = 0.25 * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2));", S1),
    (DS, "                                      (u(k, iEdge) - u(k - 1, iEdge)) / (z0 - zm)) /",
     "                                      (u(k, iEdge) - u(k - 1, iEdge)) / (z0 - zp)) /", ST([2])),
    (DS, "        w_turb_flux = w_turb_flux * m.meshScalingDel2(iEdge) * 0.25 *",
     "        w_turb_flux = w_turb_flux * m.meshScalingDel2(iEdge) * 0.5 *", S1),
    (DS, "                                                               (w(k, iCell) - w(k - 1, iCell)) * m.rdzw(k - 1)) *",
     "                                                               (w(k, iCell) - w(k - 1, iCell)) * m.rdzw(k)) *", S1),
    (DS, "            theta_turb_flux * 0.5 * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2)) * pr_scale;  // DM:1295",
     "            theta_turb_flux * 0.25 * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2)) * pr_scale;  // DM:1295", S1),
    (DS, "                                          (theta_m(k, iCell) - theta_m(k - 1, iCell)) / (z0 - zm)) /",
     "                                          (theta_m(k, iCell) - theta_m(k - 1, iCell)) / (z0 - zp)) /", S1),
    # atm_set_smlstep_pert_variables: the sign is that of u_tend(k), not of the flux (TI:3629)
    (DY, "wt = wt - (m.zb_cell(k, i, iCell) + sign1(u_tend(k, iEdge)) * m.zb3_cell(k, i, iCell)) * flux;",
     "wt = wt - (m.zb_cell(k, i, iCell) + sign1(flux) * m.zb3_cell(k, i, iCell)) * flux;", S1),
    (DY, "w_tend(k, iCell) = (m.fzm(k) * m.zz(k, iCell) + m.fzp(k) * m.zz(k - 1, iCell)) * wt;",
     "w_tend(k, iCell) = (m.fzm(k) * m.zz(k, iCell) + m.fzp(k) * m.zz(k, iCell)) * wt;", S1),
    # atm_advance_acoustic_step, atm_divergence_damping_3d
    (DY, "pgrad = cqu(k, iEdge) * 0.5 * c2 *", "pgrad = cqu(k, iEdge) * 0.25 * c2 *", S1),
    (DY, "pgrad = pgrad + 0.5 * m.zxu(k, iEdge) * gravity", "pgrad = pgrad + 0.25 * m.zxu(k, iEdge) * gravity", S1),
    (DY, "rtheta_pp_old(k, iCell) = rtheta_pp(k, iCell);",
     "rtheta_pp_old(k, iCell) = 0.0;", S1),
    (DY, "rs(k, iCell) = rho_pp(k, iCell) + dts * tend_rho(k, iCell) + rsk -", "rs(k, iCell) = rho_pp(k, iCell) + rsk -",
     ALLDYN + LONG),
    (DY, "tsk = tsk - flux * 0.5 * (theta_m(k, cell2) + theta_m(k, cell1));",
     "tsk = tsk - flux * 0.5 * (theta_m(k, cell2) + theta_m(k, cell2));", S1),
    (DY, "cofwt(k - 1, iCell) * (etp(k - 1) * ts(k - 1, iCell)", "cofwt(k, iCell) * (etp(k - 1) * ts(k - 1, iCell)", S1),
    (DY, "      rw_p(k, iCell) = rw_p(k, iCell) - gamma_tri(k, iCell) * rw_p(k + 1, iCell);",
     "      rw_p(k, iCell) = rw_p(k, iCell) + gamma_tri(k, iCell) * rw_p(k + 1, iCell);", S1),
    (DY, "                           (1.0 + dts * dss(k, iCell)) -", "                           (1.0 + 2.0 * dts * dss(k, iCell)) -", S1),
    (DY, "rho_pp(k, iCell) = rs(k, iCell) - dts * cofrz(k) * (ewp(k + 1) * rw_p(k + 1, iCell) - ewp(k) * rw_p(k, iCell));",
     "rho_pp(k, iCell) = rs(k, iCell) - dts * cofrz(k) * (ewm(k + 1) * rw_p(k + 1, iCell) - ewm(k) * rw_p(k, iCell));", S1),
    (DY, "  const real coef_divdamp = 2.0 * cfg.config_smdiv * cfg.config_len_disp * rdts;",
     "  const real coef_divdamp = 4.0 * cfg.config_smdiv * cfg.config_len_disp * rdts;", S1),
    # atm_recover_large_step_variables
    (DY, "      rho_zz(k, iCell) = rho_p(k, iCell) + rho_base(k, iCell);", "      rho_zz(k, iCell) = rho_p(k, iCell) + 1.000001 * rho_base(k, iCell);", S1),
    (DY, "      w(k, iCell) = rw(k, iCell) / (fzm(k) * zz(k, iCell) + fzp(k) * zz(k - 1, iCell));",
     "      w(k, iCell) = rw(k, iCell) / (fzm(k) * zz(k, iCell) + fzp(k) * zz(k, iCell));", S1),
    (DY, "exner(k, iCell) = vector ? libm::mvec_pow(x, rcv) : libm::pow(x, rcv);",
     "exner(k, iCell) = vector ? libm::mvec_pow(x, 1.0001 * rcv) : libm::pow(x, rcv);",
     ["dycore_MW_step1_pressure_p"] + ST([2])),
    # the rk_step 3 loop's level pairs call libmvec's pow: scalar pow on every level differs from step 1's pressure_p
    (DY, "exner(k, iCell) = vector ? libm::mvec_pow(x, rcv) : libm::pow(x, rcv);",
     "exner(k, iCell) = libm::pow(x, rcv);", ["dycore_MW_step1_pressure_p"] + ST(range(2, 11))),
    (DY, "(exner(k, iCell) * rtheta_p(k, iCell) + rtheta_base(k, iCell) * (exner(k, iCell) - exner_base(k, iCell)));",
     "(exner(k, iCell) * rtheta_p(k, iCell) + rtheta_base(k, iCell) * (exner(k, iCell) - exner(k, iCell)));",
     ["dycore_MW_step1_pressure_p"] + ST([2])),
    (DY, "u(k, iEdge) = 2. * ru(k, iEdge) / (rho_zz(k, cell1) + rho_zz(k, cell2));",
     "u(k, iEdge) = 2. * ru(k, iEdge) / (rho_zz(k, cell1) + rho_zz(k, cell1));", S1),
    (DY, "k == 1 ? (cf1 * ru(1, iEdge) + cf2 * ru(2, iEdge) + cf3 * ru(3, iEdge))",
     "k == 1 ? (cf1 * ru(1, iEdge) + cf2 * ru(2, iEdge))", S1),
    (DY, "w(1, iCell) = wk / (cf1 * rho_zz(1, iCell) + cf2 * rho_zz(2, iCell) + cf3 * rho_zz(3, iCell));",
     "w(1, iCell) = wk / (cf1 * rho_zz(1, iCell) + cf2 * rho_zz(2, iCell));", S1),
    (DY, "f.rtheta_pp(k, iCell);\n      theta_m(k, iCell) = (rtheta_p(k, iCell) + rtheta_base(k, iCell)) / rho_zz(k, iCell);\n",
     "f.rtheta_pp(k, iCell);\n      theta_m(k, iCell) = (rtheta_p(k, iCell) + rtheta_base(k, iCell)) / rho_zz(k, iCell) * 1.000001;\n", S1),
    # atm_srk3: step constants, solve diagnostics per rk_step, the scalar clamp
    (DY, "  rk_sub_timestep[1] = dt_dynamics / static_cast<real>(number_of_sub_steps);",
     "  rk_sub_timestep[1] = dt_dynamics / static_cast<real>(number_of_sub_steps + 1);", S1),
    (DY, "  number_sub_steps[3] = number_of_sub_steps;", "  number_sub_steps[3] = number_of_sub_steps - 1;", S1),
    # the clamp of TI:2799-2800 acts on no reference (MW's qv and SC's mono-limited scalars are >= +0 there): the
    # call deleted is exact on every step file; unit_dycore tests the routine itself
    (DY, "    if (scalars_2[i] < 0.0) scalars_2[i] = 0.0;", "    ;", ["unit_dycore"]),
    (DY, "    if (scalars_2[i] < 0.0) scalars_2[i] = 0.0;", "    if (scalars_2[i] <= 0.0) scalars_2[i] = 0.0;",
     ["unit_dycore"]),
    (DY, "  parallel_for_n(scalars.size(), [=] CPPMPAS_LAMBDA(std::size_t i) {",
     "  parallel_for_n(scalars.size() - 3, [=] CPPMPAS_LAMBDA(std::size_t i) {", ["unit_dycore"]),
    (DY, "    if (!moist) continue;", "", ["unit_dycore"]),
    # output diagnostics, Time, xtime, the step files
    (DY, "      s.rho(k, iCell) = s.rho_zz(k, iCell) * m.zz(k, iCell);", "      s.rho(k, iCell) = s.rho_zz(k, iCell);",
     ST(range(11), "rho") + JST(range(11), "rho")),
    (DY, "      s.theta(k, iCell) = s.theta_m(k, iCell) / (1. + rvord * s.scalars(index_qv, k, iCell));",
     "      s.theta(k, iCell) = s.theta_m(k, iCell) / (1.5 + rvord * s.scalars(index_qv, k, iCell));", ST(range(11), "theta") + JST(range(11), "theta")),
    (DY, "  f.Time2 = s.Time(1) + dt;", "  f.Time2 = s.Time(1) + dt + 1.0;", ST(range(1, 11), "Time") + ["dycore_MW_restart_Time"] +
     JST(range(1, 11), "Time") + ["dycore_JW_restart_Time"]),
    # Time read from the input stream (review F3); the copy into time level 2 at allocation (mpas_atm_core.F:213-218)
    # has no mutant: atm_timestep overwrites Time2 before anything reads it
    (R, '"theta_base", "surface_pressure", "Time"};', '"theta_base", "surface_pressure"};', ["dycore_run_MW", "unit_dycore"]),
    (DY, "  std::swap(s.Time(1), f.Time2);", "", ST(range(1, 11), "Time") + JST(range(1, 11), "Time") + ["unit_dycore"]),
    (X, "      atm_timestep(dcfg, in.mesh, in.state, in.diag, f, dcfg.config_dt, add_seconds(start, n * dt_s));",
     "      atm_timestep(dcfg, in.mesh, in.state, in.diag, f, dcfg.config_dt, add_seconds(start, (n + 1) * dt_s));",
     ST([1], "xtime u w") + ["dycore_restart_MW_output60_xtime"]),
    (X, "    write_step(0);", "", ST([0], "xtime Time u w rho_zz theta_m rho theta pressure_p qv") +
     JST([0], "xtime Time u w rho_zz theta_m rho theta pressure_p qv")),
    (X, "    for (const auto& sn : in.state.scalar_names) fields.push_back(sn);", "",
     ST(range(11), "qv") + JST(range(11), "qv")),
    ("src/io/mpas_writer.cpp", '          f.put_att_text(n, k, time_units);', "          f.put_att_text(n, k, v);",
     ST(range(11), "Time") + JST(range(11), "Time")),
    # the init pow loop for nVertLevels <= 2: no reference has such a mesh, so its fields need
    # --unverified; the scalar loop itself (atm_init.cpp) has no mutant for the same reason
    (A, "    if ((nVertLevels % 2 != 0 || nVertLevels <= 2) &&", "    if ((nVertLevels % 2 != 0) &&", ["unit_init_guards"]),
    # mutants left out earlier as exact on MW that JW kills: the level index of etp / ewp (JW's top at
    # 45 km crosses the epssm transition, so etp / ewp vary with k), sign(1, ru) against a constant +1 (JW's flow
    # reverses)
    (DY, "      a_tri(k, iCell) = a_tri(k, iCell) * etp(k - 1) * ewp(k - 1);",
     "      a_tri(k, iCell) = a_tri(k, iCell) * etp(k) * ewp(k - 1);", J1),
    (DY, "      c_tri[k] = c_tri[k] * etp(k) * ewp(k + 1);", "      c_tri[k] = c_tri[k] * etp(k) * ewp(k);", J1),
    (DY, "m.adv_coefs(j, iEdge) + sign1(ru(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
     "m.adv_coefs(j, iEdge) + 1.0 * m.adv_coefs_3rd(j, iEdge);", J1),
    (DY, "m.adv_coefs(j, iEdge) + sign1(ru_edge_w) * m.adv_coefs_3rd(j, iEdge);",
     "m.adv_coefs(j, iEdge) + 1.0 * m.adv_coefs_3rd(j, iEdge);", J1),
    # Exact on MW and JW for the reasons given, so not in the list (the first three were run on JW, the rk_timestep,
    # ruAvg, rthdynten and rho_zz_old_split ones on MW):
    #  * the reference_u lanes all sincos ("vec = false") or the reference_u term deleted: the term is +-0 on both
    #    (fEdge = 0 on MW, u_init = v_init = 0 on JW); all 71 JW tests pass with either mutant;
    #  * the smagorinsky_2d bound (0.01*len**2)*invDt at 1/100 of its value: it never binds on JW;
    #  * rk_timestep[1] / rk_timestep[2]: atm_recover_large_step_variables reads dt only at rk_step 3 (TI:4437) and
    #    the other readers (advance_scalars, LBCs) are not on the ported path (the earlier reason, rt_diabatic_tend = 0,
    #    was wrong);
    #  * ruAvg / wwAvg (their invNs averaging and the _split copies): read only by advance_scalars and split
    #    transport, not ported here; rthdynten: read only by convection schemes; rho_zz_old_split: copied into
    #    time level 1 at substep_finish, which nothing reads before the level swap and the next setup overwrite it;
    #  * qtot sums and the rb*qtot terms: qv = 0 on MW and JW (SC exercises them);
    #  * the copy of Time into time level 2 at allocation: atm_timestep overwrites it before it is read.
    # JW: smagorinsky_2d (DM:119-204) and its call (TI:6346-6352)
    (DS, "        dudx[k] = dudx[k] + c2 * u(k, e) - cs * v(k, e);", "        dudx[k] = dudx[k] + c2 * u(k, e) + cs * v(k, e);",
     JALLDYN + JLONG),
    (DS, "        dudy[k] = dudy[k] + cs * u(k, e) - s2 * v(k, e);", "        dudy[k] = dudy[k] + cs * u(k, e) - cs * v(k, e);", J1),
    (DS, "        dvdx[k] = dvdx[k] + cs * u(k, e) + c2 * v(k, e);", "        dvdx[k] = dvdx[k] + cs * u(k, e) + c2 * u(k, e);", J1),
    (DS, "        dvdy[k] = dvdy[k] + s2 * u(k, e) + cs * v(k, e);", "        dvdy[k] = dvdy[k] + s2 * u(k, e) - cs * v(k, e);", J1),
    (DS, "      const real d_12 = dudy[k] + dvdx[k];", "      const real d_12 = dudy[k] - dvdx[k];", J1),
    (DS, "      const real d_22 = 2 * dvdy[k];", "      const real d_22 = 2 * dudy[k];", J1),
    (DS, "kfac * std::sqrt(0.25 * ((d_11 - d_22) * (d_11 - d_22)) + d_12 * d_12);",
     "kfac * std::sqrt(0.5 * ((d_11 - d_22) * (d_11 - d_22)) + d_12 * d_12);", J1),
    (DS, "  const real kfac = cl * cl;", "  const real kfac = cl;", J1),
    (DS, "      const real c2 = m.deformation_coef_c2(iEdge, iCell), s2 = m.deformation_coef_s2(iEdge, iCell);",
     "      const real c2 = m.deformation_coef_s2(iEdge, iCell), s2 = m.deformation_coef_s2(iEdge, iCell);", J1),
    (DS, "      dudx[k] = 0.0;\n", "\n", J1),
    (DS, "  h_mom_eddy_visc4 = config_visc4_2dsmag * (config_len_disp * config_len_disp * config_len_disp);",
     "  h_mom_eddy_visc4 = config_visc4_2dsmag * (config_len_disp * config_len_disp);", J1),
    (DS, "  h_theta_eddy_visc4 = h_mom_eddy_visc4;", "  h_theta_eddy_visc4 = 0.0;", JST([1], "theta_m rho_zz theta")),
    (DY, "      smagorinsky_2d(m, f.eddy_visc_horz, f.u2, d.v, cfg.config_smagorinsky_coef,",
     "      smagorinsky_2d(m, f.eddy_visc_horz, f.u2, f.u2, cfg.config_smagorinsky_coef,", J1),
    # JW: the 4th-order filters (DM:728-811, 1073-1100, 1306-1332)
    (DS, "        const real edge_sign = m.invAreaTriangle(iVertex) * m.dcEdge(iEdge) * m.edgesOnVertex_sign(i, iVertex);",
     "        const real edge_sign = m.invAreaTriangle(iVertex) * m.dvEdge(iEdge) * m.edgesOnVertex_sign(i, iVertex);", J1),
    (DS, "      for (int k = 1; k <= nVertLevels; ++k) delsq_vorticity(k, iVertex) = 0.0;", "", JST([2])),
    (DS, "      for (int k = 1; k <= nVertLevels; ++k) delsq_divergence(k, iCell) = 0.0;", "", JST([2])),
    (DS, "        const real edge_sign = r * m.dvEdge(iEdge) * m.edgesOnCell_sign(i, iCell);",
     "        const real edge_sign = r * m.dcEdge(iEdge) * m.edgesOnCell_sign(i, iCell);", J1),
    (DS, "      const real r_dc = u_mix_scale * a.config_del4u_div_factor * m.invDcEdge(iEdge);",
     "      const real r_dc = u_mix_scale * m.invDcEdge(iEdge);", J1),
    (DS, "      const real r_dv = u_mix_scale * std::min(m.invDvEdge(iEdge), 4 * m.invDcEdge(iEdge));",
     "      const real r_dv = u_mix_scale * std::min(m.invDvEdge(iEdge), 1 * m.invDcEdge(iEdge));", J1),
    (DS, "        tend_u_euler(k, iEdge) = tend_u_euler(k, iEdge) - u_diffusion;  // DM:804",
     "        tend_u_euler(k, iEdge) = tend_u_euler(k, iEdge) + u_diffusion;  // DM:804", J1),
    (DS, "          tend_w_euler(k, iCell) = tend_w_euler(k, iCell) - edge_sign * (delsq_w(k, cell2) - delsq_w(k, cell1));",
     "          tend_w_euler(k, iCell) = tend_w_euler(k, iCell) + edge_sign * (delsq_w(k, cell2) - delsq_w(k, cell1));",
     JST([1], "w")),
    (DS, "      const real r_areaCell = a.h_mom_eddy_visc4 * m.invAreaCell(iCell);",
     "      const real r_areaCell = a.h_mom_eddy_visc4 * m.invAreaCell(iCell) * 0.5;", JST([1], "w")),
    (DS, "              tend_theta_euler(k, iCell) - edge_sign * (delsq_theta(k, cell2) - delsq_theta(k, cell1));",
     "              tend_theta_euler(k, iCell) - edge_sign * (delsq_theta(k, cell2) - delsq_theta(k, cell2));",
     JST([1], "theta_m theta")),
    (DS, "      const real r_areaCell = a.h_theta_eddy_visc4 * a.prandtl_inv * m.invAreaCell(iCell);",
     "      const real r_areaCell = a.h_theta_eddy_visc4 * a.prandtl_inv * m.invAreaCell(iCell) * 0.5;",
     JST([1], "theta_m theta")),
    (DY, "  da.config_del4u_div_factor = cfg.config_del4u_div_factor;", "  da.config_del4u_div_factor = 1.0;", J1),
    # step 0 by value with the file names intact (review F12): every real field written as 1.0 (w is 0 at t = 0),
    # character fields padded with 'x'
    ("src/io/mpas_writer.cpp", "    std::vector<double> local(ref.r->data(), ref.r->data() + ref.r->size());",
     "    std::vector<double> local(ref.r->size(), 1.0);",
     ST([0], "Time u w rho_zz theta_m rho theta pressure_p") + JST([0], "Time u w rho_zz theta_m rho theta pressure_p")),
    ("src/io/mpas_writer.cpp", "    v.resize(kStrLen, ' ');", "    v.resize(kStrLen, 'x');",
     ["dycore_MW_step0_xtime", "dycore_JW_step0_xtime"]),
    # the step files' global attributes (review F14): tests/dycore_compare.py checks them file by file
    ("src/io/mpas_writer.cpp", '    f.put_att_text("", "version", "8.4.2");', '    f.put_att_text("", "version", "8.4.1");',
     ["dycore_MW_mpas_compare", "dycore_JW_mpas_compare"]),
    ("src/io/mpas_writer.cpp", '    f.put_att_double("", "sphere_radius", m.sphere_radius);',
     '    f.put_att_double("", "sphere_radius", m.sphere_radius * (1 + 1e-15));', ["dycore_MW_mpas_compare", "dycore_JW_mpas_compare"]),
    # output diagnostics (review F10): pressure (mpas_atm_core.F:961); computing them only on output steps has no
    # mutant (theta, rho and pressure are read by no routine of the step)
    (DY, "      d.pressure(k, iCell) = d.pressure_base(k, iCell) + d.pressure_p(k, iCell);",
     "      d.pressure(k, iCell) = d.pressure_p(k, iCell);", ["dycore_MW_output30_pressure", "dycore_MW_output60_pressure", "dycore_JW_output24h_pressure"]),
    # time stamps (review F8, F18); the blank padding of xtime itself has no file-level mutant: the writer pads
    # character fields with blanks too (mpas_writer.cpp write_values), unit_dycore compares the string
    (DY, "    form = want == '0' ? (ts[i] >= '0' && ts[i] <= '9') : ts[i] == want;",
     "    form = want == '0' ? true : ts[i] == want;", ["unit_dycore"]),
    (DY, "  if (seconds > 9999LL * 366 * 86400) throw", "  if (false) throw", ["unit_dycore"]),
    (DY, '  if (Y > 9999) throw Error("add_seconds:', '  if (false) throw Error("add_seconds:', ["unit_dycore"]),
    (DY, '  if (xtime_new.size() > 64) throw', '  if (false) throw', ["unit_dycore"]),
    (DY, "  f.xtime2.resize(64, ' ');", "", ["unit_dycore"]),
    # the content of xtime with its file name unchanged (review F12): the files' xtime values must differ
    (DY, "  f.xtime2.resize(64, ' ');", "  f.xtime2.resize(64, 'x');",
     ST(range(1, 11), "xtime") + JST(range(1, 11), "xtime") + ["dycore_MW_restart_xtime", "dycore_MW_output30_xtime",
      "dycore_MW_output60_xtime", "dycore_JW_restart_xtime", "dycore_JW_output24h_xtime", "unit_dycore"]),
    ("src/io/mpas_writer.cpp", '    if (t.empty()) throw Error("write Time: initial_time was not read");',
     '    if (false) throw Error("write Time: initial_time was not read");', ["unit_dycore"]),
    # refusals and array checks of the dycore review (F4, F5, F6, F17); unit_dycore kills each
    (DY, "  if (!(c.config_mpas_cam_coef == 0.0)) no(", "  if (c.config_mpas_cam_coef > 0.0) no(", ["unit_dycore"]),
    (DY, "  if (!(c.config_h_mom_eddy_visc4 == 0.0)) no(", "  if (c.config_h_mom_eddy_visc4 > 0.0) no(", ["unit_dycore"]),
    (DY, "  if (!(c.config_h_theta_eddy_visc4 == 0.0)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (!(c.config_apvm_upwinding > 0.0)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "    if (!std::isfinite(x)) no(", "    if (std::isnan(x)) no(", ["unit_dycore"]),
    (DY, "  if (!off(c.config_lsm_scheme)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (!off(c.config_sfclayer_scheme)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (!off(c.config_gwdo_scheme)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (c.config_oml1d) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, '  if (c.config_calendar_type != "gregorian") no(', "  if (false) no(", ["unit_dycore"]),
    (DY, " || !off(c.config_radt_cld_scheme))", ")", ["unit_dycore"]),
    (DY, "      if (m.meshDensity(iCell) != 1.0) no(", "      if (false) no(", ["unit_dycore"]),
    (DY, "  c.config_h_ScaleWithMesh = init_cfg.config_h_ScaleWithMesh;", "  c.config_h_ScaleWithMesh = true;", ["unit_dycore"]),
    (DY, "  if (s.u_init.rank() != 1 || s.u_init.extent(0) < m.nVertLevels ||", "  if (false &&", ["unit_dycore"]),
    (DY, "    if (m.bdyMaskCell(iCell) != 0 || m.specZoneMaskCell(iCell) != 0.0) bad(",
     "    if (m.bdyMaskCell(iCell) != 0) bad(", ["unit_dycore"]),
    (DY, "    if (m.bdyMaskEdge(iEdge) != 0 || m.specZoneMaskEdge(iEdge) != 0.0) bad(",
     "    if (m.specZoneMaskEdge(iEdge) != 0.0) bad(", ["unit_dycore"]),
    (DY, "  for (const auto* a : {&f.ru_save, &f.cqu, &f.ru_p,", "  for (const auto* a : {&f.ru_save, &f.ru_p,", ["unit_dycore"]),
    (DY, "has(m.zgrid, {nL + 1, nCs}, false)", "has(m.zgrid, {nL, nCs}, false)", ["unit_dycore"]),
    (DY, "    if (m.nAdvCellsForEdge(iEdge) < 0 || m.nAdvCellsForEdge(iEdge) > m.advCellsForEdge.extent(0) ||",
     "    if (m.nAdvCellsForEdge(iEdge) < 0 ||", ["unit_dycore"]),
    (DY, "    if (m.nEdgesOnCell(iCell) < 0 || m.nEdgesOnCell(iCell) > mE) bad(", "    if (false) bad(", ["unit_dycore"]),
    (DY, "  if (nL < 4) bad(", "  if (false) bad(", ["unit_dycore"]),
    (DY, " || f.moist_end > nsf ||", " ||", ["unit_dycore"]),
    (DY, "  check_arrays(m, &s, &d, f);\n  const int nVertLevels = m.nVertLevels, num_scalars",
     "  const int nVertLevels = m.nVertLevels, num_scalars", ["unit_dycore"]),
    (DY, "void atm_compute_moist_coefficients(const Mesh& m, DycoreFields& f) {\n  check_arrays(m, nullptr, nullptr, f);",
     "void atm_compute_moist_coefficients(const Mesh& m, DycoreFields& f) {", ["unit_dycore"]),
    (DY, "void physics_get_tend(const Mesh& m, const State& s, DycoreFields& f) {\n  check_arrays(m, &s, nullptr, f);",
     "void physics_get_tend(const Mesh& m, const State& s, DycoreFields& f) {", ["unit_dycore"]),
    (DY, "DycoreFields& f, real dts) {\n  check_arrays(m, &s, &d, f);", "DycoreFields& f, real dts) {", ["unit_dycore"]),
    (DY, "  check_dycore_supported(cfg, m, s);\n  check_arrays(m, &s, &d, f);\n  if (rk_step < 1",
     "  check_dycore_supported(cfg, m, s);\n  if (rk_step < 1", ["unit_dycore"]),
    (DY, "void atm_set_smlstep_pert_variables(const Mesh& m, DycoreFields& f) {\n  check_arrays(m, nullptr, nullptr, f);",
     "void atm_set_smlstep_pert_variables(const Mesh& m, DycoreFields& f) {", ["unit_dycore"]),
    (DY, "  check_arrays(m, &s, &d, f);\n  if (dynamics_split < 1 ||", "  if (dynamics_split < 1 ||", ["unit_dycore"]),
    (DY, '  if (rk_step < 1 || rk_step > 3) throw Error("atm_compute_dyn_tend:', '  if (false) throw Error("atm_compute_dyn_tend:',
     ["unit_dycore"]),
    (DY, "  if (rk_step < 1 || rk_step > 3 || ns < 1) throw", "  if (rk_step < 1 || rk_step > 3) throw", ["unit_dycore"]),
    (DY, '  if (small_step < 1) throw', '  if (false) throw', ["unit_dycore"]),
    (DY, "  if (dynamics_split < 1 || dynamics_substep < 1 || dynamics_substep > dynamics_split)\n", "  if (false)\n", ["unit_dycore"]),
    (DY, "      m.nVertices > kMax || m.nVertLevels > kMax)\n", "      false)\n", ["unit_dycore"]),
    (DY, "  if (s.scalars.rank() != 3 || s.scalars.extent(0) < 1 ||", "  if (false &&", ["unit_dycore"]),
    # not mutated: the check_arrays calls of atm_advance_acoustic_step, atm_divergence_damping_3d,
    # atm_recover_large_step_variables and atm_compute_output_diagnostics' check (deleting one makes the unit test
    # write out of bounds, ru_p / theta); atm_srk3's own check_arrays (each routine it calls checks the same arrays
    # first: deleting it changes nothing)
    # the configuration checks, the CLI
    (DY, '  if (c.config_horiz_mixing != "2d_fixed" && c.config_horiz_mixing != "2d_smagorinsky")',
     '  if (c.config_horiz_mixing != "2d_fixed")', ["dycore_run_JW", "dycore_run_long_JW", "unit_dycore"]),
    (DY, '  if (c.config_horiz_mixing != "2d_fixed" && c.config_horiz_mixing != "2d_smagorinsky")',
     '  if (c.config_horiz_mixing != "2d_smagorinsky")',
     ["dycore_run_MW", "dycore_run_long_MW", "dycore_restart0_run_MW", "dycore_restart_run_long_MW", "unit_dycore"]),
    (DY, '  if (c.config_horiz_mixing != "2d_fixed" && c.config_horiz_mixing != "2d_smagorinsky")',
     '  if (c.config_horiz_mixing.rfind("2d_", 0) != 0)', ["unit_dycore"]),
    (DY, "  if (c.config_scalar_advection) check_advance_scalars_supported(c, m);",
     "  if (false) check_advance_scalars_supported(c, m);", ["unit_dycore"]),
    (DY, "      if (m.fEdge(iEdge) != 0.0) no(", "      if (false) no(", ["unit_dycore"]),
    (DY, "  if (!uv_init_zero)\n", "  if (true)\n", ["dycore_run_JW", "dycore_run_long_JW", "unit_dycore"]),
    (DY, "    if (s.u_init(k) != 0.0 || s.v_init(k) != 0.0) uv_init_zero = false;",
     "    if (s.u_init(k) != 0.0) uv_init_zero = false;", ["unit_dycore"]),
    (DY, "  for (int k = 1; k <= m.nVertLevels; ++k)\n    if (s.u_init(k)", "  for (int k = 1; k < m.nVertLevels; ++k)\n    if (s.u_init(k)",
     ["unit_dycore"]),
    (DY, "  if (m.nVertLevels < 4) no(", "  if (false) no(", ["err_dycore_odd_levels", "unit_dycore"]),
    (DY, "  if (c.config_time_integration_order != 2)", "  if (c.config_time_integration_order > 3)", ["unit_dycore"]),
    (DY, "  if (!(c.config_v_mom_eddy_visc2 >= 0.0)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (!(c.config_v_mom_eddy_visc2 >= 0.0)) no(", "  if (!(c.config_v_mom_eddy_visc2 > 0.0)) no(",
     ["dycore_run_JW", "dycore_run_long_JW", "unit_dycore"]),
    # (the NaN-blind form "< 0.0" is exact now: a NaN viscosity is refused earlier as a real that is not finite)
    (DY, "  if (!(c.config_v_theta_eddy_visc2 >= 0.0)) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, '  c.config_smagorinsky_coef = r("config_smagorinsky_coef");', '  c.config_smagorinsky_coef = r("config_visc4_2dsmag");',
     J1 + ["unit_dycore"]),
    (DY, '  c.config_visc4_2dsmag = r("config_visc4_2dsmag");', '  c.config_visc4_2dsmag = r("config_smagorinsky_coef");',
     J1 + ["unit_dycore"]),
    (DY, "  if (!off(c.config_microp_scheme) && !kessler) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (!(c.config_dt > 0.0) || c.config_dt != std::floor(c.config_dt) || c.config_dt > 86400.0)",
     "  if (!(c.config_dt > 0.0) || c.config_dt > 86400.0)", ["unit_dycore"]),
    (DY, "  c.config_len_disp = init_cfg.config_len_disp;", '  c.config_len_disp = r("config_len_disp");', ["unit_dycore"]),
    (DY, "  auto leap = [](int y) { return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0; };",
     "  auto leap = [](int y) { return y % 4 == 0; };", ["unit_dycore"]),
    (DY, "    if (++D > mdays(Y, M)) {", "    if (++D >= mdays(Y, M)) {", ["unit_dycore"]),
    (X, "  if (used != v.size() || n < 0 || n > 1000000) throw Error(opt +", "  if (n < 0 || n > 1000000) throw Error(opt +",
     ["err_dycore_steps"]),
    (DY, "  mpas_reconstruct_2d(m, f.u2, d.uReconstructX,", "  if (false) mpas_reconstruct_2d(m, f.u2, d.uReconstructX,",
     ["dycore_MW_output30_uReconstructZonal", "dycore_MW_output30_uReconstructMeridional", "dycore_MW_output60_uReconstructZonal"]),
    (X, "      if (n > a.steps) throw Error(\"--write-at \"", "      if (false) throw Error(\"--write-at \"", ["err_dycore_write_at"]),
    (X, "    for (const auto& w : a.write_fields) (void)field_ref(in, w);", "", ["err_dycore_write_fields"]),
    (X, "    if (a.pos.size() != 2 || (a.steps < 0 && a.streams.empty()) || a.namelist.empty() || !a.fields.empty())",
     "    if (a.pos.size() != 2 || a.namelist.empty() || !a.fields.empty())", ["err_dycore_no_steps"]),
    # the restart run (src/io/mpas_restart.cpp, the restart branch of atm_mpas_init_block, the CLI)
    (A, "  if (!cfg.config_do_restart || (cfg.config_do_restart && cfg.config_do_DAcycling)) atm_init_coupled_diagnostics(m, s, d);",
     "  atm_init_coupled_diagnostics(m, s, d);",
     RST0("rho_zz pressure_p exner ru rw rtheta_p rho_p") +
     [f"dycore_restart_MW_output60_{f}" for f in "u w rho theta divergence vorticity ke uReconstructZonal uReconstructMeridional".split()]),
    (A, "  if (restart) {", "  if (false) {", RST0("theta_m rho_zz ru rw rtheta_p rho_p exner pressure_p rtheta_base exner_base pressure_base")),
    (A, "      if (r.a->extents() != r.ext)", "      if (false)", ["unit_init_guards"]),
    (RS, "  if (rtrim(xtime) != start_stamp)", "  if (false)", ["err_restart_time", "restart_refusals_MW"]),
    (RS, '  if (!NcFile::open_read(path).has_var("Time")) throw', '  if (false) throw', ["restart_refusals_MW"]),
    # the restart's Time is State::Time(1) as read (the copy into f.Time2 is overwritten before it is read: no mutant)
    (RS, '  read_field_ref(f, in, "Time");', '  read_field_ref(f, in, "Time"); in.state.Time(1) = 0.0;', RST0("Time")),
    # (deleting the restart_dycore_fields call is exact since Time lives in State::Time: ru_p and rw_p are overwritten
    # at small step 1, rt_diabatic_tend is 0 on MW and rthdynten has no reader on the ported path)
    (RS, '  return rv && (rv->var_struct == "sfc_input" || rv->var_struct == "diag_physics");',
     '  return rv && rv->var_struct == "sfc_input";', ["dycore_restart0_run_MW"]),
    (RS, '    throw Error(path + ": MPAS reads variable " + n + " from the restart stream; CPPMPAS has no port for it");',
     "    continue;", ["restart_refusals_MW"]),
    (RS, '    if (!f.has_var(n)) throw Error(path + ": variable " + n + " of the restart stream is missing");',
     '    if (false) throw Error(path + ": variable " + n + " of the restart stream is missing");', ["restart_refusals_MW"]),
    (RS, '"pressure_base", "ru", "rw"', '"pressure_base", "rw"', ["dycore_restart0_run_MW"]),
    (X, "    if (!cfg.config_do_restart) check_stream_time(", "    if (false) check_stream_time(", ["restart_refusals_MW"]),
    (X, '    if (cfg.config_do_restart)\n      throw Error("config_do_restart = true: init',
     '    if (false)\n      throw Error("config_do_restart = true: init', ["namelist_MW"]),
    (X, "    if (cfg.config_do_restart) {\n      // the physics suite (physics_namelist_check", "    if (false) {\n      // the physics suite (physics_namelist_check",
     ["dycore_restart0_run_MW"]),
    (A, "  s.xtime = stamp;                                    // :261-262",
     '  s.xtime = stamp + "x";                              // :261-262', ["dycore_restart0_MW_xtime", "dycore_MW_step0_xtime"]),
    (R, "        in.state.scalars(k, lev, i) = buf[static_cast<std::size_t>(g - 1) * m.nVertLevels + (lev - 1)];",
     "        in.state.scalars(k, lev, i) = buf[static_cast<std::size_t>(g - 1) * m.nVertLevels + (lev - 1)] + 1.0e-12;",
     ["dycore_restart0_MW_qv", "dycore_MW_step0_qv"]),
    ("src/core/namelist_table.inc", r'"config_do_restart", "logical", "false", "false\ntrue")',
     r'"config_do_restart", "logical", "false", "false")', ["dycore_restart0_run_MW", "namelist_MW"]),
    # the CPU build refuses the inputs the GPU's work arrays cannot hold (core/backend.hpp,
    # operators/vector_operations.cpp, atm_advance_scalars.cpp): 256 levels refused
    ("src/core/backend.cpp", "  if (nVertLevels + 2 > kMaxColumn)", "  if (nVertLevels + 1 > kMaxColumn)",
     ["unit_backend"]),
    ("src/core/backend.hpp", "    if (n_ > N) {\n      big_.assign", "    if (n_ > N) {\n      n_ = N;\n      big_.assign",
     ["unit_backend"]),
    (V, "  if (N > kMaxRbfPoints + 2) return kernel_fail(", "  if (false) return kernel_fail(", ["unit_backend"]),
    (V, "  if (pointCount > kMaxRbfPoints)  // both builds", "  if (false)  // both builds", ["unit_backend"]),
    ("src/core_atmosphere/atm_advance_scalars.cpp", "  if (num_scalars > kMaxScalars)  // both builds",
     "  if (false)  // both builds", ["unit_backend"]),
]

# ---------------------------------------------------------------------------------------------------------------
# the supercell: scalar transport (atm_advance_scalars.cpp), perturbation mixing (atm_dissipation_perturbation.cpp),
# Kessler microphysics (atm_microphysics.cpp, src/physics/mp_kessler.hpp) and their wiring, against the SC step files
AS, DP = "src/core_atmosphere/atm_advance_scalars.cpp", "src/core_atmosphere/atm_dissipation_perturbation.cpp"
MP, KS = "src/core_atmosphere/atm_microphysics.cpp", "src/physics/mp_kessler.hpp"
SCF = "u w rho_zz theta_m rho theta pressure_p qv qc qr"


def SCT(steps, fields=SCF):
    """dycore_SC_step<n>_<field> tests (tests/CMakeLists.txt)"""
    return [f"dycore_SC_step{n}_{f}" for n in steps for f in fields.split()]


# qc and qr are 0 in every cell of the SC reference's first 30 s (no cloud yet): the transport and Kessler mutants
# are required to break qv (and theta_m / pressure_p where named); qc and qr have their own mutants below
SCQ = lambda steps: SCT(steps, "qv")
# the Kessler kernel's condensation, rain and sedimentation act only once cloud forms: their mutants are exact on the
# ten steps (every column subsaturated: product = max(prod, -qc) = 0, qrprod = ern = 0) and must break the 30-min
# state (label long)
# the limiter acts where the high-order update would leave the local bounds, which the smooth qv of the first 30 s
# does not reach: these mutants must break the 30-min qv (label long)
SCLIM = ["dycore_SC_restart_qv", "dycore_SC_output30_qv"]
SCLONG = [f"dycore_SC_restart_{f}" for f in "theta_m qv qc qr".split()] + \
    [f"dycore_SC_output30_{f}" for f in "qc qr".split()]
MUTATIONS += [
    # atm_advance_scalars_work (rk_steps 1, 2)
    (AS, "sw2[j] = m.adv_coefs(j, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
     "sw2[j] = m.adv_coefs(j, iEdge) + m.adv_coefs_3rd(j, iEdge);", SCQ([1])),
    (AS, "sw2[10] * scalar_new(iScalar, k, ica[10]);", "sw2[10] * scalar_new(iScalar, k, ica[9]);", SCQ([1])),
    (AS, "          STC(iScalar, k) = STC(iScalar, k) - m.edgesOnCell_sign(i, iCell)",
     "          STC(iScalar, k) = STC(iScalar, k) + m.edgesOnCell_sign(i, iCell)", SCQ([1])),
    (AS, "      WDTN(iScalar, 2) = wwAvg(2, iCell) * (fnm(2) * scalar_new(iScalar, 2, iCell) + fnp(2) * scalar_new(iScalar, 2 - 1, iCell));",
     "      WDTN(iScalar, 2) = wwAvg(2, iCell) * (fnm(2) * scalar_new(iScalar, 2, iCell) + fnp(2) * scalar_new(iScalar, 2, iCell));",
     SCQ([1])),
    (AS, "                                 coef_3rd_order);\n    for (int k = 1; k <= nVertLevels; ++k)  // :4920-4928",
     "                                 1.0);\n    for (int k = 1; k <= nVertLevels; ++k)  // :4920-4928", SCQ([1])),
    (AS, "    weight_time_new = 1.;                     // :4750",
     "    weight_time_new = 0.5;                    // :4750", SCQ([1])),
    (AS, "      atm_advance_scalars_work<kSuiteScalars>(cfg, m, s, f, rk_timestep[rk_step], horiz_flux_array, rk_step,",
     "      atm_advance_scalars_work<kSuiteScalars>(cfg, m, s, f, rk_timestep[3], horiz_flux_array, rk_step,", SCQ([1])),
    # atm_advance_scalars_mono_work (rk_step 3)
    (AS, "const bool pos = uhAvg(k, iEdge) > 0;", "const bool pos = !(uhAvg(k, iEdge) > 0);", SCQ([1])),
    (AS, "      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n        mx = vmax(mx, scalar_old(k, m.cellsOnCell(i, iCell)));", "      for (int i = 1; i <= m.nEdgesOnCell(iCell) - (m.nEdgesOnCell(iCell) == 6 ? 1 : 0); ++i) {\n        mx = vmax(mx, scalar_old(k, m.cellsOnCell(i, iCell)));", SCLIM),
    (AS, "return dt * (fmax0(wwAvg(kk, iCell)) * scalar_old(kk - 1, iCell) +",
     "return dt * (fmin0(wwAvg(kk, iCell)) * scalar_old(kk - 1, iCell) +", SCQ([1])),
    (AS, "scale_arr(k, SCALE_IN, iCell) = -(rdnw(k) * (fmin0(wdtn(k + 1, iCell)) - fmax0(wdtn(k, iCell))));",
     "scale_arr(k, SCALE_IN, iCell) = -(rdnw(k) * (fmin0(wdtn(k, iCell)) - fmax0(wdtn(k, iCell))));", SCQ([1])),
    # min(1, .) of SCALE_IN deleted is exact (shown on the 30-min state): every use of SCALE_IN is a min with a
    # SCALE_OUT that is <= 1 (TI:5680-5681, 5703-5704), and symmetrically for SCALE_OUT
    (AS, "real scale_factor = (s_max(k, iCell) * rho_lim(k, iCell) - scalar_new(k, iCell)) /",
     "real scale_factor = (s_max(k, iCell) * rho_zz_old(k, iCell) - scalar_new(k, iCell)) /", SCLIM),
    (AS, "flux = fmax0(flux) * vmin(scale_arr(k, SCALE_OUT, cell1), scale_arr(k, SCALE_IN, cell2)) +",
     "flux = fmax0(flux) * vmin(scale_arr(k, SCALE_OUT, cell1), scale_arr(k, SCALE_OUT, cell2)) +", SCQ([1, 2])),
    (AS, "flux = fmax0(flux) * vmin(scale_arr(k - 1, SCALE_OUT, iCell), scale_arr(k, SCALE_IN, iCell)) +",
     "flux = fmax0(flux) * vmin(scale_arr(k, SCALE_OUT, iCell), scale_arr(k, SCALE_IN, iCell)) +", SCQ([1, 2])),
    (AS, "flux_arr(k, iEdge) = dt * flux_arr(k, iEdge) - flux_upwind;",
     "flux_arr(k, iEdge) = dt * flux_arr(k, iEdge) + flux_upwind;", SCQ([1])),
    (AS, "scalars_new(iScalar, k, iCell) = fmax0(scalar_new(k, iCell));",
     "scalars_new(iScalar, k, iCell) = scalar_new(k, iCell);", SCLIM),
    (AS, "scalar_new(k, iCell) = (sn + (-(rdnw(k) * (wdtn(k + 1, iCell) - wdtn(k, iCell))))) / rho_lim(k, iCell);",
     "scalar_new(k, iCell) = (sn + (-(rdnw(k) * (wdtn(k + 1, iCell) - wdtn(k, iCell))))) / rho_zz_old(k, iCell);",
     SCQ([1])),
    # the call (TI:2504-2507) and the transport's checks
    (DY, "        advance_scalars(cfg, m, s, f, rk_step, rk_timestep);\n      }\n      // :2543-2551", "        (void)rk_timestep;\n      }\n      // :2543-2551", SCQ([1])),
    # the pentagon branches (TI:4801-4821, 5450-5463; RG's x1.10242 mesh has 12 pentagons)
    (AS, "const real scalar_weight = m.adv_coefs(j, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
     "const real scalar_weight = m.adv_coefs(j, iEdge) - sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
     ["dycore_RG_step1_qv"]),
    (AS, "uhAvg(k, iEdge) * (m.adv_coefs(i, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(i, iEdge));",
     "uhAvg(k, iEdge) * (m.adv_coefs(i, iEdge) + m.adv_coefs_3rd(i, iEdge));", ["dycore_RG_step1_qv"]),
    (AS, "  if (!cfg.config_monotonic) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (s.scalar_names.size() > 1 && !c.config_scalar_advection) no(", "  if (false) no(", ["unit_dycore"]),
    (DY, "  if (s.scalar_names != want)\n", "  if (false)\n", ["unit_dycore"]),
    # vertical mixing of the perturbation (DM:850-882, 1442-1466)
    (DP, "      u_mix[k] = u(k, iEdge) - u_init(k) * cosa + v_init(k) * sina;",
     "      u_mix[k] = u(k, iEdge) - u_init(k) * sina + v_init(k) * cosa;", SCT([1], "u")),
    (DP, "              (((theta_m(k + 1, iCell) - t_init(k + 1, iCell)) - (theta_m(k, iCell) - t_init(k, iCell))) / (zp - z0) -",
     "              (((theta_m(k + 1, iCell) - t_init(k, iCell)) - (theta_m(k, iCell) - t_init(k, iCell))) / (zp - z0) -",
     SCT([1], "theta_m")),
    (DS, "      u_vertical_mixing_perturbation(m, a, u, rho_edge, tend_u_euler);\n      return;",
     "      return;", SCT([10], "u") + ["dycore_SC_restart_u"]),
    (DS, "      theta_vertical_mixing_perturbation(m, a, theta_m, rho_zz, tend_theta_euler);\n      return;",
     "      return;", SCT([1], "theta_m")),
    # Kessler microphysics and its interface
    (DY, "    driver_microphysics(m, s, f.theta_m2, f.rho_zz2, f.scalars2, d, f.rt_diabatic_tend, f.mp);", "",
     SCT([1], "theta_m")),
    (MP, "      rt_diabatic_tend(k, i) = (theta_m(k, i) - rt_diabatic_tend(k, i)) / dt_dyn;",
     "      rt_diabatic_tend(k, i) = 0.0;", SCT([2], "theta_m")),
    (MP, "      exner(k, i) = libm::pow(zz(k, i) * (R_d / P0) * (rtheta_p(k, i) + rtheta_b(k, i)), rcv);",
     "      exner(k, i) = libm::mvec_pow(zz(k, i) * (R_d / P0) * (rtheta_p(k, i) + rtheta_b(k, i)), rcv);",
     SCT([2], "theta_m")),
    (MP, "      P(th_p, i, k) = theta_m(k, i) / (1.0 + R_v / R_d * fmax0(P(qv_p, i, k)));",
     "      P(th_p, i, k) = theta_m(k, i) / (1.0 + R_v / R_d * 0.5 * fmax0(P(qv_p, i, k)));", SCT([1], "theta_m")),
    (MP, "      theta_m(k, i) = P(th_p, i, k) * (1.0 + rvord * P(qv_p, i, k));",
     "      theta_m(k, i) = P(th_p, i, k) * (1.0 + rvord * 0.5 * P(qv_p, i, k));", SCT([1], "theta_m")),
    (MP, "      rtheta_p(k, i) = rho_zz(k, i) * theta_m(k, i) - rtheta_b(k, i);",
     "      rtheta_p(k, i) = rho_zz(k, i) * theta_m(k, i);", SCT([2], "theta_m")),
    (MP, "      pressure_p(k, i) = zz(k, i) * R_d * (exner(k, i) * rtheta_p(k, i) + (exner(k, i) - exner_b(k, i)) * rtheta_b(k, i));",
     "      pressure_p(k, i) = zz(k, i) * R_d * (exner(k, i) * rtheta_p(k, i) + (exner(k, i) - exner_b(k, i)) * rtheta_p(k, i));",
     SCT([1], "pressure_p")),
    (MP, "      scalars(index_qc, k, i) = P(qc_p, i, k);", "      scalars(index_qc, k, i) = P(qc_p, i, k) + 1.0e-12;",
     SCT(range(1, 11), "qc")),
    (MP, "      scalars(index_qr, k, i) = P(qr_p, i, k);", "      scalars(index_qr, k, i) = P(qr_p, i, k) + 1.0e-12;",
     SCT(range(1, 11), "qr")),
    (MP, "  mp.dt_microp = mp.dt_dyn;     // MGR:708", "  mp.dt_microp = 2.0 * mp.dt_dyn;  // MGR:708", SCLONG),
    (KS, "CPPMPAS_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }",
     "CPPMPAS_HD inline bool lane(int i, int n) { return false && n > 1 && !((n & 1) && i == n - 1); }", SCLONG),
    (KS, "CPPMPAS_HD inline double rpow(double a, double b) { return ::cppmpas::libm::pow(a, b); }",
     "CPPMPAS_HD inline double rpow(double a, double b) { return ::cppmpas::libm::mvec_pow(a, b); }", SCLONG),
    (MP, "  if (mp.mp_top_level != nVertLevels)", "  if (false)", ["unit_microphysics"]),
    (MP, "    if (layer_height <= config_microphysics_top) mp.mp_top_level = k;", "", ["unit_microphysics"]),
    (KS, "      if (es_cap) es = min(es, real(0.99) * pressure);", "", ["unit_microphysics"]),
    # dropped as equivalent on SC: "kk.es_cap = true" -> false (es <= 0.99*pressure in every SC column, so the cap
    # never acts; unit_microphysics shows the cap itself); the source update of TI:5208 deleted (scalar_tend is 0,
    # it only turns a -0.0 of time level 1 into +0.0, and no -0.0 reaches it); fmax0(qv) -> qv in th_p (qv >= +0);
    # sincos -> sin / cos of angleEdge in u_mix (the SC angleEdge values pi/6, pi/2, 5pi/6 give the same bits); the
    # v_init term of u_mix deleted (SC's v_init is 0); R_v / R_d -> rvord in th_p (the same constant, 461.6/287);
    # theta_m from scalars(index_qv) instead of qv_p (equal: the scalar was set from qv_p one line above); the
    # first four were run and survive every SC step test, the last three survived the step-1 tests they had.
]


# SC is planar without terrain (zb = zb3 = 0), has zz = 1, a uniform hexagonal mesh (one dcEdge, one areaTriangle),
# config_h_ScaleWithMesh = false and a horizontally uniform initial state for these terms: the mutants below are exact
# on SC (shown by mutation_check runs), so their SC tests are not required to fail; the other cases kill them.
EQUIVALENT_ON_SC = {
    ('src/core_atmosphere/atm_solve_diagnostics.cpp', "divergence(k, iCell) = div / m.areaCell(iCell);"):
        ['initdump_SC_divergence'],
    ('src/core_atmosphere/atm_solve_diagnostics.cpp', '(ke_edge(k, e3) + ke_edge(k, e2) + ke_edge(k, e1)) * r;'):
        ['initdump_SC_ke'],
    ('src/core_atmosphere/atm_solve_diagnostics.cpp', '(1. - ke_fact) * m.kiteAreasOnVertex(j, iVertex) * (ke_vertex(k, iVertex) * r);'):
        ['initdump_SC_ke'],
    ('src/core_atmosphere/atm_solve_diagnostics.cpp', "pvc = pvc + m.kiteAreasOnVertex(j, iVertex) * (pv_vertex(k, iVertex) * r);"):
        ['initdump_SC_gradPVn', 'initdump_SC_pv_cell'],
    ('src/core_atmosphere/atm_solve_diagnostics.cpp', '      const real s = m.edgesOnCell_sign(i, iCell) * m.dcEdge(iEdge);'):
        ['initdump_SC_divergence'],
    ('src/core_atmosphere/atm_solve_diagnostics.cpp', "real pvc = 0.0;\n    const real r = m.invAreaCell(iCell);\n    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n      const int iVertex = m.verticesOnCell(1, iCell);"):
        ['initdump_SC_gradPVn'],
    ('src/core_atmosphere/atm_init.cpp', 'm.invDcEdge(iEdge) = 1.0 / std::sqrt(m.dcEdge(iEdge)) / std::sqrt(m.dcEdge(iEdge));'):
        ['initdump_SC_invDcEdge'],
    ('src/core_atmosphere/atm_init.cpp', 'm.invAreaTriangle(iVertex) = 1.0 / std::sqrt(m.areaTriangle(iVertex)) / std::sqrt(m.areaTriangle(iVertex));'):
        ['initdump_SC_invAreaTriangle'],
    ('src/core_atmosphere/atm_init.cpp', '          m.zb3_cell(k, i, iCell) = m.zb(k, side, e);'):
        ['initdump_SC_zb3_cell'],
    ('src/core_atmosphere/atm_init.cpp', '        d.rw(k, iCell) = d.rw(k, iCell) - '):
        ['initdump_SC_rw'],
    ('src/core_atmosphere/atm_init.cpp', '          m.zb_cell(k, i, iCell) = m.zb(k, 1, e);'):
        ['initdump_SC_zb_cell'],
    ('src/core_atmosphere/atm_init.cpp', '          m.zb3_cell(k, i, iCell) = m.zb3(k, 1, e);'):
        ['initdump_SC_zb3_cell'],
    ('src/core_atmosphere/atm_init.cpp', 'm.meshScalingDel2(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 4.0, 0.25);'):
        ['initdump_SC_meshScalingDel2'],
    ('src/core_atmosphere/atm_init.cpp', 'm.meshScalingDel4(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 4.0, 0.75);'):
        ['initdump_SC_meshScalingDel4'],
    ('src/core_atmosphere/atm_init.cpp', 'm.meshScalingRegionalEdge(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 4.0, 0.25);'):
        ['initdump_SC_meshScalingRegionalEdge'],
    ('src/core_atmosphere/atm_init.cpp', '      m.meshScalingRegionalCell(iCell) = 1.0 / libm::mvec_pow(0.5 * m.meshDensity(iCell), 0.25);'):
        ['initdump_SC_meshScalingRegionalCell'],
    ('src/core_atmosphere/atm_init.cpp', '      rho_zz(k, iCell) = s.rho(k, iCell) * (1.0 / zz(k, iCell));'):
        ['initdump_SC_rho_p', 'initdump_SC_rho_zz', 'initdump_SC_ru'],
    ('src/core_atmosphere/atm_init.cpp', '(m.zb_cell(k, i, iCell) + m.zb3_cell(k, i, iCell))'):
        ['initdump_SC_rw'],
    ('src/core_atmosphere/atm_init.cpp', 'd.rho_p(k, iCell) = s.rho(k, iCell) - s.rho_base(k, iCell);'):
        ['initdump_SC_rho_p'],
}
MUTATIONS += [
    # --- physics column checks, appended after the supercell's mutants (merge of the physics branches: the
    # supercell keeps its indices 493-534, main 535-538; WSM6 539-541, YSU / surface layer 542-551, radiation 552-564, Noah 565-573,
    # New Tiedtke 574-579, GWDO 580-582)
    # WSM6 column check (tests/wsm6_column): the libmvec lanes of MPAS's -O3 build (scalar log / exp everywhere,
    # CPPWRF's kernel as WRF calls it), the max(0, qv) of th_p (PI:665; cells of regime 4 have qv < 0), the
    # background radius above mp_top_level (PI:1010; case 9:41:2:33)
    ("src/physics/module_mp_wsm6.cpp", "    params(nz, delt, th, q, qc, qr, qi, qs, qg, den, pii, p, delz, rain, rainncv, snow, snowncv, graupel, graupelncv,\n           sr, i - its, ite - its + 1);",
     "    params(nz, delt, th, q, qc, qr, qi, qs, qg, den, pii, p, delz, rain, rainncv, snow, snowncv, graupel, graupelncv,\n           sr, i - its, 1);", ["wsm6_column"]),
    ("src/physics/mpas_atmphys_microphysics.cpp", "P(th_p, i, k) = m.theta_m(k, i) / (1. + R_v / R_d * fmax0(P(qv_p, i, k)));",
     "P(th_p, i, k) = m.theta_m(k, i) / (1. + R_v / R_d * P(qv_p, i, k));", ["wsm6_column"]),
    ("src/physics/mpas_atmphys_microphysics.cpp", "        m.re_snow(k, i) = re_qs_bg;", "        m.re_snow(k, i) = re_qi_bg;", ["wsm6_column"]),
    # surface layer / YSU column check (tests/pbl_column): loop 30's thcon lanes (sf_sfclayrev.F90:258) off, WRF's
    # scalar table loop instead of MPAS's -O3 one (sf_sfclayrev_init), WRF 4.8.0's ent_eff (bl_ysu.F90:855; cloud-topped
    # columns with config_ysu_pblmix), MPAS_to_physics' top pressure without libmvec lanes (PI:504), qv_p without
    # max(0, qv) (PI:330; regime 5 has qv < 0 and -0.0), kzq from kzm (PB:604 takes kzh), the sea-ice regime kept
    # from xice >= 0.6 (SL:731; xice in [0.3, 1]), the sea-ice skin temperature floor (SL:524), the cell2 north term
    # of tend_toEdges (TD:547-549), the moist theta coupling (TD:492)
    ("src/physics/mpas_atmphys_sfclayer.cpp", "  k.thcon_lanes = true;", "  k.thcon_lanes = false;", ["pbl_column"]),
    ("src/physics/mpas_atmphys_sfclayer.cpp", "    sfclayrev::init_sfclayrev_tables_o3(tables);", "    sfclayrev::init_sfclayrev_tables(tables);", ["pbl_column"]),
    ("src/physics/mpas_atmphys_pbl.cpp", "    k.ent_eff_mpas = true;", "    k.ent_eff_mpas = false;", ["pbl_column"]),
    ("src/physics/mpas_atmphys_interface.cpp", "      if (lane(i - its, n))", "      if (false)", ["pbl_column"]),
    ("src/physics/mpas_atmphys_interface.cpp", "      v.qv_p(i, k) = fmax0(q(m.index_qv, k, i));", "      v.qv_p(i, k) = q(m.index_qv, k, i);", ["pbl_column"]),
    ("src/physics/mpas_atmphys_pbl.cpp", "      m.kzq(k, i) = kzh_p(i, k);  // PB:604: kzh_p, as MPAS\n    }\n  });\n  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // PB:616-626",
     "      m.kzq(k, i) = kzm_p(i, k);  // PB:604: kzh_p, as MPAS\n    }\n  });\n  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // PB:616-626", ["pbl_column"]),
    ("src/physics/mpas_atmphys_sfclayer.cpp", "        if (x >= 0.5) m.regime(i)", "        if (x >= 0.6) m.regime(i)", ["pbl_column"]),
    ("src/physics/mpas_atmphys_sfclayer.cpp", "        sea.tsk[I(i)] = sfclayrev::c_max(sst_p[I(i)], real(271.4));", "        sea.tsk[I(i)] = sst_p[I(i)];", ["pbl_column"]),
    ("src/physics/mpas_atmphys_todynamics.cpp", "+ Uy_tend(k, cell2) * 0.5 * (n(1, iEdge) * m.north(1, cell2)", "+ Uy_tend(k, cell2) * 0.5 * (n(1, iEdge) * m.east(1, cell2)", ["pbl_column"]),
    ("src/physics/mpas_atmphys_todynamics.cpp", "      tend_th(k, i) = coeff * tend_th(k, i) + R_v / R_d", "      tend_th(k, i) = tend_th(k, i) + R_v / R_d", ["pbl_column"]),
    # --- radiation (tests/radiation_column): cloudiness, RRTMG wrappers and drivers, ozone climatology
    # LW buffer layer count (LW 11822)
    (RAD, 'std::max(static_cast<int>(nint(pw1d_top / deltap)), 1)',
     'std::max(static_cast<int>(nint(pw1d_top / deltap)), 2)', ["radiation_column"]),
    # table temperature profile matched at level kte (LW 11993)
    (RAD, 'v.tz[K(k)] = w.varint[K(k)] + (v.tz[K(kte)] - w.varint[K(kte)]);',
     'v.tz[K(k)] = w.varint[K(k)] + (v.tz[K(kte + 1)] - w.varint[K(kte + 1)]);', ["radiation_column"]),
    # vinterp_ozn interpolation weights (VI:126-127)
    (RADH, '        V(k, (O(kupper) * dpl + O(kupper + 1) * dpu) / (dpl + dpu));\n        found = true;',
     '        V(k, (O(kupper) * dpu + O(kupper + 1) * dpl) / (dpl + dpu));\n        found = true;', ["radiation_column"]),
    # LW inirad ozone on every layer with config_o3climatology = false (LW 12024-12026)
    (RAD, 'for (int k = kts; k <= nlayers; ++k) v.wkl[2][K(k)] = v.o3mmr[K(k)] * amdo;',
     'for (int k = kts; k <= nlayers - 1; ++k) v.wkl[2][K(k)] = v.o3mmr[K(k)] * amdo;', ["radiation_column"]),
    # relcalc snow ramp (LW 12493)
    (RAD, '    r = r + (rliqocean - r) * std::min(1.0, std::max(0.0, snowh * 10.));',
     '    r = r + (rliqocean - r) * std::min(1.0, std::max(0.0, snowh * 1.));', ["radiation_column"]),
    # LW McICA permuteseed 150 (LW 12183)
    (RAD, 'mcica_subcol(icld, 150, 140,',
     'mcica_subcol(icld, 151, 140,', ["radiation_column"]),
    # zenith angle: the reference's sincos of xxlat (SW 10205). SURVIVES: on the check's latitudes sincos and sin / cos
    # round the same (s_sincos.c differs from __sin only in some ulps of 0.855 <= |x| < 2.43); kept as a known survivor
    (RAD, '  libm::sincos(xxlat, &sinlat, &coslat);',
     '  sinlat = libm::sin(xxlat); coslat = libm::cos(xxlat);', ["radiation_column"]),
    # SW flux adjustment scon / rrsw_scon (inatm_sw)
    (RAD, '  const rb rrsw_scon = rb(1.36822e+03);',
     '  const rb rrsw_scon = rb(1.3682e+03);', ["radiation_column"]),
    # radconst eccentricity factor (RS:1045)
    (RDRV, '  const real eccfac = 1.000110 + 0.034221 * c1 + 0.001280 * s1 +',
     '  const real eccfac = 1.000110 + 0.034221 * c1 + 0.001280 * c1 +', ["radiation_column"]),
    # calc_cldfraction exp argument floor (CL:358)
    (RDRV, '        const real arg = std::max(-6.9, -alpha0 * qcld / denom);',
     '        const real arg = std::max(-6.8, -alpha0 * qcld / denom);', ["radiation_column"]),
    # o3climatology_from_MPAS day offset (OZ:279)
    (RDRV, '  double intjulian_r8 = double(julian + 1.0);  // OZ:279',
     '  double intjulian_r8 = double(julian);  // OZ:279', ["radiation_column"]),
    # init_o3climatology latitude interpolation order (OZ:178-179)
    (RDRV, '            ozmixm(mm, k, iCell) = OZI(j, k, i1, mm) + (OZI(j, k, i2, mm) - OZI(j, k, i1, mm)) * dlatCell / dlat;',
     '            ozmixm(mm, k, iCell) = OZI(j, k, i1, mm) + (OZI(j, k, i2, mm) - OZI(j, k, i1, mm)) * (dlatCell / dlat);', ["radiation_column"]),
    # o3vmr diagnostic pressures in hPa (RL:489)
    (RDRV, '        p2dv(i, k) = pres_hyd_p(i, k) / 100.;',
     '        p2dv(i, k) = pres_hyd_p(i, k) / 10.;', ["radiation_column"]),
    # Noah column check (tests/noah_column): log10 of TDFCND, the soil table read (SOILPARM.TBL SATDK / SATDW),
    # lsminit's supercooled water with MPAS's gravity (WRF's lsminit uses 9.81), the convective rain of
    # lsm_from_MPAS (:460-468), correct_tsk_over_seaice's xice < 0.1 limit (lsm_shared.F:49), usemonalb =
    # config_sfc_albedo (driver_lsm.F:735, case 'as'), the sfc-diagnostics cqs2 threshold (regime 9), the sea-ice
    # TBOT (seaice_drv.F, shared kernel), SFLX_GLACIAL's LVCOEF (snow ageing on land ice)
    (L, "  return x < 0.0 ? __builtin_nan(\"\") : ::cppwrf::glibc::log10(x);",
     "  return x < 0.0 ? __builtin_nan(\"\") : ::cppwrf::glibc::log(x) / 2.302585092994046;", ["noah_column"]),
    ("src/physics/mpas_atmphys_lsm_noahinit.cpp", "&t.satpsi[lc], &t.satdk[lc], &t.satdw[lc], &t.wltsmc[lc]",
     "&t.satpsi[lc], &t.satdw[lc], &t.satdk[lc], &t.wltsmc[lc]", ["noah_column"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "real fk = libm::pow((hlice / (pc::gravity * (-psisat)))",
     "real fk = libm::pow((hlice / (9.81 * (-psisat)))", ["noah_column"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", '  if (convection)  // :460-468',
     "  if (false)  // :460-468", ["noah_column"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "      if (xice[ii] < 0.1 && tsk_ice[ii] < 263.15) tsk_ice[ii] = 263.15;",
     "      if (false && tsk_ice[ii] < 263.15) tsk_ice[ii] = 263.15;", ["noah_column"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "a.usemonalb = cfg.config_sfc_albedo;", "a.usemonalb = true;",
     ["noah_column"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "    if (p.cqs2(i) < 1.e-5) {", "    if (p.cqs2(i) < 1.e-6) {",
     ["noah_column"]),
    ("src/physics/module_sf_noahdrv_kernels.hpp", "    real tbot = real(271.36);", "    real tbot = real(271.15);",
     ["noah_column"]),
    ("src/physics/module_sf_noahdrv.cpp", "gl.lvcoef = tables.lvcoef_data;", "gl.lvcoef = tables.salp_data;",
     ["noah_column"]),
    # New Tiedtke (cu_ntiedtke) and its MPAS driver, column check (tests/cu_gwdo_column): 574 cuinin's cuadjtqn
    # without the -O3 libmvec exp lanes (CPPWRF / WRF's scalar kernel), 575 dx_p (CV:840) without the
    # _ZGVbN2vv_pow lanes, 576 initflag without config_do_restart (CV:478; restart cases), 577 thften without the
    # shortwave heating (CV:846-847), 578 pratec = rn / dt without stepcu (PO:96; the n_cu = 2 case), 579 the
    # rainc bucket without the i_rainc count (CV:1094; acrain cases)
    ("src/physics/module_cu_ntiedtke.cpp", "    c.cuinin_mvec = lane(i - its, im);", "    c.cuinin_mvec = false;", ["cu_gwdo_column"]),
    ("src/physics/mpas_atmphys_convection.cpp", "    dx_p(i) = m.config_len_disp / (lane(i - its, ite - its + 1) ? libm::mvec_pow", "    dx_p(i) = m.config_len_disp / (false ? libm::mvec_pow", ["cu_gwdo_column"]),
    ("src/physics/mpas_atmphys_convection.cpp", "v.pi_p(i, k);\n    }\n  });\n\n  // CV:476-478\n  int initflag = 1;\n  if (m.config_do_restart || itimestep > 1) initflag = 0;",
     "v.pi_p(i, k);\n    }\n  });\n\n  // CV:476-478\n  int initflag = 1;\n  if (itimestep > 1) initflag = 0;", ["cu_gwdo_column"]),
    ("src/physics/mpas_atmphys_convection.cpp", "          (m.rthdynten(k, i) + m.rthblten(k, i) + m.rthratenlw(k, i) + m.rthratensw(k, i)) * v.pi_p(i, k);", "          (m.rthdynten(k, i) + m.rthblten(k, i) + m.rthratenlw(k, i)) * v.pi_p(i, k);", ["cu_gwdo_column"]),
    ("src/physics/module_cu_ntiedtke.cpp", "    a.pratec(i) = rn / (real(a.stepcu) * a.dt);", "    a.pratec(i) = rn / a.dt;", ["cu_gwdo_column"]),
    ("src/physics/mpas_atmphys_convection.cpp", "      m.i_rainc(i) = m.i_rainc(i) + 1;", "      m.i_rainc(i) = m.i_rainc(i);", ["cu_gwdo_column"]),
    # GWDO (bl_ysu_gwdo) and its MPAS driver, column check (tests/cu_gwdo_column): 580 WRF 4.8.0's cg = 1 (MPAS's
    # MMM-physics a4baf7f bl_gwdo.F90:153 has 0.5), 581 WRF 4.8.0's olmin floor on ol (GW:342 has none; regime 4
    # has ol = 0), 582 rubldiff without the PBL tendency removed (GD:680)
    ("src/physics/bl_gwdo.hpp", "const T xl = T(4.0e4), gmax = T(1.), veleps = T(1.0), frc = T(1.0), ce = T(0.8), cg = T(0.5);", "const T xl = T(4.0e4), gmax = T(1.), veleps = T(1.0), frc = T(1.0), ce = T(0.8), cg = T(1.);", ["cu_gwdo_column"]),
    ("src/physics/bl_gwdo.hpp", "    ol = ol4[(nwd - 1) % 4 + 1];", "    ol = c_max(ol4[(nwd - 1) % 4 + 1], olmin);", ["cu_gwdo_column"]),
    ("src/physics/mpas_atmphys_gwdo.cpp", "      m.rubldiff(k, i) = rublten_p(i, k) - m.rublten(k, i);", "      m.rubldiff(k, i) = rublten_p(i, k);", ["cu_gwdo_column"]),
]

# ---------------------------------------------------------------------------------------------------------------
# the mesoscale_reference suite in the model run against RG (mpas842-dbl-rg-004): the split dynamics-transport, the
# physics manager / init / driver and their coupling (tests dycore_RG_*). Indices 583-599.
DRV, LU = "src/physics/mpas_atmphys_driver.cpp", "src/physics/mpas_atmphys_landuse.cpp"
RG1 = lambda *fs: [f"dycore_RG_step1_{f}" for f in fs]
MUTATIONS += [
    # split dynamics-transport: dt_dynamics (TI:2055), the transport's rk_timestep(1) of order 2 (TI:2679), the
    # weights of the density (TI:4754), rho_zz_int (TI:5270), the ruAvg sum of the substeps (TI:7790), the time level
    # copy between substeps (TI:7752)
    (DY, "    dt_dynamics = dt / static_cast<real>(dynamics_split);", "    dt_dynamics = dt;", RG1("u", "theta_m")),
    (DY, "    if (cfg.config_time_integration_order == 2) rk_timestep[1] = dt / 2.;", "", RG1("qv")),
    (AS, "    if (rk_step == 2) weight_time_new = 1. / 2;", "    if (rk_step == 2) weight_time_new = 1.;", RG1("qv")),
    (AS, "rho_zz_int(k, iCell) = rho_zz_old(k, iCell) + dt * (r - rdnw(k) * (wwAvg(k + 1, iCell) - wwAvg(k, iCell)));",
     "rho_zz_int(k, iCell) = rho_zz_old(k, iCell) + dt * r;", RG1("qv")),
    (DY, "f.ruAvg_split(k, iEdge) = f.ruAvg(k, iEdge) + f.ruAvg_split(k, iEdge);",
     "f.ruAvg_split(k, iEdge) = f.ruAvg(k, iEdge);", RG1("qv")),
    (DY, "      s.theta_m(k, iCell) = f.theta_m2(k, iCell);\n", "\n", RG1("theta_m")),
    # physics_run_init / physics_init / landuse_init_forMPAS / physics_update_surface / physics_timetracker
    (DRV, "  r.xice_threshold = c.config_frac_seaice ? 0.02 : 0.5;", "  r.xice_threshold = c.config_frac_seaice ? 0.5 : 0.02;",
     RG1("theta_m")),
    (DRV, "      dzs(1, iCell) = 0.10;", "      dzs(1, iCell) = 0.11;", RG1("theta_m")),
    (DRV, "      east(1, iCell) = -libm::sin(lon);", "      east(1, iCell) = libm::sin(lon);", RG1("u")),
    # SURVIVES (shown once): the greenness update at step 1 recomputes the init file's own sfc_albbck / vegfra / shdmin
    # / shdmax for the same date (init_atmosphere ran the same monthly_interp_to_date), and the next ring is at 24 h,
    # after the last output of every reference; the update itself is killed by the shdmin mutant below
    (DRV, "  if (r.green_alarm.ringing(now_s)) {", "  if (false && r.green_alarm.ringing(now_s)) {", RG1("theta_m")),
    (DRV, "      o3climatology_from_MPAS(r.rad.curr_julday, q, m.nCellsSolve());",
     "      o3climatology_from_MPAS(r.rad.curr_julday + 1.0, q, m.nCellsSolve());", RG1("theta_m")),
    ("src/physics/mpas_atmphys_driver.hpp", "    while (ring <= now) ring += interval;", "    while (ring < now) ring += interval;",
     ["dycore_RG_step2_theta_m"]),
    (DRV, "      rqvdynten(k, i) = config_monotonic ? (scalars2(qv, k, i) - scalars1_v(qv, k, i)) / dt : 0.;",
     "      rqvdynten(k, i) = 0.;", ["dycore_RG_step2_theta_m"]),
    (LU, "    if (julday < 105 || julday >= 288) isn = 2;", "    if (julday < 105 || julday >= 285) isn = 2;", RG1("theta_m")),
    # SURVIVES (shown once): over water sfc_albbck is read by no scheme after the update (the open-water albedo comes
    # from landuse_init_forMPAS's sfc_albedo at the start), so the 0.08 is exact on RG
    (LU, "      if (landmask(iCell) == 0) sfc_albbck(iCell) = 0.08;", "      if (landmask(iCell) == 0) sfc_albbck(iCell) = 0.07;",
     RG1("theta_m")),
    (LU, "        field_out(n) = (field_in(month2, n) * real(target_date - middle[l]) +",
     "        field_out(n) = (field_in(month1, n) * real(target_date - middle[l]) +", RG1("theta_m")),
    # monthly_min_max's minimum (shdmin, read by Noah) in the step-1 greenness update (DT:228-258)
    (LU, "      field_min(n) = minner;", "      field_min(n) = maxxer;", RG1("theta_m")),
    # the writer keeps the input file's attributes of the physics fields (the reference restart's isltyp)
    (W, "      if (std::find(rd.begin(), rd.end(), n) != rd.end()) {", "      if (false) {", ["dycore_RG_restart_isltyp"]),
    # WSM6 output diagnostics (l_diags): the wsm6_column cases with l_diags (refl10cm*, relhum)
    (RF, "      ilamr[k] = 1. / lamr;", "      ilamr[k] = 1.01 / lamr;", ["wsm6_column"]),
    (RF, "        const double fmelt_s = c_max(0.005, c_min(1.0 - rs[k] / rs[k_0], 0.99));",
     "        const double fmelt_s = c_max(0.05, c_min(1.0 - rs[k] / rs[k_0], 0.99));", ["wsm6_column"]),
    (RF, "        const double fmelt_g = c_max(0.005, c_min(1.0 - rg[k] / rg[k_0], 0.99));",
     "        const double fmelt_g = c_max(0.05, c_min(1.0 - rg[k] / rg[k_0], 0.99));", ["wsm6_column"]),
    (RF, "    dBZ[k] = 10. * (lane ? libm::mvec_log10(ze) : libm::log10(ze));", "    dBZ[k] = 10. * libm::log10(ze);",
     ["wsm6_column"]),
    (RD, "  tmp = (x + 0.5) * ::cppmpas::libm::mvec_log(tmp) - tmp;", "  tmp = (x + 0.5) * ::cppmpas::libm::log(tmp) - tmp;",
     ["wsm6_column"]),
    (RD, "  mra = mra + (1.0 - mra) * fm;", "  mra = mra + (1.0 - mra) * fm * 0.5;", ["wsm6_column"]),
    (MC, "        dBZ1d[k - 1] = -35. > dBZ1d[k - 1] ? -35. : dBZ1d[k - 1];  // max(-35._RKIND, dBZ1d(k))",
     "        dBZ1d[k - 1] = -30. > dBZ1d[k - 1] ? -30. : dBZ1d[k - 1];  // max(-35._RKIND, dBZ1d(k))", ["wsm6_column"]),
    (MC, "        if (zp[k - 1] < 1000.) kp = k;", "        if (zp[k - 1] < 1100.) kp = k;", ["wsm6_column"]),
    (MC, "        if (dBZ1d[k - 1] > mx) mx = dBZ1d[k - 1];", "        if (dBZ1d[k - 1] < mx) mx = dBZ1d[k - 1];",
     ["wsm6_column"]),
    (MC, "      m.refl10cm_1km_max(i) = m.refl10cm_1km(i) > m.refl10cm_1km_max(i) ? m.refl10cm_1km(i) : m.refl10cm_1km_max(i);",
     "      m.refl10cm_1km_max(i) = m.refl10cm_1km(i);", ["wsm6_column"]),
    (MC, "        if (tempc <= 0.) qvs1 = rsif(p1, t1);", "        if (tempc <= -1.) qvs1 = rsif(p1, t1);", ["wsm6_column"]),
    (MC, "                 C8 = -.321582393E-13;", "                 C8 = -.321582393E-12;", ["wsm6_column"]),
    (MC, "                 C8 = .161444444E-12;", "                 C8 = .161444444E-11;", ["wsm6_column"]),
    (MC, "  const real X = xt > -80. ? xt : -80.;\n  real ESI", "  const real X = xt > -60. ? xt : -60.;\n  real ESI",
     ["wsm6_column"]),
    (MC, "        m.relhum(k, i) = m.relhum(k, i) * 100.;", "        m.relhum(k, i) = m.relhum(k, i) * 99.;", ["wsm6_column"]),
]

# isobaric diagnostics (core_atmosphere/diagnostics/mpas_isobaric_diagnostics.cpp, mpas_isobaric_diagnostics.F)
ISO = "src/core_atmosphere/diagnostics/mpas_isobaric_diagnostics.cpp"
I0 = lambda *fs: [f"diag_RG_iso0_{f}" for f in fs]
MUTATIONS += [
    # interp_tofixed_pressure (IS:1027-1110): the weights of the bracketing levels, the below-ground value
    (ISO, "if (kstar > 0) {\n        const real dpu = pres_out(icol, k) - pres_in(icol, ku);",
     "if (kstar > 0) {\n        const real dpu = pres_out(icol, k) - pres_in(icol, ku + 1);", I0("temperature_500hPa")),
    (ISO, "        field_out(icol, k) = field_in(icol, nlev_in);", "        field_out(icol, k) = field_in(icol, nlev_in - 1);",
     I0("temperature_925hPa")),
    # pressure2 (IS:654-688): the middle levels, the lowest level, the libmvec lanes of the three loops
    (ISO, "      const real w2 = (height(k + 1, iCell) - height(k, iCell)) / (height(k + 1, iCell) - height(k - 1, iCell));",
     "      const real w2 = (height(k + 1, iCell) - height(k, iCell)) / (height(k + 1, iCell) - height(k, iCell));",
     I0("height_500hPa")),
    (ISO, "    const real z2 = 0.5 * (height(k + 1, iCell) + height(k + 2, iCell));",
     "    const real z2 = 0.5 * (height(k + 1, iCell) + height(k + 1, iCell));", I0("height_925hPa")),
    (ISO, "  const int nPair = nCells - nCells % 2;", "  const int nPair = 0;", I0("height_500hPa")),
    # pressure at vertices (IS:691-700)
    (ISO, "      pressure_v(k, iVert) = pressure_v(k, iVert) / areaTriangle(iVert);",
     "      pressure_v(k, iVert) = pressure_v(k, iVert) / areaTriangle(1);", I0("vorticity_500hPa")),
    # temperature and dewpoint (IS:702-716), the libmvec lanes of the dewpoint loop
    (ISO, "            (theta_m(k, iCell) / (1. + rvord * scalars(index_qv, k, iCell))) * exner(k, iCell);",
     "            (theta_m(k, iCell) / (1. + rvord * scalars(index_qv, k, iCell)));",
     I0("temperature_500hPa") + ["diag_RG24_iso3h_temperature_500hPa"]),
    (ISO, "        dewpoint(k, iCell) = dewpoint(k, iCell) + 273.15;", "        dewpoint(k, iCell) = dewpoint(k, iCell) + 273.16;",
     I0("dewpoint_500hPa")),
    (ISO, "    const int kPair = nVertLevels - nVertLevels % 2;", "    const int kPair = 0;", I0("dewpoint_850hPa")),
    # the interpolated sources (IS:767-902)
    (ISO, "    mass_level(need.relhum, relhum, \"relhum\");", "    mass_level(need.relhum, temperature, \"relhum\");",
     I0("relhum_500hPa")),
    (ISO, "    mass_level(need.uzonal, d.uReconstructZonal, \"uzonal\");", "    mass_level(need.uzonal, d.uReconstructMeridional, \"uzonal\");",
     I0("uzonal_500hPa")),
    (ISO, "    w_level(s.w, \"w\");", "    w_level(m.zgrid, \"w\");", I0("w_500hPa")),
    # need flags (IS:104-302): a group not computed
    (ISO, "  group(\"umeridional\", need.umeridional);", "  group(\"umeridional\", need.uzonal);", I0("umeridional_500hPa")),
    # compute_slp (IS:1113-1243): virtual temperature, the mm5 correction, t_surf's power, the libmvec lanes
    (ISO, "    const real thi = t(khi, icol) * (1. + 0.608 * scalars(index_qv, khi, icol));",
     "    const real thi = t(khi, icol) * (1. + 0.61 * scalars(index_qv, khi, icol));", I0("mslp")),
    (ISO, "t_msl = tc - 0.005 * (d * d);", "t_msl = tc - 0.005 * d;", I0("mslp")),
    (ISO, "const real t_surf = t_at_pconst * libm::pow(p(1, icol) / p_at_pconst, gamma_rr_grav);",
     "const real t_surf = t_at_pconst * libm::pow(p(1, icol) / p_at_pconst, gamma * rr);", I0("mslp")),
    (ISO, "    const bool lane = icol <= ncol - ncol % 2;", "    const bool lane = false;", I0("mslp")),
    # compute_layer_mean (IS:1262-1351) and the isobaric levels (IS:616-638, 973-1046)
    (ISO, "        layerMean(iCell) = layerMean(iCell) + w * 0.5 * (field_in(iCell, k) + field_in(iCell, k + 1));",
     "        layerMean(iCell) = layerMean(iCell) + w * 0.5 * (field_in(iCell, k) + field_in(iCell, k));",
     I0("meanT_500_300")),
    (ISO, "    t_iso_levels_a(2) = 35000.0;", "    t_iso_levels_a(2) = 36000.0;", I0("t_iso_levels", "t_isobaric")),
    (ISO, "    for (int k = 1; k <= 13; ++k) z_iso_levels_a(k) = 30000.0 + 5000.0 * (k - 1);  // 30000.0 ... 90000.0, exact",
     "    for (int k = 1; k <= 13; ++k) z_iso_levels_a(k) = 30000.0 + 5000.0 * k;", I0("z_iso_levels", "z_isobaric")),
    (ISO, "    flip_in(press_in, pressure2_a, nCells, nVertLevelsP1, 100.0);",
     "    flip_in(press_in, pressure2_a, nCells, nVertLevelsP1, 100.1);", I0("z_isobaric")),
    # convective diagnostics (mpas_convective_diagnostics.F): t = 0 of RG (diag_RG_conv0_*) and 3 h / 6 h of RG24
    # (diag_RG24_conv_*, label long)
    (CV, "      dewpoint(k, iCell) = dewpoint(k, iCell) + 273.15;", "      dewpoint(k, iCell) = dewpoint(k, iCell) + 273.16;",
     CV0("dewpoint_surface")),
    (CV, "          (theta_m(k, iCell) / (1. + rvord * scalars(index_qv, k, iCell))) * exner(k, iCell);",
     "          (theta_m(k, iCell) / (1. + rvord * scalars(index_qv, k, iCell)));", CV0("temperature_surface")),
    (CV, "      const real lg = k <= nvec ? libm::mvec_log(evp / 6.112) : libm::log(evp / 6.112);",
     "      const real lg = false ? libm::mvec_log(evp / 6.112) : libm::log(evp / 6.112);", CV0("dewpoint_surface")),
    (CV, "    uzonal_surface(iCell) = uzonal(1, iCell);", "    uzonal_surface(iCell) = uzonal(2, iCell);", CV0("uzonal_surface")),
    (CV, "    umeridional_surface(iCell) = umeridional(1, iCell);", "    umeridional_surface(iCell) = umeridional(2, iCell);",
     CV0("umeridional_surface")),
    (CV, "    if (need_uzonal_1km) uzonal_1km(iCell) = column_height_value(ucol.data(), zp.data(), 1000.0, nVertLevels);",
     "    if (need_uzonal_1km) uzonal_1km(iCell) = column_height_value(ucol.data(), zp.data(), 1001.0, nVertLevels);",
     CV0("uzonal_1km")),
    (CV, "    if (need_umerid_1km) umeridional_1km(iCell) = column_height_value(vcol.data(), zp.data(), 1000.0, nVertLevels);",
     "    if (need_umerid_1km) umeridional_1km(iCell) = column_height_value(vcol.data(), zp.data(), 1001.0, nVertLevels);",
     CV0("umeridional_1km")),
    (CV, "    if (need_uzonal_6km) uzonal_6km(iCell) = column_height_value(ucol.data(), zp.data(), 6000.0, nVertLevels);",
     "    if (need_uzonal_6km) uzonal_6km(iCell) = column_height_value(ucol.data(), zp.data(), 6001.0, nVertLevels);",
     CV0("uzonal_6km")),
    (CV, "    if (need_umerid_6km) umeridional_6km(iCell) = column_height_value(vcol.data(), zp.data(), 6000.0, nVertLevels);",
     "    if (need_umerid_6km) umeridional_6km(iCell) = column_height_value(vcol.data(), zp.data(), 6001.0, nVertLevels);",
     CV0("umeridional_6km")),
    (CV, "  const real wzp1 = 1. - wz;", "  const real wzp1 = 1. + wz;", CV0("uzonal_1km umeridional_6km")),
    (CV, "      const real u_storm = u_mean + dev_motion * v_shear / shear_magnitude;",
     "      const real u_storm = u_mean - dev_motion * v_shear / shear_magnitude;", CV0("srh_0_1km srh_0_3km")),
    (CV, "      if (need_srh_01km) srh_0_1km(iCell) = integral_zpoint(srh.data(), zrel.data(), 0.0, 1000.0, nVertLevelsP1);",
     "      if (need_srh_01km) srh_0_1km(iCell) = integral_zpoint(srh.data(), zrel.data(), 0.0, 900.0, nVertLevelsP1);",
     CV0("srh_0_1km")),
    (CV, "      if (need_srh_03km) srh_0_3km(iCell) = integral_zpoint(srh.data(), zrel.data(), 0.0, 3000.0, nVertLevelsP1);",
     "      if (need_srh_03km) srh_0_3km(iCell) = integral_zpoint(srh.data(), zrel.data(), 0.0, 2900.0, nVertLevelsP1);",
     CV0("srh_0_3km")),
    (CV, "    const real midpoint_value = column_values[k - 1] + (column_values[k] - column_values[k - 1]) * zr_midpoint;",
     "    const real midpoint_value = column_values[k - 1];", CV0("srh_0_1km")),
    # (cape = cape + parea survives: every branch gives parea >= 0, so MAX(0.0, parea) is exact)
    (CV, "      parea = 0.5 * dz * (b1 + b2);", "      parea = 0.6 * dz * (b1 + b2);", CV0("cape")),
    (CV, "      cin = cin + narea;", "      cin = cin - narea;", CV0("cin")),
    (CV, "    const bool lane = k <= nvec;", "    const bool lane = false;", CV0("cape")),
    # getthe only picks the source parcel (kmax): 0.00125 -> 0.00126 in tlcl survives (no column changes its kmax)
    (CV, "         libm::exp(((3376.0 / tlcl) - 2.54) * q * (1.0 + 0.81 * q));",
     "         libm::exp(((3076.0 / tlcl) - 2.54) * q * (1.0 + 0.81 * q));", CV0("cape")),
    (CV, "        qv2 = minsd(qt, fliq * getqvs(p2, t2) + fice * getqvi(p2, t2));", "        qv2 = minsd(qt, 1.01 * getqvs(p2, t2));",
     CV0("cape")),
    (CV, "  (void)p.R(\"lcl\");", "  p.R(\"lcl\")(1) = 1.;", CV0("lcl")),
    (CV, "  (void)p.R(\"lfc\");", "  p.R(\"lfc\")(1) = 1.;", CV0("lfc")),
    (CV, "      const real uph = integral_zstaggered(&updraft_helicity(1, iCell), z_agl.data(), 2000.0, 5000.0, nVertLevels);",
     "      const real uph = integral_zstaggered(&updraft_helicity(1, iCell), z_agl.data(), 1000.0, 5000.0, nVertLevels);",
     CV24("updraft_helicity_max")),
    (CV, "acc = acc + kiteAreasOnVertex(uh_j(e), uh_vertex(e)) * vorticity(k, uh_vertex(e));",
     "acc = acc + kiteAreasOnVertex(uh_j(e), uh_vertex(e)) * vorticity(k, uh_vertex(e)) * 1.5;",
     CV24("updraft_helicity_max")),
    (CV, "      w_velocity_max(iCell) = maxsd(mx, w_velocity_max(iCell));",
     "      w_velocity_max(iCell) = maxsd(0.5 * mx, w_velocity_max(iCell));", CV24("w_velocity_max")),
    (CV, "          maxsd(sqrt(uzonal(1, iCell) * uzonal(1, iCell) + umeridional(1, iCell) * umeridional(1, iCell)),",
     "          maxsd(sqrt(uzonal(1, iCell) * uzonal(2, iCell) + umeridional(1, iCell) * umeridional(1, iCell)),",
     CV0("wind_speed_level1_max")),
    (CV, "    if (c.field_will_be_written(f)) {\n      auto& a = c.pools->R(f);", "    if (false) {\n      auto& a = c.pools->R(f);",
     CV24("w_velocity_max", "06")),
]

# the output streams of cppmpas run --streams (io/mpas_streams.cpp, tools/cppmpas.cpp, the namelist attributes of
# io/mpas_writer.cpp): RG's forecast directory (dycore_RG_streams_*, about 50 s) and RG24's (dycore_RG24_*, long)
ST, NT = "src/io/mpas_streams.cpp", "src/core/namelist_table.inc"
RGS = lambda *fs: [f"dycore_RG_streams_{f}" for f in fs]
MUTATIONS += [
    # the output interval in seconds: every alarm shifted, the 01:00 history is not written
    (ST, "  return ((days * 24 + h) * 60 + m) * 60 + sec;", "  return ((days * 24 + h) * 60 + m) * 60 + sec + 600;",
     RGS("history.2026-10-12_01.00.00", "all")),
    # no restart file at the initial time (mpas_atm_core.F:667)
    (ST, '  if (OutputStream* r = sm.find("restart")) r->reset(0);', '  if (OutputStream* r = sm.find("restart_")) r->reset(0);',
     RGS("all")),
    # restart_timestamp as Fortran's list-directed write writes it
    (X, '            std::fprintf(tf, " %s\\n", stamp.c_str());', '            std::fprintf(tf, "%s\\n", stamp.c_str());', RGS("all")),
    # MG:615-645: the diagnostics alarm takes the shorter of the output and diagnostics intervals (relhum at 01:00)
    (X, "          step = std::min(step, interval_seconds(dia->spec.output_interval));",
     "          step = std::max(step, interval_seconds(dia->spec.output_interval));", RGS("history.2026-10-12_01.00.00")),
    # atm_reset_diagnostics (mpas_atm_core.F:884-895): refl10cm_1km_max restarts after each diagnostics write
    (X, "            for (std::size_t k = 0; k < r.size(); ++k) r.data()[k] = 0.;",
     "            for (std::size_t k = 0; k < r.size(); ++k) r.data()[k] = r.data()[k];",
     ["dycore_RG24_diag.2026-10-12_06.00.00"]),
    # the namelist options as global attributes: logicals, the schemes physics_namelist_check resolved
    (W, '        f.put_att_text("", name, yes_no(value == "true"));', '        f.put_att_text("", name, yes_no(value != "true"));',
     RGS("history.2026-10-12_00.00.00")),
    (X, '            {"config_microp_scheme", &pr.cfg.config_microp_scheme},',
     '            {"config_microp_scheme_", &pr.cfg.config_microp_scheme},', RGS("history.2026-10-12_00.00.00")),
    # a field read from the input stream keeps the input file's attribute values (dvEdge's units '-')
    (W, "            if (fa.name == k && fa.type == NC_CHAR) v = trimmed(fa.text());",
     "            if (fa.name == k && fa.type == NC_INT) v = trimmed(fa.text());", RGS("history.2026-10-12_00.00.00")),
    # an inactive field of a stream is skipped
    (ST, "        if (!packages.active(*rv)) continue;  // an inactive field is skipped",
     "        if (false) continue;  // an inactive field is skipped", ["dycore_run_RG_streams"]),
    # MPAS_field_will_be_written answered by the stream manager: the diagnostics stream's fields are computed
    (X, "      if (streams_mode) return sm.field_will_be_written(n, clock_s);", "      if (streams_mode) return false;",
     RGS("diag.2026-10-12_00.00.00")),
    # qv_init: the restart stream writes its Registry default
    (R, '    const bool mesh_default = rv && rv->name == "qv_init";', '    const bool mesh_default = rv && rv->name == "qv_init_";',
     ["dycore_run_RG_streams"]),
    # the RG24 forecast's config_run_duration is a verified value
    (NT, '0_02:00:00\\n1_00:00:00")', '0_02:00:00")', ["namelist_table_current"]),
    # the radiation-replay check (tests/radiation_replay, RG's calls at 00:00 and 00:30): a dump whose cldfrac record
    # holds o3vmr (write_radiation_dump) must fail the replay
    (RDRV, '  reals("cldfrac", levels(cv(m.cldfrac), nV));',
     '  reals("cldfrac", levels(cv(m.o3vmr), nV));', ["radiation_replay_RG_0", "radiation_replay_RG_1800"]),
]

# Thompson microphysics (tests/thompson_column): MPAS's -O3 lanes, the folded bin edges of thompson_init, the scheme's
# rates and tables, the driver / interface (ni, nr, n_microp) and init_thompson_clouddroplets_forMPAS
TH, THI, THD = "src/physics/mp_thompson.hpp", "src/physics/mp_thompson_init.cpp", "src/physics/mpas_atmphys_microphysics_thompson.cpp"
MUTATIONS += [
    # the rain-slope _ZGVbN2vv_pow lanes (MT:1941, 1944, 3021, 3024) and massc (MT:4235) as scalar pow (WRF's -O2)
    (TH, "  const bool lane = n > 1 && !((n & 1) && i == n - 1);", "  const bool lane = false && n > 1 && !((n & 1) && i == n - 1);",
     ["thompson_column"]),
    # rain sedimentation's SLP pair (MT:3251) as scalar pow
    (TH, "              (::cppmpas::libm::mvec_pow(lamr + fv_r, -P.cre[5]));", "              (::cppmpas::libm::pow(lamr + fv_r, -P.cre[5]));",
     ["thompson_column"]),
    # thompson_init's bin edges: n = nb - 1 from the vector exp instead of the folded one
    (THI, "    xDx[n - 1] = (n == 2 || n >= nb - 1) ?", "    xDx[n - 1] = (n == 2 || n >= nb) ?", ["thompson_column"]),
    # calc_refl10cm's dBZ loop (MT:5187) without the _ZGVbN2v_log10 lanes (l_diags cases)
    (TH, "    dBZ[k] = 10. * (lane ? ::cppmpas::libm::mvec_log10(z) : log10(z));", "    dBZ[k] = 10. * log10(z);",
     ["thompson_column"]),
    # calc_refl10cm's melting snow and graupel (MT:5136-5175)
    (TH, "        ze_snow[k] = T.lamda4 / (T.pi5 * T.k_w) * eta;", "        ze_snow[k] = T.lamda4 / (T.pi5 * T.k_w) * eta * 1.01;",
     ["thompson_column"]),
    # freezing of rain into graupel from the freezeH2O table (MT:2349)
    (TH, "        prg_rfz[k] = P.tpg_qrfz[ir] * odts;", "        prg_rfz[k] = P.tpi_qrfz[ir] * odts;", ["thompson_column"]),
    # the temperature index of the QRacrQS table (MT:2027-2029)
    (TH, "    idx_t = i_max(1, -idx_t);", "    idx_t = i_max(2, -idx_t);", ["thompson_column"]),
    # cloud water autoconversion (MT:1980)
    (TH, "      taud = 0.5 * ((0.5 * Dc_b - 7.5) + fabs(0.5 * Dc_b - 7.5)) + R1;",
     "      taud = 0.5 * ((0.5 * Dc_b - 7.6) + fabs(0.5 * Dc_b - 7.6)) + R1;", ["thompson_column"]),
    # deposition growth of ice split into snow with tpi_ide (MT:2416)
    (TH, "          prs_ide[k] = (1.0 - P.tpi_ide[P.ia(idx_i, idx_i1)]) * pri_ide[k];",
     "          prs_ide[k] = (0.9 - P.tpi_ide[P.ia(idx_i, idx_i1)]) * pri_ide[k];", ["thompson_column"]),
    # rain number evaporation (MT:3191)
    (TH, "      pnr_rev[k] = c_min(nr[k] * 0.99 * orho * odts, prv_rev[k] * nr[k] / rr[k]);",
     "      pnr_rev[k] = c_min(nr[k] * 0.98 * orho * odts, prv_rev[k] * nr[k] / rr[k]);", ["thompson_column"]),
    # the driver: n_microp sub-steps (DRV:380), nr back to the state (PI:1026)
    (THD, "  for (int istep = 1; istep <= m.n_microp; ++istep) {", "  for (int istep = 1; istep < m.n_microp; ++istep) {",
     ["thompson_column"]),
    (THD, "      nr(k, i) = P(nr_p, i, k);\n    }\n    if (aero) {  // PI:1031-1054",
     "      nr(k, i) = P(ni_p, i, k);\n    }\n    if (aero) {  // PI:1031-1054",
     ["thompson_column"]),
    # physics_run_init's 90 s microphysics sub-steps (mpas_atmphys_manager.F:690)
    (THD, "    dt_microp = 90.;", "    dt_microp = 100.;", ["thompson_column"]),
    # init_thompson_clouddroplets_forMPAS: land cells (IM:78)
    (THD, "      nt_c(iCell) = 300.e6;", "      nt_c(iCell) = 301.e6;", ["thompson_column"]),
    (TH, "        ze_graupel[k] = T.lamda4 / (T.pi5 * T.k_w) * eta;", "        ze_graupel[k] = T.lamda4 / (T.pi5 * T.k_w) * eta * 1.01;",
     ["thompson_column"]),
]

# Grell-Freitas (cu_grell_freitas) and its MPAS driver, column check (tests/gf_column): satvap's ice threshold,
# kfinalzu, the downdraft levadj, the cubic of pef, mbdt, cup_env_clev's overwrite of gamma_cup read by xaa0, neg_check's
# moisture limit, the shallow tun_lim, the k22 = kpbl reset, the shallow heating limit, dhdt's pi, hbot's start value,
# rthraten's sum, the scalar pow of dx_p and the ktop_deep copy
GFK, CVD = "src/physics/cu_gf.hpp", "src/physics/mpas_atmphys_convection.cpp"
MUTATIONS += [
    (GFK, '  if (temp < -20.) {  // ice saturation', '  if (temp < -25.) {  // ice saturation', ["gf_column"]),
    (GFK, '        kfinalzu = k - 3;\n        break;  // go to 411', '        kfinalzu = k - 2;\n        break;  // go to 411', ["gf_column"]),
    (GFK, '  const int levadj = 5;  // GF:733-737', '  const int levadj = 4;  // GF:733-737', ["gf_column"]),
    (GFK, '- .00496 * (vshear * vshear * vshear));', '- .00496 * (vshear * vshear));', ["gf_column"]),
    (GFK, '  const real mbdt_ens1 = (real(1) - 3.) * dtime * 1.e-3 + dtime * 5.E-03;', '  const real mbdt_ens1 = (real(1) - 3.) * dtime * 1.e-3 + dtime * 4.E-03;', ["gf_column"]),
    (GFK, '  const real xaa0 = cup_up_aa0(xz, xzu, xdby, gamma_cup, xt_cup, kbcon, ktop, ierr, ktf);\n  if (ierr == 0) {  // nens = 1', '  const real xaa0 = cup_up_aa0(xz, xzu, xdby, gammao_cup, xt_cup, kbcon, ktop, ierr, ktf);\n  if (ierr == 0) {  // nens = 1', ["gf_column"]),
    (GFK, '          const real qmem2 = (thresh - q[k]) / dt;', '          const real qmem2 = (thresh - q[k]) / (2. * dt);', ["gf_column"]),
    (GFK, '  const int tun_lim = 7;', '  const int tun_lim = 6;', ["gf_column"]),
    (GFK, '      k22 = kpbl;', '      k22 = kpbl - 1;', ["gf_column"]),
    (GFK, '    if (trash > 100.) xmb = xmb * 100. / trash;', '    if (trash > 150.) xmb = xmb * 100. / trash;', ["gf_column"]),
    (GFK, '    c.dhdt[k] = in.cp * in.rthblten[k] * in.pi[k] + in.xlv * in.rqvblten[k];', '    c.dhdt[k] = in.cp * in.rthblten[k] + in.xlv * in.rqvblten[k];', ["gf_column"]),
    (GFK, '  out.hbot = real(kte);', '  out.hbot = real(kte - 1);', ["gf_column"]),
    (CVD, '      rthraten_p(i, k) = m.rthratenlw(k, i) + m.rthratensw(k, i);', '      rthraten_p(i, k) = m.rthratenlw(k, i);', ["gf_column"]),
    (CVD, '    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), 0.25);  // scalar pow@plt (header)', '    dx_p(i) = m.config_len_disp / libm::mvec_pow(m.meshDensity(i), 0.25);  // scalar pow@plt (header)', ["gf_column"]),
    (CVD, '    m.ktop_deep(i) = ktop_deep_p(i);', '    m.ktop_deep(i) = 0;', ["gf_column"]),
]

# Review fixes of the merged Thompson / Grell-Freitas branches
MUTATIONS += [
    # DRV:725 / DRV:777 max(refl10cm_1km_max(i), refl10cm_1km(i)) with the operands swapped (a NaN or a signed-zero tie
    # then takes refl10cm_1km)
    ("src/physics/mpas_atmphys_microphysics.cpp",
     "      m.refl10cm_1km_max(i) = m.refl10cm_1km(i) > m.refl10cm_1km_max(i) ? m.refl10cm_1km(i) : m.refl10cm_1km_max(i);",
     "      m.refl10cm_1km_max(i) = m.refl10cm_1km_max(i) > m.refl10cm_1km(i) ? m.refl10cm_1km_max(i) : m.refl10cm_1km(i);",
     ["wsm6_column"]),
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp",
     "      m.refl10cm_1km_max(i) = m.refl10cm_1km(i) > m.refl10cm_1km_max(i) ? m.refl10cm_1km(i) : m.refl10cm_1km_max(i);",
     "      m.refl10cm_1km_max(i) = m.refl10cm_1km_max(i) > m.refl10cm_1km(i) ? m.refl10cm_1km_max(i) : m.refl10cm_1km(i);",
     ["thompson_column"]),
    # the index guards: MPAS's -1 of an inactive constituent (scalar_index) taken as present
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp", "m.index_ni <= 0", "!m.index_ni", ["unit_microphysics"]),
    ("src/physics/mpas_atmphys_microphysics.cpp", "mp.index_qg <= 0", "!mp.index_qg", ["unit_microphysics"]),
    # thompson_column's added columns: riming with dt_microp > 120 s (MT:2555), cloud sedimentation below 500 m
    # (MT:3280-3285), the mu_c cap (IM:87), mp_gt_driver's negative-qv repair (MT:1325-1333), the homogeneous
    # freezing of tiny cloud water below HGFR (MT:2363-2366)
    ("src/physics/mp_thompson.hpp", "      if (dt > 120.) {  // MT:2555-2559", "      if (dt > 130.) {  // MT:2555-2559", ["thompson_column"]),
    ("src/physics/mp_thompson.hpp", "      if (hgt_agl > 500.0) break;", "      if (hgt_agl > 400.0) break;", ["thompson_column"]),
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp", "    mu_c(iCell) = 15. < a ? 15. : a;", "    mu_c(iCell) = 16. < a ? 16. : a;", ["thompson_column"]),
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp", "            P(qv_p, i, k) = 1.E-7;", "            P(qv_p, i, k) = 1.E-8;", ["thompson_column"]),
    # (shown once and replaced: the Nt_c_max cap of MT:1666 on nt_c = 2e9 SURVIVED, an equivalent mutant: without
    # aerosols nc(k) is set to Nt_c right after it and nu_c is 3 either way)
    ("src/physics/mp_thompson.hpp", "        pri_wfz[k] = rc[k] * odts;\n        pni_wfz[k] = nc[k] * odts;",
     "        pri_wfz[k] = 0.5 * rc[k] * odts;\n        pni_wfz[k] = nc[k] * odts;", ["thompson_column"]),
    # gf_column's added columns: the land xff0 < 0 closures (GF:2756-2764), neg_check's heating limit (GF:3502-3505),
    # the second ierr = 1200 test (GF:997-1004)
    ("src/physics/cu_gf.hpp", "      if (xff0 < 0.) {", "      if (xff0 < -1.e30) {", ["gf_column"]),
    ("src/physics/cu_gf.hpp", "        const real qmem2 = 2. * thresh / qmem;", "        const real qmem2 = thresh / qmem;", ["gf_column"]),
    ("src/physics/cu_gf.hpp", "      if (omeg[k] < -1.e-6 && frh >= 0.99 && sig < 0.091) ierr = 1200;\n    }\n\n  // GF:1021-1100",
     "      if (omeg[k] < -1.e-6 && frh >= 0.999 && sig < 0.091) ierr = 1200;\n    }\n\n  // GF:1021-1100", ["gf_column"]),
    # the cu_grell_freitas hard errors (test_gf_column guards)
    ("src/physics/module_cu_gf.cpp", "  if (kte < 3) throw", "  if (kte < 2) throw", ["gf_column"]),
    ("src/physics/mpas_atmphys_convection.cpp",
     "      throw Error(\"driver_convection: the cu_grell_freitas_in package arrays are not set\");", "      ;", ["gf_column"]),
    ("src/physics/cu_gf.hpp", "    if (kbcon > kte || k22 > kte)", "    if (kbcon > kte + 2 || k22 > kte + 2)", ["gf_column"]),
    # (shown once and replaced: cup_minimi's kte guard, `kstop > kte + 2`, SURVIVED: on the guards column cup_kbcon's
    # guard stops first, and no column has kbcon = kte; the guard stays, unshown)
    ("src/physics/module_cu_gf.cpp", "  if (a.ichoice_deep > 16)", "  if (a.ichoice_deep > 17)", ["gf_column"]),
]

# MYNN surface layer (sf_mynn) and its MPAS driver, column check (tests/sfmynn_column): the -O3 lanes of sf_mynn_run's
# first loop (all pairs, the odd tail), charnock_1955, fairall_etal_2003 (restar <= 2), zilitinkevich_1995's czil,
# andreas_2002 (the ren2 cap, the transitional regime), li_etal_2010's z0/zt cap, zolrib's convergence test, the table
# ends of the lookups (stable: MPAS's <= 1000 against WRF 4.8's < 1000; unstable), wstar's 4000 m cap, the sub-grid
# wind, the br limits of the first and later steps, the 10 m wind from the second level, the 2 m theta fallback, the
# q2 cap, ch, the ust floor over land, sf_mynn_pre_run's first-step ust and qsfc, initflag with config_do_restart, the
# ice saturation, qgh, the vector psi tables of sf_mynn_init, the viscosity, the regime 1 / 2 threshold, the unstable
# psih cap (survives, shown once) and the unstable psih's z_t term, ustm over water, wmin, the snow threshold, the
# second level of dz8w, and the sea-ice call / blend of ch. Indices 706-741.
SFM, SLC = "src/physics/sf_mynn.hpp", "src/physics/mpas_atmphys_sfclayer.cpp"
SFT = ["sfmynn_column"]
MUTATIONS += [
    (SFM, "const real thgb = tsk * sfclayrev::vm::pow(real(100.) / psfc, rovcp, ii, n);",
     "const real thgb = tsk * libm::pow(real(100.) / psfc, rovcp);", SFT),
    (SFM, "const real thcon = sfclayrev::vm::pow(real(100.) / pl, rovcp, ii, n);",
     "const real thcon = sfclayrev::vm::pow(real(100.) / pl, rovcp, ii, n + 1);", SFT),
    (SFM, "const real czc = czo2 + real(0.007) * c_min(", "const real czc = czo2 + real(0.0075) * c_min(", SFT),
    (SFM, "  if (ren <= real(2.)) {\n    zt = real(5.5e-5) * libm::pow(ren, real(-0.60));",
     "  if (ren <= real(2.)) {\n    zt = real(5.5e-5) * libm::pow(ren, real(-0.61));", SFT),
    (SFM, "  const real czil = 0.085;  // :1054", "  const real czil = 0.075;  // :1054", SFT),
    (SFM, "  if (ren2 > real(1000.)) ren2 = real(1000.);", "  if (ren2 > real(900.)) ren2 = real(900.);", SFT),
    (SFM, "bt1_s = 0.0, bt1_t = -0.55, bt1_r = -0.565,", "bt1_s = 0.0, bt1_t = -0.56, bt1_r = -0.565,", SFT),
    (SFM, "  if (z0zt > real(100.0)) z0zt2 = real(100.);", "  if (z0zt > real(90.0)) z0zt2 = real(90.);", SFT),
    (SFM, "  while (c_abs(zolold - res) > real(0.01) && n < nmax) {", "  while (c_abs(zolold - res) > real(0.001) && n < nmax) {",
     SFT),
    (SFM, "  if (nzol + 1 <= 1000) {\n    if (nzol < 0) kernel_fail(\"sf_mynn: psim_stable reads",
     "  if (nzol + 1 < 1000) {\n    if (nzol < 0) kernel_fail(\"sf_mynn: psim_stable reads", SFT),
    (SFM, "  if (nzol + 1 <= 1000) {\n    if (nzol < 0) kernel_fail(\"sf_mynn: psim_unstable reads",
     "  if (nzol + 1 <= 900) {\n    if (nzol < 0) kernel_fail(\"sf_mynn: psim_unstable reads", SFT),
    (SFM, "c_min(real(1.5) * pblh, real(4000.))", "c_min(real(1.5) * pblh, real(3000.))", SFT),
    (SFM, "const real vsgd = real(0.32) * libm::pow(", "const real vsgd = real(0.33) * libm::pow(", SFT),
    (SFM, "    o.br = c_max(o.br, real(-2.0));", "    o.br = c_max(o.br, real(-2.5));", SFT),
    (SFM, "    o.br = c_max(o.br, real(-4.0));", "    o.br = c_max(o.br, real(-3.5));", SFT),
    (SFM, "      o.u10 = u1d2;", "      o.u10 = u1d;", SFT),
    (SFM, "    o.th2 = thgb + real(2.) * (th1d - thgb) / za;", "    o.th2 = thgb + real(2.5) * (th1d - thgb) / za;", SFT),
    (SFM, "  o.q2 = c_min(o.q2, real(1.05) * qv1d);", "  o.q2 = c_min(o.q2, real(1.04) * qv1d);", SFT),
    (SFM, "  o.ch = o.flhc / (o.cpm * rho1d);", "  o.ch = o.chs;", SFT),
    (SFM, "    o.ust = c_max(o.ust, real(0.005));", "    o.ust = c_max(o.ust, real(0.006));", SFT),
    (SFM, "    o.ust = c_max(real(0.04) * std::sqrt(", "    o.ust = c_max(real(0.05) * std::sqrt(", SFT),
    (SFM, "    o.qsfc = qv1d / (real(1.) + qv1d);", "    o.qsfc = qv1d;", SFT),
    (SLC, "  if (m.config_do_restart || itimestep > 1) initflag = 0;", "  if (itimestep > 1) initflag = 0;", SFT),
    (SFM, "real(4648) * (real(1.) / real(273.15) - real(1.) / tsk)", "real(4650) * (real(1.) / real(273.15) - real(1.) / tsk)",
     SFT),
    (SFM, "  o.qgh = ep2 * e1 / (pl - e1);", "  o.qgh = ep2 * e1 / (pl - ep3 * e1);", SFT),
    (SLC, "    sfmynn::init_sfmynn_tables(tables);", "    sfclayrev::init_sfclayrev_tables(tables);", SFT),
    (SFM, "(real(1.) + real(6.542e-3) * tc1d", "(real(1.) + real(6.54e-3) * tc1d", SFT),
    (SFM, "    if (o.br > real(0.2))\n", "    if (o.br > real(0.25))\n", SFT),
    # SURVIVES (shown once): the unstable psih cap (SM:717) does not bind on these columns (psih reaches 0.85 of
    # 0.9 gz1ozt at most, with za = 3 m, z0 = 2.5 m and br at its -2 limit); replaced by the zolzt term next to it
    (SFM, "    o.psih = c_min(o.psih, real(0.9) * gz1ozt);", "    o.psih = c_min(o.psih, real(0.8) * gz1ozt);", SFT),
    (SFM, "    o.psih = psih_unstable(zolza, tb) - psih_unstable(zolzt, tb);",
     "    o.psih = psih_unstable(zolza, tb) - psih_unstable(zolz0, tb);", SFT),
    (SFM, "  o.ustm = real(0.5) * o.ustm + real(0.5) * karman * wspdi / psix;",
     "  o.ustm = real(0.5) * o.ustm + real(0.5) * karman * o.wspd / psix;", SFT),
    (SFM, "  o.wspd = c_max(o.wspd, wmin);", "  o.wspd = c_max(o.wspd, real(0.2));", SFT),
    (SFM, "    if (snowh >= real(0.1))", "    if (snowh >= real(0.08))", SFT),
    (SLC, "    in.dz2 = v.dz_p(i, 2);", "    in.dz2 = v.dz_p(i, 1);", SFT),
    (SLC, "    if (seaice) sfclay_mynn_call(tk, seas, ch_sea_a,", "    if (seaice) sfclay_mynn_call(tk, seas, ch_a,", SFT),
    (SLC, "m.ch(i) = ch_p[I(i)] * x + (1. - x) * ch_sea[I(i)];", "m.ch(i) = ch_p[I(i)] * x + (1. - x) * ch_p[I(i)];", SFT),
]

# MYNN PBL (bl_mynn) and its MPAS driver, column check (tests/mynn_column): bl_mynn_pre's qs/(1+qs), bl_mynn_post's
# rqsblten conversion, the dissipative-heating lanes (_ZGVbN2vv_pow / _ZGVbN2v_exp), DMP_mf's _ZGVbN2vv_pow plume
# loop, mym_initialize's qke, mym_level2, mym_length, mym_turbulence, mym_predict, mym_condensation (tropopause, rh
# hack), mynn_tendencies (surface vapour flux limit), get_pblh, scale_aware, phim, phih, condensation_edmf, DMP_mf's
# plume start and entrainment, thetav, the 1/L update, the DA-cycling qke test, and the driver / interface /
# todynamics: dx_p's scalar pow, initflag with config_do_restart, kzq from kzh_p, ni_p's max(0, ni), the qs and ni
# tendencies of physics_get_tend
MYK, MYC = "src/physics/bl_mynn.hpp", "src/physics/bl_mynn_common.hpp"
PBD, PIF, PTD = "src/physics/mpas_atmphys_pbl.cpp", "src/physics/mpas_atmphys_interface.cpp", "src/physics/mpas_atmphys_todynamics.cpp"
MUTATIONS += [
    (MYK, '      for (int k = kts; k <= kte; ++k) sqs1[k] = qs_hv[k] / (1. + qs_hv[k]);',
     '      for (int k = kts; k <= kte; ++k) sqs1[k] = qs_hv[k] / (1. + qv_hv[k]);', ["mynn_column"]),
    (MYK, '    if (f_qs)  // BO:139-147: MPAS converts rqsblten too', '    if (false)  // BO:139-147: MPAS converts rqsblten too',
     ["mynn_column"]),
    # (the lanes themselves: ln = false survives, see the report; the heating statement)
    (MYK, '        const real ea = -10000. / fmx(p1[k], 1.);', '        const real ea = -11000. / fmx(p1[k], 1.);', ["mynn_column"]),
    (MYK, '      const real N = Cc * libm::mvec_pow(l, d);', '      const real N = Cc * libm::pow(l, d);', ["mynn_column"]),
    (MYK, '    qke[kts] = 1.5 * (ust * ust) * b1pmz_2_3;  // BS:529', '    qke[kts] = 1.4 * (ust * ust) * b1pmz_2_3;  // BS:529',
     ["mynn_column"]),
    (MYK, '    const real f2 = b1 * (g1 + g2) - 3.0 * a1 * (1.0 - c2);\n    const real rf1',
     '    const real f2 = b1 * (g1 + g2) - 3.1 * a1 * (1.0 - c2);\n    const real rf1', ["mynn_column"]),
    (MYK, '  const real h2 = h1 * 0.5;', '  const real h2 = h1 * 0.4;', ["mynn_column"]),
    (MYK, '    elf = elf / (1. + (elf / 800.));  // BS:1171', '    elf = elf / (1. + (elf / 900.));  // BS:1171', ["mynn_column"]),
    (MYK, '  const real Prlimit = 5.0;  // BS:1649', '  const real Prlimit = 4.0;  // BS:1649', ["mynn_column"]),
    (MYK, '    qke[k] = fmx(x[k], 1.e-4);', '    qke[k] = fmx(x[k], 1.e-3);', ["mynn_column"]),
    (MYK, '      b2l = b2 * 0.25 * (el[k + 1] + el[k]) / qkw[k];\n    }\n    tsq[k]',
     '      b2l = b2 * 0.26 * (el[k + 1] + el[k]) / qkw[k];\n    }\n    tsq[k]', ["mynn_column"]),
    (MYK, '  const int k_tropo = k + 2 > kts + 2 ? k + 2 : kts + 2;  // MAX(kts+2, k+2)',
     '  const int k_tropo = k + 3 > kts + 2 ? k + 3 : kts + 2;  // MAX(kts+2, k+2)', ["mynn_column"]),
    (MYK, '      rh_hack = fmn(rhmax, rhcrit + wt2 * 0.08 * (6.0 + libm::log10(qc[k])));',
     '      rh_hack = fmn(rhmax, rhcrit + wt2 * 0.09 * (6.0 + libm::log10(qc[k])));', ["mynn_column"]),
    (MYK, '      ql_ice = sgm[k] * (em1 + 0.66 * q1k + 0.086 * (q1k * q1k));',
     '      ql_ice = sgm[k] * (em1 + 0.66 * q1k + 0.087 * (q1k * q1k));', ["mynn_column"]),
    (MYK, '    if (qvflux < 0.0) qvflux = fmx(qvflux, (fmn(0.9 * I.sqv[kts] - 1e-8, 0.0) / dtz[kts]));',
     '    if (qvflux < -1.0) qvflux = fmx(qvflux, (fmn(0.9 * I.sqv[kts] - 1e-8, 0.0) / dtz[kts]));', ["mynn_column"]),
    (MYK, '    delt_thv = 1.25;', '    delt_thv = 1.5;', ["mynn_column"]),
    (MYK, '  Psig_bl = ((dxdh * dxdh) + 0.106 * pw) / ((dxdh * dxdh) + 0.066 * pw + 0.071);',
     '  Psig_bl = ((dxdh * dxdh) + 0.116 * pw) / ((dxdh * dxdh) + 0.066 * pw + 0.071);', ["mynn_column"]),
    (MYK, '  const real am_st = 6.1, bm_st = 2.5, rbm_st = 1. / bm_st, am_unst = 10.;',
     '  const real am_st = 6.2, bm_st = 2.5, rbm_st = 1. / bm_st, am_unst = 10.;', ["mynn_column"]),
    (MYK, '    const real dummy_psi = 2. * libm::log(0.5 * (1. + dummy_0)) + libm::log(0.5 * (1. + dummy_0 * dummy_0)) -',
     '    const real dummy_psi = 2. * libm::log(0.51 * (1. + dummy_0)) + libm::log(0.5 * (1. + dummy_0 * dummy_0)) -',
     ["mynn_column"]),
    (MYK, '  const real diff = 1.e-6;', '  const real diff = 1.e-3;', ["mynn_column"]),
    (MYK, '      exc_fac = 0.58;', '      exc_fac = 0.6;', ["mynn_column"]),
    (MYK, '        ENT[k][i] = 0.33 / (fmn(fmx(UPW[k - 1][i], wmin_k), 0.9) * l);',
     '        ENT[k][i] = 0.34 / (fmn(fmx(UPW[k - 1][i], wmin_k), 0.9) * l);', ["mynn_column"]),
    (MYK, '      thetav[k] = th1[k] * (1. + 0.608 * sqv1[k]);', '      thetav[k] = th1[k] * (1. + c.p608 * sqv1[k]);',
     ["mynn_column"]),
    (MYK, '    rmol1 = -c.karman * c.gtr * fltv / fmx(ust1 * ust1 * ust1, 1.0e-6);  // BM:823',
     '    rmol1 = -c.karman * c.gtr * flt / fmx(ust1 * ust1 * ust1, 1.0e-6);  // BM:823', ["mynn_column"]),
    (MYK, '        initialize_qke = qke1[kts] < 0.0002;', '        initialize_qke = true;', ["mynn_column"]),
    (PBD, '    dx_p[I(i)] = len_disp / libm::pow(m.meshDensity(i), 0.25);',
     '    dx_p[I(i)] = len_disp / libm::mvec_pow(m.meshDensity(i), 0.25);', ["mynn_column"]),
    (MYK, '    if (initflag > 0 && !do_restart) {  // BM:703', '    if (initflag > 0 || do_restart) {  // BM:703', ["mynn_column"]),
    (PBD, '      m.kzq(k, i) = kzh_p(i, k);  // PB:604: kzh_p, as MPAS\n    }\n  });\n  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // PB:659-690',
     '      m.kzq(k, i) = kzm_p(i, k);  // PB:604: kzh_p, as MPAS\n    }\n  });\n  parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {  // PB:659-690',
     ["mynn_column"]),
    (PIF, '          v.ni_p(i, k) = (tail_src && i == ite) ? fmax0_src(m.scalars(m.index_ni, k, i)) : fmax0(m.scalars(m.index_ni, k, i));',
     '          v.ni_p(i, k) = m.scalars(m.index_ni, k, i);', ["mynn_column"]),
    (PTD, '          tend_scalars(m.index_qs, k, i) = tend_scalars(m.index_qs, k, i) + m.rqsblten(k, i) * mass(k, i);',
     '          tend_scalars(m.index_qs, k, i) = tend_scalars(m.index_qs, k, i) + m.rqiblten(k, i) * mass(k, i);',
     ["mynn_column"]),
    (PTD, '          tend_scalars(m.index_ni, k, i) = tend_scalars(m.index_ni, k, i) + m.rniblten(k, i) * mass(k, i);',
     '          tend_scalars(m.index_ni, k, i) = tend_scalars(m.index_ni, k, i);', ["mynn_column"]),
]

# the CUDA device probe (core/gpu_probe.hpp, gpu::init): only a missing device is a skip, any other CUDA error fails;
# and the namelist options as global attributes of the step files (mpas_subdriver.F:532-557), which
# tests/dycore_compare.py compares attribute by attribute (only file_id's value excepted)
GP = "src/core/gpu_probe.hpp"
STEP_CMP = ["dycore_MW_mpas_compare", "dycore_JW_mpas_compare", "dycore_SC_mpas_compare"]
MUTATIONS += [
    (GP, "  return DeviceProbe::error;\n}", "  return DeviceProbe::no_device;\n}", ["unit_gpu_probe"]),
    (GP, "  if (err == kCudaErrorNoDevice) return DeviceProbe::no_device;",
     "  if (err != kCudaSuccess) return DeviceProbe::no_device;", ["unit_gpu_probe"]),
    (X, "      step_opt.config_atts = config_atts;", "      step_opt.config_atts = {};", STEP_CMP),
    (X, "      config_atts.push_back({na.name, {na.type, v}});",
     '      if (na.name != "config_dt") config_atts.push_back({na.name, {na.type, v}});', STEP_CMP),
    (X, "      if (auto it = resolved.find(na.name); it != resolved.end()) v = *it->second;",
     "      (void)resolved;", ["dycore_MW_mpas_compare", "dycore_JW_mpas_compare"]),
    (W, '        f.put_att_int("", name, i);', '        f.put_att_double("", name, i);', STEP_CMP),
    # the top-level CMakeLists.txt's refusal of flags that change results (tests/check_fp_flags.py configures with each)
    ("CMakeLists.txt", "|-fno-signed-zeros|", "|", ["cmake_fp_flags"]),
    ("CMakeLists.txt", 'set(_cppmpas_sep "[ \\t,;:=>\\"\']")', 'set(_cppmpas_sep "")', ["cmake_fp_flags"]),
    ("CMakeLists.txt", 'set(_cppmpas_end "[ \\t,;>\\"\']")', 'set(_cppmpas_end "")', ["cmake_fp_flags"]),
    ("CMakeLists.txt", 'cppmpas_check_fp_directory("${CMAKE_SOURCE_DIR}")', '# cppmpas_check_fp_directory', ["cmake_fp_flags"]),
    ("CMakeLists.txt", '    if(_v MATCHES "^CMAKE_[A-Za-z]+_FLAGS(_[A-Za-z0-9_]+)?$" OR',
     '    if(_v MATCHES "^CMAKE_[A-Za-z]+_FLAGS(_RELEASE)?$" OR', ["cmake_fp_flags"]),
]

# the GPU audit's situations (tests/test_hardening.cpp, tests/hardening_columns.py, tests/test_libm.cpp): each check
# fails when its refusal, its semantics or its arithmetic is undone
NTH, YSUH, KSH, NOAHH = "src/physics/cu_ntiedtke.hpp", "src/physics/bl_ysu.hpp", "src/physics/mp_kessler.hpp", \
    "src/physics/sf_noah.hpp"
SFCH, GWH = "src/physics/sf_sfclayrev.hpp", "src/physics/bl_gwdo.hpp"
SWC, LWC = "src/physics/rrtmg/rrtmg_sw_cldprmc.hpp", "src/physics/rrtmg/rrtmg_lw_cldprmc.hpp"
LSMD, NDRV = "src/physics/mpas_atmphys_driver_lsm.cpp", "src/physics/module_sf_noahdrv.cpp"
OFF3 = "    return std::ptrdiff_t(i) + std::ptrdiff_t(j) * sj + std::ptrdiff_t(k) * sk;"
MUTATIONS += [
    # G1: log10@plt's SVID wrapper (+qNaN for x < 0) left out of the lane and of the scalar wrapper
    (L, "  return x < 0.0 ? __builtin_nan(\"\") : ::cppwrf::mvec::log10(x);", "  return ::cppwrf::mvec::log10(x);",
     ["unit_libm"]),
    (L, "  return x < 0.0 ? __builtin_nan(\"\") : ::cppwrf::glibc::log10(x);", "  return ::cppwrf::glibc::log10(x);",
     ["unit_libm"]),
    # G2: MIN(x, 0.) with the constant first (a -0.0 operand stays -0.0), and cuadjtqn's zcond clamp in that order
    (NTH, "CPPMPAS_HD inline T cmin(T x, T c) { return sel_lt(x, c); }", "CPPMPAS_HD inline T cmin(T x, T c) { return sel_lt(c, x); }",
     ["hardening_ntclamp"]),
    (NTH, "      zcond = cmin(zcond, T(0.));\n      pt[kk] = pt[kk] + foeldcpm(c, pt[kk]) * zcond;",
     "      zcond = T(0.) < zcond ? T(0.) : zcond;\n      pt[kk] = pt[kk] + foeldcpm(c, pt[kk]) * zcond;", ["hardening_ntclamp"]),
    (NTH, "CPPMPAS_HD inline T vmin(T a, T b) { return sel_lt(b, a); }", "CPPMPAS_HD inline T vmin(T a, T b) { return sel_lt(a, b); }",
     ["hardening_ntclamp"]),
    # G3: the stable lookups accept s = 100 z/L down to -2 (a negative table index for s <= -1)
    (SFCH, "  if (!(s > static_cast<T>(-1.0) && s < static_cast<T>(2147483647.0)))",
     "  if (!(s > static_cast<T>(-2.0) && s < static_cast<T>(2147483647.0)))", ["hardening_sfclayrev"]),
    (SFCH, "  if (!(s > static_cast<T>(-1.0) && s < static_cast<T>(2147483647.0)))",
     "  if (!(s > static_cast<T>(-1.0) && s < static_cast<T>(1e300)))", ["hardening_sfclayrev"]),
    # M1: the offsets in int again
    (YSUH, OFF3, "    return i + j * sj + k * sk;", ["hardening_views"]),
    (KSH, OFF3, "    return i + j * sj + k * sk;", ["hardening_views"]),
    (NOAHH, OFF3, "    return i + j * sj + k * sk;", ["hardening_views"]),
    (NOAHH, "  CPPMPAS_HD std::ptrdiff_t offset(int i, int j) const { return std::ptrdiff_t(i) + std::ptrdiff_t(j) * sj; }",
     "  CPPMPAS_HD std::ptrdiff_t offset(int i, int j) const { return i + j * sj; }", ["hardening_views"]),
    # M2
    ("src/physics/mpas_atmphys_control.cpp", "  if (!c.config_frac_seaice) no(", "  if (false) no(", ["hardening_seaice"]),
    (LSMD, "    if (!f->p) throw Error(\"driver_seaice:", "    if (false) throw Error(\"driver_seaice:", ["hardening_seaice"]),
    # M3: refl10cm_1km interpolates past the column again
    (MC, "      if (kp >= kte) kernel_fail(\"refl10cm_1km:", "      if (false) kernel_fail(\"refl10cm_1km:",
     ["hardening_wsm6_1km"]),
    # M5: the raw column routines without their level checks
    (NTH, "  if (km < 1 || km > kMaxLevels) kernel_fail(", "  if (km < 1) kernel_fail(", ["hardening_raw"]),
    (NTH, "  if (km < 1 || km > kMaxLevels) kernel_fail(", "  if (km > kMaxLevels) kernel_fail(", ["hardening_raw"]),
    (YSUH, "    if (nz < 1 || nz > MaxLevels) kernel_fail(", "    if (nz < 1) kernel_fail(", ["hardening_raw"]),
    ("src/physics/mp_wsm6.hpp", "        if (nz < 1 || nz > MaxLevels) kernel_fail(", "        if (nz < 1) kernel_fail(",
     ["hardening_raw"]),
    (KSH, "    if (nz < 2 || nz > kMaxLevels) kernel_fail(", "    if (nz > kMaxLevels) kernel_fail(", ["hardening_raw"]),
    (KSH, "    if (nz < 2 || nz > kMaxLevels) kernel_fail(", "    if (nz < 1) kernel_fail(", ["hardening_raw"]),
    (GWH, "  if (kte < 2 || kte > kMaxLevels) kernel_fail(", "  if (kte > kMaxLevels) kernel_fail(", ["hardening_raw"]),
    (GWH, "  if (kte < 2 || kte > kMaxLevels) kernel_fail(", "  if (kte < 2) kernel_fail(", ["hardening_raw"]),
    # M4: thin columns, Noah categories and roots, McICA layers
    ("src/physics/mpas_atmphys_gwdo.cpp", "  if (kte < 2) throw Error(\"driver_gwdo:", "  if (false) throw Error(\"driver_gwdo:",
     ["hardening_thin"]),
    (MC, "  if (kte < 2) throw Error(\"driver_microphysics:", "  if (false) throw Error(\"driver_microphysics:",
     ["hardening_thin"]),
    ("src/core_atmosphere/atm_microphysics.cpp", "  if (kte < 3) throw Error(\"driver_microphysics:",
     "  if (kte < 2) throw Error(\"driver_microphysics:", ["hardening_thin"]),
    (LSMD, "  if (p.nSoilLevels < 2 || p.nSoilLevels > noah::kMaxSoilLevels)",
     "  if (p.nSoilLevels < 1 || p.nSoilLevels > noah::kMaxSoilLevels)", ["hardening_thin"]),
    (NDRV, "  if (a.num_soil_layers < 2 || a.num_soil_layers > noah::kMaxSoilLevels)\n    throw Error(\"module_sf_noahdrv.F lsm:",
     "  if (a.num_soil_layers < 1 || a.num_soil_layers > noah::kMaxSoilLevels)\n    throw Error(\"module_sf_noahdrv.F lsm:",
     ["hardening_thin"]),
    (NDRV, "  if (a.num_soil_layers < 2 || a.num_soil_layers > noah::kMaxSoilLevels)\n    throw Error(\"module_sf_noah_seaice_drv.F:",
     "  if (a.num_soil_layers < 1 || a.num_soil_layers > noah::kMaxSoilLevels)\n    throw Error(\"module_sf_noah_seaice_drv.F:",
     ["hardening_thin"]),
    (NOAHH, "    if (styp < 1 || vtyp < 1 || slop < 1) {", "    if (styp < 1 || slop < 1) {", ["hardening_noah"]),
    (NOAHH, "      if (nroot < 1) { raise_fatal(kFatalNoahNoRootsCanres); return; }", "", ["hardening_noah"]),
    (NOAHH, "        if (nroot < 1) raise_fatal(kFatalNoahNoRootsTransp);", "", ["hardening_noah"]),
    (LSMD, "      if (p.isltyp(iCell) > tables.slcats)", "      if (false)", ["hardening_noah"]),
    (LSMD, "      if (!cfg.config_sfc_snowalbedo && (p.ivgtyp(iCell) < 1 || p.ivgtyp(iCell) > tables.lucats))",
     "      if (!cfg.config_sfc_snowalbedo && p.ivgtyp(iCell) > tables.lucats)", ["hardening_noah"]),
    (RAD, "  if (nlay < 4) kernel_fail(\"MCICA_SUBCOL: fewer than 4 layers", "  if (false) kernel_fail(\"MCICA_SUBCOL: fewer than 4 layers",
     ["hardening_mcica"]),
    # L1.1 / L1.2: the size stops and the prep stages' layer checks
    (SWC, "          if (radice < rb(5.0) || radice > rb(131.0))", "          if (radice < rb(5.0))", ["hardening_radius"]),
    (SWC, "          if (radice < rb(5.0) || radice > rb(140.0))", "          if (radice > rb(140.5))", ["hardening_radius"]),
    (SWC, "          if (radsno < rb(5.0) || radsno > rb(140.0))", "          if (radsno > rb(140.0))", ["hardening_radius"]),
    (LWC, "              if (radice < rb(5.0) || radice > rb(131.0))", "              if (radice > rb(140.0))", ["hardening_radius"]),
    (LWC, "              if (radice < rb(5.0) || radice > rb(140.0))", "              if (radice < rb(5.0))", ["hardening_radius"]),
    (LWC, "            if (radsno < rb(5.0) || radsno > rb(140.0))", "            if (radsno < rb(5.0))", ["hardening_radius"]),
    ("src/physics/rrtmg/rrtmg_lw_stages.hpp", "  if (nlayers < 1 || nlayers > kMcicaMaxLayers) ::cppmpas::kernel_fail(\"rrtmg_lw_prep:",
     "  if (nlayers < 1) ::cppmpas::kernel_fail(\"rrtmg_lw_prep:", ["hardening_prep"]),
    ("src/physics/rrtmg/rrtmg_sw_stages.hpp", "  if (nlayers < 1 || nlayers > kMcicaMaxLayers) ::cppmpas::kernel_fail(\"rrtmg_sw_prep:",
     "  if (nlayers < 1) ::cppmpas::kernel_fail(\"rrtmg_sw_prep:", ["hardening_prep"]),
    # M5: the LW layer limit of the port (128) not checked: the sweep arrays overrun
    (RAD, "    if (nl > rrtmg::RRTMG_LW_SWEEP_MAX) kernel_fail(", "    if (nl > rrtmg::RRTMG_LW_SWEEP_MAX + 64) kernel_fail(",
     ["hardening_lw_layers"]),
    # G5 in a kernel (the unit_backend mutants above cover the host calls)
    (V, "  if (pointCount > kMaxRbfPoints)  // both builds", "  if (pointCount > kMaxRbfPoints + 1)  // both builds",
     ["hardening_capacity"]),
]

MUTATIONS = [(p, o, n, [t for t in ts if t not in EQUIVALENT_ON_SC.get((p, n), [])]) for p, o, n, ts in MUTATIONS]


def test_status(out, t):
    """The status CTest prints on the named test's own line ("Passed", "***Failed", "***Not Run", "***Exception:
    SegFault", "Subprocess aborted***Exception:", ...), or None if the test has no such line."""
    m = re.search(rf"^\s*\d+/\d+ Test +#\d+: {re.escape(t)} \.+ *(.*?)\s+[\d.]+ sec$", out, re.M)
    return m.group(1).strip() if m else None


def killed(status):
    """A test kills the mutant only if it ran and failed. "Not Run" (a fixture setup the mutant broke, a missing
    executable, a disabled test) is a check that did not run: not a kill (CONSTITUTION.md 3.2). Nor is "Skipped" (the
    test reported that it could not run) or "Timeout" (a stalled machine looks the same as a mutant that hangs)."""
    return (status is not None and status != "Passed" and "Not Run" not in status and "Skipped" not in status
            and "Timeout" not in status)


def is_kill(rc, status, t, broken):
    """CTest failed (rc != 0), the test's own line shows a failure, and the test passed on the unmutated source."""
    return rc != 0 and killed(status) and t not in broken


def not_passing(out, tests):
    """The tests that did not pass on the unmutated source: their failure under a mutant would not show a kill."""
    return {t for t in tests if test_status(out, t) != "Passed"}


def parse_selection(sel, n):
    """The mutant indices of the command-line selection: 'k' (k .. n-1) or 'i,j,...' (two or more distinct indices).
    Anything else (an empty item, a trailing ',', a sign, an index past the list, a repeated index) is refused."""
    if re.fullmatch(r"[0-9]+", sel):
        if int(sel) >= n:
            raise SystemExit(f"mutation_check.py: first mutant {sel} is past the last one ({n - 1})")
        return list(range(int(sel), n))
    if not re.fullmatch(r"[0-9]+(,[0-9]+)+", sel):
        raise SystemExit(f"mutation_check.py: mutant selection {sel!r} is neither an index nor a list i,j,... of "
                         f"indices")
    idx = [int(i) for i in sel.split(",")]
    for i in idx:
        if i >= n:
            raise SystemExit(f"mutation_check.py: mutant {i} is past the last one ({n - 1})")
    if len(set(idx)) != len(idx):
        raise SystemExit(f"mutation_check.py: mutant selection {sel!r} repeats an index")
    return idx


# A restart run with the mesoscale_reference physics (tests/CMakeLists.txt dycore_*RGR*: mpas842-dbl-rgr-001's
# restart/ run): the restart stream's pool fields, the output alarms of a restart run, physics_init's restart branches
# (below), landuse_init_forMPAS's and lsminit's restart returns, and the convection driver's initflag on a restart.
RGR_FILES = ["diag.2026-10-12_02.00.00", "diag.2026-10-12_02.50.00", "history.2026-10-12_02.00.00",
             "history.2026-10-12_02.50.00", "restart.2026-10-12_02.10.00"]


def RGR(files=None):
    """the RGR restart tests of the given files (default all), and the all-files test"""
    return [f"dycore_RGR_restart_{f}" for f in (RGR_FILES if files is None else files)] + ["dycore_RGR_restart_all"]


# Shown once and removed, SURVIVED as equivalent mutants on RGR: physics_init's restart branches IN:216-251 and
# IN:301-314 taken on a restart (RG's checkpoint holds the values they would set: the radiation accumulators are 0
# with config_bucket_update = 'none', tlag and tyear_mean equal tmn with config_deepsoiltemp_update = false), and the
# restart initflag of the surface layer and PBL drivers (only MYNN reads it, SL:1039-1070, PB:937; physics_driver
# now passes config_do_restart to the PBL driver, PB:814).
MUTATIONS += [
    (R, "    return std::find(done.begin(), done.end(), n) != done.end() ||",
     "    return n == \"tslb\" || std::find(done.begin(), done.end(), n) != done.end() ||", RGR()),
    (RS, "      if (rv.var_struct != \"mesh\" && rv.var_struct != \"state\") continue;",
     "      if (rv.var_struct == \"diag_physics\") continue;", ["dycore_run_RGR_restart"]),
    ("src/io/mpas_streams.cpp", "    for (const char* n : {\"output\", \"diagnostics\"})", "    for (const char* n : {\"output\"})",
     ["dycore_RGR_restart_all"]),
    ("src/physics/mpas_atmphys_landuse.cpp", "  if (cfg.config_do_restart) {  // LU:226-230", "  if (false) {  // LU:226-230",
     RGR()),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "  if (!cfg.config_do_restart) {                                            // :124",
     "  if (true) {                                            // :124", RGR()),
    ("src/physics/mpas_atmphys_convection.cpp", "v.pi_p(i, k);\n    }\n  });\n\n  // CV:476-478\n  int initflag = 1;\n  if (m.config_do_restart || itimestep > 1) initflag = 0;",
     "v.pi_p(i, k);\n    }\n  });\n\n  // CV:476-478\n  int initflag = 1;\n  if (itimestep > 1) initflag = 0;", RGR()),
    # qv_init read with the restart stream (killed by the profile test only: RGR's checkpoint has qv_init = 0)
    (R, '    if ((rv.var_struct == "mesh" && n != "qv_init") || rv.var_struct == "state") continue;',
     '    if (rv.var_struct == "mesh" || rv.var_struct == "state") continue;', ["dycore_RGR_qvinit"]),
    # the restart run's 'output' alarm not reset at the start: a history file at 01:10
    ("src/io/mpas_streams.cpp", "    for (const char* n : {\"output\", \"diagnostics\"})", "    for (const char* n : {\"diagnostics\"})",
     ["dycore_RGR_restart_all"]),
    # restart_recipe_RGR: the restart namelist may differ from its forecast's in the start time, the duration and
    # config_do_restart only
    ("tests/check_restart_recipe.py", 'RESTART_ALLOWED = {"config_run_duration", "config_start_time", "config_do_restart"}',
     'RESTART_ALLOWED = {"config_run_duration", "config_do_restart"}', ["restart_recipe_RGR"]),
]

# The convection_permitting suite in cppmpas run (physics/mpas_atmphys_driver.cpp), against mpas842-dbl-rgcp-001
# (dycore_RGCP_*: the steps, the restart and history fields, the forecast's streams) and mpas842-dbl-rgcp24-001
# (dycore_RGCP24_*, label long): Thompson's n_microp sub-steps and nt_c / mu_c, the sf_mynn inputs, MYNN's initflag
# and grid length, the ni tendency of physics_get_tend, the Grell-Freitas closures, and the
# l_diags reflectivity maximum; the suite's scalars, the refused convection_permitting restart. Indices 854-865 (after main's).
DRV = "src/physics/mpas_atmphys_driver.cpp"
MUTATIONS += [
    (DRV, "    q.n_microp = r.n_microp;", "    q.n_microp = 1;", ["dycore_RGCP_step1_qr"]),
    (DRV, '    init_thompson_clouddroplets_forMPAS(nCellsSolve, cv(p.I("landmask")), p.v("nt_c"), p.v("mu_c"));',
     '    init_thompson_clouddroplets_forMPAS(nCellsSolve, cv(p.I("landmask")), p.v("mu_c"), p.v("nt_c"));',
     ["dycore_RGCP_restart_nt_c", "dycore_RGCP_restart_mu_c"]),
    (DRV, '      q.snowh = cv(p.R("snowh"));', '      q.snowh = cv(p.R("snow"));', ["dycore_RGCP_step1_qv"]),
    (DRV, "    q.config_do_restart = c.config_do_restart;  // PB:814, 821, 935",
     "    q.config_do_restart = true;  // PB:814, 821, 935", ["dycore_RGCP_step1_u", "dycore_RGCP_restart_qke"]),
    (DRV, "      CPPMPAS_C(rqsblten) CPPMPAS_C(rniblten)", '      CPPMPAS_C(rqsblten) q.rniblten = cv(p.R("rqsblten"));',
     ["dycore_RGCP_step5_ni", "dycore_RGCP_step10_ni"]),
    (DRV, "    q.config_gfconv_closure_deep = r.cfg.config_gfconv_closure_deep;", "    q.config_gfconv_closure_deep = 1;",
     ["dycore_RGCP_step1_qv", "dycore_RGCP_restart_xmb_total"]),
    (DRV, "      q.config_len_disp = c.config_len_disp;\n      q.mynn = mynn_options(c);",
     "      q.config_len_disp = 2. * c.config_len_disp;\n      q.mynn = mynn_options(c);",
     ["dycore_RGCP_history1h_hpbl", "dycore_RGCP_history2h_u"]),
    (DRV, '    q.refl10cm_max = p.v("refl10cm_max");', '    q.refl10cm_max = p.v("refl10cm_1km_max");',
     ["dycore_RGCP_streams_restart.2026-10-12_01.10.00", "dycore_RGCP_streams_all"]),
    # (nt_c read from mu_c stops the 24 h run: "Not Run", no kill; gsw from glw and closure_shallow 7 unresolved)
    (DRV, "      q.config_len_disp = c.config_len_disp;\n      q.mynn = mynn_options(c);",
     "      q.config_len_disp = 1.5 * c.config_len_disp;\n      q.mynn = mynn_options(c);",
     ["dycore_RGCP24_history.2026-10-13_00.00.00", "dycore_RGCP24_all"]),
    # the scalars of the suite (core/namelist.cpp active_scalars) and the dycore's check of them
    (NL, '  if (mynn || thompson) v.push_back("ni");', '  if (thompson) v.push_back("ni");', ["unit_namelist"]),
    ("src/core_atmosphere/atm_dycore.cpp", '  const bool suite = c.config_physics_suite == "mesoscale_reference" || cp;',
     '  const bool suite = c.config_physics_suite == "mesoscale_reference";', ["unit_dycore"]),
    ("src/physics/mpas_atmphys_control.cpp", "    if (c.config_do_restart) no(\"config_do_restart = true with convection_permitting",
     "    if (false) no(\"config_do_restart = true with convection_permitting", ["unit_namelist"]),
]

# The MYNN review's findings (tests/mynn_column, tests/sfmynn_column): MPAS_to_physics' ni_p odd-tail lane of the
# reference object code (PI:397), the kte bounds of get_pblh's and mym_length's DO WHILE loops, the index -1 of an
# inactive constituent in physics_get_tend, init_pbl not called, unset bl_mynn pool arrays, sf_mynn with one level.
# Indices 866-872 (after main's).
MUTATIONS += [
    (PIF, "    const bool tail_src = n >= 18 && (n & 1);", "    const bool tail_src = false;", ["mynn_column"]),
    (MYK, "    if (k > kte) {\n      kernel_fail(\"get_pblh:", "    if (false) {\n      kernel_fail(\"get_pblh:",
     ["mynn_column"]),
    (MYK, "    if (k > kte) {\n      kernel_fail(\"mym_length:", "    if (false) {\n      kernel_fail(\"mym_length:",
     ["mynn_column"]),
    (PTD, "  if (pbl == \"bl_mynn\" && (mp.index_qs <= 0 || mp.index_ni <= 0))",
     "  if (pbl == \"bl_mynn\" && (!mp.index_qs || !mp.index_ni))", ["mynn_column"]),
    (PBD, "  if (!(mp.mynn_const.cp > 0.) || !(mp.mynn_const.grav > 0.) || !(mp.mynn_const.r_d > 0.))",
     "  if (false)", ["mynn_column"]),
    (PBD, "      if (!q) throw Error(\"driver_pbl: the bl_mynn pool arrays are not all set\");",
     "      (void)q;", ["mynn_column"]),
    ("src/physics/mpas_atmphys_sfclayer.cpp", "  if (mynn && vp.kme < 3)", "  if (mynn && vp.kme < 2)",
     ["sfmynn_column"]),
]
# RGR24 (label long, mpas842-dbl-rgr24-001): the recipe check compares the NetCDF files by tools/mpas_compare.py (the
# init file and the 12:10 checkpoint hold the random file_id / parent_id of their run), and the long restart run's
# duration is a verified namelist value
MUTATIONS += [
    ("tests/check_restart_recipe.py", '    if p.suffix == ".nc":', '    if False and p.suffix == ".nc":',
     ["restart_recipe_RGR24"]),
    ("src/core/namelist_table.inc", "\\n1_00:00:00\\n0_11:50:00\")", "\\n1_00:00:00\")", ["dycore_run_long_RGR24"]),
]

# --- the larger meshes (RG120 x1.40962, RGV48 / RGV48L x5.30210): the variable-resolution scaling enters only where
# meshDensity != 1 (pow(1, x) = 1 on a uniform mesh), so the first two fail RGV48 and not RG120; the 4th-order
# filter's length scale fails every real-data case; the namelist copies must be the releases' files
GW, DS = "src/physics/mpas_atmphys_gwdo.cpp", "src/core_atmosphere/atm_dissipation.cpp"
MUTATIONS += [
    # the refusal of the one unverified scaling path: an odd nCells with meshDensity(nCells) != 1 (unit_init_guards)
    (A, "  return m.nCells % 2 != 0 && m.meshDensity(m.nCells) != 1.0;",
     "  return m.meshDensity(m.nCells) != 1.0;", ["unit_init_guards"]),
    (A, "      m.meshScalingDel2(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 2.0, 0.25);",
     "      m.meshScalingDel2(iEdge) = 1.0 / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / 2.0, 0.26);",
     ["initdump_RGV48_meshScalingDel2", "dycore_RGV48_steps", "dycore_RGV48_streams_all"]),
    (GW, "    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), 0.25);",
     "    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), 0.26);",
     ["dycore_RGV48_steps", "dycore_RGV48_streams_all"]),
    # (the Smagorinsky cap kmax never binds in RG120 / RGV48: a mutant of it survives, an equivalent mutant there)
    (DS, "  h_mom_eddy_visc4 = config_visc4_2dsmag * (config_len_disp * config_len_disp * config_len_disp);",
     "  h_mom_eddy_visc4 = config_visc4_2dsmag * (config_len_disp * config_len_disp);",
     ["dycore_RG120_steps", "dycore_RG120_streams_all", "dycore_RGV48_steps"]),
    ("tests/namelists/RG120/steps/namelist.atmosphere", "    config_dt = 720.0", "    config_dt = 720.5",
     ["namelist_copy_RG120", "namelist_table_current"]),
]

# --- the limited-area run (RGL, mpas842-dbl-rgl-001): the boundary module (atm_boundaries.cpp), the regional branches
# of atm_srk3 and the scalar transport, the reader's missing neighbours and the driver's lbc_in alarm
BD, DY, AS = "src/core_atmosphere/atm_boundaries.cpp", "src/core_atmosphere/atm_dycore.cpp", \
    "src/core_atmosphere/atm_advance_scalars.cpp"
RGLS = ["dycore_RGL_steps", "dycore_RGL_streams_all"]
MUTATIONS += [
    (R, "      if (v == 0 && limited_area) continue;", "      if (v == 0 && false) continue;", ["dycore_run_RGL"]),
    (BD, "  dt = dt - delta_t;", "  dt = dt + delta_t;", RGLS),
    # (shown once and replaced, equivalent mutants: the lbc_w tendency (no caller asks for the state of 'w': the
    # specified zone's w is 0, TI:7892); rw_p's tend_rw in the acoustic step's specified zone (tend_rw is 0 there,
    # TI:7948); the :5541 / :5654 bdyMaskEdge == nRelaxZone-1 terms (their edges border only cells of mask >= 4, which
    # the mono transport does not write back, :5771))
    (BD, "      rtheta_m(k, iCell) = theta(k, iCell) * rho_zz(k, iCell) * (1.0 + kRvord * scalars(index_qv, k, iCell));",
     "      rtheta_m(k, iCell) = theta(k, iCell) * rho_zz(k, iCell) * (1.0 + scalars(index_qv, k, iCell));", RGLS),
    (BD, "    read_s = (now_s / l.interval + 1) * l.interval;", "    read_s = (now_s / l.interval + 2) * l.interval;",
     ["dycore_RGL_steps"]),
    # the boundary state outside its interval stops the run (mpas_atm_get_bdy_state's check)
    (X, "        if (now_s % lbc.interval == 0) mpas_atm_update_bdy_tend(",
     "        if (now_s % (2 * lbc.interval) == 0) mpas_atm_update_bdy_tend(", ["dycore_run_RGL_streams"]),
    (DY, "rho_pp(k, iCell) = rho_pp(k, iCell) + dts * tend_rho(k, iCell);",
     "rho_pp(k, iCell) = rho_pp(k, iCell) + 0.5 * dts * tend_rho(k, iCell);", RGLS),
    # (the forecast run with this mutant stops: its comparisons are Not Run, the steps comparison is the kill)
    (DY, "                                                                       (vorticity2[k] - vorticity1[k]) * r_dv);",
     "                                                                       (vorticity2[k] + vorticity1[k]) * r_dv);",
     ["dycore_RGL_steps"]),
    (DY, "      const real rayleigh_damping_coef = laplacian_filter_coef / 5.0;",
     "      const real rayleigh_damping_coef = laplacian_filter_coef / 4.0;", RGLS),
    (DY, "      for (int k = 2; k <= nVertLevels; ++k) w(k, iCell) = 0.0;  // :7892-7893",
     "      for (int k = 3; k <= nVertLevels; ++k) w(k, iCell) = 0.0;  // :7892-7893", RGLS),
    (AS, "      if (!(m.bdyMaskCell(iCell) <= nSpecZone)) return;", "      if (!(m.bdyMaskCell(iCell) <= nRelaxZone)) return;",
     RGLS),
    (AS, "const real u_positive = m.dvEdge(iEdge) * std::fabs(u_direction + 0.5);",
     "const real u_positive = m.dvEdge(iEdge) * std::fabs(u_direction + 0.25);", RGLS),
    (AS, "    if (!(m.bdyMaskCell(iCell) <= nRelaxZone)) return;  // :4861", "    ;  // :4861", RGLS),
]

# Ordinary namelists: the free options and the explicit scheme names (namelist_free, dycore_run_RG_explicit), and
# MPAS's default configuration RGDEF (label long) and RGDT (dt 480 s, 09 UTC): config_len_disp = 0.0 takes the init
# file's nominalMinDc, and the diagnostics alarm, which rings at 12:04, next rings at 15:00
MUTATIONS += [
    (NL, "    if (resolve(v.suite, v.schemes) != have) continue;", "    if (false) continue;", ["namelist_free"]),
    (NL, "  r.sfclayer = (suite != \"none\" && sl == \"suite\")", "  r.sfclayer = true || (suite != \"none\" && sl == \"suite\")",
     ["namelist_free"]),
    (NL, "  if (x[kPbl] == \"bl_mynn\") x[kSfc] = \"sf_mynn\";", "", ["namelist_free"]),
    (NL, "    for (int i = 0; i < 9; ++i) out[kSchemes[i]] = v.schemes[i];", "",
     ["namelist_free", "dycore_run_RG_explicit"]),
    (NL, "    if (x != std::floor(x) || x > 86400.0)", "    if (x > 86400.0)", ["namelist_free"]),
    (NL, "    if (v == \"file\") return", "    if (false) return", ["namelist_free"]),
    (NL, "    if (s <= 0) return", "    if (s < 0) return", ["namelist_free"]),
    (NL, "      out[key] = v;", "      out[key] = o.deflt;", ["namelist_free", "dycore_run_RGDT"]),
    (NL, "  const auto eff = effective_values(path, false);", "  const auto eff = effective_values(path, true);",
     ["namelist_free"]),
    (A, "    cfg.config_len_disp = nominalMinDc;", "", ["dycore_run_RGDT", "dycore_run_long_RGDEF"]),
    ("src/io/mpas_streams.hpp", "      while (ring <= now) ring += interval;", "      ring = now + interval;",
     ["dycore_RGDT_all"]),
    # the file name is the start of the filename interval (RGDT's 12:04 diagnostics in diag.2026-10-12_12.00.00.nc)
    (X, "add_seconds(start, clock_s / o.interval * o.interval)", "add_seconds(start, clock_s)", ["dycore_RGDT_all"]),
]

# --- the SST, sea-ice and deep-soil updates (RGSST, mpas842-dbl-rgsst-001): physics_update_sst / _sstskin /
# _deepsoiltemp, the physics' sfcbdy alarm and the 'surface' stream read at the start of a run (and of the restart run)
US = "src/physics/mpas_atmphys_update_surface.cpp"
RGSSTS = ["dycore_RGSST_streams_all"]
MUTATIONS += [
    # (tmn enters the 10-step run's state only through the deepest soil layer: the steps comparison does not see it;
    # tmn is a field of the history and restart files)
    (US, "  constexpr real tconst = 0.6;", "  constexpr real tconst = 0.5;", RGSSTS),
    (US, "libm::pow(1. + libm::pow(con5 * q2, 0.75), 0.333);", "libm::pow(1. + libm::pow(con5 * q2, 0.75), 0.334);",
     ["dycore_RGSST_steps"]),
    (US, "    if (xice(iCell) > 0.) seaice(iCell) = 1.;", "    if (xice(iCell) >= 0.) seaice(iCell) = 1.;", RGSSTS),
    (US, "      tmn(iCell) = 271.4;", "      tmn(iCell) = 271.5;", RGSSTS),
    ("src/physics/mpas_atmphys_driver.cpp", "    r.sfcbdy_alarm.interval = interval_seconds(si);",
     "    r.sfcbdy_alarm.interval = 2 * interval_seconds(si);", RGSSTS),
    (X, "        if (surf.ringing(now_s)) {", "        if (surf.ringing(now_s) && n > 1) {",
     ["dycore_RGSST_steps", "dycore_RGSST_restart_all"]),
]

# --- mesoscale_reference overrides (RGOV, mpas842-dbl-rgov-001; RGOFF, mpas842-dbl-rgoff-001): the convection and PBL
# intervals, the bucket alarms and rollovers, and the cloud incidence of config_radt_cld_scheme = 'off'
DRV = "src/physics/mpas_atmphys_driver.cpp"
MUTATIONS += [
    # the convection every step instead of on its 30-min alarm
    (DRV, "  radt(c.config_convection_scheme, c.config_conv_interval, r.conv_alarm, r.l_conv,",
     "  radt(c.config_convection_scheme, \"none\", r.conv_alarm, r.l_conv,", ["dycore_RGOV_steps"]),
    # dt_pbl = dt instead of config_pbl_interval
    (DRV, "  alarm(c.config_pbl_interval, r.pbl_alarm, r.dt_pbl);", "  alarm(\"none\", r.pbl_alarm, r.dt_pbl);",
     ["dycore_RGOV_steps"]),
    # the rain bucket alarm without its interval argument dt: the rollover one step late
    (DRV, "    if (r.acrain_alarm.ringing(now_s + dt_s)) {", "    if (r.acrain_alarm.ringing(now_s)) {",
     ["dycore_RGOV_streams_all"]),
    # the radiation accumulators' rollover counts twice
    (DRV, "          b.count[n](iCell) = b.count[n](iCell) + 1;", "          b.count[n](iCell) = b.count[n](iCell) + 2;",
     ["dycore_RGOV_streams_all"]),
    # WSM6's rainnc rolls over twice the bucket
    (MC, "      m.rainnc(i) = m.rainnc(i) - m.config_bucket_rainnc;",
     "      m.rainnc(i) = m.rainnc(i) - 2. * m.config_bucket_rainnc;", ["dycore_RGOV_streams_all"]),
    # calc_cldincidence's threshold
    (RDRV, "      const real thresh = 1.e-06;", "      const real thresh = 1.e-05;", ["dycore_RGOFF_steps"]),
]

# --- Kain-Fritsch (cu_kain_fritsch with mesoscale_reference; RGKF, mpas842-dbl-rgkf-001, and tests/kf_column):
# KF_eta_CPS's MPAS parameters of the shared kernel, the driver's KF branches, init_convection and the GPU's selections
KF, KFC = "src/physics/cu_kf.hpp", "src/physics/mpas_atmphys_convection.cpp"
MUTATIONS += [
    # (k.es_lanes4 = false is not here: the two lane rules differ only in the ES of the KX mod 4 top levels, which no
    # column's output reads unless its cloud reaches them; it survives kf_column and RGKF)
    (KF, "        const T dxsq = area_cell.p ? area_cell(i, j) : dx * dx;", "        const T dxsq = dx * dx;",
     ["kf_column", "dycore_RGKF_steps"]),
    (KF, "                    if (flag_qs) {\n                        dqsdt_k = (qsg[k_idx] - qs0[k_idx]) / timec;",
     "                    if (flag_qs) {\n                        dqsdt_k = (qsg[k_idx] - qs0[k_idx]) / dt;", ["kf_column"]),
    (KFC, "      m.nca(i) = m.nca(i) - m.dt_dyn;", "      m.nca(i) = m.nca(i) - 0.5 * m.dt_dyn;", ["kf_column"]),
    (KFC, "    for (int iCell = 1; iCell <= nCells; ++iCell) m.nca(iCell) = -100.;",
     "    for (int iCell = 1; iCell <= nCells; ++iCell) m.nca(iCell) = 0.;", ["kf_column"]),
    (KFC, "  if (!m.config_do_restart) {  // CV:391-395", "  if (true) {  // CV:391-395",
     ["kf_column", "dycore_RGKF_restart_all"]),
    (KFC, "    for (int k = kts; k <= kte; ++k) w0avg_p(i, k) = m.w0avg(k, i);", "",
     ["kf_column", "dycore_RGKF_steps"]),
]

# --- Noah-MP (RGNMP, mpas842-dbl-rgnmp-001): MPAS's revision of CPPWRF's kernel, MPAS's init and driver, the sea ice
# and the 2-m diagnostics with sf_noahmp
NMP, NMPD = "src/physics/noahmp/noahmp_rad_therm.hpp", "src/physics/mpas_atmphys_driver_lsm_noahmp.cpp"
MUTATIONS += [
    # WRF 4.8.0's reference height above the ground instead of MPAS's max(ZeroPlaneDispSfc, HeightCanopyTop)
    (NMP, "        sel_max(energy.state.ZeroPlaneDispSfc, energy.param.HeightCanopyTop) + domain.RefHeightAboveSfc;",
     "        energy.state.ZeroPlaneDispSfc + domain.RefHeightAboveSfc;", ["dycore_RGNMP_steps"]),
    # no snow aging in daylight (MPAS: SurfaceAlbedoMod.F90:119): the snow age stays 0, Noah-MP stops in its longwave
    # budget check in the first steps, so the run itself is the kill
    (NMP, "    if (domain.MpasRevision) SnowAgingBats(noahmp);", "    if (false) SnowAgingBats(noahmp);",
     ["dycore_run_RGNMP"]),
    # WRF's top-layer thickness re-adjustment after sublimation on MPAS's path
    ("src/physics/noahmp/noahmp_water.hpp", "    if (!Mpas && (SnowIceTmp >= real(1.0e-6)) && (NumSnowLayerNeg < 0)) {",
     "    if ((SnowIceTmp >= real(1.0e-6)) && (NumSnowLayerNeg < 0)) {", ["dycore_RGNMP_streams_all"]),
    # NoahmpInitMain's land-ice snow depth with WRF's 0.005 (MPAS: NoahmpInitMainMod.F90:72, 0.01)
    (NMPD, "      snowh = snow * 0.01;", "      snowh = snow * 0.005;", ["dycore_RGNMP_steps"]),
    # Noah-MP's 2-m temperature over land replaced by the skin temperature in atmphys_sfc_diagnostics
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "        p.t2m(i) = p.t2mxy(i);", "        p.t2m(i) = p.skintemp(i);",
     ["dycore_RGNMP_streams_all"]),
]

# --- the single-change guard of Noah-MP and Kain-Fritsch (check_physics_supported): no run verifies them together, nor
# with the overrides of RGSST, RGOV and RGOFF
CTL = "src/physics/mpas_atmphys_control.cpp"
MUTATIONS += [
    (CTL, "  if (nmp || kf) {", "  if (kf) {", ["unit_namelist"]),
    (CTL, "  if (nmp && kf) no(", "  if (false) no(", ["unit_namelist"]),
]

# the harness review of ab2cbde: a comparison, a generator or a mutant run that could pass without checking anything
MUTATIONS += [
    ("tools/mpas_compare.py", "    if compared == 0:\n        out.append({\"variable\": None, \"what\": f\"{Path(ref_path).name}",
     "    if False:\n        out.append({\"variable\": None, \"what\": f\"{Path(ref_path).name}", ["compare_unit"]),
    ("tools/mpas_compare.py", "            if x.size == 0:", "            if False:", ["compare_unit"]),
    ("tools/mpas_compare.py", "            if same_file(a, b):", "            if False:", ["compare_unit"]),
    ("tools/mpas_compare.py", "    if same_file(ref, cand):", "    if False:", ["compare_unit"]),
    ("tools/gen_namelist_table.py", "            if not g or rec is not None:", "            if not g:", ["namelist_gen_errors"]),
    ("tools/gen_namelist_table.py", "    if rec is not None:\n        sys.exit(", "    if False:\n        sys.exit(",
     ["namelist_gen_errors"]),
    ("tests/mutation_check.py", "        if not tests:\n", "        if False:\n", ["mutation_check_unit"]),
    ("tests/mutation_check.py", "            if path.endswith(\".py\"):", "            if False:", ["mutation_check_unit"]),
    ("ci/plan.py", "            if not any(re.search(b, n) and not prop(by_name[n], \"FIXTURES_SETUP\") for n in chosen):",
     "            if not any(re.search(b, n) for n in chosen):", ["ci_plan_cases"]),
    ("ci/plan.py", "        elif ch == \"|\" and depth == 0:", "        elif ch == \"|\":", ["ci_plan_cases"]),
    # RGSST, RGOV and RGOFF: each set of overrides whole and alone (check_physics_supported)
    (CTL, "    if (sst && !(s1 && s2 && s3))", "    if (false)", ["unit_namelist"]),
    (CTL, "    if (ov && !(o1 && o2 && o3 && o4 && o5))", "    if (false)", ["unit_namelist"]),
    (CTL, "    if (off && !(f1 && f2 && f3 && f4 && f5 && f6))", "    if (false)", ["unit_namelist"]),
    (CTL, "    if (int(sst) + int(ov) + int(off) > 1)", "    if (int(sst) + int(off) > 1)", ["unit_namelist"]),
]

# --- the Thompson cloud fraction (cld_fraction_thompson with mesoscale_reference; RGCFT, mpas842-dbl-rgcft-001)
CF3, RDRV = "src/physics/mp_thompson_cldfra3.hpp", "src/physics/mpas_atmphys_radiation.cpp"
MUTATIONS += [
    # WRF's intended start of the water-cloud search, min(kte, k_m12C+2), instead of MPAS's min(k_m12C, k_m12C+2)
    (CF3, "  k = k_m12C < k_m12C + 2 ? k_m12C : k_m12C + 2;", "  k = k_m12C + 2 < kte ? k_m12C + 2 : kte;",
     ["dycore_RGCFT_steps"]),
    # the triple point 273.15 instead of MPAS's 273.16 in the cloud-fraction temperature
    (CF3, "      const real TC = TK - 273.16;", "      const real TC = TK - 273.15;", ["dycore_RGCFT_steps"]),
    # cal_cldfra3 on the full pressure pres_p instead of the hydrostatic pres_hyd_p (CL:217)
    (RDRV, "        P1d[k] = pres_hyd_p(i, k);", "        P1d[k] = v.pres_p(i, k);", ["dycore_RGCFT_steps"]),
    # the radiation's qc not given cal_cldfra3's added water (CF3:178)
    (RDRV, "        qcrad_p(i, k) = qc1d[k];", "", ["dycore_RGCFT_steps"]),
]
# the single-change guard of cld_fraction_thompson (check_physics_supported)
MUTATIONS += [(CTL, "  if (cft && (nmp || kf)) no(", "  if (false) no(", ["unit_namelist"])]
# --- the original MM5 surface layer (sf_monin_obukhov with mesoscale_reference; RGSFC, mpas842-dbl-rgsfc-001)
SFC = "src/physics/sf_sfclay.hpp"
MUTATIONS += [
    # no QFX >= 0 (SC:895)
    (SFC, "    qfx[i] = sel_gt(qfx[i], 0.);", "", ["dycore_RGSFC_steps"]),
    # regime 2's damped Blackadar psim with 1.2 for MPAS's 1.1 (SC:594). (The Launiainen threshold ZOL > 0.5, SC:612,
    # moved to 1.0 survives dycore_RGSFC_steps: no regime-2 point of RGSFC's first 10 steps has 0.5 < ZOL <= 1)
    (SFC, "        psim[i] = -5.0 * br[i] * gz1oz0[i] / (1.1 - 5.0 * br[i]);",
     "        psim[i] = -5.0 * br[i] * gz1oz0[i] / (1.2 - 5.0 * br[i]);", ["dycore_RGSFC_steps"]),
    # sfclayinit's tables with the scalar pow / log / atan (MPAS: libmvec lanes)
    (SFC, "    const real X = libm::mvec_pow(1 - 16. * ZOLN, 0.25);", "    const real X = libm::pow(1 - 16. * ZOLN, 0.25);",
     ["dycore_RGSFC_streams_all"]),
    # no UST >= 0.1 over land (SC:812-814)
    (SFC, "    if ((xland[i] - 1.5) < 0.) ust[i] = sel_gt(ust[i], 0.1);", "", ["dycore_RGSFC_steps"]),
]

# the single-change guard of sf_monin_obukhov (check_physics_supported)
MUTATIONS += [
    (CTL, "  if (sfc && (nmp || kf || cft)) no(", "  if (false) no(", ["unit_namelist"]),
    (CTL, "  if (nmp || kf || tdk || cft || sfc) {", "  if (nmp || kf || tdk || cft) {", ["unit_namelist"]),
]

# --- the original Tiedtke (RGTDK, mpas842-dbl-rgtdk-001): MPAS's cu_tiedtke wrapper around CPPWRF's column kernel, the
# row's icum, the -O3 exp lanes, and the single-change acceptance
TDK = "src/physics/module_cu_tiedtke.cpp"
MUTATIONS += [
    # tiecnv's conversion loop with the scalar exp in every column (MPAS's -O3: _ZGVbN2v_exp for the column pairs)
    (TDK, "delt, lane(i - its, im), row_icum,", "delt, false, row_icum,", ["tiedtke_column", "dycore_RGTDK_steps"]),
    # the column's own icum in place of the row's (cumastr_new's "if (icum == 0) return" is the row's)
    (TDK, "delt, lane(i - its, im), row_icum,", "delt, lane(i - its, im), icum1(i),", ["dycore_RGTDK_steps"]),
    # WRF's sig1 (one profile for the row) in place of MPAS's znu of every column (TK:410-416)
    (TDK, "    in.sig1[zz] = a.znu(i, k);", "    in.sig1[zz] = a.znu(1, k);", ["tiedtke_column", "dycore_RGTDK_steps"]),
    # q1b / q1bl read on the first step of a cold start (driver_convection's initflag = 1 zeroes them, TK:384-390)
    (TDK, "    if (a.itimestep == 1) {", "    if (a.itimestep == 2) {", ["tiedtke_column", "dycore_RGTDK_steps"]),
    # cu_tiedtke accepted with Noah-MP, and with the overrides of RGSST / RGOV / RGOFF
    (CTL, "  if (nmp && tdk) no(", "  if (false) no(", ["unit_namelist"]),
    (CTL, "  if (nmp || kf || tdk || cft || sfc) {", "  if (nmp || kf || cft || sfc) {", ["unit_namelist"]),
    # canonical_physics without RGTDK in the verified list
    ("src/core/namelist.cpp", '  tdk[kCu] = "cu_tiedtke";', '  tdk[kCu] = "cu_kain_fritsch";', ["namelist_free"]),
]

# --- the aerosol-aware Thompson (RGTHA, mpas842-dbl-rgtha-001): the single-change acceptance, the scalars, the
# aerosol paths of mp_thompson, the -O3 exp lanes of the aerosol initialisation and of the shortwave optics
THA_MP = "src/physics/mp_thompson.hpp"
THA_SW = "src/physics/mpas_atmphys_radiation.cpp"
MUTATIONS += [
    # mp_thompson_aerosols accepted with another single change, and with the overrides of RGSST / RGOV / RGOFF
    (CTL, "  if (tha && (nmp || kf || tdk || cft || sfc))", "  if (false)", ["unit_namelist"]),
    (CTL, "  if (tha) overrides(", "  if (false) overrides(", ["unit_namelist"]),
    # canonical_physics without RGTHA in the verified list
    ("src/core/namelist.cpp", '    tha[kMp] = "mp_thompson_aerosols";', '    tha[kMp] = "mp_thompson";', ["namelist_free"]),
    # nwfa missing from mp_thompson_aers_in's scalars
    ("src/core/namelist.cpp", '    v.push_back("nwfa");', "", ["unit_namelist"]),
    # the DeMott ice nuclei of the frozen-process IN index replaced by the 1 per Liter of mp_thompson (MT:2324-2330)
    (THA_MP, "      if (dustyIce && aero) {\n        xni = ice_demott(", "      if (false) {\n        xni = ice_demott(",
     ["dycore_RGTHA_steps"]),
    # calc_relative_humidity with the scalar exp on every level (the reference: _ZGVbN2v_exp pairs from kts)
    (THA_SW, "        const bool lane = nk > 1 && !((nk & 1) && lk == nk - 1);", "        const bool lane = false;",
     ["dycore_RGTHA_steps"]),
    # the aerosol emissions of a sub-step not added to the lowest level (MT:1213-1214)
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp",
     "        nwfa1d[kts] = nwfa1d[kts] + nwfa2d_p[i - 1] * dt_microp;", "", ["dycore_RGTHA_steps"]),
]

# --- the microphysics' effective radii in RRTMG (config_microp_re; RGRE mpas842-dbl-rgre-001, RGCPRE
# mpas842-dbl-rgcpre-001): the single-change acceptance, WSM6's and Thompson's radii, RRTMG's use of them
RE_W, RE_R = "src/physics/module_mp_wsm6.cpp", "src/physics/module_ra_rrtmg.cpp"
RE_T, RE_D = "src/physics/mp_thompson.hpp", "src/physics/mpas_atmphys_driver.cpp"
MUTATIONS += [
    # config_microp_re accepted with another single change, and with the overrides of RGSST / RGOV / RGOFF
    (CTL, '    if (nmp || kf || tdk || cft || sfc || tha) no("config_microp_re = true with another single change");',
     "", ["unit_namelist"]),
    (CTL, '    overrides(" with config_microp_re = true");', "", ["unit_namelist"]),
    # physics_run_init leaves has_reqc at 0 (MG:755)
    (RE_D, "        r.has_reqc = 1;", "        r.has_reqc = 0;", ["dycore_RGRE_steps"]),
    # WSM6's cloud-water radius 1.5/lamdac (mp_wsm6_effectRad.F90:154)
    (RE_W, "    rc = sel_max(2.51E-6, sel_min(1.5 * (1.0 / lamdac), c::re_qc_max));",
     "    rc = sel_max(2.51E-6, sel_min(1.4 * (1.0 / lamdac), c::re_qc_max));", ["dycore_RGRE_steps"]),
    # the ice path of iceflg >= 4 with the snow in it, as iceflg = 3 (LW 12135-12139)
    (RE_R, "  } else if (iceflglw >= 4) {  // LW 12136-12140\n    for (int k = kts; k <= kte; ++k) {\n      const real gicewp = w.qi1d[K(k)] * w.pdel",
     "  } else if (iceflglw >= 4) {  // LW 12136-12140\n    for (int k = kts; k <= kte; ++k) {\n      const real gicewp = (w.qi1d[K(k)] + w.qs1d[K(k)]) * w.pdel",
     ["dycore_RGRE_steps"]),
    # the snow mass factor of a radius above 130 um (LW 12146-12147, SW 10513-10514)
    (RE_R, "      snow_mass_factor = (130.0 / resnow[k - 1]) * (130.0 / resnow[k - 1]);", "",
     ["dycore_RGRE_steps"]),
    # Thompson's droplet shape parameter (MT:4856)
    (RE_T, "          inu_c = detail::i_min(15, detail::nint(1000.E6 / nc) + 2);",
     "          inu_c = detail::i_min(15, detail::nint(1000.E6 / nc) + 3);", ["dycore_RGCPRE_steps"]),
    # Thompson's snow radius 0.5*smoc/smob (MT:4909)
    (RE_T, "        re_qs = c_max(5.01E-6, c_min(0.5 * (smoc / smob), 999.E-6));",
     "        re_qs = c_max(5.01E-6, c_min(0.51 * (smoc / smob), 999.E-6));", ["dycore_RGCPRE_steps"]),
]

# --- the convection_permitting restart (RGCPR, mpas842-dbl-rgcpr-001): the acceptance, and the restart initflag of the
# MYNN surface layer and PBL drivers (SL:886, PB:821, 935), which only a convection_permitting restart reads
RGCPR = ["dycore_RGCPR_restart_all"]
MUTATIONS += [
    # a convection_permitting restart refused again
    (CTL, "    // a restart run (config_do_restart = true) is proven with RGCP24's options",
     "    if (c.config_do_restart) no(\"a restart\");\n    //", ["unit_namelist"]),
    # sf_mynn's first step of a restart run as a cold start (initflag = 1)
    ("src/physics/mpas_atmphys_sfclayer.cpp", "  if (m.config_do_restart || itimestep > 1) initflag = 0;",
     "  if (itimestep > 1) initflag = 0;", RGCPR),
    # bl_mynn's first step of a restart run as a cold start: the PBL driver without config_do_restart (initflag = 1
    # and do_restart = false, PB:821, 935; initflag = 1 alone changes nothing, BM:703 tests do_restart too)
    (DRV, "    q.config_do_restart = c.config_do_restart;  // PB:814, 821, 935",
     "    q.config_do_restart = false;  // PB:814, 821, 935", RGCPR),
]

# the convection_permitting restart with the effective radii (no reference: RGCPRE is a forecast) stays refused
MUTATIONS += [(CTL, "    if (cp && c.config_do_restart) no(\"config_do_restart = true with convection_permitting and config_microp_re",
               "    if (false) no(\"config_do_restart = true with convection_permitting and config_microp_re", ["unit_namelist"])]

# --- RGSST's, RGOV's and RGOFF's overrides with convection_permitting (RGCPSST, RGCPOV, RGCPOFF; mpas842-dbl-rgcpsst-001,
# rgcpov-001, rgcpoff-001): Thompson's rainnc bucket (precip_to_MPAS, DRV:625-629), the whole-set acceptance and the
# scheme-off combinations of the suite
MPT = "src/physics/mpas_atmphys_microphysics_thompson.cpp"
MUTATIONS += [
    # Thompson's rainnc rolls over twice the bucket
    (MPT, "      m.rainnc(i) = m.rainnc(i) - m.config_bucket_rainnc;",
     "      m.rainnc(i) = m.rainnc(i) - 2. * m.config_bucket_rainnc;", ["dycore_RGCPOV_streams_all"]),
    # Thompson's i_rainnc not counted
    (MPT, "      m.i_rainnc(i) = m.i_rainnc(i) + 1;", "      m.i_rainnc(i) = m.i_rainnc(i);", ["dycore_RGCPOV_streams_all"]),
    # the scheme-off selectors refused with convection_permitting again
    (CTL, "    if (v == off) return;", "    if (!cp && v == off) return;", ["unit_namelist"]),
    # RGCPOFF's set needs config_ysu_pblmix (YSU's only) as RGOFF's does
    (CTL, "f6 = cp || c.config_ysu_pblmix;", "f6 = c.config_ysu_pblmix;", ["unit_namelist"]),
    # convection_permitting's scheme-off combinations left out of canonical_physics
    ("src/core/namelist.cpp", '  for (const char* suite : {"mesoscale_reference", "convection_permitting"})',
     '  for (const char* suite : {"mesoscale_reference"})', ["namelist_free"]),
]

# --- the convection_permitting restart with the effective radii (RGCPRRE, mpas842-dbl-rgcprre-001): the acceptance,
# and the checkpoint's radii (restart stream, Registry.xml:696-698) in the first radiation step after the restart
# (RL:416-428, RS:497-509)
MUTATIONS += [
    # the convection_permitting restart with config_microp_re refused again
    (CTL, '    overrides(" with config_microp_re = true");\n  }',
     '    overrides(" with config_microp_re = true");\n    if (cp && c.config_do_restart) no("a restart");\n  }',
     ["unit_namelist"]),
    # re_cloud not read from the checkpoint (the first radiation step after the restart sees zeros)
    ("src/io/mpas_reader.cpp", "    return std::find(done.begin(), done.end(), n) != done.end() ||",
     "    return n == \"re_cloud\" || std::find(done.begin(), done.end(), n) != done.end() ||",
     ["dycore_RGCPRRE_restart_all"]),
]

# --- the limited-area restart (RGLR, mpas842-dbl-rglr-001): the lbc_in stream's reference_time, its input alarm and
# record times relative to it, the restart's acceptance and the refusals (atm_boundaries.cpp, mpas_streams.cpp)
MS = "src/io/mpas_streams.cpp"
RGLRR = ["dycore_run_RGLR_restart"]
MUTATIONS += [
    # the record times without the reference time's offset
    (BD, "  const long long t = now_s + l.ref_off;\n", "  const long long t = now_s;\n", ["unit_lbc"]),
    # the record after the next one (as the stale RGL mutant of read_s did)
    (BD, "(t / l.interval + 1) * l.interval)", "(t / l.interval + 2) * l.interval)", ["unit_lbc", "dycore_RGL_steps"]),
    # the alarm at the clock start's multiples of the interval instead of the reference time's
    (BD, "  return now_s == 0 || (now_s > 0 && (now_s + l.ref_off) % l.interval == 0);",
     "  return now_s == 0 || (now_s > 0 && now_s % l.interval == 0);", ["unit_lbc"] + RGLRR),
    # reference_time ignored
    (BD, "  l.reference = s->reference_time.empty() ? start : s->reference_time;", "  l.reference = start;",
     ["unit_lbc"] + RGLRR),
    # the refusals of reference_time: after the start, off the step grid, on a cold start, empty, on other streams
    (BD, "  if (l.ref_off < 0)\n", "  if (false)\n", ["unit_lbc"]),
    (BD, "  if (l.ref_off % dt_s != 0)\n", "  if (false)\n", ["unit_lbc"]),
    (BD, "  if (!do_restart && l.ref_off != 0)\n", "  if (false)\n", ["unit_lbc"]),
    (MS, '      if (t.attrs.count("reference_time") && s.reference_time.empty())',
     '      if (false && s.reference_time.empty())', ["unit_lbc"]),
    (MS, "    if (!s.reference_time.empty() && !lbc_in)\n", "    if (!s.reference_time.empty() && false)\n", ["unit_lbc"]),
    (MS, "  if (!s.reference_time.empty())\n    throw Error(\"streams: the stream attribute reference_time (stream 'surface')",
     "  if (false)\n    throw Error(\"streams: the stream attribute reference_time (stream 'surface')", ["unit_lbc"]),
    # the suites of a limited-area restart: every suite refused (the acceptance), every suite accepted (the refusal)
    (BD, '  if (do_restart && physics_suite != "mesoscale_reference")', "  if (do_restart)", ["unit_lbc"]),
    (BD, '  if (do_restart && physics_suite != "mesoscale_reference")', "  if (false)", ["unit_lbc"]),
    # the driver refuses the limited-area restart again
    (X, "      check_lbc_restart_supported(cfg.config_do_restart, pr.cfg.config_physics_suite);",
     '      if (cfg.config_do_restart) throw Error("run: config_apply_lbcs = true with config_do_restart = true");',
     RGLRR),
    # the time stamps of the records from the clock start instead of the reference time (the file of another time)
    (BD, "  return add_seconds(l.reference, s + l.ref_off);", "  return add_seconds(l.start, s + l.ref_off);",
     RGLRR),
    # seconds_between without the March-based year
    (BD, "  if (m <= 2) --y;", "  ;", ["unit_lbc"]),
]

# OPM64: MPAS's clock (core/mpas_timekeeping.hpp): the gregorian calendar, config_start_time = 'file', config_stop_time
TK = "src/core/mpas_timekeeping.cpp"
RGLYF = ["dycore_RGLY_all"]
RGLYR = ["dycore_RGLY_restart_all"]
MUTATIONS += [
    # the 100-year exception of the leap-year rule lost (1900 a leap year)
    (TK, "      leap = false;\n      if (lyear % 400 == 0) leap = true;", "      if (lyear % 400 == 0) leap = true;",
     ["unit_dycore"]),
    # February of a leap year with 28 days (the forecast's clock goes from February 28 to March 1)
    (TK, "  return is_leap_year(year) ? mdayleap[month - 1] : mday[month - 1];", "  return mday[month - 1];",
     ["unit_dycore", "unit_init_guards"] + RGLYF),
    # the day of the year without the leap day (March 1 of 2024 day 60: the restart run's julian day after midnight)
    (TK, "  for (int k = 1; k < f[1]; ++k) doy += days_in_month(f[0], k);",
     "  for (int k = 1; k < f[1]; ++k) doy += days_in_month(1, k);", ["unit_dycore"] + RGLYR),
    # restart_timestamp: text after the time stamp accepted
    (TK, "  if (value.empty() || !blanks_after || !is_time_stamp(value))", "  if (value.empty() || !is_time_stamp(value))",
     ["unit_init_guards"]),
    # config_start_time = 'file' not read (the start time 'file' refused again)
    (A, '  if (stamp == "file") {', "  if (false) {", ["unit_init_guards"] + RGLYR),
    # 'file' refused by the namelist check again
    (NL, '    if (v == "file") return "";\n    return clock_time_error(v);', "    return clock_time_error(v);",
     ["namelist_free"] + RGLYR),
    # the physics' start time from config_start_time again ('file' on a restart)
    ("src/physics/mpas_atmphys_driver.cpp", "  r.start_time = clock_now.substr(0, 19);",
     "  r.start_time = c.config_start_time.substr(0, 19);", RGLYR),
    # a stop time that disagrees with the duration accepted
    (X, "        if (stop_time != \"none\" && seconds_between(start, stop_time) != dur)",
     "        if (false)", ["err_clock_inconsistent"]),
    # the stop time before the start accepted
    (X, "        if (dur <= 0)\n", "        if (false)\n", ["err_clock_stop_at_start"]),
    # the run's length from the stop time ignored (the forecast's 'none' duration)
    (X, "        dur = seconds_between(start, stop_time);", "        dur = 0;", RGLYF),
]

# --- the soundings (RGSND, mpas842-dbl-rgsnd-001): the stations file's refusals, the alarm, the refusals of a restart,
# of a part step and of a run without the physics suite, the zero interval (mpas_soundings.cpp, mpas_atmphys_control.cpp,
# tools/cppmpas.cpp, namelist.cpp)
SND = "src/core_atmosphere/diagnostics/mpas_soundings.cpp"
CT = "src/physics/mpas_atmphys_control.cpp"
MUTATIONS += [
    # a blank line before a station no longer refused (it falls through to "fewer than three values")
    (SND, '    if (is_blank(l)) no("a blank line before a station");\n', "", ["unit_soundings"]),
    # an 11-character station name accepted
    (SND, "    if (name.size() > 10)\n", "    if (name.size() > 11)\n", ["unit_soundings", "err_RGSND_long_name"]),
    # the alarm rings only after its time (mpas_in_ringing_envelope: threshold <= now)
    (SND, "  if (!(c.sounding_prev_ring + c.sounding_interval <= now_s)) return;",
     "  if (!(c.sounding_prev_ring + c.sounding_interval < now_s)) return;", ["unit_soundings"]),
    # every station reads cell 1's water vapour (killed by the forecast's sounding files)
    (SND, "st.scalars(index_qv, k, cell)", "st.scalars(index_qv, k, 1)", ["dycore_RGSND_soundings"]),
    # the soundings accepted in a restart run, and with an interval that is not a whole number of steps
    (CT, '    if (c.config_do_restart) no(what + " with config_do_restart = true");\n', "", ["unit_namelist"]),
    (CT, "        s % static_cast<long long>(c.config_dt) != 0)", "        s % static_cast<long long>(c.config_dt) < 0)",
     ["unit_namelist", "err_RGSND_interval"]),
    # the soundings accepted without the physics suite (no diagnostics manager there: silently no soundings)
    (X, "      if (!physics)\n        throw Error(\"run: config_sounding_interval = '\"",
     "      if (false)\n        throw Error(\"run: config_sounding_interval = '\"", ["err_sounding_no_physics"]),
    # a zero interval accepted by the namelist
    (NL, '    if (s <= 0) return "not a positive interval";', '    if (s < 0) return "not a positive interval";',
     ["namelist_free"]),
]
# the CAM radiation (cam_lw, cam_sw; physics/mpas_atmphys_radiation_cam.hpp, physics/cam): its acceptance and the
# CUDA build's refusal, the explicit spelling, the ozone pressures, the libmvec lanes, the stored absorptivities and
# the CAM alarm
CTL_CAM, DRV_CAM = "src/physics/mpas_atmphys_control.cpp", "src/physics/mpas_atmphys_radiation_cam.cpp"
LW_CAM = "src/physics/cam/cam_lw.cpp"
RGCAMT = ["dycore_RGCAM_streams_all"]
MUTATIONS += [
    (CTL_CAM, '  const bool cam = !cp && c.config_radt_lw_scheme == "cam_lw" && c.config_radt_sw_scheme == "cam_sw";',
     "  const bool cam = false;", ["unit_namelist"]),
    (CTL_CAM, '  if (c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw")\n    throw Error("physics: c',
     '  if (false)\n    throw Error("physics: c', ["unit_namelist"]),
    (NL, '    verified.push_back({"mesoscale_reference with cam_lw and cam_sw (RGCAM)", "mesoscale_reference", cam});',
     "", ["namelist_free"]),
    (DRV_CAM, "  for (int k = 1; k <= m.nOznLevels; ++k) m.pin(k) = m.pin(k) * 100.;", "", ["cam_column"] + RGCAMT),
    (DRV_CAM, "    col.lv = lane(ii - 1, ncol);", "    col.lv = false;", ["cam_column"] + RGCAMT),
    (LW_CAM, "  if (c.doabsems) {\n    radoz2();", "  if (true) {\n    radoz2();", ["cam_column"] + RGCAMT),
    ("src/physics/mpas_atmphys_driver.cpp", "      r.cam.doabsems = true;\n", "", RGCAMT),
]

# --- the 1-d ocean mixed layer (RGOML, mpas842-dbl-rgoml-001): the acceptance and its refusals
# (mpas_atmphys_control.cpp, atm_dycore.cpp), the driver's sst update (DO:138) and the init's restart branch (IN:348)
OML = "src/physics/mpas_atmphys_driver_oml.cpp"
MUTATIONS += [
    # config_oml1d refused again with mesoscale_reference
    (CTL, "  if (c.config_oml1d) {\n    if (cp) no(", "  if (c.config_oml1d) {\n    no(\"x\");\n    if (cp) no(",
     ["unit_namelist"]),
    # config_oml1d accepted with another single change
    (CTL, '        c.config_sfclayer_scheme == "sf_monin_obukhov" || c.config_lsm_scheme == "sf_noahmp" || c.config_microp_re)',
     '        false)', ["unit_namelist"]),
    # config_oml1d accepted by the dycore with the suite 'none'
    ("src/core_atmosphere/atm_dycore.cpp", "  if (c.config_oml1d && (!suite || cp)) no(", "  if (c.config_oml1d && cp) no(",
     ["unit_dycore"]),
    # sst not set to the mixed layer's temperature
    (OML, "      q.sst(iCell) = q.skintemp(iCell);  // DO:138", "      ;", ["dycore_RGOML_forecast_all"]),
    # the cold-start init on a restart too (the checkpoint's mixed layer overwritten from sst and config_oml_hml0)
    (OML, "  if (config_do_restart) return;", "  if (false) return;", ["dycore_RGOML_restart_all"]),
]

# the CAM radiation together with the ocean mixed layer (RGCAM and RGOML are each verified alone)
MUTATIONS += [
    (CTL, '    if (c.config_oml1d) no("cam_lw / cam_sw with config_oml1d = true");', "", ["unit_namelist"]),
]

# --- the incremental analysis update (RGIAU, mpas842-dbl-rgiau-001; core_atmosphere/atm_iau.cpp): the refusals of
# check_iau_supported, of check_physics_supported with the IAU and of read_iau_stream; the window's last step and the
# theta_m conversion of the increments (forecast mutants, run as mutated commits on GitHub)
IAU = "src/core_atmosphere/atm_iau.cpp"
MUTATIONS += [
    # a config_IAU_option other than 'off' and 'on' accepted (MPAS reads the file and adds nothing)
    (IAU, '  if (option != "on") no("config_IAU_option = \'" + option + "\'");\n', "", ["unit_dycore"]),
    # another window accepted
    (IAU, "  if (window != kVerifiedWindow)", "  if (false)", ["unit_dycore"]),
    # the IAU accepted with another physics suite, and on a limited-area mesh
    (IAU, '  if (physics_suite != "mesoscale_reference")\n', '  if (false)\n', ["unit_dycore"]),
    (IAU, "  if (apply_lbcs) no(", "  if (false) no(", ["unit_dycore"]),
    # the IAU accepted with convection_permitting, and with an override set
    (CT, '    if (cp) no("config_physics_suite = \'convection_permitting\'" + w);\n', "", ["unit_namelist"]),
    (CT, "    overrides(w);\n    if (c.config_microp_re) no(", "    if (c.config_microp_re) no(", ["unit_namelist"]),
    # an increment file without one of the moist increments accepted (MPAS would keep zeros with a warning)
    (IAU, '    if (!f.has_var(a)) throw Error("Error reading IAU files: " + path + " lacks " + a);\n', "",
     ["err_RGIAU_nofield"]),
    # the window one step short (itimestep < nint(window / dt)): the forecast's 36th step without increments
    (IAU, "    if (itimestep <= nsteps_iau) wgt_iau", "    if (itimestep < nsteps_iau) wgt_iau",
     ["unit_dycore", "dycore_RGIAU_streams_all"]),
    # the theta increment's tendency without the qv term of the theta_m conversion (IAU:276-277)
    (IAU, "kRvord * scalars(index_qv, k, i)) * tend_th + kRvord * theta * tend_scalars(index_qv, k, i);",
     "kRvord * scalars(index_qv, k, i)) * tend_th;", ["dycore_RGIAU_steps"]),
]

# the IAU together with the CAM radiation or the ocean mixed layer (each verified alone)
MUTATIONS += [
    (CTL, '    if (cam) no("cam_lw / cam_sw" + w);', "", ["unit_namelist"]),
    (CTL, '    if (c.config_oml1d) no("config_oml1d = true" + w);', "", ["unit_namelist"]),
]

# the CAM radiation's column blocks (physics/cam/cam_column.hpp Column::block_bytes, Arena): a block 8 bytes short of
# the Column and its arrays, refused by Arena's bound (kernel_fail) instead of a write past the block
MUTATIONS += [
    ("src/physics/cam/cam_rad.cpp", "  return (sizeof(Column) + 7) / 8 * 8 + counted.ar_.used();",
     "  return (sizeof(Column) + 7) / 8 * 8 + counted.ar_.used() - 8;", ["cam_column"]),
]

# --- the limited-area runs with convection_permitting (RGCPL, mpas842-dbl-rgcpl-001; RGCPLR, mpas842-dbl-rgcplr-001):
# the suites and schemes a limited-area run accepts (check_lbc_physics_supported) and the restart's suites
RGCPLF, RGCPLRR = ["dycore_run_RGCPL_streams"], ["dycore_run_RGCPLR_restart"]
MUTATIONS += [
    # the limited-area restart with convection_permitting refused again; every suite's restart accepted
    (BD, '  const bool verified = physics_suite == "mesoscale_reference" || physics_suite == "convection_permitting";',
     '  const bool verified = physics_suite == "mesoscale_reference";', ["unit_lbc"] + RGCPLRR),
    (BD, "  if (do_restart && !verified)\n", "  if (false)\n", ["unit_lbc"]),
    # convection_permitting refused on a limited-area mesh (the acceptance)
    (BD, '      {"convection_permitting",  // RGCPL, RGCPLR', '      {"convection_permitting_x",  // RGCPL, RGCPLR',
     ["unit_lbc"] + RGCPLF),
    # an unknown suite ('none') checked as mesoscale_reference: refused by its schemes instead of by the suite
    (BD, "  const Suite* s = nullptr;", "  const Suite* s = &suites[0];", ["unit_lbc", "err_lbc_physics_none"]),
    # scheme overrides accepted; other scalars accepted
    (BD, "    if (got != value)\n", "    if (false)\n", ["unit_lbc", "err_lbc_physics_kf"]),
    (BD, "  if (scalar_names != s->scalars)\n", "  if (false)\n", ["unit_lbc"]),
    # the driver no longer checks the physics of a limited-area run
    (X, "      check_lbc_physics_supported(pr.cfg.config_physics_suite,\n",
     "      if (false) check_lbc_physics_supported(pr.cfg.config_physics_suite,\n",
     ["err_lbc_physics_none", "err_lbc_physics_kf"]),
]

# a limited-area run with an option outside the suite's schemes (OML, effective radii, the RGSST / RGOV sets)
MUTATIONS += [
    ("src/core_atmosphere/atm_boundaries.cpp", "    if (set) throw Error(\"run: config_apply_lbcs = true with \" + name",
     "    if (false) throw Error(\"run: config_apply_lbcs = true with \" + name", ["unit_lbc"]),
]

# --- the LES models (SCLES, SCTKE: mpas842-dbl-scles-001, sctke-001; core_atmosphere/atm_dissipation_models.cpp):
# the refusals of check_les_supported, the tke scalar of the les package, Kessler's rainnc on a restart, and three
# LES statements the step files kill
LES = "src/core_atmosphere/atm_dissipation_models.cpp"
MUTATIONS += [
    # an LES model accepted with config_mix_full = true
    (LES, "  if (x.mix_full) no(", "  if (false) no(", ["unit_dycore", "err_les_mix_full"]),
    # 3d_smagorinsky accepted with config_les_surface = 'specified'
    (LES, "c.model == LES_MODEL_3D_SMAGORINSKY && c.surface == LES_SURFACE_NONE && !x.mix_scalars;",
     "c.model == LES_MODEL_3D_SMAGORINSKY && c.surface != LES_SURFACE_VARYING && !x.mix_scalars;",
     ["unit_dycore"]),
    # config_les_surface = 'varying' accepted
    (LES, "  if (c.surface != LES_SURFACE_NONE && c.surface != LES_SURFACE_SPECIFIED)\n    no(",
     "  if (c.surface == LES_INVALID_OPT)\n    no(", ["unit_dycore"]),
    # an LES model accepted without Kessler
    (LES, '  if (x.physics_suite != "none" || !x.kessler)', '  if (x.physics_suite != "none")', ["unit_dycore"]),
    # the les package's tke not among the active scalars
    (NL, '  if (c.config_les_model != "none") v.push_back("tke");', "", ["unit_namelist"]),
    # Kessler's rainnc not read from the checkpoint on a restart (killed by the restart runs' 01:00 output)
    (X, '        read_registry_field(NcFile::open_read(a.pos[0]), in.mesh, "rainnc", f.mp.rainnc);', "        ;",
     ["dycore_restart_SC_all"]),
    # tau_12_factor = 0 with an LES model (DM:686-687: twice the divergence gradient in the 2nd-order u mixing)
    ("src/core_atmosphere/atm_dissipation.cpp", "LES_MODEL_NONE) ? 1.0 : 0.0;  // DM:686-687",
     "LES_MODEL_NONE) ? 0.0 : 0.0;  // DM:686-687", ["dycore_SCLES_steps_all_10"]),
    # the tke dissipation with tke**1 (DM:430)
    (LES, "libm::pow(tke, 1.5) / diss_length;", "libm::pow(tke, 1.0) / diss_length;", ["dycore_SCTKE_steps_all_10"]),
    # the specified surface moisture flux left out of qv's lower boundary (DM:1583)
    (LES, "if (flux_bc && iScalar == index_qv) turb_vflux[1] = moisture_flux;",
     "if (flux_bc && iScalar == index_qv) turb_vflux[1] = 0.0;", ["dycore_SCTKE_steps_all_10"]),
]

# --- the single-option cases of mesoscale_reference (RGOVL*: mpas842-dbl-rgovl-001, -rgove-001; RGMPT, RGNMIC,
# RGGRN: mpas842-dbl-rgmpg-001): check_physics_supported's values and refusals, the dycore's refusal without
# mesoscale_reference, and (forecast mutants, run as mutated commits on GitHub) the exponential-random decorrelation,
# the latitude-varying decorrelation length, the microphysics above mp_top_level and the greenness alarm's interval
MUTATIONS += [
    # an overlap name MPAS does not know accepted (cldovrlp would be undefined)
    (CTL, '    if (o && !expo && ovl != "none" && ovl != "random" && ovl != "maximum")\n', "    if (false)\n",
     ["unit_namelist"]),
    # 'latitude_varying' accepted with an overlap that does not read it
    (CTL, '(c.config_radt_cld_dcorrlen != "latitude_varying" || !expo)', '(c.config_radt_cld_dcorrlen != "latitude_varying")',
     ["unit_namelist"]),
    # two single options together accepted
    (CTL, "int(o || d) + int(mpt) + int(nmi) + int(grn) > 1)", "int(o || d) + int(mpt) + int(nmi) + int(grn) > 4)",
     ["unit_namelist"]),
    # a restart accepted with an option that has no restart reference
    (CTL, "      if (c.config_do_restart && !grn) no(", "      if (false) no(", ["unit_namelist"]),
    # a single option accepted with a single scheme change
    (CTL, '      if (nmp || kf || tdk || cft || sfc || tha) no("a single scheme change of mesoscale_reference" + wo);\n', "",
     ["unit_namelist"]),
    # the options accepted by the dycore without mesoscale_reference
    ("src/core_atmosphere/atm_dycore.cpp", "  if (c.physics_option_changed && (!suite || cp))",
     "  if (c.physics_option_changed && cp)", ["unit_dycore"]),
    # the exponential-random overlap without the decorrelation of a clear layer above a cloudy one (LW 2600-2602)
    (RAD, "    if (icld == 5 && cldf_of(l) == 0.0 && cldf_of(l - 1) > 0.0) return 0.0;\n", "",
     ["radiation_column", "dycore_RGOVLX_steps"]),
    # 'latitude_varying' read as 'constant' (idcor 0: the 2500 m decorrelation length)
    (RDRV, '    else if (m.radt_cld_dcorrlen == "latitude_varying") idcor = 1;',
     '    else if (m.radt_cld_dcorrlen == "latitude_varying") idcor = 0;', ["dycore_RGOVLXL_steps"]),
    # the microphysics' ice, snow and graupel kept above mp_top_level (PI:999-1014)
    ("src/physics/mpas_atmphys_microphysics.cpp", "  if (kte > mp_top_level)  // PI:1000-1014",
     "  if (false)  // PI:1000-1014", ["dycore_RGMPT_forecast_all"]),
    # the greenness alarm every 24 h whatever config_greeness_update says
    ("src/physics/mpas_atmphys_driver.cpp", "  r.green_alarm.interval = interval_seconds(c.config_greeness_update);",
     "  r.green_alarm.interval = 86400;", ["dycore_RGGRN_forecast_all"]),
]

# --- the MYNN options (RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYD, RGMYT): the acceptance of check_physics_supported
# (each set whole, each value alone, the restart, another change) and the option branches of bl_mynn.hpp in the
# column check (tests/mynn_column's cases L, P, M, B, C, D, T against MPAS's own code)
MUTATIONS += [
    # two sets' values together accepted
    (CTL, "  bool whole = v.size() == 1;", "  bool whole = true;", ["unit_namelist"]),
    # a restart with a set other than RGMYT's accepted
    (CTL, "  if (c.config_do_restart && !(v.size() == 1 && v[0] == \"config_mynn_tkeadvect = true\"))",
     "  if (false)", ["unit_namelist"]),
    # a set with config_microp_re accepted
    (CTL, "  if (c.config_microp_re || c.config_sst_update || c.config_sstdiurn_update ||",
     "  if (c.config_sst_update || c.config_sstdiurn_update ||", ["unit_namelist"]),
    # the original mixing length (mixlength 0) runs CASE (2)
    (MYK, "  if (bl_mynn_mixlength == 0) {  // BS:880", "  if (false) {  // BS:880", ["mynn_column"]),
    # the level-3 closure keeps qdiv of the Helfand-Labraga check for elh
    (MYK, "      qdiv = 1.0;  // BS:1967", "", ["mynn_column"]),
    # cloudpdf 0 takes CASE (1)'s sigma
    (MYK, "      if (bl_mynn_cloudpdf == 0) {  // BS:2662", "      if (bl_mynn_cloudpdf == 1) {  // BS:2662",
     ["mynn_column"]),
    # the total-water split gives all condensate to the liquid
    (MYK, "        const real portion_qc = I.sqc[k] / (I.sqc[k] + I.sqi[k]);", "        const real portion_qc = 1.0;",
     ["mynn_column"]),
    # config_mynn_tkeadvect: qke not taken from qke_adv
    (MYK, "      for (int k = kts; k <= kte; ++k) qke1[k] = qke_adv1[k];", "      ;", ["mynn_column"]),
    # config_mynn_edmf_output: edmf_a not written
    (MYK, "        edmf_a(i, k) = edmf_a1[k];", "        edmf_a(i, k) = 0.;", ["mynn_column"]),
    # the top-down TKE source never runs
    (MYK, "    if (o.topdown == 1) {  // BM:862", "    if (false) {  // BM:862", ["mynn_column"]),
    # DDMF_JPL's stratocumulus branch (MPAS's unset QCn) not refused
    (MYK, "  if (cloudflg)  // BS:6034\n    kernel_fail(", "  if (false)  // BS:6034\n    kernel_fail(", ["mynn_column"]),
]

# --- several MPI ranks, phase 1 (opm65): the decomposition, the halo plan, the halo widths of atm_srk3, the writer
MUTATIONS += [
    # several ranks (core/decomp.hpp block_elements, core/halo.hpp): a halo layer of cells left in first-seen order
    ("src/core/decomp.cpp", "    std::sort(halo.begin(), halo.end());  // :604", "    ;  // :604", ["unit_decomp"]),
    # every edge / vertex of the owned cells taken as owned (no ghost part of the first halo layer)
    ("src/core/decomp.cpp", "    nArray[0] = haloStart - 1;", "    nArray[0] = n;", ["unit_decomp"]),
    # an owner sends its elements in its own order, not in the order the receiving rank lists them
    ("src/core/halo.cpp", "plan.send[e][L - 1][q].push_back(ownedLocal[lq[i - 1]]);",
     "plan.send[e][L - 1][q].insert(plan.send[e][L - 1][q].begin(), ownedLocal[lq[i - 1]]);", ["unit_decomp"]),
    # the halo widths of atm_srk3 (mpas_atm_halos.F): ru_p's layer 2 not exchanged; u's layer 3 not exchanged;
    # rtheta_pp's layer 1 instead of 2 (MPI tests: run as mutated commits on GitHub, tools/ci/ci_submit.sh)
    ("src/core_atmosphere/atm_dycore.cpp", "      halo_exchange(m, f.ru_p, Element::Edge, {2});", "      ;",
     ["mpi_dycore_MWP2_mpas_compare", "mpi_dycore_MWP2_vs_1rank"]),
    ("src/core_atmosphere/atm_dycore.cpp", "        halo_exchange(m, f.u2, Element::Edge, {3});", "        ;",
     ["mpi_dycore_MWP2_mpas_compare", "mpi_dycore_MWP2_vs_1rank"]),
    ("src/core_atmosphere/atm_dycore.cpp", "      halo_exchange(m, f.rtheta_pp, Element::Cell, {2});",
     "      halo_exchange(m, f.rtheta_pp, Element::Cell, {1});",
     ["mpi_dycore_MWP2_mpas_compare", "mpi_dycore_MWP2_vs_1rank"]),
    # the writer gathers the halo cells too (each global cell then arrives twice)
    (W, "  const int nOwned = e == Element::Cell ? m.nCellsSolve() :", "  const int nOwned = e == Element::Cell ? m.nCells :",
     ["mpi_dycore_run_MWP2"]),
    # a restart on several ranks no longer refused
    (X, '      if (cfg.config_do_restart && suite == "none") refuse(', "      if (false) refuse(", ["mpi_err_restart"]),
    # a halo layer of cells appended in descending order: MPAS's local cell numbers of the halo change
    ("src/core/decomp.cpp", "    b.cells.insert(b.cells.end(), halo.begin(), halo.end());",
     "    b.cells.insert(b.cells.end(), halo.rbegin(), halo.rend());", ["unit_decomp", "mpi_dycore_MWP2_local_order"]),
]


# --- several MPI ranks, phase 2 (the physics suite): the refusals of check_physics_supported_on_ranks and the driver,
# the exchange groups 'physics:blten' / 'physics:cuten', the reduction of physics_compatibility_check, the pool
# reader's file dimensions, the isobaric diagnostics' pressure_p exchange (MPI tests: mutated commits on GitHub)
RGP = ["mpi_dycore_RGP2_mpas_compare", "mpi_dycore_RGP4_mpas_compare"]
MUTATIONS += [
    # convection_permitting with a restart accepted on several ranks
    (CT, '  if (cp && c.config_do_restart) no(', "  if (false) no(", ["mpi_err_cp_restart"]),
    # RGOV's cadences accepted on several ranks
    (CT, '    no("RGOV\'s cadences");', "    ;", ["mpi_err_rgov"]),
    # a convection scheme other than RG's accepted on several ranks
    (CT, '  want(c.config_convection_scheme, "config_convection_scheme", cp ? "cu_grell_freitas" : "cu_ntiedtke");', "",
     ["mpi_err_rgkf"]),
    # --streams of a dycore run accepted on several ranks
    (X, 'if (suite == "none" && !a.streams.empty()) refuse(', "if (false) refuse(", ["mpi_err_streams_dycore"]),
    # 'physics:blten' without rublten; 'physics:cuten' without rucuten. The second halo layer of either group feeds
    # only rublten_Edge / rucuten_Edge / tend_u_phys of halo edges, which no stream writes (the PV diagnostics that
    # read tend_u_phys are refused): dropping layer 2 alone changes nothing observable (it survived, run 46782874576)
    (DRV, '      halo_exchange(m, p.R("rublten"), Element::Cell, {1, 2});', "", RGP),
    (DRV, '      halo_exchange(m, p.R("rucuten"), Element::Cell, {1, 2});', "", RGP),
    # var2d's maximum of this rank only (no mpas_dmpar_max_real)
    (DRV, "  maxvar2d = par::comm().max_real(maxvar2d);", "", ["mpi_physics_check_var2d"]),
    # the pool reader expects the block's cell count in the file
    (R, '      if (d == "nCells") return m.nCellsFile();', '      if (d == "nCells") return m.nCells;',
     ["mpi_dycore_RGP2_mpas_compare"]),
    # the isobaric diagnostics without the pressure_p exchange (the 3-hourly diagnostics of the 24 h forecast)
    (ISO, "  halo_exchange(m, d.pressure_p, Element::Cell, {1, 2});\n  const auto height", "  const auto height",
     ["mpi_dycore_RG24P2_all"]),
]

# --- several MPI ranks, phase 3: CAM's mxaerl over the ranks, the acceptance of CAM on several ranks, the refusal of the
# soundings with convection_permitting on several ranks (MPI tests: mutated commits on GitHub)
MUTATIONS += [
    # each rank limits the aerosol to its own maximum (no mpas_dmpar_max_int)
    ("src/physics/mpas_atmphys_radiation_cam.cpp", "  cam.tables.mxaerl = par::comm().max_int(max_mxaerl);",
     "  cam.tables.mxaerl = max_mxaerl;", ["mpi_physics_cam_mxaerl"]),
    # CAM refused on several ranks again
    (CT, '  const bool cam = c.config_radt_lw_scheme == "cam_lw" && c.config_radt_sw_scheme == "cam_sw";\n  if (!cam) {',
     "  const bool cam = false;\n  if (!cam) {", ["mpi_dycore_RGCAMP4_mpas_compare"]),
    # the soundings with convection_permitting accepted on several ranks
    (CT, '  if (cp && c.config_sounding_interval != "none") no(', "  if (false) no(", ["mpi_err_cp_soundings"]),
]

# --- several MPI ranks, phase 4: the Thompson aerosols' initial range over the ranks, the scheme values accepted on
# several ranks, the limited-area refusals (MPI tests: mutated commits on GitHub)
TH = "src/physics/mpas_atmphys_microphysics_thompson.cpp"
MUTATIONS += [
    # each rank decides on its own maximum of nwfa (no mpas_dmpar_max_real); on its own minimum of nifa
    (TH, "    mx = par::comm().max_real(mx);\n", "", ["mpi_physics_thompson_aerosols"]),
    (TH, "    mn = par::comm().min_real(mn);\n", "", ["mpi_physics_thompson_aerosols"]),
    # Kain-Fritsch refused on several ranks again
    (CT, '{"cu_ntiedtke", "cu_kain_fritsch", "cu_tiedtke", "off"}', '{"cu_ntiedtke", "cu_tiedtke", "off"}',
     ["mpi_dycore_RGKFP4_mpas_compare"]),
    # the limited-area runs accepted with convection_permitting, with a scheme change, without the physics suite
    (CT, '    if (cp) no(w + "convection_permitting");', "", ["mpi_err_lbc_cp"]),
    (CT, '      no(w + "a scheme change");', "      ;", ["mpi_err_lbc_kf"]),
    (X, '      if (cfg.config_apply_lbcs && suite == "none") refuse(', "      if (false) refuse(", ["mpi_err_lbc_none"]),
]

# --- the aerosol-aware Thompson with convection_permitting (RGCPTHA, mpas842-dbl-rgcptha-001): MYNN's mixing of nc,
# nifa and nwfa and its copies (tests/mynn_column's mp_thompson_aerosols cases), the acceptance and its refusals
MUTATIONS += [
    # MPAS_to_physics without the nc / nifa / nwfa copies of PI:413-421 (they stay 0 for MYNN)
    (PIF, "      if (aers3)\n        for (int k = kts; k <= kte; ++k) {", "      if (false)\n        for (int k = kts; k <= kte; ++k) {",
     ["mynn_column"]),
    # the qnwfa solver without the mass-flux term of its interior levels (BS:3709)
    (MYK, "      d[k] = I.qnwfa[k] + dtz[k] * rhoinv[k] * (I.s_awqnwfa[k] - I.s_awqnwfa[k + 1]) * nonloc;",
     "      d[k] = I.qnwfa[k];", ["mynn_column"]),
    # rnifablten not taken from bl_mynn_run's dqnifa1 (BM:1107-1111)
    (MYK, "      if (f_nifa) rnifablten(i, k) = mixn ? dqnifa1[k] : 0.;", "      if (f_nifa) rnifablten(i, k) = 0.;",
     ["mynn_column"]),
    # pbl_to_MPAS without rnwfablten (PB:705-718)
    (PBD, "        m.rnwfablten(k, i) = rnwfablten_p(i, k);\n", "", ["mynn_column"]),
    # physics_get_tend without the nc tendency of MYNN (TD:414-422)
    (PTD, "          tend_scalars(m.index_nc, k, i) = tend_scalars(m.index_nc, k, i) + m.rncblten(k, i) * mass(k, i);\n",
     "", ["mynn_column"]),
    # convection_permitting with mp_thompson_aerosols refused again
    (CTL, '  if (c.config_microp_scheme != "mp_thompson_aerosols")\n    want(c.config_microp_scheme',
     '  if (cp || c.config_microp_scheme != "mp_thompson_aerosols")\n    want(c.config_microp_scheme', ["unit_namelist"]),
    # RGCPTHA with the soundings accepted (RGCPSND and RGCPTHA are each verified alone)
    (CTL, '  if (tha && cp && c.config_sounding_interval != "none")', "  if (false)", ["unit_namelist"]),
    # driver_pbl with a part of nc, nifa and nwfa accepted
    (PBD, "  if (!aers && (mp.f_nc || mp.f_nifa || mp.f_nwfa))", "  if (false)", ["mynn_column"]),
]

# --- the merge of RGCPTHA with the MYNN options: RGCPTHA with a MYNN set refused. (The bl_mynn_cloudmix term of the
# nc / nwfa / nifa solvers' conditions, BS:3656, 3695, 3737, has no mutant: without cloudmix MPAS discards the solvers'
# results, Dqnc inside the cloudmix branch and the copies out under it, BM:1097-1116, so no output can show it)
MUTATIONS += [
    # RGCPTHA accepted with a MYNN set
    (CTL, '  if (c.config_microp_scheme == "mp_thompson_aerosols")\n    return all + " with config_microp_scheme',
     '  if (false)\n    return all + " with config_microp_scheme', ["unit_namelist"]),
]

# --- options accepted on one rank without an N-rank run, refused on several ranks (check_physics_supported_on_ranks;
# the mpi_err_* tests run on GitHub, unit_namelist anywhere)
MUTATIONS += [
    # the config_mynn_* options accepted on several ranks
    (CTL, '  if (const std::vector<std::string> v = mynn_changes(c); !v.empty()) no("the MYNN option " + v[0]);', "  ;",
     ["unit_namelist"]),
    # a cloud overlap, the latitude-varying decorrelation length, config_microphysics_top, config_n_microp and the
    # greenness cadence accepted on several ranks
    (CTL, '  if (c.config_radt_cld_overlap != "maximum_random")\n    no(', "  if (false)\n    no(", ["unit_namelist"]),
    (CTL, '  if (c.config_radt_cld_dcorrlen != "constant") no(', "  if (false) no(", ["unit_namelist"]),
    (CTL, '  if (c.config_microphysics_top != 45000.0) no("config_microphysics_top /= 45000");', "  ;", ["unit_namelist"]),
    (CTL, '  if (c.config_n_microp != 1) no("config_n_microp = "', '  if (false) no("config_n_microp = "', ["unit_namelist"]),
    (CTL, '  if (c.config_greeness_update != "24:00:00") no("config_greeness_update', '  if (false) no("config_greeness_update',
     ["unit_namelist"]),
    # mp_thompson_aerosols with convection_permitting (RGCPTHA) accepted on several ranks
    (CTL, '    want(c.config_microp_scheme, "config_microp_scheme", {"mp_thompson"});',
     '    want(c.config_microp_scheme, "config_microp_scheme", {"mp_thompson", "mp_thompson_aerosols"});', ["unit_namelist"]),
    # an LES model and SC's Kessler restart accepted on several ranks
    (CTL, '  if (c.config_les_model != "none") no("an LES model', '  if (false) no("an LES model', ["unit_namelist"]),
    (CTL, '    if (c.config_do_restart && c.config_microp_scheme == "mp_kessler")', "    if (false)", ["unit_namelist"]),
    # the driver does not check a run without the physics suite on several ranks
    (X, '      if (suite == "none") phys::check_physics_supported_on_ranks(pcfg', '      if (false) phys::check_physics_supported_on_ranks(pcfg',
     ["mpi_err_les", "mpi_err_sc_restart"]),
]

# --- the MPI review's findings: a block owning no edge / vertex (nEdgesSolve() = 0, no one-rank sentinel), a
# variable-resolution mesh on several ranks, the soundings with a single change, config_o3climatology = false with a
# physics suite, a partition prefix with a directory, more than 9 ranks
MUTATIONS += [
    ("src/core/mesh.hpp", "  int nEdgesSolve() const { return nEdgesOwned >= 0 ? nEdgesOwned : nEdges; }",
     "  int nEdgesSolve() const { return nEdgesOwned > 0 ? nEdgesOwned : nEdges; }", ["unit_decomp"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (m.meshDensity(iCell) != 1.0)\n      throw Error(\"dycore: a variable-resolution",
     "    if (false)\n      throw Error(\"dycore: a variable-resolution", ["unit_decomp"]),
    (CTL, "    if (nmp || kf || tdk || cft || sfc || tha || cam) no(what + ", "    if (nmp || kf || tdk || cft || tha) no(what + ",
     ["unit_namelist"]),
    (CTL, '  if (!c.config_o3climatology) no("config_o3climatology = false with a physics suite");', "  ;", ["unit_namelist"]),
    (X, "      if (prefix.find('/') != std::string::npos)\n", "      if (false)\n", ["mpi_err_partition_dir"]),
    (X, "      if (par::size() > 9)\n", "      if (par::size() > 99)\n", ["mpi_err_ranks_10"]),
]


# --- the Noah-MP options (RGNMA ... RGNMH, mpas842-dbl-rgnm{ab,cd,ef,gh}-001): the checks of noahmp_options_refused,
# MPAS's revision of the Chen97 surface functions and of the wet-bulb partition, the soil composition of soil 2 and 3
MUTATIONS += [
    # a Noah-MP run's options not checked any more
    (CTL, '  if (c.config_lsm_scheme == "sf_noahmp")\n    if (const std::string r = noahmp_options_refused(c.noahmp); !r.empty()) no(r);',
     '  if (false)\n    if (const std::string r = noahmp_options_refused(c.noahmp); !r.empty()) no(r);', ["unit_namelist"]),
    # the dynamic VIC runoff (runsrf 8) accepted
    (CTL, '  if (o.runsrf == 8) return', '  if (false) return', ["unit_namelist"]),
    # (MPAS's Chen97 PSLMS / PSLHS have no mutant: both routines set ILECH = 0, so the LECH functions never run; WRF's
    # PSLMS on RGNMA's path survived its 24 h forecast, CI 46852991307, and was dropped as equivalent)
    # WRF's warm-air limit of the wet-bulb partition (snf 5: RGNMD, RGNMH)
    ("src/physics/noahmp/noahmp_water.hpp",
     "    if (!noahmp.config.domain.MpasRevision && TemperatureAirRefHeight >= (ConstFreezePoint + real(8.0))) {",
     "    if (TemperatureAirRefHeight >= (ConstFreezePoint + real(8.0))) {", ["dycore_RGNMD_steps"]),
    # soil 2: the fourth layer's texture class from soilcl3 (RGNMA: soil 2)
    (NMPD, "        dom.SoilType(4) = nint_lround(P.soilcl4(i));", "        dom.SoilType(4) = nint_lround(P.soilcl3(i));",
     ["dycore_RGNMA_steps"]),
    # soil 3: the clay fraction read from soilcomp's sand (RGNMB: soil 3, pedo 1)
    (NMPD, "          SoilClay[k - 1] = 0.01 * P.soilcomp(nsoil + k, i);", "          SoilClay[k - 1] = 0.01 * P.soilcomp(k, i);",
     ["dycore_RGNMB_steps"]),
    # runsrf 5 run as runsrf 2 (TOPMODEL with the equilibrium water table; RGNMD: runsrf 5. The MMF decay factor itself
    # is an equivalent mutant there: with runsub 3 the water table stays at 2.5 m, so max(-2 - zwt, 0) is 0)
    ("src/physics/noahmp/noahmp_water.hpp", "  if (OptRunoffSurface == 5) RunoffSurfaceTopModelMMF(noahmp);",
     "  if (OptRunoffSurface == 5) RunoffSurfaceTopModelEqui(noahmp);", ["dycore_RGNMD_steps"]),
    # PedoTransferSR2006's bexp clamp with std::min's NaN order (a NaN bexp becomes 2.5, MPAS's 12; RGNME: soil 3)
    (NMPD, "    bexp[k] = sel_max(real(2.50), sel_lt(bexp[k], real(12.0)));",
     "    bexp[k] = sel_max(real(2.50), sel_min(bexp[k], real(12.0)));", ["dycore_RGNME_steps"]),
]

# --- the soundings only with the configurations of RGSND, RGKFSND and RGCPSND (check_soundings_configuration)
MUTATIONS += [
    # the configuration not checked: every configuration check_physics_supported accepts runs the soundings again
    (CTL, "    check_soundings_configuration(c);\n", "    ;\n", ["unit_namelist"]),
    # Kain-Fritsch accepted with convection_permitting's soundings; mp_thompson_aerosols with mesoscale_reference's
    (CTL, '    scheme(c.config_convection_scheme, "config_convection_scheme", {"cu_grell_freitas"});',
     '    scheme(c.config_convection_scheme, "config_convection_scheme", {"cu_grell_freitas", "cu_kain_fritsch"});',
     ["unit_namelist"]),
    (CTL, '    scheme(c.config_microp_scheme, "config_microp_scheme", {"mp_wsm6"});',
     '    scheme(c.config_microp_scheme, "config_microp_scheme", {"mp_wsm6", "mp_thompson_aerosols"});',
     ["unit_namelist"]),
    # the logical and the numeric options not compared
    (CTL, '    if (v != value) no(std::string(name) + (v ? " = true" : " = false"));',
     '    if (false) no(std::string(name) + (v ? " = true" : " = false"));', ["unit_namelist"]),
    (CTL, "    if (v == value) return;\n    std::ostringstream o;", "    return;\n    std::ostringstream o;",
     ["unit_namelist"]),
]

# --- several ranks: RGKFSND's soundings (check_soundings_configuration with the rank count; RGKFSND has a one-rank
# run only)
MUTATIONS += [
    # RGKFSND's soundings accepted on several ranks
    (CTL, '  if (nranks > 1 && c.config_convection_scheme == "cu_kain_fritsch")',
     '  if (nranks > 1 && c.config_convection_scheme == "cu_kain_fritschx")', ["unit_namelist", "mpi_err_rgkfsnd"]),
    # the soundings not checked again on several ranks
    (CTL, '  if (c.config_sounding_interval != "none") check_soundings_configuration(c, nranks);', "  ;",
     ["unit_namelist"]),
]

# --- several ranks: the config_noahmp_iopt_* options other than the Registry defaults (check_physics_supported_on_ranks;
# RGNMA ... RGNMH have one-rank runs only)
MUTATIONS += [
    # every config_noahmp_iopt_* value accepted on several ranks
    (CTL, '      if (x.v != x.def) no(std::string("config_noahmp_iopt_")', '      if (false) no(std::string("config_noahmp_iopt_")',
     ["unit_namelist", "mpi_err_rgnma"]),
]

# --- several MPI ranks on the device-side halo exchange (core/halo.cpp pack / unpack, the lists of every peer in one
# array per layer): each peer's part of the list (MPI tests: mutated commits on GitHub)
MUTATIONS += [
    # every peer packed from the start of the layer's list (the first peer's elements): only a rank with two or more
    # peers sends wrong values (MW's 4-rank partition; on 2 ranks a rank has one peer)
    ("src/core/halo.cpp", "        pack(a.data(), inner, plan.send_all[ie][L - 1].data() + st[p], cnt, sbuf.data() + pos);",
     "        pack(a.data(), inner, plan.send_all[ie][L - 1].data(), cnt, sbuf.data() + pos);",
     ["mpi_dycore_MWP4_mpas_compare"]),
]

# --- RGTHAG (mpas842-dbl-rgthag-001): the init's GOCART aerosols kept by init_thompson_aerosols_forMPAS (IM:169-230)
MUTATIONS += [
    # the GOCART aerosols of the init overwritten by MPAS's exponential profiles
    (THD, "    if (!(mn == 0. && mx == 0.)) {", "    if (false) {", ["dycore_RGTHAG_steps"]),
]

# --- the single scheme changes of convection_permitting (RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM; cppmpas-data
# ci/rgcpsc/README.md): each alone, not with another change, and on one rank only
MUTATIONS += [
    # two scheme changes of convection_permitting together accepted
    (CTL, "    if (n + int(tha) > 1) no(", "    if (false) no(", ["unit_namelist"]),
    # a single scheme change of convection_permitting with config_microp_re, the soundings or a MYNN option accepted
    (CTL, '      if (c.config_microp_re) no("config_microp_re = true" + w);', "      ;", ["unit_namelist"]),
    (CTL, '      if (c.config_sounding_interval != "none") no("config_sounding_interval = \'" + c.config_sounding_interval + "\'" + w);',
     "      ;", ["unit_namelist"]),
    (CTL, '      if (!mynn_changes(c).empty()) no("the MYNN option "', '      if (false) no("the MYNN option "', ["unit_namelist"]),
    # cu_ntiedtke with convection_permitting refused (RGCPNTK)
    (CTL, '                        (cp && c.config_convection_scheme == "cu_ntiedtke");', "                        false;",
     ["unit_namelist"]),
    # the CAM radiation with convection_permitting accepted on several ranks
    (CTL, '  if (cp && cam) no("config_radt_lw_scheme', '  if (false) no("config_radt_lw_scheme', ["unit_namelist"]),
    # the dycore's scheme check: cu_ntiedtke spelled out with mesoscale_reference accepted
    ("src/core_atmosphere/atm_dycore.cpp", '          !(x == &c.config_convection_scheme && cp && *x == "cu_ntiedtke") &&',
     '          !(x == &c.config_convection_scheme && *x == "cu_ntiedtke") &&', ["unit_dycore"]),
    # convection_permitting with cu_ntiedtke left out of canonical_physics
    ("src/core/namelist.cpp", '    verified.push_back({"convection_permitting with cu_ntiedtke (RGCPNTK)", "convection_permitting", ntk});',
     "", ["namelist_free"]),
]

# --- config_urban_physics = true (RGURB, mpas842-dbl-rgurb-001): its acceptance in check_physics_supported (Noah-MP
# with the Registry defaults only), the flag reaching the Noah-MP kernels, NATURAL's vegetation type for an urban
# cell (CI:130-139) and the vegetated initial state of an urban cell (IM:154-176)
MUTATIONS += [
    # config_urban_physics = true accepted with Noah
    (CTL, '    if (c.config_lsm_scheme != "sf_noahmp") no("config_urban_physics = true without',
     '    if (false) no("config_urban_physics = true without', ["unit_namelist"]),
    # config_urban_physics = true accepted with any config_noahmp_iopt_* values
    (CTL, '    if (!noahmp_iopt_defaults(c.noahmp)) no(', '    if (false) no(', ["unit_namelist"]),
    # sf_urban_physics left 0 (the option read but not passed to Noah-MP)
    ("src/physics/mpas_atmphys_driver.cpp", "  q.sf_urban_physics = c.config_urban_physics ? 1 : 0;",
     "  q.sf_urban_physics = 0;", ["dycore_RGURB_steps"]),
    # an urban cell keeps the urban vegetation type (roughness, canopy height of category 13)
    (NMPD, "          dom.VegType = tb.natural;", "          dom.VegType = tb.isurban;", ["dycore_RGURB_steps"]),
    # an urban cell's vegetation state initialised as without urban physics (zeros; lfmassxy ... in the restart files)
    (NMPD, "((P.sf_urban_physics == 0) && urbanpt_flag)", "(urbanpt_flag)", ["dycore_RGURB_streams_all"]),
]

# --- the cross-combinations of the merged acceptances (RGTHAG's GOCART init, the single scheme changes of
# convection_permitting, RGURB's urban physics): each refused with what no run verifies it with
MUTATIONS += [
    # the init's GOCART aerosols accepted with convection_permitting (one rank)
    (X, '        (pr.cfg.config_physics_suite != "mesoscale_reference" || par::size() > 1)) {',
     "        (par::size() > 1)) {", ["err_RGTHAG_cp"]),
    # the init's GOCART aerosols accepted on several ranks
    (X, '        (pr.cfg.config_physics_suite != "mesoscale_reference" || par::size() > 1)) {',
     '        (pr.cfg.config_physics_suite != "mesoscale_reference")) {', ["mpi_physics_thompson_aerosols"]),
    # urban physics accepted with convection_permitting's Noah-MP
    (CTL, '    if (cp) no("config_urban_physics = true with convection_permitting");', "    ;", ["unit_namelist"]),
    # Noah-MP with convection_permitting accepted with RGNMA ... RGNMH's config_noahmp_iopt_* values
    (CTL, "      if (nmp && !noahmp_iopt_defaults(c.noahmp)) no(", "      if (false) no(", ["unit_namelist"]),
    # urban physics accepted on several ranks
    (CTL, '  if (c.config_urban_physics) no("config_urban_physics = true");', "  ;", ["unit_namelist", "mpi_err_rgurb"]),
    # urban physics accepted without a physics suite
    ("src/core_atmosphere/atm_dycore.cpp", "  if (c.config_urban_physics && !suite) no(", "  if (false) no(", ["unit_dycore"]),
]

# --- UGWP (RGUGWP, mpas842-dbl-rgugwp-001; RGNGW, mpas842-dbl-rgngw-001): the refusals of the NGW without the
# diagnostics, of another config_knob_ugwp_tauamp and of other options than RG24's (mpas_atmphys_control.cpp); the
# orographic drag (bl_ugwp.hpp), the NGW (ugwp_ngw.hpp, mpas_atmphys_driver_ugwp.cpp), the diagnostics and the
# ugwp_oro_data_in stream (mpas_streams.cpp)
UGW = "src/physics/mpas_atmphys_driver_ugwp.cpp"
MUTATIONS += [
    # the NGW without the diagnostics (and the diagnostics without the NGW) accepted
    (CT, "    if (ugwp && c.config_ngw_scheme != c.config_ugwp_diags)", "    if (false)",
     ["unit_namelist", "err_ugwp_ngw_no_diags"]),
    # another config_knob_ugwp_tauamp accepted
    (CT, '    if (c.config_knob_ugwp_tauamp != 0.13e-3) no("config_knob_ugwp_tauamp /= 0.13e-3");', "",
     ["unit_namelist"]),
    # bl_ugwp_gwdo with other schemes and options than RG24's accepted
    (CT, '    if (ugwp && (c.config_microp_scheme != "mp_wsm6" ||', '    if (false && (c.config_microp_scheme != "mp_wsm6" ||',
     ["unit_namelist"]),
    # the form drag's e-folding cut-off (UG:770) ten times higher
    ("src/physics/bl_ugwp.hpp", "        if (za[k] / H_efold > T(4.)) break;", "        if (za[k] / H_efold > T(40.)) break;",
     ["dycore_RGUGWP_steps", "dycore_RGUGWP_forecast_all"]),
    # the zgrow of CS:288-333 from the scalar exp on every level (no 2-lane libmvec exp)
    ("src/physics/ugwp_ngw.hpp",
     "    const double zgrow = vector_lane(jk - km1, nloop) ? libm::mvec_exp(zmetk) : libm::exp(zmetk);\n    const double ritur = bn2[jk] / shr2;\n    const double kamp",
     "    const double zgrow = libm::exp(zmetk);\n    const double ritur = bn2[jk] / shr2;\n    const double kamp",
     ["dycore_RGNGW_steps", "dycore_RGNGW_forecast_all"]),
    # the NGW's heating not added to rthblten (NG:222-224)
    (UGW, "        rthblten_p(i, k) = rthblten_p(i, k) + c.pdtdt[k] / c.prslk[k];", "        rthblten_p(i, k) = rthblten_p(i, k);",
     ["dycore_RGNGW_steps", "dycore_RGNGW_forecast_all"]),
    # dusfc_ls written from dvsfc_ls's slot (the diag_ugwp stream)
    (UGW, "      m.dusfc_ls(i) = dsfc_p(i, 1);", "      m.dusfc_ls(i) = dsfc_p(i, 2);", ["dycore_RGNGW_forecast_all"]),
    # the ugwp_oro_data_in stream refused by the stream setup again
    ("src/io/mpas_streams.cpp", '((s.name == "ugwp_oro_data_in" && s.packages == "ugwp_orog_stream") ||',
     '((s.name == "ugwp_oro_data_in_" && s.packages == "ugwp_orog_stream") ||', ["dycore_RGUGWP_forecast_all"]),
    # the namelist's value table accepts another config_knob_ugwp_tauamp (the run's first refusal of it)
    ("src/core/namelist_table.inc", 'CPPMPAS_NML_OPTION("physics", "config_knob_ugwp_tauamp", "real", "0.00013", "0.00013")',
     'CPPMPAS_NML_OPTION("physics", "config_knob_ugwp_tauamp", "real", "0.00013", "0.00013\\n0.0002")', ["err_ugwp_tauamp"]),
]

# --- UGWP merged into main: bl_ugwp_gwdo refused with the single changes main accepts beside RG24's options
# (mpas_atmphys_control.cpp check_physics_supported)
MUTATIONS += [
    # the CAM radiation accepted with bl_ugwp_gwdo
    (CT, '      if (c.config_radt_lw_scheme != "rrtmg_lw" || c.config_radt_sw_scheme != "rrtmg_sw")\n        no("config_radt_lw_scheme',
     '      if (false)\n        no("config_radt_lw_scheme', ["unit_namelist"]),
    # the IAU accepted with bl_ugwp_gwdo
    (CT, '      if (c.config_IAU_option != "off") no("config_IAU_option = \'" + c.config_IAU_option + "\'" + w);\n      if (c.config_radt_cld_overlap',
     '      if (c.config_radt_cld_overlap', ["unit_namelist"]),
    # the cloud overlap, config_microphysics_top, config_n_microp and greenness changes accepted with bl_ugwp_gwdo
    (CT, '      if (c.config_radt_cld_overlap != "maximum_random" || c.config_radt_cld_dcorrlen != "constant" ||\n          c.config_microphysics_top != 45000. ||',
     '      if (false) if (c.config_radt_cld_overlap != "maximum_random" || c.config_radt_cld_dcorrlen != "constant" ||\n          c.config_microphysics_top != 45000. ||', ["unit_namelist"]),
    # the config_mynn_* options accepted with bl_ugwp_gwdo
    (CT, '      if (const std::vector<std::string> v = mynn_changes(c); !v.empty()) no("the MYNN option " + v[0] + w);',
     '', ["unit_namelist"]),
]

# --- the refusal audit of the configuration checks: options MPAS reads only for a scheme the run does not use, RGOV's
# bucket sizes in its set, the Noah-MP sets, the physics options without a physics suite, the dycore option sets and
# the LES surface values (mpas_atmphys_control.cpp, atm_dycore.cpp, atm_dissipation_models.cpp, tools/cppmpas.cpp)
MUTATIONS += [
    # the config_mynn_* options accepted without the MYNN PBL
    (CT, '  if (c.config_pbl_scheme != "bl_mynn")\n    if (const std::vector<std::string> v = mynn_changes(c); !v.empty())',
     '  if (false)\n    if (const std::vector<std::string> v = mynn_changes(c); !v.empty())', ["unit_namelist"]),
    # the config_noahmp_iopt_* options accepted without Noah-MP
    (CT, '  if (c.config_lsm_scheme != "sf_noahmp" && !noahmp_iopt_defaults(c.noahmp))',
     '  if (false && !noahmp_iopt_defaults(c.noahmp))', ["unit_namelist"]),
    # RGOV's bucket sizes not a part of its set (accepted alone)
    (CT, '    if ((ov || b1 || b2 || b3) && !(ov && b1 && b2 && b3))', '    if (false)', ["unit_namelist"]),
    # config_ysu_pblmix accepted without YSU
    (CT, '  if (c.config_ysu_pblmix && c.config_pbl_scheme != "bl_ysu")', '  if (false && c.config_pbl_scheme != "bl_ysu")',
     ["unit_namelist"]),
    # the physics options not checked without a physics suite
    (CT, '    check_physics_options_without_suite(c);\n    return;', '    return;', ["unit_namelist", "err_none_o3"]),
    # the run does not check them without a physics suite
    ("tools/cppmpas.cpp", '    if (!physics) phys::check_physics_supported(pr.cfg);\n', '', ["err_none_o3"]),
    # any combination of the dycore options accepted
    ("src/core_atmosphere/atm_dycore.cpp", '    if (set != want)\n', '    if (false)\n', ["unit_dycore", "err_none_dycore_set"]),
    # JW's restart accepted
    ("src/core_atmosphere/atm_dycore.cpp", '    if (set == "JW" && c.config_do_restart)', '    if (false && c.config_do_restart)',
     ["unit_dycore"]),
    # the LES surface options accepted without an LES model
    ("src/core_atmosphere/atm_dissipation_models.cpp",
     "      no(\"config_les_surface or a config_surface_* value other than its default with config_les_model = 'none'\");",
     "      ;", ["unit_dycore"]),
    # any surface values accepted with an LES model
    ("src/core_atmosphere/atm_dissipation_models.cpp", '  if (!surface_values)\n', '  if (false)\n', ["unit_dycore"]),
    # any combination of the Noah-MP values accepted
    (CT, '  if (changed <= 1) return "";', '  if (true) return "";', ["unit_namelist"]),
]

# --- the PBL / surface-layer pairs no suite runs (RGCPYSU, RGCPYSO, RGMYNN; cppmpas-data ci/rgpbl/README.md): each
# alone, with the sfclayer package, and only the pairs MPAS ties (mpas_atmphys_control.F:292-310)
MUTATIONS += [
    # a pair with another scheme change accepted
    (CTL, '      no("another scheme change" + w);', "      ;", ["unit_namelist"]),
    # a pair with config_microp_re accepted
    (CTL, '    if (c.config_microp_re) no("config_microp_re = true" + w);\n    if (c.config_oml1d) no(std::string(',
     '    if (c.config_oml1d) no(std::string(', ["unit_namelist"]),
    # a pair with a cloud overlap, config_microphysics_top, config_n_microp or greenness change accepted
    (CTL, '      no("a cloud overlap, config_microphysics_top, config_n_microp or config_greeness_update change" + w);\n    if (c.config_do_DAcycling)',
     '      ;\n    if (c.config_do_DAcycling)', ["unit_namelist"]),
    # bl_mynn with mesoscale_reference and the sfclayer package off accepted
    (CTL, '    if (c.config_sfclayer_scheme_namelist == "off")\n      no("config_sfclayer_scheme = \'off\' with config_pbl_scheme = \'bl_mynn\'',
     '    if (false)\n      no("config_sfclayer_scheme = \'off\' with config_pbl_scheme = \'bl_mynn\'', ["unit_namelist"]),
    # bl_ysu with convection_permitting and another surface layer than an MM5 one accepted
    (CTL, '    if (c.config_sfclayer_scheme != "sf_monin_obukhov")\n      want(c.config_sfclayer_scheme, "config_sfclayer_scheme", "sf_monin_obukhov_rev");',
     '    if (false)\n      want(c.config_sfclayer_scheme, "config_sfclayer_scheme", "sf_monin_obukhov_rev");', ["unit_namelist"]),
    # the dycore's scheme check: bl_ysu spelled out with mesoscale_reference accepted
    ("src/core_atmosphere/atm_dycore.cpp", '          !(x == &c.config_pbl_scheme && *x == (cp ? "bl_ysu" : "bl_mynn")) &&',
     '          !(x == &c.config_pbl_scheme && (*x == "bl_ysu" || *x == "bl_mynn")) &&', ["unit_dycore"]),
    # the dycore's scalars: RGMYNN's ni left out
    ("src/core_atmosphere/atm_dycore.cpp", '  const bool mynn_mr = suite && !cp && c.config_pbl_scheme == "bl_mynn";',
     '  const bool mynn_mr = false;', ["unit_dycore"]),
    # convection_permitting with bl_ysu and sf_monin_obukhov left out of canonical_physics
    ("src/core/namelist.cpp", '    verified.push_back({"convection_permitting with bl_ysu and sf_monin_obukhov (RGCPYSO)", "convection_permitting", yso});',
     "", ["namelist_free"]),
]

# --- one scheme off (RGXLW, RGXMP, RGXLSM, RGCPXLW, RGCPXMP, RGCPXLSM) and MYNN closure 2.0 (RGMY2)
MUTATIONS += [
    # two schemes off together accepted
    (CT, '  if (n_x > 1)\n    no("two of config_radt_lw_scheme', '  if (false)\n    no("two of config_radt_lw_scheme',
     ["unit_namelist"]),
    # a restart with one scheme off accepted
    (CT, '    if (c.config_do_restart) no("config_do_restart = true" + w);\n    if (cu_other || cam',
     '    if (cu_other || cam', ["unit_namelist"]),
    # an override set with one scheme off accepted
    (CT, '    if (c.config_microp_re) no("config_microp_re = true" + w);\n    overrides(w);',
     '    if (c.config_microp_re) no("config_microp_re = true" + w);', ["unit_namelist"]),
    # closure 2.0 not a verified MYNN set
    (CT, '      {"config_mynn_closure = 2.0"}};', '      {"config_mynn_closure = 2.25"}};', ["unit_namelist"]),
    # the microphysics off: the inactive qs read as 0 instead of MPAS's out-of-bounds element (PI:316-321)
    ("src/physics/mpas_atmphys_interface.cpp", '      return at >= 0 ? m.scalars.data()[at] : real(0);',
     '      return real(0);', ["dycore_RGXMP_steps"]),
    # the microphysics off: rainncv taken from the pools without its package
    (DRV, '      p.packages.on.count("mp_thompson_aers_in") || p.packages.on.count("mp_wsm6_in"))\n    q.rainncv = p.v("rainncv");',
     '      true)\n    q.rainncv = p.v("rainncv");', ["dycore_RGXMP_steps"]),
    # the longwave radiation off left out of canonical_physics
    ("src/core/namelist.cpp", '    for (int i : {kLw, kMp, 8}) {', '    for (int i : {kMp, 8}) {', ["dycore_RGXLW_steps"]),
    # the microphysics off with mesoscale_reference: qr taken for an active scalar
    ("src/core_atmosphere/atm_dycore.cpp", '                                                : std::vector<std::string>{"qv", "qc", "qi"})',
     '                                                : std::vector<std::string>{"qv", "qc", "qr", "qi"})', ["dycore_RGXMP_steps"]),
]


# --- strict MYNN and Noah-MP sets (each set only whole, as its reference ran it) and the microphysics off on the
# references' mesh only (mpas_atmphys_control.cpp, atm_dycore.cpp); 1072 and 1194 are the old forms of the first four
MUTATIONS += [
    # any combination of verified MYNN values accepted
    (CT, '  bool whole = false;\n  for (const auto& set : mynn_sets())', '  bool whole = true;\n  for (const auto& set : mynn_sets())',
     ["unit_namelist"]),
    # one value of a MYNN set accepted alone
    (CT, '  bool whole = false;\n  for (const auto& set : mynn_sets())',
     '  bool whole = v.size() == 1;\n  for (const auto& set : mynn_sets())', ["unit_namelist"]),
    # one value of a Noah-MP set accepted alone
    (CT, '  if (changed == 0) return "";  // the Registry defaults (RGNMP)', '  if (changed <= 1) return "";', ["unit_namelist"]),
    # any combination of the Noah-MP values accepted
    (CT, '  if (changed == 0) return "";  // the Registry defaults (RGNMP)', '  if (true) return "";', ["unit_namelist"]),
    # the microphysics off accepted on any mesh
    ("src/core_atmosphere/atm_dycore.cpp", '  if (xmp && (m.nCells != 10242 || m.nVertLevels != 55))', '  if (false)',
     ["unit_dycore"]),
]

# the device memory of ranks that share a GPU (core/gpu_budget.hpp: unit_gpu_budget) and the column work buffer's
# storage of the kernels with large frames, run on the CPU under CPPMPAS_COLUMN_BUDGET_MIB (core/column_work.hpp
# column_store_for: the host buffer, chunked launches; dycore_RG_budget against rg-004's forecast and the report)
GB, CW, BK = "src/core/gpu_budget.hpp", "src/core/column_work.hpp", "src/core/backend.cpp"
MUTATIONS += [
    # every node rank counted on every device
    (GB, "  return (local_size - 1 - dev) / ndev + 1;", "  return local_size;", ["unit_gpu_budget"]),
    # the column work buffer of several ranks not held to half the share
    (GB, "  if (n > 1 && want > share / 2) want = share / 2 / min_bytes * min_bytes;", "", ["unit_gpu_budget"]),
    # the managed cache of several ranks freed at 90% of the whole device
    (GB, "constexpr std::size_t cache_limit(std::size_t total, int n) { return device_share(total, n) / 10 * 9; }",
     "constexpr std::size_t cache_limit(std::size_t total, int n) { return device_share(total, 1) / 10 * 9; }",
     ["unit_gpu_budget"]),
    # any stack reservation accepted for several ranks
    (GB, "  return threads == 0 || frame <= device_share(total, n) / threads;", "  return true;", ["unit_gpu_budget"]),
    # the buffer storage only under a budget (not for ranks that share a device)
    (GB, "constexpr bool store_in_buffer(int n, std::size_t forced) { return n > 1 || forced > 0; }",
     "constexpr bool store_in_buffer(int n, std::size_t forced) { return (void)n, forced > 0; }", ["unit_gpu_budget"]),
    # WSM6's column bytes one level array short: the host buffer's cursor refuses the column (kernel_fail)
    ("src/physics/module_mp_wsm6.cpp", "constexpr std::size_t kWsm6Bytes = 11 * column_bytes<real>",
     "constexpr std::size_t kWsm6Bytes = 10 * column_bytes<real>", ["dycore_RG_budget"]),
    # mp_wsm6_run's loop takes new bytes in every pass (no reset): the second pass runs past the column's bytes
    ("src/physics/mp_wsm6.hpp", "            CPPMPAS_COLUMN_RESET(wsm6_loop_)\n", "", ["dycore_RG_budget"]),
    # the host buffer's launches leave out a last chunk smaller than the others
    (CW, "    for (long c0 = first; c0 <= long(last); c0 += long(cols)) {\n      const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);\n      const ColumnWork w{buf, bpc, int(c0)};",
     "    for (long c0 = first; c0 + long(cols) - 1 <= long(last); c0 += long(cols)) {\n      const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);\n      const ColumnWork w{buf, bpc, int(c0)};",
     ["dycore_RG_budget"]),
    # a call in several launches not counted as chunked (the report)
    (BK, "  if (launches > 1) ++g_column_stats.chunked;", "  if (launches > 1000000) ++g_column_stats.chunked;",
     ["dycore_RG_budget"]),
    # the host buffer sized without the budget
    (BK, "  const std::size_t want = gpu::column_buffer_bytes(bytes, min_bytes, 0, 0, 1, column_budget_bytes());",
     "  const std::size_t want = gpu::column_buffer_bytes(bytes, min_bytes, 0, 0, 1, 0);", ["dycore_RG_budget"]),
    # mutant 540 on the call of the buffer storage: WSM6's libmvec lanes of a one-column loop for every column
    ("src/physics/module_mp_wsm6.cpp", "        i - its, ite - its + 1, cppmpas_cw_);", "        i - its, 1, cppmpas_cw_);",
     ["wsm6_column"]),
]

# --- the review of the 1.0 candidate: xtime_s modulo one day and CAM past one day, the rank counts and the GPU build's
# N-rank configurations, the output files of a run, the 'surface' record window, the 'invariant' stream, the dycore
# check before atm_core_init, the variable-resolution mesh and New Tiedtke's dx, the epssm transition, Thompson's 1 km
# reflectivity, Noah's leafless vegetated point
MUTATIONS += [
    # xtime_s the seconds since the start (no modulo one day)
    (X, "        const long long xtime_s = now_s % 86400;", "        const long long xtime_s = now_s;", ["dycore_RGXT_all"]),
    # CAM accepted past one day
    (X, "        (a.steps - 1) * static_cast<long long>(dcfg.config_dt) >= 86400)",
     "        (a.steps - 1) * static_cast<long long>(dcfg.config_dt) >= 864000)", ["err_cam_past_day"]),
    # any rank count up to 9 accepted again
    (X, "      if (par::size() != 2 && par::size() != 4)\n", "      if (par::size() > 9)\n", ["mpi_err_ranks_3"]),
    # on 2 ranks every configuration of 4 ranks accepted
    (CT, "  if (nranks == 2) {\n    if (cp) no(", "  if (false) {\n    if (cp) no(", ["unit_namelist"]),
    # the GPU build's N-rank configurations unchecked
    (CT, "  if (gpu) {\n    const std::string g = where", "  if (false) {\n    const std::string g = where", ["unit_namelist"]),
    # a file name that two writes give accepted
    (X, "            if (const auto [it, fresh] = given.emplace(name, o.spec.name); !fresh)",
     "            if (const auto [it, fresh] = given.emplace(name, o.spec.name); false && !fresh)", ["err_streams_one_name"]),
    # an existing output file overwritten
    (X, "            if (par::comm().max_int(par::root() && std::filesystem::exists(path) ? 1 : 0) != 0) {",
     "            if (par::comm().max_int(0) != 0) {", ["streams_clobber_never"]),
    # the 'surface' record search without MPAS's 10000-day window
    (MS, "  long long best = kWindow;", "  long long best = 2 * kWindow;", ["unit_lbc"]),
    # a stream 'invariant' at initial_only accepted
    (MS, '    if (s.name == "invariant" && s.input_interval == "initial_only")', "    if (false)", ["unit_lbc"]),
    # the dycore check only after atm_core_init
    (X, "    check_dycore_supported(read_dycore_config(a.namelist, cfg), in.mesh, in.state);\n", "\n",
     ["err_dycore_before_init"]),
    # every scheme accepted on a variable-resolution mesh
    (CT, "  if (variable_resolution) {", "  if (false) {", ["unit_namelist"]),
    # the driver sees no variable-resolution mesh
    (X, "        if (in.mesh.meshDensity(iCell) != 1.0) varres = 1;", "        if (false) varres = 1;", ["err_varres_cft"]),
    # New Tiedtke accepted with dx below 15 km
    (CT, "  if (c.config_convection_scheme == \"cu_ntiedtke\" && min_dx < 15000.0 * (1.0 + 1.e-9))",
     "  if (c.config_convection_scheme == \"cu_ntiedtke\" && min_dx < 1500.0)", ["unit_namelist"]),
    # a level at or above the epssm transition's top accepted
    ("src/core_atmosphere/atm_init.cpp", "      if (h >= transition_upper_bound)\n        throw Error(\"atm_compute_damping_coefs: a level at",
     "      if (false)\n        throw Error(\"atm_compute_damping_coefs: a level at", ["unit_init_guards"]),
    # Thompson's 1 km reflectivity reads past the column
    (TH, '      if (kp >= kte) kernel_fail("refl10cm_1km: no level midpoint at or above 1 km AGL (MPAS reads zp(kte+1))");',
     "      ;", ["hardening_thompson_1km"]),
    # Noah's leafless vegetated point runs with PC = 0
    ("src/physics/sf_noah.hpp",
     "    if (cur_shdfac > real(0.0) && !(cur_xlai > real(0.0))) { raise_fatal(kFatalNoahNoLeavesPc); return; }", "",
     ["hardening_noah"]),
    # mutant 398 with sel_min (atm_dissipation.cpp's min(invDvEdge, 4*invDcEdge) through core/minmax.hpp)
    ("src/core_atmosphere/atm_dissipation.cpp",
     "      const real r_dv = u_mix_scale * sel_min(m.invDvEdge(iEdge), 4 * m.invDcEdge(iEdge));",
     "      const real r_dv = u_mix_scale * sel_min(m.invDvEdge(iEdge), 1 * m.invDcEdge(iEdge));",
     ['dycore_JW_step1_u', 'dycore_JW_step1_w', 'dycore_JW_step1_rho_zz', 'dycore_JW_step1_theta_m', 'dycore_JW_step1_rho',
      'dycore_JW_step1_theta', 'dycore_JW_step1_pressure_p']),
]

# --- FP32 (the single-precision build, tests/fp32.cmake): appended after the FP64 1.0 mutants in merge order (1244 ..;
# on the FP32 branches they were 1184 .., their commit messages name those indices)
MUTATIONS += [
    # the FP32 build (tests/fp32.cmake): the 4-lane rules read from the single-precision executable, the host libm
    # independence, the double-rounding check and the refusal of the physics suites
    ("src/core_atmosphere/atm_dycore.cpp", "      const bool vector = libm::mvec_lane(k - 1, nVertLevels);",
     "      const bool vector = false;", ["fp32_dycore_MW_mpas_compare"]),
    (A, "lane(k, nVertLevels >= 33 && libm::mvec_lane(k - 1, nVertLevels));",
     "lane(k, nVertLevels >= 71 && libm::mvec_lane(k - 1, nVertLevels));", ["fp32_dycore_MW_mpas_compare", "fp32_initdump_MW_all"]),
    (A, "        if (libm::mvec_lane(i - 1, cnt)) {", "        if (false) {", ["fp32_initdump_JW_all"]),
    ("CMakeLists.txt", "  add_executable(cppmpas_fp32_cli tools/cppmpas.cpp src/core/glibc_mathf_host.cpp)",
     "  add_executable(cppmpas_fp32_cli tools/cppmpas.cpp)", ["unit_fp32_host_libm"]),
    ("src/core_atmosphere/atm_dycore.cpp", "constexpr real rgas = real(287.0);", "constexpr real rgas = real(287.00001525878907);",
     ["unit_fp32_double_rounding"]),
    (X, "      if (suite != \"none\")\n        throw Error(\"dycore: config_physics_suite = '\" + suite +",
     "      if (false)\n        throw Error(\"dycore: config_physics_suite = '\" + suite +", ["err_fp32_physics_suite"]),
    # Kessler's libmvec lanes (4 floats wide in the FP32 build)
    ("src/physics/mp_kessler.hpp", "CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }",
     "CPPMPAS_HD inline bool lane(int i, int n) { return false; }", ["fp32_dycore_SC_output30_all", "fp32_dycore_SC_restart_all"]),
    # FP32 RG (mpas842-sgl-rg-002, mpas842-sgl-rgr-001): the 4-lane rules, the working-precision helpers of the shared
    # kernels, the real*4 RRTMG tables, the single-precision radar constants and the refusal of other schemes
    ("src/physics/sf_sfclayrev.hpp", "CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }",
     "CPPMPAS_HD inline bool lane(int i, int n) { return false; }", ["fp32_dycore_RG_mpas_compare"]),
    ("src/physics/sf_noah_ice.hpp", "CPPMPAS_HD inline real rpow(real a, real b) { return ::cppmpas::libm::pow(a, b); }",
     "CPPMPAS_HD inline real rpow(real a, real b) { return real(::cppmpas::libm::pow(double(a), double(b))); }",
     ["fp32_dycore_RG_mpas_compare"]),
    ("src/physics/mp_radar.hpp", "  t.m_w_0 = {0x1.213d1a0000000p+3, -0x1.634d6c0000000p+0};",
     "  t.m_w_0 = {0x1.213d1a5047315p+3, -0x1.634d6f1c00d6dp+0};", ["fp32_dycore_RG_streams_all"]),
    ("src/core_atmosphere/diagnostics/mpas_isobaric_diagnostics.cpp", "  (libm::mvec_lane((iCell) - 1, nCells) ? libm::mvec_exp",
     "  ((iCell) <= nCells - nCells % 2 ? libm::mvec_exp", ["fp32_dycore_RG_streams_all"]),
    (X, '      pr.rrtmg_lw_tables = a.rrtmg + "/rrtmg_lw_tables_r4.bin";',
     '      pr.rrtmg_lw_tables = a.rrtmg + "/rrtmg_lw_tables.bin";', ["fp32_dycore_RG_mpas_compare"]),
    ("src/physics/mp_radar.hpp", "pow(6.0 / PIx * volg, double(real(1.) / real(3.)));", "pow(6.0 / PIx * volg, 1. / 3.);",
     ["fp32_dycore_RG_streams_all"]),
    ("src/physics/mp_radar.hpp", "  return ::cppmpas::libm::mvec_exp(gammln);",
     "  return real(::cppmpas::libm::mvec_exp(tmp + ::cppmpas::libm::mvec_log(stp * ser / x)));",
     ["fp32_dycore_RG_streams_all"]),
    ("src/physics/mp_wsm6.hpp", "CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }",
     "CPPMPAS_HD inline bool lane(int i, int n) { return false; }", ["fp32_dycore_RG_mpas_compare"]),
    ("src/core_atmosphere/atm_dycore.cpp", '      if (*x != "suite") no32(', "      if (false) no32(", ["err_fp32_physics_scheme"]),
    ("src/physics/mpas_atmphys_control.cpp", '    throw Error("physics: config_sst_update, config_sstdiurn_update',
     '    if (false) throw Error("physics: config_sst_update, config_sstdiurn_update', ["err_fp32_physics_option"]),
    # FP32 RGCP (mpas842-sgl-rgcp-002, convection_permitting): Thompson's kinds and lane rules, GAMMLN's REAL result,
    # MYNN's kind_phys8 locals, SQRT in the argument's kind and 4-lane rules, a Grell-Freitas literal, the refusal of
    # other schemes with convection_permitting
    ("src/physics/mp_thompson.hpp", "ze_graupel[k]) * 1.e18;  // a REAL sum times 1.d18",
     "ze_graupel[k]) * RK(1.e18);  // a REAL sum times 1.d18", ["fp32_thompson_column"]),
    ("src/physics/mpas_atmphys_functions.hpp", "  return real(TMP + ::cppmpas::libm::log(STP * SER / X));",
     "  return real(TMP) + real(::cppmpas::libm::log(STP * SER / X));", ["fp32_thompson_column"]),
    ("src/physics/mp_thompson.hpp", "    (void)n;\n    return ::cppmpas::libm::pow(a, b);",
     "    (void)n;\n    return ::cppmpas::libm::mvec_pow(a, b);", ["fp32_thompson_column", "fp32_dycore_RGCP_mpas_compare"]),
    ("src/physics/mp_thompson.hpp", "  CPPMPAS_COLUMN_LEVELS(double, prr_wau, NK)", "  CPPMPAS_COLUMN_LEVELS(RK, prr_wau, NK)",
     ["fp32_thompson_column"]),
    ("src/physics/bl_mynn.hpp", "CPPMPAS_HD inline float msqrt(float x) { return std::sqrt(x); }",
     "CPPMPAS_HD inline double msqrt(float x) { return __builtin_sqrt(x); }",
     ["fp32_mynn_column", "fp32_dycore_RGCP_mpas_compare"]),
    ("src/physics/bl_mynn.hpp", "        const bool ln = libm::mvec_lane(k - kts, n);", "        const bool ln = false;",
     ["fp32_dycore_RGCP_mpas_compare"]),
    ("src/physics/bl_mynn.hpp", "      const real ld = libm::kLanes == 4 ? libm::mvec_pow(l, d) : libm::pow(l, d);",
     "      const real ld = libm::pow(l, d);", ["fp32_dycore_RGCP_mpas_compare"]),
    ("src/physics/bl_mynn.hpp", "    const double elsq = el[k] * el[k];", "    const real elsq = el[k] * el[k];",
     ["fp32_mynn_column", "fp32_dycore_RGCP_mpas_compare"]),
    ("src/physics/cu_gf.hpp", "  const real temp = temp2 - real(273.155);", "  const real temp = temp2 - 273.155;",
     ["fp32_dycore_RGCP_mpas_compare"]),
    ("src/core_atmosphere/atm_dycore.cpp",
     "      if (*x != \"suite\") no32(\"a scheme other than 'suite' with config_physics_suite = '\" + c.config_physics_suite + \"'\");",
     "      if (*x != \"suite\") no32(\"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference'\");",
     ["err_fp32_physics_suite"]),
    # the FP32 refusals of the MYNN option sets, of a variable-resolution mesh, of a physics suite on another mesh, of
    # the LES models, the LBCs and the IAU, and of the dycore option list (each with its err_fp32_* test)
    ("src/physics/mpas_atmphys_control.cpp", "  if (const std::vector<std::string> v = mynn_changes(c); !v.empty())\n    throw Error(\"physics: the MYNN option \"",
     "  if (const std::vector<std::string> v = mynn_changes(c); false)\n    throw Error(\"physics: the MYNN option \"", ["err_fp32_mynn"]),
    ("src/core_atmosphere/atm_dycore.cpp", "      if (m.meshDensity(iCell) != real(1.0)) no32m(", "      if (false) no32m(",
     ["err_fp32_mesh_density"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (suite && (m.nCells != 10242 || m.nVertLevels != 55))",
     "    if (suite && (m.nCells != 10242))", ["err_fp32_mesh_levels"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (suite && (m.nCells != 10242 || m.nVertLevels != 55))",
     "    if (suite && (m.nVertLevels != 55))", ["err_fp32_mesh_cells"]),
    ("src/core_atmosphere/atm_dycore.cpp", '  if (c.config_les_model != "none") no32(', '  if (false) no32(', ["err_fp32_les"]),
    ("tools/cppmpas.cpp", "    if (cfg.config_apply_lbcs)\n      throw Error(\"dycore: config_apply_lbcs = true has no verified port in the FP32",
     "    if (false)\n      throw Error(\"dycore: config_apply_lbcs = true has no verified port in the FP32", ["err_fp32_lbcs"]),
    ("tools/cppmpas.cpp", '    if (clock_nml.at("config_iau_option") != "off")', "    if (false)", ["err_fp32_iau"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (c.physics_option_changed || c.config_oml1d || c.config_urban_physics)",
     "    if (false)", ["err_fp32_dycore_overlap", "err_fp32_dycore_oml1d"]),
]

# FP32 single changes of mesoscale_reference (tests/fp32.cmake cppmpas_fp32_rg_case): the 4-lane rules of KF, Tiedtke,
# Noah-MP and the MM5 surface layer read from the single executable, binary32 literals of the wrappers and kernels,
# and the refusal of the changes no single reference verifies
MUTATIONS += [
    ("src/physics/cu_kf.hpp", "CPPMPAS_HD inline float pow(float a, float b, int i, int n) {\n  return ::cppmpas::libm::mvec_lane(i, n) ?",
     "CPPMPAS_HD inline float pow(float a, float b, int i, int n) {\n  return false ?", ["fp32_dycore_RGKF_mpas_compare"]),
    ("src/physics/cu_kf.hpp", "CPPMPAS_HD inline float exp4(float a, int i, int n) {\n  return ::cppmpas::libm::mvec_lane(i, n) ?",
     "CPPMPAS_HD inline float exp4(float a, int i, int n) {\n  return false ?", ["fp32_dycore_RGKF_mpas_compare"]),
    ("src/physics/module_cu_tiedtke.cpp", "CPPMPAS_HD inline bool lane(int i, int n) { return libm::mvec_lane(i, n); }",
     "CPPMPAS_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }", ["fp32_dycore_RGTDK_mpas_compare"]),
    ("src/physics/module_cu_tiedtke.cpp", "const real dot = -real(0.5) * g *", "const real dot = -0.5 * g *",
     ["fp32_dycore_RGTDK_mpas_compare"]),
    # (the pair rule and the 4-lane rule select the same lanes for Noah-MP's 4 soil layers and 4 MOST logarithms, and
    # for the MM5 surface layer's last two columns the vector and the scalar powf agree: those mutants are equivalent
    # on the references; the lanes against the scalar functions are tested)
    ("src/physics/noahmp/noahmp_energy.hpp", "inline constexpr int kMostLogN = std::is_same_v<real, float> ? 4 : 2;",
     "inline constexpr int kMostLogN = std::is_same_v<real, float> ? 2 : 2;", ["fp32_dycore_RGNMP_mpas_compare"]),
    ("src/physics/noahmp/noahmp_water.hpp", "vm::exp(-SoilImpPara * (real(1.0) - SoilIceFrac(LoopInd1)),\n                                                        LoopInd1 - 1, NumSoilLayer)",
     "rexp(-SoilImpPara * (real(1.0) - SoilIceFrac(LoopInd1)))", ["fp32_dycore_RGNMP_mpas_compare"]),
    ("src/physics/sf_sfclay.hpp", "  return libm::mvec_lane(i, n) ? libm::mvec_pow(a, b) : libm::pow(a, b);",
     "  return libm::pow(a, b);", ["fp32_dycore_RGSFC_mpas_compare"]),
    ("src/physics/sf_sfclay.hpp", "const real ZOLN = -real(N) * real(0.01);", "const real ZOLN = -real(N) * 0.01;",
     ["fp32_dycore_RGSFC_mpas_compare"]),
    ("src/physics/sf_sfclay.hpp", "const real VISC = (real(1.32) + real(0.009) * (SCR3 - real(273.15))) * real(1.E-5);",
     "const real VISC = (1.32 + 0.009 * (SCR3 - 273.15)) * 1.E-5;", ["fp32_dycore_RGSFC_mpas_compare"]),
    ("src/physics/mp_thompson_cldfra3.hpp", "qvs1d[k] = qvsw - (qvsw - qvsi) * (-real(12.0) - TC) / (-real(12.0) + real(20.));",
     "qvs1d[k] = qvsw - (qvsw - qvsi) * (-12.0 - TC) / (-12.0 + 20.);", ["fp32_dycore_RGCFT_mpas_compare"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    return false;\n  };\n  // mesoscale_reference (RG",
     "    return true;\n  };\n  // mesoscale_reference (RG", ["err_fp32_physics_scheme"]),
]

# FP32 option sets (RGSST, RGRE, RGOV, RGOFF verified): the options no single reference runs stay refused
MUTATIONS += [
    ("src/physics/mpas_atmphys_control.cpp", '  if (c.config_sounding_interval != "none" || !c.config_frac_seaice',
     '  if (!c.config_frac_seaice', ["err_fp32_physics_option", "err_fp32_physics_sounding"]),
]
# the lines of mutants 1270, 1273 and 1274 changed by the single changes and the x1.40962 cases (their fragments are
# stale): the same checks on the new lines
MUTATIONS += [
    ("src/core_atmosphere/atm_dycore.cpp", '      if (*x != "suite" && !(!cp && fp32_single_change(x)))',
     "      if (false)", ["err_fp32_physics_suite", "err_fp32_physics_scheme"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (suite && ((m.nCells != 10242 && m.nCells != 40962 && m.nCells != 3621) || m.nVertLevels != 55))",
     "    if (false)", ["err_fp32_mesh_levels", "err_fp32_mesh_cells"]),
]

# FP32 RGTHA (Thompson aerosols: the aerosol profile's 4-lane expf, the RRTMG SW aerosol optics in REAL)
MUTATIONS += [
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp", "        const bool lane = libm::mvec_lane(i, n);",
     "        const bool lane = false;", ["fp32_dycore_RGTHA_mpas_compare"]),
    ("src/physics/ra_rrtmg_sw_aerosols_tables.inc", "  real raod_lut[3][8][14], ssa_lut[3][8][14], asy_lut[3][8][14];",
     "  double raod_lut[3][8][14], ssa_lut[3][8][14], asy_lut[3][8][14];", ["fp32_dycore_RGTHA_mpas_compare"]),
    ("src/physics/ra_rrtmg_sw_aerosols.hpp", "  const real e = real(0.01) * rv * p / (rv + real(0.62197));",
     "  const real e = 0.01 * rv * p / (rv + 0.62197);", ["fp32_dycore_RGTHA_mpas_compare"]),
]

# FP32 RGIAU (the IAU's REAL statements), RGOML (the mixed layer's REAL arithmetic), RGNGW (the NGW's 4-lane loops, the
# driver's REAL literals; initsolv_wmsdis' 4-lane cosf / sinf give sincosf's values for its four angles: no mutant)
MUTATIONS += [
    ("src/core_atmosphere/atm_iau.cpp", "const real theta = theta_m(k, i) / (real(1.) + kRvord * scalars(index_qv, k, i));",
     "const real theta = theta_m(k, i) / (1. + kRvord * scalars(index_qv, k, i));", ["fp32_dycore_RGIAU_mpas_compare"]),
    ("src/physics/sf_oml.hpp", "  const real A1 = (tml - thp) * h - real(0.5) * Gam * h * h;                  // SO:79",
     "  const real A1 = (tml - thp) * h - 0.5 * Gam * h * h;                  // SO:79", ["fp32_dycore_RGOML_mpas_compare"]),
    ("src/physics/ugwp_ngw.hpp", "CPPMPAS_HD inline bool vector_lane(int t, int n) { return libm::mvec_lane(t, n); }",
     "CPPMPAS_HD inline bool vector_lane(int t, int n) { return false; }", ["fp32_dycore_RGNGW_mpas_compare"]),
    ("src/physics/mpas_atmphys_driver_ugwp.cpp", "    const real rad2deg = real(180.) / real(3.1415926);  // GD:303",
     "    const real rad2deg = 180. / 3.1415926;  // GD:303", ["fp32_dycore_RGNGW_mpas_compare"]),
    # mutant 1278's line with config_oml1d verified: the remaining options off their defaults stay refused
    ("src/core_atmosphere/atm_dycore.cpp", "    if (c.physics_option_changed)\n      no32(\"config_radt_cld_overlap",
     "    if (false)\n      no32(\"config_radt_cld_overlap", ["err_fp32_dycore_overlap"]),
]

# FP32 CAM radiation (fp32_cam_column: MPAS single's camrad against the port): the REAL DATA wavmin never equals
# 0.700_r8, abstot_3d / absnxt_3d / emstot_3d persist as REAL, coszrs' 4-lane loop, radclwmx's cldmin = 1.0d-80,
# camrad's q in REAL
MUTATIONS += [
    ("src/physics/cam/cam_sw.cpp", "    } else if (wavmin[ns - 1] == 0.700) {",
     "    } else if (wavmin[ns - 1] == real(0.700)) {", ["fp32_cam_column"]),
    ("src/physics/mpas_atmphys_radiation_cam.cpp", "    if (c.doabsems && dolw) {", "    if (false) {",
     ["fp32_cam_column"]),
    ("src/physics/mpas_atmphys_radiation_cam.cpp", "      const bool vl = libm::mvec_lane(ii - 1, ncol);",
     "      const bool vl = col.lv;", ["fp32_cam_column"]),
    ("src/physics/cam/cam_lw.cpp", "  constexpr double cldmin = 1.0e-80;  // 1.0d-80 (RC:4607)",
     "  constexpr double cldmin = real(1.0e-80);  // 1.0d-80 (RC:4607)", ["fp32_cam_column"]),
    ("src/physics/mpas_atmphys_radiation_cam.cpp", "      const real qv = qv_p(i, k), qc = qc_p(i, k);",
     "      const double qv = qv_p(i, k), qc = qc_p(i, k);", ["fp32_cam_column"]),
]
# mutants 1271 and 1291 are stale (the MYNN refusal accepts the verified sets; fp32_single_change decides for both
# suites), 1289 is not killed (the last return of mesoscale_reference's list is reached by no input the FP64 checks
# accept): the MYNN check on its new line here, the scheme refusal's 'off' lines below (1307, 1308)
MUTATIONS += [
    ("src/physics/mpas_atmphys_control.cpp", "    if (!whole)\n      throw Error(\"physics: the MYNN option \"",
     "    if (false)\n      throw Error(\"physics: the MYNN option \"", ["err_fp32_mynn"]),
]

# FP32 on the merged main: the scheme refusal of fp32_single_change for the schemes 'off' that only FP64 references run
# (err_fp32_physics_scheme: RGXLW's change; err_fp32_physics_suite: RGCPXLSM's), and the PBL / surface-layer pairs it
# accepts (RGCPYSU, RGCPYSO: mpas842-sgl-rgcpys-002; RGMYNN: rgmynn-002), each pair's run refused without its line
MUTATIONS += [
    (DY, '      if (*x == "off")\n        return x == &c.config_convection_scheme',
     '      if (*x == "off")\n        return true || x == &c.config_convection_scheme', ["err_fp32_physics_suite"]),
    (DY, '    if (*x == "off")\n      return x == &c.config_convection_scheme',
     '    if (*x == "off")\n      return true || x == &c.config_convection_scheme', ["err_fp32_physics_scheme"]),
    (DY, '      if (x == &c.config_pbl_scheme) return *x == "bl_ysu";  // RGCPYSU, RGCPYSO',
     '      if (x == &c.config_pbl_scheme) return false;  // RGCPYSU, RGCPYSO', ["fp32_dycore_run_RGCPYSU"]),
    (DY, '        return c.config_pbl_scheme == "bl_ysu" && (*x == "sf_monin_obukhov_rev" || *x == "sf_monin_obukhov");',
     '        return c.config_pbl_scheme == "bl_ysu" && (*x == "sf_monin_obukhov_rev");', ["fp32_dycore_run_RGCPYSO"]),
    (DY, '    if (x == &c.config_pbl_scheme) return *x == "bl_mynn";  // RGMYNN',
     '    if (x == &c.config_pbl_scheme) return false;  // RGMYNN', ["fp32_dycore_run_RGMYNN"]),
]

# the refusals of the accepted-path review of 1.1.0 (tests/refusals.cmake, fp32.cmake err_fp32_len_disp / gocart
# (err_fp32_init_scaled retired at the merge with the FP32 variable-resolution work: 1331 below), mpi.cmake
# mpi_err_tiny_rank, hardening_sfmynn / mynntd)
_CP, _DYC, _INI = "tools/cppmpas.cpp", "src/core_atmosphere/atm_dycore.cpp", "src/core_atmosphere/atm_init.cpp"
_PHC, _DRV = "src/physics/mpas_atmphys_control.cpp", "src/physics/mpas_atmphys_driver.cpp"
MUTATIONS += [
    ("src/io/mpas_reader.cpp", "      if (!in_default_streams(name))\n", "      if (false)\n",
     ["err_write_fields_unheld", "err_stream_field_unheld"]),
    ("src/io/mpas_reader.cpp", "      if (is_scratch_var(name))\n", "      if (false)\n", ["err_write_fields_scratch"]),
    ("src/io/mpas_reader.cpp", "      if (v < 0 || v > 7)\n", "      if (v > 7)\n", ["err_bdymask_range"]),
    (_CP, "              for (const auto& f : o.fields) check_field_writable(in, f);",
     "              for (const auto& f : o.fields) (void)f;", ["err_stream_field_unheld"]),
    (_CP, "    if (streams_mode && !a.write_at.empty())\n", "    if (false)\n", ["err_write_at_streams"]),
    (_CP, "      for (long n : a.write_at)\n        if (n > 0)\n", "      for (long n : a.write_at)\n        if (n > 1)\n",
     ["err_write_fields_l_diags"]),
    (_CP, "    if (physics && !in.mesh.on_a_sphere)\n", "    if (false)\n", ["err_planar_physics"]),
    (_CP, "par::comm().min_int(in.mesh.nCellsSolve()) < 18)", "par::comm().min_int(in.mesh.nCellsSolve()) < 1)",
     ["mpi_err_tiny_rank"]),
    (_CP, "    if (physics && pr.gocart_aerosols) {\n", "    if (false) {\n", ["err_fp32_gocart"]),
    (_CP, "        pr.mp_top_level < in.mesh.nVertLevels)\n", "        pr.mp_top_level < 0)\n", ["err_thompson_mp_top"]),
    (_CP, "        if ((month == 12 && day >= 14) || (month == 1 && day <= 17))\n", "        if (false)\n",
     ["err_physics_year_end"]),
    (_CP, "      if (!(j_first >= d_first) || !(j_last < d_last))\n", "      if (!(j_last < d_last))\n", ["err_ngw_days"]),
    (_DYC, "    if (!(m.meshDensity(iCell) > real(0.0)) || !std::isfinite(m.meshDensity(iCell)))\n",
     "    if (!std::isfinite(m.meshDensity(iCell)))\n", ["err_mesh_density_zero"]),
    (_DYC, "  if (varres && c.config_h_ScaleWithMesh && !suite)\n", "  if (false)\n", ["err_varres_scaled_no_physics"]),
    (_DYC, "  if (varres && c.config_h_ScaleWithMesh && c.config_apply_lbcs)\n", "  if (false)\n",
     ["err_varres_scaled_lbcs"]),
    (_PHC, "  if (c.config_sfclayer_scheme != \"off\" && min_dx <= 5000.0 * (1.0 + 1.e-9))\n",
     "  if (c.config_sfclayer_scheme != \"off\" && min_dx <= 0.0)\n", ["err_fine_dx_5000"]),
    (_PHC, "  if (c.config_convection_scheme == \"cu_grell_freitas\" && min_dx < 6100.0)\n",
     "  if (c.config_convection_scheme == \"cu_grell_freitas\" && min_dx < 0.0)\n", ["err_fine_dx_6000"]),
    (_PHC, "  if (c.config_pbl_scheme == \"bl_mynn\" && min_dx < 12000.0 * (1.0 + 1.e-9))\n",
     "  if (c.config_pbl_scheme == \"bl_mynn\" && min_dx < 0.0)\n", ["err_fine_dx_10000"]),
    (_DRV, "    if (lu != \"MODIFIED_IGBP_MODIS_NOAH\")\n", "    if (false)\n", ["err_mminlu_usgs"]),
    (_INI, "    if (m.meshDensity(iCell) != real(1.0)) return true;\n", "    if (false) return true;\n",
     ["err_fp32_init_scaled"]),
    ("src/core/namelist.cpp", "    if (!std::isfinite(c_strtod(v)) || !std::isfinite(c_strtoreal(v))) return \"not finite\";",
     "    if (!std::isfinite(c_strtod(v))) return \"not finite\";", ["err_fp32_len_disp"]),
    ("src/physics/sf_mynn.hpp", "  if (!(s > real(-2147483648.) && s < real(2147483647.)))\n", "  if (false)\n",
     ["hardening_sfmynn"]),
    ("src/physics/bl_mynn.hpp", "  if (kpbl + 3 > kte) kernel_fail(", "  if (false) kernel_fail(", ["hardening_mynntd"]),
    ("src/physics/bl_mynn.hpp", "    if (kpbl + 4 > kte) kernel_fail(", "    if (false) kernel_fail(", ["hardening_mynntd"]),
    (_CP, "      if (!(j_first >= d_first) || !(j_last < d_last))\n", "      if (!(j_first >= d_first))\n",
     ["err_ngw_days_after"]),
    # the attributes of a field read from the input or restart file (io/mpas_writer.cpp field_atts)
    ("src/io/mpas_writer.cpp", "        if (file_att->type != NC_CHAR) refuse(", "        if (false) refuse(",
     ["err_field_atts_numeric"]),
    ("src/io/mpas_writer.cpp", "        a.text = trimmed(t);\n", "        (void)t;\n",
     ["dycore_MW_field_atts", "dycore_RGR_field_atts"]),
    ("src/io/mpas_writer.cpp", "          a.r = static_cast<real>(d);\n", "          (void)d;\n",
     ["dycore_RGNMP_restart_fillvalue"]),
    ("src/io/mpas_restart.cpp", "    if (g.has_var(\"u\") && g.var(\"u\").type == NC_DOUBLE)\n", "    if (false)\n",
     ["err_fp32_restart_fp64"]),
]

def ctest(build, regex):
    """CTest on the tests the regex selects, one at a time (-j 1 overrides CTEST_PARALLEL_LEVEL)"""
    # without CTEST_OUTPUT_ON_FAILURE: a failing test's own output could hold a line that reads as another test's status
    env = {k: v for k, v in os.environ.items() if k not in ("CTEST_OUTPUT_ON_FAILURE", "CLICOLOR_FORCE")}
    return subprocess.run(["ctest", "--test-dir", str(build), "-j", "1", "-R", regex, "-FA", "inputs"],
                          capture_output=True, text=True, env=env)


def any_of(tests):
    return "^(" + "|".join(re.escape(t) for t in tests) + ")$"


def main():
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    src, build = Path(sys.argv[1]), Path(sys.argv[2])
    sel = parse_selection(sys.argv[3] if len(sys.argv) > 3 else "0", len(MUTATIONS))
    for i in sel:
        if i in RETIRED:
            print(f"RETIRED {i}: {RETIRED[i]}")
        elif i in STALE:
            print(f"STALE {i}: {STALE[i]}")
    chosen = [MUTATIONS[i] for i in sel if i not in RETIRED]
    covered, bad = set(), []
    for path, _, new, tests in chosen:
        if not tests:
            bad.append(f"{path}: mutant names no test: {new.strip()[:70]}")
    chosen = [m for m in chosen if m[3]]
    if not chosen:
        bad.append("no mutant with a test to break was selected")
    # every test a mutant must break has to pass first, on the unmutated source
    subprocess.run(["cmake", "--build", str(build), "-j4"], capture_output=True, text=True, check=True)
    needed = sorted({t for _, _, _, ts in chosen for t in ts})
    r = ctest(build, any_of(needed))
    broken = not_passing(r.stdout, needed)
    for t in sorted(broken):
        bad.append(f"{t} does not pass on the unmutated source (status {test_status(r.stdout, t)!r}): no kill counted")
    for path, old, new, tests in chosen:
        p = src / path
        orig = p.read_text()
        if orig.count(old) != 1:
            bad.append(f"{path}: fragment found {orig.count(old)} times: {old!r}")
            continue
        try:
            p.write_text(orig.replace(old, new))
            b = subprocess.run(["cmake", "--build", str(build), "-j4"], capture_output=True, text=True)
            if b.returncode != 0:
                bad.append(f"{path}: mutant does not build")
                continue
            if path.endswith(".py"):
                # a Python mutant that does not even compile fails its test without the mutated value being checked
                try:
                    compile(p.read_text(), str(p), "exec")
                except SyntaxError:
                    bad.append(f"{path}: mutant does not compile as Python")
                    continue
            # one CTest run for all the tests the mutant must break: a fixture they share runs once
            r = ctest(build, any_of(tests)) if tests else None
            for t in tests:
                status = test_status(r.stdout, t)
                failed = is_kill(r.returncode, status, t, broken)
                print(f"{'KILLED' if failed else 'SURVIVED'} {t:22s} by {path}: {new.strip()[:70]}")
                if failed:
                    covered.add(t)
                else:
                    bad.append(f"{t} survived {path}: {new.strip()} (status {status!r})")
        finally:
            p.write_text(orig)
    subprocess.run(["cmake", "--build", str(build), "-j4"], capture_output=True, text=True, check=True)
    # the restored source: a test that killed a mutant must pass again (a stale object, a scratch file a mutant left
    # behind or a change of the machine would otherwise show as kills)
    if covered:
        r = ctest(build, any_of(sorted(covered)))
        for t in sorted(not_passing(r.stdout, covered)):
            bad.append(f"{t} does not pass on the restored source (status {test_status(r.stdout, t)!r}): its kills "
                       f"in this run are not trusted")
    for b in bad:
        print("PROBLEM", b)
    print(f"{len(covered)} tests killed by at least one mutant")
    return 1 if bad else 0


# --- the 1.0 milestone sweep of 1d7b5d7 (catalog maintenance): stale mutants retargeted to the code that replaced
# their fragment (same index, same intent), and retired ones whose check is gone (the configuration is accepted now,
# or a later mutant targets the replacement); mutation_check.py skips a retired index and says why
TK = "src/core/mpas_timekeeping.cpp"
# the refusal of a result-changing flag in CMAKE_CXX_FLAGS_RELEASE: the old mutant (CMAKE_CXX_FLAGS_RELEASE set to
# -O3 after the check) is equivalent since cppmpas_check_fp_variables runs before project() (CMakeLists.txt:76, 78,
# ahead of the set() it inserted at :110): the match of the check itself is mutated instead
MUTATIONS[64] = ("CMakeLists.txt", '  if(" ${flags} " MATCHES "${_cppmpas_fp_bad}")', "  if(FALSE)",
                 ["cmake_rejects_Ofast", "cmake_rejects_ffast-math"])
# the start time's form and range checks (atm_start_time_stamp, now on the clock's time stamp, ef3f691)
MUTATIONS[89] = (A, "  if (!std::regex_match(stamp, canonical))", "  if (false)", ["unit_init_guards"])
MUTATIONS[190] = (A, "  if (!is_time_stamp(stamp))", "  if (false)", ["unit_init_guards"])
# the convection schemes of active_scalars (cu_tiedtke and cu_kain_fritsch added)
MUTATIONS[277] = (NL, '  if (cu != "off" && cu != "cu_ntiedtke" && cu != "cu_tiedtke" && cu != "cu_grell_freitas" && cu != "cu_kain_fritsch")\n    throw',
                  "  if (false)\n    throw", ["unit_namelist"])
# add_seconds and its calendar moved to core/mpas_timekeeping.cpp (ef3f691)
MUTATIONS[410] = (TK, "    if (want == '0' ? !(ts[i] >= '0' && ts[i] <= '9') : ts[i] != want) return false;",
                  "    if (want == '0' ? false : ts[i] != want) return false;", ["unit_dycore"])
MUTATIONS[411] = (TK, "  if (seconds > 9999LL * 366 * 86400) throw", "  if (false) throw", ["unit_dycore"])
MUTATIONS[412] = (TK, '  if (Y > 9999) throw Error("add_seconds:', '  if (false) throw Error("add_seconds:', ["unit_dycore"])
MUTATIONS[471] = (TK, "    if (++D > days_in_month(Y, M)) {", "    if (++D >= days_in_month(Y, M)) {", ["unit_dycore"])
MUTATIONS[1001] = (TK, "  if (m <= 2) --y;", "  ;", ["unit_lbc"])
# the refusal of the variable-resolution mesh scaling, now only with an odd nCells (7d6d0e7)
MUTATIONS[428] = (DY, "  if (c.config_h_ScaleWithMesh && m.nCells % 2 != 0 && m.meshDensity(m.nCells) != 1.0)\n    no(",
                  "  if (false)\n    no(", ["unit_dycore"])
# the scalar advance of the non-split transport, now in its own timer scope before the LBC halo exchange (daf0fee)
MUTATIONS[515] = (DY, "          advance_scalars(cfg, m, s, f, rk_step, rk_timestep);\n        }\n        if (cfg.config_apply_lbcs) halo_exchange(m, f.scalars2",
                  "          (void)rk_timestep;\n        }\n        if (cfg.config_apply_lbcs) halo_exchange(m, f.scalars2",
                  ["dycore_SC_step1_qv"])
# the perturbation vertical mixing without the early return (d76cbb5)
MUTATIONS[523] = (DS, "    u_vertical_mixing_perturbation(m, a, u, rho_edge, tend_u_euler);\n", "    ;\n",
                  ["dycore_SC_step10_u", "dycore_SC_restart_u"])
MUTATIONS[524] = (DS, "    theta_vertical_mixing_perturbation(m, a, theta_m, rho_zz, tend_theta_euler);\n", "    ;\n",
                  ["dycore_SC_step1_theta_m"])
# the device selections sel_min / sel_max / sel_gt (d3f791c)
MUTATIONS[557] = ("src/physics/module_ra_rrtmg.cpp", "    r = r + (rliqocean - r) * sel_min(1.0, sel_max(0.0, snowh * 10.));",
                  "    r = r + (rliqocean - r) * sel_min(1.0, sel_max(0.0, snowh * 1.));", ["radiation_column"])
MUTATIONS[562] = ("src/physics/mpas_atmphys_radiation.cpp", "        const real arg = sel_max(-6.9, -alpha0 * qcld / denom);",
                  "        const real arg = sel_max(-6.8, -alpha0 * qcld / denom);", ["radiation_column"])
MUTATIONS[615] = (MC, "  const real X = sel_gt(xt, -80.);\n  real ESI", "  const real X = sel_gt(xt, -60.);\n  real ESI", ["wsm6_column"])
# Noah's 2-m humidity (the Noah-MP branch has the same line, 0d4bc4d)
MUTATIONS[572] = (LSMD, "  parallel_for(1, p.nCellsSolve, [=] CPPMPAS_LAMBDA(int i) {\n    const real rho = p.surface_pressure(i) / (pc::R_d * p.skintemp(i));\n    if (p.cqs2(i) < 1.e-5) {",
                  "  parallel_for(1, p.nCellsSolve, [=] CPPMPAS_LAMBDA(int i) {\n    const real rho = p.surface_pressure(i) / (pc::R_d * p.skintemp(i));\n    if (p.cqs2(i) < 1.e-6) {",
                  ["noah_column"])
# the step files' resolved schemes (the map moved out of the attribute loop, d3913db)
MUTATIONS[670] = (X, '          {"config_microp_scheme", &pr.cfg.config_microp_scheme},',
                  '          {"config_microp_scheme_", &pr.cfg.config_microp_scheme},', ["dycore_RG_streams_history.2026-10-12_00.00.00"])
# Grell-Freitas's dx (Kain-Fritsch's driver has the same line, CV:763-783)
MUTATIONS[705] = ("src/physics/mpas_atmphys_convection.cpp",
                  "    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), 0.25);  // scalar pow@plt (header)\n    area_p(i) = m.areaCell(i);\n    ht_p(i)",
                  "    dx_p(i) = m.config_len_disp / libm::mvec_pow(m.meshDensity(i), 0.25);  // scalar pow@plt (header)\n    area_p(i) = m.areaCell(i);\n    ht_p(i)",
                  ["gf_column"])
# qv_init kept (the Noah-MP soil composition joined the exception, 0d4bc4d)
MUTATIONS[851] = ("src/io/mpas_reader.cpp",
                  '    if ((rv.var_struct == "mesh" && n != "qv_init" && !noahmp_mesh) || rv.var_struct == "state") continue;',
                  '    if ((rv.var_struct == "mesh" && !noahmp_mesh) || rv.var_struct == "state") continue;', ["dycore_RGR_qvinit"])
# config_run_duration's check (config_output_interval's has the same line)
MUTATIONS[898] = (NL, '    if (s <= 0) return "not a positive duration";', '    if (s < 0) return "not a positive duration";',
                  ["namelist_free"])
# survivors of the sweep whose tests no longer see the mutant: the tests that do (unit_io_core strengthened for 374
# and 406; 513 also on SC's qc and qr; 593 with RGGRN's 5-hour greenness cadence over 30 h; 598 and 601 on every
# file of RG's streams, where the restart stream writes sfc_albbck and the pool fields' attributes)
MUTATIONS[374] = MUTATIONS[374][:3] + (["unit_io_core"],)
MUTATIONS[406] = MUTATIONS[406][:3] + (["unit_io_core"],)
MUTATIONS[513] = MUTATIONS[513][:3] + (["dycore_RG_streams_all"],)  # SC's monotone update leaves no negative value
# relhum's source is an FArray, temperature has become a view (it no longer builds): the other FArray of the list
MUTATIONS[626] = (MUTATIONS[626][0], '    mass_level(need.relhum, relhum, "relhum");',
                  '    mass_level(need.relhum, temperature_a, "relhum");', ["diag_RG_iso0_relhum_500hPa"])
MUTATIONS[593] = MUTATIONS[593][:3] + (["dycore_RGGRN_forecast_all"],)
MUTATIONS[598] = MUTATIONS[598][:3] + (["dycore_RG_streams_all"],)
MUTATIONS[601] = MUTATIONS[601][:3] + (["dycore_RG_streams_all"],)
# config_dt is a free option (namelist_table.inc "*", tools/gen_namelist_table.py FREE): RG120's value no longer reaches
# the table, the copy check alone sees it (namelist_table_current passed, run 47341182273)
MUTATIONS[879] = MUTATIONS[879][:3] + (["namelist_copy_RG120"],)
# the clock's mutants stop RGLY's run itself (February 29 refused, 'file' not read): its comparisons are then Not Run,
# not failed; the run is the test that fails (runs 47410207816, 47410245556, 47410262762)
MUTATIONS[1003] = MUTATIONS[1003][:3] + (["unit_dycore", "unit_init_guards", "dycore_run_long_RGLY"],)
MUTATIONS[1006] = MUTATIONS[1006][:3] + (["unit_init_guards", "dycore_run_long_RGLY_restart"],)
MUTATIONS[1007] = MUTATIONS[1007][:3] + (["namelist_free", "dycore_run_long_RGLY_restart"],)
MUTATIONS[1008] = MUTATIONS[1008][:3] + (["dycore_run_long_RGLY_restart"],)  # run 47411174806
MUTATIONS[1011] = MUTATIONS[1011][:3] + (["dycore_run_long_RGLY"],)  # run 47412133541
MUTATIONS[1099] = MUTATIONS[1099][:3] + (["mpi_dycore_run_RGP2"],)  # the 2-rank run stops (47422524754)
MUTATIONS[1102] = MUTATIONS[1102][:3] + (["mpi_dycore_run_RGCAMP4"],)  # the 4-rank run stops (47422578739)
MUTATIONS[1106] = MUTATIONS[1106][:3] + (["mpi_dycore_run_RGKFP4"],)  # the 4-rank run stops (47423507287)
MUTATIONS[1178] = MUTATIONS[1178][:3] + (["dycore_run_long_RGUGWP_forecast"],)  # the run stops (47430059620)
RETIRED = {
    389: ("equivalent: dudx is a Column (LocalArray, core/backend.hpp:342-370), whose constructor sets elements 0..n-1 "
          "to +0.0 (n = nVertLevels + 1): DM:159-164's zeroing writes the values it already holds"),
    559: ("equivalent where it runs: libm::sincos's sine differs from libm::sin only for 0.855469 <= |x| < 2.426265 when "
          "do_cos's table index of (hp0 - |x|) + hp1 differs from that of hp0 - |x|; no difference in 2.2e8 random |x| "
          "in [0.855469, pi/2], 2e7 next to pi/2, 1e7 ulps around pi/2 and 4000 ulps around every table boundary, "
          "the one found (x = 1.6762650767948966, 96 degrees) is not a latitude"),
    249: ("equivalent: -(a * b) and (-a) * b round to the same double (IEEE rounding is symmetric in the sign; no "
          "contraction with -ffp-contract=off), so the two sums are bit-identical"),
    250: "equivalent: as 249 (-(s * slat) + z against (-s) * slat + z)",
    67: ("equivalent: with the assertion of test_selected_variable_absent_is_error weakened, compare_mutants still kills "
         "every mutant of mpas_compare.py ('selection error dropped' fails test_empty_name_is_error: the empty name of "
         "'u,,w' is a missing selection too)"),
    12: "the reader's bdyMask* refusal is gone: limited-area meshes are read (651493c, RGL)",
    96: "mpas_atm_setup_bdy_masks' refusal is gone: it is ported (651493c, RGL)",
    97: "mpas_initialize_vectors' boundary-edge refusal is gone (651493c, RGL)",
    194: "the config_apply_lbcs refusal is gone: limited-area runs are ported (651493c, RGL)",
    195: "the meshDensity /= 1 refusal became the odd-nCells rule (7d6d0e7), mutant 875",
    276: "active_scalars' LES refusal is gone: the LES models are ported (d76cbb5, SCLES / SCTKE)",
    425: "config_oml1d is accepted with mesoscale_reference (43e2ab3, RGOML); its refusal elsewhere is mutant 1029",
    431: "the dycore's boundary-cell refusal is gone (651493c, RGL)",
    432: "the dycore's boundary-edge refusal is gone (651493c, RGL)",
    470: "the leap-year rule moved to is_leap_year (ef3f691), mutant 1002",
    675: "config_run_duration is a free option (495ecde): the value table has no list of durations",
    865: "the convection_permitting restart is accepted (9668423, RGCPR)",
    874: "config_run_duration is a free option (495ecde): the value table has no list of durations",
    883: "the LBC read time moved to lbc_read_time (511f224), mutant 988",
    884: "the LBC alarm moved to lbc_alarm_ringing (511f224), mutant 989",
    927: "Kain-Fritsch's and Noah-MP's rule now covers every single scheme change (f2cdd1d), mutants 953 and 959",
    979: "the convection_permitting restart with config_microp_re is accepted (10dfa65, RGCPRRE)",
    997: "check_lbc_restart_supported accepts convection_permitting too (abe3b15), mutant 1045",
    998: "check_lbc_restart_supported accepts convection_permitting too (abe3b15), mutant 1046",
    1020: "CAM with convection_permitting is accepted (9eeae18, RGCPCAM); the new flag is mutant 1102",
    1021: "the CUDA build's CAM refusal is gone: CAM runs on the device (60d07f0)",
    1090: "a restart without the physics suite is accepted on several ranks (27b9342, MWP2 / MWP4 restarts)",
    1092: "the convection_permitting restart is accepted on several ranks (2876456)",
    1093: "RGOV's cadences are accepted on several ranks (27b9342)",
    1094: "the convection scheme overrides are accepted on several ranks (27b9342)",
    1095: "--streams without the physics suite is accepted on several ranks (27b9342)",
    1103: "the soundings with convection_permitting are accepted on several ranks (27b9342, RGCPSNDP4)",
    1131: "the soundings' single-change refusal became check_soundings_configuration, mutants 1142 and 1148",
}



# --- the 1.1.0 milestone sweep of 058745a (catalog maintenance): the mutants whose fragment the FP32 build's changes
# (and seven earlier changes of main) left stale, retargeted to the same statement (same index, same intent) or retired
# FP32 literals: a double literal of a real expression became real(...) (e.g. `0.5 *` -> `real(0.5) *`); the original
# and the mutated fragment with the same literals wrapped
FP32_LITERAL_RETARGETS = {
    28: ('      theta_m(k, iCell) = s.theta(k, iCell) * (real(1.) + rvord * s.scalars(index_qv, k, iCell));',
        '      theta_m(k, iCell) = s.theta(k, iCell) + s.theta(k, iCell) * rvord * s.scalars(index_qv, k, iCell);'),
    31: ('        const real s = libm::sin(real(0.5) * pii * (z - config_zd) / (zt - config_zd));',
        '        const real s = libm::sin(real(0.5) * pii * ((z - config_zd) / (zt - config_zd)));'),
    92: ('  if (cfg.config_epssm != real(0.0))',
        '  if (false)'),
    104: ('h_edge(k, iEdge) = real(0.5) * (h(k, cell1) + h(k, cell2));',
        'h_edge(k, iEdge) = real(0.5) * (h(k, cell1) + h(k, cell1));'),
    109: ('(real(1.) - ke_fact) * m.kiteAreasOnVertex(j, iVertex) * ke_vertex(k, iVertex) * r;',
        '(real(1.) - ke_fact) * m.kiteAreasOnVertex(j, iVertex) * (ke_vertex(k, iVertex) * r);'),
    111: ('pv_edge(k, iEdge) = real(0.5) * (pv_vertex(k, m.verticesOnEdge(1, iEdge)) + pv_vertex(k, m.verticesOnEdge(2, iEdge)));',
        'pv_edge(k, iEdge) = real(0.5) * (pv_vertex(k, m.verticesOnEdge(1, iEdge)) + pv_vertex(k, m.verticesOnEdge(1, iEdge)));'),
    115: ('  if (!(config_apvm_upwinding > real(0.0)))',
        '  if (!(config_apvm_upwinding > real(1.0)))'),
    118: ('kec = kec + real(0.25) * ke_edge(k, iEdge);',
        'kec = kec + real(0.5) * ke_edge(k, iEdge);'),
    119: ('real pvc = real(0.0);\n    const real r = m.invAreaCell(iCell);\n    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n      const int iVertex = m.verticesOnCell(i, iCell);',
        'real pvc = real(0.0);\n    const real r = m.invAreaCell(iCell);\n    for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n      const int iVertex = m.verticesOnCell(1, iCell);'),
    121: ('  if (!(config_apvm_upwinding > real(0.0)))',
        '  if (false)'),
    131: ('m.invAreaCell(iCell) = real(1.0) / m.areaCell(iCell);',
        'm.invAreaCell(iCell) = real(1.0) / std::sqrt(m.areaCell(iCell)) / std::sqrt(m.areaCell(iCell));'),
    132: ('m.invDvEdge(iEdge) = real(1.0) / m.dvEdge(iEdge);',
        'm.invDvEdge(iEdge) = real(1.0) / std::sqrt(m.dvEdge(iEdge)) / std::sqrt(m.dvEdge(iEdge));'),
    133: ('m.invDcEdge(iEdge) = real(1.0) / m.dcEdge(iEdge);',
        'm.invDcEdge(iEdge) = real(1.0) / std::sqrt(m.dcEdge(iEdge)) / std::sqrt(m.dcEdge(iEdge));'),
    134: ('m.invAreaTriangle(iVertex) = real(1.0) / m.areaTriangle(iVertex);',
        'm.invAreaTriangle(iVertex) = real(1.0) / std::sqrt(m.areaTriangle(iVertex)) / std::sqrt(m.areaTriangle(iVertex));'),
    135: ('m.invDvEdge(iEdge) = real(1.0) / m.dvEdge(iEdge);',
        'm.invDvEdge(iEdge) = real(1.0) / m.dcEdge(iEdge);'),
    136: ('m.invDcEdge(iEdge) = real(1.0) / m.dcEdge(iEdge);',
        'm.invDcEdge(iEdge) = real(1.0) / m.dvEdge(iEdge);'),
    139: ('        m.edgesOnCell_sign(i, iCell) = side == 1 ? real(1.0) : -real(1.0);',
        '        m.edgesOnCell_sign(i, iCell) = real(1.0);'),
    140: ('          m.edgesOnVertex_sign(i, iVtx) = -real(1.0);',
        '          m.edgesOnVertex_sign(i, iVtx) = real(1.0);'),
    146: ('    j_in = slot(cell1);  // :1513-1517\n    adv(j_in, iEdge) = adv(j_in, iEdge) + real(0.5);',
        '    j_in = slot(cell1);  // :1513-1517\n    adv(j_in, iEdge) = adv(j_in, iEdge) + real(0.25);'),
    149: ('m.meshScalingDel2(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.25));',
        'm.meshScalingDel2(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(4.0), real(0.25));'),
    150: ('m.meshScalingDel4(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.75));',
        'm.meshScalingDel4(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(4.0), real(0.75));'),
    151: ('m.meshScalingRegionalEdge(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.25));',
        'm.meshScalingRegionalEdge(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(4.0), real(0.25));'),
    152: ('      m.meshScalingRegionalCell(iCell) = real(1.0) / libm::mvec_pow(m.meshDensity(iCell), real(0.25));',
        '      m.meshScalingRegionalCell(iCell) = real(1.0) / libm::mvec_pow(real(0.5) * m.meshDensity(iCell), real(0.25));'),
    154: ('      thetat[i] = libm::atan2(dy, dx) - pii / real(2.);',
        '      thetat[i] = libm::atan2(dy, dx) + pii / real(2.);'),
    155: ('  fill_all(m.meshScalingDel2, real(1.0));',
        '  fill_all(m.meshScalingDel2, real(0.5));'),
    156: ('  fill_all(m.meshScalingDel4, real(1.0));',
        '  fill_all(m.meshScalingDel4, real(0.5));'),
    157: ('  fill_all(m.meshScalingRegionalCell, real(1.0));',
        '  fill_all(m.meshScalingRegionalCell, real(0.5));'),
    158: ('  fill_all(m.meshScalingRegionalEdge, real(1.0));',
        '  fill_all(m.meshScalingRegionalEdge, real(0.5));'),
    165: ('      theta_m(k, iCell) = s.theta(k, iCell) * (real(1.) + rvord * s.scalars(index_qv, k, iCell));',
        '      theta_m(k, iCell) = s.theta_base(k, iCell) * (real(1.) + rvord * s.scalars(index_qv, k, iCell));'),
    167: ('      d.ru(k, iEdge) = real(0.5) * s.u(k, iEdge) * (rho_zz(k, cell1) + rho_zz(k, cell2));',
        '      d.ru(k, iEdge) = real(0.5) * s.u(k, iEdge) * (rho_zz(k, cell1) + rho_zz(k, cell1));'),
    168: ('(m.zb_cell(k, i, iCell) + std::copysign(real(1.0), flux) * m.zb3_cell(k, i, iCell))',
        '(m.zb_cell(k, i, iCell) + m.zb3_cell(k, i, iCell))'),
    174: ('m.invAreaTriangle(iVertex) = real(1.0) / m.areaTriangle(iVertex);',
        'm.invAreaTriangle(iVertex) = real(1.0) / m.kiteAreasOnVertex(1, iVertex);'),
    176: ('    d.rw(1, iCell) = real(0.0);',
        '    d.rw(1, iCell) = real(1.0);'),
    225: ('    real vort = real(0.0);',
        '    real vort = vorticity(k, iVertex);'),
    226: ('    real div = real(0.0);',
        '    real div = divergence(k, iCell);'),
    227: ('    real kec = real(0.0);',
        '    real kec = ke(k, iCell);'),
    228: ('      real ve = real(0.0);',
        '      real ve = v(k, iEdge);'),
    229: ('    real pvc = real(0.0);',
        '    real pvc = pv_cell(k, iCell);'),
    230: ('      uReconstructX(k, iCell) = real(0.0);\n',
        ''),
    231: ('      uReconstructY(k, iCell) = real(0.0);\n',
        ''),
    232: ('      uReconstructZ(k, iCell) = real(0.0);\n',
        ''),
    244: ('  if (!(config_apvm_upwinding > real(0.0)))',
        '  if (config_apvm_upwinding == real(0.0))'),
    247: ('  w.ke_vertex.allocate({nL, m.nVertices + 1}, real(0.0));',
        '  w.ke_vertex.allocate({nL, m.nVertices + 2}, real(0.0));'),
    248: ('  for (auto* a : {&d.vorticity, &d.pv_vertex}) a->allocate({nL, nV}, real(0.0));',
        '  for (auto* a : {&d.vorticity, &d.pv_vertex}) a->allocate({nL, nV + 1}, real(0.0));'),
    304: ('      f.cqu(k, iEdge) = real(1.0) / (real(1.0) + qtotal);',
        '      f.cqu(k, iEdge) = real(1.0) / (real(1.01) + qtotal);'),
    305: ('      f.cqw(k, iCell) = real(1.0) / (real(1.0) + qtotal);',
        '      f.cqw(k, iCell) = real(1.0) / (real(1.01) + qtotal);'),
    307: ('      alpha_tri(k, iCell) = real(1.) / (real(1.0) + (dts * dts) *',
        '      alpha_tri(k, iCell) = real(1.) / (real(1.0) + (dts * 2.0) *'),
    312: ('* rb(k, iCell) / (real(1.) + qtotal) * p(k, iCell) /',
        '* rb(k, iCell) / (real(1.1) + qtotal) * p(k, iCell) /'),
    314: ('cofwr(k, iCell) = real(.5) * gravity *',
        'cofwr(k, iCell) = real(.25) * gravity *'),
    317: ('rr_save(k, iCell) * (real(1.) + f.qtot(k, iCell))',
        'rr_save(k, iCell) * (real(1.5) + f.qtot(k, iCell))'),
    318: ('real(0.5) * m.zxu(k, iEdge) * (dpdz(k, cell1) + dpdz(k, cell2))));',
        'real(0.25) * m.zxu(k, iEdge) * (dpdz(k, cell1) + dpdz(k, cell2))));'),
    319: ('        return real(0.5) * (rw(kk, cell1) + rw(kk, cell2)) * (fzm(kk) * u(kk, iEdge) + fzp(kk) * u(kk - 1, iEdge));',
        '        return (kk == 2 ? real(0.25) : real(0.5)) * (rw(kk, cell1) + rw(kk, cell2)) * (fzm(kk) * u(kk, iEdge) + fzp(kk) * u(kk - 1, iEdge));'),
    321: ('const real workpv = real(0.5) * (pv_edge(k, iEdge) + pv_edge(k, eoe));',
        'const real workpv = real(0.5) * (pv_edge(k, iEdge) + pv_edge(k, iEdge));'),
    329: ('(ru_save(k, iEdge) - ru(k, iEdge)) * real(0.5) *',
        '(ru_save(k, iEdge) - ru(k, iEdge)) * real(0.25) *'),
    333: ('      const real kdiffu = real(0.5) * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2));',
        '      const real kdiffu = real(0.25) * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2));'),
    335: ('        w_turb_flux = w_turb_flux * m.meshScalingDel2(iEdge) * real(0.25) *',
        '        w_turb_flux = w_turb_flux * m.meshScalingDel2(iEdge) * real(0.5) *'),
    337: ('            theta_turb_flux * real(0.5) * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2)) * pr_scale;  // DM:1295',
        '            theta_turb_flux * real(0.25) * (eddy_visc_horz(k, cell1) + eddy_visc_horz(k, cell2)) * pr_scale;  // DM:1295'),
    341: ('pgrad = cqu(k, iEdge) * real(0.5) * c2 *',
        'pgrad = cqu(k, iEdge) * real(0.25) * c2 *'),
    342: ('pgrad = pgrad + real(0.5) * m.zxu(k, iEdge) * gravity',
        'pgrad = pgrad + real(0.25) * m.zxu(k, iEdge) * gravity'),
    345: ('tsk = tsk - flux * real(0.5) * (theta_m(k, cell2) + theta_m(k, cell1));',
        'tsk = tsk - flux * real(0.5) * (theta_m(k, cell2) + theta_m(k, cell2));'),
    348: ('                           (real(1.0) + dts * dss(k, iCell)) -',
        '                           (real(1.0) + real(2.0) * dts * dss(k, iCell)) -'),
    350: ('  const real coef_divdamp = real(2.0) * cfg.config_smdiv * cfg.config_len_disp * rdts;',
        '  const real coef_divdamp = real(4.0) * cfg.config_smdiv * cfg.config_len_disp * rdts;'),
    356: ('u(k, iEdge) = real(2.) * ru(k, iEdge) / (rho_zz(k, cell1) + rho_zz(k, cell2));',
        'u(k, iEdge) = real(2.) * ru(k, iEdge) / (rho_zz(k, cell1) + rho_zz(k, cell1));'),
    362: ('    if (scalars_2[i] < real(0.0)) scalars_2[i] = real(0.0);',
        '    ;'),
    363: ('    if (scalars_2[i] < real(0.0)) scalars_2[i] = real(0.0);',
        '    if (scalars_2[i] <= real(0.0)) scalars_2[i] = real(0.0);'),
    367: ('      s.theta(k, iCell) = s.theta_m(k, iCell) / (real(1.) + rvord * s.scalars(index_qv, k, iCell));',
        '      s.theta(k, iCell) = s.theta_m(k, iCell) / (real(1.5) + rvord * s.scalars(index_qv, k, iCell));'),
    386: ('kfac * std::sqrt(real(0.25) * ((d_11 - d_22) * (d_11 - d_22)) + d_12 * d_12);',
        'kfac * std::sqrt(real(0.5) * ((d_11 - d_22) * (d_11 - d_22)) + d_12 * d_12);'),
    394: ('      for (int k = 1; k <= nVertLevels; ++k) delsq_vorticity(k, iVertex) = real(0.0);',
        ''),
    395: ('      for (int k = 1; k <= nVertLevels; ++k) delsq_divergence(k, iCell) = real(0.0);',
        ''),
    417: ('  if (!(c.config_mpas_cam_coef == real(0.0))) no(',
        '  if (c.config_mpas_cam_coef > real(0.0)) no('),
    418: ('  if (!(c.config_h_mom_eddy_visc4 == real(0.0))) no(',
        '  if (c.config_h_mom_eddy_visc4 > real(0.0)) no('),
    419: ('  if (!(c.config_h_theta_eddy_visc4 == real(0.0))) no(',
        '  if (false) no('),
    420: ('  if (!(c.config_apvm_upwinding > real(0.0))) no(',
        '  if (false) no('),
    428: ('  if (c.config_h_ScaleWithMesh && m.nCells % 2 != 0 && m.meshDensity(m.nCells) != real(1.0))\n    no(',
        '  if (false)\n    no('),
    456: ('      if (m.fEdge(iEdge) != real(0.0)) no(',
        '      if (false) no('),
    458: ('    if (s.u_init(k) != real(0.0) || s.v_init(k) != real(0.0)) uv_init_zero = false;',
        '    if (s.u_init(k) != real(0.0)) uv_init_zero = false;'),
    462: ('  if (!(c.config_v_mom_eddy_visc2 >= real(0.0))) no(',
        '  if (false) no('),
    463: ('  if (!(c.config_v_mom_eddy_visc2 >= real(0.0))) no(',
        '  if (!(c.config_v_mom_eddy_visc2 > real(0.0))) no('),
    464: ('  if (!(c.config_v_theta_eddy_visc2 >= real(0.0))) no(',
        '  if (false) no('),
    468: ('  if (!(c.config_dt > real(0.0)) || c.config_dt != std::floor(c.config_dt) || c.config_dt > real(86400.0))',
        '  if (!(c.config_dt > real(0.0)) || c.config_dt > real(86400.0))'),
    503: ('    weight_time_new = real(1.);                     // :4750',
        '    weight_time_new = real(0.5);                    // :4750'),
    528: ('      P(th_p, i, k) = theta_m(k, i) / (real(1.0) + R_v / R_d * fmax0(P(qv_p, i, k)));',
        '      P(th_p, i, k) = theta_m(k, i) / (real(1.0) + R_v / R_d * real(0.5) * fmax0(P(qv_p, i, k)));'),
    529: ('      theta_m(k, i) = P(th_p, i, k) * (real(1.0) + rvord * P(qv_p, i, k));',
        '      theta_m(k, i) = P(th_p, i, k) * (real(1.0) + rvord * real(0.5) * P(qv_p, i, k));'),
    541: ('P(th_p, i, k) = m.theta_m(k, i) / (real(1.) + R_v / R_d * fmax0(P(qv_p, i, k)));',
        'P(th_p, i, k) = m.theta_m(k, i) / (real(1.) + R_v / R_d * P(qv_p, i, k));'),
    549: ('        if (x >= real(0.5)) m.regime(i)',
        '        if (x >= real(0.6)) m.regime(i)'),
    551: ('+ Uy_tend(k, cell2) * real(0.5) * (n(1, iEdge) * m.north(1, cell2)',
        '+ Uy_tend(k, cell2) * real(0.5) * (n(1, iEdge) * m.east(1, cell2)'),
    557: ('    r = r + (rliqocean - r) * sel_min(real(1.0), sel_max(real(0.0), snowh * real(10.)));',
        '    r = r + (rliqocean - r) * sel_min(real(1.0), sel_max(real(0.0), snowh * real(1.)));'),
    560: ('  const rb rrsw_scon = rb(real(1.36822e+03));',
        '  const rb rrsw_scon = rb(real(1.3682e+03));'),
    561: ('  const real eccfac = real(1.000110) + real(0.034221) * c1 + real(0.001280) * s1 +',
        '  const real eccfac = real(1.000110) + real(0.034221) * c1 + real(0.001280) * c1 +'),
    563: ('  double intjulian_r8 = double(julian + real(1.0));  // OZ:279',
        '  double intjulian_r8 = double(julian);  // OZ:279'),
    565: ('        p2dv(i, k) = pres_hyd_p(i, k) / real(100.);',
        '        p2dv(i, k) = pres_hyd_p(i, k) / real(10.);'),
    570: ('      if (xice[ii] < real(0.1) && tsk_ice[ii] < real(263.15)) tsk_ice[ii] = real(263.15);',
        '      if (false && tsk_ice[ii] < real(263.15)) tsk_ice[ii] = real(263.15);'),
    572: ('  parallel_for(1, p.nCellsSolve, [=] CPPMPAS_LAMBDA(int i) {\n    const real rho = p.surface_pressure(i) / (pc::R_d * p.skintemp(i));\n    if (p.cqs2(i) < real(1.e-5)) {',
        '  parallel_for(1, p.nCellsSolve, [=] CPPMPAS_LAMBDA(int i) {\n    const real rho = p.surface_pressure(i) / (pc::R_d * p.skintemp(i));\n    if (p.cqs2(i) < real(1.e-6)) {'),
    585: ('    if (cfg.config_time_integration_order == 2) rk_timestep[1] = dt / real(2.);',
        ''),
    586: ('    if (rk_step == 2) weight_time_new = real(1.) / 2;',
        '    if (rk_step == 2) weight_time_new = real(1.);'),
    590: ('  r.xice_threshold = c.config_frac_seaice ? real(0.02) : real(0.5);',
        '  r.xice_threshold = c.config_frac_seaice ? real(0.5) : real(0.02);'),
    591: ('      dzs(1, iCell) = real(0.10);',
        '      dzs(1, iCell) = real(0.11);'),
    596: ('      rqvdynten(k, i) = config_monotonic ? (scalars2(qv, k, i) - scalars1_v(qv, k, i)) / dt : real(0.);',
        '      rqvdynten(k, i) = real(0.);'),
    598: ('      if (landmask(iCell) == 0) sfc_albbck(iCell) = real(0.08);',
        '      if (landmask(iCell) == 0) sfc_albbck(iCell) = real(0.07);'),
    609: ('        if (zp[k - 1] < real(1000.)) kp = k;',
        '        if (zp[k - 1] < real(1100.)) kp = k;'),
    612: ('        if (tempc <= real(0.)) qvs1 = rsif(p1, t1);',
        '        if (tempc <= -real(1.)) qvs1 = rsif(p1, t1);'),
    613: ('                 C8 = -real(.321582393E-13);',
        '                 C8 = -real(.321582393E-12);'),
    614: ('                 C8 = real(.161444444E-12);',
        '                 C8 = real(.161444444E-11);'),
    616: ('        m.relhum(k, i) = m.relhum(k, i) * real(100.);',
        '        m.relhum(k, i) = m.relhum(k, i) * real(99.);'),
    620: ('    const real z2 = real(0.5) * (height(k + 1, iCell) + height(k + 2, iCell));',
        '    const real z2 = real(0.5) * (height(k + 1, iCell) + height(k + 1, iCell));'),
    623: ('            (theta_m(k, iCell) / (real(1.) + rvord * scalars(index_qv, k, iCell))) * exner(k, iCell);',
        '            (theta_m(k, iCell) / (real(1.) + rvord * scalars(index_qv, k, iCell)));'),
    624: ('        dewpoint(k, iCell) = dewpoint(k, iCell) + real(273.15);',
        '        dewpoint(k, iCell) = dewpoint(k, iCell) + real(273.16);'),
    630: ('    const real thi = t(khi, icol) * (real(1.) + real(0.608) * scalars(index_qv, khi, icol));',
        '    const real thi = t(khi, icol) * (real(1.) + real(0.61) * scalars(index_qv, khi, icol));'),
    631: ('t_msl = tc - real(0.005) * (d * d);',
        't_msl = tc - real(0.005) * d;'),
    634: ('        layerMean(iCell) = layerMean(iCell) + w * real(0.5) * (field_in(iCell, k) + field_in(iCell, k + 1));',
        '        layerMean(iCell) = layerMean(iCell) + w * real(0.5) * (field_in(iCell, k) + field_in(iCell, k));'),
    635: ('    t_iso_levels_a(2) = real(35000.0);',
        '    t_iso_levels_a(2) = real(36000.0);'),
    636: ('    for (int k = 1; k <= 13; ++k) z_iso_levels_a(k) = real(30000.0) + real(5000.0) * (k - 1);  // 30000.0 ... 90000.0, exact',
        '    for (int k = 1; k <= 13; ++k) z_iso_levels_a(k) = real(30000.0) + real(5000.0) * k;'),
    637: ('    flip_in(press_in, pressure2_a, nCells, nVertLevelsP1, real(100.0));',
        '    flip_in(press_in, pressure2_a, nCells, nVertLevelsP1, real(100.1));'),
    638: ('      dewpoint(k, iCell) = dewpoint(k, iCell) + real(273.15);',
        '      dewpoint(k, iCell) = dewpoint(k, iCell) + real(273.16);'),
    639: ('          (theta_m(k, iCell) / (real(1.) + rvord * scalars(index_qv, k, iCell))) * exner(k, iCell);',
        '          (theta_m(k, iCell) / (real(1.) + rvord * scalars(index_qv, k, iCell)));'),
    643: ('    if (need_uzonal_1km) uzonal_1km(iCell) = column_height_value(ucol.data(), zp.data(), real(1000.0), nVertLevels);',
        '    if (need_uzonal_1km) uzonal_1km(iCell) = column_height_value(ucol.data(), zp.data(), real(1001.0), nVertLevels);'),
    644: ('    if (need_umerid_1km) umeridional_1km(iCell) = column_height_value(vcol.data(), zp.data(), real(1000.0), nVertLevels);',
        '    if (need_umerid_1km) umeridional_1km(iCell) = column_height_value(vcol.data(), zp.data(), real(1001.0), nVertLevels);'),
    645: ('    if (need_uzonal_6km) uzonal_6km(iCell) = column_height_value(ucol.data(), zp.data(), real(6000.0), nVertLevels);',
        '    if (need_uzonal_6km) uzonal_6km(iCell) = column_height_value(ucol.data(), zp.data(), real(6001.0), nVertLevels);'),
    646: ('    if (need_umerid_6km) umeridional_6km(iCell) = column_height_value(vcol.data(), zp.data(), real(6000.0), nVertLevels);',
        '    if (need_umerid_6km) umeridional_6km(iCell) = column_height_value(vcol.data(), zp.data(), real(6001.0), nVertLevels);'),
    647: ('  const real wzp1 = real(1.) - wz;',
        '  const real wzp1 = real(1.) + wz;'),
    649: ('      if (need_srh_01km) srh_0_1km(iCell) = integral_zpoint(srh.data(), zrel.data(), real(0.0), real(1000.0), nVertLevelsP1);',
        '      if (need_srh_01km) srh_0_1km(iCell) = integral_zpoint(srh.data(), zrel.data(), real(0.0), real(900.0), nVertLevelsP1);'),
    650: ('      if (need_srh_03km) srh_0_3km(iCell) = integral_zpoint(srh.data(), zrel.data(), real(0.0), real(3000.0), nVertLevelsP1);',
        '      if (need_srh_03km) srh_0_3km(iCell) = integral_zpoint(srh.data(), zrel.data(), real(0.0), real(2900.0), nVertLevelsP1);'),
    652: ('      parea = real(0.5) * dz * (b1 + b2);',
        '      parea = real(0.6) * dz * (b1 + b2);'),
    655: ('         libm::exp(((real(3376.0) / tlcl) - real(2.54)) * q * (real(1.0) + real(0.81) * q));',
        '         libm::exp(((real(3076.0) / tlcl) - real(2.54)) * q * (real(1.0) + real(0.81) * q));'),
    659: ('      const real uph = integral_zstaggered(&updraft_helicity(1, iCell), z_agl.data(), real(2000.0), real(5000.0), nVertLevels);',
        '      const real uph = integral_zstaggered(&updraft_helicity(1, iCell), z_agl.data(), real(1000.0), real(5000.0), nVertLevels);'),
    680: ('    dBZ[k] = RK(10.) * (lane ? ::cppmpas::libm::mvec_log10(z) : log10(z));',
        '    dBZ[k] = RK(10.) * log10(z);'),
    684: ('      taud = RK(0.5) * ((RK(0.5) * Dc_b - RK(7.5)) + fabs(RK(0.5) * Dc_b - RK(7.5))) + R1;',
        '      taud = RK(0.5) * ((RK(0.5) * Dc_b - RK(7.6)) + fabs(RK(0.5) * Dc_b - RK(7.6))) + R1;'),
    686: ('      pnr_rev[k] = c_min(nr[k] * RK(0.99) * orho * odts, prv_rev[k] * nr[k] / rr[k]);',
        '      pnr_rev[k] = c_min(nr[k] * RK(0.98) * orho * odts, prv_rev[k] * nr[k] / rr[k]);'),
    689: ('    dt_microp = real(90.);',
        '    dt_microp = real(100.);'),
    690: ('      nt_c(iCell) = real(300.e6);',
        '      nt_c(iCell) = real(301.e6);'),
    692: ('  if (temp < -real(20.)) {  // ice saturation',
        '  if (temp < -real(25.)) {  // ice saturation'),
    695: ('- real(.00496) * (vshear * vshear * vshear));',
        '- real(.00496) * (vshear * vshear));'),
    696: ('  const real mbdt_ens1 = (real(1) - real(3.)) * dtime * real(1.e-3) + dtime * real(5.E-03);',
        '  const real mbdt_ens1 = (real(1) - real(3.)) * dtime * real(1.e-3) + dtime * real(4.E-03);'),
    701: ('    if (trash > real(100.)) xmb = xmb * real(100.) / trash;',
        '    if (trash > real(150.)) xmb = xmb * real(100.) / trash;'),
    705: ('    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), real(0.25));  // scalar pow@plt (header)\n    area_p(i) = m.areaCell(i);\n    ht_p(i)',
        '    dx_p(i) = m.config_len_disp / libm::mvec_pow(m.meshDensity(i), real(0.25));  // scalar pow@plt (header)\n    area_p(i) = m.areaCell(i);\n    ht_p(i)'),
    711: ('      if (dt > RK(120.)) {  // MT:2555-2559',
        '      if (dt > RK(130.)) {  // MT:2555-2559'),
    712: ('      if (hgt_agl > RK(500.0)) break;',
        '      if (hgt_agl > RK(400.0)) break;'),
    714: ('            P(qv_p, i, k) = real(1.E-7);',
        '            P(qv_p, i, k) = real(1.E-8);'),
    716: ('      if (xff0 < real(0.)) {',
        '      if (xff0 < -real(1.e30)) {'),
    717: ('        const real qmem2 = real(2.) * thresh / qmem;',
        '        const real qmem2 = thresh / qmem;'),
    718: ('      if (omeg[k] < -real(1.e-6) && frh >= real(0.99) && sig < real(0.091)) ierr = 1200;\n    }\n\n  // GF:1021-1100',
        '      if (omeg[k] < -real(1.e-6) && frh >= real(0.999) && sig < real(0.091)) ierr = 1200;\n    }\n\n  // GF:1021-1100'),
    726: ('  if (ren <= real(2.)) {\n    zt = real(5.5e-5) * libm::pow(ren, real(-real(0.60)));',
        '  if (ren <= real(2.)) {\n    zt = real(5.5e-5) * libm::pow(ren, real(-real(0.61)));'),
    727: ('  const real czil = real(0.085);  // :1054',
        '  const real czil = real(0.075);  // :1054'),
    729: ('bt1_s = real(0.0), bt1_t = -real(0.55), bt1_r = -real(0.565),',
        'bt1_s = real(0.0), bt1_t = -real(0.56), bt1_r = -real(0.565),'),
    736: ('    o.br = c_max(o.br, real(-real(2.0)));',
        '    o.br = c_max(o.br, real(-real(2.5)));'),
    737: ('    o.br = c_max(o.br, real(-real(4.0)));',
        '    o.br = c_max(o.br, real(-real(3.5)));'),
    758: ('m.ch(i) = ch_p[I(i)] * x + (real(1.) - x) * ch_sea[I(i)];',
        'm.ch(i) = ch_p[I(i)] * x + (real(1.) - x) * ch_p[I(i)];'),
    759: ('      for (int k = kts; k <= kte; ++k) sqs1[k] = qs_hv[k] / (real(1.) + qs_hv[k]);',
        '      for (int k = kts; k <= kte; ++k) sqs1[k] = qs_hv[k] / (real(1.) + qv_hv[k]);'),
    761: ('        const real ea = -real(10000.) / fmx(p1[k], real(1.));',
        '        const real ea = -real(11000.) / fmx(p1[k], real(1.));'),
    763: ('    qke[kts] = real(1.5) * (ust * ust) * b1pmz_2_3;  // BS:529',
        '    qke[kts] = real(1.4) * (ust * ust) * b1pmz_2_3;  // BS:529'),
    764: ('    const real f2 = b1 * (g1 + g2) - real(3.0) * a1 * (real(1.0) - c2);\n    const real rf1',
        '    const real f2 = b1 * (g1 + g2) - real(3.1) * a1 * (real(1.0) - c2);\n    const real rf1'),
    765: ('  const real h2 = h1 * real(0.5);',
        '  const real h2 = h1 * real(0.4);'),
    766: ('    elf = elf / (real(1.) + (elf / real(800.)));  // BS:1171',
        '    elf = elf / (real(1.) + (elf / real(900.)));  // BS:1171'),
    767: ('  const real Prlimit = real(5.0);  // BS:1649',
        '  const real Prlimit = real(4.0);  // BS:1649'),
    768: ('    qke[k] = fmx(x[k], real(1.e-4));',
        '    qke[k] = fmx(x[k], real(1.e-3));'),
    769: ('      b2l = b2 * real(0.25) * (el[k + 1] + el[k]) / qkw[k];\n    }\n    tsq[k]',
        '      b2l = b2 * real(0.26) * (el[k + 1] + el[k]) / qkw[k];\n    }\n    tsq[k]'),
    771: ('      rh_hack = fmn(rhmax, rhcrit + wt2 * real(0.08) * (real(6.0) + libm::log10(qc[k])));',
        '      rh_hack = fmn(rhmax, rhcrit + wt2 * real(0.09) * (real(6.0) + libm::log10(qc[k])));'),
    772: ('      ql_ice = sgm[k] * (em1 + real(0.66) * q1k + real(0.086) * (q1k * q1k));',
        '      ql_ice = sgm[k] * (em1 + real(0.66) * q1k + real(0.087) * (q1k * q1k));'),
    773: ('    if (qvflux < real(0.0)) qvflux = fmx(qvflux, (fmn(real(0.9) * I.sqv[kts] - real(1e-8), real(0.0)) / dtz[kts]));',
        '    if (qvflux < -real(1.0)) qvflux = fmx(qvflux, (fmn(real(0.9) * I.sqv[kts] - real(1e-8), real(0.0)) / dtz[kts]));'),
    774: ('    delt_thv = real(1.25);',
        '    delt_thv = real(1.5);'),
    775: ('  Psig_bl = ((dxdh * dxdh) + real(0.106) * pw) / ((dxdh * dxdh) + real(0.066) * pw + real(0.071));',
        '  Psig_bl = ((dxdh * dxdh) + real(0.116) * pw) / ((dxdh * dxdh) + real(0.066) * pw + real(0.071));'),
    776: ('  const real am_st = real(6.1), bm_st = real(2.5), rbm_st = real(1.) / bm_st, am_unst = real(10.);',
        '  const real am_st = real(6.2), bm_st = real(2.5), rbm_st = real(1.) / bm_st, am_unst = real(10.);'),
    777: ('    const real dummy_psi = real(2.) * libm::log(real(0.5) * (real(1.) + dummy_0)) + libm::log(real(0.5) * (real(1.) + dummy_0 * dummy_0)) -',
        '    const real dummy_psi = real(2.) * libm::log(real(0.51) * (real(1.) + dummy_0)) + libm::log(real(0.5) * (real(1.) + dummy_0 * dummy_0)) -'),
    778: ('  const real diff = real(1.e-6);',
        '  const real diff = real(1.e-3);'),
    779: ('      exc_fac = real(0.58);',
        '      exc_fac = real(0.6);'),
    780: ('        ENT[k][i] = real(0.33) / (fmn(fmx(UPW[k - 1][i], wmin_k), real(0.9)) * l);',
        '        ENT[k][i] = real(0.34) / (fmn(fmx(UPW[k - 1][i], wmin_k), real(0.9)) * l);'),
    781: ('      thetav[k] = th1[k] * (real(1.) + real(0.608) * sqv1[k]);',
        '      thetav[k] = th1[k] * (real(1.) + c.p608 * sqv1[k]);'),
    782: ('    rmol1 = -c.karman * c.gtr * fltv / fmx(ust1 * ust1 * ust1, real(1.0e-6));  // BM:823',
        '    rmol1 = -c.karman * c.gtr * flt / fmx(ust1 * ust1 * ust1, real(1.0e-6));  // BM:823'),
    783: ('        initialize_qke = qke1[kts] < real(0.0002);',
        '        initialize_qke = true;'),
    784: ('    dx_p[I(i)] = len_disp / libm::pow(m.meshDensity(i), real(0.25));',
        '    dx_p[I(i)] = len_disp / libm::mvec_pow(m.meshDensity(i), real(0.25));'),
    870: ('  if (!(mp.mynn_const.cp > real(0.)) || !(mp.mynn_const.grav > real(0.)) || !(mp.mynn_const.r_d > real(0.)))',
        '  if (false)'),
    875: ('  return m.nCells % 2 != 0 && m.meshDensity(m.nCells) != real(1.0);',
        '  return m.meshDensity(m.nCells) != real(1.0);'),
    876: ('      m.meshScalingDel2(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.25));',
        '      m.meshScalingDel2(iEdge) = real(1.0) / libm::pow((m.meshDensity(cell1) + m.meshDensity(cell2)) / real(2.0), real(0.26));'),
    877: ('    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), real(0.25));',
        '    dx_p(i) = m.config_len_disp / libm::pow(m.meshDensity(i), real(0.26));'),
    882: ('      rtheta_m(k, iCell) = theta(k, iCell) * rho_zz(k, iCell) * (real(1.0) + kRvord * scalars(index_qv, k, iCell));',
        '      rtheta_m(k, iCell) = theta(k, iCell) * rho_zz(k, iCell) * (real(1.0) + scalars(index_qv, k, iCell));'),
    887: ('      const real rayleigh_damping_coef = laplacian_filter_coef / real(5.0);',
        '      const real rayleigh_damping_coef = laplacian_filter_coef / real(4.0);'),
    888: ('      for (int k = 2; k <= nVertLevels; ++k) w(k, iCell) = real(0.0);  // :7892-7893',
        '      for (int k = 3; k <= nVertLevels; ++k) w(k, iCell) = real(0.0);  // :7892-7893'),
    890: ('const real u_positive = m.dvEdge(iEdge) * std::fabs(u_direction + real(0.5));',
        'const real u_positive = m.dvEdge(iEdge) * std::fabs(u_direction + real(0.25));'),
    904: ('  constexpr real tconst = real(0.6);',
        '  constexpr real tconst = real(0.5);'),
    905: ('libm::pow(real(1.) + libm::pow(con5 * q2, real(0.75)), real(0.333));',
        'libm::pow(real(1.) + libm::pow(con5 * q2, real(0.75)), real(0.334));'),
    906: ('    if (xice(iCell) > real(0.)) seaice(iCell) = real(1.);',
        '    if (xice(iCell) >= real(0.)) seaice(iCell) = real(1.);'),
    907: ('      tmn(iCell) = real(271.4);',
        '      tmn(iCell) = real(271.5);'),
    915: ('      const real thresh = real(1.e-06);',
        '      const real thresh = real(1.e-05);'),
    919: ('    for (int iCell = 1; iCell <= nCells; ++iCell) m.nca(iCell) = -real(100.);',
        '    for (int iCell = 1; iCell <= nCells; ++iCell) m.nca(iCell) = real(0.);'),
    925: ('      snowh = snow * real(0.01);',
        '      snowh = snow * real(0.005);'),
    944: ('      const real TC = TK - real(273.16);',
        '      const real TC = TK - real(273.15);'),
    948: ('    qfx[i] = sel_gt(qfx[i], real(0.));',
        ''),
    949: ('        psim[i] = -real(5.0) * br[i] * gz1oz0[i] / (real(1.1) - real(5.0) * br[i]);',
        '        psim[i] = -real(5.0) * br[i] * gz1oz0[i] / (real(1.2) - real(5.0) * br[i]);'),
    950: ('    const real X = libm::mvec_pow(1 - real(16.) * ZOLN, real(0.25));',
        '    const real X = libm::pow(1 - real(16.) * ZOLN, real(0.25));'),
    951: ('    if ((xland[i] - real(1.5)) < real(0.)) ust[i] = sel_gt(ust[i], real(0.1));',
        ''),
    971: ('    rc = sel_max(real(2.51E-6), sel_min(real(1.5) * (real(1.0) / lamdac), c::re_qc_max));',
        '    rc = sel_max(real(2.51E-6), sel_min(real(1.4) * (real(1.0) / lamdac), c::re_qc_max));'),
    973: ('      snow_mass_factor = (real(130.0) / resnow[k - 1]) * (real(130.0) / resnow[k - 1]);',
        ''),
    974: ('          inu_c = detail::i_min(15, detail::nint(RK(1000.E6) / nc) + 2);',
        '          inu_c = detail::i_min(15, detail::nint(RK(1000.E6) / nc) + 3);'),
    975: ('        re_qs = c_max(RK(5.01E-6), c_min(RK(0.5) * (smoc / smob), RK(999.E-6)));',
        '        re_qs = c_max(RK(5.01E-6), c_min(RK(0.51) * (smoc / smob), RK(999.E-6)));'),
    1023: ('  for (int k = 1; k <= m.nOznLevels; ++k) m.pin(k) = m.pin(k) * real(100.);',
        ''),
    1059: ('LES_MODEL_NONE) ? real(1.0) : real(0.0);  // DM:686-687',
        'LES_MODEL_NONE) ? real(0.0) : real(0.0);  // DM:686-687'),
    1060: ('libm::pow(tke, real(1.5)) / diss_length;',
        'libm::pow(tke, real(1.0)) / diss_length;'),
    1068: ('    if (icld == 5 && cldf_of(l) == real(0.0) && cldf_of(l - 1) > real(0.0)) return real(0.0);\n',
        ''),
    1076: ('      qdiv = real(1.0);  // BS:1967',
        ''),
    1112: ('      if (f_nifa) rnifablten(i, k) = mixn ? dqnifa1[k] : real(0.);',
        '      if (f_nifa) rnifablten(i, k) = real(0.);'),
    1122: ('  if (c.config_microphysics_top != real(45000.0)) no("config_microphysics_top /= 45000");',
        '  ;'),
    1130: ('    if (m.meshDensity(iCell) != real(1.0))\n      throw Error("dycore: a variable-resolution',
        '    if (false)\n      throw Error("dycore: a variable-resolution'),
    1139: ('          SoilClay[k - 1] = real(0.01) * P.soilcomp(nsoil + k, i);',
        '          SoilClay[k - 1] = real(0.01) * P.soilcomp(k, i);'),
    1151: ('    if (!(mn == real(0.) && mx == real(0.))) {',
        '    if (false) {'),
    1172: ('    if (c.config_knob_ugwp_tauamp != real(0.13e-3)) no("config_knob_ugwp_tauamp /= 0.13e-3");',
        ''),
}
for _i, (_old, _new) in FP32_LITERAL_RETARGETS.items():
    MUTATIONS[_i] = (MUTATIONS[_i][0], _old, _new, MUTATIONS[_i][3])
# the statements rewritten otherwise (the reason before each)
# 8: the type check now lets the FP32 build's float read of a double variable through (real_converted)
MUTATIONS[8] = (MUTATIONS[8][0], '  if (vi.type != want && !real_converted(rv, vi.type)) {',
                 '  if (false) {', MUTATIONS[8][3])
# 98: get_double became get_real (FP32 build)
MUTATIONS[98] = (MUTATIONS[98][0], '    buf = f.get_real(rv.name, record);',
                 '    buf = f.get_real(rv.name, record), buf[0] = buf[0] * real(0.5);', MUTATIONS[98][3])
# 219: the float arg() of the FP32 build has the same barrier: the double one is named
MUTATIONS[219] = (MUTATIONS[219][0], 'CPPMPAS_FORCEINLINE double arg(double x) {\n#if (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDA_ARCH__) && !defined(__HIP_DEVICE_COMPILE__)\n  asm("" : "+x"(x));',
                 'CPPMPAS_FORCEINLINE double arg(double x) {\n#if (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDA_ARCH__) && !defined(__HIP_DEVICE_COMPILE__)\n', MUTATIONS[219][3])
# 405: std::vector<double> became std::vector<real>
MUTATIONS[405] = (MUTATIONS[405][0], '    std::vector<real> local(ref.r->data(), ref.r->data() + ref.r->size());',
                 '    std::vector<real> local(ref.r->size(), real(1.0));', MUTATIONS[405][3])
# 408: put_att_double became put_att_real
MUTATIONS[408] = (MUTATIONS[408][0], '    f.put_att_real("", "sphere_radius", m.sphere_radius);',
                 '    f.put_att_real("", "sphere_radius", m.sphere_radius * (1 + 1e-15));', MUTATIONS[408][3])
# 535: the lane rule moved to libm::mvec_lane
MUTATIONS[535] = (MUTATIONS[535][0], 'CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }',
                 'CPPMPAS_HD inline bool lane(int i, int n) { return false && ::cppmpas::libm::mvec_lane(i, n); }', MUTATIONS[535][3])
# 536: double became real
MUTATIONS[536] = (MUTATIONS[536][0], 'CPPMPAS_HD inline real rpow(real a, real b) { return ::cppmpas::libm::pow(a, b); }',
                 'CPPMPAS_HD inline real rpow(real a, real b) { return ::cppmpas::libm::mvec_pow(a, b); }', MUTATIONS[536][3])
# 562: literal real()
MUTATIONS[562] = (MUTATIONS[562][0], '        const real arg = sel_max(real(-6.9), -alpha0 * qcld / denom);',
                 '        const real arg = sel_max(real(-6.8), -alpha0 * qcld / denom);', MUTATIONS[562][3])
# 603: the ratio in double (FP32 kinds)
MUTATIONS[603] = (MUTATIONS[603][0], '        const double fmelt_s = c_max(0.005, c_min(1.0 - double(rs[k] / rs[k_0]), 0.99));',
                 '        const double fmelt_s = c_max(0.05, c_min(1.0 - double(rs[k] / rs[k_0]), 0.99));', MUTATIONS[603][3])
# 604: the ratio in double (FP32 kinds)
MUTATIONS[604] = (MUTATIONS[604][0], '        const double fmelt_g = c_max(0.005, c_min(1.0 - double(rg[k] / rg[k_0]), 0.99));',
                 '        const double fmelt_g = c_max(0.05, c_min(1.0 - double(rg[k] / rg[k_0]), 0.99));', MUTATIONS[604][3])
# 605: real() around the product
MUTATIONS[605] = (MUTATIONS[605][0], '    dBZ[k] = real(10. * (lane ? libm::mvec_log10(ze) : libm::log10(ze)));',
                 '    dBZ[k] = real(10. * libm::log10(ze));', MUTATIONS[605][3])
# 608: CPPMPAS_GT32 comparison
MUTATIONS[608] = (MUTATIONS[608][0], '        dBZ1d[k - 1] = CPPMPAS_GT32(-real(35.), dBZ1d[k - 1]) ? -real(35.) : dBZ1d[k - 1];',
                 '        dBZ1d[k - 1] = CPPMPAS_GT32(-real(30.), dBZ1d[k - 1]) ? -real(30.) : dBZ1d[k - 1];', MUTATIONS[608][3])
# 615: literal real()
MUTATIONS[615] = (MUTATIONS[615][0], '  const real X = sel_gt(xt, real(-80.));\n  real ESI',
                 '  const real X = sel_gt(xt, real(-60.));\n  real ESI', MUTATIONS[615][3])
# 621: the pairs over the cells are libm::mvec_lane's rule now
MUTATIONS[621] = (MUTATIONS[621][0], '  (libm::mvec_lane((iCell) - 1, nCells) ? libm::mvec_exp(',
                 '  (false ? libm::mvec_exp(', MUTATIONS[621][3])
# 625: the pairs over the levels are libm::mvec_lane's rule now
MUTATIONS[625] = (MUTATIONS[625][0], '        const real le = libm::mvec_lane(k - 1, nVertLevels) ? libm::mvec_log(',
                 '        const real le = false ? libm::mvec_log(', MUTATIONS[625][3])
# 633: libm::mvec_lane
MUTATIONS[633] = (MUTATIONS[633][0], '    const bool lane = libm::mvec_lane(icol - 1, ncol);',
                 '    const bool lane = false;', MUTATIONS[633][3])
# 640: libm::mvec_lane
MUTATIONS[640] = (MUTATIONS[640][0], '      const real lg = libm::mvec_lane(k - 1, nVertLevels) ? libm::mvec_log(',
                 '      const real lg = false ? libm::mvec_log(', MUTATIONS[640][3])
# 654: libm::mvec_lane
MUTATIONS[654] = (MUTATIONS[654][0], '    const bool lane = libm::mvec_lane(k - 1, nk);',
                 '    const bool lane = false;', MUTATIONS[654][3])
# 678: the 2-lane pow is kpow's (i, n) = (0, 2); n = 1 gives the scalar pow
MUTATIONS[678] = (MUTATIONS[678][0], '              (kpow(lamr + fv_r, double(-P.cre[5]), 0, 2));',
                 '              (kpow(lamr + fv_r, double(-P.cre[5]), 0, 1));', MUTATIONS[678][3])
# 713: CPPMPAS_LT32 comparison
MUTATIONS[713] = (MUTATIONS[713][0], '    mu_c(iCell) = CPPMPAS_LT32(real(15.), a) ? real(15.) : a;',
                 '    mu_c(iCell) = CPPMPAS_LT32(real(16.), a) ? real(16.) : a;', MUTATIONS[713][3])
# 728: CPPMPAS_GT32 comparison
MUTATIONS[728] = (MUTATIONS[728][0], '  if (CPPMPAS_GT32(ren2, real(1000.))) ren2 = real(1000.);',
                 '  if (CPPMPAS_GT32(ren2, real(900.))) ren2 = real(900.);', MUTATIONS[728][3])
# 730: CPPMPAS_GT32 comparison
MUTATIONS[730] = (MUTATIONS[730][0], '  if (CPPMPAS_GT32(z0zt, real(100.0))) z0zt2 = real(100.);',
                 '  if (CPPMPAS_GT32(z0zt, real(90.0))) z0zt2 = real(90.);', MUTATIONS[730][3])
# 966: libm::mvec_lane
MUTATIONS[966] = (MUTATIONS[966][0], '        const bool lane = libm::mvec_lane(lk, nk);',
                 '        const bool lane = false;', MUTATIONS[966][3])
# 1072: a whole set is now any of mynn_sets() (3247740)
MUTATIONS[1072] = (MUTATIONS[1072][0], '  bool whole = false;\n  for (const auto& set : mynn_sets())\n    whole = whole ||',
                 '  bool whole = true;\n  for (const auto& set : mynn_sets())\n    whole = whole ||', MUTATIONS[1072][3])
# 1134: the rank rule is 2 or 4 ranks now (c43ce15); the mutant still accepts 10 ranks
MUTATIONS[1134] = (MUTATIONS[1134][0], '      if (par::size() != 2 && par::size() != 4)\n',
                 '      if (par::size() != 2 && par::size() != 4 && par::size() < 10)\n', MUTATIONS[1134][3])
# 1175: double became real
MUTATIONS[1175] = (MUTATIONS[1175][0], '    const real zgrow = vector_lane(jk - km1, nloop) ? libm::mvec_exp(zmetk) : libm::exp(zmetk);\n    const real ritur = bn2[jk] / shr2;\n    const real kamp',
                 '    const real zgrow = libm::exp(zmetk);\n    const real ritur = bn2[jk] / shr2;\n    const real kamp', MUTATIONS[1175][3])
# 1194: the Noah-MP check accepts the defaults only now (3247740)
MUTATIONS[1194] = (MUTATIONS[1194][0], '  if (changed == 0) return "";',
                 '  if (true) return "";', MUTATIONS[1194][3])
# 1270: the suite's name in the FP32 message (one statement for both suites)
MUTATIONS[1270] = (MUTATIONS[1270][0], '        no32("a scheme other than \'suite\' with config_physics_suite = \'" + c.config_physics_suite + "\'");',
                 '        no32("a scheme other than \'suite\' with config_physics_suite = \'mesoscale_reference\'");', MUTATIONS[1270][3])
# 1271: the FP32 MYNN check accepts the whole option sets now
MUTATIONS[1271] = (MUTATIONS[1271][0], '    if (!whole)\n      throw Error("physics: the MYNN option " + v[0] + " (a config_mynn_* value off',
                 '    if (false)\n      throw Error("physics: the MYNN option " + v[0] + " (a config_mynn_* value off', MUTATIONS[1271][3])
# 1273: RGDT / RGL meshes accepted
MUTATIONS[1273] = (MUTATIONS[1273][0], '    if (suite && ((m.nCells != 10242 && m.nCells != 40962 && m.nCells != 3621) || m.nVertLevels != 55))',
                 '    if (suite && ((m.nCells != 10242 && m.nCells != 40962 && m.nCells != 3621)))', MUTATIONS[1273][3])
# 1274: RGDT / RGL meshes accepted
MUTATIONS[1274] = (MUTATIONS[1274][0], '    if (suite && ((m.nCells != 10242 && m.nCells != 40962 && m.nCells != 3621) || m.nVertLevels != 55))',
                 '    if (suite && (m.nVertLevels != 55))', MUTATIONS[1274][3])
# 1278: OML and urban physics accepted in FP32 (RGOML, RGURB); err_fp32_dycore_oml1d removed
MUTATIONS[1278] = (MUTATIONS[1278][0], '    if (c.physics_option_changed)\n      no32(',
                 '    if (false)\n      no32(', ['err_fp32_dycore_overlap'])
# 1291: both suites' single changes in one statement
MUTATIONS[1291] = (MUTATIONS[1291][0], '      if (*x != "suite" && !fp32_single_change(x))',
                 '      if (false)', MUTATIONS[1291][3])
RETIRED.update({
    398: 'the same mutant (sel_min, 4 -> 1) is 1243',
    540: "the same mutant (the WSM6 call's column count -> 1) is 1226",
    1165: 'the GOCART-aerosol refusal with convection_permitting is gone (RGCPTHAG accepted, c43ce15); err_RGTHAG_cp removed',
    1166: 'the GOCART-aerosol refusal on several ranks is gone (RGTHAGP4 accepted, c43ce15); mpi_physics_thompson_aerosols now runs it',
    1249: "the FP32 build's physics-suite refusal is gone: both suites run in FP32; the per-scheme check is mutant 1291",
    1259: 'the FP32 per-scheme checks of the two suites are one statement now (fp32_single_change), mutant 1291',
    1260: "the FP32 build's SST-update refusal is gone (RGSST, mpas842-sgl-rgsst-002, accepted)",
    1275: "the FP32 build's LES refusal is gone (SCLES, SCTKE: mpas842-sgl-scles-002, sctke-002)",
    1276: "the FP32 build's LBC refusal is gone (RGL, RGLR: mpas842-sgl-rgl-002, rglr-002)",
    1277: "the FP32 build's IAU refusal is gone (RGIAU, mpas842-sgl-rgiau-002)",
})

# the sweep of 058745a: 1208 / 1210 and 1209 stop RGXMP's / RGXLW's run (its comparison is then Not Run, not failed;
# runs 48311651991, 48312717860, 48311672614): the run is the test that fails
MUTATIONS[1208] = MUTATIONS[1208][:3] + (["dycore_run_RGXMP"],)
MUTATIONS[1209] = MUTATIONS[1209][:3] + (["dycore_run_RGXLW"],)
MUTATIONS[1210] = MUTATIONS[1210][:3] + (["dycore_run_RGXMP"],)
RETIRED[831] = ("equivalent: evapo's nroot < 1 (sf_noah.hpp:530) is reached by no input since c43ce15: the driver refuses "
                "shdfac > 0 with xlai <= 0 (kFatalNoahNoLeavesPc, :1513) and with nroot < 1 (kFatalNoahNoRootsCanres, "
                ":1515) before nopac / snopac (:1548, :1560) with the same cur_shdfac and nroot (survived, run 48266887652)")
# the direct observers of the SC microphysics' exner and rtheta_p (the step files hold neither, tests/CMakeLists.txt:407):
# the restart file's exner and rtheta_p
MUTATIONS[527] = MUTATIONS[527][:3] + (MUTATIONS[527][3] + ["dycore_SC_restart_exner"],)
MUTATIONS[530] = MUTATIONS[530][:3] + (MUTATIONS[530][3] + ["dycore_SC_restart_rtheta_p"],)

# the survivors of the 1.1.0 sweep. 601: a restart file's tvxy with another _FillValue than the Registry's (MPAS
# writes the value the file has, mpas_io_streams.F:4346-4360; the fallback writes the Registry's). 1269: satvap at the
# binary32 temperature 273.155 - 20, where a double subtraction moves the ice / water switch (GF:4130-4131)
MUTATIONS[601] = MUTATIONS[601][:3] + (["dycore_RGNMP_restart_fillvalue"],)
MUTATIONS[1269] = MUTATIONS[1269][:3] + (["fp32_gf_satvap"],)
# 1266: the dissipative heating's lanes reach rthblten in the MYNN column cases of seeds 50 and 51 (run 48707067457);
# the 24 h FP32 forecast and restart run see them too (fp32_dycore_RGCP24_all, fp32_dycore_RGCPR_restart_all, label
# long, run 48704182292), steps 0-10 and the 2 h forecast do not
MUTATIONS[1266] = MUTATIONS[1266][:3] + (["fp32_mynn_column"],)
RETIRED[1289] = ("unreachable: fp32_single_change's last 'return false' (core_atmosphere/atm_dycore.cpp, mesoscale_reference) "
                 "is reached by no namelist: read_dycore_config takes the scheme selectors from effective_namelist, whose "
                 "canonical_physics (core/namelist.cpp:393-591) accepts only the verified selector sets, and for "
                 "mesoscale_reference every value other than 'suite' in those sets ('off' for the convection, GWDO, "
                 "cloud fraction, longwave, microphysics or land surface; cu_kain_fritsch, cu_tiedtke, bl_ugwp_gwdo, "
                 "sf_noahmp, cld_fraction_thompson, mp_thompson_aerosols, sf_monin_obukhov, cam_lw, cam_sw, bl_mynn) "
                 "returns at an earlier line of the lambda (survived, run 48323616668)")
# 601's line is gone: the writer no longer copies a pool field's file attributes; field_atts writes the Registry's
# list with the file's values (its _FillValue: mutant 1339, the same test)
RETIRED[601] = "the pool fields' attribute copy is gone (io/mpas_writer.cpp field_atts); the _FillValue read is mutant 1339"
# FP32 on variable-resolution meshes and other mesh sizes: meshScalingRegionalCell's lanes (libm::mvec_lane: the single
# build's four, the double build's pairs), the FP32 mesh refusals, the scalar tail cells no reference runs. Stale
# fragments of this change (the old lines): 152, 428, 875, 1272, 1273, 1274, 1292
MUTATIONS += [
    ("src/core_atmosphere/atm_init.cpp", "      const real p = libm::mvec_lane(iCell - 1, nCells) ? libm::mvec_pow(",
     "      const real p = false ? libm::mvec_pow(", ["initdump_RGV48_meshScalingRegionalCell", "fp32_initdump_RGV48_all"]),
    ("src/core_atmosphere/atm_init.cpp", "      const real p = libm::mvec_lane(iCell - 1, nCells) ? libm::mvec_pow(",
     "      const real p = iCell - 1 < 2 * (nCells / 2) ? libm::mvec_pow(", ["fp32_initdump_RGV48_all"]),
    ("src/core_atmosphere/atm_dycore.cpp", '    if (varres && c.config_physics_suite != "mesoscale_reference")',
     "    if (false)", ["err_fp32_mesh_density"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (varres && c.config_apply_lbcs)", "    if (false)",
     ["err_fp32_mesh_density_lbc"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (suite && ((m.nCells % 4 != 1 && m.nCells % 4 != 2) || m.nVertLevels != 55))",
     "    if (suite && (m.nVertLevels != 55))", ["err_fp32_mesh_cells"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (suite && ((m.nCells % 4 != 1 && m.nCells % 4 != 2) || m.nVertLevels != 55))",
     "    if (suite && ((m.nCells % 4 != 1 && m.nCells % 4 != 2)))", ["err_fp32_mesh_levels"]),
    ("src/core_atmosphere/atm_init.cpp", "  const int verified = m.nCells >= libm::kLanes ? 2 : 0;",
     "  const int verified = m.nCells >= libm::kLanes ? 3 : 0;", ["unit_fp32_mesh_scaling_tail"]),
    ("src/core_atmosphere/atm_init.cpp", "  const int verified = m.nCells >= libm::kLanes ? 2 : 0;",
     "  const int verified = 2;", ["unit_fp32_mesh_scaling_tail"]),
    ("src/core_atmosphere/atm_init.cpp", "  const int first = libm::kLanes * (m.nCells / libm::kLanes) + 1;",
     "  const int first = libm::kLanes * (m.nCells / libm::kLanes) + 2;", ["unit_mesh_scaling_tail"]),
    ("src/core_atmosphere/atm_dycore.cpp", "  if (c.config_h_ScaleWithMesh && mesh_scaling_tail_unverified(m))\n#if",
     "  if (false)\n#if", ["unit_dycore"]),
]

# the merge of the two 1.2 branches: the FP32 init's refusal of every variable-resolution mesh (1331's check) gave way
# to the single build's lane rule (mesh_scaling_tail_unverified: RGV48's single references run the _ZGVbN4vv_powf lanes
# and two scalar tail cells); 1331's fragment is now that rule's loop over the unverified tail cells, which the unit
# tests of the rule check in both builds
MUTATIONS[1331] = MUTATIONS[1331][:3] + (["unit_mesh_scaling_tail", "unit_fp32_mesh_scaling_tail", "unit_init_guards"],)

# the pre-run check of a stream's pool fields accepts the fields a physics port keeps in the pools (io/mpas_reader.cpp
# port_pool_field: the MYNN cases' TKE budget, written by RGMY*'s streams): 1312's line now has that clause
MUTATIONS[1312] = ("src/io/mpas_reader.cpp", "      if (!in_default_streams(name) && !port_pool_field(name))\n",
                   "      if (false)\n", MUTATIONS[1312][3])
MUTATIONS += [
    ("src/io/mpas_reader.cpp", "      if (!in_default_streams(name) && !port_pool_field(name))\n",
     "      if (!in_default_streams(name))\n", ["write_fields_port_pool"]),
]

# FP32 on several ranks: the physics' scalar cell tail of each rank's owned cells (atm_dycore.cpp
# check_dycore_supported: nCellsSolve % 4 = 1 or 2, also 0 on several ranks; 3 refused). Stale fragments of this change
# (the old line): the two nCells % 4 mutants of the FP32 mesh refusals above (1345, 1346 since the merge into 1.2)
MUTATIONS += [
    ("src/core_atmosphere/atm_dycore.cpp",
     "    if (suite && ((tail != 1 && tail != 2 && !(several_ranks && tail == 0)) || m.nVertLevels != 55))",
     "    if (suite && ((tail != 1 && tail != 2) || m.nVertLevels != 55))",
     ["fp32_mpi_tail0_accepted"]),  # its compares only go "not run": their fixture is refused
    ("src/core_atmosphere/atm_dycore.cpp",
     "    if (suite && ((tail != 1 && tail != 2 && !(several_ranks && tail == 0)) || m.nVertLevels != 55))",
     "    if (suite && ((tail != 1 && tail != 2 && !several_ranks) || m.nVertLevels != 55))",
     ["fp32_mpi_err_tail3"]),
]

# the FP32 GOCART refusal on one rank only (tools/cppmpas.cpp): the 4-rank single reference RGTHAGP4 runs them
MUTATIONS += [
    ("tools/cppmpas.cpp", "      if (par::size() == 1)\n        throw Error(\"run: mp_thompson_aerosols with the init's GOCART",
     "      if (true)\n        throw Error(\"run: mp_thompson_aerosols with the init's GOCART", ["fp32_mpi_gocart_accepted"]),
    ("tools/cppmpas.cpp", "      if (par::size() == 1)\n        throw Error(\"run: mp_thompson_aerosols with the init's GOCART",
     "      if (false)\n        throw Error(\"run: mp_thompson_aerosols with the init's GOCART", ["err_fp32_gocart"]),
]

# MYNN's NaN contracts (the nan points of tests/mynn_column/nan_points.c against MPAS's own routines, and the NaN cases
# of tests/mynn_column/run_check.sh) and the CMake flag variables (tests/check_cmake_flag_vars.py: GPU mutant 10 as a
# CPU mutant). Stale fragments of this change (the lines it rewrote): 761, 768, 771, 782.
BLM = "src/physics/bl_mynn.hpp"
MC2 = ["mynn_column", "fp32_mynn_column"]
MUTATIONS += [
    ("CMakeLists.txt", "  enable_language(CUDA)\n", "  enable_language(CUDA)\n  set(CMAKE_CUDA_FLAGS_RELEASE \"-O3\")\n",
     ["unit_cmake_flag_vars"]),
    (BLM, "fmn(real(3500.), PBL1 + real(500.));", "fmn(PBL1 + real(500.), real(3500.));", MC2),
    (BLM, "    real dummy_11 = -(real(0.33333) * am_unst * libm::pow(dummy_0, -real(0.6666667)));",
     "    real dummy_11 = -real(0.33333) * am_unst * libm::pow(dummy_0, -real(0.6666667));", MC2),
    (BLM, "    real dummy_11 = -(real(0.33333) * ah_unst * libm::pow(dummy_0, -real(0.6666667)));",
     "    real dummy_11 = -real(0.33333) * ah_unst * libm::pow(dummy_0, -real(0.6666667));", MC2),
    (BLM, "  const real maxqke = fmx(real(0.), qke1D[kts]);", "  const real maxqke = fmx(qke1D[kts], real(0.));", MC2),
    (BLM, "    rmol1 = -(c.karman * c.gtr * fltv / fmx(ust1 * ust1 * ust1, real(1.0e-6)));",
     "    rmol1 = -c.karman * c.gtr * fltv / fmx(ust1 * ust1 * ust1, real(1.0e-6));", MC2),
]

# OPM127 review fixes. The lines 761, 768, 771 and 782 mutated were rewritten by this branch: their mutants retargeted
# to the new lines (same bugs). New: the assembler dialects of mul_dst / add_dst, the configure-time refusal of a
# flag variable set by the project, and check_cmake_flag_vars.py's reading of quoted names.
MUTATIONS[761] = (BLM, "        const real ea = ln ? -real(10000.) / fmx(p1[k], real(1.)) : -(real(10000.) / fmx(real(1.), p1[k]));",
                  "        const real ea = ln ? -real(11000.) / fmx(p1[k], real(1.)) : -(real(11000.) / fmx(real(1.), p1[k]));",
                  ["mynn_column"])
MUTATIONS[768] = (BLM, "fmx(real(1.e-4), x[k]) : fmx(x[k], real(1.e-4));", "fmx(real(1.e-4), x[k]) : fmx(x[k], real(1.e-3));",
                  ["mynn_column"])
MUTATIONS[771] = (BLM, "      rh_hack = fmn(rhcrit + wt2 * real(0.08) * (real(6.0) + libm::log10(qc[k])), rhmax);",
                  "      rh_hack = fmn(rhcrit + wt2 * real(0.09) * (real(6.0) + libm::log10(qc[k])), rhmax);", ["mynn_column"])
MUTATIONS[782] = (BLM, "    rmol1 = -(c.karman * c.gtr * fltv / fmx(ust1 * ust1 * ust1, real(1.0e-6)));",
                  "    rmol1 = -(c.karman * c.gtr * flt / fmx(ust1 * ust1 * ust1, real(1.0e-6)));", ["mynn_column"])
MUTATIONS += [
    (BLM, 'asm("{mulsd %1, %0|mulsd %0, %1}" : "+x"(a) : "x"(b));', 'asm("mulsd %1, %0" : "+x"(a) : "x"(b));',
     ["unit_mynn_dst_order_intel"]),
    (BLM, 'asm("{mulss %1, %0|mulss %0, %1}" : "+x"(a) : "x"(b));', 'asm("mulss %1, %0" : "+x"(a) : "x"(b));',
     ["unit_fp32_mynn_dst_order_intel"]),
    ("CMakeLists.txt", '      if(DEFINED CACHE{${_v}} AND NOT "${${_v}}" STREQUAL "$CACHE{${_v}}")',
     '      if(FALSE)', ["cmake_flag_vars_shadow"]),
    ("tests/check_cmake_flag_vars.py", "        if c == '\"' and not cur:\n            s, i = quoted(text, i)",
     "        if False:\n            s, i = quoted(text, i)", ["unit_cmake_flag_vars_selftest"]),
]

# output fields (io/mpas_reader.cpp field_ref / check_field_writable): the pool fields a port holds are those the
# run's ports allocate before the run (physics_register_pool_fields; port_pool_field's hand list is gone), the
# diagnostics without a port are refused before the run (tend_u_phys and dtheta_dt_mp included), a dimension no file
# has (LATS) is refused before the run, an input field the file lacks keeps its Registry default (soilcomp), a
# var_array other than scalars is refused with its reason, and the year-end window ends at the last step's start.
# Stale fragments of this change (their lines moved or changed): 475 (--write-fields check, now
# check_field_writable), 856 (snowh, now in sfclayer_pool_views), 1312 and 1351 (port_pool_field), 1313 (the scratch
# check, now before the pools); the first, third and fourth entries below take over 475, 1312 and 1313
# (appended as 1356-1365 on their branch; 1366-1375 after the MYNN NaN entries above, which took 1356-1365)
MUTATIONS += [
    ("tools/cppmpas.cpp", "    for (const auto& w : a.write_fields) check_field_writable(in, w);", "",
     ["err_write_fields_ngw_dims", "err_dycore_write_fields"]),
    ("src/physics/mpas_atmphys_driver.cpp", '    q.snowh = cv(p.R("snowh"));', '    q.snowh = cv(p.R("snow"));',
     ["dycore_RGCP_step1_qv"]),
    ("src/io/mpas_reader.cpp", "      if (!in_default_streams(name))\n", "      if (false)\n",
     ["err_write_fields_unheld", "err_stream_field_unheld"]),
    ("src/io/mpas_reader.cpp", "  if (is_scratch_var(name))\n", "  if (false)\n", ["err_write_fields_scratch"]),
    ("src/physics/mpas_atmphys_driver.cpp", "  physics_register_pool_fields(r, m, s, d, p);\n", "",
     ["write_fields_port_pool"]),
    ("src/io/mpas_reader.cpp", "  if (const char* why = diag::unported_diagnostic_field(name))\n",
     "  if (const char* why = nullptr)\n", ["err_write_fields_pv_budget", "err_write_fields_tend_u_phys"]),
    ("src/io/mpas_reader.cpp", "      if (!writer_handles_dim(in.mesh, d))\n", "      if (false)\n",
     ["err_write_fields_ngw_dims"]),
    ("src/io/mpas_reader.cpp", "      if (dims_known) {\n", "      if (false) {\n", ["dycore_RGNMP_soil_absent"]),
    ("src/io/mpas_streams.cpp", "            if (v.array == f)\n", "            if (false)\n",
     ["err_stream_var_array_aerosols"]),
    ("tools/cppmpas.cpp", "std::max<long long>(a.steps - 1, 0)", "std::max<long long>(a.steps, 0)",
     ["physics_year_end_last_step"]),
]

# FP32 on several ranks, the review of cb9f792: each rank's owned-cell tail accepted only with the rank count and
# lateral-boundary setting of a single reference that runs it (atm_dycore.cpp fp32_suite_owned_cells_verified, its
# call), Kessler on SC's mesh only (fp32_kessler_mesh_verified), the accepted runs' comparisons (fp32_mpi_tail0_accepted:
# steps 0-1 against rgp4-001; fp32_mpi_gocart_accepted: every rank keeps the GOCART aerosols, steps 0-1 against
# rgthagp4-001), cppmpas_fp32_mpi's host libm imports and the FP32 column work buffer on the CPU. Stale fragments of
# this change (the old tail line): the two tail-rule mutants appended before the GOCART ones above (1352, 1353)
# (appended as 1356-1364 on their branch; 1376-1384 after the MYNN NaN entries (1356-1365) and the output-field
# entries (1366-1375) above)
DY = "src/core_atmosphere/atm_dycore.cpp"
MUTATIONS += [
    # tail 2 accepted on 4 ranks without the lateral boundaries
    (DY, "  if (nranks == 4) return lbcs ? (tail == 1 || tail == 2) : (tail == 0 || tail == 1);",
     "  if (nranks == 4) return lbcs ? (tail == 1 || tail == 2) : (tail == 0 || tail == 1 || tail == 2);",
     ["unit_fp32_owned_cells", "fp32_mpi_err_tail2"]),
    # one rank: the lateral boundaries' tail 1 accepted without them, and tail 2 with them
    (DY, "  if (nranks == 1) return lbcs ? tail == 1 : tail == 2;", "  if (nranks == 1) return tail == 1 || tail == 2;",
     ["unit_fp32_owned_cells"]),
    # Kessler's mesh not checked
    (DY, "    if (kessler && !fp32_kessler_mesh_verified(nranks, n_solve, m.nVertLevels))", "    if (false)",
     ["fp32_mpi_err_kessler_tail"]),
    # the received halo values in reverse peer order (the halos of a rank with several peers swapped)
    ("src/core/halo.cpp",
     "  for (int p = 0; p < plan.nprocs; ++p) flat.insert(flat.end(), recv[p].begin(), recv[p].end());",
     "  for (int p = plan.nprocs - 1; p >= 0; --p) flat.insert(flat.end(), recv[p].begin(), recv[p].end());",
     ["fp32_mpi_tail0_accepted"]),
    # the init's GOCART aerosols never kept: every rank makes the exponential profiles
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp", "    if (!(mn == real(0.) && mx == real(0.))) {",
     "    if (false) {", ["fp32_mpi_gocart_accepted"]),
    # cppmpas_fp32_mpi without glibc 2.41's float ports for its host code: it imports libm's expf, powf ...
    ("CMakeLists.txt",
     "    add_executable(cppmpas_fp32_mpi tools/cppmpas.cpp tools/par_mpi.cpp src/core/glibc_mathf_host.cpp)",
     "    add_executable(cppmpas_fp32_mpi tools/cppmpas.cpp tools/par_mpi.cpp)", ["unit_fp32_mpi_host_libm"]),
    # the host buffer's launches skip the first column after each chunk (it is never computed)
    (CW, "    for (long c0 = first; c0 <= long(last); c0 += long(cols)) {\n      const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);\n      const ColumnWork w{buf, bpc, int(c0)};",
     "    for (long c0 = first; c0 <= long(last); c0 += long(cols) + 1) {\n      const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);\n      const ColumnWork w{buf, bpc, int(c0)};",
     ["fp32_dycore_RG_budget", "fp32_mpi_dycore_RGP4_budget"]),
    # 611 and 707 on refl10cm_1km_max's line, now through sel_gt (stale: the plain conditional): the maximum dropped,
    # and its operands swapped (a tie of -0.0 / +0.0 and a NaN keep the other one)
    (MC, "      m.refl10cm_1km_max(i) = sel_gt(m.refl10cm_1km(i), m.refl10cm_1km_max(i));",
     "      m.refl10cm_1km_max(i) = m.refl10cm_1km(i);", ["wsm6_column"]),
    (MC, "      m.refl10cm_1km_max(i) = sel_gt(m.refl10cm_1km(i), m.refl10cm_1km_max(i));",
     "      m.refl10cm_1km_max(i) = sel_gt(m.refl10cm_1km_max(i), m.refl10cm_1km(i));", ["wsm6_column"]),
]


# Output fields and the checks before a run (review of the pre-run checks): a constituent named alone in a stream is
# refused as MPAS's stream manager rejects it; a pool field outside the default streams is written only when a
# reference stream writes it (or CPPMPAS 1.1.0 wrote it); a dimension of an active input-stream field that the file
# lacks is fatal as in MPAS's bootstrap; a restart file without a field of its stream is refused; and the refusals a
# run met after step 0 (isobaric diagnostics without temperature, the --write-at files' write checks, a stream with no
# active field, the lbc_in reads, UGWP below 13 km, CAM's co2 years, the drivers' column bounds and OZONE_PLEV.TBL's
# order) are asked before the run. Stale fragments of this change: 1315 (the streams' field check, now
# check_history_request), 1366 (the --write-fields check, now check_history_request), 1373 (dims_known, removed), 282
# (write_history's file_dim loop, removed: check_field_writable's writer_handles_dim refuses the same dimensions
# first); the entries below take over 1315 (the eleventh) and 1366 (the eighth)
# (appended as 1366-1380 on their branch; 1385-1399 after the FP32 several-rank entries (1376-1384) above)
MUTATIONS += [
    ("src/io/mpas_streams.cpp", "      if (const RegistryVar* rv = find_registry_var(f); rv && !rv->array.empty())\n",
     "      if (const RegistryVar* rv = find_registry_var(f); false && rv)\n", ["err_stream_var_constituent"]),
    ("src/io/mpas_reader.cpp", "    if (pool)\n", "    if (false)\n", ["err_write_fields_uncompared"]),
    ("src/io/mpas_reader.cpp", "      if (!f.has_dim(d))\n", "      if (false)\n", ["err_input_dim_absent"]),
    ("src/io/mpas_reader.cpp", '      if (stream == "restart")\n', "      if (false)\n", ["err_restart_field_absent"]),
    ("src/io/mpas_reader.cpp",
     '      if (rv.type == "real") (void)p.R(n);\n      else if (rv.type == "integer") (void)p.I(n);\n'
     "      else (void)p.C(n);\n      continue;\n", "      continue;\n", ["dycore_RGNMP_soil_absent"]),
    ("tools/cppmpas.cpp", "    if (physics && !a.write_at.empty() &&\n        diag::isobaric_reads_unset_temperature(",
     "    if (false &&\n        diag::isobaric_reads_unset_temperature(", ["err_write_fields_t_isobaric"]),
    ("tools/cppmpas.cpp", "          if (diag::isobaric_reads_unset_temperature([&](const std::string& f) {",
     "          if (false && diag::isobaric_reads_unset_temperature([&](const std::string& f) {",
     ["err_streams_t_isobaric"]),
    ("tools/cppmpas.cpp", "    if (!a.write_fields.empty()) check_history_request(in, a.write_fields, write_opt);\n", "",
     ["err_field_atts_numeric_later", "err_write_fields_twice"]),
    ("tools/cppmpas.cpp", "              if (o.fields.empty())\n", "              if (false)\n",
     ["err_streams_package_emptied"]),
    ("tools/cppmpas.cpp", "              check_history_request(in, o.fields, stream_opt);\n", "",
     ["err_stream_field_unheld"]),
    ("tools/cppmpas.cpp", "    if (cfg.config_apply_lbcs) check_lbc_reads(in.mesh, lbc, a.steps, dt_s);\n", "",
     ["err_lbc_file_missing"]),
    ("src/physics/mpas_atmphys_control.cpp",
     '  if (c.config_gwdo_scheme == "bl_ugwp_gwdo" && min_dx < 13000.0)\n', "  if (false)\n", ["err_ugwp_fine_dx"]),
    ("tools/cppmpas.cpp", "        phys::check_cam_co2_year(pr.cfg, std::stoi(start.substr(0, 4)));\n", "",
     ["err_cam_year"]),
    ("tools/cppmpas.cpp", "        phys::check_physics_levels(pr.cfg, in.mesh.nVertLevels, noz, pin_v, kGpuBuild);\n", "",
     ["err_ozone_plev_unordered"]),
    ("src/physics/mpas_atmphys_levels.cpp", "    if (on && (kte < lo || kte > hi))\n", "    if (false)\n",
     ["unit_physics_levels"]),
]

# stale fragments (the line a mutant mutated was rewritten; kept with their index until a milestone sweep retargets or
# retires them). main() names them; their "fragment found 0 times" stays a problem of the run
STALE = {
    475: "the --write-fields check is check_field_writable now (tools/cppmpas.cpp); mutant 1366 takes it over",
    856: "snowh is read in sfclayer_pool_views now (physics/mpas_atmphys_driver.cpp); mutant 1367",
    1312: "port_pool_field is gone; the default-stream refusal is mutant 1368",
    1313: "the scratch refusal moved before the pools (io/mpas_reader.cpp field_ref); mutant 1369",
    1351: "port_pool_field is gone; the pools' registration is mutant 1370",
    1352: "the FP32 owned-cell tail rule is fp32_suite_owned_cells_verified now (atm_dycore.cpp); mutants 1376, 1377",
    1353: "the FP32 owned-cell tail rule is fp32_suite_owned_cells_verified now (atm_dycore.cpp); mutants 1376, 1377",
    611: "refl10cm_1km_max goes through sel_gt now (physics/mpas_atmphys_microphysics.cpp); mutant 1383",
    707: "refl10cm_1km_max goes through sel_gt now (physics/mpas_atmphys_microphysics.cpp); mutant 1384",
    1345: "stale at cb9f792 already (the FP32 mesh refusal's line, atm_dycore.cpp)",
    1346: "stale at cb9f792 already (the FP32 mesh refusal's line, atm_dycore.cpp)",
    282: "write_history's file_dim loop is gone (check_field_writable's writer_handles_dim refuses first); none",
    1315: "the streams' field check is check_history_request now (tools/cppmpas.cpp); mutant 1394",
    1366: "the --write-fields check is check_history_request now (tools/cppmpas.cpp); mutant 1392",
    1373: "dims_known is gone (io/mpas_reader.cpp); the absent input field's allocation is mutant 1389",
}


# (the entries below were appended as 1356-1379 on their branch; 1400-1423 after the entries above, which took 1356-1399)
# the calendar's year end (tools/cppmpas.cpp run): the year-end references (RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE,
# RGOVLELYE) verify the December-January branches, so the window refusal of December 14 .. January 17 (1322) and CAM's
# refusal past one day (1228) are gone; the non-stationary drag's day check takes the least and the largest julian
# day of the run's steps (1323, 1336 retargeted); the refusals left: a year divisible by 100, a common year from its
# February 16 after a leap year, the deep-soil end of the year before any end of a day (cold start, or a checkpoint
# with ndays_accum = 0)
RETIRED[1228] = "CAM past one day is verified (RGCAMYE's 49 h forecast at 24:00 and 48:00); the refusal is gone"
RETIRED[1322] = "the December 14 .. January 17 refusal is gone: the year-end references verify the window"
_NGW_LINE = "      if (!(j_min >= d_first) || !(j_max < d_last))\n"
MUTATIONS[1323] = ("tools/cppmpas.cpp", _NGW_LINE, "      if (!(j_max < d_last))\n", ["err_ngw_days"])
MUTATIONS[1336] = ("tools/cppmpas.cpp", _NGW_LINE, "      if (!(j_min >= d_first))\n", ["err_ngw_days_after"])
MUTATIONS += [
    ("tools/cppmpas.cpp", "        if (year % 100 == 0)\n", "        if (false)\n", ["err_physics_century"]),
    ("tools/cppmpas.cpp", "        else if (leap_seen && (month > 2 || (month == 2 && day >= 16)))\n",
     "        else if (leap_seen && month > 2)\n", ["err_physics_leap_feb"]),
    ("tools/cppmpas.cpp", "        if (kind == 2 && zero)\n", "        if (false)\n", ["err_deepsoil_year_end"]),
    ("tools/cppmpas.cpp", "      if (!zero) {\n        const auto it = in.pools.r.find(\"ndays_accum\");",
     "      if (false) {\n        const auto it = in.pools.r.find(\"ndays_accum\");", ["err_deepsoil_restart_zero"]),
    ("tools/cppmpas.cpp", "        if (kind != 0) zero = kind == 2;\n", "        if (kind == 2) zero = true;\n",
     ["dycore_run_long_RGSSTYE_forecast"]),
    ("tools/cppmpas.cpp", "        j_min = std::min(j_min, j);\n", "", ["err_ngw_days_year"]),
    # the 'surface' stream's interval that is not a multiple of dt (RGSSTYE) refused again
    ("src/io/mpas_streams.cpp", "  if (ss.interval <= 0 || dt_s <= 0)\n",
     "  if (ss.interval <= 0 || dt_s <= 0 || ss.interval % dt_s != 0)\n", ["dycore_run_RGSSTYE"]),
]

# the review of the year end: the window of December 14 .. January 17 is back for every configuration no year-end
# reference runs (phys::year_end_set, one rank, no lateral boundaries); 1405's j_min only mattered across a year end,
# where every non-UGWP-free run is now refused first; the date branches the year-end references take, each made to
# fail its reference (rule 4), and the refusals of the review
RETIRED[1405] = ("unreachable: a run across a year end with config_ngw_scheme is refused by the December 14 .. "
                 "January 17 window first (err_year_end_ngw); within a year the julian day grows with the step")
MUTATIONS += [
    ("tools/cppmpas.cpp", "            (ye_set.empty() || (ye_set == \"RGOVLELYE\" && month == 12) || par::size() != 1 || cfg.config_apply_lbcs))\n",
     "            (false))\n", ["err_year_end_ngw"]),
    ("src/physics/mpas_atmphys_control.cpp", "  if (mr && rrtmg && noah && sst) return \"RGSSTYE\";\n", "",
     ["dycore_run_long_RGSSTYE_forecast"]),
    ("tools/cppmpas.cpp", "        j_max = std::max(j_max, j);\n", "", ["err_ngw_days_last"]),
    ("tools/cppmpas.cpp", "            ((month == 6 && day >= 16) || (month == 7 && day <= 17)))\n", "            (false))\n",
     ["err_noahmp_june"]),
    ("tools/cppmpas.cpp", "            day_of_year(ts) <= 181)\n", "            day_of_year(ts) <= 0)\n", ["err_dcorrlen_january"]),
    # (merged onto main: the per-day CO2 check was dropped, main's check_cam_co2_year at the start covers it; this
    # entry breaks that check's lower side, which err_cam_co2_year's 1868 reaches)
    ("src/physics/mpas_atmphys_levels.cpp", "  if (nyrm < 1 || nyrp > cam::cyr)\n", "  if (nyrp > cam::cyr)\n",
     ["err_cam_co2_year"]),
    ("tools/cppmpas.cpp", "    if (cam_rad && (a.steps - 1) * step_s >= 86400 && step_s % 60 != 0)\n", "    if (false)\n",
     ["err_cam_past_day_dt"]),
    ("tools/cppmpas.cpp", "        if (kind == 2 && !is_leap_year(std::stoi(ts.substr(0, 4))))\n", "        if (false)\n",
     ["err_deepsoil_common_year"]),
    # the date branches of the year-end references (each its reference's compare)
    ("src/physics/mpas_atmphys_landuse.cpp", "          month1 = 12;\n          month2 = 1;\n",
     "          month1 = 1;\n          month2 = 12;\n", ["dycore_RGYE_forecast_all"]),
    ("src/physics/mpas_atmphys_radiation.cpp", "  if (ijul == 0) ijul = 365;\n", "", ["dycore_RGYE_forecast_all"]),
    ("src/physics/mpas_atmphys_landuse.cpp", "    if (julday < 105 || julday >= 288) isn = 2;",
     "    if (julday < 105) isn = 2;", ["dycore_RGYE_forecast_all"]),
    ("src/physics/noahmp/noahmp_water.hpp", "      if (IntpMonth2 > 12) IntpMonth2 = 1;",
     "      if (IntpMonth2 > 12) IntpMonth2 = 12;", ["dycore_RGCPNMPYE_forecast_all"]),
    ("src/physics/rrtmg/kissvec.hpp", "juldat > 181 ?", "juldat > 0 ?", ["dycore_RGOVLELYE_forecast_all"]),
    ("src/physics/mpas_atmphys_radiation_cam.cpp", "\n  if (IJUL == 0) IJUL = 365;", "\n", ["dycore_RGCAMYE_forecast_all"]),
    ("src/physics/mpas_atmphys_update_surface.cpp", "      if (kind == 2) {  // US:554-561: the end of the year",
     "      if (false) {  // US:554-561: the end of the year", ["dycore_RGSSTYE_restart_all"]),
]

# the ozone climatologies' day 365 (ijul = 0 -> 365): equivalent where the physics reaches it. Without the branch the
# day is 0 + f instead of 365 + f, np1 is 1 either way, and getfactors' January side (cdayp - f) / dt and (f + 365 -
# cdaym) / dt give the bits of the December side (cdayp + 365 - (365 + f)) / dt ...: f is the fraction of a julian
# day near 365, which 365 + f holds exactly (RGYE and RGCAMYE pass with each mutant: runs 49562080915, 49567586433).
# The December / January sides of getfactors themselves are 1422 and 1423 (swapped, the forecasts stop: runs
# 49580055654, 49580080654)
RETIRED[1416] = ("equivalent: the RRTMG ozone's day 365 as day 0 gives the same getfactors bits (f exact in 365 + f), "
                 "RGYE passes it (run 49562080915); the getfactors sides are mutant 1422")
RETIRED[1420] = ("equivalent: CAM's ozone day 365 as day 0, as 1416 (RGCAMYE passes it, run 49567586433); the "
                 "getfactors sides are mutant 1423")
MUTATIONS += [
    ("src/physics/mpas_atmphys_radiation.cpp", "    if (cday > cdayozp_r8) {", "    if (cday < cdayozp_r8) {",
     ["dycore_run_long_RGYE_forecast"]),
    ("src/physics/mpas_atmphys_radiation_cam.cpp", "    if (cday > cdayplus) {", "    if (cday < cdayplus) {",
     ["dycore_run_long_RGCAMYE_forecast"]),
]

# refusals before step 0 is written of what the drivers stopped at after it: RRTMG's 128 layers (the initial state's
# top pressure for LW), cu_tiedtke's 12 levels, Kessler's 128 levels, a restart file without an active constituent,
# xland neither 1 nor 2, ivgtyp outside the table on Noah's land cells, the 'surface' stream's reads, nMonths other
# than 12; a flag variable forced into the cache at configure time; unit_physics_levels with rrtmg_lw alone
MUTATIONS += [
    ("src/physics/mpas_atmphys_levels.cpp",
     '  if (c.config_radt_lw_scheme == "rrtmg_lw" && max_lw_layers > kRrtmgLwSweepMax)\n', "  if (false)\n",
     ["err_rrtmg_lw_layers", "unit_physics_levels"]),
    ("src/physics/mpas_atmphys_levels.cpp", '  cap(c.config_convection_scheme == "cu_tiedtke", 12, ',
     '  cap(c.config_convection_scheme == "cu_tiedtke", 1, ', ["unit_physics_levels"]),
    ("src/core_atmosphere/atm_microphysics.cpp",
     '  if (mp == "mp_kessler" && m.nVertLevels > phys::kessler::kMaxLevels)\n', "  if (false)\n",
     ["unit_microphysics"]),
    (RS, "  for (const auto& n : in.state.scalar_names)\n    if (!f.has_var(n))\n",
     "  for (const auto& n : in.state.scalar_names)\n    if (false)\n", ["err_restart_scalar_absent"]),
    ("src/physics/mpas_atmphys_driver.cpp", "      if (xland(iCell) != real(1.) && xland(iCell) != real(2.))\n",
     "      if (false)\n", ["err_input_xland_absent"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp",
     "      if (cfg.config_sfc_snowalbedo && (p.xland(iCell) - real(1.5)) < real(0.) &&\n",
     "      if (false &&\n", ["err_input_ivgtyp_absent"]),
    ("tools/cppmpas.cpp", "    if (sst_update) check_surface_reads(surf, in.mesh, in.pools, start, a.steps, dt_s);\n", "",
     ["err_surface_file_missing"]),
    ("src/physics/mpas_atmphys_driver.cpp", '  if (p.dim("nMonths", false) != 12)\n', "  if (false)\n",
     ["err_nmonths_not_12"]),
    ("CMakeLists.txt", '            if(NOT "$CACHE{${_v}}" STREQUAL "${_cppmpas_init}")\n', "            if(FALSE)\n",
     ["err_cmake_flag_vars_force"]),
    ("src/physics/mpas_atmphys_levels.cpp",
     '  const bool rrtmg = c.config_radt_lw_scheme == "rrtmg_lw" || c.config_radt_sw_scheme == "rrtmg_sw";\n',
     '  const bool rrtmg = c.config_radt_sw_scheme == "rrtmg_sw";\n', ["unit_physics_levels"]),
    # the December 14 .. January 17 window's clauses, each against its refusal test
    ("tools/cppmpas.cpp", "        if (((month == 12 && day >= 14) || (month == 1 && day <= 17)) &&\n",
     "        if (((month == 12 && day >= 14)) &&\n", ["err_year_end_january"]),
    ("tools/cppmpas.cpp", "            (ye_set.empty() || (ye_set == \"RGOVLELYE\" && month == 12) || par::size() != 1 || cfg.config_apply_lbcs))\n",
     "            (ye_set.empty() || par::size() != 1 || cfg.config_apply_lbcs))\n", ["err_year_end_ovlel_december"]),
    ("tools/cppmpas.cpp", "            (ye_set.empty() || (ye_set == \"RGOVLELYE\" && month == 12) || par::size() != 1 || cfg.config_apply_lbcs))\n",
     "            (ye_set.empty() || (ye_set == \"RGOVLELYE\" && month == 12) || cfg.config_apply_lbcs))\n",
     ["mpi_err_year_end_p4"]),
    ("tools/cppmpas.cpp", "            (ye_set.empty() || (ye_set == \"RGOVLELYE\" && month == 12) || par::size() != 1 || cfg.config_apply_lbcs))\n",
     "            (ye_set.empty() || (ye_set == \"RGOVLELYE\" && month == 12) || par::size() != 1))\n",
     ["err_year_end_lbcs"]),
]

# 1434-1436: the FP32 build's New Tiedtke 15 km test with the drivers' float dx_p (back to the double pow rounded to
# float), and the spherical nEdgesOnCell bounds of atm_initialize_deformation_weights (each side alone)
MUTATIONS += [
    ("tools/cppmpas.cpp",
     "        min_dx = std::min({min_dx, cfg.config_len_disp / libm::pow(d, real(0.25)),\n"
     "                           cfg.config_len_disp / libm::mvec_pow(d, real(0.25))});\n",
     "        min_dx = std::min(min_dx, real(cfg.config_len_disp / libm::pow(double(d), 0.25)));\n",
     ["err_fp32_min_dx_lane"]),
    ("src/core_atmosphere/atm_init.cpp", "      if (cnt < 4 || cnt > 7)\n", "      if (cnt > 7)\n", ["err_fp32_nedges_3"]),
    ("src/core_atmosphere/atm_init.cpp", "      if (cnt < 4 || cnt > 7)\n", "      if (cnt < 4)\n", ["err_fp32_nedges_8"]),
]

# 1441-1448 (the same indices on opm139/alarms): RGOV's cadences one part at a time (phys::cadence_set): each
# part's row of the table, against both suites' runs (the run is refused: the fixture fails, its steps test does not
# run; retargeted in the INT121 review), and the refusals of other values and of the parts on several ranks
MUTATIONS += [
    ("src/physics/mpas_atmphys_control.cpp", '{"RGCDLW", "01:00:00",', '{"RGCDLW", "01:00:01",',
     ["dycore_run_RGCDLW", "dycore_run_RGCPCDLW"]),
    ("src/physics/mpas_atmphys_control.cpp", '{"RGCDRAD", "01:00:00",', '{"RGCDRAD", "01:00:01",',
     ["dycore_run_RGCDRAD", "dycore_run_RGCPCDRAD"]),
    ("src/physics/mpas_atmphys_control.cpp", '"none", "00:30:00", "none", 1.0e9, 100.0, 100.0},', '"none", "00:30:01", "none", 1.0e9, 100.0, 100.0},',
     ["dycore_run_RGCDCU", "dycore_run_RGCPCDCU"]),
    ("src/physics/mpas_atmphys_control.cpp", '{"RGCDPBL", "00:30:00", "00:30:00", "none", "none", "00:24:00",', '{"RGCDPBL", "00:30:00", "00:30:00", "none", "none", "00:24:01",',
     ["dycore_run_RGCDPBL", "dycore_run_RGCPCDPBL"]),
    ("src/physics/mpas_atmphys_control.cpp", '{"RGCDBK", "00:30:00", "00:30:00", "00:50:00",', '{"RGCDBK", "00:30:00", "00:30:00", "00:50:01",',
     ["dycore_run_RGCDBK", "dycore_run_RGCPCDBK"]),
    ("src/physics/mpas_atmphys_control.cpp", '"00:50:00", "none", "none", 5.0e6, 2.0, 2.0},', '"00:50:00", "none", "none", 5.0e6, 2.0, 2.1},',
     ["dycore_run_RGCDBS", "dycore_run_RGCPCDBS"]),
    ("src/physics/mpas_atmphys_control.cpp", '    if (cad == "?")\n', '    if (false)\n', ["unit_namelist"]),
    ("src/physics/mpas_atmphys_control.cpp", '  if (const std::string cad = cadence_set(c); !cad.empty() && cad != "RGOV")\n',
     '  if (const std::string cad = cadence_set(c); false)\n', ["unit_namelist"]),
]

# 1449-1455 (1490-1496 on opm141/offswitch): RGOFF's switches one at a time (RGOS*, RGCPOS*): each switch counted
# twice (the switch alone refused as a part of the set), against both suites' steps runs (the refused run fails; its
# compare then does not run), and the refusal of one switch alone on several ranks
_OS = "src/physics/mpas_atmphys_control.cpp"
_OSN = "    const int n_off = int(f1) + int(f2) + int(f3) + int(f4) + int(f5) + int(!cp && f6);\n"
MUTATIONS += [
    (_OS, _OSN, _OSN.replace("int(f1)", "2 * int(f1)"), ["dycore_run_RGOSCU", "dycore_run_RGCPOSCU"]),
    (_OS, _OSN, _OSN.replace("int(f2)", "2 * int(f2)"), ["dycore_run_RGOSGW", "dycore_run_RGCPOSGW"]),
    (_OS, _OSN, _OSN.replace("int(f3)", "2 * int(f3)"), ["dycore_run_RGOSCLD", "dycore_run_RGCPOSCLD"]),
    (_OS, _OSN, _OSN.replace("int(f4)", "2 * int(f4)"), ["dycore_run_RGOSALB", "dycore_run_RGCPOSALB"]),
    (_OS, _OSN, _OSN.replace("int(f5)", "2 * int(f5)"), ["dycore_run_RGOSSNO", "dycore_run_RGCPOSSNO"]),
    (_OS, _OSN, _OSN.replace("int(!cp && f6)", "2 * int(!cp && f6)"), ["dycore_run_RGOSYSU"]),
    (_OS, "    if (n_off == 1) no(\"one of RGOFF's switches alone", "    if (false) no(\"one of RGOFF's switches alone",
     ["unit_namelist"]),
]

# 1456-1467 (1441-1452 on opm137/inputs): input forms of a valid MPAS run read as MPAS reads them or refused before
# the run (1457: gfortran's D / Q exponent letters, 1458: Noah-MP's repeat counts written out for the shared reader)
# (tests/test_inputs.cpp unit_inputs; unit_physics_levels; the FP32 build's RRTMG table size, radiation dump and
# GOCART restart)
MUTATIONS += [
    ("src/io/mpas_streams.cpp", "    if (!o.active && o.interval > 0) {\n", "    if (false) {\n", ["unit_inputs"]),
    ("src/physics/fortran_list_read.hpp", "    } else if (ch == 'd' || ch == 'D' || ch == 'q' || ch == 'Q') {\n",
     "    } else if (false) {\n", ["unit_inputs"]),
    ("src/physics/mpas_atmphys_driver_lsm_noahmp.cpp", "    for (long r = 0; r < repeat; ++r) put(val);\n",
     "    for (long r = 0; r < 1; ++r) put(val);\n", ["unit_inputs"]),
    ("src/core/par.cpp", "    if (comm().min_int(v) != comm().max_int(v)) same = false;\n",
     "    if (comm().min_int(v) != comm().max_int(v)) same = true;\n", ["unit_inputs"]),
    (NL, "    while (!text.empty() && text.back() == ' ') text.pop_back();\n", "", ["unit_inputs"]),
    ("src/io/mpas_streams.cpp", "    rtrim(out);  // outString = trim(outString) // trim(timePart)\n", "", ["unit_inputs"]),
    ("src/physics/mpas_atmphys_levels.cpp",
     '  const bool cam = c.config_radt_lw_scheme == "cam_lw" || c.config_radt_sw_scheme == "cam_sw";\n',
     "  const bool cam = false;\n", ["unit_physics_levels"]),
    ("src/core_atmosphere/atm_boundaries.cpp",
     '  if (xt.find_first_not_of(std::string(" \\0", 2), 19) != std::string::npos)\n', "  if (false)\n",
     ["unit_inputs"]),
    ("src/io/mpas_streams.cpp", "    if (c == std::string::npos) break;\n",
     "    if (c == std::string::npos || c + 1 == rest.size()) break;\n", ["unit_inputs"]),
    ("src/physics/mpas_atmphys_radiation.cpp", '  check_r4(lw_tables_bin, sizeof(rrtmg::RrtmgLwTables), "lw");\n', "",
     ["err_fp32_rrtmg_r8_as_r4"]),
    ("src/physics/mpas_atmphys_radiation.cpp", "    reals(name, x);\n  };\n",
     "    rec(name, 0, a.data(), std::int64_t(a.a.size()), 8);\n  };\n", ["fp32_radiation_dump_RG"]),
    (X, "        if (!(rmin >= 0.5 && rmax <= 2.))\n", "        if (false)\n", ["err_fp32_gocart_restart"]),
]

# 1468-1471 (1453-1456 on opm137/inputs): the column heights (New Tiedtke's lowest layer, YSU's interface kte-2), the
# FP32 15 km margin, the FP32 spherical cells of four edges
MUTATIONS += [
    ("src/physics/mpas_atmphys_levels.cpp", '  if (c.config_convection_scheme == "cu_ntiedtke" && max_bottom_dz >= 300.0)\n',
     '  if (c.config_convection_scheme == "cu_ntiedtke" && max_bottom_dz >= 1e30)\n',
     ["unit_physics_levels", "err_ntiedtke_bottom_layer"]),
    ("src/physics/mpas_atmphys_control.cpp",
     '  if (c.config_convection_scheme == "cu_ntiedtke" && min_dx < 15000.0 * (1.0 + 1.e-6))\n',
     '  if (c.config_convection_scheme == "cu_ntiedtke" && min_dx < 15000.0 * (1.0 + 1.e-9))\n',
     ["err_fp32_min_dx_margin"]),
    (A, "      if (cnt < 5 || cnt > 7)\n", "      if (cnt < 4 || cnt > 7)\n", ["err_fp32_nedges_4"]),
    ("src/physics/mpas_atmphys_levels.cpp",
     '  if (c.config_pbl_scheme == "bl_ysu" && min_h_ktem2 <= 500.0 * (1.0 + 1.e-6))\n',
     '  if (c.config_pbl_scheme == "bl_ysu" && min_h_ktem2 <= -1.0)\n', ["unit_physics_levels", "err_ysu_low_top"]),
]

# 1472 (1457 on opm137/inputs): a streams file's attribute values decoded as ezxml decodes them (the entity references)
MUTATIONS += [
    ("src/io/mpas_streams.cpp", "        if (v.compare(i + 1, std::strlen(kEnt[k]), kEnt[k]) == 0) {\n",
     "        if (false) {\n", ["unit_inputs"]),
]

# 1473-1492 (1458-1477 on opm137/inputs): the review round of the input fixes (NoahmpTable.TBL as gfortran's namelist
# read assigns it, the list- directed reals' refusals, the GOCART check's profile in the build's real, the namelist
# compared before any rank reads it, one-file stream names, <file> lists, interval parts, the Noah-MP rewrite glue,
# the SW table image, directories and file boundaries in the rank check, '>' in attribute values, large references,
# empty output names, undefined package names)
LSMN = "src/physics/mpas_atmphys_driver_lsm_noahmp.cpp"
MS = "src/io/mpas_streams.cpp"
MUTATIONS += [
    (LSMN, "      if (last == '=' || last == ',') {  // a null value\n", "      if (false) {\n", ["unit_inputs"]),
    (LSMN, "    if (ints.count(cur)) {\n", "    if (false) {\n", ["unit_inputs"]),
    (LSMN, '      if (cur == "NROOT") {\n', "      if (false) {\n", ["unit_inputs"]),
    (LSMN, "        g->v[cur];\n", "        g->v[cur].clear();\n", ["unit_inputs"]),
    ("src/physics/fortran_list_read.hpp",
     '  if (c.empty() || c.find_first_not_of("0123456789.+-eEdDqQ") != std::string::npos) return false;\n',
     "  if (c.empty()) return false;\n", ["unit_inputs"]),
    ("src/physics/fortran_list_read.hpp",
     "  return !text.empty() && end != text.c_str() && *end == '\\0' && std::isfinite(out);\n",
     "  return !text.empty() && end != text.c_str() && *end == '\\0';\n", ["unit_inputs"]),
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp",
     "    const real h1 = real(0.5) * (zgrid(1, iCell) + zgrid(2, iCell));\n",
     "    const double h1 = 0.5 * (double(zgrid(1, iCell)) + double(zgrid(2, iCell)));\n", ["unit_fp32_inputs"]),
    ("src/physics/mpas_atmphys_microphysics_thompson.cpp", "    if (!(r == r)) {", "    if (false) {", ["unit_inputs"]),
    (X, '    if (par::size() > 1) par::check_same_on_ranks(a.namelist, "the namelist " + a.namelist);\n', "",
     ["mpi_err_namelist_rank_local"]),
    (MS, '  return expand_filename(tmpl, "0000-01-01_00:00:00");\n', "  return tmpl;\n", ["unit_inputs"]),
    (MS, '      for (auto& f : read_field_list(stream_file_path(dir, t.attrs.at("name")))) add_field(f);\n',
     '      for (auto& f : read_field_list(dir + "/" + t.attrs.at("name"))) add_field(f);\n', ["unit_inputs"]),
    (MS, '    const std::size_t b = x.find_first_not_of(" \\t");\n', '    const std::size_t b = x.find_first_not_of("");\n',
     ["unit_inputs"]),
    (LSMN, "    if (!as_read.empty() && as_read != orig) {\n", "    if (false) {\n", ["dycore_RGNMP_table_forms"]),
    ("src/physics/mpas_atmphys_radiation.cpp", '  check_r4(sw_tables_bin, sizeof(rrtmg::RrtmgSwTables), "sw");\n', "",
     ["err_fp32_rrtmg_sw_r8_as_r4"]),
    ("src/core/par.cpp", "  if (fs::is_directory(path, ec)) {\n", "  if (false) {\n", ["unit_inputs"]),
    (MS, "      } else if (text[e] == '\"' || text[e] == '\\'') {\n", "      } else if (false) {\n", ["unit_inputs"]),
    (MS, "      if (c > 0x7FFFFFFFL)\n", "      if (false)\n", ["unit_inputs"]),
    (MS, '    if (expand_filename(s.filename_template, "0000-01-01_00:00:00").empty())\n', "    if (false)\n",
     ["unit_inputs"]),
    ("src/core/par.cpp", "  fnv(h, reinterpret_cast<const char*>(&len), sizeof len);\n", "", ["unit_inputs"]),
    (MS, "    if (!std::count(std::begin(kAtmospherePackages), std::end(kAtmospherePackages), p)) continue;\n", "",
     ["unit_inputs"]),
]

# 1493-1500 (1500-1507 on pro16/mynnnan): MYNN's NaN points of mym_predict, mynn_tendencies, mym_condensation and DMP_mf
# (tests/mynn_column/nan_points_mynn.hpp against MPAS's own routines): BS:2237-2241 and BS:3122-3126 (the scalar last
# iteration's bound and MAX operand), the a(k) = Q - P of the solvers, BS:3873, BS:2813 / 2823, BS:5733 and BS:3279
MUTATIONS += [
    (BLM, "    const real bound = vec ? -real(0.5) * (s_aw[k] - s_aw[k + 1]) : -(real(0.5) * (s_aw[k] - s_aw[k + 1]));\n"
          "    kqdz[k] = fmx(kqdz[k], half);",
     "    const real bound = -real(0.5) * (s_aw[k] - s_aw[k + 1]);\n    kqdz[k] = fmx(kqdz[k], half);", MC2),
    (BLM, "    khdz[k] = fmx(khdz[k], bound);\n    kmdz[k] = vec ? fmx(kmdz[k], half) : fmx(half, kmdz[k]);",
     "    khdz[k] = fmx(khdz[k], bound);\n    kmdz[k] = fmx(kmdz[k], half);", MC2),
    (BLM, "      a[k] = real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * nonloc - dtz[k] * khdz[k] * rhoinv[k];\n"
          "      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] +\n"
          "             real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * nonloc;\n"
          "      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;\n"
          "      d[k] = I.qni[k] +",
     "      a[k] = -dtz[k] * khdz[k] * rhoinv[k] + real(0.5) * dtz[k] * rhoinv[k] * s_aw[k] * nonloc;\n"
          "      b[k] = real(1.) + dtz[k] * (khdz[k] + khdz[k + 1]) * rhoinv[k] +\n"
          "             real(0.5) * dtz[k] * rhoinv[k] * (s_aw[k] - s_aw[k + 1]) * nonloc;\n"
          "      c[k] = -(dtz[k] * khdz[k + 1] * rhoinv[k]) - real(0.5) * dtz[k] * rhoinv[k] * s_aw[k + 1] * nonloc;\n"
          "      d[k] = I.qni[k] +", MC2),
    (BLM, "        sqv2[k] = fmn(qsat, sqw2[k]);", "        sqv2[k] = fmn(sqw2[k], qsat);", MC2),
    (BLM, "    sgm[k] = fmn(qsat_tk * real(0.666), sgm[k]);", "    sgm[k] = fmn(sgm[k], qsat_tk * real(0.666));", MC2),
    (BLM, "    sgm[k] = fmx(qsat_tk * qpct, sgm[k]);", "    sgm[k] = fmx(sgm[k], qsat_tk * qpct);", MC2),
    (BLM, "      for (int k = k0; k <= ktop; ++k) maxqc = fmx(O.edmf_qc[k], maxqc);",
     "      for (int k = k0; k <= ktop; ++k) maxqc = fmx(maxqc, O.edmf_qc[k]);", MC2),
    # BS:3279's sum, the destination of its tcd term (case :N0: a NaN flt and NaN tcd in one cell)
    (BLM, "add_dst(add_dst(dtz[k] * rhosfc * I.flt * rhoinv[k], thl[k]), I.tcd[k] * delt)",
     "add_dst(I.tcd[k] * delt, add_dst(dtz[k] * rhosfc * I.flt * rhoinv[k], thl[k]))", MC2),
]


# 1501-1543 (INT121 review): each part of RGOV's cadences and each of RGOFF's switches reaches the compared output
# (the value swapped to its Registry default, or the code path that reads it broken), and each fix of the review
_PD = "src/physics/mpas_atmphys_driver.cpp"
_NM = "src/physics/mpas_atmphys_driver_lsm_noahmp.cpp"
_ST = "src/io/mpas_streams.cpp"
_CT = "src/physics/mpas_atmphys_control.cpp"
MUTATIONS += [
    # 1501-1508 RGCD* / RGCPCD*: the LW and SW intervals at the default 00:30:00, the convection and PBL intervals
    # at 'none' (every step), no bucket alarm, the three bucket sizes at their defaults
    (_PD, "  alarm(c.config_radtlw_interval, r.radtlw_alarm, r.rad.dt_radtlw);\n",
     "  alarm(std::string(\"00:30:00\"), r.radtlw_alarm, r.rad.dt_radtlw);\n",
     ["dycore_RGCDLW_steps", "dycore_RGCPCDLW_steps"]),
    (_PD, "  alarm(c.config_radtsw_interval, r.radtsw_alarm, r.rad.dt_radtsw);\n",
     "  alarm(std::string(\"00:30:00\"), r.radtsw_alarm, r.rad.dt_radtsw);\n",
     ["dycore_RGCDRAD_steps", "dycore_RGCPCDRAD_steps"]),
    (_PD, "  alarm(c.config_conv_interval, r.conv_alarm, r.dt_cu);\n",
     "  alarm(std::string(\"none\"), r.conv_alarm, r.dt_cu);\n", ["dycore_RGCDCU_steps", "dycore_RGCPCDCU_steps"]),
    (_PD, "  alarm(c.config_pbl_interval, r.pbl_alarm, r.dt_pbl);\n",
     "  alarm(std::string(\"none\"), r.pbl_alarm, r.dt_pbl);\n", ["dycore_RGCDPBL_steps", "dycore_RGCPCDPBL_steps"]),
    (_PD, "  if (c.config_bucket_update != \"none\") {  // MG:593-613", "  if (false) {  // MG:593-613",
     ["dycore_RGCDBS_streams_all", "dycore_RGCPCDBS_streams_all"]),
    (_PD, "  q.config_bucket_rainc = r.cfg.config_bucket_rainc;\n", "  q.config_bucket_rainc = 100.0;\n",
     ["dycore_RGCDBS_streams_all", "dycore_RGCPCDBS_streams_all"]),
    (_PD, "  q.config_bucket_rainnc = c.config_bucket_rainnc;\n", "  q.config_bucket_rainnc = 100.0;\n",
     ["dycore_RGCDBS_streams_all", "dycore_RGCPCDBS_streams_all"]),
    (_PD, "    update_radiation_diagnostics(p, c.config_bucket_radt, r.dt_dyn,",
     "    update_radiation_diagnostics(p, real(1.0e9), r.dt_dyn,",
     ["dycore_RGCDBS_streams_all", "dycore_RGCPCDBS_streams_all"]),
    # 1509-1515 RGOS* / RGCPOS*: each switch at its Registry default ('suite', true, false) or its code path off,
    # and the count of switches (#941, stale since opm141/offswitch, stays listed)
    (_CT, "  c.config_convection_scheme = get(\"config_convection_scheme\");\n",
     "  c.config_convection_scheme = \"suite\";\n", ["dycore_RGOSCU_steps", "dycore_RGCPOSCU_steps"]),
    (_CT, "  c.config_gwdo_scheme = get(\"config_gwdo_scheme\");\n", "  c.config_gwdo_scheme = \"suite\";\n",
     ["dycore_RGOSGW_steps", "dycore_RGCPOSGW_steps"]),
    (_CT, "  c.config_radt_cld_scheme = get(\"config_radt_cld_scheme\");\n", "  c.config_radt_cld_scheme = \"suite\";\n",
     ["dycore_RGOSCLD_steps", "dycore_RGCPOSCLD_steps"]),
    ("src/physics/mpas_atmphys_landuse.cpp", "    if (!cfg.config_sfc_albedo) albbck(iCell) =", "    if (false) albbck(iCell) =",
     ["dycore_RGOSALB_steps", "dycore_RGCPOSALB_steps"]),
    ("src/physics/mpas_atmphys_driver_lsm.cpp", "      if (!cfg.config_sfc_snowalbedo) p.snoalb(iCell) =",
     "      if (false) p.snoalb(iCell) =", ["dycore_RGOSSNO_steps", "dycore_RGCPOSSNO_steps"]),
    ("src/physics/mpas_atmphys_pbl.cpp", "  const int ysu_pblmix = m.config_ysu_pblmix ? 1 : 0;",
     "  const int ysu_pblmix = 0;", ["dycore_RGOSYSU_steps"]),
    (_CT, "    if (off && n_off != 1 && !(f1 && f2 && f3 && f4 && f5 && f6))\n", "    if (false)\n", ["unit_namelist"]),
    # 1516-1519 RGOV's cadences: other time steps and variable-resolution meshes refused (opm139rev M2), the parts
    # on 4 ranks through the CLI (M3), config_ysu_pblmix with LBCs refused (opm141rev H1)
    (_CT, "    if (ov && c.config_dt != 720.)\n", "    if (false)\n", ["unit_namelist"]),
    (_CT, "    if (const std::string cad = cadence_set(c); !cad.empty())\n      no(\"the physics cadences and bucket sizes of \" + cad + w",
     "    if (const std::string cad = cadence_set(c); false)\n      no(\"the physics cadences and bucket sizes of \" + cad + w",
     ["unit_namelist"]),
    (_CT, "  if (const std::string cad = cadence_set(c); !cad.empty() && cad != \"RGOV\")\n",
     "  if (const std::string cad = cadence_set(c); false)\n", ["mpi_err_rgcdcu", "mpi_err_rgcpcdpbl"]),
    ("tools/cppmpas.cpp", "                                   {\"config_ysu_pblmix = true\", pr.cfg.config_ysu_pblmix},\n", "",
     ["err_lbc_ysu_pblmix"]),
    # 1520-1521 YSU's top-down mixing where MPAS reads outside the column (opm141rev M2): refused, not clamped
    ("src/physics/bl_ysu.hpp", "      if (kpbl <= 0)\n        kernel_fail(", "      if (false)\n        kernel_fail(",
     ["hardening_ysutop"]),
    ("src/physics/bl_ysu.hpp", "          if (k + 2 >= nz)\n", "          if (false)\n", ["hardening_ysutop"]),
    # 1522 an explicit 'cld_incidence' kept as spelt (opm141rev M1)
    (NL, "    if (x[kCld] == \"cld_incidence\" && v.schemes[kCld] == \"off\") out[kSchemes[kCld]] = \"cld_incidence\";\n", "",
     ["unit_namelist"]),
    # 1523-1529 NoahmpTable.TBL as gfortran reads it (opm137rev2 H1, H4, M3)
    (_NM, "      if (e == std::string::npos || w.find('=', i) < e) return false;", "      if (e == std::string::npos) return false;",
     ["unit_inputs"]),
    (_NM, "          if (upper(o.name) == upper(text.substr(p + 1, e - p - 1)))\n", "          if (false)\n", ["unit_inputs"]),
    (_NM, "      if (e + 1 < text.size() && text[e + 1] == c) no(\"a doubled quote in a quoted value\");\n", "",
     ["unit_inputs"]),
    (_NM, "        if (text.find_first_not_of(\" \\t\\r\", bol) != p0 || rec_of[p0] != rec_of[q]) rewrite = true;\n", "",
     ["unit_inputs"]),
    (_NM, "      if (!chr) no(\"the quoted value \" + word + \" of \" + cur);\n", "", ["unit_inputs"]),
    (_NM, "      if (p < text.size() && (text[p] == '\"' || text[p] == '\\'')) {\n", "      if (false) {\n", ["unit_inputs"]),
    (_NM, "          (cpart.size() - nz0 == 10 && cpart.compare(nz0, 10, cpart[0] == '-' ? \"2147483648\" : \"2147483647\") > 0))\n",
     "          false)\n", ["unit_inputs"]),
    # 1530-1535 the streams' packages and intervals (opm137rev2 H2, H3), the physics' intervals read by the same
    # routine (M1), the MODIS NROOT of RGNMP's table forms (M2)
    (_ST, "    while (!p.empty() && p.back() == ' ') p.pop_back();\n", "", ["unit_inputs"]),
    (_ST, "    if (v.find_first_not_of('0') != std::string::npos && v.size() - v.find_first_not_of('0') > 9)\n",
     "    if (false)\n", ["unit_inputs"]),
    (_ST, "    if (t.find('_', u + 1) != std::string::npos)\n", "    if (false)\n", ["unit_inputs"]),
    (_ST, "    if (t.substr(0, u).find('-') != std::string::npos)\n", "    if (false)\n", ["unit_inputs"]),
    (_PD, "  const long long sec = ::cppmpas::interval_seconds(t);\n",
     "  const long long sec = ::cppmpas::interval_seconds(t.substr(0, t.find(' ')));\n",
     ["dycore_RGSST_interval_forms"]),
    ("src/physics/fortran_list_read.hpp", "    } else if (ch == 'd' || ch == 'D' || ch == 'q' || ch == 'Q') {\n",
     "    } else if (false) {\n", ["dycore_RGNMP_table_forms"]),
    # 1536-1542 MYNN's NaN operand orders (pro16rev H-1: DMP_mf's maxwidth BS:4968 / 4970 / 4981, M-1: mym_length's
    # BS:1126 per loop copy, M-2: BS:5733's all-NaN MAXVAL, M-3: tridiag2's mul_dst)
    (BLM, "maxwidth = fmn(real(0.5) * cloud_base, maxwidth);", "maxwidth = fmn(maxwidth, real(0.5) * cloud_base);", MC2),
    (BLM, "maxwidth = fmn(real(0.9) * cloud_base, maxwidth);", "maxwidth = fmn(maxwidth, real(0.9) * cloud_base);", MC2),
    (BLM, "maxwidth = kSingle ? fmn(maxwidth, width_flx) : fmn(width_flx, maxwidth);", "maxwidth = fmn(maxwidth, width_flx);",
     ["mynn_column"]),
    (BLM, "maxwidth = kSingle ? fmn(maxwidth, width_flx) : fmn(width_flx, maxwidth);", "maxwidth = fmn(width_flx, maxwidth);",
     ["fp32_mynn_column"]),
    (BLM, "(rmo > real(0.0) ? fmx(mf_term, alp2 * qkw[k]) : fmx(alp2 * qkw[k], mf_term))", "fmx(alp2 * qkw[k], mf_term)",
     MC2),
    (BLM, "    while (k0 <= ktop && !(O.edmf_qc[k0] >= -kInf)) ++k0;\n", "", MC2),
    (BLM, "mul_dst(a[i], dp[i - 1])", "mul_dst(dp[i - 1], a[i])", MC2),
    # 1543 RGCDBK / RGCPCDBK refused: the bucket alarm with the Registry sizes is not verified (mutant 1505 survived
    # on them; 1445, RGCDBK's row, is stale since and stays listed)
    (_CT, '    if (cad == "?")\n', '    if (false)\n', ["err_rgcdbk", "err_rgcpcdbk"]),
]

# 1544-1550 (1470-1476 on opm140/sstupdate, renumbered at the INT121 merge): RGSST's surface updates one or two at a time (phys::surface_set): each part's row of the table, against
# both suites' 10-step runs (the run is refused before its first step), and the refusal of the parts on several ranks
_SU = "src/physics/mpas_atmphys_control.cpp"
MUTATIONS += [
    (_SU, '{"RGSUS", true, false, false}', '{"RGSUS", true, false, true}', ["dycore_run_RGSUS", "dycore_run_RGCPSUS"]),
    (_SU, '{"RGSUD", false, true, false}', '{"RGSUD", false, true, true}', ["dycore_run_RGSUD", "dycore_run_RGCPSUD"]),
    (_SU, '{"RGSUT", false, false, true}', '{"RGSUT", true, false, true}', ["dycore_run_RGSUT", "dycore_run_RGCPSUT"]),
    (_SU, '{"RGSUSD", true, true, false}', '{"RGSUSD", true, true, true}',
     ["dycore_run_RGSUSD", "dycore_run_RGCPSUSD"]),
    (_SU, '{"RGSUST", true, false, true}', '{"RGSUST", true, true, true}',
     ["dycore_run_RGSUST", "dycore_run_RGCPSUST"]),
    (_SU, '{"RGSUDT", false, true, true}', '{"RGSUDT", true, true, true}',
     ["dycore_run_RGSUDT", "dycore_run_RGCPSUDT"]),
    (_SU, '  if (const std::string su = surface_set(c); !su.empty() && su != "RGSST")\n',
     '  if (const std::string su = surface_set(c); false)\n',
     ["unit_namelist"]),
]

# 1551-1559: the refusals of 1.2.2 (Kain-Fritsch below 240 km, the edge tendencies on a limited-area mesh, lateral boundaries
# on a variable-resolution mesh without the mesh scaling, output fields no reference on several ranks writes, a physics suite
# with other than 55 levels, Kessler with other than 40, a physics suite with a model top other
# than 30 km, Kessler with one other than 20 km)
MUTATIONS += [
    (_CT, '  if (c.config_convection_scheme == "cu_kain_fritsch" && min_dx < 240000.0 * (1.0 - 1.e-6))\n', "  if (false)\n",
     ["unit_namelist", "err_fine_dx_RGCPKF_120000"]),
    ("src/io/mpas_reader.cpp", "      if (mask(i) != 0)\n", "      if (false)\n",
     ["err_write_fields_lbc_pbl_edge", "err_write_fields_lbc_cu_edge"]),
    ("src/io/mpas_reader.cpp", 'if (name == "rublten_Edge" || name == "rucuten_Edge") {', 'if (name == "rublten_Edge") {',
     ["err_write_fields_lbc_cu_edge"]),
    ("src/core_atmosphere/atm_dycore.cpp", "  if (varres && c.config_apply_lbcs && !c.config_h_ScaleWithMesh)\n", "  if (false)\n",
     ["unit_dycore", "err_varres_unscaled_lbcs", "err_fp32_mesh_density_lbc"]),
    ("src/io/mpas_reader.cpp", "  if (in.pools.one_rank_output.count(name))\n", "  if (false)\n",
     ["mpi_err_write_fields_one_rank", "mpi_err_write_fields_one_rank_mynn", "mpi_err_write_fields_one_rank_aerosols",
      "mpi_err_write_fields_one_rank_radii"]),
    ("src/core_atmosphere/atm_dycore.cpp", "  if (suite && m.nVertLevels != 55)\n", "  if (false)\n",
     ["unit_dycore", "err_suite_levels", "err_suite_levels_cp", "err_fp32_mesh_levels"]),
    ("src/core_atmosphere/atm_dycore.cpp", "  if (kessler && m.nVertLevels != 40)\n", "  if (false)\n",
     ["unit_dycore", "err_kessler_levels"]),
    ("src/core_atmosphere/atm_dycore.cpp", "    if (!(std::abs(top - want) <= real(1.0)))", "    if (false)",
     ["unit_dycore", "err_suite_top", "err_suite_top_cp", "err_kessler_top"]),
    ("src/core_atmosphere/atm_dycore.cpp", '  if (!suite && c.config_microp_scheme != "mp_kessler") return;\n', "  if (!suite) return;\n",
     ["unit_dycore", "err_kessler_top"]),
]
RETIRED[1344] = ("unreachable: check_mesh_density_supported refuses lateral boundaries on a variable-resolution mesh in both "
                 "builds before the FP32 check, since 1.2.2 also without the mesh scaling (mutant 1554)")

if __name__ == "__main__":
    raise SystemExit(main())
