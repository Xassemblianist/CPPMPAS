# SPDX-License-Identifier: GPL-3.0-or-later
# Tests on the NCAR test-case meshes. Data locations are cache variables; a test whose data is missing fails
# (a check that did not run is a failure).
set(CPPMPAS_CASES_DIR "" CACHE PATH "extracted NCAR test-case tarballs (jw_baroclinic_wave, supercell, mountain_wave)")
set(CPPMPAS_TEST_WORK "${CMAKE_BINARY_DIR}/test_work" CACHE PATH "scratch directory for test files")
set(CPPMPAS_MPAS_COMPARE "${CMAKE_SOURCE_DIR}/tools/mpas_compare.py" CACHE FILEPATH "tools/mpas_compare.py")
set(CPPMPAS_MPAS_REGISTRY "" CACHE FILEPATH "MPAS v8.4.2 src/core_atmosphere/Registry.xml")
find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_executable(test_decomp test_decomp.cpp)
target_link_libraries(test_decomp PRIVATE cppmpas)
add_test(NAME unit_decomp COMMAND test_decomp)
add_executable(test_io_core test_io_core.cpp)
target_link_libraries(test_io_core PRIVATE cppmpas)

set(PY ${Python3_EXECUTABLE} -I)
set(T ${CMAKE_CURRENT_SOURCE_DIR})
set(EXE $<TARGET_FILE:cppmpas_cli>)
set(W ${CPPMPAS_TEST_WORK})
set(C ${CPPMPAS_CASES_DIR})
set(MW ${C}/mountain_wave/mtn_wave_grid.nc)
set(SC ${C}/supercell/supercell_grid.nc)
set(JW ${C}/jw_baroclinic_wave/x1.40962.grid.nc)

add_test(NAME make_inputs COMMAND ${PY} ${T}/make_inputs.py ${C} ${W})
set_tests_properties(make_inputs PROPERTIES FIXTURES_SETUP inputs)
add_test(NAME unit_io_core COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && '$<TARGET_FILE:test_io_core>' '${W}' '${MW}' '${W}/mw_init_long_parent.nc'")
set_tests_properties(unit_io_core PROPERTIES FIXTURES_REQUIRED inputs)

# tools/mpas_compare.py: its unit tests and its mutation check (tests/compare)
add_test(NAME compare_unit COMMAND ${Python3_EXECUTABLE} -m unittest discover -s ${T}/compare)
add_test(NAME compare_mutants COMMAND ${Python3_EXECUTABLE} ${T}/compare/mutate.py)
set_tests_properties(compare_unit compare_mutants PROPERTIES ENVIRONMENT "MPAS_COMPARE_TMP=${W};PYTHONDONTWRITEBYTECODE=1"
  FIXTURES_REQUIRED work_dir)
add_test(NAME make_work_dir COMMAND ${CMAKE_COMMAND} -E make_directory ${W})
set_tests_properties(make_work_dir PROPERTIES FIXTURES_SETUP work_dir)

# src/io/registry_atm_table.inc is what tools/gen_registry_table.py makes of MPAS's Registry.xml
add_test(NAME registry_table_current COMMAND ${CMAKE_COMMAND} -E env sh -c
  "${Python3_EXECUTABLE} -I '${CMAKE_SOURCE_DIR}/tools/gen_registry_table.py' '${CPPMPAS_MPAS_REGISTRY}' > '${W}/registry_atm_table.inc' && ${CMAKE_COMMAND} -E compare_files '${W}/registry_atm_table.inc' '${CMAKE_SOURCE_DIR}/src/io/registry_atm_table.inc'")
set_tests_properties(registry_table_current PROPERTIES FIXTURES_REQUIRED work_dir)

# flags that change floating-point results are refused at configure time, also in CMAKE_CXX_FLAGS_<CONFIG>
foreach(flag Ofast ffast-math)
  add_test(NAME cmake_rejects_${flag} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/cmake_${flag}'; out=$(${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_${flag}' -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE='-O2 -${flag}' 2>&1); rc=$?; rm -rf '${W}/cmake_${flag}'; echo \"$out\" | tail -5; [ $rc -ne 0 ] && echo \"$out\" | grep -q 'changes the floating-point results'")
  set_tests_properties(cmake_rejects_${flag} PROPERTIES FIXTURES_REQUIRED work_dir)
endforeach()
# tools/ci/cla_check.js (the CLA workflow's decision logic) through node with mutants, and .github/workflows/cla.yml's
# hardening (no checkout, no run: step, pinned actions); skipped (77) without node, the workflow checks still run first
add_test(NAME unit_cla_check COMMAND ${PY} ${CMAKE_SOURCE_DIR}/tests/tools/test_cla_check.py WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
set_tests_properties(unit_cla_check PROPERTIES SKIP_RETURN_CODE 77)
# no CMake file of the project writes CMAKE_<LANG>_FLAGS[_<CONFIG>] (the user's and CMake's: the project's flags are
# compile options after them): a set(CMAKE_CUDA_FLAGS_RELEASE ...) in the CUDA branch holds no refused flag for the
# checks of the values to see, and runs only in a CUDA build; this scan of the source runs in every build
add_test(NAME unit_cmake_flag_vars COMMAND ${PY} ${T}/check_cmake_flag_vars.py ${CMAKE_SOURCE_DIR})
add_test(NAME unit_cmake_flag_vars_selftest COMMAND ${PY} ${T}/check_cmake_flag_vars.py --selftest)
# and at configure time (top-level CMakeLists.txt cppmpas_check_fp_variables): a flag variable whose value in the
# project's scope differs from its cache entry is refused, whatever wrote it (here a CMAKE_PROJECT_INCLUDE file)
add_test(NAME cmake_flag_vars_shadow COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/cmake_shadow'; mkdir -p '${W}/cmake_shadow' && echo 'set(CMAKE_CXX_FLAGS_RELEASE \"-O2\")' > '${W}/cmake_shadow/inc.cmake' && out=$(${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_shadow/b' -DCMAKE_BUILD_TYPE=Release '-DCMAKE_PROJECT_INCLUDE=${W}/cmake_shadow/inc.cmake' 2>&1); rc=$?; rm -rf '${W}/cmake_shadow'; echo \"$out\" | tail -5; [ $rc -ne 0 ] && echo \"$out\" | tr -s '\\n ' '  ' | grep -q 'CMAKE_CXX_FLAGS_RELEASE is .-O2. here but'")
set_tests_properties(cmake_flag_vars_shadow PROPERTIES FIXTURES_REQUIRED work_dir)
add_test(NAME err_cmake_flag_vars_force COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/cmake_force'; mkdir -p '${W}/cmake_force' && echo 'set(CMAKE_CXX_FLAGS_RELEASE \"-O2\" CACHE STRING \"\" FORCE)' > '${W}/cmake_force/inc.cmake' && out=$(${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_force/b' -DCMAKE_BUILD_TYPE=RELEASE '-DCMAKE_PROJECT_INCLUDE=${W}/cmake_force/inc.cmake' 2>&1); rc=$?; rm -rf '${W}/cmake_force'; echo \"$out\" | tail -5; [ $rc -ne 0 ] && echo \"$out\" | tr -s '\\n ' '  ' | grep -q 'CMAKE_CXX_FLAGS_RELEASE in the cache is .-O2. but CMake initialised it'")
set_tests_properties(err_cmake_flag_vars_force PROPERTIES FIXTURES_REQUIRED work_dir)
# the snapshot above accepts a re-configure of an existing build tree (the cache CMake wrote, and a user's -D)
add_test(NAME cmake_flag_vars_reconfigure COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/cmake_reconf'; mkdir -p '${W}/cmake_reconf' && ${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_reconf/b' -DCMAKE_BUILD_TYPE=Release > '${W}/cmake_reconf/1.log' 2>&1 && ${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_reconf/b' > '${W}/cmake_reconf/2.log' 2>&1 && ${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_reconf/b' -DCMAKE_CXX_FLAGS=-g1 > '${W}/cmake_reconf/3.log' 2>&1; rc=$?; tail -5 '${W}/cmake_reconf/'*.log; rm -rf '${W}/cmake_reconf'; exit $rc")
set_tests_properties(cmake_flag_vars_reconfigure PROPERTIES FIXTURES_REQUIRED work_dir)
# MYNN's destination-ordered mul_dst / add_dst (physics/bl_mynn.hpp): a * b and a + b on finite operands, the first
# operand's NaN of two, phim / phih's NaN as MPAS's, in GCC's AT&T and Intel assembler dialects (tests/test_mynn_dst.cpp)
add_executable(test_mynn_dst test_mynn_dst.cpp)
target_link_libraries(test_mynn_dst PRIVATE cppmpas)
add_test(NAME unit_mynn_dst_order COMMAND test_mynn_dst)
add_executable(test_mynn_dst_intel test_mynn_dst.cpp)
target_link_libraries(test_mynn_dst_intel PRIVATE cppmpas)
target_compile_options(test_mynn_dst_intel PRIVATE -masm=intel)
add_test(NAME unit_mynn_dst_order_intel COMMAND test_mynn_dst_intel)
# every flag that changes results, in every place a flag comes from (CMAKE_<LANG>_FLAGS of every configuration, the
# CUDA flags without a CUDA build, the linker flags, the environment, a directory, a target, a source file), each
# refused with its name, and look-alike flags (-fno-fast-math, --fmad=false, ...) accepted (tests/check_fp_flags.py)
add_test(NAME cmake_fp_flags COMMAND ${PY} ${T}/check_fp_flags.py ${CMAKE_COMMAND} ${CMAKE_SOURCE_DIR}
  ${W}/cmake_fp_flags "${CMAKE_GENERATOR}" ${CMAKE_CXX_COMPILER})
set_tests_properties(cmake_fp_flags PROPERTIES FIXTURES_REQUIRED work_dir)

# the CPU build has none of the GPU's capacity limits (work arrays, columns, RBF points)
add_executable(test_backend test_backend.cpp)
target_link_libraries(test_backend PRIVATE cppmpas)
add_test(NAME unit_backend COMMAND test_backend)
# the CUDA device probe's classification (core/gpu_probe.hpp, used by gpu::init): only a missing device is a skip
add_executable(test_gpu_probe test_gpu_probe.cpp)
target_link_libraries(test_gpu_probe PRIVATE cppmpas)
add_test(NAME unit_gpu_probe COMMAND test_gpu_probe)

# local edge / vertex order and in-memory arrays against an independent re-implementation
foreach(case MW SC JW)
  add_test(NAME order_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -f '${W}/dump_${case}.nc' && '${EXE}' dump '${${case}}' '${W}/dump_${case}.nc' && ${Python3_EXECUTABLE} -I '${T}/check_order.py' '${${case}}' '${W}/dump_${case}.nc' ${case}")
  set_tests_properties(order_${case} PROPERTIES FIXTURES_REQUIRED work_dir)
endforeach()
add_test(NAME order_init_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -f '${W}/dump_mw_init.nc' && '${EXE}' dump '${W}/mw_init.nc' '${W}/dump_mw_init.nc' --init && ${Python3_EXECUTABLE} -I '${T}/check_order.py' '${W}/mw_init.nc' '${W}/dump_mw_init.nc' MW --init qv")
add_test(NAME order_init_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -f '${W}/dump_sc_init.nc' && '${EXE}' dump '${W}/sc_init.nc' '${W}/dump_sc_init.nc' --init --scalars qv,qc,qr && ${Python3_EXECUTABLE} -I '${T}/check_order.py' '${W}/sc_init.nc' '${W}/dump_sc_init.nc' SC --init qv,qc,qr")
set_tests_properties(order_init_MW order_init_SC PROPERTIES FIXTURES_REQUIRED inputs)
# an init file read as a grid: its vertical fields (nVertLevels and nVertLevelsP1) are left out (tests/
# check_grid_of_init.py: info reads the same fields from it as from a copy without its vertical variables)
add_test(NAME grid_read_of_init COMMAND ${PY} ${T}/check_grid_of_init.py ${EXE} ${W}/mw_init.nc ${W}/grid_read_of_init)
add_test(NAME global_atts COMMAND ${PY} ${T}/check_global_atts.py ${EXE} ${MW} ${W}/mw_init_long_parent.nc ${W})
set_tests_properties(grid_read_of_init global_atts PROPERTIES FIXTURES_REQUIRED inputs)

# read -> write -> tools/mpas_compare.py identical
foreach(case MW SC JW)
  add_test(NAME roundtrip_grid_${case} COMMAND ${PY} ${T}/roundtrip.py ${EXE} ${CPPMPAS_MPAS_COMPARE} ${${case}} ${W} grid)
endforeach()
add_test(NAME roundtrip_init_MW COMMAND ${PY} ${T}/roundtrip.py ${EXE} ${CPPMPAS_MPAS_COMPARE} ${W}/mw_init.nc ${W} init qv)
add_test(NAME roundtrip_init_SC COMMAND ${PY} ${T}/roundtrip.py ${EXE} ${CPPMPAS_MPAS_COMPARE} ${W}/sc_init.nc ${W} init qv,qc,qr)
set_tests_properties(roundtrip_init_MW roundtrip_init_SC PROPERTIES FIXTURES_REQUIRED inputs)

# history writer layout and values
# every field the reader handles (fields of several ranks and kinds; the order mixes them so the dimension order
# MPAS defines is exercised)
set(HIST_FIELDS "xtime,u,latCell,lonCell,xCell,yCell,zCell,indexToCellID,latEdge,lonEdge,xEdge,yEdge,zEdge,indexToEdgeID,latVertex,lonVertex,xVertex,yVertex,zVertex,indexToVertexID,cellsOnEdge,nEdgesOnCell,nEdgesOnEdge,edgesOnCell,edgesOnEdge,weightsOnEdge,dvEdge,dcEdge,angleEdge,areaCell,areaTriangle,cellsOnCell,verticesOnCell,verticesOnEdge,edgesOnVertex,cellsOnVertex,kiteAreasOnVertex,meshDensity,fEdge,fVertex,edgeNormalVectors,localVerticalUnitVectors,cellTangentPlane,nominalMinDc,bdyMaskCell,bdyMaskEdge,bdyMaskVertex,cf1,cf2,cf3,zgrid,rdzw,dzu,rdzu,fzm,fzp,zxu,zz,zb,zb3,dss,deriv_two,coeffs_reconstruct,initial_time,u_init,v_init,t_init,w,rho,theta,rho_base,theta_base,surface_pressure")
add_test(NAME history_MW COMMAND ${PY} ${T}/check_history.py ${EXE} ${W}/mw_init.nc ${CPPMPAS_MPAS_REGISTRY} ${W} "${HIST_FIELDS},qv" qv 0123456789)
add_test(NAME history_SC COMMAND ${PY} ${T}/check_history.py ${EXE} ${W}/sc_init.nc ${CPPMPAS_MPAS_REGISTRY} ${W} "${HIST_FIELDS},qv,qc,qr" qv,qc,qr)
set_tests_properties(history_MW history_SC PROPERTIES FIXTURES_REQUIRED inputs)

# unhandled input is an error with a clear message
function(cppmpas_error_test name text)
  add_test(NAME err_${name} COMMAND ${PY} ${T}/expect_error.py "${text}" ${EXE} ${ARGN})
  set_tests_properties(err_${name} PROPERTIES FIXTURES_REQUIRED inputs)
endfunction()
cppmpas_error_test(periodic "is_periodic = YES" info ${W}/err_periodic.nc)
cppmpas_error_test(missing_var "required mesh variable dvEdge is missing" info ${W}/err_missing_dvEdge.nc)
cppmpas_error_test(float_var "variable dvEdge has NetCDF type 5" info ${W}/err_float_dvEdge.nc)
cppmpas_error_test(netcdf4 "NetCDF format netCDF-4/HDF5 is not handled" info ${W}/err_netcdf4.nc)
cppmpas_error_test(index_ids "indexToEdgeID(1) = 2" info ${W}/err_index_ids.nc)
cppmpas_error_test(boundary "lies on the mesh boundary (cellsOnCell = 0)" info ${W}/err_boundary.nc)
# a limited-area mask is read (the reader accepts it); without config_apply_lbcs mpas_atm_bdy_checks refuses it
# (mpas_atm_boundaries.F:830-837)
cppmpas_error_test(bdymask "Boundary cells found in the bdyMaskCell field, but config_apply_lbcs = false" init
  ${W}/err_bdymask.nc ${W}/err_bdymask_out.nc --fields u --namelist ${CPPMPAS_REFS_DIR}/mpas842-dbl-mw-001/MW/forecast/namelist.atmosphere)
cppmpas_error_test(two_records "has 2 time records" info --init ${W}/err_two_records.nc)
cppmpas_error_test(missing_init_var "required variable zz of the input stream is missing" info --init ${W}/err_missing_zz.nc)
# a constituent the input file lacks keeps its default 0 with MPAS's warning (the RG input has no qi, qs, qg)
add_test(NAME err_missing_scalar COMMAND ${PY} ${T}/expect_error.py --warning "Variable qr not in input file."
  ${EXE} info --init --scalars qv,qc,qr ${W}/err_missing_qr.nc)
set_tests_properties(err_missing_scalar PROPERTIES FIXTURES_REQUIRED inputs)
cppmpas_error_test(bad_dims "variable u has dimensions (Time, nVertLevels, nEdges)" info --init ${W}/err_bad_dims_u.nc)
cppmpas_error_test(unknown_scalar "scalar 'qz' is not a constituent" info --init --scalars qv,qz ${W}/mw_init.nc)
cppmpas_error_test(unported_field "variable 'relhum' has no CPPMPAS port" history ${W}/mw_init.nc ${W}/x.nc --fields u,relhum)
cppmpas_error_test(boundary_edge "edge 8 lies on the mesh boundary (cellsOnEdge = 0)" info ${W}/err_boundary_edge.nc)
cppmpas_error_test(boundary_vertex "vertex 10 lies on the mesh boundary (cellsOnVertex = 0)" info ${W}/err_boundary_vertex.nc)
cppmpas_error_test(cellsOnEdge_range "cellsOnEdge(2, 8) = 1601 outside 1..1600" info ${W}/err_cellsOnEdge_range.nc)
cppmpas_error_test(cellsOnCell_neg "cellsOnCell(3, 6) = -3 outside 1..1600" info ${W}/err_cellsOnCell_neg.nc)
cppmpas_error_test(verticesOnEdge_zero "verticesOnEdge(1, 5) = 0 outside 1..3200" info ${W}/err_verticesOnEdge_zero.nc)
cppmpas_error_test(edgesOnVertex_range "edgesOnVertex(2, 4) = 4805 outside 1..4800" info ${W}/err_edgesOnVertex_range.nc)
cppmpas_error_test(edgesOnEdge_range "edgesOnEdge(1, 7) = 4801 outside 1..4800" info ${W}/err_edgesOnEdge_range.nc)
cppmpas_error_test(nEdgesOnEdge "nEdgesOnEdge(11) = 13 outside 0..maxEdges2" info ${W}/err_nEdgesOnEdge.nc)
cppmpas_error_test(nEdgesOnCell "nEdgesOnCell(4) = 7 outside 1..maxEdges" info ${W}/err_nEdgesOnCell.nc)
cppmpas_error_test(missing_nvl "dimension nVertLevels is missing" info --init ${W}/err_missing_nvl.nc)
cppmpas_error_test(zero_dim "dimension nVertices = 0 outside 1..2147483646" info ${W}/err_zero_dim.nc)
cppmpas_error_test(two "dimension TWO is not 2" info ${W}/err_two.nc)
cppmpas_error_test(long_att "global attribute mesh_spec has 513 characters" info --init ${W}/err_long_mesh_spec.nc)
cppmpas_error_test(strlen "StrLen = 32, MPAS writes 64" info --init ${W}/err_strlen.nc)
cppmpas_error_test(nvlp1 "nVertLevelsP1 != nVertLevels + 1" info --init ${W}/err_nvlp1.nc)
cppmpas_error_test(no_qv "qv is not among the active scalars" info --init --scalars qc ${W}/mw_init.nc)
cppmpas_error_test(dup_scalar "scalar 'qv' is given twice" info --init --scalars qv,qv ${W}/mw_init.nc)
cppmpas_error_test(empty_name "empty name in the list 'u,,w'" history ${W}/mw_init.nc ${W}/x.nc --fields u,,w)
add_test(NAME err_empty_list COMMAND ${PY} ${T}/expect_error.py "empty name in the list ''" sh -c
  "'${EXE}' roundtrip '${W}/mw_init.nc' '${W}/x.nc' --init --fields ''")
set_tests_properties(err_empty_list PROPERTIES FIXTURES_REQUIRED inputs)
cppmpas_error_test(trailing_comma "empty name in the list 'u,'" history ${W}/mw_init.nc ${W}/x.nc --fields u,)
cppmpas_error_test(unknown_field "variable 'notavar' is not defined in MPAS-Atmosphere's Registry" history ${W}/mw_init.nc ${W}/x.nc --fields notavar)
# a field that is neither read nor computed is refused before the output file is created (the output directory does
# not exist: creating the file would fail with another message)
add_test(NAME err_unheld_field COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/no_such_dir'; ${Python3_EXECUTABLE} -I '${T}/expect_error.py' 'write ru: the field was neither read nor computed' '${EXE}' history '${W}/mw_init.nc' '${W}/no_such_dir/unheld.nc' --fields u,ru")
set_tests_properties(err_unheld_field PROPERTIES FIXTURES_REQUIRED inputs)

# tests/compare_arrays.py itself: value bytes, variable types and attribute types are compared
add_test(NAME compare_arrays_unit COMMAND ${PY} ${T}/test_compare_arrays.py ${W})
set_tests_properties(compare_arrays_unit PROPERTIES FIXTURES_REQUIRED work_dir)

# ---------------------------------------------------------------------------------------------------------------
# libm / libmvec entries of the reference (src/core/libm.hpp) against this machine's glibc 2.41 (FMA, AVX2)
add_executable(test_libm test_libm.cpp)
target_link_libraries(test_libm PRIVATE cppmpas mvec m)
add_test(NAME unit_libm COMMAND test_libm 2000000)

# src/core/namelist_table.inc is what tools/gen_namelist_table.py makes of the Registry and the reference namelists,
# and of the namelists of the restart runs (tests/namelists/RGR_restart: a copy of mpas842-dbl-rgr-001/RGR/restart/
# namelist.atmosphere, checked by restart_recipe_RGR; tests/namelists/RGR24_restart: mpas842-dbl-rgr24-001's, checked by
# restart_recipe_RGR24; tests/namelists/MW_restart: the MW forecast namelist restarted from the
# reference's restart file at 00:30:06, verified by the dycore_restart_MW_* tests) and of RGCP's
# (mpas842-dbl-rgcp-001). RGCP24's namelists are RGCP's with RG24's run duration and stream intervals (no value of
# theirs is missing from the table; dycore_run_long_RGCP24 reads them); they are left out here because one CI job
# holds at most six reference releases (ci/plan.py MAX_REFS). The namelists of the larger-mesh cases are read from
# their copies in tests/namelists/<case> (the releases are 5-11 GB each; namelist_copy_<case> checks each copy against
# its release, in that case's job).
set(CPPMPAS_MESH_NAMELIST_CASES RG120/steps RG120/forecast RGV48/steps RGV48/forecast RGV48L/forecast
  RG120L/forecast RGL/steps RGL/forecast RGSST/steps RGSST/forecast RGSST/restart RGOV/steps RGOV/forecast
  RGOV/restart RGOFF/steps RGOFF/forecast RGOFF/restart RGKF/steps RGKF/forecast RGKF/restart RGNMP/steps RGNMP/forecast RGNMP/restart
  RGCFT/steps RGCFT/forecast RGCFT/restart RGSFC/steps RGSFC/forecast RGSFC/restart RGTDK/steps RGTDK/forecast RGTDK/restart
  RGTHA/steps RGTHA/forecast RGTHA/restart RGRE/steps RGRE/forecast RGRE/restart RGCPRE/steps RGCPRE/forecast
  RGCAM/steps RGCAM/forecast RGCAM/restart
  RGOML/steps RGOML/forecast RGOML/restart
  RGCPTHA/steps RGCPTHA/forecast RGCPTHA/restart
  RGCPKF/steps RGCPKF/forecast RGCPKF/restart RGCPTDK/steps RGCPTDK/forecast RGCPTDK/restart
  RGCPNTK/steps RGCPNTK/forecast RGCPNTK/restart RGCPNMP/steps RGCPNMP/forecast RGCPNMP/restart
  RGCPCFT/steps RGCPCFT/forecast RGCPCFT/restart RGCPCAM/steps RGCPCAM/forecast RGCPCAM/restart
  RGCPYSU/steps RGCPYSU/forecast RGCPYSU/restart RGCPYSO/steps RGCPYSO/forecast RGCPYSO/restart
  RGMYNN/steps RGMYNN/forecast RGMYNN/restart
  RGIAU/steps RGIAU/forecast RGIAU/restart
  SCLES/steps SCLES/forecast SCLES_restart SCTKE/steps SCTKE/forecast SCTKE_restart SC_restart
  RGOVLN/steps RGOVLN/forecast RGOVLR/steps RGOVLR/forecast RGOVLM/steps RGOVLM/forecast RGOVLE/steps RGOVLE/forecast
  RGOVLX/steps RGOVLX/forecast RGOVLEL/steps RGOVLEL/forecast RGOVLXL/steps RGOVLXL/forecast RGMPT/steps RGMPT/forecast
  RGNMIC/steps RGNMIC/forecast RGGRN/steps RGGRN/forecast RGGRN/restart
  RGMYL/steps RGMYL/forecast RGMYP/steps RGMYP/forecast RGMYM/steps RGMYM/forecast RGMYB/steps RGMYB/forecast
  RGMYC/steps RGMYC/forecast RGMYT/steps RGMYT/forecast RGMYT/restart
  RGNMA/steps RGNMA/forecast RGNMA/restart RGNMB/steps RGNMB/forecast RGNMB/restart
  RGNMC/steps RGNMC/forecast RGNMC/restart RGNMD/steps RGNMD/forecast RGNMD/restart
  RGNME/steps RGNME/forecast RGNME/restart RGNMF/steps RGNMF/forecast RGNMF/restart
  RGNMG/steps RGNMG/forecast RGNMG/restart RGNMH/steps RGNMH/forecast RGNMH/restart
  RGURB/steps RGURB/forecast RGURB/restart
  RGUGWP/steps RGUGWP/forecast RGUGWP/restart RGNGW/steps RGNGW/forecast RGNGW/restart
  RGXLW/steps RGXLW/forecast RGXMP/steps RGXMP/forecast RGXLSM/steps RGXLSM/forecast RGMY2/steps RGMY2/forecast
  RGCPXLW/steps RGCPXLW/forecast RGCPXMP/steps RGCPXMP/forecast RGCPXLSM/steps RGCPXLSM/forecast)
foreach(_c RGCDLW RGCDRAD RGCDCU RGCDPBL RGCDBK RGCDBS RGCPCDLW RGCPCDRAD RGCPCDCU RGCPCDPBL RGCPCDBK
           RGCPCDBS)  # RGOV's cadences one part at a time (below)
  list(APPEND CPPMPAS_MESH_NAMELIST_CASES ${_c}/steps ${_c}/forecast ${_c}/restart)
endforeach()
foreach(_c RGOSCU RGOSGW RGOSCLD RGOSALB RGOSSNO RGOSYSU RGCPOSCU RGCPOSGW RGCPOSCLD RGCPOSALB
           RGCPOSSNO)  # RGOFF's switches one at a time (below)
  list(APPEND CPPMPAS_MESH_NAMELIST_CASES ${_c}/steps ${_c}/forecast ${_c}/restart)
endforeach()
foreach(_c RGSUS RGSUD RGSUT RGSUSD RGSUST RGSUDT RGCPSUS RGCPSUD RGCPSUT RGCPSUSD RGCPSUST
           RGCPSUDT)  # RGSST's surface updates one or two at a time (below)
  list(APPEND CPPMPAS_MESH_NAMELIST_CASES ${_c}/steps ${_c}/forecast ${_c}/restart)
endforeach()
set(CPPMPAS_MESH_NAMELISTS)
foreach(c IN LISTS CPPMPAS_MESH_NAMELIST_CASES)
  list(APPEND CPPMPAS_MESH_NAMELISTS "'${CMAKE_SOURCE_DIR}/tests/namelists/${c}/namelist.atmosphere'")
endforeach()
string(REPLACE ";" " " CPPMPAS_MESH_NAMELISTS "${CPPMPAS_MESH_NAMELISTS}")
add_test(NAME namelist_table_current COMMAND ${CMAKE_COMMAND} -E env sh -c
  "${Python3_EXECUTABLE} -I '${CMAKE_SOURCE_DIR}/tools/gen_namelist_table.py' '${CPPMPAS_MPAS_REGISTRY}' ${CPPMPAS_REFS_DIR}/mpas842-dbl-mw-001/MW/steps/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-mw-001/MW/forecast/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-sc-001/SC/steps/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-sc-001/SC/forecast/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-jw-001/JW/steps/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-jw-001/JW/forecast/namelist.atmosphere '${CMAKE_SOURCE_DIR}/tests/namelists/MW_restart/namelist.atmosphere' ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg-004/RG/steps/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg-004/RG/forecast/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg24-001/RG24/steps/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg24-001/RG24/forecast/namelist.atmosphere '${CMAKE_SOURCE_DIR}/tests/namelists/RGR_restart/namelist.atmosphere' ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp-001/RGCP/steps/namelist.atmosphere ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp-001/RGCP/forecast/namelist.atmosphere '${CMAKE_SOURCE_DIR}/tests/namelists/RGR24_restart/namelist.atmosphere' ${CPPMPAS_MESH_NAMELISTS} > '${W}/namelist_table.inc' && ${CMAKE_COMMAND} -E compare_files '${W}/namelist_table.inc' '${CMAKE_SOURCE_DIR}/src/core/namelist_table.inc'")
set_tests_properties(namelist_table_current PROPERTIES FIXTURES_REQUIRED work_dir)

# ---------------------------------------------------------------------------------------------------------------
# The MPAS v8.4.2 FP64 references (Xassemblianist/cppmpas-data releases mpas842-dbl-{mw,sc,jw}-001, extracted under
# CPPMPAS_REFS_DIR): reader on the real init files, and atm_mpas_init_block against what MPAS wrote.
set(CPPMPAS_REFS_DIR "" CACHE PATH "directory holding mpas842-dbl-{mw,sc,jw}-001/ (extracted reference releases)")
set(REF_MW ${CPPMPAS_REFS_DIR}/mpas842-dbl-mw-001/MW)
set(REF_SC ${CPPMPAS_REFS_DIR}/mpas842-dbl-sc-001/SC)
set(REF_JW ${CPPMPAS_REFS_DIR}/mpas842-dbl-jw-001/JW)
set(INIT_MW ${REF_MW}/init/mtn_wave_init.nc)
set(INIT_SC ${REF_SC}/init/supercell_init.nc)
set(INIT_JW ${REF_JW}/init/x1.40962.init.nc)
set(RST_MW ${REF_MW}/forecast/restart.0000-01-01_00.30.06.nc)
set(RST_SC ${REF_SC}/forecast/restart.0000-01-01_00.30.03.nc)
set(RST_JW ${REF_JW}/forecast/restart.0000-01-02_00.07.30.nc)
set(SCAL_MW qv)
set(SCAL_SC qv,qc,qr)
set(SCAL_JW qv)
# arrays atm_core_init computes that MPAS writes: time-invariant ones in the restart stream (Registry.xml:
# 535-537, 564, 566, 680-682; nothing changes them after the init block; nominalMinDc is set from config_len_disp
# before it), and the time-level-1 state, pressure_p and xtime (= config_start_time) in the first (t = 0) record of
# the every-step history (written before step 1)
set(INIT_RESTART_FIELDS edgeNormalVectors,localVerticalUnitVectors,cellTangentPlane,coeffs_reconstruct,dss,exner_base,rtheta_base,pressure_base,nominalMinDc)
set(INIT_STEP0_FIELDS rho_zz,theta_m,pressure_p,xtime)
foreach(case MW SC JW)
  # the reader on the reference's own init files (round trip and in-memory order)
  add_test(NAME roundtrip_refinit_${case} COMMAND ${PY} ${T}/roundtrip.py ${EXE} ${CPPMPAS_MPAS_COMPARE} ${INIT_${case}}
    ${W}/ref_${case} init ${SCAL_${case}})
  add_test(NAME order_refinit_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/dump_refinit_${case}.nc' && '${EXE}' dump '${INIT_${case}}' '${W}/dump_refinit_${case}.nc' --init --scalars ${SCAL_${case}} && ${Python3_EXECUTABLE} -I '${T}/check_order.py' '${INIT_${case}}' '${W}/dump_refinit_${case}.nc' ${case} --init ${SCAL_${case}}")
  # the reader on the reference restart file: its input-stream subset, values and in-memory order
  add_test(NAME readrestart_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/dump_rst_${case}.nc' && '${EXE}' dump '${RST_${case}}' '${W}/dump_rst_${case}.nc' --init --scalars ${SCAL_${case}} && ${Python3_EXECUTABLE} -I '${T}/check_order.py' '${RST_${case}}' '${W}/dump_rst_${case}.nc' ${case} --init ${SCAL_${case}}")
  # atm_mpas_init_block on the reference init file with the reference namelist
  add_test(NAME init_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/init_${case}.nc' && '${EXE}' init '${INIT_${case}}' '${W}/init_${case}.nc' --namelist '${REF_${case}}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --fields ${INIT_RESTART_FIELDS},${INIT_STEP0_FIELDS}")
  set_tests_properties(init_run_${case} PROPERTIES FIXTURES_SETUP init_${case})
  add_test(NAME init_restart_${case} COMMAND ${PY} ${T}/compare_arrays.py ${RST_${case}} ${W}/init_${case}.nc
    ${INIT_RESTART_FIELDS})
  add_test(NAME init_step0_${case} COMMAND ${PY} ${T}/compare_arrays.py ${REF_${case}}/steps/step.0000-01-01_00.00.00.nc
    ${W}/init_${case}.nc ${INIT_STEP0_FIELDS})
  set_tests_properties(init_restart_${case} init_step0_${case} PROPERTIES FIXTURES_REQUIRED init_${case})
endforeach()
# the history writer on MPAS's own JW init file: a sphere (on_a_sphere = YES) with pentagons
add_test(NAME history_JW COMMAND ${PY} ${T}/check_history.py ${EXE} ${INIT_JW} ${CPPMPAS_MPAS_REGISTRY} ${W}/ref_JW "${HIST_FIELDS},qv" qv)
# the namelist reader on variants of the MW reference namelist
add_test(NAME namelist_MW COMMAND ${PY} ${T}/check_namelist.py ${EXE} ${REF_MW}/steps/namelist.atmosphere ${W}/namelist)
# the free options (config_dt, config_start_time, config_run_duration, config_len_disp,
# config_block_decomp_file_prefix) and the explicit scheme names on MPAS's generated default namelist (RGDEF's,
# tests/namelists/RGDEF; namelist_RGDEF_recipe checks it is the reference's): accepted values, the refusals, and
# respelled physics that must run as the suite it resolves to (`cppmpas namelist`)
add_test(NAME namelist_free COMMAND ${PY} ${T}/check_namelist_free.py ${EXE}
  ${CMAKE_SOURCE_DIR}/tests/namelists/RGDEF/namelist.atmosphere ${W}/namelist_free)
# --unverified: every array of the init block is proven for an even nVertLevels (initdump tests), and every reference
# has one; the synthetic sc_init.nc has nVertLevels = 3, so exner (the pow tail) needs --unverified there
cppmpas_error_test(unverified "field exner is computed by a port not yet verified against MPAS output; --unverified writes it anyway"
  init ${W}/sc_init.nc ${W}/x.nc --namelist ${REF_SC}/steps/namelist.atmosphere --scalars qv,qc,qr --fields pv_edge,exner)
add_test(NAME init_unverified_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -f '${W}/init_unverified_SC.nc' && '${EXE}' init '${W}/sc_init.nc' '${W}/init_unverified_SC.nc' --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --fields pv_edge,exner --unverified && ${Python3_EXECUTABLE} -I '${T}/check_nc_fields.py' '${W}/init_unverified_SC.nc' pv_edge,exner && rm '${W}/init_unverified_SC.nc'")
set_tests_properties(init_unverified_SC PROPERTIES FIXTURES_REQUIRED inputs)
# meshDensity = 2 in one cell and config_h_ScaleWithMesh = true (the MW namelist with JW's value): an even nCells
# (MW: 1600), so the meshScaling* arrays are verified (RGV48, initdump_RGV48_*) and written without --unverified; an
# odd nCells with meshDensity(nCells) other than 1 is refused (mesh_scaling_unverified, unit_init_guards)
add_test(NAME init_scaled_mesh COMMAND ${CMAKE_COMMAND} -E env sh -c
  "sed 's/config_h_ScaleWithMesh = false/config_h_ScaleWithMesh = true/' '${REF_MW}/steps/namelist.atmosphere' > '${W}/namelist_scaled' && grep -q 'config_h_ScaleWithMesh = true' '${W}/namelist_scaled' && rm -f '${W}/init_scaled_mesh.nc' && '${EXE}' init '${W}/mw_init_dense.nc' '${W}/init_scaled_mesh.nc' --namelist '${W}/namelist_scaled' --scalars qv --fields meshScalingDel2,meshScalingRegionalCell && ${Python3_EXECUTABLE} -I '${T}/check_nc_fields.py' '${W}/init_scaled_mesh.nc' meshScalingDel2,meshScalingRegionalCell && rm '${W}/init_scaled_mesh.nc'")
set_tests_properties(init_scaled_mesh PROPERTIES FIXTURES_REQUIRED inputs)
# guards and atm_core_init steps on the MW reference init file
add_executable(test_init_guards test_init_guards.cpp)
target_link_libraries(test_init_guards PRIVATE cppmpas)
add_test(NAME unit_init_guards COMMAND test_init_guards ${INIT_MW} ${REF_MW}/steps/namelist.atmosphere)
# the drivers' column bounds, ozone levels and CAM co2 years that a run refuses before it starts (no reference reaches
# them: physics/mpas_atmphys_levels.cpp)
add_executable(test_physics_levels test_physics_levels.cpp)
target_link_libraries(test_physics_levels PRIVATE cppmpas)
add_test(NAME unit_physics_levels COMMAND test_physics_levels)
# the scalar tail cells of meshScalingRegionalCell's vectorised loop that no reference runs (synthetic meshes; the FP32
# twin unit_fp32_mesh_scaling_tail in fp32.cmake)
add_executable(test_mesh_scaling_tail test_mesh_scaling_tail.cpp)
target_link_libraries(test_mesh_scaling_tail PRIVATE cppmpas)
add_test(NAME unit_mesh_scaling_tail COMMAND test_mesh_scaling_tail)
# the lbc_in stream's reference time, input alarm and record times, the limited-area restart's acceptance and refusals
# (core_atmosphere/atm_boundaries.hpp)
add_executable(test_lbc test_lbc.cpp)
target_link_libraries(test_lbc PRIVATE cppmpas)
add_test(NAME unit_lbc COMMAND test_lbc ${W})
set_tests_properties(unit_lbc PROPERTIES FIXTURES_REQUIRED work_dir)
# the namelist reader's values and refusals (bit patterns of reals, 32-bit integers, groups, StrKIND), the scalars the
# namelist activates, and the table generator's refusals
# the soundings (mpas_soundings.F): the stations file, gfortran's F / I output, the level arithmetic, the
# nearest-cell walk, the alarm and the files (tests/test_soundings.cpp)
add_executable(test_soundings test_soundings.cpp)
target_link_libraries(test_soundings PRIVATE cppmpas)
add_test(NAME unit_soundings COMMAND test_soundings ${W})
set_tests_properties(unit_soundings PROPERTIES FIXTURES_REQUIRED work_dir)
# the soundings without the physics suite (MW's dycore-only run with a &soundings record added): no verified port
add_test(NAME err_sounding_no_physics COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/err_sounding_no_physics' && mkdir -p '${W}/err_sounding_no_physics' && cp '${REF_MW}/forecast/namelist.atmosphere' '${W}/err_sounding_no_physics/' && printf \"&soundings\\n    config_sounding_interval = '01:00:00'\\n/\\n\" >> '${W}/err_sounding_no_physics/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"config_sounding_interval = '01:00:00' without the physics suite has no verified port\" '${EXE}' run '${INIT_MW}' '${W}/err_sounding_no_physics' --namelist '${W}/err_sounding_no_physics/namelist.atmosphere' --scalars qv --steps 1 --every 0")

# without the physics suite: a physics option off MW's, JW's and SC's values (config_o3climatology = true, the Registry
# default that MPAS's idealized namelists set false), and MW's dycore options with JW's config_zd (no reference's set)
foreach(e "o3;s/config_o3climatology = false/config_o3climatology = true/;config_o3climatology = true other than MW's, JW's and SC's value with config_physics_suite = 'none' has no verified port"
          "dycore_set;s/config_zd = 10500.0/config_zd = 22000.0/;this combination of the dycore options")
  list(GET e 0 name)
  list(GET e 1 sed)
  list(GET e 2 text)
  add_test(NAME err_none_${name} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/err_none_${name}' && mkdir -p '${W}/err_none_${name}' && sed '${sed}' '${REF_MW}/forecast/namelist.atmosphere' > '${W}/err_none_${name}/namelist.atmosphere' && ! cmp -s '${REF_MW}/forecast/namelist.atmosphere' '${W}/err_none_${name}/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"${text}\" '${EXE}' run '${INIT_MW}' '${W}/err_none_${name}' --namelist '${W}/err_none_${name}/namelist.atmosphere' --scalars qv --steps 1 --every 0")
endforeach()

add_executable(test_namelist test_namelist.cpp)
target_link_libraries(test_namelist PRIVATE cppmpas)
add_test(NAME unit_namelist COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && '$<TARGET_FILE:test_namelist>' '${REF_MW}/steps/namelist.atmosphere' '${W}'")
# reals in a process locale whose decimal point is ',' (its own scratch directory: unit_namelist writes the same file
# name, and CTest may run the two at once) (needs a de_DE, fr_FR or tr_TR locale: reported as skipped, not passed, without one)
add_test(NAME unit_namelist_locale COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}/namelist_locale' && '$<TARGET_FILE:test_namelist>' '${REF_MW}/steps/namelist.atmosphere' '${W}/namelist_locale' locale")
set_tests_properties(unit_namelist_locale PROPERTIES SKIP_RETURN_CODE 77)
add_test(NAME namelist_gen_errors COMMAND ${PY} ${T}/check_gen_namelist.py ${CMAKE_SOURCE_DIR}/tools/gen_namelist_table.py
  ${CPPMPAS_MPAS_REGISTRY} ${REF_MW}/steps/namelist.atmosphere ${W}/gen_namelist)
# --scalars must be the scalars the namelist's packages activate
cppmpas_error_test(scalars_extra "--scalars must be qv: the scalars the namelist activates" init ${INIT_MW} ${W}/x.nc
  --namelist ${REF_MW}/steps/namelist.atmosphere --scalars qv,qc,qr --fields dss)
cppmpas_error_test(scalars_missing "--scalars must be qv,qc,qr: the scalars the namelist activates" init ${INIT_SC}
  ${W}/x.nc --namelist ${REF_SC}/steps/namelist.atmosphere --fields dss)

# ---------------------------------------------------------------------------------------------------------------
# Every field atm_mpas_init_block computes, at the initial time, against the initdump stream of the references
# mpas842-dbl-mw-003, -sc-002 and -jw-002 (the short run writes initdump.nc, output_interval="initial_only", at the
# first stream write of atm_core_run, mpas_atm_core.F:701, after the init block; field list INITDUMP_FIELDS of
# cppmpas-data ci/cases.py). One test per case and field, tolerance 0 (tests/compare_arrays.py: type, dimensions,
# attributes, raw bytes).
set(INITDUMP_FIELDS
  xtime
  invAreaCell invDvEdge invDcEdge invAreaTriangle edgesOnCell_sign edgesOnVertex_sign
  zb_cell zb3_cell kiteForCell advCellsForEdge nAdvCellsForEdge adv_coefs adv_coefs_3rd
  deformation_coef_c2 deformation_coef_s2 deformation_coef_cs deformation_coef_c deformation_coef_s
  meshScalingDel2 meshScalingDel4 meshScalingRegionalCell meshScalingRegionalEdge
  etp etm ewp ewm specZoneMaskCell specZoneMaskEdge specZoneMaskVertex nearestRelaxationCell
  theta_m rho_zz ru rw rho_p rtheta_base rtheta_p exner exner_base pressure_p pressure_base
  v rho_edge vorticity divergence ke pv_edge pv_vertex pv_cell gradPVt gradPVn
  uReconstructX uReconstructY uReconstructZ uReconstructZonal uReconstructMeridional)
string(REPLACE ";" "," INITDUMP_LIST "${INITDUMP_FIELDS}")
set(DUMPREF_MW ${CPPMPAS_REFS_DIR}/mpas842-dbl-mw-003/MW)
set(DUMPREF_SC ${CPPMPAS_REFS_DIR}/mpas842-dbl-sc-002/SC)
set(DUMPREF_JW ${CPPMPAS_REFS_DIR}/mpas842-dbl-jw-002/JW)
set(DUMPINIT_MW ${DUMPREF_MW}/init/mtn_wave_init.nc)
set(DUMPINIT_SC ${DUMPREF_SC}/init/supercell_init.nc)
set(DUMPINIT_JW ${DUMPREF_JW}/init/x1.40962.init.nc)
foreach(case MW SC JW)
  add_test(NAME initdump_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/initdump_${case}.nc' && '${EXE}' init '${DUMPINIT_${case}}' '${W}/initdump_${case}.nc' --namelist '${DUMPREF_${case}}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --fields ${INITDUMP_LIST}")
  set_tests_properties(initdump_run_${case} PROPERTIES FIXTURES_SETUP initdump_${case})
  add_test(NAME initdump_vars_${case} COMMAND ${PY} ${T}/initdump_vars.py ${DUMPREF_${case}}/steps/initdump.nc
    ${INITDUMP_LIST})
  foreach(f IN LISTS INITDUMP_FIELDS)
    add_test(NAME initdump_${case}_${f} COMMAND ${PY} ${T}/compare_arrays.py ${DUMPREF_${case}}/steps/initdump.nc
      ${W}/initdump_${case}.nc ${f})
    set_tests_properties(initdump_${case}_${f} PROPERTIES FIXTURES_REQUIRED initdump_${case})
  endforeach()
endforeach()

# atm_compute_solve_diagnostics and mpas_reconstruct_2d as the dycore calls them (on arrays that hold values,
# rk_step 1, 2, 3), against the init state of the initdump references and an independent implementation
add_executable(test_solve_diag test_solve_diag.cpp)
target_link_libraries(test_solve_diag PRIVATE cppmpas m)
add_test(NAME unit_solve_diag COMMAND test_solve_diag
  ${DUMPINIT_MW} ${DUMPREF_MW}/steps/namelist.atmosphere ${SCAL_MW}
  ${DUMPINIT_SC} ${DUMPREF_SC}/steps/namelist.atmosphere ${SCAL_SC}
  ${DUMPINIT_JW} ${DUMPREF_JW}/steps/namelist.atmosphere ${SCAL_JW})

# tests/mutation_check.py's reading of CTest's output: a test that was not run does not kill a mutant
add_test(NAME mutation_check_unit COMMAND ${PY} ${T}/test_mutation_check.py)
# ci/plan.py --cases: an alternative that selects no test, or only a fixture setup, stops the plan
add_test(NAME ci_plan_cases COMMAND ${PY} ${T}/test_ci_plan.py)

# ---------------------------------------------------------------------------------------------------------------
# The dycore (src/core_atmosphere/atm_dycore.cpp, atm_dissipation.cpp): ten 6-s steps of the mountain wave from the
# reference init file with the reference namelist, against the every-step "bisection" stream of
# mpas842-dbl-mw-001 (step.*.nc, written by MPAS at t = 0 and after every step). One test per step and field,
# tolerance 0 (tests/compare_arrays.py: type, dimensions, attributes, raw bytes), and the whole directory through
# tools/mpas_compare.py.
set(DYCORE_MW_FIELDS xtime Time u w rho_zz theta_m rho theta pressure_p qv)
set(DYCORE_MW_STAMPS 00.00.00 00.00.06 00.00.12 00.00.18 00.00.24 00.00.30 00.00.36 00.00.42 00.00.48 00.00.54 00.01.00)
add_test(NAME dycore_run_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_MW' && mkdir -p '${W}/dycore_MW' && '${EXE}' run '${INIT_MW}' '${W}/dycore_MW' --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 10")
set_tests_properties(dycore_run_MW PROPERTIES FIXTURES_SETUP dycore_MW)
set(step 0)
foreach(stamp IN LISTS DYCORE_MW_STAMPS)
  foreach(f IN LISTS DYCORE_MW_FIELDS)
    add_test(NAME dycore_MW_step${step}_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF_MW}/steps/step.0000-01-01_${stamp}.nc ${W}/dycore_MW/step.0000-01-01_${stamp}.nc ${f})
    set_tests_properties(dycore_MW_step${step}_${f} PROPERTIES FIXTURES_REQUIRED dycore_MW)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
# tools/mpas_compare.py on the two directories: every variable of every step identical; the only difference allowed
# is the global attributes (the namelist options MPAS writes as attributes, not written yet, mpas_writer.hpp)
add_test(NAME dycore_MW_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_MW}/steps
  ${W}/dycore_MW ${W}/dycore_MW_compare.json 110)
set_tests_properties(dycore_MW_mpas_compare PROPERTIES FIXTURES_REQUIRED dycore_MW)
# the configuration checks and the clock arithmetic
add_executable(test_dycore test_dycore.cpp)
target_link_libraries(test_dycore PRIVATE cppmpas)
add_test(NAME unit_dycore COMMAND test_dycore ${INIT_MW} ${REF_MW}/steps/namelist.atmosphere ${W})
set_tests_properties(unit_dycore PROPERTIES FIXTURES_REQUIRED work_dir TIMEOUT 300)
# configurations of the other references, and meshes, that the dycore refuses before it writes anything
# the supercell (src/core_atmosphere/atm_advance_scalars.cpp, atm_dissipation_perturbation.cpp, atm_microphysics.cpp,
# src/physics/mp_kessler.hpp): ten 3-s steps with scalar transport, perturbation mixing and Kessler microphysics
# against the reference's every-step history (mpas842-dbl-sc-001 steps/), every field at tolerance 0
set(DYCORE_SC_FIELDS xtime Time u w rho_zz theta_m rho theta pressure_p qv qc qr)
set(DYCORE_SC_STAMPS 00.00.00 00.00.03 00.00.06 00.00.09 00.00.12 00.00.15 00.00.18 00.00.21 00.00.24 00.00.27 00.00.30)
add_test(NAME dycore_run_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_SC' && mkdir -p '${W}/dycore_SC' && '${EXE}' run '${INIT_SC}' '${W}/dycore_SC' --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 10")
set_tests_properties(dycore_run_SC PROPERTIES FIXTURES_SETUP dycore_SC TIMEOUT 900)
set(step 0)
foreach(stamp IN LISTS DYCORE_SC_STAMPS)
  foreach(f IN LISTS DYCORE_SC_FIELDS)
    add_test(NAME dycore_SC_step${step}_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF_SC}/steps/step.0000-01-01_${stamp}.nc ${W}/dycore_SC/step.0000-01-01_${stamp}.nc ${f})
    set_tests_properties(dycore_SC_step${step}_${f} PROPERTIES FIXTURES_REQUIRED dycore_SC)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_executable(test_microphysics test_microphysics.cpp)
target_link_libraries(test_microphysics PRIVATE cppmpas)
add_test(NAME unit_microphysics COMMAND test_microphysics ${INIT_SC} ${REF_SC}/steps/namelist.atmosphere
  ${REF_MW}/steps/namelist.atmosphere)
add_test(NAME dycore_SC_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_SC}/steps
  ${W}/dycore_SC ${W}/dycore_SC_compare.json 132)
set_tests_properties(dycore_SC_mpas_compare PROPERTIES FIXTURES_REQUIRED dycore_SC)
cppmpas_error_test(dycore_odd_levels "nVertLevels = 3 (< 4)" run ${W}/sc_init.nc
  ${W}/x_dir --namelist ${REF_MW}/steps/namelist.atmosphere --steps 1)
cppmpas_error_test(dycore_steps "--steps needs a whole number 0..1000000, not '1x'" run ${INIT_MW} ${W}/x_dir
  --namelist ${REF_MW}/steps/namelist.atmosphere --steps 1x)
cppmpas_error_test(dycore_no_steps "usage: cppmpas run" run ${INIT_MW} ${W}/x_dir
  --namelist ${REF_MW}/steps/namelist.atmosphere)
# 600 steps (label "long", about 5 minutes): the forecast run of the same reference writes output.nc at 30 and 60 min
# (records 1 and 2, after steps 300 and 600) and restart.0000-01-01_00.30.06.nc (after step 301); every field of these
# streams the port holds is compared at tolerance 0
set(DYCORE_RESTART_FIELDS xtime Time u w rho_zz theta_m pressure_p rho theta exner ru rw rtheta_p rho_p qv)
set(DYCORE_OUTPUT_FIELDS xtime u w pressure rho theta divergence vorticity ke uReconstructZonal uReconstructMeridional qv)
set(DYCORE_LONG_FIELDS ${DYCORE_RESTART_FIELDS} pressure divergence vorticity ke uReconstructZonal uReconstructMeridional)
list(REMOVE_DUPLICATES DYCORE_LONG_FIELDS)
string(REPLACE ";" "," DYCORE_LONG_LIST "${DYCORE_LONG_FIELDS}")
add_test(NAME dycore_run_long_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_MW' && mkdir -p '${W}/dycore_long_MW' && '${EXE}' run '${INIT_MW}' '${W}/dycore_long_MW' --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 600 --every 0 --write-at 300,301,600 --write-fields ${DYCORE_LONG_LIST}")
set_tests_properties(dycore_run_long_MW PROPERTIES FIXTURES_SETUP dycore_long_MW LABELS long TIMEOUT 900)
foreach(f IN LISTS DYCORE_RESTART_FIELDS)
  add_test(NAME dycore_MW_restart_${f} COMMAND ${PY} ${T}/compare_arrays.py ${RST_MW}
    ${W}/dycore_long_MW/state.0000-01-01_00.30.06.nc ${f})
  set_tests_properties(dycore_MW_restart_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_MW LABELS long)
endforeach()
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME dycore_MW_output30_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF_MW}/forecast/output.nc
    ${W}/dycore_long_MW/state.0000-01-01_00.30.00.nc ${f} --record 1)
  set_tests_properties(dycore_MW_output30_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_MW LABELS long)
  add_test(NAME dycore_MW_output60_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF_MW}/forecast/output.nc
    ${W}/dycore_long_MW/state.0000-01-01_01.00.00.nc ${f} --record 2)
  set_tests_properties(dycore_MW_output60_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_MW LABELS long)
endforeach()
# The JW baroclinic wave (x1.40962 sphere, 26 levels, dt = 450 s): ten steps against the every-step stream of
# mpas842-dbl-jw-001, one test per step and field at tolerance 0, and the directory through tools/mpas_compare.py.
# JW takes 2d_smagorinsky with the 4th-order filters, no vertical mixing, fEdge != 0 with u_init = v_init = 0, the
# sphere path of mpas_reconstruct and qv (all zero) as its only scalar, not advected.
set(DYCORE_JW_STAMPS 00.00.00 00.07.30 00.15.00 00.22.30 00.30.00 00.37.30 00.45.00 00.52.30 01.00.00 01.07.30 01.15.00)
add_test(NAME dycore_run_JW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_JW' && mkdir -p '${W}/dycore_JW' && '${EXE}' run '${INIT_JW}' '${W}/dycore_JW' --namelist '${REF_JW}/steps/namelist.atmosphere' --steps 10")
set_tests_properties(dycore_run_JW PROPERTIES FIXTURES_SETUP dycore_JW TIMEOUT 900)
set(step 0)
foreach(stamp IN LISTS DYCORE_JW_STAMPS)
  foreach(f IN LISTS DYCORE_MW_FIELDS)
    add_test(NAME dycore_JW_step${step}_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF_JW}/steps/step.0000-01-01_${stamp}.nc ${W}/dycore_JW/step.0000-01-01_${stamp}.nc ${f})
    set_tests_properties(dycore_JW_step${step}_${f} PROPERTIES FIXTURES_REQUIRED dycore_JW)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME dycore_JW_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_JW}/steps
  ${W}/dycore_JW ${W}/dycore_JW_compare.json 110)
set_tests_properties(dycore_JW_mpas_compare PROPERTIES FIXTURES_REQUIRED dycore_JW)
# 193 steps (label "long", about 10 minutes): output.nc record 1 (24 h, after step 192) and
# restart.0000-01-02_00.07.30.nc (after step 193) of the JW forecast run
add_test(NAME dycore_run_long_JW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_JW' && mkdir -p '${W}/dycore_long_JW' && '${EXE}' run '${INIT_JW}' '${W}/dycore_long_JW' --namelist '${REF_JW}/steps/namelist.atmosphere' --steps 193 --every 0 --write-at 192,193 --write-fields ${DYCORE_LONG_LIST}")
set_tests_properties(dycore_run_long_JW PROPERTIES FIXTURES_SETUP dycore_long_JW LABELS long TIMEOUT 3600)
foreach(f IN LISTS DYCORE_RESTART_FIELDS)
  add_test(NAME dycore_JW_restart_${f} COMMAND ${PY} ${T}/compare_arrays.py ${RST_JW}
    ${W}/dycore_long_JW/state.0000-01-02_00.07.30.nc ${f})
  set_tests_properties(dycore_JW_restart_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_JW LABELS long)
endforeach()
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME dycore_JW_output24h_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF_JW}/forecast/output.nc
    ${W}/dycore_long_JW/state.0000-01-02_00.00.00.nc ${f} --record 1)
  set_tests_properties(dycore_JW_output24h_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_JW LABELS long)
endforeach()
# SC, 601 steps (label "long", about 45 minutes): the forecast run writes output.nc at 30 min (record 1, after step
# 600) and restart.0000-01-01_00.30.03.nc (after step 601); surface_pressure is microphysics_to_MPAS's (PI:950-964)
# output.nc from mpas842-dbl-sc-002 (the same run of the same recipe; its fields are identical to sc-001's at
# tolerance 0, and the workstation copy of sc-001 holds no output.nc)
set(OUT_SC ${CPPMPAS_REFS_DIR}/mpas842-dbl-sc-002/SC/forecast/output.nc)
# the recipes the tests mix are one: sc-001 = sc-002 (init, namelists), and in every reference the steps namelist the
# runs use differs from the forecast namelist of the compared files in config_run_duration only
add_test(NAME ref_recipes COMMAND ${PY} ${T}/check_ref_recipes.py ${CPPMPAS_REFS_DIR})
# RGR's forecast is RG's, its restart namelist is the forecast's restarted, and tests/namelists/RGR_restart is a copy
# of it (tests/check_restart_recipe.py); RGR24's is RG24's (label long, with the RG24 runs' references), its 12:10
# checkpoint too
add_test(NAME restart_recipe_RGR COMMAND ${PY} ${T}/check_restart_recipe.py ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg-004/RG
  ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgr-001/RGR ${CMAKE_SOURCE_DIR}/tests/namelists/RGR_restart/namelist.atmosphere)
add_test(NAME restart_recipe_RGR24 COMMAND ${PY} ${T}/check_restart_recipe.py
  ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg24-001/RG24 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgr24-001/RGR24
  ${CMAKE_SOURCE_DIR}/tests/namelists/RGR24_restart/namelist.atmosphere forecast/restart.2026-10-12_12.10.00.nc)
set_tests_properties(restart_recipe_RGR24 PROPERTIES LABELS long)
set(DYCORE_SC_RESTART_FIELDS xtime Time u w rho_zz theta_m pressure_p rho theta exner ru rw rtheta_p rho_p qv qc qr
  surface_pressure)
set(DYCORE_SC_OUTPUT_FIELDS xtime u w rho theta divergence vorticity ke uReconstructZonal uReconstructMeridional
  surface_pressure qv qc qr)
set(DYCORE_SC_LONG_FIELDS ${DYCORE_SC_RESTART_FIELDS} ${DYCORE_SC_OUTPUT_FIELDS})
list(REMOVE_DUPLICATES DYCORE_SC_LONG_FIELDS)
string(REPLACE ";" "," DYCORE_SC_LONG_LIST "${DYCORE_SC_LONG_FIELDS}")
add_test(NAME dycore_run_long_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_SC' && mkdir -p '${W}/dycore_long_SC' && '${EXE}' run '${INIT_SC}' '${W}/dycore_long_SC' --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 601 --every 0 --write-at 600,601 --write-fields ${DYCORE_SC_LONG_LIST}")
set_tests_properties(dycore_run_long_SC PROPERTIES FIXTURES_SETUP dycore_long_SC LABELS long TIMEOUT 7200)
foreach(f IN LISTS DYCORE_SC_RESTART_FIELDS)
  add_test(NAME dycore_SC_restart_${f} COMMAND ${PY} ${T}/compare_arrays.py ${RST_SC}
    ${W}/dycore_long_SC/state.0000-01-01_00.30.03.nc ${f})
  set_tests_properties(dycore_SC_restart_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_SC LABELS long)
endforeach()
foreach(f IN LISTS DYCORE_SC_OUTPUT_FIELDS)
  add_test(NAME dycore_SC_output30_${f} COMMAND ${PY} ${T}/compare_arrays.py ${OUT_SC}
    ${W}/dycore_long_SC/state.0000-01-01_00.30.00.nc ${f} --record 1)
  set_tests_properties(dycore_SC_output30_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_SC LABELS long)
endforeach()
# A restart run (config_do_restart = true; tests/namelists/MW_restart is the MW forecast namelist started at 00:30:06)
# from the reference's restart.0000-01-01_00.30.06.nc. At step 0 the state written is what the restart stream holds
# (no atm_init_coupled_diagnostics, mpas_atm_core.F:522); after 299 steps (01:00:00) every field of output.nc record 2
# the port holds is compared at tolerance 0 (label "long", about 3 minutes).
set(NML_RST_MW ${CMAKE_SOURCE_DIR}/tests/namelists/MW_restart/namelist.atmosphere)
set(DYCORE_RESTART0_FIELDS ${DYCORE_RESTART_FIELDS} rtheta_base exner_base pressure_base)
string(REPLACE ";" "," DYCORE_RESTART0_LIST "${DYCORE_RESTART0_FIELDS}")
add_test(NAME dycore_restart0_run_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_restart0_MW' && mkdir -p '${W}/dycore_restart0_MW' && '${EXE}' run '${RST_MW}' '${W}/dycore_restart0_MW' --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields ${DYCORE_RESTART0_LIST}")
set_tests_properties(dycore_restart0_run_MW PROPERTIES FIXTURES_SETUP dycore_restart0_MW)
foreach(f IN LISTS DYCORE_RESTART0_FIELDS)
  add_test(NAME dycore_restart0_MW_${f} COMMAND ${PY} ${T}/compare_arrays.py ${RST_MW}
    ${W}/dycore_restart0_MW/state.0000-01-01_00.30.06.nc ${f})
  set_tests_properties(dycore_restart0_MW_${f} PROPERTIES FIXTURES_REQUIRED dycore_restart0_MW)
endforeach()
string(REPLACE ";" "," DYCORE_OUTPUT_LIST "${DYCORE_OUTPUT_FIELDS}")
add_test(NAME dycore_restart_run_long_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_restart_long_MW' && mkdir -p '${W}/dycore_restart_long_MW' && '${EXE}' run '${RST_MW}' '${W}/dycore_restart_long_MW' --namelist '${NML_RST_MW}' --steps 299 --every 0 --write-at 299 --write-fields ${DYCORE_OUTPUT_LIST}")
set_tests_properties(dycore_restart_run_long_MW PROPERTIES FIXTURES_SETUP dycore_restart_long_MW LABELS long TIMEOUT 900)
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME dycore_restart_MW_output60_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF_MW}/forecast/output.nc
    ${W}/dycore_restart_long_MW/state.0000-01-01_01.00.00.nc ${f} --record 2)
  set_tests_properties(dycore_restart_MW_output60_${f} PROPERTIES FIXTURES_REQUIRED dycore_restart_long_MW LABELS long)
endforeach()
# the restart reader's refusals (missing restart-stream fields, a field of an active package) and the start time
add_test(NAME restart_refusals_MW COMMAND ${PY} ${T}/check_restart.py ${EXE} ${RST_MW} ${NML_RST_MW} ${INIT_MW}
  ${W}/restart_refusals)
set_tests_properties(restart_refusals_MW PROPERTIES FIXTURES_REQUIRED work_dir)
cppmpas_error_test(restart_time "does not contain the time 0000-01-01_00:30:06" run ${INIT_MW} ${W}/x_dir
  --namelist ${NML_RST_MW} --steps 1)
cppmpas_error_test(dycore_write_at "--write-at 12 is after the last step" run ${INIT_MW} ${W}/x_dir
  --namelist ${REF_MW}/steps/namelist.atmosphere --steps 10 --write-at 12 --write-fields u)
cppmpas_error_test(dycore_write_fields "variable 'relhum' has no CPPMPAS port" run ${INIT_MW} ${W}/x_dir
  --namelist ${REF_MW}/steps/namelist.atmosphere --steps 10 --write-at 1 --write-fields u,relhum)

# WSM6 and its MPAS driver / interface against MPAS's own code built with the reference compiler and flags
# (tests/wsm6_column/run_check.sh). Needs gfortran 14.2, the MPAS v8.4.2 source tree and MMM-physics a4baf7f
# (cppmpas-data `inputs` release, mmm-physics-a4baf7f.tar.gz, extracted); without them the test fails.
set(CPPMPAS_MPAS_SRC "" CACHE PATH "MPAS-Model v8.4.2 source tree")
# input forms of a valid MPAS run that are read as MPAS reads them or refused before the run (tests/test_inputs.cpp:
# inactive-package streams with diagnostic fields, OZONE_*.TBL and NoahmpTable.TBL records, inputs that differ between
# the ranks, character namelist values with trailing blanks, filename templates and stream attributes, lbc_in xtime,
# time intervals); the stock NoahmpTable.TBL, NoahmpReadTableMod.F90's INTEGER variables and the Registry's packages
# of the MPAS source when it is given
add_executable(test_inputs test_inputs.cpp)
target_link_libraries(test_inputs PRIVATE cppmpas)
target_compile_options(test_inputs PRIVATE -Wall -Wextra)
if(CPPMPAS_MPAS_SRC)
  add_test(NAME unit_inputs COMMAND test_inputs ${W} ${CPPMPAS_MPAS_SRC})
else()
  add_test(NAME unit_inputs COMMAND test_inputs ${W})
endif()
set_tests_properties(unit_inputs PROPERTIES FIXTURES_REQUIRED work_dir)
set(CPPMPAS_MMM_PHYSICS "" CACHE PATH "extracted MMM-physics a4baf7f (mmm-physics-a4baf7f.tar.gz)")
add_executable(test_wsm6_column wsm6_column/test_wsm6_column.cpp)
target_link_libraries(test_wsm6_column PRIVATE cppmpas)
add_test(NAME wsm6_column COMMAND ${T}/wsm6_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/wsm6_column $<TARGET_FILE:test_wsm6_column>)
set_tests_properties(wsm6_column PROPERTIES FIXTURES_REQUIRED work_dir)

# Thompson microphysics (thompson_init with MPAS's .DBL tables, the scheme, its MPAS driver / interface and
# init_thompson_clouddroplets_forMPAS) against MPAS's own code built with the reference compiler and flags
# (tests/thompson_column/run_check.sh). Needs gfortran 14.2, the MPAS v8.4.2 source tree, MMM-physics a4baf7f and the
# Thompson tables of the convection_permitting reference (mpas842-dbl-rgcp-001 RGCP/tables); without them it fails.
# The four MP_THOMPSON_*_DATA.DBL tables are the reference run's own: the tables/ of release mpas842-dbl-rgcp-001
# (also its separate assets), under CPPMPAS_REFS_DIR; run_check.sh checks them against tests/thompson_column/tables.sha256
# (the release's mpas842-dbl-rgcp-001.tables.sha256).
set(CPPMPAS_THOMPSON_TABLES ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp-001/RGCP/tables)
add_executable(test_thompson_column thompson_column/test_thompson_column.cpp)
target_link_libraries(test_thompson_column PRIVATE cppmpas)
add_test(NAME thompson_column COMMAND ${T}/thompson_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${CPPMPAS_THOMPSON_TABLES} ${W}/thompson_column $<TARGET_FILE:test_thompson_column>)
set_tests_properties(thompson_column PROPERTIES FIXTURES_REQUIRED work_dir)

# The revised MM5 surface layer, YSU and their MPAS drivers, MPAS_to_physics and physics_get_tend against MPAS's own
# code built with the reference compiler and flags (tests/pbl_column/run_check.sh); same requirements as wsm6_column.
add_executable(test_pbl_column pbl_column/test_pbl_column.cpp)
target_link_libraries(test_pbl_column PRIVATE cppmpas)
add_test(NAME pbl_column COMMAND ${T}/pbl_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/pbl_column $<TARGET_FILE:test_pbl_column>)
set_tests_properties(pbl_column PROPERTIES FIXTURES_REQUIRED work_dir)

# The cloudiness, RRTMG LW / SW radiation drivers, the RRTMG table initialisation and the ozone climatology against
# MPAS's own code built with the reference compiler and flags (tests/radiation_column/run_check.sh). Needs gfortran
# 14.2, the MPAS v8.4.2 source tree and the reference build's tables directory (RRTMG_*_DATA.DBL, OZONE_*.TBL of the
# cppmpas-data mpas-build asset) and CPPMPAS_CPPWRF_RRTMG (CPPWRF's data/rrtmg: the tables MPAS's initialisation
# computes must be those, byte for byte). Without either the test fails.
set(CPPMPAS_MPAS_TABLES "" CACHE PATH "the MPAS reference build's tables directory (RRTMG_*_DATA.DBL, OZONE_*.TBL)")
set(CPPMPAS_CPPWRF_RRTMG "" CACHE PATH "CPPWRF's data/rrtmg (rrtmg_lw_tables.bin, rrtmg_sw_tables.bin)")
add_executable(test_radiation_column radiation_column/test_radiation_column.cpp)
target_link_libraries(test_radiation_column PRIVATE cppmpas)
add_test(NAME radiation_column COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_CPPWRF_RRTMG=${CPPMPAS_CPPWRF_RRTMG}
  ${T}/radiation_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MPAS_TABLES} ${W}/radiation_column
  $<TARGET_FILE:test_radiation_column>)
set_tests_properties(radiation_column PROPERTIES FIXTURES_REQUIRED work_dir)
# The CAM radiation (cam_lw, cam_sw: camradinit, the cloudiness, the SW and LW drivers with camrad and its stored
# absorptivities between doabsems steps) against MPAS's own code built with the reference compiler and flags
# (tests/cam_column/run_check.sh, on tests/radiation_column/build_ref.sh's objects). Needs gfortran 14.2, the MPAS v8.4.2
# source tree and the reference build's tables directory (CAM_ABS_DATA.DBL, CAM_AEROPT_DATA.DBL, OZONE_*.TBL).
add_executable(test_cam_column cam_column/test_cam_column.cpp)
target_link_libraries(test_cam_column PRIVATE cppmpas)
add_test(NAME cam_column COMMAND ${T}/cam_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MPAS_TABLES} ${W}/cam_column
  $<TARGET_FILE:test_cam_column>)
set_tests_properties(cam_column PROPERTIES FIXTURES_REQUIRED work_dir)
# The Noah land surface (driver_lsm, driver_seaice, init_lsm and the tables, atmphys_sfc_diagnostics) against MPAS's
# own code built with the reference compiler and flags (tests/noah_column/run_check.sh). Needs gfortran 14.2, the
# MPAS v8.4.2 source tree and the reference build's tables (VEGPARM.TBL, SOILPARM.TBL, GENPARM.TBL: the mpas-build
# asset's tables/); without them the test fails.
set(CPPMPAS_NOAH_TABLES "" CACHE PATH "directory with the reference build's VEGPARM.TBL, SOILPARM.TBL, GENPARM.TBL")
add_executable(test_noah_column noah_column/test_noah_column.cpp)
target_link_libraries(test_noah_column PRIVATE cppmpas)
add_test(NAME noah_column COMMAND ${T}/noah_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_NOAH_TABLES}
  ${W}/noah_column $<TARGET_FILE:test_noah_column>)
set_tests_properties(noah_column PROPERTIES FIXTURES_REQUIRED work_dir)
# GWDO (bl_ysu_gwdo), New Tiedtke (cu_ntiedtke) and their MPAS drivers, with MPAS_to_physics and physics_get_tend,
# against MPAS's own code built with the reference compiler and flags (tests/cu_gwdo_column/run_check.sh); same
# requirements as wsm6_column.
add_executable(test_cu_gwdo_column cu_gwdo_column/test_cu_gwdo_column.cpp)
target_link_libraries(test_cu_gwdo_column PRIVATE cppmpas)
add_test(NAME cu_gwdo_column COMMAND ${T}/cu_gwdo_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/cu_gwdo_column $<TARGET_FILE:test_cu_gwdo_column>)
set_tests_properties(cu_gwdo_column PROPERTIES FIXTURES_REQUIRED work_dir)
# Grell-Freitas (cu_grell_freitas) and its MPAS driver, with MPAS_to_physics and physics_get_tend, against MPAS's own
# code built with the reference compiler and flags (tests/gf_column/run_check.sh); same requirements as wsm6_column.
add_executable(test_gf_column gf_column/test_gf_column.cpp)
target_link_libraries(test_gf_column PRIVATE cppmpas)
add_test(NAME gf_column COMMAND ${T}/gf_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/gf_column $<TARGET_FILE:test_gf_column>)
set_tests_properties(gf_column PROPERTIES FIXTURES_REQUIRED work_dir)
# Kain-Fritsch (cu_kain_fritsch with mesoscale_reference) against MPAS's own init_convection, driver_convection and
# physics_get_tend built with the reference compiler and flags (tests/kf_column/run_check.sh); as gf_column.
add_executable(test_kf_column kf_column/test_kf_column.cpp)
target_link_libraries(test_kf_column PRIVATE cppmpas)
add_test(NAME kf_column COMMAND ${T}/kf_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/kf_column $<TARGET_FILE:test_kf_column>)
set_tests_properties(kf_column PROPERTIES FIXTURES_REQUIRED work_dir)
# The original Tiedtke (cu_tiedtke with mesoscale_reference) against MPAS's own driver_convection and physics_get_tend
# built with the reference compiler and flags (tests/tiedtke_column/run_check.sh); as kf_column.
add_executable(test_tiedtke_column tiedtke_column/test_tiedtke_column.cpp)
target_link_libraries(test_tiedtke_column PRIVATE cppmpas)
add_test(NAME tiedtke_column COMMAND ${T}/tiedtke_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/tiedtke_column $<TARGET_FILE:test_tiedtke_column>)
set_tests_properties(tiedtke_column PROPERTIES FIXTURES_REQUIRED work_dir)
# The MYNN surface layer (sf_mynn: init_sfclayer, driver_sfclayer with sfclay_mynn, sf_mynn_pre_run and sf_mynn_run)
# with MPAS_to_physics against MPAS's own code built with the reference compiler and flags
# (tests/sfmynn_column/run_check.sh); same requirements as wsm6_column (an empty path fails the test).
add_executable(test_sfmynn_column sfmynn_column/test_sfmynn_column.cpp)
target_link_libraries(test_sfmynn_column PRIVATE cppmpas)
add_test(NAME sfmynn_column COMMAND ${T}/sfmynn_column/run_check.sh "${CPPMPAS_MPAS_SRC}" "${CPPMPAS_MMM_PHYSICS}"
  ${W}/sfmynn_column $<TARGET_FILE:test_sfmynn_column>)
set_tests_properties(sfmynn_column PROPERTIES FIXTURES_REQUIRED work_dir)

# ---------------------------------------------------------------------------------------------------------------
# The real-data case RG (mpas842-dbl-rg-004: the x1.10242 mesh, 55 levels, dt = 600 s, the mesoscale_reference physics
# suite with RRTMG every 30 min, split dynamics-transport with three dynamics substeps, WSM6 scalars). One run of 12
# steps writes the reference's every-step stream (steps 0-10 at tolerance 0, one test per step and field, and the
# directory through tools/mpas_compare.py) and, after steps 6, 7 and 12, the fields of the forecast run's history
# (1 h, 2 h) and restart (01:10) streams. The steps run and the forecast run of the reference hold the same state (the
# forecast run's output alarms only add diagnostics); relhum is left out: MPAS recomputes it in the WSM6 driver when
# the diagnostics alarm rings (compute_relhum, l_diags), which a steps-configuration run never does (the forecast
# configuration is the --streams test below). Needs CPPMPAS_MPAS_TABLES (the reference build's tables) and
# CPPMPAS_CPPWRF_RRTMG (the RRTMG table images).
set(REF_RG ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg-004/RG)
set(DYCORE_RG_FIELDS xtime Time u w rho_zz theta_m rho theta pressure_p qv qc qr qi qs qg)
set(DYCORE_RG_RESTART_FIELDS ru_p rw_p rt_diabatic_tend rthdynten isltyp ivgtyp mminlu isice_lu iswater_lu landmask shdmin shdmax snoalb albedo12m greenfrac var2d con oa1 oa2 oa3 oa4 ol1 ol2 ol3 ol4 qv qc qr qi qs qg u_init v_init t_init xtime Time u w rho_zz theta_m pressure_p rho theta exner exner_base rtheta_base pressure_base rho_base theta_base ru rw rtheta_p rho_p surface_pressure rainprod evapprod re_cloud re_ice re_snow tend_sfc_pressure nsteps_accum ndays_accum tlag tday_accum tyear_mean tyear_accum i_rainnc rainncv rainnc snowncv snownc graupelncv graupelnc sr i_rainc cuprec rainc raincv qcg wstar delta ch kpbl hpbl hfx mavail mol qfx qsfc ust ustm zol znt br cd cda chs chs2 cqs2 ck cka cpm flhc flqc gz1oz0 lh psim psih qgh regime rmol wspd fh fm u10 v10 q2 t2m th2m dusfcg dvsfcg dtaux3d dtauy3d rubldiff rvbldiff i_acswdnb i_acswdnbc i_acswdnt i_acswdntc i_acswupb i_acswupbc i_acswupt i_acswuptc acswdnb acswdnbc acswdnt acswdntc acswupb acswupbc acswupt acswuptc gsw i_aclwdnb i_aclwdnbc i_aclwdnt i_aclwdntc i_aclwupb i_aclwupbc i_aclwupt i_aclwuptc aclwdnb aclwdnbc aclwdnt aclwdntc aclwupb aclwupbc aclwupt aclwuptc glw o3clim o3vmr acsnom acsnow canwat chklowq grdflx lai noahres potevp sfc_albedo sfc_emiss sfc_emibck sfcrunoff smstav smstot snopcx snotime sstsk sstsk_dtc sstsk_dtw thc udrunoff xicem z0 zs rthmpten rqvmpten rqcmpten rqrmpten rqimpten rqsmpten rqgmpten rthcuten rqvcuten rqccuten rqicuten rqvdynten rucuten rvcuten rublten rvblten rthblten rqvblten rqcblten rqiblten rthratensw rthratenlw sfc_albbck skintemp snow snowc snowh sst tmn vegfra seaice xice xland dzs smcrel sh2o smois tslb t_oml t_oml_initial t_oml_200m_initial h_oml h_oml_initial hu_oml hv_oml)
set(DYCORE_RG_HISTORY_FIELDS qv qc qr qi qs qg xtime Time u w pressure surface_pressure rho theta divergence vorticity ke uReconstructZonal uReconstructMeridional i_rainnc rainnc precipw cuprec i_rainc rainc kpbl hpbl hfx qfx cd cda ck cka lh u10 v10 q2 t2m th2m gsw glw acsnow pin ozmixm mminlu isice_lu iswater_lu xland skintemp snow snowh sst vegfra xice sh2o smois tslb)
set(DYCORE_RG_LONG_FIELDS ${DYCORE_RG_RESTART_FIELDS} ${DYCORE_RG_HISTORY_FIELDS})
list(REMOVE_DUPLICATES DYCORE_RG_LONG_FIELDS)
string(REPLACE ";" "," DYCORE_RG_LONG_LIST "${DYCORE_RG_LONG_FIELDS}")
add_test(NAME dycore_run_RG COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RG' && mkdir -p '${W}/dycore_RG' && '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/dycore_RG' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 12 --write-at 6,7,12 --write-fields ${DYCORE_RG_LONG_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RG PROPERTIES FIXTURES_SETUP dycore_RG TIMEOUT 1800)
set(DYCORE_RG_STAMPS 00.00.00 00.10.00 00.20.00 00.30.00 00.40.00 00.50.00 01.00.00 01.10.00 01.20.00 01.30.00 01.40.00)
set(step 0)
foreach(stamp IN LISTS DYCORE_RG_STAMPS)
  foreach(f IN LISTS DYCORE_RG_FIELDS)
    add_test(NAME dycore_RG_step${step}_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF_RG}/steps/step.2026-10-12_${stamp}.nc ${W}/dycore_RG/step.2026-10-12_${stamp}.nc ${f})
    set_tests_properties(dycore_RG_step${step}_${f} PROPERTIES FIXTURES_REQUIRED dycore_RG)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
# the reference's 11 step files only (the run also writes steps 11, 12 and the state files)
string(REPLACE ";" " " DYCORE_RG_STAMP_WORDS "${DYCORE_RG_STAMPS}")
add_test(NAME dycore_RG_mpas_compare COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; rm -rf '${W}/dycore_RG_steps' && mkdir -p '${W}/dycore_RG_steps' && for s in ${DYCORE_RG_STAMP_WORDS}; do ln -s '${W}/dycore_RG/step.2026-10-12_'$s.nc '${W}/dycore_RG_steps/'; done && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RG}/steps' '${W}/dycore_RG_steps' '${W}/dycore_RG_compare.json' 165")
set_tests_properties(dycore_RG_mpas_compare PROPERTIES FIXTURES_REQUIRED dycore_RG)
foreach(f IN LISTS DYCORE_RG_RESTART_FIELDS)
  add_test(NAME dycore_RG_restart_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/restart.2026-10-12_01.10.00.nc ${W}/dycore_RG/state.2026-10-12_01.10.00.nc ${f})
  set_tests_properties(dycore_RG_restart_${f} PROPERTIES FIXTURES_REQUIRED dycore_RG)
endforeach()
foreach(f IN LISTS DYCORE_RG_HISTORY_FIELDS)
  add_test(NAME dycore_RG_history1h_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/history.2026-10-12_01.00.00.nc ${W}/dycore_RG/state.2026-10-12_01.00.00.nc ${f})
  set_tests_properties(dycore_RG_history1h_${f} PROPERTIES FIXTURES_REQUIRED dycore_RG)
  add_test(NAME dycore_RG_history2h_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/history.2026-10-12_02.00.00.nc ${W}/dycore_RG/state.2026-10-12_02.00.00.nc ${f})
  set_tests_properties(dycore_RG_history2h_${f} PROPERTIES FIXTURES_REQUIRED dycore_RG)
endforeach()

# RG as the reference's forecast run writes it (cppmpas run --streams with the forecast's namelist.atmosphere and
# streams.atmosphere: history every 1 h, diagnostics every 3 h, restart at 01:10; mpas_atm_core.F:625-919): every
# file of mpas842-dbl-rg-004's forecast directory (diag 00:00, history 00:00 / 01:00 / 02:00, restart 01:10), every
# variable, its attributes and the global attributes (the namelist options included), the restart_timestamp file;
# one test per file and one for the whole directory (about 50 s).
set(RG_STREAM_FILES diag.2026-10-12_00.00.00 history.2026-10-12_00.00.00 history.2026-10-12_01.00.00
  history.2026-10-12_02.00.00 restart.2026-10-12_01.10.00)
add_test(NAME dycore_run_RG_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RG_streams' && mkdir -p '${W}/dycore_RG_streams' && '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/dycore_RG_streams' --namelist '${REF_RG}/forecast/namelist.atmosphere' --streams '${REF_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RG_streams PROPERTIES FIXTURES_SETUP dycore_RG_streams TIMEOUT 1800)
# the output files of a --streams run (tools/cppmpas.cpp): a template that names one file for two writes (MPAS appends
# a record to the file it has open, mpas_stream_manager.F:3268, 3346) is refused before anything is written (RG's
# forecast streams with the history template 'history.nc': writes at 00:00 and 01:00; the output directory must still
# exist and hold no entry at all, dot files included); a file that exists before its
# first write is left as it was (clobber_mode never_modify, the default: MPAS logs the error and goes on,
# mpas_atm_core.F:704-706): RG's forecast for one step, history.2026-10-12_00.00.00.nc there before the run
add_test(NAME err_streams_one_name COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/err_streams_one_name' && mkdir -p '${W}/err_streams_one_name/out' && cp '${REF_RG}/forecast/'stream_list.* '${W}/err_streams_one_name/' && sed 's/history[.][$]Y-[$]M-[$]D_[$]h[.][$]m[.][$]s[.]nc/history.nc/' '${REF_RG}/forecast/streams.atmosphere' > '${W}/err_streams_one_name/streams.atmosphere' && grep -q '\"history.nc\"' '${W}/err_streams_one_name/streams.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"stream 'output' writes history.nc at 2026-10-12_01:00:00, a file it wrote before in this run\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/err_streams_one_name/out' --namelist '${REF_RG}/forecast/namelist.atmosphere' --streams '${W}/err_streams_one_name/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && test -d '${W}/err_streams_one_name/out' && entries=$(ls -A '${W}/err_streams_one_name/out') && test -z \"$entries\"")
add_test(NAME streams_clobber_never COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/streams_clobber_never'; rm -rf \"$d\" && mkdir -p \"$d/out\" && cp '${REF_RG}/forecast/'stream_list.* '${REF_RG}/forecast/streams.atmosphere' \"$d/\" && sed \"s/config_run_duration = .*/config_run_duration = '0_00:10:00'/\" '${REF_RG}/forecast/namelist.atmosphere' > \"$d/namelist.atmosphere\" && grep -q \"'0_00:10:00'\" \"$d/namelist.atmosphere\" && echo keep > \"$d/out/history.2026-10-12_00.00.00.nc\" && '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/namelist.atmosphere\" --streams \"$d/streams.atmosphere\" --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' > \"$d/run.log\" 2>&1 && grep -q \"Writing to stream 'output' would clobber file 'history.2026-10-12_00.00.00.nc'\" \"$d/run.log\" && grep -qx keep \"$d/out/history.2026-10-12_00.00.00.nc\" && test -s \"$d/out/diag.2026-10-12_00.00.00.nc\"")
set_tests_properties(err_streams_one_name streams_clobber_never PROPERTIES FIXTURES_REQUIRED work_dir TIMEOUT 600)
# check_dycore_supported runs before atm_core_init (tools/cppmpas.cpp): MW's forecast namelist with JW's config_zd (no
# reference's dycore set) and config_start_time = 'file' without a restart_timestamp file, which atm_core_init would
# refuse first (atm_start_time_stamp)
add_test(NAME err_dycore_before_init COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/err_dycore_before_init' && mkdir -p '${W}/err_dycore_before_init' && sed -e 's/config_zd = 10500.0/config_zd = 22000.0/' -e \"s/config_start_time = '0000-01-01_00:00:00'/config_start_time = 'file'/\" '${REF_MW}/forecast/namelist.atmosphere' > '${W}/err_dycore_before_init/namelist.atmosphere' && grep -q \"config_start_time = 'file'\" '${W}/err_dycore_before_init/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"this combination of the dycore options\" '${EXE}' run '${INIT_MW}' '${W}/err_dycore_before_init' --namelist '${W}/err_dycore_before_init/namelist.atmosphere' --scalars qv --steps 1 --every 0")
set_tests_properties(err_dycore_before_init PROPERTIES FIXTURES_REQUIRED work_dir)
foreach(file IN LISTS RG_STREAM_FILES)
  add_test(NAME dycore_RG_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RG}/forecast/${file}.nc ${W}/dycore_RG_streams/${file}.nc)
  set_tests_properties(dycore_RG_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_RG_streams)
endforeach()
add_test(NAME dycore_RG_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RG}/forecast ${W}/dycore_RG_streams ${W}/dycore_RG_streams.json 5 702)
set_tests_properties(dycore_RG_streams_all PROPERTIES FIXTURES_REQUIRED dycore_RG_streams)

# RGR: a restart run with the mesoscale_reference physics (config_do_restart = true), as mpas842-dbl-rgr-001's
# restart/ run writes it: RG's forecast (the same as rg-004's) restarted from its 01:10 checkpoint, to 02:50, with
# history and diagnostics every 50 min (their alarms, like the radiation and physics-diagnostics alarms, start at the
# restart time: 02:00 and 02:50) and a checkpoint at 02:10. The run reads the restart stream's physics fields
# (io/mpas_reader.hpp read_restart_pools) and takes physics_init's restart branches (physics/mpas_atmphys_driver.cpp).
# Every file of the reference's restart/ directory, every variable and attribute, and restart_timestamp (about 150 s).
set(REF_RGR ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgr-001/RGR)
set(RGR_STREAM_FILES diag.2026-10-12_02.00.00 diag.2026-10-12_02.50.00 history.2026-10-12_02.00.00
  history.2026-10-12_02.50.00 restart.2026-10-12_02.10.00)
add_test(NAME dycore_run_RGR_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGR' && mkdir -p '${W}/dycore_RGR' && '${EXE}' run '${REF_RGR}/forecast/restart.2026-10-12_01.10.00.nc' '${W}/dycore_RGR' --namelist '${REF_RGR}/restart/namelist.atmosphere' --streams '${REF_RGR}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGR_restart PROPERTIES FIXTURES_SETUP dycore_RGR TIMEOUT 1800)
foreach(file IN LISTS RGR_STREAM_FILES)
  add_test(NAME dycore_RGR_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGR}/restart/${file}.nc ${W}/dycore_RGR/${file}.nc)
  set_tests_properties(dycore_RGR_restart_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGR)
endforeach()
add_test(NAME dycore_RGR_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGR}/restart ${W}/dycore_RGR ${W}/dycore_RGR.json 5 712)
set_tests_properties(dycore_RGR_restart_all PROPERTIES FIXTURES_REQUIRED dycore_RGR)
# qv_init through a restart (tests/check_qv_init.py): the RGR checkpoint with a qv_init profile that is not 0 (RGR's is
# 0); the next restart file must hold that profile, and every other variable must be the reference's
add_test(NAME dycore_run_RGR_qvinit COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGR_qvinit' && mkdir -p '${W}/dycore_RGR_qvinit/in' && ${Python3_EXECUTABLE} -I '${T}/check_qv_init.py' make '${REF_RGR}/forecast/restart.2026-10-12_01.10.00.nc' '${W}/dycore_RGR_qvinit/in/restart.2026-10-12_01.10.00.nc' && '${EXE}' run '${W}/dycore_RGR_qvinit/in/restart.2026-10-12_01.10.00.nc' '${W}/dycore_RGR_qvinit' --namelist '${REF_RGR}/restart/namelist.atmosphere' --streams '${REF_RGR}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGR_qvinit PROPERTIES FIXTURES_SETUP dycore_RGR_qvinit TIMEOUT 1800)
add_test(NAME dycore_RGR_qvinit COMMAND ${PY} ${T}/check_qv_init.py check
  ${W}/dycore_RGR_qvinit/in/restart.2026-10-12_01.10.00.nc ${REF_RGR}/restart/restart.2026-10-12_02.10.00.nc
  ${W}/dycore_RGR_qvinit/restart.2026-10-12_02.10.00.nc)
set_tests_properties(dycore_RGR_qvinit PROPERTIES FIXTURES_REQUIRED dycore_RGR_qvinit)
# RGR24 (label long): the long restart, as mpas842-dbl-rgr24-001's restart/ run writes it: RG24's forecast (the same
# as rg24-001's, restart_recipe_RGR24) restarted from its 12:10 checkpoint to 24:00 (71 steps), with history and
# diagnostics every 3 h from the restart (15:10, 18:10, 21:10) and its checkpoint at the end (24:00); every file of
# the reference's restart/ directory, every variable and attribute, and restart_timestamp
set(REF_RGR24 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgr24-001/RGR24)
set(RGR24_STREAM_FILES diag.2026-10-12_15.10.00 diag.2026-10-12_18.10.00 diag.2026-10-12_21.10.00
  history.2026-10-12_15.10.00 history.2026-10-12_18.10.00 history.2026-10-12_21.10.00 restart.2026-10-13_00.00.00)
set(RGR24_VARIABLES 920)  # the variables of the 7 files of rgr24-001 restart/
add_test(NAME dycore_run_long_RGR24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGR24' && mkdir -p '${W}/dycore_long_RGR24' && '${EXE}' run '${REF_RGR24}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/dycore_long_RGR24' --namelist '${REF_RGR24}/restart/namelist.atmosphere' --streams '${REF_RGR24}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_long_RGR24 PROPERTIES FIXTURES_SETUP dycore_long_RGR24 TIMEOUT 3600 LABELS long)
foreach(file IN LISTS RGR24_STREAM_FILES)
  add_test(NAME dycore_RGR24_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGR24}/restart/${file}.nc ${W}/dycore_long_RGR24/${file}.nc)
  set_tests_properties(dycore_RGR24_restart_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGR24 LABELS long)
endforeach()
add_test(NAME dycore_RGR24_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGR24}/restart ${W}/dycore_long_RGR24 ${W}/dycore_long_RGR24.json 7 ${RGR24_VARIABLES})
set_tests_properties(dycore_RGR24_restart_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGR24 LABELS long)

# RG with its nine physics schemes named explicitly (mesoscale_reference plus mp_wsm6, cu_ntiedtke, ...: the names the
# suite resolves 'suite' to; tests/check_namelist_free.py explicit): MPAS runs it as RG, so every file, variable and
# attribute of rg-004's forecast must come out the same (the global attributes hold the resolved names either way)
add_test(NAME dycore_run_RG_explicit COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RG_explicit' && mkdir -p '${W}/dycore_RG_explicit' && ${Python3_EXECUTABLE} -I '${T}/check_namelist_free.py' explicit '${REF_RG}/forecast/namelist.atmosphere' '${W}/dycore_RG_explicit/namelist.atmosphere' && '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/dycore_RG_explicit' --namelist '${W}/dycore_RG_explicit/namelist.atmosphere' --streams '${REF_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && rm '${W}/dycore_RG_explicit/namelist.atmosphere'")
set_tests_properties(dycore_run_RG_explicit PROPERTIES FIXTURES_SETUP dycore_RG_explicit TIMEOUT 1800)
add_test(NAME dycore_RG_explicit_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RG}/forecast ${W}/dycore_RG_explicit ${W}/dycore_RG_explicit.json 5 702)
set_tests_properties(dycore_RG_explicit_all PROPERTIES FIXTURES_REQUIRED dycore_RG_explicit)

# RGDEF (label long): MPAS's own default configuration, as mpas842-dbl-rgdef-001's forecast/ run writes it: the
# namelist.atmosphere and streams namelist_gen / streams_gen generate (the x1.40962 mesh, config_dt = 720 s,
# config_len_disp left at 0.0 and so the init file's nominalMinDc, history every 6 h, diagnostics every 3 h, the daily
# restart), changed only in the start time (the GFS analysis) and a 24 h run; every file of the reference's forecast
# directory (history 00-24 h, diagnostics 00-24 h, the 24:00 checkpoint), every variable and attribute, and
# restart_timestamp. namelist_RGDEF_recipe: tests/namelists/RGDEF (namelist_free's input) is that run's namelist.
set(REF_RGDEF ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgdef-001/RGDEF)
add_test(NAME namelist_RGDEF_recipe COMMAND ${CMAKE_COMMAND} -E compare_files
  ${REF_RGDEF}/forecast/namelist.atmosphere ${CMAKE_SOURCE_DIR}/tests/namelists/RGDEF/namelist.atmosphere)
set_tests_properties(namelist_RGDEF_recipe PROPERTIES LABELS long)
add_test(NAME dycore_run_long_RGDEF COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGDEF' && mkdir -p '${W}/dycore_long_RGDEF' && '${EXE}' run '${REF_RGDEF}/init/x1.40962.init.nc' '${W}/dycore_long_RGDEF' --namelist '${REF_RGDEF}/forecast/namelist.atmosphere' --streams '${REF_RGDEF}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_long_RGDEF PROPERTIES FIXTURES_SETUP dycore_long_RGDEF TIMEOUT 14400 LABELS long)
add_test(NAME dycore_RGDEF_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGDEF}/forecast ${W}/dycore_long_RGDEF ${W}/dycore_long_RGDEF.json 15 1772)
set_tests_properties(dycore_RGDEF_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGDEF LABELS long)
# RGDT: the default configuration with config_dt = 480 s and a 09 UTC start (mpas842-dbl-rgdt-001, 6 h): neither the
# 3 h diagnostics nor the 30 min radiation interval is a whole number of steps, so those alarms ring at the first step
# past each time (diagnostics at 12:04, mpas_timekeeping.F mpas_in_ringing_envelope / mpas_reset_clock_alarm); history
# at 09:00 and 15:00, the checkpoint one step after the midpoint (12:04). Every file of its forecast directory.
set(REF_RGDT ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgdt-001/RGDT)
add_test(NAME dycore_run_RGDT COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGDT' && mkdir -p '${W}/dycore_RGDT' && '${EXE}' run '${REF_RGDT}/init/x1.40962.init.nc' '${W}/dycore_RGDT' --namelist '${REF_RGDT}/forecast/namelist.atmosphere' --streams '${REF_RGDT}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGDT PROPERTIES FIXTURES_SETUP dycore_RGDT TIMEOUT 7200)
add_test(NAME dycore_RGDT_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGDT}/forecast ${W}/dycore_RGDT ${W}/dycore_RGDT.json 6 821)
set_tests_properties(dycore_RGDT_all PROPERTIES FIXTURES_REQUIRED dycore_RGDT)
# RGXT: RG with config_dt = 588 s and a 24:10:24 forecast (mpas842-dbl-rgxt-001, cppmpas-data ci/rgxt): the first
# radiation step after one day (86436 s; the 30 min alarm rings at the first step past each time) is at a time whose
# minutes are not exact, where the physics' xtime_s is the seconds since the start modulo one day
# (mpas_atm_core.F:1027-1029, ESMF_TimeIntervalMod.F90:501-504) and the shortwave hour angle's xtime rounds as MPAS's.
# Steps 0-10 (165 variables) and the forecast's 12 files (history at the start and at 24:10:24, diagnostics every 3 h,
# the checkpoint at 12:15:00; 1475 variables)
set(REF_RGXT ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgxt-001/RGXT)
set(RGXT_OPTS "--scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
add_test(NAME dycore_run_RGXT COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGXT' && mkdir -p '${W}/dycore_RGXT' && '${EXE}' run '${REF_RGXT}/init/x1.10242.init.nc' '${W}/dycore_RGXT' --namelist '${REF_RGXT}/steps/namelist.atmosphere' --steps 10 ${RGXT_OPTS}")
set_tests_properties(dycore_run_RGXT PROPERTIES FIXTURES_SETUP dycore_RGXT TIMEOUT 1800)
add_test(NAME dycore_RGXT_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGXT}/steps
  ${W}/dycore_RGXT ${W}/dycore_RGXT_compare.json 165)
set_tests_properties(dycore_RGXT_steps PROPERTIES FIXTURES_REQUIRED dycore_RGXT)
add_test(NAME dycore_run_long_RGXT COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGXT' && mkdir -p '${W}/dycore_long_RGXT' && '${EXE}' run '${REF_RGXT}/init/x1.10242.init.nc' '${W}/dycore_long_RGXT' --namelist '${REF_RGXT}/forecast/namelist.atmosphere' --streams '${REF_RGXT}/forecast/streams.atmosphere' --every 0 ${RGXT_OPTS}")
set_tests_properties(dycore_run_long_RGXT PROPERTIES FIXTURES_SETUP dycore_long_RGXT TIMEOUT 10800 LABELS long)
add_test(NAME dycore_RGXT_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGXT}/forecast ${W}/dycore_long_RGXT ${W}/dycore_long_RGXT.json 12 1475)
set_tests_properties(dycore_RGXT_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGXT LABELS long)

# RG's radiation calls replayed (tests/radiation_replay): cppmpas run of RG's steps configuration for 4 steps with
# CPPMPAS_RADIATION_DUMP set writes the radiation calls of steps 1 and 4 (00:00 and 00:30: the inputs and the outputs
# the run computed); test_radiation_replay runs each call again from its inputs and compares every radiation output
# (o3clim, cldfrac, o3vmr, rre_*, the LW and SW fluxes, coszr, rthratenlw / rthratensw) with the run's at tolerance 0.
# This compares CPPMPAS with CPPMPAS, not with MPAS: the replay proves the step is reproducible from its dumped inputs
# (and gpu_radiation_RG_* that the device reproduces the CPU). The MPAS proof of the radiation comes from the RG tests
# (dycore_RG_*, dycore_RG_streams_*: the run is bit-identical to rg-004) and from radiation_column.
add_executable(test_radiation_replay radiation_replay/test_radiation_replay.cpp)
target_link_libraries(test_radiation_replay PRIVATE cppmpas)
target_compile_options(test_radiation_replay PRIVATE -Wall -Wextra)
set(RADIATION_DUMP_RG ${W}/radiation_dump_RG)
add_test(NAME radiation_dump_RG COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${RADIATION_DUMP_RG}' && mkdir -p '${RADIATION_DUMP_RG}/run' && CPPMPAS_RADIATION_DUMP='${RADIATION_DUMP_RG}' '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${RADIATION_DUMP_RG}/run' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 4 --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && ls -l '${RADIATION_DUMP_RG}' && test -s '${RADIATION_DUMP_RG}/radiation.0.bin' && test -s '${RADIATION_DUMP_RG}/radiation.1800.bin'")
set_tests_properties(radiation_dump_RG PROPERTIES FIXTURES_SETUP radiation_dump_RG TIMEOUT 1800)
set(RADIATION_RG_CALLS 0 1800)
foreach(t IN LISTS RADIATION_RG_CALLS)
  add_test(NAME radiation_replay_RG_${t} COMMAND test_radiation_replay ${RADIATION_DUMP_RG}/radiation.${t}.bin
    ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin)
  set_tests_properties(radiation_replay_RG_${t} PROPERTIES FIXTURES_REQUIRED radiation_dump_RG)
endforeach()

# RG24 (mpas842-dbl-rg24-001, the v0.1 target: the RG case for 24 h; label "long", about 15 minutes): the forecast
# run as the reference made it (cppmpas run --streams: 144 steps, history and diagnostics every 3 h from 00:00 to
# 2026-10-13_00, restart at 12:10), every file of the reference's forecast directory compared at tolerance 0 with
# tools/mpas_compare.py (all variables, variable and global attributes) and the restart_timestamp file.
set(REF_RG24 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rg24-001/RG24)
set(RG24_STREAM_STAMPS 2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00 2026-10-12_09.00.00
  2026-10-12_12.00.00 2026-10-12_15.00.00 2026-10-12_18.00.00 2026-10-12_21.00.00 2026-10-13_00.00.00)
set(RG24_STREAM_FILES restart.2026-10-12_12.10.00)
foreach(stamp IN LISTS RG24_STREAM_STAMPS)
  list(APPEND RG24_STREAM_FILES history.${stamp} diag.${stamp})
endforeach()
add_test(NAME dycore_run_long_RG24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RG24' && mkdir -p '${W}/dycore_long_RG24' && '${EXE}' run '${REF_RG24}/init/x1.10242.init.nc' '${W}/dycore_long_RG24' --namelist '${REF_RG24}/forecast/namelist.atmosphere' --streams '${REF_RG24}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_long_RG24 PROPERTIES FIXTURES_SETUP dycore_long_RG24 LABELS long TIMEOUT 7200)
foreach(file IN LISTS RG24_STREAM_FILES)
  add_test(NAME dycore_RG24_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RG24}/forecast/${file}.nc ${W}/dycore_long_RG24/${file}.nc)
  set_tests_properties(dycore_RG24_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RG24 LABELS long)
endforeach()
add_test(NAME dycore_RG24_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RG24}/forecast ${W}/dycore_long_RG24 ${W}/dycore_long_RG24.json 19 2168)
set_tests_properties(dycore_RG24_all PROPERTIES FIXTURES_REQUIRED dycore_long_RG24 LABELS long)
# RGOML (mpas842-dbl-rgoml-001, cppmpas-data ci/rgoml): RG24 with config_oml1d = true, MPAS's 1-d ocean mixed layer
# (physics/mpas_atmphys_driver_oml.hpp, physics/sf_oml.hpp: driver_oml1d after the surface layer on the water cells,
# sst and skintemp from the layer's temperature; config_oml_hml0, config_oml_gamma, config_oml_relaxation_time at
# their defaults). Steps 0-10 of the steps run; (label long) the 24 h forecast as RG24's (19 files) and the restart
# run from its 12:10 checkpoint to 24:00 as RGR24's (7 files): t_oml, t_oml_initial, t_oml_200m_initial, h_oml,
# h_oml_initial, hu_oml and hv_oml go through the checkpoint (restart stream, Registry.xml:916-922). Every file and
# variable of the reference's forecast/ and restart/ directories and restart_timestamp; the namelists in
# tests/namelists/RGOML are the reference's
set(REF_RGOML ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgoml-001/RGOML)
set(RGOML_STEPVARS 165)
set(RGOML_FORECAST_VARIABLES 2168)  # the variables of the 19 files of rgoml-001 forecast/
set(RGOML_RESTART_VARIABLES 920)  # the variables of the 7 files of rgoml-001 restart/
set(RGOML_OPTS "--scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
add_test(NAME namelist_copy_RGOML COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGOML/steps/namelist.atmosphere' '${REF_RGOML}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGOML/forecast/namelist.atmosphere' '${REF_RGOML}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGOML/restart/namelist.atmosphere' '${REF_RGOML}/restart/namelist.atmosphere'")
add_test(NAME dycore_run_RGOML COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGOML' && mkdir -p '${W}/dycore_RGOML' && '${EXE}' run '${REF_RGOML}/init/x1.10242.init.nc' '${W}/dycore_RGOML' --namelist '${REF_RGOML}/steps/namelist.atmosphere' --steps 10 ${RGOML_OPTS}")
set_tests_properties(dycore_run_RGOML PROPERTIES FIXTURES_SETUP dycore_RGOML TIMEOUT 3600)
add_test(NAME dycore_RGOML_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGOML}/steps
  ${W}/dycore_RGOML ${W}/dycore_RGOML_compare.json ${RGOML_STEPVARS})
set_tests_properties(dycore_RGOML_steps PROPERTIES FIXTURES_REQUIRED dycore_RGOML)
foreach(phase forecast restart)
  if(phase STREQUAL "forecast")
    set(input ${REF_RGOML}/init/x1.10242.init.nc)
    set(files ${RG24_STREAM_FILES})
    set(nvars ${RGOML_FORECAST_VARIABLES})
  else()
    set(input ${REF_RGOML}/forecast/restart.2026-10-12_12.10.00.nc)
    set(files ${RGR24_STREAM_FILES})
    set(nvars ${RGOML_RESTART_VARIABLES})
  endif()
  add_test(NAME dycore_run_long_RGOML_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_long_RGOML_${phase}' && mkdir -p '${W}/dycore_long_RGOML_${phase}' && '${EXE}' run '${input}' '${W}/dycore_long_RGOML_${phase}' --namelist '${REF_RGOML}/${phase}/namelist.atmosphere' --streams '${REF_RGOML}/${phase}/streams.atmosphere' --every 0 ${RGOML_OPTS}")
  set_tests_properties(dycore_run_long_RGOML_${phase} PROPERTIES FIXTURES_SETUP dycore_long_RGOML_${phase}
    TIMEOUT 7200 LABELS long)
  foreach(file IN LISTS files)
    add_test(NAME dycore_RGOML_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${REF_RGOML}/${phase}/${file}.nc ${W}/dycore_long_RGOML_${phase}/${file}.nc)
    set_tests_properties(dycore_RGOML_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGOML_${phase}
      LABELS long)
  endforeach()
  list(LENGTH files nfiles)
  add_test(NAME dycore_RGOML_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGOML}/${phase} ${W}/dycore_long_RGOML_${phase} ${W}/dycore_long_RGOML_${phase}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_RGOML_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGOML_${phase} LABELS long)
endforeach()

# RGSND (mpas842-dbl-rgsnd-001, cppmpas-data ci/rgsnd; label "long"): RG24's forecast with
# config_sounding_interval = '01:00:00' and the eleven stations of the reference's forecast/sounding_locations.txt
# (read from the namelist's directory, MPAS's run directory): the 19 stream files as RG24's, and the 275 sounding
# files (one per station every hour from 00:00 to 24:00, mpas_soundings.F) byte for byte.
set(REF_RGSND ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgsnd-001/RGSND)
add_test(NAME dycore_run_long_RGSND COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGSND' && mkdir -p '${W}/dycore_long_RGSND' && '${EXE}' run '${REF_RGSND}/init/x1.10242.init.nc' '${W}/dycore_long_RGSND' --namelist '${REF_RGSND}/forecast/namelist.atmosphere' --streams '${REF_RGSND}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_long_RGSND PROPERTIES FIXTURES_SETUP dycore_long_RGSND LABELS long TIMEOUT 7200)
foreach(file IN LISTS RG24_STREAM_FILES)
  add_test(NAME dycore_RGSND_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGSND}/forecast/${file}.nc ${W}/dycore_long_RGSND/${file}.nc)
  set_tests_properties(dycore_RGSND_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGSND LABELS long)
endforeach()
add_test(NAME dycore_RGSND_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGSND}/forecast ${W}/dycore_long_RGSND ${W}/dycore_long_RGSND.json 19 2168)
set_tests_properties(dycore_RGSND_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGSND LABELS long)
add_test(NAME dycore_RGSND_soundings COMMAND ${PY} ${T}/compare_soundings.py ${REF_RGSND}/forecast
  ${W}/dycore_long_RGSND 275)
set_tests_properties(dycore_RGSND_soundings PROPERTIES FIXTURES_REQUIRED dycore_long_RGSND LABELS long)
# the soundings' refusals at the start of a run (one step, no streams): a station name longer than the 10 characters
# MPAS writes into its station id (mpas_soundings.F:279), in a copy of RGSND's run directory; a restart; an interval
# that is not a whole number of time steps
function(cppmpas_rgsnd_error name text stations sed_expr)
  add_test(NAME err_RGSND_${name} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/err_RGSND_${name}' && mkdir -p '${W}/err_RGSND_${name}/out' && sed -e \"${sed_expr}\" '${REF_RGSND}/forecast/namelist.atmosphere' > '${W}/err_RGSND_${name}/namelist.atmosphere' && printf '${stations}' > '${W}/err_RGSND_${name}/sounding_locations.txt' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"${text}\" '${EXE}' run '${REF_RGSND}/init/x1.10242.init.nc' '${W}/err_RGSND_${name}/out' --namelist '${W}/err_RGSND_${name}/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 1 --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && test ! -e '${W}/err_RGSND_${name}/out/BOULDER.202610120000.snd'")
endfunction()
cppmpas_rgsnd_error(long_name "the station name 'ABCDEFGHIJK' is longer than 10 characters"
  "40.015 -105.27 BOULDER\\n1 2 ABCDEFGHIJK\\n" "s/x/x/")
cppmpas_rgsnd_error(blank_line "a blank line before a station" "40.015 -105.27 BOULDER\\n\\n1 2 B\\n" "s/x/x/")
cppmpas_rgsnd_error(interval "(not a whole number of time steps of config_dt)" "40.015 -105.27 BOULDER\\n"
  "s/'01:00:00'/'00:15:00'/")

# ---------------------------------------------------------------------------------------------------------------
# RGCP (mpas842-dbl-rgcp-001): RG with config_physics_suite = 'convection_permitting' (Thompson with n_microp = 7
# sub-steps, Grell-Freitas, MYNN PBL and surface layer, YSU's GWDO, Noah, RRTMG with cld_fraction; the scalars qv, qc,
# qr, qi, qs, qg, ni, nr). The Thompson tables are the reference run's (RGCP/tables, read through --thompson as
# thompson_init reads them from MPAS's run directory). As for RG: one run of 12 steps writes the every-step stream
# (steps 0-10 at tolerance 0, one test per step and field, and the directory through tools/mpas_compare.py) and,
# after steps 6, 7 and 12, the fields of the forecast run's history (1 h, 2 h) and restart (01:10) streams; relhum
# and refl10cm_max are left out there (the microphysics driver computes them only when the diagnostics alarm rings,
# l_diags, which a steps-configuration run never does; the --streams test below has them). Needs
# CPPMPAS_MPAS_TABLES and CPPMPAS_CPPWRF_RRTMG as RG.
set(REF_RGCP ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp-001/RGCP)
set(DYCORE_RGCP_FIELDS xtime Time u w rho_zz theta_m rho theta pressure_p qv qc qr qi qs qg ni nr)
set(DYCORE_RGCP_RESTART_FIELDS ru_p rw_p rt_diabatic_tend rthdynten isltyp ivgtyp mminlu isice_lu iswater_lu landmask shdmin shdmax snoalb albedo12m greenfrac var2d con oa1 oa2 oa3 oa4 ol1 ol2 ol3 ol4 qv qc qr qi qs qg ni nr u_init v_init t_init xtime Time u w rho_zz theta_m pressure_p rho theta exner exner_base rtheta_base pressure_base rho_base theta_base ru rw rtheta_p rho_p surface_pressure rainprod evapprod re_cloud re_ice re_snow tend_sfc_pressure nsteps_accum ndays_accum tlag tday_accum tyear_mean tyear_accum i_rainnc rainncv rainnc snowncv snownc graupelncv graupelnc sr i_rainc cuprec rainc raincv qcg ch kpbl hpbl hfx mavail mol qfx qsfc ust ustm zol znt br cd cda chs chs2 cqs2 ck cka cpm flhc flqc gz1oz0 lh psim psih qgh regime rmol wspd fh fm u10 v10 q2 t2m th2m dusfcg dvsfcg dtaux3d dtauy3d rubldiff rvbldiff i_acswdnb i_acswdnbc i_acswdnt i_acswdntc i_acswupb i_acswupbc i_acswupt i_acswuptc acswdnb acswdnbc acswdnt acswdntc acswupb acswupbc acswupt acswuptc gsw i_aclwdnb i_aclwdnbc i_aclwdnt i_aclwdntc i_aclwupb i_aclwupbc i_aclwupt i_aclwuptc aclwdnb aclwdnbc aclwdnt aclwdntc aclwupb aclwupbc aclwupt aclwuptc glw o3clim o3vmr acsnom acsnow canwat chklowq grdflx lai noahres potevp sfc_albedo sfc_emiss sfc_emibck sfcrunoff smstav smstot snopcx snotime sstsk sstsk_dtc sstsk_dtw thc udrunoff xicem z0 zs rthmpten rqvmpten rqcmpten rqrmpten rqimpten rqsmpten rqgmpten rthcuten rqvcuten rqccuten rqicuten rqvdynten rucuten rvcuten rublten rvblten rthblten rqvblten rqcblten rqiblten rthratensw rthratenlw sfc_albbck skintemp snow snowc snowh sst tmn vegfra seaice xice xland dzs smcrel sh2o smois tslb t_oml t_oml_initial t_oml_200m_initial h_oml h_oml_initial hu_oml hv_oml nt_c mu_c cubot cutop sh3d sm3d qke qke_adv cov qsq tsq tke_pbl el_pbl edmf_a edmf_w edmf_qt edmf_qc edmf_thl edmf_ent sub_thl sub_qv det_thl det_qv cldfrac_bl qc_bl qi_bl k22_shallow kbcon_shallow ktop_shallow ktop_deep xmb_total xmb_shallow qc_cu qi_cu rnimpten rnrmpten rqsblten rncblten rniblten rnifablten rnwfablten qv_init initial_time circulation)
set(DYCORE_RGCP_HISTORY_FIELDS qv qc qr qi qs qg ni nr xtime Time u w pressure surface_pressure rho theta divergence vorticity ke uReconstructZonal uReconstructMeridional i_rainnc rainnc precipw cuprec i_rainc rainc kpbl hpbl hfx qfx cd cda ck cka lh u10 v10 q2 t2m th2m gsw glw acsnow pin ozmixm mminlu isice_lu iswater_lu xland skintemp snow snowh sst vegfra xice sh2o smois tslb initial_time)
set(DYCORE_RGCP_LONG_FIELDS ${DYCORE_RGCP_RESTART_FIELDS} ${DYCORE_RGCP_HISTORY_FIELDS})
list(REMOVE_DUPLICATES DYCORE_RGCP_LONG_FIELDS)
string(REPLACE ";" "," DYCORE_RGCP_LONG_LIST "${DYCORE_RGCP_LONG_FIELDS}")
set(RGCP_SCALARS qv,qc,qr,qi,qs,qg,ni,nr)
add_test(NAME dycore_run_RGCP COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCP' && mkdir -p '${W}/dycore_RGCP' && '${EXE}' run '${REF_RGCP}/init/x1.10242.init.nc' '${W}/dycore_RGCP' --namelist '${REF_RGCP}/steps/namelist.atmosphere' --scalars ${RGCP_SCALARS} --steps 12 --write-at 6,7,12 --write-fields ${DYCORE_RGCP_LONG_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP}/tables'")
set_tests_properties(dycore_run_RGCP PROPERTIES FIXTURES_SETUP dycore_RGCP TIMEOUT 1800)
set(step 0)
foreach(stamp IN LISTS DYCORE_RG_STAMPS)
  foreach(f IN LISTS DYCORE_RGCP_FIELDS)
    add_test(NAME dycore_RGCP_step${step}_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF_RGCP}/steps/step.2026-10-12_${stamp}.nc ${W}/dycore_RGCP/step.2026-10-12_${stamp}.nc ${f})
    set_tests_properties(dycore_RGCP_step${step}_${f} PROPERTIES FIXTURES_REQUIRED dycore_RGCP)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME dycore_RGCP_mpas_compare COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; rm -rf '${W}/dycore_RGCP_steps' && mkdir -p '${W}/dycore_RGCP_steps' && for s in ${DYCORE_RG_STAMP_WORDS}; do ln -s '${W}/dycore_RGCP/step.2026-10-12_'$s.nc '${W}/dycore_RGCP_steps/'; done && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RGCP}/steps' '${W}/dycore_RGCP_steps' '${W}/dycore_RGCP_compare.json' 187")
set_tests_properties(dycore_RGCP_mpas_compare PROPERTIES FIXTURES_REQUIRED dycore_RGCP)
foreach(f IN LISTS DYCORE_RGCP_RESTART_FIELDS)
  add_test(NAME dycore_RGCP_restart_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RGCP}/forecast/restart.2026-10-12_01.10.00.nc ${W}/dycore_RGCP/state.2026-10-12_01.10.00.nc ${f})
  set_tests_properties(dycore_RGCP_restart_${f} PROPERTIES FIXTURES_REQUIRED dycore_RGCP)
endforeach()
foreach(f IN LISTS DYCORE_RGCP_HISTORY_FIELDS)
  add_test(NAME dycore_RGCP_history1h_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RGCP}/forecast/history.2026-10-12_01.00.00.nc ${W}/dycore_RGCP/state.2026-10-12_01.00.00.nc ${f})
  set_tests_properties(dycore_RGCP_history1h_${f} PROPERTIES FIXTURES_REQUIRED dycore_RGCP)
  add_test(NAME dycore_RGCP_history2h_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RGCP}/forecast/history.2026-10-12_02.00.00.nc ${W}/dycore_RGCP/state.2026-10-12_02.00.00.nc ${f})
  set_tests_properties(dycore_RGCP_history2h_${f} PROPERTIES FIXTURES_REQUIRED dycore_RGCP)
endforeach()

# RGCP as the reference's forecast run writes it (cppmpas run --streams with the forecast's namelist.atmosphere and
# streams.atmosphere, as RG): every file of mpas842-dbl-rgcp-001's forecast directory (diag 00:00, history 00:00 /
# 01:00 / 02:00, restart 01:10), every variable, its attributes and the global attributes, the restart_timestamp
# file; one test per file and one for the whole directory.
add_test(NAME dycore_run_RGCP_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCP_streams' && mkdir -p '${W}/dycore_RGCP_streams' && '${EXE}' run '${REF_RGCP}/init/x1.10242.init.nc' '${W}/dycore_RGCP_streams' --namelist '${REF_RGCP}/forecast/namelist.atmosphere' --streams '${REF_RGCP}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP}/tables'")
set_tests_properties(dycore_run_RGCP_streams PROPERTIES FIXTURES_SETUP dycore_RGCP_streams TIMEOUT 1800)
foreach(file IN LISTS RG_STREAM_FILES)
  add_test(NAME dycore_RGCP_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCP}/forecast/${file}.nc ${W}/dycore_RGCP_streams/${file}.nc)
  set_tests_properties(dycore_RGCP_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGCP_streams)
endforeach()
add_test(NAME dycore_RGCP_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP}/forecast ${W}/dycore_RGCP_streams ${W}/dycore_RGCP_streams.json 5 749)
set_tests_properties(dycore_RGCP_streams_all PROPERTIES FIXTURES_REQUIRED dycore_RGCP_streams)

# RGCP24 (mpas842-dbl-rgcp24-001: RGCP for 24 h; label "long"): the forecast run as the reference made it (144 steps,
# history and diagnostics every 3 h from 00:00 to 2026-10-13_00, restart at 12:10), with its own run's Thompson
# tables, every file of the reference's forecast directory compared at tolerance 0 with tools/mpas_compare.py and the
# restart_timestamp file.
set(REF_RGCP24 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp24-001/RGCP24)
add_test(NAME dycore_run_long_RGCP24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGCP24' && mkdir -p '${W}/dycore_long_RGCP24' && '${EXE}' run '${REF_RGCP24}/init/x1.10242.init.nc' '${W}/dycore_long_RGCP24' --namelist '${REF_RGCP24}/forecast/namelist.atmosphere' --streams '${REF_RGCP24}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP24}/tables'")
set_tests_properties(dycore_run_long_RGCP24 PROPERTIES FIXTURES_SETUP dycore_long_RGCP24 LABELS long TIMEOUT 7200)
foreach(file IN LISTS RG24_STREAM_FILES)
  add_test(NAME dycore_RGCP24_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCP24}/forecast/${file}.nc ${W}/dycore_long_RGCP24/${file}.nc)
  set_tests_properties(dycore_RGCP24_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCP24 LABELS long)
endforeach()
add_test(NAME dycore_RGCP24_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP24}/forecast ${W}/dycore_long_RGCP24 ${W}/dycore_long_RGCP24.json 19 2227)
set_tests_properties(dycore_RGCP24_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCP24 LABELS long)
# RGCPSND (mpas842-dbl-rgcpsnd-001, cppmpas-data ci/rgsnd; label "long"): RGCP24's forecast with RGSND's
# config_sounding_interval = '01:00:00' and eleven stations (the reference's forecast/sounding_locations.txt, read
# from the namelist's directory): the 19 stream files as RGCP24's, and the 275 sounding files byte for byte.
set(REF_RGCPSND ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpsnd-001/RGCPSND)
add_test(NAME dycore_run_long_RGCPSND COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGCPSND' && mkdir -p '${W}/dycore_long_RGCPSND' && '${EXE}' run '${REF_RGCPSND}/init/x1.10242.init.nc' '${W}/dycore_long_RGCPSND' --namelist '${REF_RGCPSND}/forecast/namelist.atmosphere' --streams '${REF_RGCPSND}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPSND}/tables'")
set_tests_properties(dycore_run_long_RGCPSND PROPERTIES FIXTURES_SETUP dycore_long_RGCPSND LABELS long TIMEOUT 7200)
foreach(file IN LISTS RG24_STREAM_FILES)
  add_test(NAME dycore_RGCPSND_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPSND}/forecast/${file}.nc ${W}/dycore_long_RGCPSND/${file}.nc)
  set_tests_properties(dycore_RGCPSND_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPSND LABELS long)
endforeach()
add_test(NAME dycore_RGCPSND_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPSND}/forecast ${W}/dycore_long_RGCPSND ${W}/dycore_long_RGCPSND.json 19 2227)
set_tests_properties(dycore_RGCPSND_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPSND LABELS long)
add_test(NAME dycore_RGCPSND_soundings COMMAND ${PY} ${T}/compare_soundings.py ${REF_RGCPSND}/forecast
  ${W}/dycore_long_RGCPSND 275)
set_tests_properties(dycore_RGCPSND_soundings PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPSND LABELS long)
# RGCPR (mpas842-dbl-rgcpr-001, cppmpas-data ci/rgcp; label "long"): the restart of RGCP24 as the reference's
# restart/ run writes it: RGCP24's forecast (the same as rgcp24-001's, restart_recipe_RGCPR, its 12:10 checkpoint too)
# restarted from its 12:10 checkpoint to 24:00 (71 steps) with the trial's Thompson tables, history and diagnostics
# every 3 h from the restart (15:10, 18:10, 21:10) and its checkpoint at the end (24:00); every file of the reference's
# restart/ directory, every variable and attribute, and restart_timestamp
set(REF_RGCPR ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpr-001/RGCPR)
set(RGCPR_VARIABLES 967)  # the variables of the 7 files of rgcpr-001 restart/
add_test(NAME restart_recipe_RGCPR COMMAND ${PY} ${T}/check_restart_recipe.py
  ${REF_RGCP24} ${REF_RGCPR} ${CMAKE_SOURCE_DIR}/tests/namelists/RGCPR_restart/namelist.atmosphere
  forecast/restart.2026-10-12_12.10.00.nc)
set_tests_properties(restart_recipe_RGCPR PROPERTIES LABELS long)
add_test(NAME dycore_run_long_RGCPR COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGCPR' && mkdir -p '${W}/dycore_long_RGCPR' && '${EXE}' run '${REF_RGCPR}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/dycore_long_RGCPR' --namelist '${REF_RGCPR}/restart/namelist.atmosphere' --streams '${REF_RGCPR}/restart/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPR}/tables'")
set_tests_properties(dycore_run_long_RGCPR PROPERTIES FIXTURES_SETUP dycore_long_RGCPR TIMEOUT 7200 LABELS long)
foreach(file IN LISTS RGR24_STREAM_FILES)
  add_test(NAME dycore_RGCPR_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPR}/restart/${file}.nc ${W}/dycore_long_RGCPR/${file}.nc)
  set_tests_properties(dycore_RGCPR_restart_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPR LABELS long)
endforeach()
add_test(NAME dycore_RGCPR_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPR}/restart ${W}/dycore_long_RGCPR ${W}/dycore_long_RGCPR.json 7 ${RGCPR_VARIABLES})
set_tests_properties(dycore_RGCPR_restart_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPR LABELS long)
# The RG recipe on larger meshes (cppmpas-data ci/rg120, ci/rgv48: the same GFS start 2026-10-12 00 UTC and the same
# mesoscale_reference suite, the namelist changes of each case's README):
# - RG120 (mpas842-dbl-rg120-001): the 120-km quasi-uniform mesh x1.40962, config_dt = 720 s (it does not divide
#   the 30-min radiation interval), config_len_disp = 120000 m;
# - RGV48 (mpas842-dbl-rgv48-001): the 240-48 km variable-resolution mesh x5.30210 (meshDensity 0.0016 .. 1),
#   config_dt = 240 s, config_len_disp = 48000 m, config_h_ScaleWithMesh = true: the meshScaling* arrays
#   (mpas_atm_core.F:1124-1181) scale the del2 / del4 / Smagorinsky dissipation by dcEdge, and the physics' dx_p =
#   len_disp / meshDensity**0.25 (scale-aware convection, PBL, surface layer, GWDO) varies by cell.
# Per case: every field the init block computes against the reference's initdump stream (--unverified: the
# exner / exner_base / pressure_p / pressure_base pow tail of an odd nVertLevels, 55 here, is gated for the CLI;
# these tests are its comparison), steps 0-10 of the steps run (tests/dycore_compare.py, every variable of every
# step file), and the forecast run as the reference made it (cppmpas run --streams): every file of its forecast
# directory (diag 00:00, history 00:00 / 01:00 / 02:00, the restart one step after 1 h) and restart_timestamp.
# The long cases (label "long") are the forecast runs of RG120L (48 h) and RGV48L (12 h).
function(cppmpas_mesh_case case tag mesh restart)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/${case}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/${case}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere'")
  add_test(NAME initdump_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/initdump_${case}.nc' && '${EXE}' init '${ref}/init/${mesh}.init.nc' '${W}/initdump_${case}.nc' --namelist '${ref}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --fields ${INITDUMP_LIST} --unverified")
  set_tests_properties(initdump_run_${case} PROPERTIES FIXTURES_SETUP initdump_${case})
  add_test(NAME initdump_vars_${case} COMMAND ${PY} ${T}/initdump_vars.py ${ref}/steps/initdump.nc ${INITDUMP_LIST})
  foreach(f IN LISTS INITDUMP_FIELDS)
    add_test(NAME initdump_${case}_${f} COMMAND ${PY} ${T}/compare_arrays.py ${ref}/steps/initdump.nc
      ${W}/initdump_${case}.nc ${f})
    set_tests_properties(initdump_${case}_${f} PROPERTIES FIXTURES_REQUIRED initdump_${case})
  endforeach()
  add_test(NAME dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${case}' && mkdir -p '${W}/dycore_${case}' && '${EXE}' run '${ref}/init/${mesh}.init.nc' '${W}/dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 3600)
  add_test(NAME dycore_${case}_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${W}/dycore_${case} ${W}/dycore_${case}_compare.json 165)
  set_tests_properties(dycore_${case}_steps PROPERTIES FIXTURES_REQUIRED dycore_${case})
  set(files diag.2026-10-12_00.00.00 history.2026-10-12_00.00.00 history.2026-10-12_01.00.00
    history.2026-10-12_02.00.00 restart.2026-10-12_${restart})
  add_test(NAME dycore_run_${case}_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${case}_streams' && mkdir -p '${W}/dycore_${case}_streams' && '${EXE}' run '${ref}/init/${mesh}.init.nc' '${W}/dycore_${case}_streams' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(dycore_run_${case}_streams PROPERTIES FIXTURES_SETUP dycore_${case}_streams TIMEOUT 3600)
  foreach(file IN LISTS files)
    add_test(NAME dycore_${case}_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${ref}/forecast/${file}.nc ${W}/dycore_${case}_streams/${file}.nc)
    set_tests_properties(dycore_${case}_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_${case}_streams)
  endforeach()
  add_test(NAME dycore_${case}_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${W}/dycore_${case}_streams ${W}/dycore_${case}_streams.json 5 702)
  set_tests_properties(dycore_${case}_streams_all PROPERTIES FIXTURES_REQUIRED dycore_${case}_streams)
endfunction()
cppmpas_mesh_case(RG120 mpas842-dbl-rg120-001 x1.40962 01.12.00)
cppmpas_mesh_case(RGV48 mpas842-dbl-rgv48-001 x5.30210 01.04.00)
# a scheme whose dx_p = len_disp / meshDensity**0.25 site no variable-resolution reference has run (RGV48 runs
# mesoscale_reference's own schemes): RGV48's steps namelist with config_radt_cld_scheme = 'cld_fraction_thompson'
# (accepted on x1 meshes, RGCFT) is refused on x5.30210 before the first step (phys::check_physics_on_mesh)
set(REF_RGV48_ERR ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgv48-001/RGV48)
add_test(NAME err_varres_cft COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/err_varres_cft' && mkdir -p '${W}/err_varres_cft/out' && sed \"/config_physics_suite/a\\    config_radt_cld_scheme = 'cld_fraction_thompson'\" '${REF_RGV48_ERR}/steps/namelist.atmosphere' > '${W}/err_varres_cft/namelist.atmosphere' && grep -q cld_fraction_thompson '${W}/err_varres_cft/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"physics: config_radt_cld_scheme = 'cld_fraction_thompson' on a variable-resolution mesh (meshDensity other than 1) has no verified port\" '${EXE}' run '${REF_RGV48_ERR}/init/x5.30210.init.nc' '${W}/err_varres_cft/out' --namelist '${W}/err_varres_cft/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --every 0")
set_tests_properties(err_varres_cft PROPERTIES FIXTURES_REQUIRED work_dir)

# RGL (mpas842-dbl-rgl-001, cppmpas-data ci/rgl): a limited-area forecast. The 3621-cell circle around 40 N, 20 E
# cut from x1.40962 by MPAS-Limited-Area, init_atmosphere case 7 and case 9 (the lbc phase: lbc.*.nc every 6 h from
# the GFS 2026-10-12 00 UTC cycle), MPAS's generated default namelist with config_apply_lbcs = true and the lbc_in
# stream (core_atmosphere/atm_boundaries.hpp). The tests: every field of the initdump stream (the specified-zone
# masks and nearestRelaxationCell among them), steps 0-10 of the steps run (it reads the 00 and 06 UTC boundary
# files), and the 24 h forecast with the generated streams (diag every 3 h, history every 6 h, the restart at the end
# of the day) and restart_timestamp; both runs read the reference's lbc files (--lbc-dir).
set(REF_RGL ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgl-001/RGL)
add_test(NAME namelist_copy_RGL COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGL/steps/namelist.atmosphere' '${REF_RGL}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGL/forecast/namelist.atmosphere' '${REF_RGL}/forecast/namelist.atmosphere'")
add_test(NAME initdump_run_RGL COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/initdump_RGL.nc' && '${EXE}' init '${REF_RGL}/init/rgl.init.nc' '${W}/initdump_RGL.nc' --namelist '${REF_RGL}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --fields ${INITDUMP_LIST} --unverified")
set_tests_properties(initdump_run_RGL PROPERTIES FIXTURES_SETUP initdump_RGL)
add_test(NAME initdump_vars_RGL COMMAND ${PY} ${T}/initdump_vars.py ${REF_RGL}/steps/initdump.nc ${INITDUMP_LIST})
foreach(f IN LISTS INITDUMP_FIELDS)
  add_test(NAME initdump_RGL_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF_RGL}/steps/initdump.nc
    ${W}/initdump_RGL.nc ${f})
  set_tests_properties(initdump_RGL_${f} PROPERTIES FIXTURES_REQUIRED initdump_RGL)
endforeach()
add_test(NAME dycore_run_RGL COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGL' && mkdir -p '${W}/dycore_RGL' && '${EXE}' run '${REF_RGL}/init/rgl.init.nc' '${W}/dycore_RGL' --namelist '${REF_RGL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGL PROPERTIES FIXTURES_SETUP dycore_RGL TIMEOUT 3600)
add_test(NAME dycore_RGL_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGL}/steps
  ${W}/dycore_RGL ${W}/dycore_RGL_compare.json 165)
set_tests_properties(dycore_RGL_steps PROPERTIES FIXTURES_REQUIRED dycore_RGL)
set(RGL_FILES restart.2026-10-13_00.00.00)
foreach(h 2026-10-12_00 2026-10-12_06 2026-10-12_12 2026-10-12_18 2026-10-13_00)
  list(APPEND RGL_FILES history.${h}.00.00)
endforeach()
foreach(h 2026-10-12_00 2026-10-12_03 2026-10-12_06 2026-10-12_09 2026-10-12_12 2026-10-12_15 2026-10-12_18
          2026-10-12_21 2026-10-13_00)
  list(APPEND RGL_FILES diag.${h}.00.00)
endforeach()
add_test(NAME dycore_run_RGL_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGL_streams' && mkdir -p '${W}/dycore_RGL_streams' && '${EXE}' run '${REF_RGL}/init/rgl.init.nc' '${W}/dycore_RGL_streams' --namelist '${REF_RGL}/forecast/namelist.atmosphere' --streams '${REF_RGL}/forecast/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGL_streams PROPERTIES FIXTURES_SETUP dycore_RGL_streams TIMEOUT 3600)
foreach(file IN LISTS RGL_FILES)
  add_test(NAME dycore_RGL_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGL}/forecast/${file}.nc ${W}/dycore_RGL_streams/${file}.nc)
  set_tests_properties(dycore_RGL_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGL_streams)
endforeach()
add_test(NAME dycore_RGL_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGL}/forecast ${W}/dycore_RGL_streams ${W}/dycore_RGL_streams.json 15 1772)
set_tests_properties(dycore_RGL_streams_all PROPERTIES FIXTURES_REQUIRED dycore_RGL_streams)
# The physics of a limited-area run (check_lbc_physics_supported): mesoscale_reference (RGL) and convection_permitting
# (RGCPL), each with its own schemes; no physics and a scheme override (here RGKF's Kain-Fritsch, which
# check_physics_supported accepts on a global mesh) are refused before the run, on RGL's input.
foreach(kind none kf)
  if(kind STREQUAL "none")
    set(edit "s/config_physics_suite = 'mesoscale_reference'/config_physics_suite = 'none'/")
    set(sc qv)
    set(text "config_apply_lbcs = true with config_physics_suite = 'none' has no verified port")
  else()
    set(edit "s/config_physics_suite = 'mesoscale_reference'/&\\n    config_convection_scheme = 'cu_kain_fritsch'/")
    set(sc qv,qc,qr,qi,qs,qg)
    set(text "config_apply_lbcs = true with config_convection_scheme = 'cu_kain_fritsch' has no verified port")
  endif()
  add_test(NAME err_lbc_physics_${kind} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && sed \"${edit}\" '${REF_RGL}/steps/namelist.atmosphere' > '${W}/err_lbc_physics_${kind}.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"${text}\" '${EXE}' run '${REF_RGL}/init/rgl.init.nc' '${W}/err_lbc_physics_${kind}' --namelist '${W}/err_lbc_physics_${kind}.nml' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' --scalars ${sc} --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(err_lbc_physics_${kind} PROPERTIES FIXTURES_REQUIRED inputs)
endforeach()

# RGLR (mpas842-dbl-rglr-001, cppmpas-data ci/rglr): the restart of a limited-area forecast between two boundary
# records. RGL's package with the restart every 9 h: its 24 h forecast (RGL's, plus the checkpoints at 09:00 and
# 18:00), then the restart run from the 09:00 checkpoint to 24:00 (history and diagnostics every 3 h, the checkpoint at
# 24:00) with the lbc_in stream's reference_time at the forecast's start: the first boundary read is the 06:00 record,
# then the 12:00 one at the first step, 18:00 at 12:00 and 24:00 at 18:00 (core_atmosphere/atm_boundaries.hpp). No
# steps phase (RGL's). Both runs read the reference's lbc files (--lbc-dir); the long runs have the label long.
set(REF_RGLR ${CPPMPAS_REFS_DIR}/mpas842-dbl-rglr-001/RGLR)
add_test(NAME namelist_copy_RGLR COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGLR/forecast/namelist.atmosphere' '${REF_RGLR}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGLR/restart/namelist.atmosphere' '${REF_RGLR}/restart/namelist.atmosphere'")
set(RGLR_FFILES restart.2026-10-12_09.00.00 restart.2026-10-12_18.00.00)
foreach(h 2026-10-12_00 2026-10-12_06 2026-10-12_12 2026-10-12_18 2026-10-13_00)
  list(APPEND RGLR_FFILES history.${h}.00.00)
endforeach()
foreach(h 2026-10-12_00 2026-10-12_03 2026-10-12_06 2026-10-12_09 2026-10-12_12 2026-10-12_15 2026-10-12_18
          2026-10-12_21 2026-10-13_00)
  list(APPEND RGLR_FFILES diag.${h}.00.00)
endforeach()
set(RGLR_RFILES restart.2026-10-13_00.00.00)
foreach(h 2026-10-12_12 2026-10-12_15 2026-10-12_18 2026-10-12_21 2026-10-13_00)
  list(APPEND RGLR_RFILES history.${h}.00.00 diag.${h}.00.00)
endforeach()
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGLR}/init/rgl.init.nc)
    set(dir forecast)
    set(files ${RGLR_FFILES})
    set(nvars 2068)
  else()
    set(input ${REF_RGLR}/forecast/restart.2026-10-12_09.00.00.nc)
    set(dir restart)
    set(files ${RGLR_RFILES})
    set(nvars 1336)
  endif()
  add_test(NAME dycore_run_RGLR_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_RGLR_${phase}' && mkdir -p '${W}/dycore_RGLR_${phase}' && '${EXE}' run '${input}' '${W}/dycore_RGLR_${phase}' --namelist '${REF_RGLR}/${dir}/namelist.atmosphere' --streams '${REF_RGLR}/${dir}/streams.atmosphere' --lbc-dir '${REF_RGLR}/lbc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(dycore_run_RGLR_${phase} PROPERTIES FIXTURES_SETUP dycore_RGLR_${phase} TIMEOUT 3600 LABELS long)
  foreach(file IN LISTS files)
    add_test(NAME dycore_RGLR_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${REF_RGLR}/${dir}/${file}.nc ${W}/dycore_RGLR_${phase}/${file}.nc)
    set_tests_properties(dycore_RGLR_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGLR_${phase} LABELS long)
  endforeach()
  list(LENGTH files nfiles)
  add_test(NAME dycore_RGLR_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGLR}/${dir} ${W}/dycore_RGLR_${phase} ${W}/dycore_RGLR_${phase}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_RGLR_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_RGLR_${phase} LABELS long)
endforeach()

# RGCPL (mpas842-dbl-rgcpl-001, cppmpas-data ci/rgcpl): RGL with config_physics_suite = 'convection_permitting'
# (Thompson, MYNN, Grell-Freitas) and the trial's Thompson tables: the same region, init and lbc files (case 9 writes
# lbc_qv, lbc_qc, lbc_qr only; the lbc_in stream warns about lbc_qi, lbc_qs, lbc_qg, lbc_ni and lbc_nr, which stay 0).
# Steps 0-10 and the 24 h forecast with MPAS's generated default streams (label long).
set(REF_RGCPL ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpl-001/RGCPL)
add_test(NAME namelist_copy_RGCPL COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPL/steps/namelist.atmosphere' '${REF_RGCPL}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPL/forecast/namelist.atmosphere' '${REF_RGCPL}/forecast/namelist.atmosphere'")
add_test(NAME dycore_run_RGCPL COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCPL' && mkdir -p '${W}/dycore_RGCPL' && '${EXE}' run '${REF_RGCPL}/init/rgl.init.nc' '${W}/dycore_RGCPL' --namelist '${REF_RGCPL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGCPL}/steps/streams.atmosphere' --lbc-dir '${REF_RGCPL}/lbc' --scalars ${RGCP_SCALARS} --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPL}/tables'")
set_tests_properties(dycore_run_RGCPL PROPERTIES FIXTURES_SETUP dycore_RGCPL TIMEOUT 3600)
add_test(NAME dycore_RGCPL_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGCPL}/steps
  ${W}/dycore_RGCPL ${W}/dycore_RGCPL_compare.json 187)
set_tests_properties(dycore_RGCPL_steps PROPERTIES FIXTURES_REQUIRED dycore_RGCPL)
add_test(NAME dycore_run_RGCPL_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCPL_streams' && mkdir -p '${W}/dycore_RGCPL_streams' && '${EXE}' run '${REF_RGCPL}/init/rgl.init.nc' '${W}/dycore_RGCPL_streams' --namelist '${REF_RGCPL}/forecast/namelist.atmosphere' --streams '${REF_RGCPL}/forecast/streams.atmosphere' --lbc-dir '${REF_RGCPL}/lbc' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPL}/tables'")
set_tests_properties(dycore_run_RGCPL_streams PROPERTIES FIXTURES_SETUP dycore_RGCPL_streams TIMEOUT 3600 LABELS long)
foreach(file IN LISTS RGL_FILES)
  add_test(NAME dycore_RGCPL_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPL}/forecast/${file}.nc ${W}/dycore_RGCPL_streams/${file}.nc)
  set_tests_properties(dycore_RGCPL_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGCPL_streams LABELS long)
endforeach()
add_test(NAME dycore_RGCPL_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPL}/forecast ${W}/dycore_RGCPL_streams ${W}/dycore_RGCPL_streams.json 15 1823)
set_tests_properties(dycore_RGCPL_streams_all PROPERTIES FIXTURES_REQUIRED dycore_RGCPL_streams LABELS long)

# RGCPLR (mpas842-dbl-rgcplr-001, cppmpas-data ci/rgcpl): RGLR with RGCPL's change: RGCPL's 24 h forecast with the
# restart every 9 h, then the restart run from the 09:00 checkpoint to 24:00 with the lbc_in stream's reference_time at
# the forecast's start (as RGLR's). No steps phase (RGCPL's). The files are RGLR's (label long).
set(REF_RGCPLR ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcplr-001/RGCPLR)
add_test(NAME namelist_copy_RGCPLR COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPLR/forecast/namelist.atmosphere' '${REF_RGCPLR}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPLR/restart/namelist.atmosphere' '${REF_RGCPLR}/restart/namelist.atmosphere'")
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGCPLR}/init/rgl.init.nc)
    set(dir forecast)
    set(files ${RGLR_FFILES})
    set(nvars 2160)
  else()
    set(input ${REF_RGCPLR}/forecast/restart.2026-10-12_09.00.00.nc)
    set(dir restart)
    set(files ${RGLR_RFILES})
    set(nvars 1387)
  endif()
  add_test(NAME dycore_run_RGCPLR_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_RGCPLR_${phase}' && mkdir -p '${W}/dycore_RGCPLR_${phase}' && '${EXE}' run '${input}' '${W}/dycore_RGCPLR_${phase}' --namelist '${REF_RGCPLR}/${dir}/namelist.atmosphere' --streams '${REF_RGCPLR}/${dir}/streams.atmosphere' --lbc-dir '${REF_RGCPLR}/lbc' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPLR}/tables'")
  set_tests_properties(dycore_run_RGCPLR_${phase} PROPERTIES FIXTURES_SETUP dycore_RGCPLR_${phase} TIMEOUT 3600 LABELS long)
  foreach(file IN LISTS files)
    add_test(NAME dycore_RGCPLR_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${REF_RGCPLR}/${dir}/${file}.nc ${W}/dycore_RGCPLR_${phase}/${file}.nc)
    set_tests_properties(dycore_RGCPLR_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGCPLR_${phase} LABELS long)
  endforeach()
  list(LENGTH files nfiles)
  add_test(NAME dycore_RGCPLR_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPLR}/${dir} ${W}/dycore_RGCPLR_${phase} ${W}/dycore_RGCPLR_${phase}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_RGCPLR_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_RGCPLR_${phase} LABELS long)
endforeach()

# RGSST (mpas842-dbl-rgsst-001, cppmpas-data ci/rgsst): the SST and sea-ice update, the diurnal SST cycle and the
# deep-soil temperature update (config_sst_update, config_sstdiurn_update, config_deepsoiltemp_update = true;
# physics/mpas_atmphys_update_surface.hpp) on x1.10242 with MPAS's generated default namelist and streams: the
# 'surface' stream reads sst and xice every 6 h from x1.10242.sfc_update.nc, which init_atmosphere case 8 wrote in
# the reference's sfc phase (--sfc-dir). The tests: steps 0-10 (the first update at 00 UTC), the 48 h forecast with
# the generated streams (history every 6 h, diag every 3 h, restarts at 24:00 and 48:00) and the restart run from
# the 24:00 checkpoint to 48:00 (history and diag every 3 h, the checkpoint at 48:00), every file of the reference's
# forecast/ and restart/ directories with restart_timestamp; both long runs have the label long.
set(REF_RGSST ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgsst-001/RGSST)
add_test(NAME namelist_copy_RGSST COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGSST/steps/namelist.atmosphere' '${REF_RGSST}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGSST/forecast/namelist.atmosphere' '${REF_RGSST}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGSST/restart/namelist.atmosphere' '${REF_RGSST}/restart/namelist.atmosphere'")
add_test(NAME dycore_run_RGSST COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGSST' && mkdir -p '${W}/dycore_RGSST' && '${EXE}' run '${REF_RGSST}/init/x1.10242.init.nc' '${W}/dycore_RGSST' --namelist '${REF_RGSST}/steps/namelist.atmosphere' --sfc-streams '${REF_RGSST}/steps/streams.atmosphere' --sfc-dir '${REF_RGSST}/sfc' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGSST PROPERTIES FIXTURES_SETUP dycore_RGSST TIMEOUT 3600)
add_test(NAME dycore_RGSST_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGSST}/steps
  ${W}/dycore_RGSST ${W}/dycore_RGSST_compare.json 165)
set_tests_properties(dycore_RGSST_steps PROPERTIES FIXTURES_REQUIRED dycore_RGSST)
# RGSST's steps 0-2 with its 'surface' stream's input_interval written with blanks around it (MPAS's list-directed
# reads of the parts skip them, mpas_timekeeping.F:1531-1559): the stream reader and the physics' sfcbdy alarm take
# the same interval (io/mpas_streams.cpp interval_seconds), so the steps are rgsst-001's
add_test(NAME dycore_RGSST_interval_forms COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/dycore_RGSST_interval_forms'; rm -rf \"$d\"; mkdir -p \"$d/out\"; cp '${REF_RGSST}/steps/'stream_list.* \"$d/\"; sed '/name=\"surface\"/,/>/ s/input_interval=\"\\([^\"]*\\)\"/input_interval=\" \\1 \"/' '${REF_RGSST}/steps/streams.atmosphere' > \"$d/streams.atmosphere\"; grep -q 'input_interval=\" [^\"]* \"' \"$d/streams.atmosphere\"; '${EXE}' run '${REF_RGSST}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGSST}/steps/namelist.atmosphere' --sfc-streams \"$d/streams.atmosphere\" --sfc-dir '${REF_RGSST}/sfc' --scalars qv,qc,qr,qi,qs,qg --steps 2 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'; '${Python3_EXECUTABLE}' -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RGSST}/steps' \"$d/out\" \"$d/compare.json\" 45 --first 3")
set_tests_properties(dycore_RGSST_interval_forms PROPERTIES FIXTURES_REQUIRED inputs)
set(RGSST_FILES restart.2026-10-13_00.00.00 restart.2026-10-14_00.00.00)
set(RGSST_RESTART_FILES restart.2026-10-14_00.00.00)
foreach(d 2026-10-12 2026-10-13)
  foreach(h 00 06 12 18)
    list(APPEND RGSST_FILES history.${d}_${h}.00.00)
  endforeach()
  foreach(h 00 03 06 09 12 15 18 21)
    list(APPEND RGSST_FILES diag.${d}_${h}.00.00)
  endforeach()
endforeach()
list(APPEND RGSST_FILES history.2026-10-14_00.00.00 diag.2026-10-14_00.00.00)
foreach(h 2026-10-13_03 2026-10-13_06 2026-10-13_09 2026-10-13_12 2026-10-13_15 2026-10-13_18 2026-10-13_21
          2026-10-14_00)
  list(APPEND RGSST_RESTART_FILES history.${h}.00.00 diag.${h}.00.00)
endforeach()
add_test(NAME dycore_run_RGSST_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGSST_streams' && mkdir -p '${W}/dycore_RGSST_streams' && '${EXE}' run '${REF_RGSST}/init/x1.10242.init.nc' '${W}/dycore_RGSST_streams' --namelist '${REF_RGSST}/forecast/namelist.atmosphere' --streams '${REF_RGSST}/forecast/streams.atmosphere' --sfc-dir '${REF_RGSST}/sfc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGSST_streams PROPERTIES FIXTURES_SETUP dycore_RGSST_streams TIMEOUT 7200 LABELS long)
foreach(file IN LISTS RGSST_FILES)
  add_test(NAME dycore_RGSST_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGSST}/forecast/${file}.nc ${W}/dycore_RGSST_streams/${file}.nc)
  set_tests_properties(dycore_RGSST_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGSST_streams LABELS long)
endforeach()
add_test(NAME dycore_RGSST_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGSST}/forecast ${W}/dycore_RGSST_streams ${W}/dycore_RGSST_streams.json 28 3336)
set_tests_properties(dycore_RGSST_streams_all PROPERTIES FIXTURES_REQUIRED dycore_RGSST_streams LABELS long)
add_test(NAME dycore_run_RGSST_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGSST_restart' && mkdir -p '${W}/dycore_RGSST_restart' && '${EXE}' run '${REF_RGSST}/forecast/restart.2026-10-13_00.00.00.nc' '${W}/dycore_RGSST_restart' --namelist '${REF_RGSST}/restart/namelist.atmosphere' --streams '${REF_RGSST}/restart/streams.atmosphere' --sfc-dir '${REF_RGSST}/sfc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGSST_restart PROPERTIES FIXTURES_SETUP dycore_RGSST_restart TIMEOUT 3600 LABELS long)
foreach(file IN LISTS RGSST_RESTART_FILES)
  add_test(NAME dycore_RGSST_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGSST}/restart/${file}.nc ${W}/dycore_RGSST_restart/${file}.nc)
  set_tests_properties(dycore_RGSST_restart_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGSST_restart LABELS long)
endforeach()
add_test(NAME dycore_RGSST_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGSST}/restart ${W}/dycore_RGSST_restart ${W}/dycore_RGSST_restart.json 17 1960)
set_tests_properties(dycore_RGSST_restart_all PROPERTIES FIXTURES_REQUIRED dycore_RGSST_restart LABELS long)

# RGOV (mpas842-dbl-rgov-001, cppmpas-data ci/rgov) and RGOFF (mpas842-dbl-rgoff-001, ci/rgoff): mesoscale_reference
# overrides on x1.10242 with RGSST's package (MPAS's generated default namelist and streams, 24 h, the restart every
# 12 h). RGOV: config_radtlw_interval 01:00:00, config_radtsw_interval 00:20:00, config_conv_interval 00:30:00 (n_cu =
# 3), config_pbl_interval 00:24:00 (dt_pbl 1440 s), config_bucket_update 00:50:00 with config_bucket_rainc /
# rainnc 2 mm and config_bucket_radt 5e6 J m-2 (physics/mpas_atmphys_driver.hpp). RGOFF: config_convection_scheme,
# config_gwdo_scheme and config_radt_cld_scheme 'off' (cld_incidence), config_sfc_albedo and config_sfc_snowalbedo
# false, config_ysu_pblmix true. The tests of each: steps 0-10, the 24 h forecast (history every 6 h, diag every 3 h,
# restarts at 12:00 and 24:00) and the restart run from 12:00 to 24:00 (history and diag every 3 h, the checkpoint at
# 24:00), every file of the reference's forecast/ and restart/ directories with restart_timestamp; the long runs have
# the label long. Optional: SCALARS <list> (the run's --scalars, default qv,qc,qr,qi,qs,qg), THOMPSON (--thompson with
# the reference run's own Thompson tables, <ref>/tables), STEPVARS <n> (the variables of steps 0-10, default 165).
function(cppmpas_rg_override case tag fvars rvars)
  cmake_parse_arguments(O "THOMPSON;HISTORY_3H" "SCALARS;STEPVARS;INIT;TIMEOUT" "" ${ARGN})
  if(NOT O_INIT)  # the init file of the reference's init/ (RGURB: x1.40962's)
    set(O_INIT x1.10242.init.nc)
  endif()
  if(NOT O_TIMEOUT)
    set(O_TIMEOUT 7200)
  endif()
  if(NOT O_SCALARS)
    set(O_SCALARS qv,qc,qr,qi,qs,qg)
  endif()
  if(NOT O_STEPVARS)
    set(O_STEPVARS 165)
  endif()
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(nml ${CMAKE_SOURCE_DIR}/tests/namelists/${case})
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${nml}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${nml}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere' && cmp '${nml}/restart/namelist.atmosphere' '${ref}/restart/namelist.atmosphere'")
  set(run "'${EXE}' run")
  set(opts "--scalars ${O_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  if(O_THOMPSON)
    string(APPEND opts " --thompson '${ref}/tables'")
  endif()
  add_test(NAME dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${case}' && mkdir -p '${W}/dycore_${case}' && ${run} '${ref}/init/${O_INIT}' '${W}/dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${opts}")
  set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 3600)
  add_test(NAME dycore_${case}_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${W}/dycore_${case} ${W}/dycore_${case}_compare.json ${O_STEPVARS})
  set_tests_properties(dycore_${case}_steps PROPERTIES FIXTURES_REQUIRED dycore_${case})
  set(ffiles restart.2026-10-12_12.00.00 restart.2026-10-13_00.00.00)
  set(hist 00 06 12 18)
  if(O_HISTORY_3H)  # RG24's history every 3 h (RGCAM)
    set(hist 00 03 06 09 12 15 18 21)
  endif()
  foreach(h IN LISTS hist)
    list(APPEND ffiles history.2026-10-12_${h}.00.00)
  endforeach()
  foreach(h 00 03 06 09 12 15 18 21)
    list(APPEND ffiles diag.2026-10-12_${h}.00.00)
  endforeach()
  list(APPEND ffiles history.2026-10-13_00.00.00 diag.2026-10-13_00.00.00)
  set(rfiles restart.2026-10-13_00.00.00)
  foreach(h 2026-10-12_15 2026-10-12_18 2026-10-12_21 2026-10-13_00)
    list(APPEND rfiles history.${h}.00.00 diag.${h}.00.00)
  endforeach()
  foreach(phase streams restart)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/${O_INIT})
      set(dir forecast)
      set(files ${ffiles})
      set(nvars ${fvars})
    else()
      set(input ${ref}/forecast/restart.2026-10-12_12.00.00.nc)
      set(dir restart)
      set(files ${rfiles})
      set(nvars ${rvars})
    endif()
    add_test(NAME dycore_run_${case}_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/dycore_${case}_${phase}' && mkdir -p '${W}/dycore_${case}_${phase}' && ${run} '${input}' '${W}/dycore_${case}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --every 0 ${opts}")
    set_tests_properties(dycore_run_${case}_${phase} PROPERTIES FIXTURES_SETUP dycore_${case}_${phase} TIMEOUT ${O_TIMEOUT}
      LABELS long)
    foreach(file IN LISTS files)
      add_test(NAME dycore_${case}_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
        ${ref}/${dir}/${file}.nc ${W}/dycore_${case}_${phase}/${file}.nc)
      set_tests_properties(dycore_${case}_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_${case}_${phase}
        LABELS long)
    endforeach()
    list(LENGTH files nfiles)
    add_test(NAME dycore_${case}_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${W}/dycore_${case}_${phase} ${W}/dycore_${case}_${phase}.json ${nfiles} ${nvars})
    set_tests_properties(dycore_${case}_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_${case}_${phase} LABELS long)
  endforeach()
endfunction()
cppmpas_rg_override(RGOV mpas842-dbl-rgov-001 2068 1128)
cppmpas_rg_override(RGOFF mpas842-dbl-rgoff-001 2022 1101)
# RGOFF's switches one at a time (cppmpas-data ci/rgos/README.md): RGOSCU (config_convection_scheme 'off'), RGOSGW
# (config_gwdo_scheme 'off'), RGOSCLD (config_radt_cld_scheme 'off': cld_incidence), RGOSALB (config_sfc_albedo
# false), RGOSSNO (config_sfc_snowalbedo false) and RGOSYSU (config_ysu_pblmix true), every other switch at the
# suite's scheme or its Registry default, on RGOFF's set-up; RGCPOS*: the first five with convection_permitting on
# RGCPOFF's. Releases: mpas842-dbl-rgosa-001 (CU, GW), rgosb-001 (CLD, ALB), rgosc-001 (SNO, YSU), rgcposa-001 ...
# rgcposc-001 the same (no YSU). RGOFF's tests each: steps 0-10, the 24 h forecast and the restart run from 12:00,
# every file. The variables of the forecast's 16 and the restart run's 9 files (counted from the releases): RGOV's
# (2068 1128) and RGCPOV's (2160 1177) with the convection on, RGOFF's (2022 1101) and RGCPOFF's (2094 1140) with it off
set(RGOS_PARTS CU GW CLD ALB SNO YSU)
set(RGOS_REL_CU a)
set(RGOS_REL_GW a)
set(RGOS_REL_CLD b)
set(RGOS_REL_ALB b)
set(RGOS_REL_SNO c)
set(RGOS_REL_YSU c)
set(RGOS_VARS_CU 2022 1101)
set(RGOS_VARS_GW 2068 1128)
set(RGOS_VARS_CLD 2068 1128)
set(RGOS_VARS_ALB 2068 1128)
set(RGOS_VARS_SNO 2068 1128)
set(RGOS_VARS_YSU 2068 1128)
set(RGCPOS_VARS_CU 2094 1140)
set(RGCPOS_VARS_GW 2160 1177)
set(RGCPOS_VARS_CLD 2160 1177)
set(RGCPOS_VARS_ALB 2160 1177)
set(RGCPOS_VARS_SNO 2160 1177)
foreach(_p IN LISTS RGOS_PARTS)
  cppmpas_rg_override(RGOS${_p} mpas842-dbl-rgos${RGOS_REL_${_p}}-001 ${RGOS_VARS_${_p}})
  if(NOT _p STREQUAL "YSU")
    cppmpas_rg_override(RGCPOS${_p} mpas842-dbl-rgcpos${RGOS_REL_${_p}}-001 ${RGCPOS_VARS_${_p}}
      SCALARS qv,qc,qr,qi,qs,qg,ni,nr THOMPSON STEPVARS 187)
  endif()
endforeach()
# RGKF (mpas842-dbl-rgkf-001, cppmpas-data ci/rgkf): Kain-Fritsch convection (config_convection_scheme =
# 'cu_kain_fritsch' with mesoscale_reference; physics/cu_kf.hpp) on x1.10242 with MPAS's generated default namelist
# and streams for 24 h. The tests: steps 0-10, the 24 h forecast with the package's streams (history every 6 h, diag
# every 3 h, restarts at 12:00 and 24:00) and the restart run from the 12:00 checkpoint to 24:00 (history and diag
# every 3 h, the checkpoint at 24:00: nca, w0avg, cubot, cutop, rqrcuten and rqscuten carried across), every file of
# the reference's forecast/ and restart/ directories with restart_timestamp; both long runs have the label long.
set(REF_RGKF ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgkf-001/RGKF)
add_test(NAME namelist_copy_RGKF COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGKF/steps/namelist.atmosphere' '${REF_RGKF}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGKF/forecast/namelist.atmosphere' '${REF_RGKF}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGKF/restart/namelist.atmosphere' '${REF_RGKF}/restart/namelist.atmosphere'")
add_test(NAME dycore_run_RGKF COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGKF' && mkdir -p '${W}/dycore_RGKF' && '${EXE}' run '${REF_RGKF}/init/x1.10242.init.nc' '${W}/dycore_RGKF' --namelist '${REF_RGKF}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGKF PROPERTIES FIXTURES_SETUP dycore_RGKF TIMEOUT 3600)
add_test(NAME dycore_RGKF_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGKF}/steps
  ${W}/dycore_RGKF ${W}/dycore_RGKF_compare.json 165)
set_tests_properties(dycore_RGKF_steps PROPERTIES FIXTURES_REQUIRED dycore_RGKF)
set(RGKF_FILES restart.2026-10-12_12.00.00 restart.2026-10-13_00.00.00 history.2026-10-13_00.00.00
  diag.2026-10-13_00.00.00)
set(RGKF_RESTART_FILES restart.2026-10-13_00.00.00)
foreach(h 00 06 12 18)
  list(APPEND RGKF_FILES history.2026-10-12_${h}.00.00)
endforeach()
foreach(h 00 03 06 09 12 15 18 21)
  list(APPEND RGKF_FILES diag.2026-10-12_${h}.00.00)
endforeach()
foreach(h 2026-10-12_15 2026-10-12_18 2026-10-12_21 2026-10-13_00)
  list(APPEND RGKF_RESTART_FILES history.${h}.00.00 diag.${h}.00.00)
endforeach()
add_test(NAME dycore_run_RGKF_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGKF_streams' && mkdir -p '${W}/dycore_RGKF_streams' && '${EXE}' run '${REF_RGKF}/init/x1.10242.init.nc' '${W}/dycore_RGKF_streams' --namelist '${REF_RGKF}/forecast/namelist.atmosphere' --streams '${REF_RGKF}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGKF_streams PROPERTIES FIXTURES_SETUP dycore_RGKF_streams TIMEOUT 7200 LABELS long)
foreach(file IN LISTS RGKF_FILES)
  add_test(NAME dycore_RGKF_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGKF}/forecast/${file}.nc ${W}/dycore_RGKF_streams/${file}.nc)
  set_tests_properties(dycore_RGKF_streams_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGKF_streams LABELS long)
endforeach()
add_test(NAME dycore_RGKF_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGKF}/forecast ${W}/dycore_RGKF_streams ${W}/dycore_RGKF_streams.json 16 2074)
set_tests_properties(dycore_RGKF_streams_all PROPERTIES FIXTURES_REQUIRED dycore_RGKF_streams LABELS long)
add_test(NAME dycore_run_RGKF_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGKF_restart' && mkdir -p '${W}/dycore_RGKF_restart' && '${EXE}' run '${REF_RGKF}/forecast/restart.2026-10-12_12.00.00.nc' '${W}/dycore_RGKF_restart' --namelist '${REF_RGKF}/restart/namelist.atmosphere' --streams '${REF_RGKF}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_RGKF_restart PROPERTIES FIXTURES_SETUP dycore_RGKF_restart TIMEOUT 3600 LABELS long)
foreach(file IN LISTS RGKF_RESTART_FILES)
  add_test(NAME dycore_RGKF_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGKF}/restart/${file}.nc ${W}/dycore_RGKF_restart/${file}.nc)
  set_tests_properties(dycore_RGKF_restart_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGKF_restart LABELS long)
endforeach()
add_test(NAME dycore_RGKF_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGKF}/restart ${W}/dycore_RGKF_restart ${W}/dycore_RGKF_restart.json 9 1131)
set_tests_properties(dycore_RGKF_restart_all PROPERTIES FIXTURES_REQUIRED dycore_RGKF_restart LABELS long)
# RGKFSND (mpas842-dbl-rgkfsnd-001, cppmpas-data ci/rgkfsnd; label "long"): RGKF's forecast with RGSND's
# config_sounding_interval = '01:00:00' and eleven stations: the 16 stream files as RGKF's, and the 275 sounding
# files byte for byte (the soundings with a single scheme change of mesoscale_reference)
set(REF_RGKFSND ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgkfsnd-001/RGKFSND)
add_test(NAME dycore_run_long_RGKFSND COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGKFSND' && mkdir -p '${W}/dycore_long_RGKFSND' && '${EXE}' run '${REF_RGKFSND}/init/x1.10242.init.nc' '${W}/dycore_long_RGKFSND' --namelist '${REF_RGKFSND}/forecast/namelist.atmosphere' --streams '${REF_RGKFSND}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(dycore_run_long_RGKFSND PROPERTIES FIXTURES_SETUP dycore_long_RGKFSND LABELS long TIMEOUT 7200)
foreach(file IN LISTS RGKF_FILES)
  add_test(NAME dycore_RGKFSND_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGKFSND}/forecast/${file}.nc ${W}/dycore_long_RGKFSND/${file}.nc)
  set_tests_properties(dycore_RGKFSND_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGKFSND LABELS long)
endforeach()
add_test(NAME dycore_RGKFSND_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGKFSND}/forecast ${W}/dycore_long_RGKFSND ${W}/dycore_long_RGKFSND.json 16 2074)
set_tests_properties(dycore_RGKFSND_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGKFSND LABELS long)
add_test(NAME dycore_RGKFSND_soundings COMMAND ${PY} ${T}/compare_soundings.py ${REF_RGKFSND}/forecast
  ${W}/dycore_long_RGKFSND 275)
set_tests_properties(dycore_RGKFSND_soundings PROPERTIES FIXTURES_REQUIRED dycore_long_RGKFSND LABELS long)
# RGNMP (mpas842-dbl-rgnmp-001, cppmpas-data ci/rgnmp): mesoscale_reference with config_lsm_scheme = 'sf_noahmp' (the
# Registry defaults of the config_noahmp_iopt_* options) on RGOV's set-up (physics/mpas_atmphys_driver_lsm_noahmp.hpp)
cppmpas_rg_override(RGNMP mpas842-dbl-rgnmp-001 2198 1193)
# the attributes of a pool field a restart run reads: MPAS reads the values of the field's Registry attributes from
# the file (mpas_io_streams.F:4346-4360; a real one, _FillValue, with mpas_io.F:4653-4800) and writes them back
# (:4329-4344). RGNMP's restart run from 12:00 for two steps (24 min, the checkpoint at 12:24) on a copy of the 12:00
# checkpoint whose tvxy has the _FillValue -9998 (the Registry's -9999, Registry_noahmp.xml:224): the 12:24
# checkpoint's tvxy has the copy's attributes (tests/pool_atts.py)
set(_d ${W}/dycore_RGNMP_restart_fillvalue)
set(_r ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgnmp-001/RGNMP)
add_test(NAME dycore_RGNMP_restart_fillvalue COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${_d}' && mkdir -p '${_d}/out' && { cp '${_r}/restart/'stream_list.* '${_d}/' 2> /dev/null || true; } && sed '/name=\"restart\"/,/>/s/output_interval=\"[^\"]*\"/output_interval=\"00:24:00\"/' '${_r}/restart/streams.atmosphere' > '${_d}/streams.atmosphere' && grep -q 'output_interval=\"00:24:00\"' '${_d}/streams.atmosphere' && sed \"s/config_run_duration = .*/config_run_duration = '0_00:24:00'/\" '${_r}/restart/namelist.atmosphere' > '${_d}/namelist.atmosphere' && grep -q \"config_run_duration = '0_00:24:00'\" '${_d}/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/pool_atts.py' edit '${_r}/forecast/restart.2026-10-12_12.00.00.nc' '${_d}/restart.2026-10-12_12.00.00.nc' tvxy _FillValue -9998 && '${EXE}' run '${_d}/restart.2026-10-12_12.00.00.nc' '${_d}/out' --namelist '${_d}/namelist.atmosphere' --streams '${_d}/streams.atmosphere' --every 0 --scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && ${Python3_EXECUTABLE} -I '${T}/pool_atts.py' check '${_d}/restart.2026-10-12_12.00.00.nc' '${_d}/out/restart.2026-10-12_12.24.00.nc' tvxy")
set_tests_properties(dycore_RGNMP_restart_fillvalue PROPERTIES FIXTURES_REQUIRED work_dir TIMEOUT 1800)
# RGURB (mpas842-dbl-rgurb-001, cppmpas-data ci/rgurb): RGNMP's change with config_urban_physics = true on x1.40962
# (RGDEF's package, RG120's init; six urban cells): Noah-MP's urban cells with NATURAL's vegetation tables and the
# vegetated initial state (physics/mpas_atmphys_driver_lsm_noahmp.hpp); steps 0-10, the 24 h forecast and the restart
# run from 12:00, every file
cppmpas_rg_override(RGURB mpas842-dbl-rgurb-001 2198 1193 INIT x1.40962.init.nc TIMEOUT 14400)
# RGNMA ... RGNMH (cppmpas-data ci/rgnm/README.md; two cases per release: mpas842-dbl-rgnmab-001 holds RGNMA and RGNMB,
# rgnmcd-001 RGNMC and RGNMD, rgnmef-001 RGNME and RGNMF, rgnmgh-001 RGNMG and RGNMH): RGNMP's set-up with the other
# config_noahmp_iopt_* values MPAS runs, several per case (every dveg 1-9, crs 2, btr 2-3, runsrf 1-7, runsub 1-4 and
# 6-8, sfc 2, frz 2, inf 2, rad 1-2, alb 2, snf 2-5, tksno 2-5, tbot 1, stc 2-3, gla 2, rsf 1-3, soil 2-3), each with
# RGNMP's tests (steps 0-10, the 24 h forecast and the restart run from 12:00, every file)
set(RGNM_CASES RGNMA RGNMB RGNMC RGNMD RGNME RGNMF RGNMG RGNMH)
set(RGNM_TAG_RGNMA mpas842-dbl-rgnmab-001)
set(RGNM_TAG_RGNMB mpas842-dbl-rgnmab-001)
set(RGNM_TAG_RGNMC mpas842-dbl-rgnmcd-001)
set(RGNM_TAG_RGNMD mpas842-dbl-rgnmcd-001)
set(RGNM_TAG_RGNME mpas842-dbl-rgnmef-001)
set(RGNM_TAG_RGNMF mpas842-dbl-rgnmef-001)
set(RGNM_TAG_RGNMG mpas842-dbl-rgnmgh-001)
set(RGNM_TAG_RGNMH mpas842-dbl-rgnmgh-001)
foreach(_c IN LISTS RGNM_CASES)
  cppmpas_rg_override(${_c} ${RGNM_TAG_${_c}} 2198 1193)
endforeach()
# RGCFT (mpas842-dbl-rgcft-001, cppmpas-data ci/rgcft): mesoscale_reference with config_radt_cld_scheme =
# 'cld_fraction_thompson' (physics/mp_thompson_cldfra3.hpp); RGSFC (mpas842-dbl-rgsfc-001, ci/rgsfc): with
# config_sfclayer_scheme = 'sf_monin_obukhov' (physics/sf_sfclay.hpp). Both on RGOV's set-up.
cppmpas_rg_override(RGCFT mpas842-dbl-rgcft-001 2068 1128)
cppmpas_rg_override(RGSFC mpas842-dbl-rgsfc-001 2068 1128)
# RGTDK (mpas842-dbl-rgtdk-001, cppmpas-data ci/rgtdk): mesoscale_reference with config_convection_scheme =
# 'cu_tiedtke' (the original Tiedtke, physics/cu_tiedtke.hpp) on RGOV's set-up; the restart run's first step has
# initflag = 0 (qvften and qvpblten read)
cppmpas_rg_override(RGTDK mpas842-dbl-rgtdk-001 2068 1128)
# RGTHA (mpas842-dbl-rgtha-001, cppmpas-data ci/rgtha): mesoscale_reference with config_microp_scheme =
# 'mp_thompson_aerosols' (physics/mp_thompson.hpp aero, ra_rrtmg_sw_aerosols.hpp) on RGOV's set-up: the scalars ni, nr,
# nc, nifa, nwfa after the moist group, the reference run's Thompson tables (RGTHA/tables), CCN_ACTIVATE_DATA from
# the build's tables; RG's init has no aerosols, so the model sets MPAS's exponential profiles
cppmpas_rg_override(RGTHA mpas842-dbl-rgtha-001 2121 1162 SCALARS qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa
  THOMPSON STEPVARS 220)
# RGTHAG (mpas842-dbl-rgthag-001, cppmpas-data ci/rgtha "RGTHAG"): RGTHA with an init made with NCAR's GOCART aerosol
# climatology (QNWFA_QNIFA_SIGMA_MONTHLY.dat): nwfa and nifa of the init are non-zero, so the model keeps them (the
# "climatological GOCART data" branch of init_thompson_aerosols_forMPAS, mpas_atmphys_init_microphysics.F:169-230)
# and nwfa2d comes from their lowest level
cppmpas_rg_override(RGTHAG mpas842-dbl-rgthag-001 2121 1162 SCALARS qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa
  THOMPSON STEPVARS 220)
# RGRE (mpas842-dbl-rgre-001, cppmpas-data ci/rgre): mesoscale_reference with config_microp_re = true on RGOV's set-up:
# WSM6's mp_wsm6_effectRad_run (physics/module_mp_wsm6.cpp) gives re_cloud / re_ice / re_snow, which RRTMG LW and SW
# read (has_reqc = has_reqi = has_reqs = 1, inflg = iceflg = 5, physics/module_ra_rrtmg.cpp); the restart carries them
cppmpas_rg_override(RGRE mpas842-dbl-rgre-001 2068 1128)
# RGCAM (mpas842-dbl-rgcam-001, cppmpas-data ci/rgcam): mesoscale_reference with config_radt_lw_scheme = 'cam_lw' and
# config_radt_sw_scheme = 'cam_sw' (physics/mpas_atmphys_radiation_cam.hpp) on RG24's set-up (radiation every 30 min,
# history every 3 h), the restart written at 12:00 and 24:00 and the restart run from 12:00 to 24:00: the CAM
# absorptivities are recomputed at the restart (not in the restart stream). CAM_ABS_DATA.DBL and CAM_AEROPT_DATA.DBL
# come from the build's tables (--tables).
cppmpas_rg_override(RGCAM mpas842-dbl-rgcam-001 2464 1128 HISTORY_3H)
# CAM with a step one day or more after the start (xtime_s modulo one day: abstot / absnxt / emstot zeroed again,
# RL:549-570, RS:651-674): RGCAMYE's 49 h forecast (mpas842-dbl-rgcamye-001, below) at 24:00 and 48:00, where the
# 06:00:00 CAM alarm recomputes them on the same step (the zeroing itself does not reach the output; the hour angle's
# xtime modulo one day is the same for a dt of whole minutes)
# RGIAU (mpas842-dbl-rgiau-001, cppmpas-data ci/rgiau): RG's mesoscale_reference package with config_IAU_option = 'on'
# and the default 6 h window (core_atmosphere/atm_iau.hpp). The increment file is the reference's
# iau/x1.10242.AmB.2026-10-12_00.00.00.nc (0.25 times the difference of the 06 UTC and 00 UTC initial states);
# iau_links_RGIAU links it under the names the runs read: the start time and, for the restart run, the restart time
# 03:10 (the 'iau' stream's file is named after the clock's time when atm_core_init reads it). The tests: steps 0-10
# (inside the window), the 12 h forecast (history and diag every 3 h, the restart every 3:10) and the restart run from
# the 03:10 checkpoint to 12:00, where the step counter starts again at 1 and the increments are added for another
# 6 h (history and diag at 06:10 and 09:10, the checkpoint at 12:00); both long runs have the label long.
set(REF_RGIAU ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgiau-001/RGIAU)
set(RGIAU_AMB x1.10242.AmB.2026-10-12_00.00.00.nc)
set(RGIAU_LINKS ${W}/iau_RGIAU)
set(RGIAU_FORECAST_FILES restart.2026-10-12_03.10.00 restart.2026-10-12_06.20.00 restart.2026-10-12_09.30.00)
foreach(h 00 03 06 09 12)
  list(APPEND RGIAU_FORECAST_FILES history.2026-10-12_${h}.00.00 diag.2026-10-12_${h}.00.00)
endforeach()
set(RGIAU_RESTART_FILES restart.2026-10-12_12.00.00 history.2026-10-12_06.10.00 diag.2026-10-12_06.10.00
  history.2026-10-12_09.10.00 diag.2026-10-12_09.10.00)
# variables of the forecast's and the restart run's files (mpas_compare.py's count over each directory)
set(RGIAU_FORECAST_VARS 1928)
set(RGIAU_RESTART_VARS 712)
add_test(NAME namelist_copy_RGIAU COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGIAU/steps/namelist.atmosphere' '${REF_RGIAU}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGIAU/forecast/namelist.atmosphere' '${REF_RGIAU}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGIAU/restart/namelist.atmosphere' '${REF_RGIAU}/restart/namelist.atmosphere'")
add_test(NAME iau_links_RGIAU COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${RGIAU_LINKS}' && mkdir -p '${RGIAU_LINKS}' && test -f '${REF_RGIAU}/iau/${RGIAU_AMB}' && ln -s '${REF_RGIAU}/iau/${RGIAU_AMB}' '${RGIAU_LINKS}/${RGIAU_AMB}' && ln -s '${REF_RGIAU}/iau/${RGIAU_AMB}' '${RGIAU_LINKS}/x1.10242.AmB.2026-10-12_03.10.00.nc'")
set_tests_properties(iau_links_RGIAU PROPERTIES FIXTURES_SETUP iau_RGIAU FIXTURES_REQUIRED work_dir)
set(RGIAU_OPTS "--scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --iau-dir '${RGIAU_LINKS}'")
add_test(NAME dycore_run_RGIAU COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGIAU' && mkdir -p '${W}/dycore_RGIAU' && '${EXE}' run '${REF_RGIAU}/init/x1.10242.init.nc' '${W}/dycore_RGIAU' --namelist '${REF_RGIAU}/steps/namelist.atmosphere' --iau-streams '${REF_RGIAU}/steps/streams.atmosphere' --steps 10 ${RGIAU_OPTS}")
set_tests_properties(dycore_run_RGIAU PROPERTIES FIXTURES_SETUP dycore_RGIAU FIXTURES_REQUIRED iau_RGIAU TIMEOUT 3600)
add_test(NAME dycore_RGIAU_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGIAU}/steps
  ${W}/dycore_RGIAU ${W}/dycore_RGIAU_compare.json 165)
set_tests_properties(dycore_RGIAU_steps PROPERTIES FIXTURES_REQUIRED dycore_RGIAU)
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGIAU}/init/x1.10242.init.nc)
    set(dir forecast)
    set(files ${RGIAU_FORECAST_FILES})
    set(nvars ${RGIAU_FORECAST_VARS})
  else()
    set(input ${REF_RGIAU}/forecast/restart.2026-10-12_03.10.00.nc)
    set(dir restart)
    set(files ${RGIAU_RESTART_FILES})
    set(nvars ${RGIAU_RESTART_VARS})
  endif()
  add_test(NAME dycore_run_RGIAU_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_RGIAU_${phase}' && mkdir -p '${W}/dycore_RGIAU_${phase}' && '${EXE}' run '${input}' '${W}/dycore_RGIAU_${phase}' --namelist '${REF_RGIAU}/${dir}/namelist.atmosphere' --streams '${REF_RGIAU}/${dir}/streams.atmosphere' --every 0 ${RGIAU_OPTS}")
  set_tests_properties(dycore_run_RGIAU_${phase} PROPERTIES FIXTURES_SETUP dycore_RGIAU_${phase}
    FIXTURES_REQUIRED iau_RGIAU TIMEOUT 7200 LABELS long)
  foreach(file IN LISTS files)
    add_test(NAME dycore_RGIAU_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${REF_RGIAU}/${dir}/${file}.nc ${W}/dycore_RGIAU_${phase}/${file}.nc)
    set_tests_properties(dycore_RGIAU_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGIAU_${phase} LABELS long)
  endforeach()
  list(LENGTH files nfiles)
  add_test(NAME dycore_RGIAU_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGIAU}/${dir} ${W}/dycore_RGIAU_${phase} ${W}/dycore_RGIAU_${phase}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_RGIAU_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_RGIAU_${phase} LABELS long)
endforeach()
# the IAU's refusals on RGIAU's run directory: a window other than RGIAU's, a missing increment file (MPAS: 'Error
# reading IAU files', mpas_atm_core.F:228-232) and an increment file with a field missing
foreach(case window nofile nofield)
  set(nml "'${REF_RGIAU}/steps/namelist.atmosphere'")
  set(dir "'${RGIAU_LINKS}'")
  set(prep "true")
  if(case STREQUAL "window")
    set(text "config_IAU_window_length_s")
    set(prep "sed -e 's/config_IAU_window_length_s = 21600./config_IAU_window_length_s = 10800./' ${nml} > '${W}/err_RGIAU_window/namelist.atmosphere'")
    set(nml "'${W}/err_RGIAU_window/namelist.atmosphere'")
  elseif(case STREQUAL "nofile")
    set(text "${RGIAU_AMB}")
    set(dir "'${W}/err_RGIAU_nofile'")
  else()
    set(text "lacks qg_amb")
    set(prep "${Python3_EXECUTABLE} -I '${T}/iau_drop_field.py' '${REF_RGIAU}/iau/${RGIAU_AMB}' '${W}/err_RGIAU_nofield/${RGIAU_AMB}' qg_amb")
    set(dir "'${W}/err_RGIAU_nofield'")
  endif()
  add_test(NAME err_RGIAU_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/err_RGIAU_${case}' && mkdir -p '${W}/err_RGIAU_${case}/out' && ${prep} && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"${text}\" '${EXE}' run '${REF_RGIAU}/init/x1.10242.init.nc' '${W}/err_RGIAU_${case}/out' --namelist ${nml} --iau-streams '${REF_RGIAU}/steps/streams.atmosphere' --iau-dir ${dir} --scalars qv,qc,qr,qi,qs,qg --steps 1 --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(err_RGIAU_${case} PROPERTIES FIXTURES_REQUIRED iau_RGIAU TIMEOUT 600)
endforeach()

# RGCPRE (mpas842-dbl-rgcpre-001, cppmpas-data ci/rgcpre): RGCP24 with config_microp_re = true: Thompson's
# calc_effectRad (physics/mp_thompson.hpp) after each substep and the radii in RRTMG. Steps 0-10 of the steps run and
# (label long) the 24 h forecast as the reference made it: history and diag every 3 h, the restart at 12:10. The
# Thompson tables are the reference trial's (RGCPRE/tables); its restart run is RGCPRRE's (below).
set(REF_RGCPRE ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpre-001/RGCPRE)
add_test(NAME namelist_copy_RGCPRE COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPRE/steps/namelist.atmosphere' '${REF_RGCPRE}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPRE/forecast/namelist.atmosphere' '${REF_RGCPRE}/forecast/namelist.atmosphere'")
add_test(NAME dycore_run_RGCPRE COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCPRE' && mkdir -p '${W}/dycore_RGCPRE' && '${EXE}' run '${REF_RGCPRE}/init/x1.10242.init.nc' '${W}/dycore_RGCPRE' --namelist '${REF_RGCPRE}/steps/namelist.atmosphere' --scalars ${RGCP_SCALARS} --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPRE}/tables'")
set_tests_properties(dycore_run_RGCPRE PROPERTIES FIXTURES_SETUP dycore_RGCPRE TIMEOUT 3600)
add_test(NAME dycore_RGCPRE_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGCPRE}/steps
  ${W}/dycore_RGCPRE ${W}/dycore_RGCPRE_compare.json 187)
set_tests_properties(dycore_RGCPRE_steps PROPERTIES FIXTURES_REQUIRED dycore_RGCPRE)
add_test(NAME dycore_run_long_RGCPRE COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGCPRE' && mkdir -p '${W}/dycore_long_RGCPRE' && '${EXE}' run '${REF_RGCPRE}/init/x1.10242.init.nc' '${W}/dycore_long_RGCPRE' --namelist '${REF_RGCPRE}/forecast/namelist.atmosphere' --streams '${REF_RGCPRE}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPRE}/tables'")
set_tests_properties(dycore_run_long_RGCPRE PROPERTIES FIXTURES_SETUP dycore_long_RGCPRE LABELS long TIMEOUT 7200)
set(RGCPRE_STREAM_FILES restart.2026-10-12_12.10.00)
foreach(stamp IN LISTS RG24_STREAM_STAMPS)
  list(APPEND RGCPRE_STREAM_FILES history.${stamp} diag.${stamp})
endforeach()
foreach(file IN LISTS RGCPRE_STREAM_FILES)
  add_test(NAME dycore_RGCPRE_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPRE}/forecast/${file}.nc ${W}/dycore_long_RGCPRE/${file}.nc)
  set_tests_properties(dycore_RGCPRE_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPRE LABELS long)
endforeach()
add_test(NAME dycore_RGCPRE_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPRE}/forecast ${W}/dycore_long_RGCPRE ${W}/dycore_long_RGCPRE.json 19 2227)
set_tests_properties(dycore_RGCPRE_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPRE LABELS long)
# RGCPRRE (mpas842-dbl-rgcprre-001, cppmpas-data ci/rgcpre; label "long"): the restart of RGCPRE as RGCPR is RGCP24's:
# RGCPRE's forecast (the same as rgcpre-001's, restart_recipe_RGCPRRE, its 12:10 checkpoint too) restarted from its
# 12:10 checkpoint to 24:00 (71 steps) with config_microp_re = true and the trial's Thompson tables: the checkpoint's
# re_cloud / re_ice / re_snow (restart stream, Registry.xml:696-698) go into the first radiation step after the
# restart (RL:416-428, RS:497-509); history and diagnostics every 3 h from the restart (15:10, 18:10, 21:10) and the
# checkpoint at the end (24:00); every file of the reference's restart/ directory, every variable and attribute, and
# restart_timestamp
set(REF_RGCPRRE ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcprre-001/RGCPRRE)
set(RGCPRRE_VARIABLES 967)  # the variables of the 7 files of rgcprre-001 restart/
add_test(NAME restart_recipe_RGCPRRE COMMAND ${PY} ${T}/check_restart_recipe.py
  ${REF_RGCPRE} ${REF_RGCPRRE} ${CMAKE_SOURCE_DIR}/tests/namelists/RGCPRRE_restart/namelist.atmosphere
  forecast/restart.2026-10-12_12.10.00.nc)
set_tests_properties(restart_recipe_RGCPRRE PROPERTIES LABELS long)
add_test(NAME dycore_run_long_RGCPRRE COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGCPRRE' && mkdir -p '${W}/dycore_long_RGCPRRE' && '${EXE}' run '${REF_RGCPRRE}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/dycore_long_RGCPRRE' --namelist '${REF_RGCPRRE}/restart/namelist.atmosphere' --streams '${REF_RGCPRRE}/restart/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPRRE}/tables'")
set_tests_properties(dycore_run_long_RGCPRRE PROPERTIES FIXTURES_SETUP dycore_long_RGCPRRE TIMEOUT 7200 LABELS long)
foreach(file IN LISTS RGR24_STREAM_FILES)
  add_test(NAME dycore_RGCPRRE_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPRRE}/restart/${file}.nc ${W}/dycore_long_RGCPRRE/${file}.nc)
  set_tests_properties(dycore_RGCPRRE_restart_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPRRE LABELS long)
endforeach()
add_test(NAME dycore_RGCPRRE_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPRRE}/restart ${W}/dycore_long_RGCPRRE ${W}/dycore_long_RGCPRRE.json 7 ${RGCPRRE_VARIABLES})
set_tests_properties(dycore_RGCPRRE_restart_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPRRE LABELS long)

# The MYNN options with convection_permitting (cppmpas-data ci/rgmy; physics/bl_mynn.hpp): RGCP24's set-up with
# config_mynn_* sets, steps 0-10 and a 6 h forecast (history and diagnostics every 3 h, the restart at 03:10; the
# history also writes the MYNN fields of diag_physics and the TKE budget). RGMYL: closure 3.0, a 2 h forecast (hourly
# history, the diagnostics at 00:00, the restart at 01:10: MPAS's own 6 h forecast with closure 3.0 stops near 03:00);
# RGMYP: cloudpdf 0, scaleaware 0, dheat_opt 0, mixscalars 0; RGMYM: mixlength 0, stfunc 0; RGMYB: cloudpdf 1,
# mixlength 1, topdown, edmf_mom, edmf_tke, edmf_output, mixqt, the TKE budget; RGMYC: edmf 0, mixclouds 0 (RGMYD,
# edmf_dd, is refused: DDMF_JPL reads an unset value in MPAS, physics/bl_mynn.hpp ddmf_jpl); RGMYT: tkeadvect, with the restart run from 03:10 to 06:00 (history, diagnostics and the checkpoint at
# 06:00); RGMY2: closure 2.0 (mpas842-dbl-rgmy2-001; MPAS takes 2.5's branches). The Thompson tables are each
# reference trial's; the namelist copies in tests/namelists/<case> are the
# references'.
set(RGMY_CASES RGMYL RGMYP RGMYM RGMYB RGMYC RGMYT RGMY2)
set(RGMY_FORECAST_FILES restart.2026-10-12_03.10.00)
foreach(stamp 2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00)
  list(APPEND RGMY_FORECAST_FILES history.${stamp} diag.${stamp})
endforeach()
set(RGMY_RESTART_FILES history.2026-10-12_06.00.00 diag.2026-10-12_06.00.00 restart.2026-10-12_06.00.00)
set(RGMY_FORECAST_VARIABLES 1045)  # the variables of the 7 files of each rgmy*-001 forecast/ (RGMYL: below)
set(RGMY_RESTART_VARIABLES 573)  # the variables of the 3 files of rgmyt-001 restart/
set(RGMYL_FORECAST_FILES diag.2026-10-12_00.00.00 restart.2026-10-12_01.10.00)
foreach(stamp 2026-10-12_00.00.00 2026-10-12_01.00.00 2026-10-12_02.00.00)
  list(APPEND RGMYL_FORECAST_FILES history.${stamp})
endforeach()
set(RGMYL_FORECAST_VARIABLES 827)  # the variables of the 5 files of rgmyl-001 forecast/
foreach(c IN LISTS RGMY_CASES)
  string(TOLOWER ${c} lc)
  set(REF_${c} ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}-001/${c})
  set(ref ${REF_${c}})
  set(opts "--scalars ${RGCP_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${ref}/tables'")
  if(c STREQUAL "RGMYT")
    set(phases forecast restart)
  else()
    set(phases forecast)
  endif()
  set(cmp "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/${c}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere'")
  foreach(phase IN LISTS phases)
    string(APPEND cmp " && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/${c}/${phase}/namelist.atmosphere' '${ref}/${phase}/namelist.atmosphere'")
  endforeach()
  add_test(NAME namelist_copy_${c} COMMAND ${CMAKE_COMMAND} -E env sh -c "${cmp}")
  add_test(NAME dycore_run_${c} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${c}' && mkdir -p '${W}/dycore_${c}' && '${EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/dycore_${c}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${opts}")
  set_tests_properties(dycore_run_${c} PROPERTIES FIXTURES_SETUP dycore_${c} TIMEOUT 3600)
  add_test(NAME dycore_${c}_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${W}/dycore_${c} ${W}/dycore_${c}_compare.json 187)
  set_tests_properties(dycore_${c}_steps PROPERTIES FIXTURES_REQUIRED dycore_${c})
  foreach(phase IN LISTS phases)
    if(phase STREQUAL "forecast" AND c STREQUAL "RGMYL")
      set(input ${ref}/init/x1.10242.init.nc)
      set(files ${RGMYL_FORECAST_FILES})
      set(nvars ${RGMYL_FORECAST_VARIABLES})
    elseif(phase STREQUAL "forecast")
      set(input ${ref}/init/x1.10242.init.nc)
      set(files ${RGMY_FORECAST_FILES})
      set(nvars ${RGMY_FORECAST_VARIABLES})
    else()
      set(input ${ref}/forecast/restart.2026-10-12_03.10.00.nc)
      set(files ${RGMY_RESTART_FILES})
      set(nvars ${RGMY_RESTART_VARIABLES})
    endif()
    set(d ${W}/dycore_long_${c}_${phase})
    add_test(NAME dycore_run_long_${c}_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${d}' && mkdir -p '${d}' && '${EXE}' run '${input}' '${d}' --namelist '${ref}/${phase}/namelist.atmosphere' --streams '${ref}/${phase}/streams.atmosphere' --every 0 ${opts}")
    set_tests_properties(dycore_run_long_${c}_${phase} PROPERTIES FIXTURES_SETUP dycore_long_${c}_${phase}
      TIMEOUT 7200 LABELS long)
    foreach(file IN LISTS files)
      add_test(NAME dycore_${c}_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE} ${ref}/${phase}/${file}.nc
        ${d}/${file}.nc)
      set_tests_properties(dycore_${c}_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_${c}_${phase}
        LABELS long)
    endforeach()
    list(LENGTH files nfiles)
    add_test(NAME dycore_${c}_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${phase} ${d} ${d}.json ${nfiles} ${nvars})
    set_tests_properties(dycore_${c}_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_long_${c}_${phase} LABELS long)
  endforeach()
endforeach()

# RGCPTHA (mpas842-dbl-rgcptha-001, cppmpas-data ci/rgtha): RGCP24 with config_microp_scheme = 'mp_thompson_aerosols'
# (the aerosol-aware Thompson scheme with convection_permitting): MYNN mixes nc, nifa and nwfa (physics/bl_mynn.hpp
# mynn_tendencies, BS:3653-3772; MPAS_to_physics PI:402-421, pbl_to_MPAS PB:705-718, physics_get_tend TD:414-422), the
# eleven scalars, MPAS's initial aerosol profiles, the shortwave aerosol optics and the trial's Thompson tables. Steps
# 0-10; (label long) the 24 h forecast as RGCP24's (19 files) and the restart run from its 12:10 checkpoint to 24:00
# as RGCPR's (7 files: nc, nifa, nwfa, nwfa2d, nifa2d and the MYNN state go through the checkpoint). Every file and
# variable of the reference's forecast/ and restart/ directories and restart_timestamp; the namelists in
# tests/namelists/RGCPTHA are the reference's
set(REF_RGCPTHA ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcptha-001/RGCPTHA)
set(RGCPTHA_STEPVARS 220)
set(RGCPTHA_FORECAST_VARIABLES 2262)  # the variables of the 19 files of rgcptha-001 forecast/
set(RGCPTHA_RESTART_VARIABLES 984)  # the variables of the 7 files of rgcptha-001 restart/
set(RGCPTHA_OPTS "--scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPTHA}/tables'")
add_test(NAME namelist_copy_RGCPTHA COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPTHA/steps/namelist.atmosphere' '${REF_RGCPTHA}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPTHA/forecast/namelist.atmosphere' '${REF_RGCPTHA}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPTHA/restart/namelist.atmosphere' '${REF_RGCPTHA}/restart/namelist.atmosphere'")
add_test(NAME dycore_run_RGCPTHA COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCPTHA' && mkdir -p '${W}/dycore_RGCPTHA' && '${EXE}' run '${REF_RGCPTHA}/init/x1.10242.init.nc' '${W}/dycore_RGCPTHA' --namelist '${REF_RGCPTHA}/steps/namelist.atmosphere' --steps 10 ${RGCPTHA_OPTS}")
set_tests_properties(dycore_run_RGCPTHA PROPERTIES FIXTURES_SETUP dycore_RGCPTHA TIMEOUT 3600)
add_test(NAME dycore_RGCPTHA_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGCPTHA}/steps
  ${W}/dycore_RGCPTHA ${W}/dycore_RGCPTHA_compare.json ${RGCPTHA_STEPVARS})
set_tests_properties(dycore_RGCPTHA_steps PROPERTIES FIXTURES_REQUIRED dycore_RGCPTHA)
foreach(phase forecast restart)
  if(phase STREQUAL "forecast")
    set(input ${REF_RGCPTHA}/init/x1.10242.init.nc)
    set(files ${RG24_STREAM_FILES})
    set(nvars ${RGCPTHA_FORECAST_VARIABLES})
  else()
    set(input ${REF_RGCPTHA}/forecast/restart.2026-10-12_12.10.00.nc)
    set(files ${RGR24_STREAM_FILES})
    set(nvars ${RGCPTHA_RESTART_VARIABLES})
  endif()
  add_test(NAME dycore_run_long_RGCPTHA_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_long_RGCPTHA_${phase}' && mkdir -p '${W}/dycore_long_RGCPTHA_${phase}' && '${EXE}' run '${input}' '${W}/dycore_long_RGCPTHA_${phase}' --namelist '${REF_RGCPTHA}/${phase}/namelist.atmosphere' --streams '${REF_RGCPTHA}/${phase}/streams.atmosphere' --every 0 ${RGCPTHA_OPTS}")
  set_tests_properties(dycore_run_long_RGCPTHA_${phase} PROPERTIES FIXTURES_SETUP dycore_long_RGCPTHA_${phase}
    TIMEOUT 7200 LABELS long)
  foreach(file IN LISTS files)
    add_test(NAME dycore_RGCPTHA_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${REF_RGCPTHA}/${phase}/${file}.nc ${W}/dycore_long_RGCPTHA_${phase}/${file}.nc)
    set_tests_properties(dycore_RGCPTHA_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPTHA_${phase}
      LABELS long)
  endforeach()
  list(LENGTH files nfiles)
  add_test(NAME dycore_RGCPTHA_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPTHA}/${phase} ${W}/dycore_long_RGCPTHA_${phase} ${W}/dycore_long_RGCPTHA_${phase}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_RGCPTHA_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCPTHA_${phase} LABELS long)
endforeach()

# The single scheme changes of convection_permitting (cppmpas-data ci/rgcpsc/README.md): RGCP24 (the tables phase,
# steps 0-10, the 24 h forecast with history and diagnostics every 3 h) with one scheme option, and the restart run to
# 24:00. RGCPKF (cu_kain_fritsch, mpas842-dbl-rgcpkf-001), RGCPTDK (cu_tiedtke, -rgcptdk-001), RGCPNTK (cu_ntiedtke,
# -rgcpntk-001), RGCPNMP (sf_noahmp, -rgcpnmp-001), RGCPCFT (cld_fraction_thompson, -rgcpcft-001): the checkpoint at
# 12:10 and the restart run from it to 24:00, as RGCPTHA's (every file of forecast/ and restart/, restart_timestamp).
# RGCPCAM (cam_lw and cam_sw, -rgcpcam-001): RGCAM's restarts at 12:00 and 24:00 and the restart run from 12:00
# (cppmpas_rg_override). The steps against the reference; (label long) the forecast and the restart run. Each run
# reads the reference's Thompson tables; the namelists in tests/namelists/<case> are the reference's
# An optional sixth argument replaces the run options (RGMYNN: WSM6's scalars and MYNN's ni, no Thompson tables)
function(cppmpas_rgcp_single case tag stepvars fvars rvars)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(nml ${CMAKE_SOURCE_DIR}/tests/namelists/${case})
  set(opts "--scalars qv,qc,qr,qi,qs,qg,ni,nr --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${ref}/tables'")
  if(ARGC GREATER 5)
    set(opts "${ARGV5}")
  endif()
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${nml}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${nml}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere' && cmp '${nml}/restart/namelist.atmosphere' '${ref}/restart/namelist.atmosphere'")
  add_test(NAME dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${case}' && mkdir -p '${W}/dycore_${case}' && '${EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${opts}")
  set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 3600)
  add_test(NAME dycore_${case}_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${W}/dycore_${case} ${W}/dycore_${case}_compare.json ${stepvars})
  set_tests_properties(dycore_${case}_steps PROPERTIES FIXTURES_REQUIRED dycore_${case})
  foreach(phase streams restart)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/x1.10242.init.nc)
      set(dir forecast)
      set(files ${RG24_STREAM_FILES})
      set(nvars ${fvars})
    else()
      set(input ${ref}/forecast/restart.2026-10-12_12.10.00.nc)
      set(dir restart)
      set(files ${RGR24_STREAM_FILES})
      set(nvars ${rvars})
    endif()
    add_test(NAME dycore_run_${case}_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/dycore_${case}_${phase}' && mkdir -p '${W}/dycore_${case}_${phase}' && '${EXE}' run '${input}' '${W}/dycore_${case}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --every 0 ${opts}")
    set_tests_properties(dycore_run_${case}_${phase} PROPERTIES FIXTURES_SETUP dycore_${case}_${phase} TIMEOUT 7200
      LABELS long)
    foreach(file IN LISTS files)
      add_test(NAME dycore_${case}_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
        ${ref}/${dir}/${file}.nc ${W}/dycore_${case}_${phase}/${file}.nc)
      set_tests_properties(dycore_${case}_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_${case}_${phase}
        LABELS long)
    endforeach()
    list(LENGTH files nfiles)
    add_test(NAME dycore_${case}_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${W}/dycore_${case}_${phase} ${W}/dycore_${case}_${phase}.json ${nfiles} ${nvars})
    set_tests_properties(dycore_${case}_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_${case}_${phase} LABELS long)
  endforeach()
endfunction()
# RGCPTHAG (mpas842-dbl-rgcpthag-001, cppmpas-data ci/rgtha "RGCPTHAG"): RGCPTHA with RGTHAG's init (NCAR's GOCART
# aerosol climatology): the convection_permitting runs keep the init's nwfa and nifa; the steps, the 24 h forecast and
# the restart from its 12:10 checkpoint (a restart cannot tell its aerosols' origin, so both kinds are verified)
cppmpas_rgcp_single(RGCPTHAG mpas842-dbl-rgcpthag-001 ${RGCPTHA_STEPVARS} ${RGCPTHA_FORECAST_VARIABLES}
  ${RGCPTHA_RESTART_VARIABLES} "--scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/tables'")
# case, release, variables of steps 0-10, of the 19 forecast/ files, of the 7 restart/ files
# (the counts are set once: the GPU tests below use them too)
set(RGCPKF_STEPVARS 187)
set(RGCPKF_FORECAST_VARIABLES 2220)
set(RGCPKF_RESTART_VARIABLES 960)
set(RGCPTDK_STEPVARS 187)
set(RGCPTDK_FORECAST_VARIABLES 2217)
set(RGCPTDK_RESTART_VARIABLES 957)
set(RGCPNTK_STEPVARS 187)
set(RGCPNTK_FORECAST_VARIABLES 2217)
set(RGCPNTK_RESTART_VARIABLES 957)
set(RGCPNMP_STEPVARS 187)
set(RGCPNMP_FORECAST_VARIABLES 2292)
set(RGCPNMP_RESTART_VARIABLES 1032)
set(RGCPCFT_STEPVARS 187)
set(RGCPCFT_FORECAST_VARIABLES 2227)
set(RGCPCFT_RESTART_VARIABLES 967)
set(RGCPCAM_STEPVARS 187)
set(RGCPCAM_FORECAST_VARIABLES 2564)  # 20 files
set(RGCPCAM_RESTART_VARIABLES 1177)  # 9 files
foreach(c KF TDK NTK NMP CFT)
  string(TOLOWER ${c} l)
  cppmpas_rgcp_single(RGCP${c} mpas842-dbl-rgcp${l}-001 ${RGCP${c}_STEPVARS} ${RGCP${c}_FORECAST_VARIABLES}
    ${RGCP${c}_RESTART_VARIABLES})
endforeach()
# RGCPCAM: 20 forecast/ files (the restarts at 12:00 and 24:00, history and diagnostics every 3 h), 9 restart/ files
cppmpas_rg_override(RGCPCAM mpas842-dbl-rgcpcam-001 ${RGCPCAM_FORECAST_VARIABLES} ${RGCPCAM_RESTART_VARIABLES} HISTORY_3H
  THOMPSON SCALARS qv,qc,qr,qi,qs,qg,ni,nr STEPVARS ${RGCPCAM_STEPVARS})

# The PBL / surface-layer pairs no suite runs (cppmpas-data ci/rgpbl/README.md; mpas_atmphys_control.F:292-310), as
# the single scheme changes above (steps 0-10, the 24 h forecast, the restart run from 12:10 to 24:00): RGCPYSU
# (convection_permitting with bl_ysu and sf_monin_obukhov_rev, mpas842-dbl-rgcpysu-001), RGCPYSO (with bl_ysu and
# sf_monin_obukhov, -rgcpyso-001) and RGMYNN (mesoscale_reference with bl_mynn and so sf_mynn, -rgmynn-001: WSM6's
# scalars and MYNN's ni, no Thompson tables)
set(RGCPYSU_STEPVARS 187)
set(RGCPYSU_FORECAST_VARIABLES 2202)
set(RGCPYSU_RESTART_VARIABLES 942)
set(RGCPYSO_STEPVARS 187)
set(RGCPYSO_FORECAST_VARIABLES 2202)
set(RGCPYSO_RESTART_VARIABLES 942)
set(RGMYNN_STEPVARS 176)
set(RGMYNN_FORECAST_VARIABLES 2203)
set(RGMYNN_RESTART_VARIABLES 949)
foreach(c YSU YSO)
  string(TOLOWER ${c} l)
  cppmpas_rgcp_single(RGCP${c} mpas842-dbl-rgcp${l}-001 ${RGCP${c}_STEPVARS} ${RGCP${c}_FORECAST_VARIABLES}
    ${RGCP${c}_RESTART_VARIABLES})
endforeach()
cppmpas_rgcp_single(RGMYNN mpas842-dbl-rgmynn-001 ${RGMYNN_STEPVARS} ${RGMYNN_FORECAST_VARIABLES}
  ${RGMYNN_RESTART_VARIABLES} "--scalars qv,qc,qr,qi,qs,qg,ni --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")

# RGLY (mpas842-dbl-rgly-001, cppmpas-data ci/rgly; label "long"): MPAS's clock in a leap year
# (core/mpas_timekeeping.hpp). RG's package from 2024-02-28_18:00:00: the forecast ends by config_stop_time
# (config_run_duration = 'none', atm_simulation_clock_init mpas_atm_core.F:351-353) at 2024-02-29_18:00:00, across
# February 29, with history and diagnostics every 3 h and the restart at 06:10 on February 29; the restart run takes
# its start time from the forecast's restart_timestamp (config_start_time = 'file', mpas_atm_core.F:329-334; here
# --restart-timestamp names that file) and runs with config_run_duration and the consistent config_stop_time (:341-350)
# into March 1 (the physics' julian day after February 29), history and diagnostics every 3 h, the checkpoint at
# 18:00; every file of the reference's forecast/ and restart/ directories, every variable and attribute, and
# restart_timestamp
set(REF_RGLY ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgly-001/RGLY)
set(RGLY_FORECAST_VARIABLES 2168)  # the variables of the 19 files of rgly-001 forecast/
set(RGLY_RESTART_VARIABLES 1752)  # the variables of the 15 files of rgly-001 restart/
set(RGLY_OPTS "--scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set(RGLY_RUN_FORECAST "'${EXE}' run '${REF_RGLY}/init/x1.10242.init.nc' '${W}/dycore_long_RGLY' --namelist '${REF_RGLY}/forecast/namelist.atmosphere' --streams '${REF_RGLY}/forecast/streams.atmosphere' ${RGLY_OPTS}")
set(RGLY_RUN_RESTART "'${EXE}' run '${REF_RGLY}/forecast/restart.2024-02-29_06.10.00.nc' '${W}/dycore_long_RGLY_restart' --namelist '${REF_RGLY}/restart/namelist.atmosphere' --streams '${REF_RGLY}/restart/streams.atmosphere' --restart-timestamp '${REF_RGLY}/forecast/restart_timestamp' ${RGLY_OPTS}")
set(RGLY_FORECAST_FILES restart.2024-02-29_06.10.00)
foreach(stamp 2024-02-28_18.00.00 2024-02-28_21.00.00 2024-02-29_00.00.00 2024-02-29_03.00.00 2024-02-29_06.00.00
              2024-02-29_09.00.00 2024-02-29_12.00.00 2024-02-29_15.00.00 2024-02-29_18.00.00)
  list(APPEND RGLY_FORECAST_FILES history.${stamp} diag.${stamp})
endforeach()
set(RGLY_RESTART_FILES restart.2024-02-29_18.00.00)
foreach(stamp 2024-02-29_09.10.00 2024-02-29_12.10.00 2024-02-29_15.10.00 2024-02-29_18.10.00 2024-02-29_21.10.00
              2024-03-01_00.10.00 2024-03-01_03.10.00)
  list(APPEND RGLY_RESTART_FILES history.${stamp} diag.${stamp})
endforeach()
add_test(NAME namelist_copy_RGLY COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGLY/forecast/namelist.atmosphere' '${REF_RGLY}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGLY/restart/namelist.atmosphere' '${REF_RGLY}/restart/namelist.atmosphere'")
set_tests_properties(namelist_copy_RGLY PROPERTIES LABELS long)
add_test(NAME dycore_run_long_RGLY COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGLY' && mkdir -p '${W}/dycore_long_RGLY' && ${RGLY_RUN_FORECAST}")
set_tests_properties(dycore_run_long_RGLY PROPERTIES FIXTURES_SETUP dycore_long_RGLY LABELS long TIMEOUT 7200)
add_test(NAME dycore_run_long_RGLY_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGLY_restart' && mkdir -p '${W}/dycore_long_RGLY_restart' && ${RGLY_RUN_RESTART}")
set_tests_properties(dycore_run_long_RGLY_restart PROPERTIES FIXTURES_SETUP dycore_long_RGLY_restart LABELS long
  TIMEOUT 7200)
foreach(phase forecast restart)
  string(TOUPPER ${phase} PHASE)
  set(dir dycore_long_RGLY)
  set(name dycore_RGLY)
  if(phase STREQUAL "restart")
    set(dir dycore_long_RGLY_restart)
    set(name dycore_RGLY_restart)
  endif()
  foreach(file IN LISTS RGLY_${PHASE}_FILES)
    add_test(NAME ${name}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE} ${REF_RGLY}/${phase}/${file}.nc ${W}/${dir}/${file}.nc)
    set_tests_properties(${name}_${file} PROPERTIES FIXTURES_REQUIRED ${dir} LABELS long)
  endforeach()
  list(LENGTH RGLY_${PHASE}_FILES nfiles)
  add_test(NAME ${name}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGLY}/${phase} ${W}/${dir} ${W}/${dir}.json ${nfiles} ${RGLY_${PHASE}_VARIABLES})
  set_tests_properties(${name}_all PROPERTIES FIXTURES_REQUIRED ${dir} LABELS long)
endforeach()
# the clock's refusals on RGLY's namelists (mpas_atm_core.F:338-357), before any step: a stop time that disagrees
# with the duration (MPAS warns and keeps the duration), one not after the start or not a whole number of steps after
# it, neither a duration nor a stop time (MPAS's error), a stop time in a run without --streams, --restart-timestamp
# without config_start_time = 'file'; and config_start_time = 'file' reading restart_timestamp from the namelist's
# directory by default (a time the checkpoint does not hold, so the restart reader refuses it)
function(cppmpas_clock_error name text namelist sed)
  add_test(NAME err_clock_${name} COMMAND ${PY} ${T}/expect_error.py "${text}" sh -c
    "mkdir -p '${W}/clock_${name}' && sed ${sed} '${namelist}' > '${W}/clock_${name}/namelist.atmosphere' && ${ARGN}")
  set_tests_properties(err_clock_${name} PROPERTIES LABELS long)
endfunction()
set(RGLY_ERR_FORECAST "'${EXE}' run '${REF_RGLY}/init/x1.10242.init.nc' '${W}/clock_out' --namelist")
set(RGLY_ERR_RESTART "'${EXE}' run '${REF_RGLY}/forecast/restart.2024-02-29_06.10.00.nc' '${W}/clock_out' --namelist")
cppmpas_clock_error(inconsistent "config_run_duration and config_stop_time are inconsistent"
  ${REF_RGLY}/restart/namelist.atmosphere "-e s/2024-03-01_03:10:00/2024-03-01_03:20:00/"
  "mkdir -p '${W}/clock_out' && ${RGLY_ERR_RESTART} '${W}/clock_inconsistent/namelist.atmosphere' --streams '${REF_RGLY}/restart/streams.atmosphere' --restart-timestamp '${REF_RGLY}/forecast/restart_timestamp' ${RGLY_OPTS}")
cppmpas_clock_error(stop_at_start "config_stop_time is not after the start time"
  ${REF_RGLY}/forecast/namelist.atmosphere "-e s/2024-02-29_18:00:00/2024-02-28_18:00:00/"
  "mkdir -p '${W}/clock_out' && ${RGLY_ERR_FORECAST} '${W}/clock_stop_at_start/namelist.atmosphere' --streams '${REF_RGLY}/forecast/streams.atmosphere' ${RGLY_OPTS}")
cppmpas_clock_error(stop_steps "config_stop_time is not a whole number of time steps after the start"
  ${REF_RGLY}/forecast/namelist.atmosphere "-e s/2024-02-29_18:00:00/2024-02-29_18:05:00/"
  "mkdir -p '${W}/clock_out' && ${RGLY_ERR_FORECAST} '${W}/clock_stop_steps/namelist.atmosphere' --streams '${REF_RGLY}/forecast/streams.atmosphere' ${RGLY_OPTS}")
cppmpas_clock_error(neither "Neither config_run_duration nor config_stop_time were specified."
  ${REF_RGLY}/forecast/namelist.atmosphere "-e /config_stop_time/d"
  "mkdir -p '${W}/clock_out' && ${RGLY_ERR_FORECAST} '${W}/clock_neither/namelist.atmosphere' --streams '${REF_RGLY}/forecast/streams.atmosphere' ${RGLY_OPTS}")
cppmpas_clock_error(stop_without_streams "config_stop_time without --streams has no verified port"
  ${REF_RGLY}/forecast/namelist.atmosphere "-e s/x/x/"
  "mkdir -p '${W}/clock_out' && ${RGLY_ERR_FORECAST} '${W}/clock_stop_without_streams/namelist.atmosphere' --steps 1 ${RGLY_OPTS}")
cppmpas_clock_error(option_without_file "--restart-timestamp goes with config_start_time = 'file'"
  ${REF_RGLY}/forecast/namelist.atmosphere "-e s/x/x/"
  "mkdir -p '${W}/clock_out' && ${RGLY_ERR_FORECAST} '${W}/clock_option_without_file/namelist.atmosphere' --streams '${REF_RGLY}/forecast/streams.atmosphere' --restart-timestamp '${REF_RGLY}/forecast/restart_timestamp' ${RGLY_OPTS}")
cppmpas_clock_error(file_default_dir "does not contain the time 2024-02-29_06:20:00"
  ${REF_RGLY}/restart/namelist.atmosphere "-e s/x/x/"
  "echo ' 2024-02-29_06:20:00' > '${W}/clock_file_default_dir/restart_timestamp' && mkdir -p '${W}/clock_out' && ${RGLY_ERR_RESTART} '${W}/clock_file_default_dir/namelist.atmosphere' --streams '${REF_RGLY}/restart/streams.atmosphere' ${RGLY_OPTS}")

# RGCPOV (mpas842-dbl-rgcpov-001, cppmpas-data ci/rgcpov) and RGCPOFF (mpas842-dbl-rgcpoff-001, ci/rgcpoff): RGOV's
# cadences and buckets and RGOFF's schemes off and table albedos (without config_ysu_pblmix, which only YSU reads)
# with convection_permitting: Grell-Freitas when l_conv rings, MYNN with dt_pbl, Thompson's rainnc bucket
# (precip_to_MPAS, DRV:625-629), the reference run's Thompson tables
cppmpas_rg_override(RGCPOV mpas842-dbl-rgcpov-001 2160 1177 SCALARS qv,qc,qr,qi,qs,qg,ni,nr THOMPSON
  STEPVARS 187)
cppmpas_rg_override(RGCPOFF mpas842-dbl-rgcpoff-001 2094 1140 SCALARS qv,qc,qr,qi,qs,qg,ni,nr THOMPSON
  STEPVARS 187)
# RGOV's cadences one part at a time (cppmpas-data ci/rgcd/README.md): RGCDLW (config_radtlw_interval '01:00:00'),
# RGCDRAD (with config_radtsw_interval '00:20:00'), RGCDCU (config_conv_interval '00:30:00'), RGCDPBL
# (config_pbl_interval '00:24:00') and RGCDBS (config_bucket_update '00:50:00' with RGOV's sizes 2.0, 2.0, 5.0e6),
# every other option of RGOV's set at its Registry default (phys::cadence_set), on RGOV's set-up; RGCPCD*: the same
# with convection_permitting. No RGCDSW (the SW interval alone): MPAS stops at its first LW step without SW. No RGCDBK
# (the bucket alarm with the Registry sizes): no bucket fills in its runs, so they do not verify the alarm; refused
# (err_rgcdbk, err_rgcpcdbk; INT121 review). Its references stay in rgcdc-001 / rgcpcdc-001. Releases: mpas842-dbl-rgcda-001 (LW), rgcdb-001 (RAD, CU), rgcdc-001 (PBL, BK), rgcdd-001 (BS), rgcpcda-001 ...
# rgcpcdd-001 the same. RGOV's tests each: steps 0-10, the 24 h forecast and the restart run from 12:00, every file
set(RGCD_PARTS LW RAD CU PBL BS)
set(RGCD_REL_LW a)
set(RGCD_REL_RAD b)
set(RGCD_REL_CU b)
set(RGCD_REL_PBL c)
set(RGCD_REL_BS d)
# the variables of the forecast's 16 and the restart run's 9 files (RGOV's and RGCPOV's: the same streams)
set(RGCD_VARS_LW 2068 1128)
set(RGCD_VARS_RAD 2068 1128)
set(RGCD_VARS_CU 2068 1128)
set(RGCD_VARS_PBL 2068 1128)
set(RGCD_VARS_BS 2068 1128)
set(RGCPCD_VARS_LW 2160 1177)
set(RGCPCD_VARS_RAD 2160 1177)
set(RGCPCD_VARS_CU 2160 1177)
set(RGCPCD_VARS_PBL 2160 1177)
set(RGCPCD_VARS_BS 2160 1177)
foreach(_p IN LISTS RGCD_PARTS)
  cppmpas_rg_override(RGCD${_p} mpas842-dbl-rgcd${RGCD_REL_${_p}}-001 ${RGCD_VARS_${_p}})
  cppmpas_rg_override(RGCPCD${_p} mpas842-dbl-rgcpcd${RGCD_REL_${_p}}-001 ${RGCPCD_VARS_${_p}}
    SCALARS qv,qc,qr,qi,qs,qg,ni,nr THOMPSON STEPVARS 187)
endforeach()
# RGCPSST (mpas842-dbl-rgcpsst-001, cppmpas-data ci/rgcpsst): RGSST's surface updates with convection_permitting, on
# RGSST's package and surface file (above): steps 0-10, the 48 h forecast and the restart run from 24:00 to 48:00,
# every file of the reference's forecast/ and restart/ directories with restart_timestamp; the long runs have the
# label long
set(REF_RGCPSST ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpsst-001/RGCPSST)
set(RGCPSST_OPTS "--scalars ${RGCP_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPSST}/tables'")
add_test(NAME namelist_copy_RGCPSST COMMAND ${CMAKE_COMMAND} -E env sh -c
  "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPSST/steps/namelist.atmosphere' '${REF_RGCPSST}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPSST/forecast/namelist.atmosphere' '${REF_RGCPSST}/forecast/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPSST/restart/namelist.atmosphere' '${REF_RGCPSST}/restart/namelist.atmosphere'")
add_test(NAME dycore_run_RGCPSST COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCPSST' && mkdir -p '${W}/dycore_RGCPSST' && '${EXE}' run '${REF_RGCPSST}/init/x1.10242.init.nc' '${W}/dycore_RGCPSST' --namelist '${REF_RGCPSST}/steps/namelist.atmosphere' --sfc-streams '${REF_RGCPSST}/steps/streams.atmosphere' --sfc-dir '${REF_RGCPSST}/sfc' --steps 10 ${RGCPSST_OPTS}")
set_tests_properties(dycore_run_RGCPSST PROPERTIES FIXTURES_SETUP dycore_RGCPSST TIMEOUT 3600)
add_test(NAME dycore_RGCPSST_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGCPSST}/steps
  ${W}/dycore_RGCPSST ${W}/dycore_RGCPSST_compare.json 187)
set_tests_properties(dycore_RGCPSST_steps PROPERTIES FIXTURES_REQUIRED dycore_RGCPSST)
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGCPSST}/init/x1.10242.init.nc)
    set(dir forecast)
    set(files ${RGSST_FILES})
    set(nvars 3436)
  else()
    set(input ${REF_RGCPSST}/forecast/restart.2026-10-13_00.00.00.nc)
    set(dir restart)
    set(files ${RGSST_RESTART_FILES})
    set(nvars 2017)
  endif()
  add_test(NAME dycore_run_RGCPSST_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_RGCPSST_${phase}' && mkdir -p '${W}/dycore_RGCPSST_${phase}' && '${EXE}' run '${input}' '${W}/dycore_RGCPSST_${phase}' --namelist '${REF_RGCPSST}/${dir}/namelist.atmosphere' --streams '${REF_RGCPSST}/${dir}/streams.atmosphere' --sfc-dir '${REF_RGCPSST}/sfc' --every 0 ${RGCPSST_OPTS}")
  set_tests_properties(dycore_run_RGCPSST_${phase} PROPERTIES FIXTURES_SETUP dycore_RGCPSST_${phase} TIMEOUT 10800
    LABELS long)
  foreach(file IN LISTS files)
    add_test(NAME dycore_RGCPSST_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${REF_RGCPSST}/${dir}/${file}.nc ${W}/dycore_RGCPSST_${phase}/${file}.nc)
    set_tests_properties(dycore_RGCPSST_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_RGCPSST_${phase}
      LABELS long)
  endforeach()
  list(LENGTH files nfiles)
  add_test(NAME dycore_RGCPSST_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPSST}/${dir} ${W}/dycore_RGCPSST_${phase} ${W}/dycore_RGCPSST_${phase}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_RGCPSST_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_RGCPSST_${phase} LABELS long)
endforeach()

# RGSST's surface updates one or two at a time (cppmpas-data ci/rgsu/README.md; phys::surface_set): RGSUS
# (config_sst_update), RGSUD (config_sstdiurn_update), RGSUT (config_deepsoiltemp_update), RGSUSD, RGSUST and RGSUDT
# (two of them), the others false, on RGSST's package; RGCPSU*: the same with convection_permitting. Without
# config_sst_update the 'surface' stream has the generated input_interval 'none' and the reference no sfc/ directory.
# Releases mpas842-dbl-rgsu{s,d,t,sd,st,dt}-001 and rgcpsu{...}-001, one case each (Intel; the AMD -002 identical,
# refcompare). RGCPSST's tests each: steps 0-10, the 48 h forecast and the restart run from 24:00 to 48:00, every file
# of the reference's forecast/ and restart/ directories (RGSST's files), the long runs with the label long
set(RGSU_PARTS S D T SD ST DT)
# the steps' variables and the variables of the forecast's 28 and the restart run's 17 files (RGSST's and RGCPSST's
# streams)
set(RGSU_VARS 165 3336 1960)
set(RGCPSU_VARS 187 3436 2017)
function(cppmpas_rg_surface case tag vars)
  cmake_parse_arguments(O "THOMPSON;SFC" "SCALARS" "" ${ARGN})
  if(NOT O_SCALARS)
    set(O_SCALARS qv,qc,qr,qi,qs,qg)
  endif()
  list(GET vars 0 svars)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(nml ${CMAKE_SOURCE_DIR}/tests/namelists/${case})
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${nml}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${nml}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere' && cmp '${nml}/restart/namelist.atmosphere' '${ref}/restart/namelist.atmosphere'")
  set(opts "--scalars ${O_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  if(O_THOMPSON)
    string(APPEND opts " --thompson '${ref}/tables'")
  endif()
  set(steps_sfc "")
  if(O_SFC)  # config_sst_update: the 'surface' stream of the reference's sfc/ directory
    string(APPEND opts " --sfc-dir '${ref}/sfc'")
    set(steps_sfc "--sfc-streams '${ref}/steps/streams.atmosphere'")
  endif()
  add_test(NAME dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${case}' && mkdir -p '${W}/dycore_${case}' && '${EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' ${steps_sfc} --steps 10 ${opts}")
  set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 3600)
  add_test(NAME dycore_${case}_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${W}/dycore_${case} ${W}/dycore_${case}_compare.json ${svars})
  set_tests_properties(dycore_${case}_steps PROPERTIES FIXTURES_REQUIRED dycore_${case})
  foreach(phase streams restart)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/x1.10242.init.nc)
      set(dir forecast)
      set(files ${RGSST_FILES})
      list(GET vars 1 nvars)
    else()
      set(input ${ref}/forecast/restart.2026-10-13_00.00.00.nc)
      set(dir restart)
      set(files ${RGSST_RESTART_FILES})
      list(GET vars 2 nvars)
    endif()
    add_test(NAME dycore_run_${case}_${phase} COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/dycore_${case}_${phase}' && mkdir -p '${W}/dycore_${case}_${phase}' && '${EXE}' run '${input}' '${W}/dycore_${case}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --every 0 ${opts}")
    set_tests_properties(dycore_run_${case}_${phase} PROPERTIES FIXTURES_SETUP dycore_${case}_${phase} TIMEOUT 10800
      LABELS long)
    foreach(file IN LISTS files)
      add_test(NAME dycore_${case}_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
        ${ref}/${dir}/${file}.nc ${W}/dycore_${case}_${phase}/${file}.nc)
      set_tests_properties(dycore_${case}_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_${case}_${phase}
        LABELS long)
    endforeach()
    list(LENGTH files nfiles)
    add_test(NAME dycore_${case}_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${W}/dycore_${case}_${phase} ${W}/dycore_${case}_${phase}.json ${nfiles} ${nvars})
    set_tests_properties(dycore_${case}_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_${case}_${phase} LABELS long)
  endforeach()
endfunction()
foreach(_p IN LISTS RGSU_PARTS)
  string(TOLOWER ${_p} _l)
  set(_sfc "")
  if(_p MATCHES "S")
    set(_sfc SFC)
  endif()
  cppmpas_rg_surface(RGSU${_p} mpas842-dbl-rgsu${_l}-001 "${RGSU_VARS}" ${_sfc})
  cppmpas_rg_surface(RGCPSU${_p} mpas842-dbl-rgcpsu${_l}-001 "${RGCPSU_VARS}" ${_sfc} SCALARS ${RGCP_SCALARS} THOMPSON)
endforeach()

# cppmpas_mesh_long(case tag mesh restart files variables stamp...): the long forecast run (cppmpas run --streams)
# and every file of the reference's forecast directory (history and diag at each stamp, the restart), label "long"
function(cppmpas_mesh_long case tag mesh restart nfiles nvars)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  add_test(NAME namelist_copy_${case} COMMAND cmp ${CMAKE_SOURCE_DIR}/tests/namelists/${case}/forecast/namelist.atmosphere
    ${ref}/forecast/namelist.atmosphere)
  set_tests_properties(namelist_copy_${case} PROPERTIES LABELS long)
  set(files restart.${restart})
  foreach(stamp IN LISTS ARGN)
    list(APPEND files history.${stamp} diag.${stamp})
  endforeach()
  add_test(NAME dycore_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_long_${case}' && mkdir -p '${W}/dycore_long_${case}' && '${EXE}' run '${ref}/init/${mesh}.init.nc' '${W}/dycore_long_${case}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(dycore_run_long_${case} PROPERTIES FIXTURES_SETUP dycore_long_${case} LABELS long TIMEOUT 18000)
  foreach(file IN LISTS files)
    add_test(NAME dycore_${case}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${ref}/forecast/${file}.nc ${W}/dycore_long_${case}/${file}.nc)
    set_tests_properties(dycore_${case}_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_${case} LABELS long)
  endforeach()
  add_test(NAME dycore_${case}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${W}/dycore_long_${case} ${W}/dycore_long_${case}.json ${nfiles} ${nvars})
  set_tests_properties(dycore_${case}_all PROPERTIES FIXTURES_REQUIRED dycore_long_${case} LABELS long)
endfunction()
# RGV48L: 12 h (180 steps of 240 s), history and diag every 3 h, the restart at 06:04
cppmpas_mesh_long(RGV48L mpas842-dbl-rgv48l-001 x5.30210 2026-10-12_06.04.00 11 1336
  2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00 2026-10-12_09.00.00 2026-10-12_12.00.00)
# RG120L: 48 h (240 steps of 720 s), history and diag every 3 h, the restart at 2026-10-13_00:12 (one step after 24 h)
cppmpas_mesh_long(RG120L mpas842-dbl-rg120l-001 x1.40962 2026-10-13_00.12.00 35 3832
  2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00 2026-10-12_09.00.00 2026-10-12_12.00.00
  2026-10-12_15.00.00 2026-10-12_18.00.00 2026-10-12_21.00.00 2026-10-13_00.00.00 2026-10-13_03.00.00
  2026-10-13_06.00.00 2026-10-13_09.00.00 2026-10-13_12.00.00 2026-10-13_15.00.00 2026-10-13_18.00.00
  2026-10-13_21.00.00 2026-10-14_00.00.00)

# RGCP120 (mpas842-dbl-rgcp120-001, cppmpas-data ci/rgcp): RGCP's convection_permitting suite on RG120's mesh and
# namelist (x1.40962, config_dt = 720 s, so Thompson runs n_microp = 8 substeps of 90 s, mpas_atmphys_manager.F:686-693;
# config_len_disp = 120000 m for Grell-Freitas' scale awareness). Steps 0-10 of the steps run (every variable of every
# step file, the eight scalars qv .. nr among them) and (label long) the 24 h forecast as the reference made it: history
# and diag every 3 h, the restart at 12:12 (one step after 12 h), restart_timestamp. The Thompson tables are the
# reference trial's (RGCP120/tables).
set(REF_RGCP120 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp120-001/RGCP120)
set(RGCP120_STREAM_FILES restart.2026-10-12_12.12.00)
foreach(stamp IN LISTS RG24_STREAM_STAMPS)
  list(APPEND RGCP120_STREAM_FILES history.${stamp} diag.${stamp})
endforeach()
add_test(NAME dycore_run_RGCP120 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_RGCP120' && mkdir -p '${W}/dycore_RGCP120' && '${EXE}' run '${REF_RGCP120}/init/x1.40962.init.nc' '${W}/dycore_RGCP120' --namelist '${REF_RGCP120}/steps/namelist.atmosphere' --scalars ${RGCP_SCALARS} --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP120}/tables'")
set_tests_properties(dycore_run_RGCP120 PROPERTIES FIXTURES_SETUP dycore_RGCP120 TIMEOUT 3600)
add_test(NAME dycore_RGCP120_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGCP120}/steps
  ${W}/dycore_RGCP120 ${W}/dycore_RGCP120_compare.json 187)
set_tests_properties(dycore_RGCP120_steps PROPERTIES FIXTURES_REQUIRED dycore_RGCP120)
add_test(NAME dycore_run_long_RGCP120 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_long_RGCP120' && mkdir -p '${W}/dycore_long_RGCP120' && '${EXE}' run '${REF_RGCP120}/init/x1.40962.init.nc' '${W}/dycore_long_RGCP120' --namelist '${REF_RGCP120}/forecast/namelist.atmosphere' --streams '${REF_RGCP120}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP120}/tables'")
set_tests_properties(dycore_run_long_RGCP120 PROPERTIES FIXTURES_SETUP dycore_long_RGCP120 LABELS long TIMEOUT 18000)
foreach(file IN LISTS RGCP120_STREAM_FILES)
  add_test(NAME dycore_RGCP120_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCP120}/forecast/${file}.nc ${W}/dycore_long_RGCP120/${file}.nc)
  set_tests_properties(dycore_RGCP120_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_RGCP120 LABELS long)
endforeach()
add_test(NAME dycore_RGCP120_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP120}/forecast ${W}/dycore_long_RGCP120 ${W}/dycore_long_RGCP120.json 19 2227)
set_tests_properties(dycore_RGCP120_all PROPERTIES FIXTURES_REQUIRED dycore_long_RGCP120 LABELS long)

# ---------------------------------------------------------------------------------------------------------------
# The LES models (core_atmosphere/atm_dissipation_models.hpp) on the supercell: SCLES (mpas842-dbl-scles-001,
# config_les_model = '3d_smagorinsky') and SCTKE (mpas842-dbl-sctke-001, 'prognostic_1.5_order' with
# config_les_surface = 'specified', the surface fluxes and config_mix_scalars = true); cppmpas-data ci/scles. SC's
# package, init and runs with the les package's tke after qv, qc, qr. For each: the namelists against their copies in
# tests/namelists (namelist_table_current reads the copies); steps 0-10 per step and field, through
# tools/mpas_compare.py and in one test (_steps_all); (label long) 601 steps as SC's: output.nc record 1 (00:30, after
# step 600) and the checkpoint restart.0000-01-01_00.30.03.nc (after step 601), per field and all at once (_all), tke
# and Kessler's rainnc included; and the restart run from that checkpoint (tests/namelists/<case>_restart: the forecast
# namelist started at 00:30:03, config_do_restart = true), whose 599 steps end at output.nc record 2 (01:00): the tke
# and rainnc of the checkpoint go through the restart reader, every field of the record the port holds is compared.
# SC's own restart (tests/namelists/SC_restart, the Kessler restart without LES) the same way against sc-002's output.
# the restart namelist is the forecast's with the checkpoint's start, the rest of the hour and config_do_restart: sed's
# output goes to a file first (sed's own status is checked; a pipe into cmp would hide a sed that failed and wrote
# nothing), it must hold the three edited values, then it must be the checked-in restart namelist byte for byte
function(cppmpas_restart_namelist_test case forecast restart)
  add_test(NAME namelist_restart_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "o='${W}/namelist_restart_${case}' && mkdir -p '${W}' && rm -f \"$o\" && sed -e \"s/'0000-01-01_00:00:00'/'0000-01-01_00:30:03'/\" -e \"s/'0_01:00:00'/'0_00:29:57'/\" -e 's/config_do_restart = false/config_do_restart = true/' ${forecast} > \"$o\" && test -s \"$o\" && grep -q \"config_start_time *= *'0000-01-01_00:30:03'\" \"$o\" && grep -q \"config_run_duration *= *'0_00:29:57'\" \"$o\" && grep -q 'config_do_restart = true' \"$o\" && cmp \"$o\" ${restart}")
endfunction()
set(LES_SCALARS qv,qc,qr,tke)
set(DYCORE_LES_FIELDS ${DYCORE_SC_FIELDS} tke)
set(DYCORE_LES_RESTART_FIELDS ${DYCORE_SC_RESTART_FIELDS} tke rainnc)
set(DYCORE_LES_OUTPUT_FIELDS ${DYCORE_SC_OUTPUT_FIELDS} tke rainnc)
set(DYCORE_LES_LONG_FIELDS ${DYCORE_LES_RESTART_FIELDS} ${DYCORE_LES_OUTPUT_FIELDS})
list(REMOVE_DUPLICATES DYCORE_LES_LONG_FIELDS)
string(REPLACE ";" "," DYCORE_LES_LONG_LIST "${DYCORE_LES_LONG_FIELDS}")
string(REPLACE ";" "," DYCORE_LES_FIELD_LIST "${DYCORE_LES_FIELDS}")
string(REPLACE ";" "," DYCORE_LES_RESTART_LIST "${DYCORE_LES_RESTART_FIELDS}")
string(REPLACE ";" "," DYCORE_LES_OUTPUT_LIST "${DYCORE_LES_OUTPUT_FIELDS}")
foreach(case SCLES SCTKE)
  string(TOLOWER ${case} tag)
  set(REF_${case} ${CPPMPAS_REFS_DIR}/mpas842-dbl-${tag}-001/${case})
  set(REF ${REF_${case}})
  set(NML_RST ${CMAKE_SOURCE_DIR}/tests/namelists/${case}_restart/namelist.atmosphere)
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${CMAKE_SOURCE_DIR}/tests/namelists/${case}/steps/namelist.atmosphere' '${REF}/steps/namelist.atmosphere' && cmp '${CMAKE_SOURCE_DIR}/tests/namelists/${case}/forecast/namelist.atmosphere' '${REF}/forecast/namelist.atmosphere'")
  # the restart namelist is the forecast's with the checkpoint's start, the rest of the hour and config_do_restart
  cppmpas_restart_namelist_test(${case} '${REF}/forecast/namelist.atmosphere' '${NML_RST}')
  add_test(NAME dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${case}' && mkdir -p '${W}/dycore_${case}' && '${EXE}' run '${REF}/init/supercell_init.nc' '${W}/dycore_${case}' --namelist '${REF}/steps/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 10")
  set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 900)
  set(step 0)
  foreach(stamp IN LISTS DYCORE_SC_STAMPS)
    foreach(f IN LISTS DYCORE_LES_FIELDS)
      add_test(NAME dycore_${case}_step${step}_${f} COMMAND ${PY} ${T}/compare_arrays.py
        ${REF}/steps/step.0000-01-01_${stamp}.nc ${W}/dycore_${case}/step.0000-01-01_${stamp}.nc ${f})
      set_tests_properties(dycore_${case}_step${step}_${f} PROPERTIES FIXTURES_REQUIRED dycore_${case})
    endforeach()
    add_test(NAME dycore_${case}_steps_all_${step} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF}/steps/step.0000-01-01_${stamp}.nc ${W}/dycore_${case}/step.0000-01-01_${stamp}.nc ${DYCORE_LES_FIELD_LIST})
    set_tests_properties(dycore_${case}_steps_all_${step} PROPERTIES FIXTURES_REQUIRED dycore_${case})
    math(EXPR step "${step} + 1")
  endforeach()
  # 11 step files of 13 variables (xtime, Time, u, w, rho_zz, theta_m, rho, theta, pressure_p, qv, qc, qr, tke)
  add_test(NAME dycore_${case}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF}/steps
    ${W}/dycore_${case} ${W}/dycore_${case}_compare.json 143)
  set_tests_properties(dycore_${case}_mpas_compare PROPERTIES FIXTURES_REQUIRED dycore_${case})
  add_test(NAME dycore_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_long_${case}' && mkdir -p '${W}/dycore_long_${case}' && '${EXE}' run '${REF}/init/supercell_init.nc' '${W}/dycore_long_${case}' --namelist '${REF}/steps/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 601 --every 0 --write-at 600,601 --write-fields ${DYCORE_LES_LONG_LIST}")
  set_tests_properties(dycore_run_long_${case} PROPERTIES FIXTURES_SETUP dycore_long_${case} LABELS long TIMEOUT 7200)
  foreach(f IN LISTS DYCORE_LES_RESTART_FIELDS)
    add_test(NAME dycore_${case}_restart_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF}/forecast/restart.0000-01-01_00.30.03.nc ${W}/dycore_long_${case}/state.0000-01-01_00.30.03.nc ${f})
    set_tests_properties(dycore_${case}_restart_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_${case} LABELS long)
  endforeach()
  foreach(f IN LISTS DYCORE_LES_OUTPUT_FIELDS)
    add_test(NAME dycore_${case}_output30_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF}/forecast/output.nc
      ${W}/dycore_long_${case}/state.0000-01-01_00.30.00.nc ${f} --record 1)
    set_tests_properties(dycore_${case}_output30_${f} PROPERTIES FIXTURES_REQUIRED dycore_long_${case} LABELS long)
  endforeach()
  add_test(NAME dycore_${case}_all COMMAND ${CMAKE_COMMAND} -E env sh -c
    "${Python3_EXECUTABLE} -I '${T}/compare_arrays.py' '${REF}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/dycore_long_${case}/state.0000-01-01_00.30.03.nc' ${DYCORE_LES_RESTART_LIST} && ${Python3_EXECUTABLE} -I '${T}/compare_arrays.py' '${REF}/forecast/output.nc' '${W}/dycore_long_${case}/state.0000-01-01_00.30.00.nc' ${DYCORE_LES_OUTPUT_LIST} --record 1")
  set_tests_properties(dycore_${case}_all PROPERTIES FIXTURES_REQUIRED dycore_long_${case} LABELS long)
  add_test(NAME dycore_restart_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_restart_long_${case}' && mkdir -p '${W}/dycore_restart_long_${case}' && '${EXE}' run '${REF}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/dycore_restart_long_${case}' --namelist '${NML_RST}' --scalars ${LES_SCALARS} --steps 599 --every 0 --write-at 599 --write-fields ${DYCORE_LES_OUTPUT_LIST}")
  set_tests_properties(dycore_restart_run_long_${case} PROPERTIES FIXTURES_SETUP dycore_restart_long_${case} LABELS long TIMEOUT 7200)
  foreach(f IN LISTS DYCORE_LES_OUTPUT_FIELDS)
    add_test(NAME dycore_restart_${case}_output60_${f} COMMAND ${PY} ${T}/compare_arrays.py ${REF}/forecast/output.nc
      ${W}/dycore_restart_long_${case}/state.0000-01-01_01.00.00.nc ${f} --record 2)
    set_tests_properties(dycore_restart_${case}_output60_${f} PROPERTIES FIXTURES_REQUIRED dycore_restart_long_${case} LABELS long)
  endforeach()
  add_test(NAME dycore_restart_${case}_all COMMAND ${PY} ${T}/compare_arrays.py ${REF}/forecast/output.nc
    ${W}/dycore_restart_long_${case}/state.0000-01-01_01.00.00.nc ${DYCORE_LES_OUTPUT_LIST} --record 2)
  set_tests_properties(dycore_restart_${case}_all PROPERTIES FIXTURES_REQUIRED dycore_restart_long_${case} LABELS long)
endforeach()
# the SC restart (Kessler's rainnc from the checkpoint), against sc-002's output.nc record 2 (01:00)
set(NML_RST_SC ${CMAKE_SOURCE_DIR}/tests/namelists/SC_restart/namelist.atmosphere)
set(DYCORE_SC_RST_OUTPUT_FIELDS ${DYCORE_SC_OUTPUT_FIELDS} rainnc)
string(REPLACE ";" "," DYCORE_SC_RST_OUTPUT_LIST "${DYCORE_SC_RST_OUTPUT_FIELDS}")
add_test(NAME dycore_restart_run_long_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/dycore_restart_long_SC' && mkdir -p '${W}/dycore_restart_long_SC' && '${EXE}' run '${RST_SC}' '${W}/dycore_restart_long_SC' --namelist '${NML_RST_SC}' --scalars qv,qc,qr --steps 599 --every 0 --write-at 599 --write-fields ${DYCORE_SC_RST_OUTPUT_LIST}")
set_tests_properties(dycore_restart_run_long_SC PROPERTIES FIXTURES_SETUP dycore_restart_long_SC LABELS long TIMEOUT 7200)
add_test(NAME dycore_restart_SC_all COMMAND ${PY} ${T}/compare_arrays.py ${OUT_SC}
  ${W}/dycore_restart_long_SC/state.0000-01-01_01.00.00.nc ${DYCORE_SC_RST_OUTPUT_LIST} --record 2)
set_tests_properties(dycore_restart_SC_all PROPERTIES FIXTURES_REQUIRED dycore_restart_long_SC LABELS long)
cppmpas_restart_namelist_test(SC '${REF_SC}/forecast/namelist.atmosphere' '${NML_RST_SC}')
# the LES refusals at the command line (before any file is written): config_les_surface = 'varying' (the surface
# layer's ustm, hfx, qfx), and SCLES's model with SCTKE's surface option
function(cppmpas_les_error name text sed)
  add_test(NAME err_les_${name} COMMAND ${PY} ${T}/expect_error.py "${text}" sh -c
    "mkdir -p '${W}/les_${name}' && sed ${sed} '${CMAKE_SOURCE_DIR}/tests/namelists/SCTKE/steps/namelist.atmosphere' > '${W}/les_${name}/namelist.atmosphere' && '${EXE}' run '${REF_SC}/init/supercell_init.nc' '${W}/les_${name}' --namelist '${W}/les_${name}/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 1")
  set_tests_properties(err_les_${name} PROPERTIES FIXTURES_REQUIRED inputs)
endfunction()
cppmpas_les_error(varying "config_les_surface = 'varying' has no verified port" "-e s/'specified'/'varying'/")
cppmpas_les_error(combination "(verified: '3d_smagorinsky' with 'none' and false"
  "-e s/'prognostic_1.5_order'/'3d_smagorinsky'/")
cppmpas_les_error(mix_full "with config_mix_full = true has no verified port" "-e s/mix_full.=.false/mix_full=.true./")
# SCTKE's surface without its heat flux (the fluxes are SCTKE's values only)
cppmpas_les_error(flux "(verified: SCLES's 0, 0, 0; SCTKE's 0.1, 0.0001, 0.0013) has no verified port"
  "-e s/config_surface_heat_flux.=.0.1$/config_surface_heat_flux=0.0/")

# ---------------------------------------------------------------------------------------------------------------
# GPU proof: the CUDA build of the same sources (cppmpas_gpu, CMake option CPPMPAS_ENABLE_CUDA; every parallel_for a
# kernel on the GPU, core/backend.hpp) against the same references at tolerance 0, and against the CPU build's own
# output (cppmpas, the tests above). Not all of cppmpas_gpu runs on the device: physics_core_init (init_dirs_forphys,
# landuse_init_forMPAS, init_lsm's soil-water loop, the accumulators), physics_update_surface /
# monthly_interp_to_date, radconst, the isobaric level arrays and the refl10cm_1km_max reset are host code in the CUDA
# build too, so a gpu test proves those parts on the CPU only (tests/gpu_test.py lists them). Each test runs through
# tests/gpu_test.py: without a CUDA build or without a CUDA device it exits 77 and CTest reports it as "Skipped"
# (label gpu), never as passed; any other CUDA error fails.
if(CPPMPAS_ENABLE_CUDA)
  set(GEXE $<TARGET_FILE:cppmpas_gpu>)
else()
  set(GEXE NONE)  # tests/gpu_test.py: no CUDA build, every GPU test is skipped
endif()
set(GPU ${PY} ${T}/gpu_test.py ${GEXE})
# ON: a GPU test that cannot run (no CUDA build, no device) fails instead of being skipped (for a machine that must
# prove the GPU). Every GPU test that needs a device goes through tests/gpu_test.py, which checks the device first and
# honours CPPMPAS_GPU_REQUIRED; a device test's own exit 77 after that check is a failure
option(CPPMPAS_GPU_REQUIRED "GPU tests fail instead of skipping when they cannot run" OFF)
function(cppmpas_gpu_props)  # cppmpas_gpu_props(test... [FIXTURES_REQUIRED f] [FIXTURES_SETUP f] [LABELS l])
  cmake_parse_arguments(G "" "" "FIXTURES_REQUIRED;FIXTURES_SETUP;LABELS" ${ARGN})
  set_tests_properties(${G_UNPARSED_ARGUMENTS} PROPERTIES LABELS "gpu;${G_LABELS}")
  if(CPPMPAS_GPU_REQUIRED)
    set_tests_properties(${G_UNPARSED_ARGUMENTS} PROPERTIES ENVIRONMENT "CPPMPAS_GPU_REQUIRED=1")
  else()
    # a skipped run test (FIXTURES_SETUP) still lets CTest run the tests that need it: gpu_test.py --clean has removed
    # its outputs before the device probe, so those tests skip or fail, never compare an earlier run's files
    set_tests_properties(${G_UNPARSED_ARGUMENTS} PROPERTIES SKIP_RETURN_CODE 77)
  endif()
  if(G_FIXTURES_REQUIRED)
    set_tests_properties(${G_UNPARSED_ARGUMENTS} PROPERTIES FIXTURES_REQUIRED "${G_FIXTURES_REQUIRED}")
  endif()
  if(G_FIXTURES_SETUP)
    set_tests_properties(${G_UNPARSED_ARGUMENTS} PROPERTIES FIXTURES_SETUP "${G_FIXTURES_SETUP}")
  endif()
endfunction()
# the device and that the kernels run on it (backend, compute capability, driver and runtime are printed)
add_test(NAME gpu_device COMMAND ${GPU} device)
# no visible device: cppmpas_gpu exits 77 with a SKIP message (a skip, not a pass)
add_test(NAME gpu_skip_without_device COMMAND ${GPU} no-device)
cppmpas_gpu_props(gpu_device gpu_skip_without_device)
# the libm / libmvec wrappers on the device against the host, plain and negated arguments, special values
# included: non-NaN results bit-identical, NaN-ness identical, NaN signs / payloads as recorded for the card
if(CPPMPAS_ENABLE_CUDA)
  add_executable(test_gpu_libm test_gpu_libm.cu)
  target_link_libraries(test_gpu_libm PRIVATE cppmpas_cuda)
  set_target_properties(test_gpu_libm PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_libm COMMAND ${GPU} -- $<TARGET_FILE:test_gpu_libm> 200000)
else()
  add_test(NAME gpu_libm COMMAND ${GPU} device)
endif()
cppmpas_gpu_props(gpu_libm)
# the launch wrappers on the device: element ranges, kernel_fail (message, the thread ends at the call, the first
# launch of a process), work-array capacity, the next launch after a failure, the stack limit never lowered
if(CPPMPAS_ENABLE_CUDA)
  add_executable(test_gpu_backend test_gpu_backend.cu)
  target_link_libraries(test_gpu_backend PRIVATE cppmpas_cuda)
  set_target_properties(test_gpu_backend PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_backend COMMAND ${GPU} -- $<TARGET_FILE:test_gpu_backend>)
  # the CUDA flags that change results are refused at configure time, in CMAKE_CUDA_FLAGS and
  # CMAKE_CUDA_FLAGS_RELEASE, in nvcc's spellings and as host-compiler flags in any form (CMake may wrap the message
  # after "floating-point")
  set(_cuda_bad "--use_fast_math" "-fmad=true" "--fmad true" "--ftz=true" "--prec-div=false" "--prec-sqrt=false"
      "-Xcompiler -ffast-math" "--compiler-options=-O2,-ffp-contract=fast" "-Xcompiler=-funsafe-math-optimizations"
      "-Xcompiler -mfpmath=387")
  set(_i 0)
  foreach(_flag IN LISTS _cuda_bad)
    foreach(_var CMAKE_CUDA_FLAGS CMAKE_CUDA_FLAGS_RELEASE)
      add_test(NAME cmake_rejects_cuda_${_i}_${_var} COMMAND ${CMAKE_COMMAND} -E env sh -c
        "rm -rf '${W}/cmake_cuda_${_i}_${_var}'; out=$(${CMAKE_COMMAND} -S '${CMAKE_SOURCE_DIR}' -B '${W}/cmake_cuda_${_i}_${_var}' -DCMAKE_BUILD_TYPE=Release -DCPPMPAS_ENABLE_CUDA=ON -DCMAKE_CUDA_COMPILER='${CMAKE_CUDA_COMPILER}' -DCMAKE_CUDA_HOST_COMPILER='${CMAKE_CUDA_HOST_COMPILER}' -DCMAKE_CUDA_ARCHITECTURES='${CMAKE_CUDA_ARCHITECTURES}' '-D${_var}=${_flag}' 2>&1); rc=$?; rm -rf '${W}/cmake_cuda_${_i}_${_var}'; echo \"$out\" | tail -5; [ $rc -ne 0 ] && echo \"$out\" | tr -s '\\n ' '  ' | grep -q 'changes the floating-point'")
      set_tests_properties(cmake_rejects_cuda_${_i}_${_var} PROPERTIES FIXTURES_REQUIRED work_dir LABELS gpu)
    endforeach()
    math(EXPR _i "${_i} + 1")
  endforeach()
  # and the strict flags follow the user's: every CUDA translation unit of every CUDA target compiles with them, and no
  # flag assignment of those targets' flags.make (CUDA_FLAGS, CXX_FLAGS, a source's own "<object>_FLAGS", which nvcc
  # gets after CUDA_FLAGS) holds a flag of the top-level refused-flag pattern (_cppmpas_fp_bad), anywhere on the line
  # (tests/check_cuda_flags.py)
  set(_flags_files)
  foreach(_t cppmpas_cuda cppmpas_fp32_cuda cppmpas_gpu cppmpas_fp32_gpu cppmpas_mpi_gpu cppmpas_fp32_mpi_gpu)
    if(TARGET ${_t})
      list(APPEND _flags_files ${CMAKE_BINARY_DIR}/CMakeFiles/${_t}.dir/flags.make)
    endif()
  endforeach()
  # with the Release flags the cache holds (CMake's -O3 -DNDEBUG or the user's): every CUDA_FLAGS line must carry
  # them, so a project line that replaced them (a set(CMAKE_CUDA_FLAGS_RELEASE ..)) fails here too
  set(_rel "")
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _cppmpas_bt)
  if(_cppmpas_bt STREQUAL "RELEASE")
    get_property(_cppmpas_has_rel GLOBAL PROPERTY _cppmpas_cache_seen_CMAKE_CUDA_FLAGS_RELEASE)
    if(_cppmpas_has_rel)
      get_property(_rel GLOBAL PROPERTY _cppmpas_cache_CMAKE_CUDA_FLAGS_RELEASE)
    else()
      set(_rel "$CACHE{CMAKE_CUDA_FLAGS_RELEASE}")
    endif()
  endif()
  add_test(NAME cmake_cuda_strict_flags_last COMMAND ${PY} ${T}/check_cuda_flags.py "${_cppmpas_fp_bad}"
    "--release-flags=${_rel}" ${_flags_files})
  set_tests_properties(cmake_cuda_strict_flags_last PROPERTIES LABELS gpu)
else()
  add_test(NAME gpu_backend COMMAND ${GPU} device)
endif()
cppmpas_gpu_props(gpu_backend)
# The GPU audit's situations (tests/test_hardening.cpp, tests/hardening_columns.py): direct calls and columns that
# reach what MPAS leaves undefined or the port's capacities end at, on the CPU build (hardening_*) and the same
# source built by nvcc (gpu_hardening_*): the same Errors on both builds, the same values (kernel against host) where
# the input is valid; the column programs of both builds on ordinary columns give the same bytes.
set(HARDENING_CHECKS views sfclayrev sfmynn mynntd ntclamp raw thin seaice capacity radius prep ysutop)
add_executable(test_hardening test_hardening.cpp)
target_link_libraries(test_hardening PRIVATE cppmpas)
foreach(c IN LISTS HARDENING_CHECKS)
  add_test(NAME hardening_${c} COMMAND test_hardening ${c})
endforeach()
set(_hc ${PY} ${T}/hardening_columns.py)
add_test(NAME hardening_wsm6_1km COMMAND ${_hc} wsm6_1km $<TARGET_FILE:test_wsm6_column> ${W}/hardening_wsm6)
add_test(NAME hardening_mcica COMMAND ${_hc} mcica $<TARGET_FILE:test_radiation_column> ${W}/hardening_mcica
  ${CPPMPAS_MPAS_TABLES} ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin)
add_test(NAME hardening_lw_layers COMMAND ${_hc} lw_layers $<TARGET_FILE:test_radiation_column> ${W}/hardening_lw
  ${CPPMPAS_MPAS_TABLES} ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin)
add_test(NAME hardening_noah COMMAND ${_hc} noah $<TARGET_FILE:test_noah_column> ${W}/hardening_noah
  ${CPPMPAS_NOAH_TABLES})
add_test(NAME hardening_thompson_1km COMMAND ${_hc} thompson_1km $<TARGET_FILE:test_thompson_column>
  ${W}/hardening_thompson ${CPPMPAS_THOMPSON_TABLES})
set_tests_properties(hardening_wsm6_1km hardening_mcica hardening_lw_layers hardening_noah hardening_thompson_1km
  PROPERTIES FIXTURES_REQUIRED work_dir)
set(GPU_HARDENING_COLUMNS wsm6_1km mcica lw_layers noah thompson_1km)
if(CPPMPAS_ENABLE_CUDA)
  # the CUDA build of a test source: a generated .cu that includes it (as the library's sources, CMakeLists.txt)
  function(cppmpas_cuda_test name src)
    set(_cu ${CMAKE_BINARY_DIR}/cuda_src/tests/${src}.cu)
    file(CONFIGURE OUTPUT ${_cu} CONTENT "// generated: the CUDA build of tests/${src}\n#include \"${CMAKE_CURRENT_SOURCE_DIR}/${src}\"\n")
    add_executable(${name} ${_cu})
    target_link_libraries(${name} PRIVATE cppmpas_cuda)
    set_target_properties(${name} PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  endfunction()
  cppmpas_cuda_test(test_gpu_hardening test_hardening.cpp)
  foreach(c IN LISTS HARDENING_CHECKS)
    add_test(NAME gpu_hardening_${c} COMMAND ${GPU} -- $<TARGET_FILE:test_gpu_hardening> ${c})
  endforeach()
  cppmpas_cuda_test(test_gpu_wsm6_column wsm6_column/test_wsm6_column.cpp)
  cppmpas_cuda_test(test_gpu_radiation_column radiation_column/test_radiation_column.cpp)
  cppmpas_cuda_test(test_gpu_noah_column noah_column/test_noah_column.cpp)
  cppmpas_cuda_test(test_gpu_thompson_column thompson_column/test_thompson_column.cpp)
  # the CAM radiation's column kernel against the CPU port on the columns of cam_column, bit for bit, also in launches
  # of 3 columns (tests/cam_column/gpu_check.sh)
  cppmpas_cuda_test(test_gpu_cam_column cam_column/test_cam_column.cpp)
  add_test(NAME gpu_cam_column COMMAND ${GPU} -- ${T}/cam_column/gpu_check.sh ${W}/gpu_cam_column ${CPPMPAS_MPAS_TABLES}
    $<TARGET_FILE:test_cam_column> $<TARGET_FILE:test_gpu_cam_column>)
  add_test(NAME gpu_hardening_wsm6_1km COMMAND ${GPU} -- ${_hc} wsm6_1km $<TARGET_FILE:test_gpu_wsm6_column>
    ${W}/gpu_hardening_wsm6 --vs $<TARGET_FILE:test_wsm6_column>)
  add_test(NAME gpu_hardening_mcica COMMAND ${GPU} -- ${_hc} mcica $<TARGET_FILE:test_gpu_radiation_column>
    ${W}/gpu_hardening_mcica ${CPPMPAS_MPAS_TABLES} ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin
    ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin --vs $<TARGET_FILE:test_radiation_column>)
  add_test(NAME gpu_hardening_lw_layers COMMAND ${GPU} -- ${_hc} lw_layers $<TARGET_FILE:test_gpu_radiation_column>
    ${W}/gpu_hardening_lw ${CPPMPAS_MPAS_TABLES} ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin
    ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin --vs $<TARGET_FILE:test_radiation_column>)
  add_test(NAME gpu_hardening_noah COMMAND ${GPU} -- ${_hc} noah $<TARGET_FILE:test_gpu_noah_column> ${W}/gpu_hardening_noah
    ${CPPMPAS_NOAH_TABLES} --vs $<TARGET_FILE:test_noah_column>)
  add_test(NAME gpu_hardening_thompson_1km COMMAND ${GPU} -- ${_hc} thompson_1km $<TARGET_FILE:test_gpu_thompson_column>
    ${W}/gpu_hardening_thompson ${CPPMPAS_THOMPSON_TABLES} --vs $<TARGET_FILE:test_thompson_column>)
  set_tests_properties(gpu_hardening_wsm6_1km gpu_hardening_mcica gpu_hardening_lw_layers gpu_hardening_noah
    gpu_hardening_thompson_1km gpu_cam_column PROPERTIES FIXTURES_REQUIRED work_dir)
  # libm::log / log10 and the libmvec lanes mvec_log / mvec_log10 on the device against the host, bit for bit
  add_executable(test_gpu_mvec_log test_gpu_mvec_log.cu)
  target_link_libraries(test_gpu_mvec_log PRIVATE cppmpas_cuda)
  set_target_properties(test_gpu_mvec_log PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_mvec_log COMMAND ${GPU} -- $<TARGET_FILE:test_gpu_mvec_log> 200000)
  # core/minmax.hpp and the schemes' MIN / MAX helpers on the device against the host on +-0, NaN, Inf and finite
  # pairs, bit for bit; and no floating-point min / max instruction in the device code of the library and of
  # cppmpas_gpu (nvcc's min.f64 / max.f64 order -0.0 and NaN unlike the CPU's minsd / maxsd)
  add_executable(test_gpu_minmax test_gpu_minmax.cu)
  target_link_libraries(test_gpu_minmax PRIVATE cppmpas_cuda)
  set_target_properties(test_gpu_minmax PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_minmax COMMAND ${GPU} -- $<TARGET_FILE:test_gpu_minmax>)
  find_program(CPPMPAS_CUOBJDUMP cuobjdump HINTS ${CUDAToolkit_BIN_DIR} REQUIRED)
  # (and cppmpas_mpi_gpu's, whose CLI is compiled again with CPPMPAS_WITH_MPI)
  set(_minmax_bins $<TARGET_FILE:cppmpas_cuda> $<TARGET_FILE:cppmpas_gpu>)
  if(TARGET cppmpas_mpi_gpu)
    list(APPEND _minmax_bins $<TARGET_FILE:cppmpas_mpi_gpu>)
  endif()
  add_test(NAME gpu_no_fp_minmax COMMAND ${PY} ${T}/check_no_fp_minmax.py ${CPPMPAS_CUOBJDUMP} ${_minmax_bins})
  # core/backend.hpp refuses a CUDA source compiled without relocatable device code (its kernel_fail would record
  # nothing): the preprocessor stops without -rdc=true and passes with it
  file(WRITE ${CMAKE_BINARY_DIR}/cuda_src/tests/rdc_probe.cu "#include \"core/backend.hpp\"\nint main() { return 0; }\n")
  add_test(NAME cmake_cuda_requires_rdc COMMAND ${CMAKE_COMMAND} -E env sh -c
    "p='${CMAKE_BINARY_DIR}/cuda_src/tests/rdc_probe.cu'; out=$('${CMAKE_CUDA_COMPILER}' -std=c++20 -E -x cu -I'${CMAKE_SOURCE_DIR}/src' \"$p\" -o /dev/null 2>&1); rc=$?; echo \"$out\" | tail -3; [ $rc -ne 0 ] && echo \"$out\" | grep -q 'compile CUDA sources with -rdc=true' && '${CMAKE_CUDA_COMPILER}' -std=c++20 -E -x cu -rdc=true -I'${CMAKE_SOURCE_DIR}/src' \"$p\" -o /dev/null")
  set_tests_properties(cmake_cuda_requires_rdc PROPERTIES LABELS gpu)
else()
  foreach(c IN LISTS HARDENING_CHECKS GPU_HARDENING_COLUMNS)
    add_test(NAME gpu_hardening_${c} COMMAND ${GPU} device)
  endforeach()
  add_test(NAME gpu_mvec_log COMMAND ${GPU} device)
  add_test(NAME gpu_cam_column COMMAND ${GPU} device)
  add_test(NAME gpu_minmax COMMAND ${GPU} device)
  add_test(NAME gpu_no_fp_minmax COMMAND ${GPU} device)
endif()
foreach(c IN LISTS HARDENING_CHECKS GPU_HARDENING_COLUMNS)
  cppmpas_gpu_props(gpu_hardening_${c})
endforeach()
cppmpas_gpu_props(gpu_mvec_log gpu_minmax gpu_cam_column)
if(CPPMPAS_ENABLE_CUDA)
  set_tests_properties(gpu_no_fp_minmax PROPERTIES LABELS gpu)  # cuobjdump only: no device needed
else()
  cppmpas_gpu_props(gpu_no_fp_minmax)
endif()
# RG's radiation calls at 00:00 and 00:30 on the device (tests/radiation_replay, the CUDA build of the same test):
# every loop of the cloudiness, ozone and radiation drivers and every RRTMG stage a kernel, against the CPU run's
# outputs at tolerance 0
if(CPPMPAS_ENABLE_CUDA)
  set(_rr_cu ${CMAKE_BINARY_DIR}/cuda_src/tests/radiation_replay/test_radiation_replay.cpp.cu)
  file(CONFIGURE OUTPUT ${_rr_cu} CONTENT "// generated: the CUDA build of tests/radiation_replay/test_radiation_replay.cpp\n#include \"${CMAKE_CURRENT_SOURCE_DIR}/radiation_replay/test_radiation_replay.cpp\"\n")
  add_executable(test_gpu_radiation_replay ${_rr_cu})
  target_link_libraries(test_gpu_radiation_replay PRIVATE cppmpas_cuda)
  set_target_properties(test_gpu_radiation_replay PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  foreach(t IN LISTS RADIATION_RG_CALLS)
    add_test(NAME gpu_radiation_RG_${t} COMMAND ${GPU} -- $<TARGET_FILE:test_gpu_radiation_replay> ${RADIATION_DUMP_RG}/radiation.${t}.bin
      ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin)
    cppmpas_gpu_props(gpu_radiation_RG_${t} FIXTURES_REQUIRED radiation_dump_RG)
    # the same calls in chunks of 7 columns (module_ra_rrtmg.cpp chunk_buffers: the chunk a smaller device, or an
    # allocation failure, leaves): the chunk groups columns into launches only, the outputs are the same bits
    add_test(NAME gpu_radiation_RG_${t}_chunk7 COMMAND ${GPU} -- ${CMAKE_COMMAND} -E env CPPMPAS_RRTMG_CHUNK=7
      $<TARGET_FILE:test_gpu_radiation_replay> ${RADIATION_DUMP_RG}/radiation.${t}.bin
      ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin ${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin)
    cppmpas_gpu_props(gpu_radiation_RG_${t}_chunk7 FIXTURES_REQUIRED radiation_dump_RG)
  endforeach()
else()
  foreach(t IN LISTS RADIATION_RG_CALLS)
    add_test(NAME gpu_radiation_RG_${t} COMMAND ${GPU} device)
    add_test(NAME gpu_radiation_RG_${t}_chunk7 COMMAND ${GPU} device)
    cppmpas_gpu_props(gpu_radiation_RG_${t} gpu_radiation_RG_${t}_chunk7)
  endforeach()
endif()
# atm_mpas_init_block on the GPU: every initdump field of MW, SC and JW against MPAS, and against the CPU build
foreach(case MW SC JW)
  add_test(NAME gpu_initdump_run_${case} COMMAND ${GPU} --clean ${W}/gpu_initdump_${case}.nc -- ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/gpu_initdump_${case}.nc' && '${GEXE}' init '${DUMPINIT_${case}}' '${W}/gpu_initdump_${case}.nc' --namelist '${DUMPREF_${case}}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --fields ${INITDUMP_LIST}")
  cppmpas_gpu_props(gpu_initdump_run_${case} FIXTURES_SETUP gpu_initdump_${case})
  foreach(f IN LISTS INITDUMP_FIELDS)
    add_test(NAME gpu_initdump_${case}_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${DUMPREF_${case}}/steps/initdump.nc ${W}/gpu_initdump_${case}.nc ${f})
    cppmpas_gpu_props(gpu_initdump_${case}_${f} FIXTURES_REQUIRED gpu_initdump_${case})
  endforeach()
  add_test(NAME gpu_initdump_vs_cpu_${case} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${W}/initdump_${case}.nc ${W}/gpu_initdump_${case}.nc ${INITDUMP_LIST})
  cppmpas_gpu_props(gpu_initdump_vs_cpu_${case} FIXTURES_REQUIRED "gpu_initdump_${case};initdump_${case}")
  # the init-block fields of the restart stream the initdump set leaves out (mpas_initialize_vectors, the RBF
  # coefficients, dss, nominalMinDc, the base state) and the t = 0 state, as init_restart / init_step0 on the CPU
  add_test(NAME gpu_init_run_${case} COMMAND ${GPU} --clean ${W}/gpu_init_${case}.nc -- ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/gpu_init_${case}.nc' && '${GEXE}' init '${INIT_${case}}' '${W}/gpu_init_${case}.nc' --namelist '${REF_${case}}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --fields ${INIT_RESTART_FIELDS},${INIT_STEP0_FIELDS}")
  cppmpas_gpu_props(gpu_init_run_${case} FIXTURES_SETUP gpu_init_${case})
  add_test(NAME gpu_init_restart_${case} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${RST_${case}}
    ${W}/gpu_init_${case}.nc ${INIT_RESTART_FIELDS})
  add_test(NAME gpu_init_step0_${case} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_${case}}/steps/step.0000-01-01_00.00.00.nc ${W}/gpu_init_${case}.nc ${INIT_STEP0_FIELDS})
  cppmpas_gpu_props(gpu_init_restart_${case} gpu_init_step0_${case} FIXTURES_REQUIRED gpu_init_${case})
endforeach()
# the dycore on the GPU: ten MW steps, every step file against MPAS (per field, and the whole directory through
# tools/mpas_compare.py) and the whole directory against the CPU build's
add_test(NAME gpu_dycore_run_MW COMMAND ${GPU} --clean ${W}/gpu_dycore_MW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_MW' && mkdir -p '${W}/gpu_dycore_MW' && '${GEXE}' run '${INIT_MW}' '${W}/gpu_dycore_MW' --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 10")
cppmpas_gpu_props(gpu_dycore_run_MW FIXTURES_SETUP gpu_dycore_MW)
set(step 0)
foreach(stamp IN LISTS DYCORE_MW_STAMPS)
  foreach(f IN LISTS DYCORE_MW_FIELDS)
    add_test(NAME gpu_dycore_MW_step${step}_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${REF_MW}/steps/step.0000-01-01_${stamp}.nc ${W}/gpu_dycore_MW/step.0000-01-01_${stamp}.nc ${f})
    cppmpas_gpu_props(gpu_dycore_MW_step${step}_${f} FIXTURES_REQUIRED gpu_dycore_MW)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME gpu_dycore_MW_mpas_compare COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_MW}/steps ${W}/gpu_dycore_MW ${W}/gpu_dycore_MW_compare.json 110)
add_test(NAME gpu_dycore_MW_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_MW ${W}/gpu_dycore_MW ${W}/gpu_dycore_MW_vs_cpu.json 110)
cppmpas_gpu_props(gpu_dycore_MW_mpas_compare FIXTURES_REQUIRED gpu_dycore_MW)
cppmpas_gpu_props(gpu_dycore_MW_vs_cpu FIXTURES_REQUIRED "gpu_dycore_MW;dycore_MW")
# 301 steps (labels gpu, long): the 30-min output record and the 30:06 restart of the forecast run, as on the CPU
add_test(NAME gpu_dycore_run_long_MW COMMAND ${GPU} --clean ${W}/gpu_dycore_long_MW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_MW' && mkdir -p '${W}/gpu_dycore_long_MW' && '${GEXE}' run '${INIT_MW}' '${W}/gpu_dycore_long_MW' --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 301 --every 0 --write-at 300,301 --write-fields ${DYCORE_LONG_LIST}")
cppmpas_gpu_props(gpu_dycore_run_long_MW FIXTURES_SETUP gpu_dycore_long_MW LABELS long)
set_tests_properties(gpu_dycore_run_long_MW PROPERTIES TIMEOUT 1800)
foreach(f IN LISTS DYCORE_RESTART_FIELDS)
  add_test(NAME gpu_dycore_MW_restart_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${RST_MW}
    ${W}/gpu_dycore_long_MW/state.0000-01-01_00.30.06.nc ${f})
  cppmpas_gpu_props(gpu_dycore_MW_restart_${f} FIXTURES_REQUIRED gpu_dycore_long_MW LABELS long)
endforeach()
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME gpu_dycore_MW_output30_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${REF_MW}/forecast/output.nc
    ${W}/gpu_dycore_long_MW/state.0000-01-01_00.30.00.nc ${f} --record 1)
  cppmpas_gpu_props(gpu_dycore_MW_output30_${f} FIXTURES_REQUIRED gpu_dycore_long_MW LABELS long)
endforeach()
# 600 steps (labels gpu, long): the 60-min output record (record 2 of the forecast run's output.nc)
add_test(NAME gpu_dycore_run_60min_MW COMMAND ${GPU} --clean ${W}/gpu_dycore_60min_MW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_60min_MW' && mkdir -p '${W}/gpu_dycore_60min_MW' && '${GEXE}' run '${INIT_MW}' '${W}/gpu_dycore_60min_MW' --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 600 --every 0 --write-at 600 --write-fields ${DYCORE_LONG_LIST}")
cppmpas_gpu_props(gpu_dycore_run_60min_MW FIXTURES_SETUP gpu_dycore_60min_MW LABELS long)
set_tests_properties(gpu_dycore_run_60min_MW PROPERTIES TIMEOUT 3600)
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME gpu_dycore_MW_output60_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${REF_MW}/forecast/output.nc
    ${W}/gpu_dycore_60min_MW/state.0000-01-01_01.00.00.nc ${f} --record 2)
  cppmpas_gpu_props(gpu_dycore_MW_output60_${f} FIXTURES_REQUIRED gpu_dycore_60min_MW LABELS long)
endforeach()
# the JW baroclinic wave on the GPU: ten steps against MPAS and the CPU build, and (label long) the 24 h output and
# the 24:07:30 restart
add_test(NAME gpu_dycore_run_JW COMMAND ${GPU} --clean ${W}/gpu_dycore_JW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_JW' && mkdir -p '${W}/gpu_dycore_JW' && '${GEXE}' run '${INIT_JW}' '${W}/gpu_dycore_JW' --namelist '${REF_JW}/steps/namelist.atmosphere' --steps 10")
cppmpas_gpu_props(gpu_dycore_run_JW FIXTURES_SETUP gpu_dycore_JW)
set_tests_properties(gpu_dycore_run_JW PROPERTIES TIMEOUT 900)
set(step 0)
foreach(stamp IN LISTS DYCORE_JW_STAMPS)
  foreach(f IN LISTS DYCORE_MW_FIELDS)
    add_test(NAME gpu_dycore_JW_step${step}_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${REF_JW}/steps/step.0000-01-01_${stamp}.nc ${W}/gpu_dycore_JW/step.0000-01-01_${stamp}.nc ${f})
    cppmpas_gpu_props(gpu_dycore_JW_step${step}_${f} FIXTURES_REQUIRED gpu_dycore_JW)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME gpu_dycore_JW_mpas_compare COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_JW}/steps ${W}/gpu_dycore_JW ${W}/gpu_dycore_JW_compare.json 110)
add_test(NAME gpu_dycore_JW_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_JW ${W}/gpu_dycore_JW ${W}/gpu_dycore_JW_vs_cpu.json 110)
cppmpas_gpu_props(gpu_dycore_JW_mpas_compare FIXTURES_REQUIRED gpu_dycore_JW)
cppmpas_gpu_props(gpu_dycore_JW_vs_cpu FIXTURES_REQUIRED "gpu_dycore_JW;dycore_JW")
add_test(NAME gpu_dycore_run_long_JW COMMAND ${GPU} --clean ${W}/gpu_dycore_long_JW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_JW' && mkdir -p '${W}/gpu_dycore_long_JW' && '${GEXE}' run '${INIT_JW}' '${W}/gpu_dycore_long_JW' --namelist '${REF_JW}/steps/namelist.atmosphere' --steps 193 --every 0 --write-at 192,193 --write-fields ${DYCORE_LONG_LIST}")
cppmpas_gpu_props(gpu_dycore_run_long_JW FIXTURES_SETUP gpu_dycore_long_JW LABELS long)
set_tests_properties(gpu_dycore_run_long_JW PROPERTIES TIMEOUT 3600)
foreach(f IN LISTS DYCORE_RESTART_FIELDS)
  add_test(NAME gpu_dycore_JW_restart_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${RST_JW}
    ${W}/gpu_dycore_long_JW/state.0000-01-02_00.07.30.nc ${f})
  cppmpas_gpu_props(gpu_dycore_JW_restart_${f} FIXTURES_REQUIRED gpu_dycore_long_JW LABELS long)
endforeach()
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME gpu_dycore_JW_output24h_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${REF_JW}/forecast/output.nc
    ${W}/gpu_dycore_long_JW/state.0000-01-02_00.00.00.nc ${f} --record 1)
  cppmpas_gpu_props(gpu_dycore_JW_output24h_${f} FIXTURES_REQUIRED gpu_dycore_long_JW LABELS long)
endforeach()
# the MW restart run on the GPU: from the reference's 00:30:06 restart file, step 0 against the restart stream and
# (label long) 01:00:00 against output.nc record 2
add_test(NAME gpu_dycore_restart0_run_MW COMMAND ${GPU} --clean ${W}/gpu_dycore_restart0_MW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_restart0_MW' && mkdir -p '${W}/gpu_dycore_restart0_MW' && '${GEXE}' run '${RST_MW}' '${W}/gpu_dycore_restart0_MW' --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields ${DYCORE_RESTART0_LIST}")
cppmpas_gpu_props(gpu_dycore_restart0_run_MW FIXTURES_SETUP gpu_dycore_restart0_MW)
foreach(f IN LISTS DYCORE_RESTART0_FIELDS)
  add_test(NAME gpu_dycore_restart0_MW_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${RST_MW}
    ${W}/gpu_dycore_restart0_MW/state.0000-01-01_00.30.06.nc ${f})
  cppmpas_gpu_props(gpu_dycore_restart0_MW_${f} FIXTURES_REQUIRED gpu_dycore_restart0_MW)
endforeach()
add_test(NAME gpu_dycore_restart_run_long_MW COMMAND ${GPU} --clean ${W}/gpu_dycore_restart_long_MW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_restart_long_MW' && mkdir -p '${W}/gpu_dycore_restart_long_MW' && '${GEXE}' run '${RST_MW}' '${W}/gpu_dycore_restart_long_MW' --namelist '${NML_RST_MW}' --steps 299 --every 0 --write-at 299 --write-fields ${DYCORE_OUTPUT_LIST}")
cppmpas_gpu_props(gpu_dycore_restart_run_long_MW FIXTURES_SETUP gpu_dycore_restart_long_MW LABELS long)
set_tests_properties(gpu_dycore_restart_run_long_MW PROPERTIES TIMEOUT 1800)
foreach(f IN LISTS DYCORE_OUTPUT_FIELDS)
  add_test(NAME gpu_dycore_restart_MW_output60_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_MW}/forecast/output.nc ${W}/gpu_dycore_restart_long_MW/state.0000-01-01_01.00.00.nc ${f} --record 2)
  cppmpas_gpu_props(gpu_dycore_restart_MW_output60_${f} FIXTURES_REQUIRED gpu_dycore_restart_long_MW LABELS long)
endforeach()
# the supercell on the GPU (scalar transport, perturbation mixing, Kessler as kernels): ten steps against MPAS and the
# CPU build, and (label long) the 30-min output and the 30:03 restart
add_test(NAME gpu_dycore_run_SC COMMAND ${GPU} --clean ${W}/gpu_dycore_SC -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_SC' && mkdir -p '${W}/gpu_dycore_SC' && '${GEXE}' run '${INIT_SC}' '${W}/gpu_dycore_SC' --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 10")
cppmpas_gpu_props(gpu_dycore_run_SC FIXTURES_SETUP gpu_dycore_SC)
set_tests_properties(gpu_dycore_run_SC PROPERTIES TIMEOUT 900)
set(step 0)
foreach(stamp IN LISTS DYCORE_SC_STAMPS)
  foreach(f IN LISTS DYCORE_SC_FIELDS)
    add_test(NAME gpu_dycore_SC_step${step}_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${REF_SC}/steps/step.0000-01-01_${stamp}.nc ${W}/gpu_dycore_SC/step.0000-01-01_${stamp}.nc ${f})
    cppmpas_gpu_props(gpu_dycore_SC_step${step}_${f} FIXTURES_REQUIRED gpu_dycore_SC)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME gpu_dycore_SC_mpas_compare COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_SC}/steps ${W}/gpu_dycore_SC ${W}/gpu_dycore_SC_compare.json 132)
add_test(NAME gpu_dycore_SC_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_SC ${W}/gpu_dycore_SC ${W}/gpu_dycore_SC_vs_cpu.json 132)
cppmpas_gpu_props(gpu_dycore_SC_mpas_compare FIXTURES_REQUIRED gpu_dycore_SC)
cppmpas_gpu_props(gpu_dycore_SC_vs_cpu FIXTURES_REQUIRED "gpu_dycore_SC;dycore_SC")
add_test(NAME gpu_dycore_run_long_SC COMMAND ${GPU} --clean ${W}/gpu_dycore_long_SC -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_SC' && mkdir -p '${W}/gpu_dycore_long_SC' && '${GEXE}' run '${INIT_SC}' '${W}/gpu_dycore_long_SC' --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 601 --every 0 --write-at 600,601 --write-fields ${DYCORE_SC_LONG_LIST}")
cppmpas_gpu_props(gpu_dycore_run_long_SC FIXTURES_SETUP gpu_dycore_long_SC LABELS long)
set_tests_properties(gpu_dycore_run_long_SC PROPERTIES TIMEOUT 3600)
foreach(f IN LISTS DYCORE_SC_RESTART_FIELDS)
  add_test(NAME gpu_dycore_SC_restart_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${RST_SC}
    ${W}/gpu_dycore_long_SC/state.0000-01-01_00.30.03.nc ${f})
  cppmpas_gpu_props(gpu_dycore_SC_restart_${f} FIXTURES_REQUIRED gpu_dycore_long_SC LABELS long)
endforeach()
foreach(f IN LISTS DYCORE_SC_OUTPUT_FIELDS)
  add_test(NAME gpu_dycore_SC_output30_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${OUT_SC}
    ${W}/gpu_dycore_long_SC/state.0000-01-01_00.30.00.nc ${f} --record 1)
  cppmpas_gpu_props(gpu_dycore_SC_output30_${f} FIXTURES_REQUIRED gpu_dycore_long_SC LABELS long)
endforeach()

# SCLES and SCTKE on the GPU (calculate_n2, les_models and the LES parts of the dissipation routines as kernels,
# core_atmosphere/atm_dissipation_models.cpp): steps 0-10 against MPAS per step and field and against the CPU build's
# step files; (label long) the 601-step run's checkpoint and 00:30 output and the restart run's 01:00 output, as the
# CPU tests above
foreach(case SCLES SCTKE)
  set(REF ${REF_${case}})
  add_test(NAME gpu_dycore_run_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${case}' && mkdir -p '${W}/gpu_dycore_${case}' && '${GEXE}' run '${REF}/init/supercell_init.nc' '${W}/gpu_dycore_${case}' --namelist '${REF}/steps/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 10")
  cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
  set_tests_properties(gpu_dycore_run_${case} PROPERTIES TIMEOUT 900)
  set(step 0)
  foreach(stamp IN LISTS DYCORE_SC_STAMPS)
    add_test(NAME gpu_dycore_${case}_steps_all_${step} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${REF}/steps/step.0000-01-01_${stamp}.nc ${W}/gpu_dycore_${case}/step.0000-01-01_${stamp}.nc ${DYCORE_LES_FIELD_LIST})
    cppmpas_gpu_props(gpu_dycore_${case}_steps_all_${step} FIXTURES_REQUIRED gpu_dycore_${case})
    math(EXPR step "${step} + 1")
  endforeach()
  add_test(NAME gpu_dycore_${case}_mpas_compare COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF}/steps ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_compare.json 143)
  cppmpas_gpu_props(gpu_dycore_${case}_mpas_compare FIXTURES_REQUIRED gpu_dycore_${case})
  add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${case} ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_vs_cpu.json 143)
  cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
  add_test(NAME gpu_dycore_run_long_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_long_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_long_${case}' && mkdir -p '${W}/gpu_dycore_long_${case}' && '${GEXE}' run '${REF}/init/supercell_init.nc' '${W}/gpu_dycore_long_${case}' --namelist '${REF}/steps/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 601 --every 0 --write-at 600,601 --write-fields ${DYCORE_LES_LONG_LIST}")
  cppmpas_gpu_props(gpu_dycore_run_long_${case} FIXTURES_SETUP gpu_dycore_long_${case} LABELS long)
  set_tests_properties(gpu_dycore_run_long_${case} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${case}_all COMMAND ${GPU} -- ${CMAKE_COMMAND} -E env sh -c
    "${Python3_EXECUTABLE} -I '${T}/compare_arrays.py' '${REF}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/gpu_dycore_long_${case}/state.0000-01-01_00.30.03.nc' ${DYCORE_LES_RESTART_LIST} && ${Python3_EXECUTABLE} -I '${T}/compare_arrays.py' '${REF}/forecast/output.nc' '${W}/gpu_dycore_long_${case}/state.0000-01-01_00.30.00.nc' ${DYCORE_LES_OUTPUT_LIST} --record 1")
  cppmpas_gpu_props(gpu_dycore_${case}_all FIXTURES_REQUIRED gpu_dycore_long_${case} LABELS long)
  add_test(NAME gpu_dycore_restart_run_long_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_restart_long_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_restart_long_${case}' && mkdir -p '${W}/gpu_dycore_restart_long_${case}' && '${GEXE}' run '${REF}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/gpu_dycore_restart_long_${case}' --namelist '${CMAKE_SOURCE_DIR}/tests/namelists/${case}_restart/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 599 --every 0 --write-at 599 --write-fields ${DYCORE_LES_OUTPUT_LIST}")
  cppmpas_gpu_props(gpu_dycore_restart_run_long_${case} FIXTURES_SETUP gpu_dycore_restart_long_${case} LABELS long)
  set_tests_properties(gpu_dycore_restart_run_long_${case} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_restart_${case}_all COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py ${REF}/forecast/output.nc
    ${W}/gpu_dycore_restart_long_${case}/state.0000-01-01_01.00.00.nc ${DYCORE_LES_OUTPUT_LIST} --record 2)
  cppmpas_gpu_props(gpu_dycore_restart_${case}_all FIXTURES_REQUIRED gpu_dycore_restart_long_${case} LABELS long)
endforeach()

# RG with the mesoscale_reference physics on the GPU (the physics drivers and schemes and the radiation as kernels; the
# host parts listed above): the 12 steps of dycore_run_RG against MPAS (step
# files per field and through tools/mpas_compare.py, the 01:10 restart and the 1 h / 2 h histories per field) and the
# step files against the CPU build's; the forecast run's streams of rg-004 (diag 00:00 with l_diags, histories,
# restart); and (label long) RG24's 19 stream files against rg24-001
add_test(NAME gpu_dycore_run_RG COMMAND ${GPU} --clean ${W}/gpu_dycore_RG -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RG' && mkdir -p '${W}/gpu_dycore_RG' && '${GEXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/gpu_dycore_RG' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 12 --write-at 6,7,12 --write-fields ${DYCORE_RG_LONG_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RG FIXTURES_SETUP gpu_dycore_RG)
set_tests_properties(gpu_dycore_run_RG PROPERTIES TIMEOUT 1800)
set(step 0)
foreach(stamp IN LISTS DYCORE_RG_STAMPS)
  foreach(f IN LISTS DYCORE_RG_FIELDS)
    add_test(NAME gpu_dycore_RG_step${step}_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${REF_RG}/steps/step.2026-10-12_${stamp}.nc ${W}/gpu_dycore_RG/step.2026-10-12_${stamp}.nc ${f})
    cppmpas_gpu_props(gpu_dycore_RG_step${step}_${f} FIXTURES_REQUIRED gpu_dycore_RG)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME gpu_dycore_RG_mpas_compare COMMAND ${GPU} --clean ${W}/gpu_dycore_RG_steps -- ${CMAKE_COMMAND} -E env sh -c
  "set -e; rm -rf '${W}/gpu_dycore_RG_steps' && mkdir -p '${W}/gpu_dycore_RG_steps' && for s in ${DYCORE_RG_STAMP_WORDS}; do ln -s '${W}/gpu_dycore_RG/step.2026-10-12_'$s.nc '${W}/gpu_dycore_RG_steps/'; done && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RG}/steps' '${W}/gpu_dycore_RG_steps' '${W}/gpu_dycore_RG_compare.json' 165")
cppmpas_gpu_props(gpu_dycore_RG_mpas_compare FIXTURES_REQUIRED gpu_dycore_RG)
# the step files of steps 0-10 only (both directories also hold the steps 11-12 and the --write-at state files)
add_test(NAME gpu_dycore_RG_vs_cpu COMMAND ${GPU} --clean ${W}/gpu_dycore_RG_vs_cpu_steps -- ${CMAKE_COMMAND} -E env sh -c
  "set -e; rm -rf '${W}/gpu_dycore_RG_vs_cpu_steps' '${W}/gpu_dycore_RG_vs_cpu_ref' && mkdir -p '${W}/gpu_dycore_RG_vs_cpu_steps' '${W}/gpu_dycore_RG_vs_cpu_ref' && for s in ${DYCORE_RG_STAMP_WORDS}; do ln -s '${W}/gpu_dycore_RG/step.2026-10-12_'$s.nc '${W}/gpu_dycore_RG_vs_cpu_steps/' && ln -s '${W}/dycore_RG/step.2026-10-12_'$s.nc '${W}/gpu_dycore_RG_vs_cpu_ref/'; done && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${W}/gpu_dycore_RG_vs_cpu_ref' '${W}/gpu_dycore_RG_vs_cpu_steps' '${W}/gpu_dycore_RG_vs_cpu.json' 165")
cppmpas_gpu_props(gpu_dycore_RG_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RG;dycore_RG")
foreach(f IN LISTS DYCORE_RG_RESTART_FIELDS)
  add_test(NAME gpu_dycore_RG_restart_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/restart.2026-10-12_01.10.00.nc ${W}/gpu_dycore_RG/state.2026-10-12_01.10.00.nc ${f})
  cppmpas_gpu_props(gpu_dycore_RG_restart_${f} FIXTURES_REQUIRED gpu_dycore_RG)
endforeach()
foreach(f IN LISTS DYCORE_RG_HISTORY_FIELDS)
  add_test(NAME gpu_dycore_RG_history1h_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/history.2026-10-12_01.00.00.nc ${W}/gpu_dycore_RG/state.2026-10-12_01.00.00.nc ${f})
  add_test(NAME gpu_dycore_RG_history2h_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/history.2026-10-12_02.00.00.nc ${W}/gpu_dycore_RG/state.2026-10-12_02.00.00.nc ${f})
  cppmpas_gpu_props(gpu_dycore_RG_history1h_${f} gpu_dycore_RG_history2h_${f} FIXTURES_REQUIRED gpu_dycore_RG)
endforeach()
# RG's steps 0-10 against MPAS with CPPMPAS_ASYNC_DELAY (core/backend.hpp AsyncRegion): the device starts the launches
# of every region, and those after every wait inside one, 20 ms late, so a host statement of the physics driver or
# atm_srk3 that reads what a launch queued in the region writes, without a synchronize first, reads it before the
# launch ran, as on a GPU that other processes share (rrtmg_lwrad's layers: buffers sized by what the block held
# before, an illegal memory access in the radiation's stages)
add_test(NAME gpu_dycore_RG_async_delay COMMAND ${GPU} --clean ${W}/gpu_dycore_RG_delay -- ${CMAKE_COMMAND} -E env
  CPPMPAS_ASYNC_DELAY=20000 sh -c
  "set -e; rm -rf '${W}/gpu_dycore_RG_delay' && mkdir -p '${W}/gpu_dycore_RG_delay' && '${GEXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/gpu_dycore_RG_delay' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RG}/steps' '${W}/gpu_dycore_RG_delay' '${W}/gpu_dycore_RG_delay.json' 165")
cppmpas_gpu_props(gpu_dycore_RG_async_delay)
set_tests_properties(gpu_dycore_RG_async_delay PROPERTIES TIMEOUT 1800)
# The radiation-replay dump (CPPMPAS_RADIATION_DUMP) of RG's steps 1-4 from the GPU run with CPPMPAS_ASYNC_DELAY:
# write_radiation_dump reads on the host the inputs and outputs the radiation's launches wrote in physics_driver's
# AsyncRegion, after a synchronize; each dumped call (00:00, 00:30) replayed on the CPU (test_radiation_replay) must
# give the dumped outputs at tolerance 0. Without the synchronize the dump holds the longwave outputs as they were
# before the delayed launches ran.
add_test(NAME gpu_radiation_dump_RG_async_delay COMMAND ${GPU} --clean ${W}/gpu_rdump_RG_delay -- ${CMAKE_COMMAND} -E env
  CPPMPAS_ASYNC_DELAY=20000 sh -c
  "set -e; rm -rf '${W}/gpu_rdump_RG_delay' && mkdir -p '${W}/gpu_rdump_RG_delay/run' && CPPMPAS_RADIATION_DUMP='${W}/gpu_rdump_RG_delay' '${GEXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/gpu_rdump_RG_delay/run' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 4 --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && for t in 0 1800; do '$<TARGET_FILE:test_radiation_replay>' '${W}/gpu_rdump_RG_delay/radiation.'$t'.bin' '${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin' '${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin'; done")
cppmpas_gpu_props(gpu_radiation_dump_RG_async_delay)
set_tests_properties(gpu_radiation_dump_RG_async_delay PROPERTIES TIMEOUT 1800)
add_test(NAME gpu_dycore_run_RG_streams COMMAND ${GPU} --clean ${W}/gpu_dycore_RG_streams -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RG_streams' && mkdir -p '${W}/gpu_dycore_RG_streams' && '${GEXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/gpu_dycore_RG_streams' --namelist '${REF_RG}/forecast/namelist.atmosphere' --streams '${REF_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RG_streams FIXTURES_SETUP gpu_dycore_RG_streams)
set_tests_properties(gpu_dycore_run_RG_streams PROPERTIES TIMEOUT 1800)
foreach(file IN LISTS RG_STREAM_FILES)
  add_test(NAME gpu_dycore_RG_streams_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RG}/forecast/${file}.nc ${W}/gpu_dycore_RG_streams/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RG_streams_${file} FIXTURES_REQUIRED gpu_dycore_RG_streams)
endforeach()
add_test(NAME gpu_dycore_RG_streams_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RG}/forecast ${W}/gpu_dycore_RG_streams ${W}/gpu_dycore_RG_streams.json 5 702)
cppmpas_gpu_props(gpu_dycore_RG_streams_all FIXTURES_REQUIRED gpu_dycore_RG_streams)
# RGL on the GPU (the boundary module's kernels, the regional branches): the steps run and the 24 h forecast against
# mpas842-dbl-rgl-001, and the steps against the CPU build's
add_test(NAME gpu_dycore_run_RGL COMMAND ${GPU} --clean ${W}/gpu_dycore_RGL -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGL' && mkdir -p '${W}/gpu_dycore_RGL' && '${GEXE}' run '${REF_RGL}/init/rgl.init.nc' '${W}/gpu_dycore_RGL' --namelist '${REF_RGL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGL FIXTURES_SETUP gpu_dycore_RGL)
add_test(NAME gpu_dycore_RGL_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGL}/steps
  ${W}/gpu_dycore_RGL ${W}/gpu_dycore_RGL_compare.json 165)
cppmpas_gpu_props(gpu_dycore_RGL_steps FIXTURES_REQUIRED gpu_dycore_RGL)
add_test(NAME gpu_dycore_RGL_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGL ${W}/gpu_dycore_RGL ${W}/gpu_dycore_RGL_vs_cpu.json 165)
cppmpas_gpu_props(gpu_dycore_RGL_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGL;dycore_RGL")
add_test(NAME gpu_dycore_run_RGL_streams COMMAND ${GPU} --clean ${W}/gpu_dycore_RGL_streams -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGL_streams' && mkdir -p '${W}/gpu_dycore_RGL_streams' && '${GEXE}' run '${REF_RGL}/init/rgl.init.nc' '${W}/gpu_dycore_RGL_streams' --namelist '${REF_RGL}/forecast/namelist.atmosphere' --streams '${REF_RGL}/forecast/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGL_streams FIXTURES_SETUP gpu_dycore_RGL_streams)
add_test(NAME gpu_dycore_RGL_streams_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGL}/forecast ${W}/gpu_dycore_RGL_streams ${W}/gpu_dycore_RGL_streams.json 15 1772)
cppmpas_gpu_props(gpu_dycore_RGL_streams_all FIXTURES_REQUIRED gpu_dycore_RGL_streams)
# RGLR on the GPU (label long): the restart run of dycore_run_RGLR_restart with cppmpas_gpu (the boundary records
# re-read at 09:00 from the lbc_in stream's reference time), against mpas842-dbl-rglr-001 and the CPU build's files
add_test(NAME gpu_dycore_run_RGLR_restart COMMAND ${GPU} --clean ${W}/gpu_dycore_RGLR_restart -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGLR_restart' && mkdir -p '${W}/gpu_dycore_RGLR_restart' && '${GEXE}' run '${REF_RGLR}/forecast/restart.2026-10-12_09.00.00.nc' '${W}/gpu_dycore_RGLR_restart' --namelist '${REF_RGLR}/restart/namelist.atmosphere' --streams '${REF_RGLR}/restart/streams.atmosphere' --lbc-dir '${REF_RGLR}/lbc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGLR_restart FIXTURES_SETUP gpu_dycore_RGLR_restart LABELS long)
set_tests_properties(gpu_dycore_run_RGLR_restart PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGLR_restart_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGLR}/restart ${W}/gpu_dycore_RGLR_restart ${W}/gpu_dycore_RGLR_restart.json 11 1336)
cppmpas_gpu_props(gpu_dycore_RGLR_restart_all FIXTURES_REQUIRED gpu_dycore_RGLR_restart LABELS long)
add_test(NAME gpu_dycore_RGLR_restart_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGLR_restart ${W}/gpu_dycore_RGLR_restart ${W}/gpu_dycore_RGLR_restart_vs_cpu.json 11 1336)
cppmpas_gpu_props(gpu_dycore_RGLR_restart_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGLR_restart;dycore_RGLR_restart"
  LABELS long)
# RGCPL and RGCPLR on the GPU (label long): the forecast of dycore_run_RGCPL_streams and the restart run of
# dycore_run_RGCPLR_restart with cppmpas_gpu (the convection_permitting physics on the limited-area mesh; no device code
# of their own), against the references and the CPU build's files
foreach(run RGCPL_streams RGCPLR_restart)
  if(run STREQUAL "RGCPL_streams")
    set(ref ${REF_RGCPL})
    set(input ${REF_RGCPL}/init/rgl.init.nc)
    set(dir forecast)
    set(nfiles 15)
    set(nvars 1823)
  else()
    set(ref ${REF_RGCPLR})
    set(input ${REF_RGCPLR}/forecast/restart.2026-10-12_09.00.00.nc)
    set(dir restart)
    set(nfiles 11)
    set(nvars 1387)
  endif()
  add_test(NAME gpu_dycore_run_${run} COMMAND ${GPU} --clean ${W}/gpu_dycore_${run} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${run}' && mkdir -p '${W}/gpu_dycore_${run}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_${run}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --lbc-dir '${ref}/lbc' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${ref}/tables'")
  cppmpas_gpu_props(gpu_dycore_run_${run} FIXTURES_SETUP gpu_dycore_${run} LABELS long)
  set_tests_properties(gpu_dycore_run_${run} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${run}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/${dir} ${W}/gpu_dycore_${run} ${W}/gpu_dycore_${run}.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_${run}_all FIXTURES_REQUIRED gpu_dycore_${run} LABELS long)
  add_test(NAME gpu_dycore_${run}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${run} ${W}/gpu_dycore_${run} ${W}/gpu_dycore_${run}_vs_cpu.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_${run}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${run};dycore_${run}" LABELS long)
endforeach()
# RGKF on the GPU (Kain-Fritsch's column kernel, one thread per column with its arrays in the column work buffer,
# the launch's columns interleaved):
# the steps run against mpas842-dbl-rgkf-001 and the CPU build's, the 24 h forecast and the restart run from 12:00
add_test(NAME gpu_dycore_run_RGKF COMMAND ${GPU} --clean ${W}/gpu_dycore_RGKF -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGKF' && mkdir -p '${W}/gpu_dycore_RGKF' && '${GEXE}' run '${REF_RGKF}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGKF' --namelist '${REF_RGKF}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGKF FIXTURES_SETUP gpu_dycore_RGKF)
add_test(NAME gpu_dycore_RGKF_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF_RGKF}/steps
  ${W}/gpu_dycore_RGKF ${W}/gpu_dycore_RGKF_compare.json 165)
cppmpas_gpu_props(gpu_dycore_RGKF_steps FIXTURES_REQUIRED gpu_dycore_RGKF)
add_test(NAME gpu_dycore_RGKF_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGKF ${W}/gpu_dycore_RGKF ${W}/gpu_dycore_RGKF_vs_cpu.json 165)
cppmpas_gpu_props(gpu_dycore_RGKF_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGKF;dycore_RGKF")
add_test(NAME gpu_dycore_run_RGKF_streams COMMAND ${GPU} --clean ${W}/gpu_dycore_RGKF_streams -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGKF_streams' && mkdir -p '${W}/gpu_dycore_RGKF_streams' && '${GEXE}' run '${REF_RGKF}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGKF_streams' --namelist '${REF_RGKF}/forecast/namelist.atmosphere' --streams '${REF_RGKF}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGKF_streams FIXTURES_SETUP gpu_dycore_RGKF_streams LABELS long)
set_tests_properties(gpu_dycore_run_RGKF_streams PROPERTIES TIMEOUT 7200)
add_test(NAME gpu_dycore_RGKF_streams_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGKF}/forecast ${W}/gpu_dycore_RGKF_streams ${W}/gpu_dycore_RGKF_streams.json 16 2074)
cppmpas_gpu_props(gpu_dycore_RGKF_streams_all FIXTURES_REQUIRED gpu_dycore_RGKF_streams LABELS long)
add_test(NAME gpu_dycore_run_RGKF_restart COMMAND ${GPU} --clean ${W}/gpu_dycore_RGKF_restart -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGKF_restart' && mkdir -p '${W}/gpu_dycore_RGKF_restart' && '${GEXE}' run '${REF_RGKF}/forecast/restart.2026-10-12_12.00.00.nc' '${W}/gpu_dycore_RGKF_restart' --namelist '${REF_RGKF}/restart/namelist.atmosphere' --streams '${REF_RGKF}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGKF_restart FIXTURES_SETUP gpu_dycore_RGKF_restart LABELS long)
set_tests_properties(gpu_dycore_run_RGKF_restart PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGKF_restart_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGKF}/restart ${W}/gpu_dycore_RGKF_restart ${W}/gpu_dycore_RGKF_restart.json 9 1131)
cppmpas_gpu_props(gpu_dycore_RGKF_restart_all FIXTURES_REQUIRED gpu_dycore_RGKF_restart LABELS long)
# RGSST, RGOV and RGOFF on the GPU (the surface update, the physics alarms and buckets, the schemes switched off and
# cld_incidence run in device kernels of the physics driver): the steps against the reference and the CPU build's,
# the forecast and the restart run against the reference (label long)
# Optional: SCALARS <list> (default qv,qc,qr,qi,qs,qg), THOMPSON (--thompson <ref>/tables), STEPVARS <n> (default 165)
function(cppmpas_gpu_rg_case case ref steps_extra run_extra restart nf nv nrf nrv)
  cmake_parse_arguments(O "THOMPSON" "SCALARS;STEPVARS;INIT" "" ${ARGN})
  if(NOT O_INIT)
    set(O_INIT x1.10242.init.nc)
  endif()
  if(NOT O_SCALARS)
    set(O_SCALARS qv,qc,qr,qi,qs,qg)
  endif()
  if(NOT O_STEPVARS)
    set(O_STEPVARS 165)
  endif()
  set(o "--scalars ${O_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  if(O_THOMPSON)
    string(APPEND o " --thompson '${ref}/tables'")
  endif()
  set(d ${W}/gpu_dycore_${case})
  add_test(NAME gpu_dycore_run_${case} COMMAND ${GPU} --clean ${d} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${d}' && mkdir -p '${d}' && '${GEXE}' run '${ref}/init/${O_INIT}' '${d}' --namelist '${ref}/steps/namelist.atmosphere' ${steps_extra} --steps 10 ${o}")
  cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
  add_test(NAME gpu_dycore_${case}_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${d} ${d}_compare.json ${O_STEPVARS})
  cppmpas_gpu_props(gpu_dycore_${case}_steps FIXTURES_REQUIRED gpu_dycore_${case})
  add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${case} ${d} ${d}_vs_cpu.json ${O_STEPVARS})
  cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
  foreach(phase streams restart)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/${O_INIT})
      set(dir forecast)
      set(n ${nf})
      set(v ${nv})
    else()
      set(input ${ref}/forecast/${restart})
      set(dir restart)
      set(n ${nrf})
      set(v ${nrv})
    endif()
    add_test(NAME gpu_dycore_run_${case}_${phase} COMMAND ${GPU} --clean ${d}_${phase} -- ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${d}_${phase}' && mkdir -p '${d}_${phase}' && '${GEXE}' run '${input}' '${d}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' ${run_extra} --every 0 ${o}")
    cppmpas_gpu_props(gpu_dycore_run_${case}_${phase} FIXTURES_SETUP gpu_dycore_${case}_${phase} LABELS long)
    set_tests_properties(gpu_dycore_run_${case}_${phase} PROPERTIES TIMEOUT 7200)
    add_test(NAME gpu_dycore_${case}_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${d}_${phase} ${d}_${phase}.json ${n} ${v})
    cppmpas_gpu_props(gpu_dycore_${case}_${phase}_all FIXTURES_REQUIRED gpu_dycore_${case}_${phase} LABELS long)
  endforeach()
endfunction()
cppmpas_gpu_rg_case(RGSST ${REF_RGSST}
  "--sfc-streams '${REF_RGSST}/steps/streams.atmosphere' --sfc-dir '${REF_RGSST}/sfc'" "--sfc-dir '${REF_RGSST}/sfc'"
  restart.2026-10-13_00.00.00.nc 28 3336 17 1960)
cppmpas_gpu_rg_case(RGOV ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgov-001/RGOV "" "" restart.2026-10-12_12.00.00.nc 16 2068 9 1128)
cppmpas_gpu_rg_case(RGOFF ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgoff-001/RGOFF "" "" restart.2026-10-12_12.00.00.nc 16 2022 9 1101)
# RGOFF's switches one at a time (RGOS*, RGCPOS*; above) on the GPU
foreach(_p IN LISTS RGOS_PARTS)
  list(GET RGOS_VARS_${_p} 0 _fv)
  list(GET RGOS_VARS_${_p} 1 _rv)
  cppmpas_gpu_rg_case(RGOS${_p} ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgos${RGOS_REL_${_p}}-001/RGOS${_p} "" ""
    restart.2026-10-12_12.00.00.nc 16 ${_fv} 9 ${_rv})
  if(NOT _p STREQUAL "YSU")
    list(GET RGCPOS_VARS_${_p} 0 _fv)
    list(GET RGCPOS_VARS_${_p} 1 _rv)
    cppmpas_gpu_rg_case(RGCPOS${_p} ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpos${RGOS_REL_${_p}}-001/RGCPOS${_p} "" ""
      restart.2026-10-12_12.00.00.nc 16 ${_fv} 9 ${_rv} SCALARS qv,qc,qr,qi,qs,qg,ni,nr THOMPSON STEPVARS 187)
  endif()
endforeach()
# RGURB on the GPU: the Noah-MP column and init kernels with sf_urban_physics = 1 (NoahmpPools::sf_urban_physics)
cppmpas_gpu_rg_case(RGURB ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgurb-001/RGURB "" "" restart.2026-10-12_12.00.00.nc 16 2198 9 1193
  INIT x1.40962.init.nc)
# RGIAU on the GPU: atm_add_tend_anal_incr's three kernels (core_atmosphere/atm_iau.cpp) on the device; the increments
# read on the host into managed memory; the links of iau_links_RGIAU
list(LENGTH RGIAU_FORECAST_FILES _nf)
list(LENGTH RGIAU_RESTART_FILES _nrf)
cppmpas_gpu_rg_case(RGIAU ${REF_RGIAU}
  "--iau-streams '${REF_RGIAU}/steps/streams.atmosphere' --iau-dir '${RGIAU_LINKS}'" "--iau-dir '${RGIAU_LINKS}'"
  restart.2026-10-12_03.10.00.nc ${_nf} ${RGIAU_FORECAST_VARS} ${_nrf} ${RGIAU_RESTART_VARS})
foreach(_t gpu_dycore_run_RGIAU gpu_dycore_run_RGIAU_streams gpu_dycore_run_RGIAU_restart)
  set_tests_properties(${_t} PROPERTIES FIXTURES_REQUIRED iau_RGIAU)
endforeach()
# the same three sets with convection_permitting (RGCPSST, RGCPOV, RGCPOFF)
cppmpas_gpu_rg_case(RGCPSST ${REF_RGCPSST}
  "--sfc-streams '${REF_RGCPSST}/steps/streams.atmosphere' --sfc-dir '${REF_RGCPSST}/sfc'" "--sfc-dir '${REF_RGCPSST}/sfc'"
  restart.2026-10-13_00.00.00.nc 28 3436 17 2017 SCALARS ${RGCP_SCALARS} THOMPSON STEPVARS 187)
cppmpas_gpu_rg_case(RGCPOV ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpov-001/RGCPOV "" "" restart.2026-10-12_12.00.00.nc 16
  2160 9 1177 SCALARS ${RGCP_SCALARS} THOMPSON STEPVARS 187)
cppmpas_gpu_rg_case(RGCPOFF ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpoff-001/RGCPOFF "" "" restart.2026-10-12_12.00.00.nc 16
  2094 9 1140 SCALARS ${RGCP_SCALARS} THOMPSON STEPVARS 187)
# RGOV's cadences one part at a time (RGCD*, RGCPCD*; above) on the GPU
foreach(_p IN LISTS RGCD_PARTS)
  list(GET RGCD_VARS_${_p} 0 _fv)
  list(GET RGCD_VARS_${_p} 1 _rv)
  cppmpas_gpu_rg_case(RGCD${_p} ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcd${RGCD_REL_${_p}}-001/RGCD${_p} "" ""
    restart.2026-10-12_12.00.00.nc 16 ${_fv} 9 ${_rv})
  list(GET RGCPCD_VARS_${_p} 0 _fv)
  list(GET RGCPCD_VARS_${_p} 1 _rv)
  cppmpas_gpu_rg_case(RGCPCD${_p} ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpcd${RGCD_REL_${_p}}-001/RGCPCD${_p} "" ""
    restart.2026-10-12_12.00.00.nc 16 ${_fv} 9 ${_rv} SCALARS ${RGCP_SCALARS} THOMPSON STEPVARS 187)
endforeach()
# RGSST's surface updates one or two at a time (RGSU*, RGCPSU*; above) on the GPU
foreach(_p IN LISTS RGSU_PARTS)
  string(TOLOWER ${_p} _l)
  foreach(_s RG RGCP)
    string(TOLOWER ${_s} _sl)
    set(_ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${_sl}su${_l}-001/${_s}SU${_p})
    set(_se "")
    set(_re "")
    if(_p MATCHES "S")
      set(_se "--sfc-streams '${_ref}/steps/streams.atmosphere' --sfc-dir '${_ref}/sfc'")
      set(_re "--sfc-dir '${_ref}/sfc'")
    endif()
    list(GET ${_s}SU_VARS 0 _sv)
    list(GET ${_s}SU_VARS 1 _fv)
    list(GET ${_s}SU_VARS 2 _rv)
    if(_s STREQUAL "RG")
      cppmpas_gpu_rg_case(${_s}SU${_p} ${_ref} "${_se}" "${_re}" restart.2026-10-13_00.00.00.nc 28 ${_fv} 17 ${_rv})
    else()
      cppmpas_gpu_rg_case(${_s}SU${_p} ${_ref} "${_se}" "${_re}" restart.2026-10-13_00.00.00.nc 28 ${_fv} 17 ${_rv}
        SCALARS ${RGCP_SCALARS} THOMPSON STEPVARS ${_sv})
    endif()
  endforeach()
endforeach()
add_test(NAME gpu_dycore_run_long_RG24 COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RG24 -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RG24' && mkdir -p '${W}/gpu_dycore_long_RG24' && '${GEXE}' run '${REF_RG24}/init/x1.10242.init.nc' '${W}/gpu_dycore_long_RG24' --namelist '${REF_RG24}/forecast/namelist.atmosphere' --streams '${REF_RG24}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_long_RG24 FIXTURES_SETUP gpu_dycore_long_RG24 LABELS long)
set_tests_properties(gpu_dycore_run_long_RG24 PROPERTIES TIMEOUT 7200)
foreach(file IN LISTS RG24_STREAM_FILES)
  add_test(NAME gpu_dycore_RG24_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RG24}/forecast/${file}.nc ${W}/gpu_dycore_long_RG24/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RG24_${file} FIXTURES_REQUIRED gpu_dycore_long_RG24 LABELS long)
endforeach()
add_test(NAME gpu_dycore_RG24_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RG24}/forecast ${W}/gpu_dycore_long_RG24 ${W}/gpu_dycore_long_RG24.json 19 2168)
cppmpas_gpu_props(gpu_dycore_RG24_all FIXTURES_REQUIRED gpu_dycore_long_RG24 LABELS long)
# RGSND on the GPU: the soundings read the managed arrays on the host after the step's launches (no device code)
add_test(NAME gpu_dycore_run_long_RGSND COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGSND -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGSND' && mkdir -p '${W}/gpu_dycore_long_RGSND' && '${GEXE}' run '${REF_RGSND}/init/x1.10242.init.nc' '${W}/gpu_dycore_long_RGSND' --namelist '${REF_RGSND}/forecast/namelist.atmosphere' --streams '${REF_RGSND}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_long_RGSND FIXTURES_SETUP gpu_dycore_long_RGSND LABELS long)
set_tests_properties(gpu_dycore_run_long_RGSND PROPERTIES TIMEOUT 7200)
add_test(NAME gpu_dycore_RGSND_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGSND}/forecast ${W}/gpu_dycore_long_RGSND ${W}/gpu_dycore_long_RGSND.json 19 2168)
cppmpas_gpu_props(gpu_dycore_RGSND_all FIXTURES_REQUIRED gpu_dycore_long_RGSND LABELS long)
add_test(NAME gpu_dycore_RGSND_soundings COMMAND ${GPU} -- ${PY} ${T}/compare_soundings.py ${REF_RGSND}/forecast
  ${W}/gpu_dycore_long_RGSND 275)
cppmpas_gpu_props(gpu_dycore_RGSND_soundings FIXTURES_REQUIRED gpu_dycore_long_RGSND LABELS long)
# RGCPSND and RGKFSND on the GPU, as RGSND
foreach(c RGCPSND RGKFSND)
  if(c STREQUAL "RGCPSND")
    set(args "--scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPSND}/tables'")
    set(nfiles 19)
    set(nvars 2227)
  else()
    set(args "--scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
    set(nfiles 16)
    set(nvars 2074)
  endif()
  add_test(NAME gpu_dycore_run_long_${c} COMMAND ${GPU} --clean ${W}/gpu_dycore_long_${c} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_long_${c}' && mkdir -p '${W}/gpu_dycore_long_${c}' && '${GEXE}' run '${REF_${c}}/init/x1.10242.init.nc' '${W}/gpu_dycore_long_${c}' --namelist '${REF_${c}}/forecast/namelist.atmosphere' --streams '${REF_${c}}/forecast/streams.atmosphere' ${args}")
  cppmpas_gpu_props(gpu_dycore_run_long_${c} FIXTURES_SETUP gpu_dycore_long_${c} LABELS long)
  set_tests_properties(gpu_dycore_run_long_${c} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_dycore_${c}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_${c}}/forecast ${W}/gpu_dycore_long_${c} ${W}/gpu_dycore_long_${c}.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_${c}_all FIXTURES_REQUIRED gpu_dycore_long_${c} LABELS long)
  add_test(NAME gpu_dycore_${c}_soundings COMMAND ${GPU} -- ${PY} ${T}/compare_soundings.py ${REF_${c}}/forecast
    ${W}/gpu_dycore_long_${c} 275)
  cppmpas_gpu_props(gpu_dycore_${c}_soundings FIXTURES_REQUIRED gpu_dycore_long_${c} LABELS long)
endforeach()
# RGR on the GPU: the restart run of dycore_run_RGR_restart with cppmpas_gpu (the restart stream's mesh, state and
# physics pools read on the host into managed memory, io/mpas_reader.hpp read_restart_pools; physics_init's restart
# branches), every file of mpas842-dbl-rgr-001's restart/ directory, and the five files against the CPU build's
add_test(NAME gpu_dycore_run_RGR_restart COMMAND ${GPU} --clean ${W}/gpu_dycore_RGR -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGR' && mkdir -p '${W}/gpu_dycore_RGR' && '${GEXE}' run '${REF_RGR}/forecast/restart.2026-10-12_01.10.00.nc' '${W}/gpu_dycore_RGR' --namelist '${REF_RGR}/restart/namelist.atmosphere' --streams '${REF_RGR}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGR_restart FIXTURES_SETUP gpu_dycore_RGR)
set_tests_properties(gpu_dycore_run_RGR_restart PROPERTIES TIMEOUT 1800)
foreach(file IN LISTS RGR_STREAM_FILES)
  add_test(NAME gpu_dycore_RGR_restart_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGR}/restart/${file}.nc ${W}/gpu_dycore_RGR/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGR_restart_${file} FIXTURES_REQUIRED gpu_dycore_RGR)
endforeach()
add_test(NAME gpu_dycore_RGR_restart_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGR}/restart ${W}/gpu_dycore_RGR ${W}/gpu_dycore_RGR.json 5 712)
cppmpas_gpu_props(gpu_dycore_RGR_restart_all FIXTURES_REQUIRED gpu_dycore_RGR)
add_test(NAME gpu_dycore_RGR_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGR ${W}/gpu_dycore_RGR ${W}/gpu_dycore_RGR_vs_cpu.json 5 712)
cppmpas_gpu_props(gpu_dycore_RGR_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGR;dycore_RGR")
# RGR24 on the GPU (label long): dycore_run_long_RGR24 with cppmpas_gpu, against mpas842-dbl-rgr24-001 and the CPU
# build's files
add_test(NAME gpu_dycore_run_long_RGR24 COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGR24 -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGR24' && mkdir -p '${W}/gpu_dycore_long_RGR24' && '${GEXE}' run '${REF_RGR24}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/gpu_dycore_long_RGR24' --namelist '${REF_RGR24}/restart/namelist.atmosphere' --streams '${REF_RGR24}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_long_RGR24 FIXTURES_SETUP gpu_dycore_long_RGR24 LABELS long)
set_tests_properties(gpu_dycore_run_long_RGR24 PROPERTIES TIMEOUT 3600)
foreach(file IN LISTS RGR24_STREAM_FILES)
  add_test(NAME gpu_dycore_RGR24_restart_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGR24}/restart/${file}.nc ${W}/gpu_dycore_long_RGR24/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGR24_restart_${file} FIXTURES_REQUIRED gpu_dycore_long_RGR24 LABELS long)
endforeach()
add_test(NAME gpu_dycore_RGR24_restart_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGR24}/restart ${W}/gpu_dycore_long_RGR24 ${W}/gpu_dycore_long_RGR24.json 7 ${RGR24_VARIABLES})
cppmpas_gpu_props(gpu_dycore_RGR24_restart_all FIXTURES_REQUIRED gpu_dycore_long_RGR24 LABELS long)
add_test(NAME gpu_dycore_RGR24_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_long_RGR24 ${W}/gpu_dycore_long_RGR24 ${W}/gpu_dycore_RGR24_vs_cpu.json 7 ${RGR24_VARIABLES})
cppmpas_gpu_props(gpu_dycore_RGR24_vs_cpu FIXTURES_REQUIRED "gpu_dycore_long_RGR24;dycore_long_RGR24" LABELS long)
# RGOML on the GPU (driver_oml1d's kernel, physics/mpas_atmphys_driver_oml.cpp): the steps against the reference and
# the CPU build's; (label long) the forecast and the restart run against the reference and the CPU build's files
add_test(NAME gpu_dycore_run_RGOML COMMAND ${GPU} --clean ${W}/gpu_dycore_RGOML -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGOML' && mkdir -p '${W}/gpu_dycore_RGOML' && '${GEXE}' run '${REF_RGOML}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGOML' --namelist '${REF_RGOML}/steps/namelist.atmosphere' --steps 10 ${RGOML_OPTS}")
cppmpas_gpu_props(gpu_dycore_run_RGOML FIXTURES_SETUP gpu_dycore_RGOML)
add_test(NAME gpu_dycore_RGOML_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGOML}/steps ${W}/gpu_dycore_RGOML ${W}/gpu_dycore_RGOML_compare.json ${RGOML_STEPVARS})
cppmpas_gpu_props(gpu_dycore_RGOML_steps FIXTURES_REQUIRED gpu_dycore_RGOML)
add_test(NAME gpu_dycore_RGOML_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGOML ${W}/gpu_dycore_RGOML ${W}/gpu_dycore_RGOML_vs_cpu.json ${RGOML_STEPVARS})
cppmpas_gpu_props(gpu_dycore_RGOML_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGOML;dycore_RGOML")
foreach(phase forecast restart)
  if(phase STREQUAL "forecast")
    set(input ${REF_RGOML}/init/x1.10242.init.nc)
    set(n 19)
    set(nvars ${RGOML_FORECAST_VARIABLES})
  else()
    set(input ${REF_RGOML}/forecast/restart.2026-10-12_12.10.00.nc)
    set(n 7)
    set(nvars ${RGOML_RESTART_VARIABLES})
  endif()
  set(d ${W}/gpu_dycore_long_RGOML_${phase})
  add_test(NAME gpu_dycore_run_long_RGOML_${phase} COMMAND ${GPU} --clean ${d} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${d}' && mkdir -p '${d}' && '${GEXE}' run '${input}' '${d}' --namelist '${REF_RGOML}/${phase}/namelist.atmosphere' --streams '${REF_RGOML}/${phase}/streams.atmosphere' --every 0 ${RGOML_OPTS}")
  cppmpas_gpu_props(gpu_dycore_run_long_RGOML_${phase} FIXTURES_SETUP gpu_dycore_long_RGOML_${phase} LABELS long)
  set_tests_properties(gpu_dycore_run_long_RGOML_${phase} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_dycore_RGOML_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${REF_RGOML}/${phase} ${d} ${d}.json ${n} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGOML_${phase}_all FIXTURES_REQUIRED gpu_dycore_long_RGOML_${phase} LABELS long)
  add_test(NAME gpu_dycore_RGOML_${phase}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${W}/dycore_long_RGOML_${phase} ${d} ${d}_vs_cpu.json ${n} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGOML_${phase}_vs_cpu FIXTURES_REQUIRED
    "gpu_dycore_long_RGOML_${phase};dycore_long_RGOML_${phase}" LABELS long)
endforeach()

# The single-option cases of mesoscale_reference on RG24's package (cppmpas-data ci/rgovl, ci/rgmpg; the options in
# physics/mpas_atmphys_control.cpp check_physics_supported): the RRTMG cloud overlap 'none', 'random', 'maximum' and
# 'exponential_random' (RGOVLN, RGOVLR, RGOVLM, RGOVLX: mpas842-dbl-rgovl-001), 'exponential' and the two exponential
# overlaps with config_radt_cld_dcorrlen = 'latitude_varying' (RGOVLE, RGOVLEL, RGOVLXL: mpas842-dbl-rgove-001;
# module_ra_rrtmg.cpp mcica_subcol, libmvec's alpha lanes for 'exponential'), config_microphysics_top = 15000
# (RGMPT: mp_top_level below RG's 30 km top, microphysics_to_MPAS's branches above it), config_n_microp = 3 (RGNMIC:
# MPAS reads it nowhere) (mpas842-dbl-rgmpg-001): steps 0-10 and (label long) the 6 h forecast (7 files);
# config_greeness_update = '05:00:00' (RGGRN, mpas842-dbl-rgmpg-001): steps 0-10, the 30 h forecast (23 files; the
# update at 25:00 reads 2026-10-13) and the restart run from its 15:10 checkpoint to 30:00 (9 files; the alarm rings
# at 15:10, 20:10 and 25:10). Every file and variable of the reference's forecast/ and restart/ directories and
# restart_timestamp; the namelists in tests/namelists/<case> are the reference's. GPU: the same runs on the GPU build
# against the reference and against the CPU build's (the overlap in the RRTMG kernels, mp_top_level in the
# microphysics kernels; no new kernel)
# Optional (the year-end cases): SCALARS <list> (default qv,qc,qr,qi,qs,qg), THOMPSON (--thompson <ref>/tables),
# STEPVARS <n> (default 165), TIMEOUT <s> of the long runs (default 7200), ARGS <options> of every run and STEPARGS
# <options> of the steps run (@REF@: the case's reference directory)
function(cppmpas_rg_option case tag ffiles fvars)
  cmake_parse_arguments(O "THOMPSON" "RESTART;RFILES;RVARS;SCALARS;STEPVARS;TIMEOUT" "ARGS;STEPARGS" ${ARGN})
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(nml ${CMAKE_SOURCE_DIR}/tests/namelists/${case})
  if(NOT O_SCALARS)
    set(O_SCALARS qv,qc,qr,qi,qs,qg)
  endif()
  if(NOT O_STEPVARS)
    set(O_STEPVARS 165)
  endif()
  if(NOT O_TIMEOUT)
    set(O_TIMEOUT 7200)
  endif()
  string(REPLACE ";" " " O_ARGS "${O_ARGS}")
  string(REPLACE ";" " " O_STEPARGS "${O_STEPARGS}")
  string(REPLACE "@REF@" "${ref}" O_ARGS "${O_ARGS}")
  string(REPLACE "@REF@" "${ref}" O_STEPARGS "${O_STEPARGS}")
  set(o "--scalars ${O_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  if(O_THOMPSON)
    string(APPEND o " --thompson '${ref}/tables'")
  endif()
  if(O_ARGS)
    string(APPEND o " ${O_ARGS}")
  endif()
  set(phases forecast)
  set(cmp "cmp '${nml}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${nml}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere'")
  if(O_RESTART)
    list(APPEND phases restart)
    string(APPEND cmp " && cmp '${nml}/restart/namelist.atmosphere' '${ref}/restart/namelist.atmosphere'")
  endif()
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c "${cmp}")
  foreach(gpu "" "gpu_")
    set(d ${W}/${gpu}dycore_${case})
    if(gpu)
      set(exe "${GEXE}")
      set(pre ${GPU} --clean ${d} --)
      set(cpre ${GPU} --)
    else()
      set(exe "${EXE}")
      set(pre)
      set(cpre)
    endif()
    add_test(NAME ${gpu}dycore_run_${case} COMMAND ${pre} ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${d}' && mkdir -p '${d}' && '${exe}' run '${ref}/init/x1.10242.init.nc' '${d}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${o} ${O_STEPARGS}")
    add_test(NAME ${gpu}dycore_${case}_steps COMMAND ${cpre} ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/steps ${d} ${d}_compare.json ${O_STEPVARS})
    foreach(phase IN LISTS phases)
      if(phase STREQUAL "forecast")
        set(input ${ref}/init/x1.10242.init.nc)
        set(n ${ffiles})
        set(v ${fvars})
      else()
        set(input ${ref}/forecast/${O_RESTART})
        set(n ${O_RFILES})
        set(v ${O_RVARS})
      endif()
      set(dl ${W}/${gpu}dycore_long_${case}_${phase})
      set(lpre)
      if(gpu)
        set(lpre ${GPU} --clean ${dl} --)
      endif()
      add_test(NAME ${gpu}dycore_run_long_${case}_${phase} COMMAND ${lpre} ${CMAKE_COMMAND} -E env sh -c
        "rm -rf '${dl}' && mkdir -p '${dl}' && '${exe}' run '${input}' '${dl}' --namelist '${ref}/${phase}/namelist.atmosphere' --streams '${ref}/${phase}/streams.atmosphere' --every 0 ${o}")
      add_test(NAME ${gpu}dycore_${case}_${phase}_all COMMAND ${cpre} ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
        ${ref}/${phase} ${dl} ${dl}.json ${n} ${v})
      if(gpu)
        cppmpas_gpu_props(gpu_dycore_run_long_${case}_${phase} FIXTURES_SETUP gpu_dycore_long_${case}_${phase} LABELS long)
        set_tests_properties(gpu_dycore_run_long_${case}_${phase} PROPERTIES TIMEOUT ${O_TIMEOUT})
        cppmpas_gpu_props(gpu_dycore_${case}_${phase}_all FIXTURES_REQUIRED gpu_dycore_long_${case}_${phase} LABELS long)
        add_test(NAME gpu_dycore_${case}_${phase}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
          ${CPPMPAS_MPAS_COMPARE} ${W}/dycore_long_${case}_${phase} ${dl} ${dl}_vs_cpu.json ${n} ${v})
        cppmpas_gpu_props(gpu_dycore_${case}_${phase}_vs_cpu FIXTURES_REQUIRED
          "gpu_dycore_long_${case}_${phase};dycore_long_${case}_${phase}" LABELS long)
      else()
        set_tests_properties(dycore_run_long_${case}_${phase} PROPERTIES FIXTURES_SETUP dycore_long_${case}_${phase}
          TIMEOUT ${O_TIMEOUT} LABELS long)
        set_tests_properties(dycore_${case}_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_long_${case}_${phase}
          LABELS long)
      endif()
    endforeach()
    if(gpu)
      cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
      cppmpas_gpu_props(gpu_dycore_${case}_steps FIXTURES_REQUIRED gpu_dycore_${case})
      add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
        ${W}/dycore_${case} ${d} ${d}_vs_cpu.json ${O_STEPVARS})
      cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
    else()
      set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 3600)
      set_tests_properties(dycore_${case}_steps PROPERTIES FIXTURES_REQUIRED dycore_${case})
    endif()
  endforeach()
endfunction()
foreach(_c RGOVLN RGOVLR RGOVLM RGOVLX)
  cppmpas_rg_option(${_c} mpas842-dbl-rgovl-001 7 920)
endforeach()
foreach(_c RGOVLE RGOVLEL RGOVLXL)
  cppmpas_rg_option(${_c} mpas842-dbl-rgove-001 7 920)
endforeach()
foreach(_c RGMPT RGNMIC)
  cppmpas_rg_option(${_c} mpas842-dbl-rgmpg-001 7 920)
endforeach()
cppmpas_rg_option(RGGRN mpas842-dbl-rgmpg-001 23 2584 RESTART restart.2026-10-12_15.10.00.nc RFILES 9 RVARS 1128)
# RGOVLELYE (mpas842-dbl-rgovlelye-001, cppmpas-data ci/rgovlelye): RGOVLEL from 2025-01-01_00:00:00 (RG's analysis
# staged under that time): the McICA decorrelation length's juldat <= 181 (RL:858-862, RS:912-916; RGOVLEL's
# October start takes juldat > 181); steps 0-10 and the 6 h forecast
cppmpas_rg_option(RGOVLELYE mpas842-dbl-rgovlelye-001 7 920)
# The year end (cppmpas-data ci/rgye, ci/rgsstye): RG's package from 2024-12-30_00:00:00 (day 365 of the leap year
# 2024) across December 31 (day 366) into January 1 2025: the monthly climatologies' months 12 and 1
# (physics/mpas_atmphys_landuse.cpp monthly_interp_to_date), the ozone climatology's year wrap and leap day
# (mpas_atmphys_radiation.cpp o3climatology_months), the landuse season of a December cold start. Steps 0-10, the 49 h
# forecast (26 files: history every 7 h, diagnostics every 3 h, the restart at 2024-12-31_18:00) and the restart run
# from it to 49:00 across the year end (3 files)
set(_ye restart.2024-12-31_18.00.00.nc)
cppmpas_rg_option(RGYE mpas842-dbl-rgye-001 26 2941 RESTART ${_ye} RFILES 3 RVARS 504 TIMEOUT 14400)
# RGCAMYE: RGYE with the CAM radiation (physics/mpas_atmphys_radiation_cam.cpp: the ozone and aerosol year wrap and
# leap day, the CO2 pair of 2024 and 2025, xtime_s modulo one day at 24:00 and 48:00: abstot / absnxt / emstot zeroed
# and recomputed on that step by the CAM alarm)
cppmpas_rg_option(RGCAMYE mpas842-dbl-rgcamye-001 26 2941 RESTART ${_ye} RFILES 3 RVARS 504 TIMEOUT 14400)
# RGCPYE: RGYE with convection_permitting (the tables phase: the reference's Thompson tables)
cppmpas_rg_option(RGCPYE mpas842-dbl-rgcpye-001 26 2998 RESTART ${_ye} RFILES 3 RVARS 547 TIMEOUT 14400 THOMPSON
  SCALARS ${RGCP_SCALARS} STEPVARS 187)
# RGCPNMPYE: RGCPYE with Noah-MP (physics/mpas_atmphys_driver_lsm_noahmp.cpp: the year length 366 then 365;
# noahmp/noahmp_water.hpp: the phenology's months 12 and 1 north of the equator; the south's wrap in June and July is
# refused)
cppmpas_rg_option(RGCPNMPYE mpas842-dbl-rgcpnmpye-001 26 3063 RESTART ${_ye} RFILES 3 RVARS 612 TIMEOUT 14400 THOMPSON
  SCALARS ${RGCP_SCALARS} STEPVARS 187)
# RGSSTYE: RGSST's package with config_dt = 595 s for 2_00:15:40 (292 steps; history every 73 steps, diagnostics at the
# first step after every 3 h, the 'surface' stream every 6 h from the reference's sfc/ file): the deep-soil update's
# end of the year at 2024-12-31_23:55:50 with two days accumulated (physics/mpas_atmphys_update_surface.cpp), in the
# forecast and in the restart run from the checkpoint at 2024-12-31_00:17:45 (its accumulators read back; 11 files).
# tyear_mean, tyear_accum and ndays_accum are restart-stream fields only: the restart run's checkpoint at its end
# (2025-01-01_00:15:40) holds the end of the year's values, the forecast's only checkpoint is before it
set(REF_RGSSTYE ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgsstye-001/RGSSTYE)
cppmpas_rg_option(RGSSTYE mpas842-dbl-rgsstye-001 23 2644 RESTART restart.2024-12-31_00.17.45.nc RFILES 11 RVARS 1336
  TIMEOUT 14400 ARGS --sfc-dir '@REF@/sfc' STEPARGS --sfc-streams '@REF@/steps/streams.atmosphere')
# the deep-soil end of the year after a checkpoint with ndays_accum = 0 in a cell (RGSSTYE's restart file, its first
# value set to 0): the restart run's first end of a day is the end of the year, 0 / 0 (tools/cppmpas.cpp run)
add_test(NAME err_deepsoil_restart_zero COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/err_deepsoil_restart_zero'; rm -rf \"$d\"; mkdir -p \"$d/out\"; ${Python3_EXECUTABLE} -I '${T}/fp32_edit_init.py' '${REF_RGSSTYE}/forecast/restart.2024-12-31_00.17.45.nc' \"$d/restart.2024-12-31_00.17.45.nc\" set ndays_accum 0 && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"config_deepsoiltemp_update = true with the end of the year at 2024-12-31_23:55:50 before any end of a day\" '${EXE}' run \"$d/restart.2024-12-31_00.17.45.nc\" \"$d/out\" --namelist '${REF_RGSSTYE}/restart/namelist.atmosphere' --streams '${REF_RGSSTYE}/restart/streams.atmosphere' --sfc-dir '${REF_RGSSTYE}/sfc' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(err_deepsoil_restart_zero PROPERTIES FIXTURES_REQUIRED work_dir)

# RGCP with the convection_permitting physics on the GPU (Thompson, Grell-Freitas, MYNN PBL and surface layer as
# kernels; their level arrays in the column work buffer, core/column_work.hpp): the tests of dycore_run_RGCP on the
# GPU build's run (steps 0-10 per field and through tools/mpas_compare.py, the 01:10 restart and the 1 h / 2 h
# histories per field) and its step files against the CPU build's; the same 10 steps with the column kernels in
# launches of at most 1000 columns (CPPMPAS_COLUMN_CHUNK: 11 launches, the last of 242); the forecast run's streams of
# rgcp-001; and (label long) RGCP24's 19 stream files against rgcp24-001
add_test(NAME gpu_dycore_run_RGCP COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCP -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGCP' && mkdir -p '${W}/gpu_dycore_RGCP' && '${GEXE}' run '${REF_RGCP}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGCP' --namelist '${REF_RGCP}/steps/namelist.atmosphere' --scalars ${RGCP_SCALARS} --steps 12 --write-at 6,7,12 --write-fields ${DYCORE_RGCP_LONG_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP}/tables'")
cppmpas_gpu_props(gpu_dycore_run_RGCP FIXTURES_SETUP gpu_dycore_RGCP)
set_tests_properties(gpu_dycore_run_RGCP PROPERTIES TIMEOUT 1800)
set(step 0)
foreach(stamp IN LISTS DYCORE_RG_STAMPS)
  foreach(f IN LISTS DYCORE_RGCP_FIELDS)
    add_test(NAME gpu_dycore_RGCP_step${step}_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
      ${REF_RGCP}/steps/step.2026-10-12_${stamp}.nc ${W}/gpu_dycore_RGCP/step.2026-10-12_${stamp}.nc ${f})
    cppmpas_gpu_props(gpu_dycore_RGCP_step${step}_${f} FIXTURES_REQUIRED gpu_dycore_RGCP)
  endforeach()
  math(EXPR step "${step} + 1")
endforeach()
add_test(NAME gpu_dycore_RGCP_mpas_compare COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCP_steps -- ${CMAKE_COMMAND} -E env sh -c
  "set -e; rm -rf '${W}/gpu_dycore_RGCP_steps' && mkdir -p '${W}/gpu_dycore_RGCP_steps' && for s in ${DYCORE_RG_STAMP_WORDS}; do ln -s '${W}/gpu_dycore_RGCP/step.2026-10-12_'$s.nc '${W}/gpu_dycore_RGCP_steps/'; done && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RGCP}/steps' '${W}/gpu_dycore_RGCP_steps' '${W}/gpu_dycore_RGCP_compare.json' 187")
cppmpas_gpu_props(gpu_dycore_RGCP_mpas_compare FIXTURES_REQUIRED gpu_dycore_RGCP)
# the step files of steps 0-10 only (both directories also hold the steps 11-12 and the --write-at state files)
add_test(NAME gpu_dycore_RGCP_vs_cpu COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCP_vs_cpu_steps -- ${CMAKE_COMMAND} -E env sh -c
  "set -e; rm -rf '${W}/gpu_dycore_RGCP_vs_cpu_steps' '${W}/gpu_dycore_RGCP_vs_cpu_ref' && mkdir -p '${W}/gpu_dycore_RGCP_vs_cpu_steps' '${W}/gpu_dycore_RGCP_vs_cpu_ref' && for s in ${DYCORE_RG_STAMP_WORDS}; do ln -s '${W}/gpu_dycore_RGCP/step.2026-10-12_'$s.nc '${W}/gpu_dycore_RGCP_vs_cpu_steps/' && ln -s '${W}/dycore_RGCP/step.2026-10-12_'$s.nc '${W}/gpu_dycore_RGCP_vs_cpu_ref/'; done && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${W}/gpu_dycore_RGCP_vs_cpu_ref' '${W}/gpu_dycore_RGCP_vs_cpu_steps' '${W}/gpu_dycore_RGCP_vs_cpu.json' 187")
cppmpas_gpu_props(gpu_dycore_RGCP_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGCP;dycore_RGCP")
foreach(f IN LISTS DYCORE_RGCP_RESTART_FIELDS)
  add_test(NAME gpu_dycore_RGCP_restart_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_RGCP}/forecast/restart.2026-10-12_01.10.00.nc ${W}/gpu_dycore_RGCP/state.2026-10-12_01.10.00.nc ${f})
  cppmpas_gpu_props(gpu_dycore_RGCP_restart_${f} FIXTURES_REQUIRED gpu_dycore_RGCP)
endforeach()
foreach(f IN LISTS DYCORE_RGCP_HISTORY_FIELDS)
  add_test(NAME gpu_dycore_RGCP_history1h_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_RGCP}/forecast/history.2026-10-12_01.00.00.nc ${W}/gpu_dycore_RGCP/state.2026-10-12_01.00.00.nc ${f})
  add_test(NAME gpu_dycore_RGCP_history2h_${f} COMMAND ${GPU} -- ${PY} ${T}/compare_arrays.py
    ${REF_RGCP}/forecast/history.2026-10-12_02.00.00.nc ${W}/gpu_dycore_RGCP/state.2026-10-12_02.00.00.nc ${f})
  cppmpas_gpu_props(gpu_dycore_RGCP_history1h_${f} gpu_dycore_RGCP_history2h_${f} FIXTURES_REQUIRED gpu_dycore_RGCP)
endforeach()
add_test(NAME gpu_dycore_RGCP_chunk1000 COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCP_chunk -- ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_CHUNK=1000 sh -c
  "set -e; rm -rf '${W}/gpu_dycore_RGCP_chunk' && mkdir -p '${W}/gpu_dycore_RGCP_chunk' && '${GEXE}' run '${REF_RGCP}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGCP_chunk' --namelist '${REF_RGCP}/steps/namelist.atmosphere' --scalars ${RGCP_SCALARS} --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP}/tables' && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RGCP}/steps' '${W}/gpu_dycore_RGCP_chunk' '${W}/gpu_dycore_RGCP_chunk.json' 187")
cppmpas_gpu_props(gpu_dycore_RGCP_chunk1000)
set_tests_properties(gpu_dycore_RGCP_chunk1000 PROPERTIES TIMEOUT 1800)
add_test(NAME gpu_dycore_run_RGCP_streams COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCP_streams -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGCP_streams' && mkdir -p '${W}/gpu_dycore_RGCP_streams' && '${GEXE}' run '${REF_RGCP}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGCP_streams' --namelist '${REF_RGCP}/forecast/namelist.atmosphere' --streams '${REF_RGCP}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP}/tables'")
cppmpas_gpu_props(gpu_dycore_run_RGCP_streams FIXTURES_SETUP gpu_dycore_RGCP_streams)
set_tests_properties(gpu_dycore_run_RGCP_streams PROPERTIES TIMEOUT 1800)
foreach(file IN LISTS RG_STREAM_FILES)
  add_test(NAME gpu_dycore_RGCP_streams_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCP}/forecast/${file}.nc ${W}/gpu_dycore_RGCP_streams/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGCP_streams_${file} FIXTURES_REQUIRED gpu_dycore_RGCP_streams)
endforeach()
add_test(NAME gpu_dycore_RGCP_streams_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP}/forecast ${W}/gpu_dycore_RGCP_streams ${W}/gpu_dycore_RGCP_streams.json 5 749)
cppmpas_gpu_props(gpu_dycore_RGCP_streams_all FIXTURES_REQUIRED gpu_dycore_RGCP_streams)
add_test(NAME gpu_dycore_run_long_RGCP24 COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGCP24 -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGCP24' && mkdir -p '${W}/gpu_dycore_long_RGCP24' && '${GEXE}' run '${REF_RGCP24}/init/x1.10242.init.nc' '${W}/gpu_dycore_long_RGCP24' --namelist '${REF_RGCP24}/forecast/namelist.atmosphere' --streams '${REF_RGCP24}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP24}/tables'")
cppmpas_gpu_props(gpu_dycore_run_long_RGCP24 FIXTURES_SETUP gpu_dycore_long_RGCP24 LABELS long)
set_tests_properties(gpu_dycore_run_long_RGCP24 PROPERTIES TIMEOUT 7200)
foreach(file IN LISTS RG24_STREAM_FILES)
  add_test(NAME gpu_dycore_RGCP24_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCP24}/forecast/${file}.nc ${W}/gpu_dycore_long_RGCP24/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGCP24_${file} FIXTURES_REQUIRED gpu_dycore_long_RGCP24 LABELS long)
endforeach()
add_test(NAME gpu_dycore_RGCP24_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP24}/forecast ${W}/gpu_dycore_long_RGCP24 ${W}/gpu_dycore_long_RGCP24.json 19 2227)
cppmpas_gpu_props(gpu_dycore_RGCP24_all FIXTURES_REQUIRED gpu_dycore_long_RGCP24 LABELS long)
# RGCPR on the GPU (label long): dycore_run_long_RGCPR with cppmpas_gpu, against mpas842-dbl-rgcpr-001 and the CPU
# build's files
add_test(NAME gpu_dycore_run_long_RGCPR COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGCPR -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGCPR' && mkdir -p '${W}/gpu_dycore_long_RGCPR' && '${GEXE}' run '${REF_RGCPR}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/gpu_dycore_long_RGCPR' --namelist '${REF_RGCPR}/restart/namelist.atmosphere' --streams '${REF_RGCPR}/restart/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPR}/tables'")
cppmpas_gpu_props(gpu_dycore_run_long_RGCPR FIXTURES_SETUP gpu_dycore_long_RGCPR LABELS long)
set_tests_properties(gpu_dycore_run_long_RGCPR PROPERTIES TIMEOUT 7200)
foreach(file IN LISTS RGR24_STREAM_FILES)
  add_test(NAME gpu_dycore_RGCPR_restart_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPR}/restart/${file}.nc ${W}/gpu_dycore_long_RGCPR/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGCPR_restart_${file} FIXTURES_REQUIRED gpu_dycore_long_RGCPR LABELS long)
endforeach()
add_test(NAME gpu_dycore_RGCPR_restart_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPR}/restart ${W}/gpu_dycore_long_RGCPR ${W}/gpu_dycore_long_RGCPR.json 7 ${RGCPR_VARIABLES})
cppmpas_gpu_props(gpu_dycore_RGCPR_restart_all FIXTURES_REQUIRED gpu_dycore_long_RGCPR LABELS long)
add_test(NAME gpu_dycore_RGCPR_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_long_RGCPR ${W}/gpu_dycore_long_RGCPR ${W}/gpu_dycore_RGCPR_vs_cpu.json 7 ${RGCPR_VARIABLES})
cppmpas_gpu_props(gpu_dycore_RGCPR_vs_cpu FIXTURES_REQUIRED "gpu_dycore_long_RGCPR;dycore_long_RGCPR" LABELS long)

# The larger meshes on the GPU: the tests of cppmpas_mesh_case / cppmpas_mesh_long and of RGDT, RGDEF and RGCP120
# above, on the CUDA build's runs. x1.40962 (40962 cells, 122880 edges) and x5.30210 (30210 cells, the meshScaling*
# arrays and the per-cell dx_p of the variable resolution) are the first meshes past x1.10242 on the device. Per short
# case: steps 0-10 against MPAS (every variable of every step file) and against the CPU build's step files, and the
# forecast run's stream files and restart_timestamp; the long runs (label long) every file of the reference's forecast
# directory. A long case's files are not compared with the CPU build's: its CPU tests compare the same files with the
# same reference at tolerance 0.
function(cppmpas_gpu_mesh_case case tag mesh restart)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  add_test(NAME gpu_dycore_run_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${case}' && mkdir -p '${W}/gpu_dycore_${case}' && '${GEXE}' run '${ref}/init/${mesh}.init.nc' '${W}/gpu_dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
  set_tests_properties(gpu_dycore_run_${case} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${case}_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_compare.json 165)
  cppmpas_gpu_props(gpu_dycore_${case}_steps FIXTURES_REQUIRED gpu_dycore_${case})
  add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${case} ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_vs_cpu.json 165)
  cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
  set(files diag.2026-10-12_00.00.00 history.2026-10-12_00.00.00 history.2026-10-12_01.00.00
    history.2026-10-12_02.00.00 restart.2026-10-12_${restart})
  add_test(NAME gpu_dycore_run_${case}_streams COMMAND ${GPU} --clean ${W}/gpu_dycore_${case}_streams -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${case}_streams' && mkdir -p '${W}/gpu_dycore_${case}_streams' && '${GEXE}' run '${ref}/init/${mesh}.init.nc' '${W}/gpu_dycore_${case}_streams' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_${case}_streams FIXTURES_SETUP gpu_dycore_${case}_streams)
  set_tests_properties(gpu_dycore_run_${case}_streams PROPERTIES TIMEOUT 3600)
  foreach(file IN LISTS files)
    add_test(NAME gpu_dycore_${case}_streams_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${ref}/forecast/${file}.nc ${W}/gpu_dycore_${case}_streams/${file}.nc)
    cppmpas_gpu_props(gpu_dycore_${case}_streams_${file} FIXTURES_REQUIRED gpu_dycore_${case}_streams)
  endforeach()
  add_test(NAME gpu_dycore_${case}_streams_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${W}/gpu_dycore_${case}_streams ${W}/gpu_dycore_${case}_streams.json 5 702)
  cppmpas_gpu_props(gpu_dycore_${case}_streams_all FIXTURES_REQUIRED gpu_dycore_${case}_streams)
endfunction()
cppmpas_gpu_mesh_case(RG120 mpas842-dbl-rg120-001 x1.40962 01.12.00)
cppmpas_gpu_mesh_case(RGV48 mpas842-dbl-rgv48-001 x5.30210 01.04.00)
# RGNMP on the GPU (the Noah-MP column kernel in the column work buffer): steps 0-10 against rgnmp-001 and against the
# CPU build's (dycore_run_RGNMP), and (label long) the 24 h forecast and the restart run from 12:00, every file
set(REF_RGNMP ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgnmp-001/RGNMP)
add_test(NAME gpu_dycore_run_RGNMP COMMAND ${GPU} --clean ${W}/gpu_dycore_RGNMP -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGNMP' && mkdir -p '${W}/gpu_dycore_RGNMP' && '${GEXE}' run '${REF_RGNMP}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGNMP' --namelist '${REF_RGNMP}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGNMP FIXTURES_SETUP gpu_dycore_RGNMP)
set_tests_properties(gpu_dycore_run_RGNMP PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGNMP_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGNMP}/steps ${W}/gpu_dycore_RGNMP ${W}/gpu_dycore_RGNMP_compare.json 165)
cppmpas_gpu_props(gpu_dycore_RGNMP_steps FIXTURES_REQUIRED gpu_dycore_RGNMP)
add_test(NAME gpu_dycore_RGNMP_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGNMP ${W}/gpu_dycore_RGNMP ${W}/gpu_dycore_RGNMP_vs_cpu.json 165)
cppmpas_gpu_props(gpu_dycore_RGNMP_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGNMP;dycore_RGNMP")
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGNMP}/init/x1.10242.init.nc)
    set(dir forecast)
    set(nfiles 16)
    set(nvars 2198)
  else()
    set(input ${REF_RGNMP}/forecast/restart.2026-10-12_12.00.00.nc)
    set(dir restart)
    set(nfiles 9)
    set(nvars 1193)
  endif()
  add_test(NAME gpu_dycore_run_RGNMP_${phase} COMMAND ${GPU} --clean ${W}/gpu_dycore_RGNMP_${phase} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_RGNMP_${phase}' && mkdir -p '${W}/gpu_dycore_RGNMP_${phase}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_RGNMP_${phase}' --namelist '${REF_RGNMP}/${dir}/namelist.atmosphere' --streams '${REF_RGNMP}/${dir}/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_RGNMP_${phase} FIXTURES_SETUP gpu_dycore_RGNMP_${phase} LABELS long)
  set_tests_properties(gpu_dycore_run_RGNMP_${phase} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_dycore_RGNMP_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGNMP}/${dir} ${W}/gpu_dycore_RGNMP_${phase} ${W}/gpu_dycore_RGNMP_${phase}.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGNMP_${phase}_all FIXTURES_REQUIRED gpu_dycore_RGNMP_${phase} LABELS long)
endforeach()
# RGNMA ... RGNMH on the GPU (the Noah-MP column kernel with their options: the soil composition of soil 2 and 3,
# PedoTransferSR2006 and the MPAS revision's branches in the column): as RGNMP's GPU tests
foreach(case IN LISTS RGNM_CASES)
  set(ref ${CPPMPAS_REFS_DIR}/${RGNM_TAG_${case}}/${case})
  add_test(NAME gpu_dycore_run_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${case}' && mkdir -p '${W}/gpu_dycore_${case}' && '${GEXE}' run '${ref}/init/x1.10242.init.nc' '${W}/gpu_dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
  set_tests_properties(gpu_dycore_run_${case} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${case}_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_compare.json 165)
  cppmpas_gpu_props(gpu_dycore_${case}_steps FIXTURES_REQUIRED gpu_dycore_${case})
  add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${case} ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_vs_cpu.json 165)
  cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
  foreach(phase streams restart)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/x1.10242.init.nc)
      set(dir forecast)
      set(nfiles 16)
      set(nvars 2198)
    else()
      set(input ${ref}/forecast/restart.2026-10-12_12.00.00.nc)
      set(dir restart)
      set(nfiles 9)
      set(nvars 1193)
    endif()
    add_test(NAME gpu_dycore_run_${case}_${phase} COMMAND ${GPU} --clean ${W}/gpu_dycore_${case}_${phase} -- ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/gpu_dycore_${case}_${phase}' && mkdir -p '${W}/gpu_dycore_${case}_${phase}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_${case}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
    cppmpas_gpu_props(gpu_dycore_run_${case}_${phase} FIXTURES_SETUP gpu_dycore_${case}_${phase} LABELS long)
    set_tests_properties(gpu_dycore_run_${case}_${phase} PROPERTIES TIMEOUT 7200)
    add_test(NAME gpu_dycore_${case}_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${W}/gpu_dycore_${case}_${phase} ${W}/gpu_dycore_${case}_${phase}.json ${nfiles} ${nvars})
    cppmpas_gpu_props(gpu_dycore_${case}_${phase}_all FIXTURES_REQUIRED gpu_dycore_${case}_${phase} LABELS long)
  endforeach()
endforeach()
# RGCFT and RGSFC on the GPU (cal_cldfra3's column kernel with its arrays in the column work buffer; SFCLAY1D one
# point per thread): steps 0-10 against the reference and against the CPU build's, and (label long) the 24 h forecast
# and the restart run from 12:00, every file
set(RGCFT_NVARS_streams 2068)
set(RGCFT_NVARS_restart 1128)
set(RGSFC_NVARS_streams 2068)
set(RGSFC_NVARS_restart 1128)
foreach(case RGCFT RGSFC)
  string(TOLOWER ${case} lc)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}-001/${case})
  add_test(NAME gpu_dycore_run_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${case}' && mkdir -p '${W}/gpu_dycore_${case}' && '${GEXE}' run '${ref}/init/x1.10242.init.nc' '${W}/gpu_dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
  set_tests_properties(gpu_dycore_run_${case} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${case}_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_compare.json 165)
  cppmpas_gpu_props(gpu_dycore_${case}_steps FIXTURES_REQUIRED gpu_dycore_${case})
  add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${case} ${W}/gpu_dycore_${case} ${W}/gpu_dycore_${case}_vs_cpu.json 165)
  cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
  foreach(phase streams restart)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/x1.10242.init.nc)
      set(dir forecast)
      set(nfiles 16)
    else()
      set(input ${ref}/forecast/restart.2026-10-12_12.00.00.nc)
      set(dir restart)
      set(nfiles 9)
    endif()
    set(nvars ${${case}_NVARS_${phase}})
    add_test(NAME gpu_dycore_run_${case}_${phase} COMMAND ${GPU} --clean ${W}/gpu_dycore_${case}_${phase} -- ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/gpu_dycore_${case}_${phase}' && mkdir -p '${W}/gpu_dycore_${case}_${phase}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_${case}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
    cppmpas_gpu_props(gpu_dycore_run_${case}_${phase} FIXTURES_SETUP gpu_dycore_${case}_${phase} LABELS long)
    set_tests_properties(gpu_dycore_run_${case}_${phase} PROPERTIES TIMEOUT 7200)
    add_test(NAME gpu_dycore_${case}_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${W}/gpu_dycore_${case}_${phase} ${W}/gpu_dycore_${case}_${phase}.json ${nfiles} ${nvars})
    cppmpas_gpu_props(gpu_dycore_${case}_${phase}_all FIXTURES_REQUIRED gpu_dycore_${case}_${phase} LABELS long)
  endforeach()
endforeach()
# RGTDK on the GPU (the Tiedtke column kernel in the column work buffer, both passes): steps 0-10 against rgtdk-001
# and against the CPU build's (dycore_run_RGTDK), and (label long) the 24 h forecast and the restart run from 12:00,
# every file
set(REF_RGTDK ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgtdk-001/RGTDK)
add_test(NAME gpu_dycore_run_RGTDK COMMAND ${GPU} --clean ${W}/gpu_dycore_RGTDK -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGTDK' && mkdir -p '${W}/gpu_dycore_RGTDK' && '${GEXE}' run '${REF_RGTDK}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGTDK' --namelist '${REF_RGTDK}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGTDK FIXTURES_SETUP gpu_dycore_RGTDK)
set_tests_properties(gpu_dycore_run_RGTDK PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGTDK_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGTDK}/steps ${W}/gpu_dycore_RGTDK ${W}/gpu_dycore_RGTDK_compare.json 165)
cppmpas_gpu_props(gpu_dycore_RGTDK_steps FIXTURES_REQUIRED gpu_dycore_RGTDK)
add_test(NAME gpu_dycore_RGTDK_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGTDK ${W}/gpu_dycore_RGTDK ${W}/gpu_dycore_RGTDK_vs_cpu.json 165)
cppmpas_gpu_props(gpu_dycore_RGTDK_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGTDK;dycore_RGTDK")
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGTDK}/init/x1.10242.init.nc)
    set(dir forecast)
    set(nfiles 16)
    set(nvars 2068)
  else()
    set(input ${REF_RGTDK}/forecast/restart.2026-10-12_12.00.00.nc)
    set(dir restart)
    set(nfiles 9)
    set(nvars 1128)
  endif()
  add_test(NAME gpu_dycore_run_RGTDK_${phase} COMMAND ${GPU} --clean ${W}/gpu_dycore_RGTDK_${phase} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_RGTDK_${phase}' && mkdir -p '${W}/gpu_dycore_RGTDK_${phase}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_RGTDK_${phase}' --namelist '${REF_RGTDK}/${dir}/namelist.atmosphere' --streams '${REF_RGTDK}/${dir}/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_RGTDK_${phase} FIXTURES_SETUP gpu_dycore_RGTDK_${phase} LABELS long)
  set_tests_properties(gpu_dycore_run_RGTDK_${phase} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_dycore_RGTDK_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGTDK}/${dir} ${W}/gpu_dycore_RGTDK_${phase} ${W}/gpu_dycore_RGTDK_${phase}.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGTDK_${phase}_all FIXTURES_REQUIRED gpu_dycore_RGTDK_${phase} LABELS long)
endforeach()
# RGTHA on the GPU (mp_thompson's aerosol paths in the column work buffer, the shortwave aerosol optics, the 11-scalar
# transport): steps 0-10 against rgtha-001
# and against the CPU build's (dycore_run_RGTHA), and (label long) the 24 h forecast and the restart run from 12:00,
# every file
set(REF_RGTHA ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgtha-001/RGTHA)
add_test(NAME gpu_dycore_run_RGTHA COMMAND ${GPU} --clean ${W}/gpu_dycore_RGTHA -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGTHA' && mkdir -p '${W}/gpu_dycore_RGTHA' && '${GEXE}' run '${REF_RGTHA}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGTHA' --namelist '${REF_RGTHA}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGTHA}/tables'")
cppmpas_gpu_props(gpu_dycore_run_RGTHA FIXTURES_SETUP gpu_dycore_RGTHA)
set_tests_properties(gpu_dycore_run_RGTHA PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGTHA_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGTHA}/steps ${W}/gpu_dycore_RGTHA ${W}/gpu_dycore_RGTHA_compare.json 220)
cppmpas_gpu_props(gpu_dycore_RGTHA_steps FIXTURES_REQUIRED gpu_dycore_RGTHA)
add_test(NAME gpu_dycore_RGTHA_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGTHA ${W}/gpu_dycore_RGTHA ${W}/gpu_dycore_RGTHA_vs_cpu.json 220)
cppmpas_gpu_props(gpu_dycore_RGTHA_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGTHA;dycore_RGTHA")
foreach(phase streams restart)
  if(phase STREQUAL "streams")
    set(input ${REF_RGTHA}/init/x1.10242.init.nc)
    set(dir forecast)
    set(nfiles 16)
    set(nvars 2121)
  else()
    set(input ${REF_RGTHA}/forecast/restart.2026-10-12_12.00.00.nc)
    set(dir restart)
    set(nfiles 9)
    set(nvars 1162)
  endif()
  add_test(NAME gpu_dycore_run_RGTHA_${phase} COMMAND ${GPU} --clean ${W}/gpu_dycore_RGTHA_${phase} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_RGTHA_${phase}' && mkdir -p '${W}/gpu_dycore_RGTHA_${phase}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_RGTHA_${phase}' --namelist '${REF_RGTHA}/${dir}/namelist.atmosphere' --streams '${REF_RGTHA}/${dir}/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGTHA}/tables'")
  cppmpas_gpu_props(gpu_dycore_run_RGTHA_${phase} FIXTURES_SETUP gpu_dycore_RGTHA_${phase} LABELS long)
  set_tests_properties(gpu_dycore_run_RGTHA_${phase} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_dycore_RGTHA_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGTHA}/${dir} ${W}/gpu_dycore_RGTHA_${phase} ${W}/gpu_dycore_RGTHA_${phase}.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGTHA_${phase}_all FIXTURES_REQUIRED gpu_dycore_RGTHA_${phase} LABELS long)
endforeach()
# RGTHAG on the GPU (RGTHA's paths with the GOCART aerosols of the init): steps 0-10 against rgthag-001 and against the
# CPU build's, and (label long) the 24 h forecast and the restart run from 12:00, every file
cppmpas_gpu_rg_case(RGTHAG ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgthag-001/RGTHAG "" "" restart.2026-10-12_12.00.00.nc 16 2121
  9 1162 SCALARS qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa THOMPSON STEPVARS 220)
# RGCAM on the GPU (the CAM radiation: camrad's columns as one kernel, one thread per column, in the column work
# buffer; the tables and abstot / absnxt / emstot in managed memory; physics/mpas_atmphys_radiation_cam.cpp): steps
# 0-10 against the reference and against the CPU build's, and (label long) the 24 h forecast and the restart run from
# 12:00, every file at tolerance 0
set(REF_RGCAM ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcam-001/RGCAM)
cppmpas_gpu_rg_case(RGCAM ${REF_RGCAM} "" "" restart.2026-10-12_12.00.00.nc 20 2464 9 1128)
# RGRE and RGCPRE on the GPU (the effective radii: WSM6's in its column kernel, Thompson's calc_effectRad in the
# column work buffer, RRTMG's inflg = iceflg = 5 paths): steps 0-10 against the reference and against the CPU build's,
# and (label long) RGRE's 24 h forecast and restart run and RGCPRE's 24 h forecast, every file at tolerance 0
set(REF_RGRE ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgre-001/RGRE)
foreach(c RGRE RGCPRE)
  if(c STREQUAL "RGRE")
    set(sc qv,qc,qr,qi,qs,qg)
    set(th "")
    set(nv 165)
  else()
    set(sc ${RGCP_SCALARS})
    set(th " --thompson '${REF_RGCPRE}/tables'")
    set(nv 187)
  endif()
  set(ref ${REF_${c}})
  add_test(NAME gpu_dycore_run_${c} COMMAND ${GPU} --clean ${W}/gpu_dycore_${c} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${c}' && mkdir -p '${W}/gpu_dycore_${c}' && '${GEXE}' run '${ref}/init/x1.10242.init.nc' '${W}/gpu_dycore_${c}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${sc} --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'${th}")
  cppmpas_gpu_props(gpu_dycore_run_${c} FIXTURES_SETUP gpu_dycore_${c})
  set_tests_properties(gpu_dycore_run_${c} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${c}_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/gpu_dycore_${c} ${W}/gpu_dycore_${c}_compare.json ${nv})
  cppmpas_gpu_props(gpu_dycore_${c}_steps FIXTURES_REQUIRED gpu_dycore_${c})
  add_test(NAME gpu_dycore_${c}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${c} ${W}/gpu_dycore_${c} ${W}/gpu_dycore_${c}_vs_cpu.json ${nv})
  cppmpas_gpu_props(gpu_dycore_${c}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${c};dycore_${c}")
  if(c STREQUAL "RGRE")
    set(phases streams restart)
  else()
    set(phases streams)
  endif()
  foreach(phase IN LISTS phases)
    if(phase STREQUAL "streams")
      set(input ${ref}/init/x1.10242.init.nc)
      set(dir forecast)
    else()
      set(input ${ref}/forecast/restart.2026-10-12_12.00.00.nc)
      set(dir restart)
    endif()
    if(c STREQUAL "RGCPRE")
      set(nfiles 19)
      set(nvars 2227)
    elseif(phase STREQUAL "streams")
      set(nfiles 16)
      set(nvars 2068)
    else()
      set(nfiles 9)
      set(nvars 1128)
    endif()
    add_test(NAME gpu_dycore_run_${c}_${phase} COMMAND ${GPU} --clean ${W}/gpu_dycore_${c}_${phase} -- ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/gpu_dycore_${c}_${phase}' && mkdir -p '${W}/gpu_dycore_${c}_${phase}' && '${GEXE}' run '${input}' '${W}/gpu_dycore_${c}_${phase}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' --scalars ${sc} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'${th}")
    cppmpas_gpu_props(gpu_dycore_run_${c}_${phase} FIXTURES_SETUP gpu_dycore_${c}_${phase} LABELS long)
    set_tests_properties(gpu_dycore_run_${c}_${phase} PROPERTIES TIMEOUT 7200)
    add_test(NAME gpu_dycore_${c}_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/${dir} ${W}/gpu_dycore_${c}_${phase} ${W}/gpu_dycore_${c}_${phase}.json ${nfiles} ${nvars})
    cppmpas_gpu_props(gpu_dycore_${c}_${phase}_all FIXTURES_REQUIRED gpu_dycore_${c}_${phase} LABELS long)
  endforeach()
endforeach()
# RGCPRRE on the GPU (label long): dycore_run_long_RGCPRRE with cppmpas_gpu, against mpas842-dbl-rgcprre-001 and the
# CPU build's files
add_test(NAME gpu_dycore_run_long_RGCPRRE COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGCPRRE -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGCPRRE' && mkdir -p '${W}/gpu_dycore_long_RGCPRRE' && '${GEXE}' run '${REF_RGCPRRE}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/gpu_dycore_long_RGCPRRE' --namelist '${REF_RGCPRRE}/restart/namelist.atmosphere' --streams '${REF_RGCPRRE}/restart/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCPRRE}/tables'")
cppmpas_gpu_props(gpu_dycore_run_long_RGCPRRE FIXTURES_SETUP gpu_dycore_long_RGCPRRE LABELS long)
set_tests_properties(gpu_dycore_run_long_RGCPRRE PROPERTIES TIMEOUT 7200)
foreach(file IN LISTS RGR24_STREAM_FILES)
  add_test(NAME gpu_dycore_RGCPRRE_restart_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCPRRE}/restart/${file}.nc ${W}/gpu_dycore_long_RGCPRRE/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGCPRRE_restart_${file} FIXTURES_REQUIRED gpu_dycore_long_RGCPRRE LABELS long)
endforeach()
add_test(NAME gpu_dycore_RGCPRRE_restart_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPRRE}/restart ${W}/gpu_dycore_long_RGCPRRE ${W}/gpu_dycore_long_RGCPRRE.json 7 ${RGCPRRE_VARIABLES})
cppmpas_gpu_props(gpu_dycore_RGCPRRE_restart_all FIXTURES_REQUIRED gpu_dycore_long_RGCPRRE LABELS long)
add_test(NAME gpu_dycore_RGCPRRE_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_long_RGCPRRE ${W}/gpu_dycore_long_RGCPRRE ${W}/gpu_dycore_RGCPRRE_vs_cpu.json 7 ${RGCPRRE_VARIABLES})
cppmpas_gpu_props(gpu_dycore_RGCPRRE_vs_cpu FIXTURES_REQUIRED "gpu_dycore_long_RGCPRRE;dycore_long_RGCPRRE" LABELS long)

# The MYNN option cases on the GPU (BlMynnKernel's option branches, physics/bl_mynn.hpp: mym_length's mixing lengths
# with boulac_length, the level-3 closure, the cloud PDFs 0 and 1 with erf, topdown_cloudrad, ddmf_jpl, the TKE
# budget, the mixqt / mixclouds solvers, in the column work buffer): steps 0-10 against the reference and against the
# CPU build's, and (label long) the forecast (and RGMYT's restart run) against the reference and the CPU build's
foreach(c IN LISTS RGMY_CASES)
  set(ref ${REF_${c}})
  set(opts "--scalars ${RGCP_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${ref}/tables'")
  add_test(NAME gpu_dycore_run_${c} COMMAND ${GPU} --clean ${W}/gpu_dycore_${c} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_${c}' && mkdir -p '${W}/gpu_dycore_${c}' && '${GEXE}' run '${ref}/init/x1.10242.init.nc' '${W}/gpu_dycore_${c}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${opts}")
  cppmpas_gpu_props(gpu_dycore_run_${c} FIXTURES_SETUP gpu_dycore_${c})
  set_tests_properties(gpu_dycore_run_${c} PROPERTIES TIMEOUT 3600)
  add_test(NAME gpu_dycore_${c}_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/gpu_dycore_${c} ${W}/gpu_dycore_${c}_compare.json 187)
  cppmpas_gpu_props(gpu_dycore_${c}_steps FIXTURES_REQUIRED gpu_dycore_${c})
  add_test(NAME gpu_dycore_${c}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/dycore_${c} ${W}/gpu_dycore_${c} ${W}/gpu_dycore_${c}_vs_cpu.json 187)
  cppmpas_gpu_props(gpu_dycore_${c}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${c};dycore_${c}")
  if(c STREQUAL "RGMYT")
    set(phases forecast restart)
  else()
    set(phases forecast)
  endif()
  foreach(phase IN LISTS phases)
    if(phase STREQUAL "forecast" AND c STREQUAL "RGMYL")
      set(input ${ref}/init/x1.10242.init.nc)
      list(LENGTH RGMYL_FORECAST_FILES n)
      set(nvars ${RGMYL_FORECAST_VARIABLES})
    elseif(phase STREQUAL "forecast")
      set(input ${ref}/init/x1.10242.init.nc)
      list(LENGTH RGMY_FORECAST_FILES n)
      set(nvars ${RGMY_FORECAST_VARIABLES})
    else()
      set(input ${ref}/forecast/restart.2026-10-12_03.10.00.nc)
      list(LENGTH RGMY_RESTART_FILES n)
      set(nvars ${RGMY_RESTART_VARIABLES})
    endif()
    set(d ${W}/gpu_dycore_long_${c}_${phase})
    add_test(NAME gpu_dycore_run_long_${c}_${phase} COMMAND ${GPU} --clean ${d} -- ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${d}' && mkdir -p '${d}' && '${GEXE}' run '${input}' '${d}' --namelist '${ref}/${phase}/namelist.atmosphere' --streams '${ref}/${phase}/streams.atmosphere' --every 0 ${opts}")
    cppmpas_gpu_props(gpu_dycore_run_long_${c}_${phase} FIXTURES_SETUP gpu_dycore_long_${c}_${phase} LABELS long)
    set_tests_properties(gpu_dycore_run_long_${c}_${phase} PROPERTIES TIMEOUT 7200)
    add_test(NAME gpu_dycore_${c}_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
      ${CPPMPAS_MPAS_COMPARE} ${ref}/${phase} ${d} ${d}.json ${n} ${nvars})
    cppmpas_gpu_props(gpu_dycore_${c}_${phase}_all FIXTURES_REQUIRED gpu_dycore_long_${c}_${phase} LABELS long)
    add_test(NAME gpu_dycore_${c}_${phase}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
      ${CPPMPAS_MPAS_COMPARE} ${W}/dycore_long_${c}_${phase} ${d} ${d}_vs_cpu.json ${n} ${nvars})
    cppmpas_gpu_props(gpu_dycore_${c}_${phase}_vs_cpu FIXTURES_REQUIRED
      "gpu_dycore_long_${c}_${phase};dycore_long_${c}_${phase}" LABELS long)
  endforeach()
endforeach()

# RGCPTHA on the GPU (MYNN's nc / nifa / nwfa solvers in the column work buffer, mynn::kWorkBytes; the copies of
# MPAS_to_physics, pbl_to_MPAS and physics_get_tend as kernels): steps 0-10 against the reference and against the CPU
# build's, and (label long) the 24 h forecast and the restart run from 12:10, every file against the reference and
# against the CPU build's
add_test(NAME gpu_dycore_run_RGCPTHA COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCPTHA -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGCPTHA' && mkdir -p '${W}/gpu_dycore_RGCPTHA' && '${GEXE}' run '${REF_RGCPTHA}/init/x1.10242.init.nc' '${W}/gpu_dycore_RGCPTHA' --namelist '${REF_RGCPTHA}/steps/namelist.atmosphere' --steps 10 ${RGCPTHA_OPTS}")
cppmpas_gpu_props(gpu_dycore_run_RGCPTHA FIXTURES_SETUP gpu_dycore_RGCPTHA)
set_tests_properties(gpu_dycore_run_RGCPTHA PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGCPTHA_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCPTHA}/steps ${W}/gpu_dycore_RGCPTHA ${W}/gpu_dycore_RGCPTHA_compare.json ${RGCPTHA_STEPVARS})
cppmpas_gpu_props(gpu_dycore_RGCPTHA_steps FIXTURES_REQUIRED gpu_dycore_RGCPTHA)
add_test(NAME gpu_dycore_RGCPTHA_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGCPTHA ${W}/gpu_dycore_RGCPTHA ${W}/gpu_dycore_RGCPTHA_vs_cpu.json ${RGCPTHA_STEPVARS})
cppmpas_gpu_props(gpu_dycore_RGCPTHA_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGCPTHA;dycore_RGCPTHA")
foreach(phase forecast restart)
  if(phase STREQUAL "forecast")
    set(input ${REF_RGCPTHA}/init/x1.10242.init.nc)
    set(n 19)
    set(nvars ${RGCPTHA_FORECAST_VARIABLES})
  else()
    set(input ${REF_RGCPTHA}/forecast/restart.2026-10-12_12.10.00.nc)
    set(n 7)
    set(nvars ${RGCPTHA_RESTART_VARIABLES})
  endif()
  set(d ${W}/gpu_dycore_long_RGCPTHA_${phase})
  add_test(NAME gpu_dycore_run_long_RGCPTHA_${phase} COMMAND ${GPU} --clean ${d} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${d}' && mkdir -p '${d}' && '${GEXE}' run '${input}' '${d}' --namelist '${REF_RGCPTHA}/${phase}/namelist.atmosphere' --streams '${REF_RGCPTHA}/${phase}/streams.atmosphere' --every 0 ${RGCPTHA_OPTS}")
  cppmpas_gpu_props(gpu_dycore_run_long_RGCPTHA_${phase} FIXTURES_SETUP gpu_dycore_long_RGCPTHA_${phase} LABELS long)
  set_tests_properties(gpu_dycore_run_long_RGCPTHA_${phase} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_dycore_RGCPTHA_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${REF_RGCPTHA}/${phase} ${d} ${d}.json ${n} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGCPTHA_${phase}_all FIXTURES_REQUIRED gpu_dycore_long_RGCPTHA_${phase} LABELS long)
  add_test(NAME gpu_dycore_RGCPTHA_${phase}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${W}/dycore_long_RGCPTHA_${phase} ${d} ${d}_vs_cpu.json ${n} ${nvars})
  cppmpas_gpu_props(gpu_dycore_RGCPTHA_${phase}_vs_cpu FIXTURES_REQUIRED
    "gpu_dycore_long_RGCPTHA_${phase};dycore_long_RGCPTHA_${phase}" LABELS long)
endforeach()

# The single scheme changes of convection_permitting on the GPU (Kain-Fritsch, Tiedtke, New Tiedtke, Noah-MP, the
# Thompson cloud fraction and CAM in the device paths of the physics driver, here with Thompson, MYNN and the MYNN
# surface layer): steps 0-10 against the reference and against the CPU build's (dycore_<case>), and (label long) the
# forecast and the restart run against the reference
foreach(c KF TDK NTK NMP CFT)
  string(TOLOWER ${c} l)
  cppmpas_gpu_rg_case(RGCP${c} ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp${l}-001/RGCP${c} "" "" restart.2026-10-12_12.10.00.nc
    19 ${RGCP${c}_FORECAST_VARIABLES} 7 ${RGCP${c}_RESTART_VARIABLES} THOMPSON SCALARS qv,qc,qr,qi,qs,qg,ni,nr
    STEPVARS ${RGCP${c}_STEPVARS})
endforeach()
cppmpas_gpu_rg_case(RGCPCAM ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpcam-001/RGCPCAM "" "" restart.2026-10-12_12.00.00.nc
  20 ${RGCPCAM_FORECAST_VARIABLES} 9 ${RGCPCAM_RESTART_VARIABLES} THOMPSON SCALARS qv,qc,qr,qi,qs,qg,ni,nr
  STEPVARS ${RGCPCAM_STEPVARS})
# The PBL / surface-layer pairs on the GPU (YSU and the MM5 layers with Thompson and Grell-Freitas; MYNN and its layer
# with WSM6 and the New Tiedtke): steps 0-10 against the reference and the CPU build's, forecast and restart run
foreach(c YSU YSO)
  string(TOLOWER ${c} l)
  cppmpas_gpu_rg_case(RGCP${c} ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcp${l}-001/RGCP${c} "" "" restart.2026-10-12_12.10.00.nc
    19 ${RGCP${c}_FORECAST_VARIABLES} 7 ${RGCP${c}_RESTART_VARIABLES} THOMPSON SCALARS qv,qc,qr,qi,qs,qg,ni,nr
    STEPVARS ${RGCP${c}_STEPVARS})
endforeach()
cppmpas_gpu_rg_case(RGMYNN ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgmynn-001/RGMYNN "" "" restart.2026-10-12_12.10.00.nc
  19 ${RGMYNN_FORECAST_VARIABLES} 7 ${RGMYNN_RESTART_VARIABLES} SCALARS qv,qc,qr,qi,qs,qg,ni STEPVARS ${RGMYNN_STEPVARS})
# RGLY on the GPU (label long): the forecast to config_stop_time and the restart run from restart_timestamp, every
# file against the reference and against the CPU build's files
foreach(phase forecast restart)
  string(TOUPPER ${phase} PHASE)
  if(phase STREQUAL "forecast")
    set(dir dycore_long_RGLY)
    set(input ${REF_RGLY}/init/x1.10242.init.nc)
    set(extra "")
  else()
    set(dir dycore_long_RGLY_restart)
    set(input ${REF_RGLY}/forecast/restart.2024-02-29_06.10.00.nc)
    set(extra "--restart-timestamp '${REF_RGLY}/forecast/restart_timestamp'")
  endif()
  list(LENGTH RGLY_${PHASE}_FILES nfiles)
  add_test(NAME gpu_${dir} COMMAND ${GPU} --clean ${W}/gpu_${dir} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_${dir}' && mkdir -p '${W}/gpu_${dir}' && '${GEXE}' run '${input}' '${W}/gpu_${dir}' --namelist '${REF_RGLY}/${phase}/namelist.atmosphere' --streams '${REF_RGLY}/${phase}/streams.atmosphere' ${extra} ${RGLY_OPTS}")
  cppmpas_gpu_props(gpu_${dir} FIXTURES_SETUP gpu_${dir} LABELS long)
  set_tests_properties(gpu_${dir} PROPERTIES TIMEOUT 7200)
  add_test(NAME gpu_${dir}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGLY}/${phase} ${W}/gpu_${dir} ${W}/gpu_${dir}.json ${nfiles} ${RGLY_${PHASE}_VARIABLES})
  cppmpas_gpu_props(gpu_${dir}_all FIXTURES_REQUIRED gpu_${dir} LABELS long)
  add_test(NAME gpu_${dir}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/${dir} ${W}/gpu_${dir} ${W}/gpu_${dir}_vs_cpu.json ${nfiles} ${RGLY_${PHASE}_VARIABLES})
  cppmpas_gpu_props(gpu_${dir}_vs_cpu FIXTURES_REQUIRED "gpu_${dir};${dir}" LABELS long)
endforeach()
# cppmpas_gpu_mesh_long(case tag mesh restart nfiles nvars stamp...): cppmpas_mesh_long's run and files on the GPU
function(cppmpas_gpu_mesh_long case tag mesh restart nfiles nvars)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(files restart.${restart})
  foreach(stamp IN LISTS ARGN)
    list(APPEND files history.${stamp} diag.${stamp})
  endforeach()
  add_test(NAME gpu_dycore_run_long_${case} COMMAND ${GPU} --clean ${W}/gpu_dycore_long_${case} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_long_${case}' && mkdir -p '${W}/gpu_dycore_long_${case}' && '${GEXE}' run '${ref}/init/${mesh}.init.nc' '${W}/gpu_dycore_long_${case}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  cppmpas_gpu_props(gpu_dycore_run_long_${case} FIXTURES_SETUP gpu_dycore_long_${case} LABELS long)
  set_tests_properties(gpu_dycore_run_long_${case} PROPERTIES TIMEOUT 18000)
  foreach(file IN LISTS files)
    add_test(NAME gpu_dycore_${case}_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
      ${ref}/forecast/${file}.nc ${W}/gpu_dycore_long_${case}/${file}.nc)
    cppmpas_gpu_props(gpu_dycore_${case}_${file} FIXTURES_REQUIRED gpu_dycore_long_${case} LABELS long)
  endforeach()
  add_test(NAME gpu_dycore_${case}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${W}/gpu_dycore_long_${case} ${W}/gpu_dycore_long_${case}.json ${nfiles} ${nvars})
  cppmpas_gpu_props(gpu_dycore_${case}_all FIXTURES_REQUIRED gpu_dycore_long_${case} LABELS long)
endfunction()
cppmpas_gpu_mesh_long(RGV48L mpas842-dbl-rgv48l-001 x5.30210 2026-10-12_06.04.00 11 1336
  2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00 2026-10-12_09.00.00 2026-10-12_12.00.00)
cppmpas_gpu_mesh_long(RG120L mpas842-dbl-rg120l-001 x1.40962 2026-10-13_00.12.00 35 3832
  2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00 2026-10-12_09.00.00 2026-10-12_12.00.00
  2026-10-12_15.00.00 2026-10-12_18.00.00 2026-10-12_21.00.00 2026-10-13_00.00.00 2026-10-13_03.00.00
  2026-10-13_06.00.00 2026-10-13_09.00.00 2026-10-13_12.00.00 2026-10-13_15.00.00 2026-10-13_18.00.00
  2026-10-13_21.00.00 2026-10-14_00.00.00)
# RGDT (6 h, dt 480 s, 09 UTC) on the GPU: its 6 files against rgdt-001 and against the CPU build's (dycore_run_RGDT)
add_test(NAME gpu_dycore_run_RGDT COMMAND ${GPU} --clean ${W}/gpu_dycore_RGDT -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGDT' && mkdir -p '${W}/gpu_dycore_RGDT' && '${GEXE}' run '${REF_RGDT}/init/x1.40962.init.nc' '${W}/gpu_dycore_RGDT' --namelist '${REF_RGDT}/forecast/namelist.atmosphere' --streams '${REF_RGDT}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_RGDT FIXTURES_SETUP gpu_dycore_RGDT)
set_tests_properties(gpu_dycore_run_RGDT PROPERTIES TIMEOUT 7200)
add_test(NAME gpu_dycore_RGDT_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGDT}/forecast ${W}/gpu_dycore_RGDT ${W}/gpu_dycore_RGDT.json 6 821)
cppmpas_gpu_props(gpu_dycore_RGDT_all FIXTURES_REQUIRED gpu_dycore_RGDT)
add_test(NAME gpu_dycore_RGDT_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGDT ${W}/gpu_dycore_RGDT ${W}/gpu_dycore_RGDT_vs_cpu.json 6 821)
cppmpas_gpu_props(gpu_dycore_RGDT_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGDT;dycore_RGDT")
# RGDEF (label long: MPAS's generated default namelist and streams, 24 h) on the GPU: its 15 files against rgdef-001
add_test(NAME gpu_dycore_run_long_RGDEF COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGDEF -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGDEF' && mkdir -p '${W}/gpu_dycore_long_RGDEF' && '${GEXE}' run '${REF_RGDEF}/init/x1.40962.init.nc' '${W}/gpu_dycore_long_RGDEF' --namelist '${REF_RGDEF}/forecast/namelist.atmosphere' --streams '${REF_RGDEF}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
cppmpas_gpu_props(gpu_dycore_run_long_RGDEF FIXTURES_SETUP gpu_dycore_long_RGDEF LABELS long)
set_tests_properties(gpu_dycore_run_long_RGDEF PROPERTIES TIMEOUT 14400)
add_test(NAME gpu_dycore_RGDEF_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGDEF}/forecast ${W}/gpu_dycore_long_RGDEF ${W}/gpu_dycore_long_RGDEF.json 15 1772)
cppmpas_gpu_props(gpu_dycore_RGDEF_all FIXTURES_REQUIRED gpu_dycore_long_RGDEF LABELS long)
# RGCP120 on the GPU (the convection_permitting column kernels and their work buffer on 40962 columns): steps 0-10
# against mpas842-dbl-rgcp120-001 and the CPU build's, and (label long) the 24 h forecast's 19 files
add_test(NAME gpu_dycore_run_RGCP120 COMMAND ${GPU} --clean ${W}/gpu_dycore_RGCP120 -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_RGCP120' && mkdir -p '${W}/gpu_dycore_RGCP120' && '${GEXE}' run '${REF_RGCP120}/init/x1.40962.init.nc' '${W}/gpu_dycore_RGCP120' --namelist '${REF_RGCP120}/steps/namelist.atmosphere' --scalars ${RGCP_SCALARS} --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP120}/tables'")
cppmpas_gpu_props(gpu_dycore_run_RGCP120 FIXTURES_SETUP gpu_dycore_RGCP120)
set_tests_properties(gpu_dycore_run_RGCP120 PROPERTIES TIMEOUT 3600)
add_test(NAME gpu_dycore_RGCP120_steps COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP120}/steps ${W}/gpu_dycore_RGCP120 ${W}/gpu_dycore_RGCP120_compare.json 187)
cppmpas_gpu_props(gpu_dycore_RGCP120_steps FIXTURES_REQUIRED gpu_dycore_RGCP120)
add_test(NAME gpu_dycore_RGCP120_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${W}/dycore_RGCP120 ${W}/gpu_dycore_RGCP120 ${W}/gpu_dycore_RGCP120_vs_cpu.json 187)
cppmpas_gpu_props(gpu_dycore_RGCP120_vs_cpu FIXTURES_REQUIRED "gpu_dycore_RGCP120;dycore_RGCP120")
add_test(NAME gpu_dycore_run_long_RGCP120 COMMAND ${GPU} --clean ${W}/gpu_dycore_long_RGCP120 -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_long_RGCP120' && mkdir -p '${W}/gpu_dycore_long_RGCP120' && '${GEXE}' run '${REF_RGCP120}/init/x1.40962.init.nc' '${W}/gpu_dycore_long_RGCP120' --namelist '${REF_RGCP120}/forecast/namelist.atmosphere' --streams '${REF_RGCP120}/forecast/streams.atmosphere' --scalars ${RGCP_SCALARS} --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP120}/tables'")
cppmpas_gpu_props(gpu_dycore_run_long_RGCP120 FIXTURES_SETUP gpu_dycore_long_RGCP120 LABELS long)
set_tests_properties(gpu_dycore_run_long_RGCP120 PROPERTIES TIMEOUT 18000)
foreach(file IN LISTS RGCP120_STREAM_FILES)
  add_test(NAME gpu_dycore_RGCP120_${file} COMMAND ${GPU} -- ${PY} ${CPPMPAS_MPAS_COMPARE}
    ${REF_RGCP120}/forecast/${file}.nc ${W}/gpu_dycore_long_RGCP120/${file}.nc)
  cppmpas_gpu_props(gpu_dycore_RGCP120_${file} FIXTURES_REQUIRED gpu_dycore_long_RGCP120 LABELS long)
endforeach()
add_test(NAME gpu_dycore_RGCP120_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF_RGCP120}/forecast ${W}/gpu_dycore_long_RGCP120 ${W}/gpu_dycore_long_RGCP120.json 19 2227)
cppmpas_gpu_props(gpu_dycore_RGCP120_all FIXTURES_REQUIRED gpu_dycore_long_RGCP120 LABELS long)

# Isobaric diagnostics (core_atmosphere/diagnostics, mpas_isobaric_diagnostics.F) against the reference's
# diagnostics stream: at t = 0 against mpas842-dbl-rg-004's diag.2026-10-12_00.00.00.nc (the input state; relhum is
# the input file's) and after 18 steps against mpas842-dbl-rg24-001's diag.2026-10-12_03.00.00.nc (about 70 s). A
# --write-at file stands for the ringing diagnostics stream (cppmpas run), so the fields below are exactly those
# computed. relhum_*hPa at 03:00 interpolates the relhum the WSM6 driver computes when the diagnostics alarm rings
# (compute_relhum, l_diags), which only a --streams run has: it is left out here and compared by dycore_RG24_diag.*
# (at t = 0 it is the input file's relhum).
set(DIAG_ISO_FIELDS mslp t_isobaric t_iso_levels z_isobaric z_iso_levels meanT_500_300)
set(DIAG_ISO_LEVEL_FIELDS)
foreach(v relhum dewpoint temperature height uzonal umeridional w vorticity)
  foreach(l 50 100 200 250 500 700 850 925)
    list(APPEND DIAG_ISO_LEVEL_FIELDS ${v}_${l}hPa)
  endforeach()
endforeach()
set(DIAG_ISO_ALL ${DIAG_ISO_FIELDS} ${DIAG_ISO_LEVEL_FIELDS})
string(REPLACE ";" "," DIAG_ISO_LIST "${DIAG_ISO_ALL}")
add_test(NAME diag_run_RG_iso0 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/diag_RG_iso0' && mkdir -p '${W}/diag_RG_iso0' && '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/diag_RG_iso0' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 0 --every 0 --write-at 0 --write-fields ${DIAG_ISO_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(diag_run_RG_iso0 PROPERTIES FIXTURES_SETUP diag_RG_iso0 TIMEOUT 600)
foreach(f IN LISTS DIAG_ISO_ALL)
  add_test(NAME diag_RG_iso0_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/diag.2026-10-12_00.00.00.nc ${W}/diag_RG_iso0/state.2026-10-12_00.00.00.nc ${f})
  set_tests_properties(diag_RG_iso0_${f} PROPERTIES FIXTURES_REQUIRED diag_RG_iso0)
endforeach()
# (relhum_*hPa left out of the 03:00 list: without --streams the run refuses it after the start)
set(DIAG_ISO_3H ${DIAG_ISO_ALL})
list(FILTER DIAG_ISO_3H EXCLUDE REGEX "^relhum_")
string(REPLACE ";" "," DIAG_ISO_3H_LIST "${DIAG_ISO_3H}")
add_test(NAME diag_run_RG24_iso3h COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/diag_RG24_iso3h' && mkdir -p '${W}/diag_RG24_iso3h' && '${EXE}' run '${REF_RG24}/init/x1.10242.init.nc' '${W}/diag_RG24_iso3h' --namelist '${REF_RG24}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 18 --every 0 --write-at 18 --write-fields ${DIAG_ISO_3H_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(diag_run_RG24_iso3h PROPERTIES FIXTURES_SETUP diag_RG24_iso3h TIMEOUT 1800)
foreach(f IN LISTS DIAG_ISO_ALL)
  if(f MATCHES "^relhum_")
    continue()
  endif()
  add_test(NAME diag_RG24_iso3h_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RG24}/forecast/diag.2026-10-12_03.00.00.nc ${W}/diag_RG24_iso3h/state.2026-10-12_03.00.00.nc ${f})
  set_tests_properties(diag_RG24_iso3h_${f} PROPERTIES FIXTURES_REQUIRED diag_RG24_iso3h)
endforeach()
# ---------------------------------------------------------------------------------------------------------------
# Convective diagnostics (core_atmosphere/diagnostics, mpas_convective_diagnostics.F) against the reference's
# diagnostics stream: at t = 0 (mpas842-dbl-rg-004, diag.2026-10-12_00.00.00.nc; reset, update and compute before the
# first write, mpas_atm_core.F:692-694) and at 3 h and 6 h of RG24 (mpas842-dbl-rg24-001; the maxima since the
# previous diagnostics output, the 00:00 write resetting them). A --write-at file stands for the ringing diagnostics
# stream, so 0 is in the RG24 list: its write resets the t = 0 update as MPAS's does.
set(DIAG_CONV_FIELDS cape cin lcl lfc srh_0_1km srh_0_3km uzonal_surface uzonal_1km uzonal_6km umeridional_surface
    umeridional_1km umeridional_6km temperature_surface dewpoint_surface updraft_helicity_max w_velocity_max
    wind_speed_level1_max)
string(REPLACE ";" "," DIAG_CONV_LIST "${DIAG_CONV_FIELDS}")
add_test(NAME diag_run_RG_convective COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/diag_RG_conv' && mkdir -p '${W}/diag_RG_conv' && '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/diag_RG_conv' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 0 --every 0 --write-at 0 --write-fields ${DIAG_CONV_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(diag_run_RG_convective PROPERTIES FIXTURES_SETUP diag_RG_conv TIMEOUT 600)
foreach(f IN LISTS DIAG_CONV_FIELDS)
  add_test(NAME diag_RG_conv0_${f} COMMAND ${PY} ${T}/compare_arrays.py
    ${REF_RG}/forecast/diag.2026-10-12_00.00.00.nc ${W}/diag_RG_conv/state.2026-10-12_00.00.00.nc ${f})
  set_tests_properties(diag_RG_conv0_${f} PROPERTIES FIXTURES_REQUIRED diag_RG_conv)
endforeach()
add_test(NAME diag_run_long_RG24_convective COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/diag_RG24_conv' && mkdir -p '${W}/diag_RG24_conv' && '${EXE}' run '${REF_RG24}/init/x1.10242.init.nc' '${W}/diag_RG24_conv' --namelist '${REF_RG24}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 36 --every 0 --write-at 0,18,36 --write-fields ${DIAG_CONV_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(diag_run_long_RG24_convective PROPERTIES FIXTURES_SETUP diag_RG24_conv LABELS long TIMEOUT 3600)
foreach(stamp IN ITEMS 2026-10-12_03.00.00 2026-10-12_06.00.00)
  foreach(f IN LISTS DIAG_CONV_FIELDS)
    add_test(NAME diag_RG24_conv_${stamp}_${f} COMMAND ${PY} ${T}/compare_arrays.py
      ${REF_RG24}/forecast/diag.${stamp}.nc ${W}/diag_RG24_conv/state.${stamp}.nc ${f})
    set_tests_properties(diag_RG24_conv_${stamp}_${f} PROPERTIES FIXTURES_REQUIRED diag_RG24_conv LABELS long)
  endforeach()
endforeach()

# The MYNN PBL (bl_mynn with MPAS's default config_mynn_* options) and its MPAS driver, with MPAS_to_physics and
# physics_get_tend, against MPAS's own code built with the reference compiler and flags (tests/mynn_column/
# run_check.sh): gfortran 14.2, the MPAS v8.4.2 source tree (CPPMPAS_MPAS_SRC) and MMM-physics a4baf7f
# (CPPMPAS_MMM_PHYSICS); without them the reference build fails and so does the test.
add_executable(test_mynn_column mynn_column/test_mynn_column.cpp)
target_link_libraries(test_mynn_column PRIVATE cppmpas)
add_test(NAME mynn_column COMMAND ${T}/mynn_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS}
  ${W}/mynn_column $<TARGET_FILE:test_mynn_column>)
set_tests_properties(mynn_column PROPERTIES FIXTURES_REQUIRED work_dir)

# ---------------------------------------------------------------------------------------------------------------
# RGUGWP and RGNGW (mpas842-dbl-rgugwp-001, mpas842-dbl-rgngw-001; cppmpas-data ci/rgugwp; label "long" for the
# forecasts): RG24 with the NOAA-GSL UGWP drag, config_gwdo_scheme = 'bl_ugwp_gwdo' (physics/bl_ugwp.hpp,
# physics/mpas_atmphys_driver_ugwp.cpp), RGNGW also with config_ngw_scheme = true (physics/ugwp_ngw.hpp) and
# config_ugwp_diags = true (the diag_ugwp stream every 6 h). The init's x1.10242.ugwp_oro_data.nc (init_atmosphere
# with config_native_gwd_gsl_static = true on NCAR's topo_ugwp data) is read from the reference's init/ directory
# (--ugwp-oro-dir), NCAR's ugwp_limb_tau.nc from its package/ (--ugwp-ngw-dir). The tests: steps 0-10 (the
# reference's steps streams file names the UGWP streams' files: --ugwp-streams), the 24 h forecast (history and
# diagnostics every 3 h, the 12:10 checkpoint; RGNGW's diag_ugwp at 00, 06, 12, 18 and 24 h) and the restart run from
# 12:10 to 24:00 (history and diagnostics at 15:10, 18:10, 21:10, the checkpoint at 24:00; RGNGW's diag_ugwp at
# 12:10 and 18:10: its alarm is anchored at the restart time and, unlike history and diagnostics, not reset at the
# start, mpas_atm_core.F:666-673), every file and `_all`; GPU tests of the forecast and restart.
set(RGUGWP_COUNTS 165 2168 920)  # step variables, forecast variables (19 files), restart variables (7 files)
set(RGNGW_COUNTS 165 2278 964)  # (24 files, 9 files: the diag_ugwp files)
foreach(c RGUGWP RGNGW)
  string(TOLOWER ${c} lc)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}-001/${c})
  set(nml ${CMAKE_SOURCE_DIR}/tests/namelists/${c})
  list(GET ${c}_COUNTS 0 svars)
  list(GET ${c}_COUNTS 1 fvars)
  list(GET ${c}_COUNTS 2 rvars)
  set(ugwp "--ugwp-oro-dir '${ref}/init'")
  set(ffiles ${RG24_STREAM_FILES})
  set(rfiles ${RGR24_STREAM_FILES})
  if(c STREQUAL "RGNGW")
    string(APPEND ugwp " --ugwp-ngw-dir '${ref}/package'")
    foreach(stamp 2026-10-12_00 2026-10-12_06 2026-10-12_12 2026-10-12_18 2026-10-13_00)
      list(APPEND ffiles diag_ugwp.${stamp}.00.00)
    endforeach()
    list(APPEND rfiles diag_ugwp.2026-10-12_12.10.00 diag_ugwp.2026-10-12_18.10.00)
  endif()
  set(opts "--scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' ${ugwp}")
  add_test(NAME namelist_copy_${c} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${nml}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${nml}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere' && cmp '${nml}/restart/namelist.atmosphere' '${ref}/restart/namelist.atmosphere'")
  add_test(NAME dycore_run_${c} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/dycore_${c}' && mkdir -p '${W}/dycore_${c}' && '${EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/dycore_${c}' --namelist '${ref}/steps/namelist.atmosphere' --ugwp-streams '${ref}/steps/streams.atmosphere' --steps 10 ${opts}")
  set_tests_properties(dycore_run_${c} PROPERTIES FIXTURES_SETUP dycore_${c} TIMEOUT 3600)
  add_test(NAME dycore_${c}_steps COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/steps
    ${W}/dycore_${c} ${W}/dycore_${c}_compare.json ${svars})
  set_tests_properties(dycore_${c}_steps PROPERTIES FIXTURES_REQUIRED dycore_${c})
  foreach(phase forecast restart)
    if(phase STREQUAL "forecast")
      set(input ${ref}/init/x1.10242.init.nc)
      set(files ${ffiles})
      set(nvars ${fvars})
    else()
      set(input ${ref}/forecast/restart.2026-10-12_12.10.00.nc)
      set(files ${rfiles})
      set(nvars ${rvars})
    endif()
    list(LENGTH files nfiles)
    foreach(dev cpu gpu)
      if(dev STREQUAL "cpu")
        set(p "")
        set(cmd "")
        set(x "${EXE}")
      else()
        set(p gpu_)
        set(cmd ${GPU} --clean ${W}/gpu_dycore_long_${c}_${phase} --)
        set(x "${GEXE}")
      endif()
      add_test(NAME ${p}dycore_run_long_${c}_${phase} COMMAND ${cmd} ${CMAKE_COMMAND} -E env sh -c
        "rm -rf '${W}/${p}dycore_long_${c}_${phase}' && mkdir -p '${W}/${p}dycore_long_${c}_${phase}' && '${x}' run '${input}' '${W}/${p}dycore_long_${c}_${phase}' --namelist '${ref}/${phase}/namelist.atmosphere' --streams '${ref}/${phase}/streams.atmosphere' --every 0 ${opts}")
      if(dev STREQUAL "cpu")
        set_tests_properties(dycore_run_long_${c}_${phase} PROPERTIES FIXTURES_SETUP dycore_long_${c}_${phase}
          TIMEOUT 7200 LABELS long)
        foreach(file IN LISTS files)
          add_test(NAME dycore_${c}_${phase}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE}
            ${ref}/${phase}/${file}.nc ${W}/dycore_long_${c}_${phase}/${file}.nc)
          set_tests_properties(dycore_${c}_${phase}_${file} PROPERTIES FIXTURES_REQUIRED dycore_long_${c}_${phase}
            LABELS long)
        endforeach()
        add_test(NAME dycore_${c}_${phase}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
          ${ref}/${phase} ${W}/dycore_long_${c}_${phase} ${W}/dycore_long_${c}_${phase}.json ${nfiles} ${nvars})
        set_tests_properties(dycore_${c}_${phase}_all PROPERTIES FIXTURES_REQUIRED dycore_long_${c}_${phase}
          LABELS long)
      else()
        cppmpas_gpu_props(gpu_dycore_run_long_${c}_${phase} FIXTURES_SETUP gpu_dycore_long_${c}_${phase} LABELS long)
        set_tests_properties(gpu_dycore_run_long_${c}_${phase} PROPERTIES TIMEOUT 7200)
        add_test(NAME gpu_dycore_${c}_${phase}_all COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
          ${CPPMPAS_MPAS_COMPARE} ${ref}/${phase} ${W}/gpu_dycore_long_${c}_${phase}
          ${W}/gpu_dycore_long_${c}_${phase}.json ${nfiles} ${nvars})
        cppmpas_gpu_props(gpu_dycore_${c}_${phase}_all FIXTURES_REQUIRED gpu_dycore_long_${c}_${phase} LABELS long)
      endif()
    endforeach()
  endforeach()
endforeach()
# UGWP's refusals at the start of a run (one step, RGNGW's forecast namelist changed by sed): the non-stationary drag
# without the diagnostics and the diagnostics without it (no reference), another config_knob_ugwp_tauamp, UGWP with
# another scheme than mesoscale_reference's (Kain-Fritsch), the NGW without bl_ugwp_gwdo, and a run without the
# orographic statistics' file
set(REF_RGNGW ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgngw-001/RGNGW)
function(cppmpas_ugwp_error name text sed_expr extra)
  add_test(NAME err_ugwp_${name} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/err_ugwp_${name}' && mkdir -p '${W}/err_ugwp_${name}/out' && sed -e \"${sed_expr}\" '${REF_RGNGW}/forecast/namelist.atmosphere' > '${W}/err_ugwp_${name}/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"${text}\" '${EXE}' run '${REF_RGNGW}/init/x1.10242.init.nc' '${W}/err_ugwp_${name}/out' --namelist '${W}/err_ugwp_${name}/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 1 --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' ${extra}")
endfunction()
cppmpas_ugwp_error(ngw_no_diags "bl_ugwp_gwdo with config_ngw_scheme = true and config_ugwp_diags = false"
  "s/config_ugwp_diags = true/config_ugwp_diags = false/" "--ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package'")
cppmpas_ugwp_error(diags_no_ngw "bl_ugwp_gwdo with config_ngw_scheme = false and config_ugwp_diags = true"
  "s/config_ngw_scheme = true/config_ngw_scheme = false/" "--ugwp-oro-dir '${REF_RGNGW}/init'")
# (the namelist's value table, namelist_table.inc, refuses another config_knob_ugwp_tauamp before
# check_physics_supported does; unit_namelist covers the latter)
cppmpas_ugwp_error(tauamp "config_knob_ugwp_tauamp = 0.2e-3 has no verified port"
  "s/config_ugwp_diags = true/config_ugwp_diags = true\\n    config_knob_ugwp_tauamp = 0.2e-3/" "--ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package'")
cppmpas_ugwp_error(kain_fritsch "which has no verified port (verified: the schemes of"
  "s/config_ngw_scheme = true/config_ngw_scheme = true\\n    config_convection_scheme = 'cu_kain_fritsch'/" "--ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package'")
cppmpas_ugwp_error(ngw_without_ugwp "config_ngw_scheme = true without config_gwdo_scheme = 'bl_ugwp_gwdo'"
  "s/config_gwdo_scheme = 'bl_ugwp_gwdo'/config_gwdo_scheme = 'bl_ysu_gwdo'/" "")
cppmpas_ugwp_error(no_oro_file "x1.10242.ugwp_oro_data.nc" "s/x/x/" "--ugwp-ngw-dir '${REF_RGNGW}/package'")

# One scheme switched off with either suite (cppmpas-data ci/rgoffsw; physics/mpas_atmphys_control.cpp
# check_physics_supported): the longwave radiation (RGXLW, RGCPXLW), the microphysics (RGXMP, RGCPXMP: the scalars of the
# PBL's and the convection's packages only) and the land surface (RGXLSM, RGCPXLSM), each on RG24's or RGCP24's package
# with steps 0-10 and (label long) a 6 h forecast (7 files: history and diagnostics at 00, 03 and 06 h, the restart at
# 03:10); every file and variable of the reference's forecast/; the namelists in tests/namelists/<case> are the
# reference's. GPU: the same runs on the GPU build against the reference and the CPU build's (no new kernel: the scheme
# gates of the physics driver)
function(cppmpas_rg_xoff case tag scalars stepvars fvars)
  cmake_parse_arguments(O "THOMPSON" "" "" ${ARGN})
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(nml ${CMAKE_SOURCE_DIR}/tests/namelists/${case})
  set(o "--scalars ${scalars} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  if(O_THOMPSON)
    string(APPEND o " --thompson '${ref}/tables'")
  endif()
  add_test(NAME namelist_copy_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "cmp '${nml}/steps/namelist.atmosphere' '${ref}/steps/namelist.atmosphere' && cmp '${nml}/forecast/namelist.atmosphere' '${ref}/forecast/namelist.atmosphere'")
  foreach(gpu "" "gpu_")
    set(d ${W}/${gpu}dycore_${case})
    set(dl ${W}/${gpu}dycore_long_${case}_forecast)
    if(gpu)
      set(exe "${GEXE}")
      set(pre ${GPU} --clean ${d} --)
      set(lpre ${GPU} --clean ${dl} --)
      set(cpre ${GPU} --)
    else()
      set(exe "${EXE}")
      set(pre)
      set(lpre)
      set(cpre)
    endif()
    add_test(NAME ${gpu}dycore_run_${case} COMMAND ${pre} ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${d}' && mkdir -p '${d}' && '${exe}' run '${ref}/init/x1.10242.init.nc' '${d}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${o}")
    add_test(NAME ${gpu}dycore_${case}_steps COMMAND ${cpre} ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/steps ${d} ${d}_compare.json ${stepvars})
    add_test(NAME ${gpu}dycore_run_long_${case}_forecast COMMAND ${lpre} ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${dl}' && mkdir -p '${dl}' && '${exe}' run '${ref}/init/x1.10242.init.nc' '${dl}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --every 0 ${o}")
    add_test(NAME ${gpu}dycore_${case}_forecast_all COMMAND ${cpre} ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/forecast ${dl} ${dl}.json 7 ${fvars})
    if(gpu)
      cppmpas_gpu_props(gpu_dycore_run_${case} FIXTURES_SETUP gpu_dycore_${case})
      set_tests_properties(gpu_dycore_run_${case} PROPERTIES TIMEOUT 3600)
      cppmpas_gpu_props(gpu_dycore_${case}_steps FIXTURES_REQUIRED gpu_dycore_${case})
      add_test(NAME gpu_dycore_${case}_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
        ${W}/dycore_${case} ${d} ${d}_vs_cpu.json ${stepvars})
      cppmpas_gpu_props(gpu_dycore_${case}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_${case};dycore_${case}")
      cppmpas_gpu_props(gpu_dycore_run_long_${case}_forecast FIXTURES_SETUP gpu_dycore_long_${case}_forecast LABELS long)
      set_tests_properties(gpu_dycore_run_long_${case}_forecast PROPERTIES TIMEOUT 7200)
      cppmpas_gpu_props(gpu_dycore_${case}_forecast_all FIXTURES_REQUIRED gpu_dycore_long_${case}_forecast LABELS long)
      add_test(NAME gpu_dycore_${case}_forecast_vs_cpu COMMAND ${GPU} -- ${PY} ${T}/streams_compare.py
        ${CPPMPAS_MPAS_COMPARE} ${W}/dycore_long_${case}_forecast ${dl} ${dl}_vs_cpu.json 7 ${fvars})
      cppmpas_gpu_props(gpu_dycore_${case}_forecast_vs_cpu FIXTURES_REQUIRED
        "gpu_dycore_long_${case}_forecast;dycore_long_${case}_forecast" LABELS long)
    else()
      set_tests_properties(dycore_run_${case} PROPERTIES FIXTURES_SETUP dycore_${case} TIMEOUT 3600)
      set_tests_properties(dycore_${case}_steps PROPERTIES FIXTURES_REQUIRED dycore_${case})
      set_tests_properties(dycore_run_long_${case}_forecast PROPERTIES FIXTURES_SETUP dycore_long_${case}_forecast
        TIMEOUT 7200 LABELS long)
      set_tests_properties(dycore_${case}_forecast_all PROPERTIES FIXTURES_REQUIRED dycore_long_${case}_forecast
        LABELS long)
    endif()
  endforeach()
endfunction()
cppmpas_rg_xoff(RGXLW mpas842-dbl-rgxlw-001 qv,qc,qr,qi,qs,qg 165 920)
cppmpas_rg_xoff(RGXMP mpas842-dbl-rgxmp-001 qv,qc,qi 132 870)
cppmpas_rg_xoff(RGXLSM mpas842-dbl-rgxlsm-001 qv,qc,qr,qi,qs,qg 165 920)
cppmpas_rg_xoff(RGCPXLW mpas842-dbl-rgcpxlw-001 ${RGCP_SCALARS} 187 967 THOMPSON)
cppmpas_rg_xoff(RGCPXMP mpas842-dbl-rgcpxmp-001 qv,qc,qi,qs,ni 154 913)
cppmpas_rg_xoff(RGCPXLSM mpas842-dbl-rgcpxlsm-001 ${RGCP_SCALARS} 187 967 THOMPSON)
# their refusals on a limited-area mesh (check_lbc_physics_supported), before the run, on RGL's input
foreach(kind lw mp)
  if(kind STREQUAL "lw")
    set(edit "s/config_physics_suite = 'mesoscale_reference'/&\\n    config_radt_lw_scheme = 'off'/")
    set(sc qv,qc,qr,qi,qs,qg)
    set(text "config_apply_lbcs = true with config_radt_lw_scheme = 'off' has no verified port")
  else()
    set(edit "s/config_physics_suite = 'mesoscale_reference'/&\\n    config_microp_scheme = 'off'/")
    set(sc qv,qc,qi)
    set(text "config_apply_lbcs = true with config_microp_scheme = 'off' has no verified port")
  endif()
  add_test(NAME err_lbc_physics_${kind}off COMMAND ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && sed \"${edit}\" '${REF_RGL}/steps/namelist.atmosphere' > '${W}/err_lbc_physics_${kind}off.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"${text}\" '${EXE}' run '${REF_RGL}/init/rgl.init.nc' '${W}/err_lbc_physics_${kind}off' --namelist '${W}/err_lbc_physics_${kind}off.nml' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' --scalars ${sc} --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  set_tests_properties(err_lbc_physics_${kind}off PROPERTIES FIXTURES_REQUIRED inputs)
endforeach()

# the refusals of configurations no reference runs (the accepted-path review of 1.1.0)
include(${CMAKE_CURRENT_SOURCE_DIR}/refusals.cmake)
# the FP32 build against the single-precision references (CMake option CPPMPAS_FP32)
include(${CMAKE_CURRENT_SOURCE_DIR}/fp32.cmake)
# runs on several ranks (CMake option CPPMPAS_MPI)
include(${CMAKE_CURRENT_SOURCE_DIR}/mpi.cmake)
# the same runs on the GPU (cppmpas_mpi_gpu: CPPMPAS_MPI with CPPMPAS_ENABLE_CUDA)
include(${CMAKE_CURRENT_SOURCE_DIR}/mpi_gpu.cmake)
# the FP32 build on several ranks (cppmpas_fp32_mpi, cppmpas_fp32_mpi_gpu: CPPMPAS_FP32 with CPPMPAS_MPI) against MPAS
# single's own N-rank runs
include(${CMAKE_CURRENT_SOURCE_DIR}/fp32_mpi.cmake)
# the column work budget: the buffer storage of the kernels with large frames, chunked launches (core/column_work.hpp)
include(${CMAKE_CURRENT_SOURCE_DIR}/column_budget.cmake)

# the flag variables of this directory's scope (cppmpas_check_fp_variables: also none set here)
cppmpas_check_fp_variables()
