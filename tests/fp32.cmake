# SPDX-License-Identifier: GPL-3.0-or-later
# The FP32 build (CMake option CPPMPAS_FP32: the executable cppmpas_fp32, real = float) against MPAS-Atmosphere
# 8.4.2's single-precision references (mpas842-sgl-*, PRECISION=single, docs/FP32_PLAN.md) at tolerance 0: the
# same runs as the FP64 dycore tests (ten steps with every step written, the forecast's history and restart files,
# the restart run), with one comparison per file of all its fields. Names start with fp32_.
if(NOT TARGET cppmpas_fp32_cli)
  return()
endif()
set(EXE32 $<TARGET_FILE:cppmpas_fp32_cli>)
# the CUDA build of the FP32 sources (cppmpas_fp32_gpu, below) for the GPU tests
if(TARGET cppmpas_fp32_gpu)
  set(GEXE32 $<TARGET_FILE:cppmpas_fp32_gpu>)
else()
  set(GEXE32 NONE)
endif()
set(GPU32 ${PY} ${T}/gpu_test.py ${GEXE32})

# fp32_add_test / fp32_set_props: add_test / set_tests_properties of a CPU FP32 test of the real-data cases and of its
# GPU twin gpu_<name> (labels gpu; tests/gpu_test.py: skipped without a CUDA build or device, failed with
# CPPMPAS_GPU_REQUIRED): the same command with cppmpas_fp32_gpu for cppmpas_fp32 and its outputs under
# ${W}/gpu_fp32_dycore* / gpu_fp32_initdump* for ${W}/fp32_dycore* / fp32_initdump* (a run's output, named with
# gpu_test.py --clean, is removed before the device probe); the twin of a fixture set up by a twinned test is
# gpu_<fixture>, every other fixture (work_dir, inputs, fp32_iau_RGIAU's links) is the same
set_property(GLOBAL PROPERTY FP32_TWIN_FIXTURES "")
function(fp32_add_test NAME name COMMAND)
  add_test(NAME ${name} COMMAND ${ARGN})
  set(g "${ARGN}")
  string(REPLACE "${EXE32}" "${GEXE32}" g "${g}")
  string(REPLACE "${W}/fp32_dycore" "${W}/gpu_fp32_dycore" g "${g}")
  string(REPLACE "${W}/fp32_initdump" "${W}/gpu_fp32_initdump" g "${g}")
  if(g MATCHES "rm -r?f '([^']+)'")
    add_test(NAME gpu_${name} COMMAND ${GPU32} --clean ${CMAKE_MATCH_1} -- ${g})
  else()
    add_test(NAME gpu_${name} COMMAND ${GPU32} -- ${g})
  endif()
  cppmpas_gpu_props(gpu_${name})
endfunction()
function(fp32_set_props name PROPERTIES)
  set_tests_properties(${name} PROPERTIES ${ARGN})
  cmake_parse_arguments(P "" "FIXTURES_SETUP;LABELS;TIMEOUT" "FIXTURES_REQUIRED" ${ARGN})
  get_property(twins GLOBAL PROPERTY FP32_TWIN_FIXTURES)
  set(labels gpu)
  if(P_LABELS)
    list(APPEND labels ${P_LABELS})
  endif()
  set_tests_properties(gpu_${name} PROPERTIES LABELS "${labels}")
  if(P_FIXTURES_SETUP)
    set_property(GLOBAL APPEND PROPERTY FP32_TWIN_FIXTURES ${P_FIXTURES_SETUP})
    set_tests_properties(gpu_${name} PROPERTIES FIXTURES_SETUP gpu_${P_FIXTURES_SETUP})
  endif()
  if(P_FIXTURES_REQUIRED)
    set(req "")
    foreach(f IN LISTS P_FIXTURES_REQUIRED)
      if(f IN_LIST twins)
        list(APPEND req gpu_${f})
      else()
        list(APPEND req ${f})
      endif()
    endforeach()
    set_tests_properties(gpu_${name} PROPERTIES FIXTURES_REQUIRED "${req}")
  endif()
  if(P_TIMEOUT)
    set_tests_properties(gpu_${name} PROPERTIES TIMEOUT ${P_TIMEOUT})
  endif()
endfunction()
# the GPU's steps against the CPU FP32 run's (every variable of the step files) and the GPU's init block against the
# CPU FP32 build's: gpu_fp32_dycore_<case>_vs_cpu, gpu_fp32_initdump_<case>_vs_cpu
function(fp32_gpu_vs_cpu case nvars)
  add_test(NAME gpu_fp32_dycore_${case}_vs_cpu COMMAND ${GPU32} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/fp32_dycore_${case} ${W}/gpu_fp32_dycore_${case} ${W}/gpu_fp32_dycore_${case}_vs_cpu.json ${nvars})
  cppmpas_gpu_props(gpu_fp32_dycore_${case}_vs_cpu FIXTURES_REQUIRED "fp32_dycore_${case};gpu_fp32_dycore_${case}")
endfunction()
function(fp32_gpu_initdump_vs_cpu case)
  add_test(NAME gpu_fp32_initdump_${case}_vs_cpu COMMAND ${GPU32} -- ${PY} ${T}/compare_arrays.py
    ${W}/fp32_initdump_${case}.nc ${W}/gpu_fp32_initdump_${case}.nc ${INITDUMP_LIST})
  cppmpas_gpu_props(gpu_fp32_initdump_${case}_vs_cpu FIXTURES_REQUIRED "fp32_initdump_${case};gpu_fp32_initdump_${case}")
endfunction()

# cppmpas_fp32 imports none of the C library's float functions and no libmvec function: every one is glibc 2.41's
# port (core/glibc_mathf_host.cpp, core/libmvec_f4.hpp), whatever the host's libm is
# (tests/check_host_libm.py: a missing or empty executable, or an nm that fails, is a failure, not "no import")
add_test(NAME unit_fp32_host_libm COMMAND ${PY} ${T}/check_host_libm.py ${EXE32})
# the single build's scalar tail cells of meshScalingRegionalCell (four lanes: the third of nCells % 4 = 3, every cell of
# nCells < 4) that no single reference runs
add_executable(test_mesh_scaling_tail_fp32 test_mesh_scaling_tail.cpp)
target_link_libraries(test_mesh_scaling_tail_fp32 PRIVATE cppmpas_fp32)
add_test(NAME unit_fp32_mesh_scaling_tail COMMAND test_mesh_scaling_tail_fp32)
# the owned-cell tails (nCellsSolve % 4 per rank) and Kessler's mesh that the FP32 build accepts: exactly the rank
# counts, tails and lateral-boundary runs of the single references (core_atmosphere/atm_dycore.hpp)
# unit_inputs against the FP32 library (real = float: strtof's values, the GOCART check's float hgt at 2500 m)
add_executable(test_fp32_inputs test_inputs.cpp)
target_link_libraries(test_fp32_inputs PRIVATE cppmpas_fp32)
if(CPPMPAS_MPAS_SRC)
  add_test(NAME unit_fp32_inputs COMMAND test_fp32_inputs ${W} ${CPPMPAS_MPAS_SRC})
else()
  add_test(NAME unit_fp32_inputs COMMAND test_fp32_inputs ${W})
endif()
set_tests_properties(unit_fp32_inputs PROPERTIES FIXTURES_REQUIRED work_dir)
add_executable(test_fp32_owned_cells test_fp32_owned_cells.cpp)
target_link_libraries(test_fp32_owned_cells PRIVATE cppmpas_fp32)
add_test(NAME unit_fp32_owned_cells COMMAND test_fp32_owned_cells)
# decimal literals whose double is a float rounding midpoint: real(c) of one would round twice (CPPWRF 492d33c9
# tools/fp32_double_rounding.py, src mode over src/ and tools/)
add_test(NAME unit_fp32_double_rounding COMMAND ${PY} ${CMAKE_SOURCE_DIR}/tools/fp32_double_rounding.py
  ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/tools)

set(REF32_MW ${CPPMPAS_REFS_DIR}/mpas842-sgl-mw-001/MW)
set(REF32_RGCP ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgcp-002/RGCP)
set(INIT32_MW ${REF32_MW}/init/mtn_wave_init.nc)
set(RST32_MW ${REF32_MW}/forecast/restart.0000-01-01_00.30.06.nc)

# MW: steps 0-10 (110 variables of the every-step stream)
add_test(NAME fp32_dycore_run_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_MW' && mkdir -p '${W}/fp32_dycore_MW' && '${EXE32}' run '${INIT32_MW}' '${W}/fp32_dycore_MW' --namelist '${REF32_MW}/steps/namelist.atmosphere' --steps 10")
set_tests_properties(fp32_dycore_run_MW PROPERTIES FIXTURES_SETUP fp32_dycore_MW TIMEOUT 900)
add_test(NAME fp32_dycore_MW_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF32_MW}/steps
  ${W}/fp32_dycore_MW ${W}/fp32_dycore_MW_compare.json 110)
set_tests_properties(fp32_dycore_MW_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_MW)
# MW: the forecast (600 steps, label long): output.nc records 1 and 2 (00:30, 01:00) and the restart file (00:30:06)
string(REPLACE ";" "," DYCORE_RESTART_LIST "${DYCORE_RESTART_FIELDS}")
add_test(NAME fp32_dycore_run_long_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_MW' && mkdir -p '${W}/fp32_dycore_long_MW' && '${EXE32}' run '${INIT32_MW}' '${W}/fp32_dycore_long_MW' --namelist '${REF32_MW}/steps/namelist.atmosphere' --steps 600 --every 0 --write-at 300,301,600 --write-fields ${DYCORE_LONG_LIST}")
set_tests_properties(fp32_dycore_run_long_MW PROPERTIES FIXTURES_SETUP fp32_dycore_long_MW LABELS long TIMEOUT 900)
add_test(NAME fp32_dycore_MW_restart_all COMMAND ${PY} ${T}/compare_arrays.py ${RST32_MW}
  ${W}/fp32_dycore_long_MW/state.0000-01-01_00.30.06.nc ${DYCORE_RESTART_LIST})
add_test(NAME fp32_dycore_MW_output30_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_MW}/forecast/output.nc
  ${W}/fp32_dycore_long_MW/state.0000-01-01_00.30.00.nc ${DYCORE_OUTPUT_LIST} --record 1)
add_test(NAME fp32_dycore_MW_output60_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_MW}/forecast/output.nc
  ${W}/fp32_dycore_long_MW/state.0000-01-01_01.00.00.nc ${DYCORE_OUTPUT_LIST} --record 2)
set_tests_properties(fp32_dycore_MW_restart_all fp32_dycore_MW_output30_all fp32_dycore_MW_output60_all PROPERTIES
  FIXTURES_REQUIRED fp32_dycore_long_MW LABELS long)
# MW: the restart run from the reference's 00:30:06 checkpoint (tests/namelists/MW_restart: the forecast namelist
# restarted): its state at step 0, and output.nc record 2 after 299 steps (label long)
add_test(NAME fp32_dycore_restart0_run_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_restart0_MW' && mkdir -p '${W}/fp32_dycore_restart0_MW' && '${EXE32}' run '${RST32_MW}' '${W}/fp32_dycore_restart0_MW' --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields ${DYCORE_RESTART0_LIST}")
set_tests_properties(fp32_dycore_restart0_run_MW PROPERTIES FIXTURES_SETUP fp32_dycore_restart0_MW)
add_test(NAME fp32_dycore_restart0_MW_all COMMAND ${PY} ${T}/compare_arrays.py ${RST32_MW}
  ${W}/fp32_dycore_restart0_MW/state.0000-01-01_00.30.06.nc ${DYCORE_RESTART0_LIST})
set_tests_properties(fp32_dycore_restart0_MW_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_restart0_MW)
add_test(NAME fp32_dycore_restart_run_long_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_restart_long_MW' && mkdir -p '${W}/fp32_dycore_restart_long_MW' && '${EXE32}' run '${RST32_MW}' '${W}/fp32_dycore_restart_long_MW' --namelist '${NML_RST_MW}' --steps 299 --every 0 --write-at 299 --write-fields ${DYCORE_OUTPUT_LIST}")
set_tests_properties(fp32_dycore_restart_run_long_MW PROPERTIES FIXTURES_SETUP fp32_dycore_restart_long_MW LABELS long
  TIMEOUT 900)
add_test(NAME fp32_dycore_restart_MW_output60_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_MW}/forecast/output.nc
  ${W}/fp32_dycore_restart_long_MW/state.0000-01-01_01.00.00.nc ${DYCORE_OUTPUT_LIST} --record 2)
set_tests_properties(fp32_dycore_restart_MW_output60_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_restart_long_MW
  LABELS long)

# the FP32 build refuses the schemes no single-precision reference verifies (atm_dycore.cpp check_dycore_supported's
# fp32_single_change): every convection_permitting single change of the namelist's verified list (core/namelist.cpp)
# now has its single reference, so no input of this code base reaches that refusal (err_fp32_physics_suite, whose input
# was RGCPTHA's mp_thompson_aerosols, is gone; the YSU / MYNN pairs of RGCPYSU, RGCPYSO and RGMYNN reach it again once
# the namelist accepts them)

set(REF32_JW ${CPPMPAS_REFS_DIR}/mpas842-sgl-jw-002/JW)
set(INIT32_JW ${REF32_JW}/init/x1.40962.init.nc)
# JW: steps 0-10 (every 450 s), and the 24 h forecast (193 steps, label long): output.nc record 1 (24 h) and the
# restart file (00:07:30 of day 2)
add_test(NAME fp32_dycore_run_JW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_JW' && mkdir -p '${W}/fp32_dycore_JW' && '${EXE32}' run '${INIT32_JW}' '${W}/fp32_dycore_JW' --namelist '${REF32_JW}/steps/namelist.atmosphere' --steps 10")
set_tests_properties(fp32_dycore_run_JW PROPERTIES FIXTURES_SETUP fp32_dycore_JW TIMEOUT 900)
add_test(NAME fp32_dycore_JW_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF32_JW}/steps
  ${W}/fp32_dycore_JW ${W}/fp32_dycore_JW_compare.json 110)
set_tests_properties(fp32_dycore_JW_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_JW)
add_test(NAME fp32_dycore_run_long_JW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_JW' && mkdir -p '${W}/fp32_dycore_long_JW' && '${EXE32}' run '${INIT32_JW}' '${W}/fp32_dycore_long_JW' --namelist '${REF32_JW}/steps/namelist.atmosphere' --steps 193 --every 0 --write-at 192,193 --write-fields ${DYCORE_LONG_LIST}")
set_tests_properties(fp32_dycore_run_long_JW PROPERTIES FIXTURES_SETUP fp32_dycore_long_JW LABELS long TIMEOUT 3600)
add_test(NAME fp32_dycore_JW_restart_all COMMAND ${PY} ${T}/compare_arrays.py
  ${REF32_JW}/forecast/restart.0000-01-02_00.07.30.nc ${W}/fp32_dycore_long_JW/state.0000-01-02_00.07.30.nc
  ${DYCORE_RESTART_LIST})
add_test(NAME fp32_dycore_JW_output24h_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_JW}/forecast/output.nc
  ${W}/fp32_dycore_long_JW/state.0000-01-02_00.00.00.nc ${DYCORE_OUTPUT_LIST} --record 1)
set_tests_properties(fp32_dycore_JW_restart_all fp32_dycore_JW_output24h_all PROPERTIES
  FIXTURES_REQUIRED fp32_dycore_long_JW LABELS long)
# MW's init block against the reference's initdump.nc (atm_init_coupled_diagnostics' 4-lane exner for 70 levels)
add_test(NAME fp32_initdump_run_MW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_MW.nc' && '${EXE32}' init '${INIT32_MW}' '${W}/fp32_initdump_MW.nc' --namelist '${REF32_MW}/steps/namelist.atmosphere' --scalars qv --fields ${INITDUMP_LIST}")
set_tests_properties(fp32_initdump_run_MW PROPERTIES FIXTURES_SETUP fp32_initdump_MW)
add_test(NAME fp32_initdump_MW_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_MW}/steps/initdump.nc
  ${W}/fp32_initdump_MW.nc ${INITDUMP_LIST})
set_tests_properties(fp32_initdump_MW_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_MW)
# JW's init block: the deformation weights of the sphere path (atm_initialize_deformation_weights' 4-lane cos / sin)
# and every other initdump field against the reference's initdump.nc
add_test(NAME fp32_initdump_run_JW COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_JW.nc' && '${EXE32}' init '${INIT32_JW}' '${W}/fp32_initdump_JW.nc' --namelist '${REF32_JW}/steps/namelist.atmosphere' --scalars qv --fields ${INITDUMP_LIST}")
set_tests_properties(fp32_initdump_run_JW PROPERTIES FIXTURES_SETUP fp32_initdump_JW)
add_test(NAME fp32_initdump_JW_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_JW}/steps/initdump.nc
  ${W}/fp32_initdump_JW.nc ${INITDUMP_LIST})
set_tests_properties(fp32_initdump_JW_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_JW)

set(REF32_SC ${CPPMPAS_REFS_DIR}/mpas842-sgl-sc-002/SC)
set(INIT32_SC ${REF32_SC}/init/supercell_init.nc)
# SC (Kessler): steps 0-10 (132 variables), initdump, the forecast (601 steps, label long: output.nc record 1 at
# 30 min and the restart file at 00:30:03) and the restart run from that checkpoint (599 steps: record 2)
add_test(NAME fp32_dycore_run_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_SC' && mkdir -p '${W}/fp32_dycore_SC' && '${EXE32}' run '${INIT32_SC}' '${W}/fp32_dycore_SC' --namelist '${REF32_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 10")
set_tests_properties(fp32_dycore_run_SC PROPERTIES FIXTURES_SETUP fp32_dycore_SC TIMEOUT 900)
add_test(NAME fp32_dycore_SC_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF32_SC}/steps
  ${W}/fp32_dycore_SC ${W}/fp32_dycore_SC_compare.json 132)
set_tests_properties(fp32_dycore_SC_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_SC)
add_test(NAME fp32_initdump_run_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_SC.nc' && '${EXE32}' init '${INIT32_SC}' '${W}/fp32_initdump_SC.nc' --namelist '${REF32_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --fields ${INITDUMP_LIST}")
set_tests_properties(fp32_initdump_run_SC PROPERTIES FIXTURES_SETUP fp32_initdump_SC)
add_test(NAME fp32_initdump_SC_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_SC}/steps/initdump.nc
  ${W}/fp32_initdump_SC.nc ${INITDUMP_LIST})
set_tests_properties(fp32_initdump_SC_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_SC)
string(REPLACE ";" "," DYCORE_SC_RESTART_LIST "${DYCORE_SC_RESTART_FIELDS}")
string(REPLACE ";" "," DYCORE_SC_OUTPUT_LIST "${DYCORE_SC_OUTPUT_FIELDS}")
add_test(NAME fp32_dycore_run_long_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_SC' && mkdir -p '${W}/fp32_dycore_long_SC' && '${EXE32}' run '${INIT32_SC}' '${W}/fp32_dycore_long_SC' --namelist '${REF32_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 601 --every 0 --write-at 600,601 --write-fields ${DYCORE_SC_LONG_LIST}")
set_tests_properties(fp32_dycore_run_long_SC PROPERTIES FIXTURES_SETUP fp32_dycore_long_SC LABELS long TIMEOUT 7200)
add_test(NAME fp32_dycore_SC_restart_all COMMAND ${PY} ${T}/compare_arrays.py
  ${REF32_SC}/forecast/restart.0000-01-01_00.30.03.nc ${W}/fp32_dycore_long_SC/state.0000-01-01_00.30.03.nc
  ${DYCORE_SC_RESTART_LIST})
add_test(NAME fp32_dycore_SC_output30_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_SC}/forecast/output.nc
  ${W}/fp32_dycore_long_SC/state.0000-01-01_00.30.00.nc ${DYCORE_SC_OUTPUT_LIST} --record 1)
set_tests_properties(fp32_dycore_SC_restart_all fp32_dycore_SC_output30_all PROPERTIES
  FIXTURES_REQUIRED fp32_dycore_long_SC LABELS long)
add_test(NAME fp32_dycore_restart_run_long_SC COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_restart_long_SC' && mkdir -p '${W}/fp32_dycore_restart_long_SC' && '${EXE32}' run '${REF32_SC}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/fp32_dycore_restart_long_SC' --namelist '${NML_RST_SC}' --scalars qv,qc,qr --steps 599 --every 0 --write-at 599 --write-fields ${DYCORE_SC_RST_OUTPUT_LIST}")
set_tests_properties(fp32_dycore_restart_run_long_SC PROPERTIES FIXTURES_SETUP fp32_dycore_restart_long_SC LABELS long
  TIMEOUT 7200)
add_test(NAME fp32_dycore_restart_SC_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_SC}/forecast/output.nc
  ${W}/fp32_dycore_restart_long_SC/state.0000-01-01_01.00.00.nc ${DYCORE_SC_RST_OUTPUT_LIST} --record 2)
set_tests_properties(fp32_dycore_restart_SC_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_restart_long_SC LABELS long)

# RG (mpas842-sgl-rg-002: x1.10242, 55 levels, dt = 600 s, mesoscale_reference with every scheme 'suite': WSM6, New
# Tiedtke, YSU, the revised MM5 surface layer, Noah, RRTMG LW / SW every 30 min, cloud fraction, GWDO). The FP32 build
# reads CPPWRF's real*4 RRTMG table images (rrtmg_*_tables_r4.bin) from CPPMPAS_CPPWRF_RRTMG. Steps 0-10 (every
# variable of the 11 step files and their global attributes), the init block against initdump.nc, and the 2 h forecast
# as the reference made it (cppmpas run --streams: diag 00:00, history 00:00 / 01:00 / 02:00, the restart file at
# 01:10, restart_timestamp, every variable and attribute)
set(REF32_RG ${CPPMPAS_REFS_DIR}/mpas842-sgl-rg-002/RG)
set(INIT32_RG ${REF32_RG}/init/x1.10242.init.nc)
fp32_add_test(NAME fp32_dycore_run_RG COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RG' && mkdir -p '${W}/fp32_dycore_RG' && '${EXE32}' run '${INIT32_RG}' '${W}/fp32_dycore_RG' --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
fp32_set_props(fp32_dycore_run_RG PROPERTIES FIXTURES_SETUP fp32_dycore_RG TIMEOUT 1800)
fp32_add_test(NAME fp32_dycore_RG_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF32_RG}/steps
  ${W}/fp32_dycore_RG ${W}/fp32_dycore_RG_compare.json 165)
fp32_set_props(fp32_dycore_RG_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_RG)
fp32_add_test(NAME fp32_initdump_run_RG COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_RG.nc' && '${EXE32}' init '${INIT32_RG}' '${W}/fp32_initdump_RG.nc' --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --fields ${INITDUMP_LIST} --unverified")
fp32_set_props(fp32_initdump_run_RG PROPERTIES FIXTURES_SETUP fp32_initdump_RG)
fp32_add_test(NAME fp32_initdump_RG_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_RG}/steps/initdump.nc
  ${W}/fp32_initdump_RG.nc ${INITDUMP_LIST})
fp32_set_props(fp32_initdump_RG_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_RG)
fp32_gpu_vs_cpu(RG 165)
fp32_gpu_initdump_vs_cpu(RG)
fp32_add_test(NAME fp32_dycore_run_RG_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RG_streams' && mkdir -p '${W}/fp32_dycore_RG_streams' && '${EXE32}' run '${INIT32_RG}' '${W}/fp32_dycore_RG_streams' --namelist '${REF32_RG}/forecast/namelist.atmosphere' --streams '${REF32_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
fp32_set_props(fp32_dycore_run_RG_streams PROPERTIES FIXTURES_SETUP fp32_dycore_RG_streams TIMEOUT 1800)
fp32_add_test(NAME fp32_dycore_RG_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RG}/forecast ${W}/fp32_dycore_RG_streams ${W}/fp32_dycore_RG_streams.json 5 702)
fp32_set_props(fp32_dycore_RG_streams_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RG_streams)
# The column work buffer in FP32 (tests/column_budget.cmake's runs for the FP32 build): RG's forecast under
# CPPMPAS_COLUMN_BUDGET_MIB=4, so WSM6 and its reflectivity, YSU, the GWDO, the scalar transport and the convective
# diagnostics keep their arrays in the buffer (column_store_for<true>: the InBuffer instantiations, in float) in
# chunked launches; every stream file against mpas842-sgl-rg-002 and the report (tests/check_column_budget.py). On the
# CPU the host buffer, on the GPU (gpu_fp32_dycore_RG_budget) the device's
set(_d ${W}/fp32_dycore_RG_budget)
add_test(NAME fp32_dycore_RG_budget COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_BUDGET_MIB=4 sh -c
  "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { '${EXE32}' run '${INIT32_RG}' '${_d}' --namelist '${REF32_RG}/forecast/namelist.atmosphere' --streams '${REF32_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' > '${_d}/run.log' 2>&1 || { tail -40 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/streams_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF32_RG}/forecast' '${_d}' '${_d}.json' 5 702 && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 1 --budget-mib 4")
set_tests_properties(fp32_dycore_RG_budget PROPERTIES TIMEOUT 1800)
set(_d ${W}/gpu_fp32_dycore_RG_budget)
add_test(NAME gpu_fp32_dycore_RG_budget COMMAND ${GPU32} --clean ${_d} -- ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_BUDGET_MIB=4 sh -c
  "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { '${GEXE32}' run '${INIT32_RG}' '${_d}' --namelist '${REF32_RG}/forecast/namelist.atmosphere' --streams '${REF32_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' > '${_d}/run.log' 2>&1 || { tail -40 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/streams_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF32_RG}/forecast' '${_d}' '${_d}.json' 5 702 && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 1 --budget-mib 4 --max-stack 16384")
cppmpas_gpu_props(gpu_fp32_dycore_RG_budget)
set_tests_properties(gpu_fp32_dycore_RG_budget PROPERTIES TIMEOUT 1800)
# RGR (mpas842-sgl-rgr-001): RG's forecast restarted from its 01:10 checkpoint to 02:50 (history and diagnostics every
# 50 min from the restart, a checkpoint at 02:10): every file of the reference's restart/ directory
set(REF32_RGR ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgr-001/RGR)
fp32_add_test(NAME fp32_dycore_run_RGR_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGR' && mkdir -p '${W}/fp32_dycore_RGR' && '${EXE32}' run '${REF32_RGR}/forecast/restart.2026-10-12_01.10.00.nc' '${W}/fp32_dycore_RGR' --namelist '${REF32_RGR}/restart/namelist.atmosphere' --streams '${REF32_RGR}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
fp32_set_props(fp32_dycore_run_RGR_restart PROPERTIES FIXTURES_SETUP fp32_dycore_RGR TIMEOUT 1800)
fp32_add_test(NAME fp32_dycore_RGR_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGR}/restart ${W}/fp32_dycore_RGR ${W}/fp32_dycore_RGR.json 5 712)
fp32_set_props(fp32_dycore_RGR_restart_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGR)
# mesoscale_reference in the FP32 build: only with every scheme 'suite' or one of the single changes the single
# references verify (atm_dycore.cpp fp32_single_change). One scheme 'off' other than the convection, the GWDO or the
# cloud fraction (RGXLW, RGXMP, RGXLSM, RGCPXLW, RGCPXMP, RGCPXLSM: FP64 references only) is refused before the run:
# RG's steps namelist with config_radt_lw_scheme = 'off' (RGXLW's change), RGCP's with config_lsm_scheme = 'off'
# (RGCPXLSM's change)
set(edit32 "s/config_physics_suite = 'mesoscale_reference'/&\\n    config_radt_lw_scheme = 'off'/")
add_test(NAME err_fp32_physics_scheme COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && sed \"${edit32}\" '${REF32_RG}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_scheme.nml' && grep -q \"config_radt_lw_scheme = 'off'\" '${W}/err_fp32_physics_scheme.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference' has no verified port in the FP32 build\" '${EXE32}' run '${INIT32_RG}' '${W}/err_fp32_physics_scheme' --namelist '${W}/err_fp32_physics_scheme.nml' --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
# RG24 (mpas842-sgl-rg24-001, label long): RG's 24 h forecast as the reference made it (history and diagnostics every
# 3 h, the restart file at 12:10): every file of its forecast directory, every variable and attribute
set(REF32_RG24 ${CPPMPAS_REFS_DIR}/mpas842-sgl-rg24-001/RG24)
fp32_add_test(NAME fp32_dycore_run_long_RG24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_RG24' && mkdir -p '${W}/fp32_dycore_long_RG24' && '${EXE32}' run '${REF32_RG24}/init/x1.10242.init.nc' '${W}/fp32_dycore_long_RG24' --namelist '${REF32_RG24}/forecast/namelist.atmosphere' --streams '${REF32_RG24}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
fp32_set_props(fp32_dycore_run_long_RG24 PROPERTIES FIXTURES_SETUP fp32_dycore_long_RG24 LABELS long TIMEOUT 7200)
fp32_add_test(NAME fp32_dycore_RG24_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RG24}/forecast ${W}/fp32_dycore_long_RG24 ${W}/fp32_dycore_long_RG24.json 19 2168)
fp32_set_props(fp32_dycore_RG24_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_RG24 LABELS long)
# the physics options off RG's value that no single-precision reference runs (physics/mpas_atmphys_control.cpp
# check_physics_supported): RG's steps namelist with the soundings of the FP64 build's RGSND is refused
set(edit32o "s/config_sounding_interval = 'none'/config_sounding_interval = '01:00:00'/")
add_test(NAME err_fp32_physics_option COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && sed \"${edit32o}\" '${REF32_RG}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_option.nml' && grep -q \"config_sounding_interval = '01:00:00'\" '${W}/err_fp32_physics_option.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"off RG's value has no verified port in the FP32 build\" '${EXE32}' run '${INIT32_RG}' '${W}/err_fp32_physics_option' --namelist '${W}/err_fp32_physics_option.nml' --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")

# The single changes of mesoscale_reference on RG's mesh and init with MPAS's generated default namelist and streams
# (cppmpas-data ci/<case>, as the FP64 cases of the same name), each against its single-precision reference: steps
# 0-10 (every variable of the 11 step files and their global attributes), the forecast as the reference made it
# (cppmpas run --streams: every file of its forecast/ directory, label long) and the restart run from the forecast's
# checkpoint (every file of its restart/ directory, label long).
#   cppmpas_fp32_rg_case(<case> <tag> <scalars> <steps vars> <forecast files> <forecast vars> <restart file>
#                        <restart files> <restart vars> <timeout> [NOSTEPS] [ARGS <run options>...]
#                        [STEPARGS <options>...])
# (<restart file> "": no restart run; NOSTEPS: no steps phase; ARGS: options of every run, e.g. --sfc-dir; STEPARGS:
# of the steps run only)
function(cppmpas_fp32_rg_case case tag scalars nsteps nfc_files nfc_vars rst nrst_files nrst_vars tmo)
  cmake_parse_arguments(O "NOSTEPS" "" "ARGS;STEPARGS" ${ARGN})
  string(REPLACE ";" " " O_ARGS "${O_ARGS}")
  string(REPLACE ";" " " O_STEPARGS "${O_STEPARGS}")
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  string(REPLACE "@REF@" "${ref}" O_ARGS "${O_ARGS}")  # @REF@: the case's reference directory
  string(REPLACE "@REF@" "${ref}" O_STEPARGS "${O_STEPARGS}")
  set(init "${ref}/init/x1.10242.init.nc")
  if(case MATCHES "^RG(DEF|DT|URB)$")
    set(init "${ref}/init/x1.40962.init.nc")
  elseif(case MATCHES "^RG(CP)?LR?$")
    set(init "${ref}/init/rgl.init.nc")
  elseif(case MATCHES "^RGV48L?$")
    set(init "${ref}/init/x5.30210.init.nc")
  endif()
  set(args "--scalars ${scalars} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' ${O_ARGS}")
  if(NOT O_NOSTEPS)
    fp32_add_test(NAME fp32_dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/fp32_dycore_${case}' && mkdir -p '${W}/fp32_dycore_${case}' && '${EXE32}' run '${init}' '${W}/fp32_dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${args} ${O_STEPARGS}")
    fp32_set_props(fp32_dycore_run_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_${case} TIMEOUT 3600)
    fp32_add_test(NAME fp32_dycore_${case}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/steps ${W}/fp32_dycore_${case} ${W}/fp32_dycore_${case}_compare.json ${nsteps})
    fp32_set_props(fp32_dycore_${case}_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_${case})
    fp32_gpu_vs_cpu(${case} ${nsteps})
  endif()
  fp32_add_test(NAME fp32_dycore_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/fp32_dycore_long_${case}' && mkdir -p '${W}/fp32_dycore_long_${case}' && '${EXE32}' run '${init}' '${W}/fp32_dycore_long_${case}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --every 0 ${args}")
  fp32_set_props(fp32_dycore_run_long_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_long_${case} LABELS long
    TIMEOUT ${tmo})
  fp32_add_test(NAME fp32_dycore_${case}_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${W}/fp32_dycore_long_${case} ${W}/fp32_dycore_long_${case}.json ${nfc_files} ${nfc_vars})
  fp32_set_props(fp32_dycore_${case}_streams_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_${case} LABELS long)
  if(NOT rst STREQUAL "")
    fp32_add_test(NAME fp32_dycore_run_${case}_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/fp32_dycore_${case}_restart' && mkdir -p '${W}/fp32_dycore_${case}_restart' && '${EXE32}' run '${ref}/forecast/${rst}' '${W}/fp32_dycore_${case}_restart' --namelist '${ref}/restart/namelist.atmosphere' --streams '${ref}/restart/streams.atmosphere' --every 0 ${args}")
    fp32_set_props(fp32_dycore_run_${case}_restart PROPERTIES FIXTURES_SETUP fp32_dycore_${case}_restart
      LABELS long TIMEOUT ${tmo})
    fp32_add_test(NAME fp32_dycore_${case}_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/restart ${W}/fp32_dycore_${case}_restart ${W}/fp32_dycore_${case}_restart.json ${nrst_files} ${nrst_vars})
    fp32_set_props(fp32_dycore_${case}_restart_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_${case}_restart
      LABELS long)
  endif()
endfunction()
# Kain-Fritsch (RGKF), the original Tiedtke (RGTDK), Noah-MP (RGNMP), Thompson's cloud fraction (RGCFT) and the original
# MM5 surface layer (RGSFC): 24 h with history every 6 h, diag every 3 h and restarts at 12:00 / 24:00, the restart
# run from 12:00 to 24:00
set(_s qv,qc,qr,qi,qs,qg)
set(_r restart.2026-10-12_12.00.00.nc)
cppmpas_fp32_rg_case(RGKF mpas842-sgl-rgkf-002 ${_s} 165 16 2074 ${_r} 9 1131 7200)
cppmpas_fp32_rg_case(RGTDK mpas842-sgl-rgtdk-002 ${_s} 165 16 2068 ${_r} 9 1128 7200)
cppmpas_fp32_rg_case(RGNMP mpas842-sgl-rgnmp-002 ${_s} 165 16 2198 ${_r} 9 1193 7200)
cppmpas_fp32_rg_case(RGCFT mpas842-sgl-rgcft-002 ${_s} 165 16 2068 ${_r} 9 1128 7200)
cppmpas_fp32_rg_case(RGSFC mpas842-sgl-rgsfc-002 ${_s} 165 16 2068 ${_r} 9 1128 7200)

# RGCP (mpas842-sgl-rgcp-002: RG with config_physics_suite = 'convection_permitting': Thompson with n_microp = 7
# sub-steps, Grell-Freitas, the MYNN PBL and surface layer, Noah, RRTMG LW / SW, cloud fraction, GWDO; scalars qv .. qg,
# ni, nr; the Thompson tables of the reference run's tables phase, MPAS single's build_tables): steps 0-10 (every
# variable of the 11 step files), the init block against initdump.nc, and the 2 h forecast as the reference made it
# (diag 00:00, history 00:00 / 01:00 / 02:00, the restart file at 01:10, every variable and attribute)
set(RGCP32_ARGS --scalars qv,qc,qr,qi,qs,qg,ni,nr --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF32_RGCP}/tables')
string(REPLACE ";" " " RGCP32_ARGS "${RGCP32_ARGS}")
fp32_add_test(NAME fp32_dycore_run_RGCP COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGCP' && mkdir -p '${W}/fp32_dycore_RGCP' && '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/fp32_dycore_RGCP' --namelist '${REF32_RGCP}/steps/namelist.atmosphere' ${RGCP32_ARGS} --steps 10")
fp32_set_props(fp32_dycore_run_RGCP PROPERTIES FIXTURES_SETUP fp32_dycore_RGCP TIMEOUT 1800)
fp32_add_test(NAME fp32_dycore_RGCP_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGCP}/steps ${W}/fp32_dycore_RGCP ${W}/fp32_dycore_RGCP_compare.json 187)
fp32_set_props(fp32_dycore_RGCP_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGCP)
fp32_add_test(NAME fp32_initdump_run_RGCP COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_RGCP.nc' && '${EXE32}' init '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/fp32_initdump_RGCP.nc' --namelist '${REF32_RGCP}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr --fields ${INITDUMP_LIST} --unverified")
fp32_set_props(fp32_initdump_run_RGCP PROPERTIES FIXTURES_SETUP fp32_initdump_RGCP)
fp32_add_test(NAME fp32_initdump_RGCP_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_RGCP}/steps/initdump.nc
  ${W}/fp32_initdump_RGCP.nc ${INITDUMP_LIST})
fp32_set_props(fp32_initdump_RGCP_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_RGCP)
fp32_gpu_vs_cpu(RGCP 187)
fp32_gpu_initdump_vs_cpu(RGCP)
fp32_add_test(NAME fp32_dycore_run_RGCP_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGCP_streams' && mkdir -p '${W}/fp32_dycore_RGCP_streams' && '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/fp32_dycore_RGCP_streams' --namelist '${REF32_RGCP}/forecast/namelist.atmosphere' --streams '${REF32_RGCP}/forecast/streams.atmosphere' ${RGCP32_ARGS} --every 0")
fp32_set_props(fp32_dycore_run_RGCP_streams PROPERTIES FIXTURES_SETUP fp32_dycore_RGCP_streams TIMEOUT 1800)
fp32_add_test(NAME fp32_dycore_RGCP_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGCP}/forecast ${W}/fp32_dycore_RGCP_streams ${W}/fp32_dycore_RGCP_streams.json 5 749)
fp32_set_props(fp32_dycore_RGCP_streams_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGCP_streams)

# RGCPR (mpas842-sgl-rgcpr-001, label long): RGCP's 24 h forecast (history and diagnostics every 3 h, the restart file
# at 12:10: every file of its forecast directory) and the restart run from that 12:10 checkpoint to 24:00 (every file
# of restart/)
set(REF32_RGCPR ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgcpr-001/RGCPR)
string(REPLACE "${REF32_RGCP}/tables" "${REF32_RGCPR}/tables" RGCPR32_ARGS "${RGCP32_ARGS}")
fp32_add_test(NAME fp32_dycore_run_long_RGCP24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_RGCP24' && mkdir -p '${W}/fp32_dycore_long_RGCP24' && '${EXE32}' run '${REF32_RGCPR}/init/x1.10242.init.nc' '${W}/fp32_dycore_long_RGCP24' --namelist '${REF32_RGCPR}/forecast/namelist.atmosphere' --streams '${REF32_RGCPR}/forecast/streams.atmosphere' ${RGCPR32_ARGS} --every 0")
fp32_set_props(fp32_dycore_run_long_RGCP24 PROPERTIES FIXTURES_SETUP fp32_dycore_long_RGCP24 LABELS long TIMEOUT 7200)
fp32_add_test(NAME fp32_dycore_RGCP24_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGCPR}/forecast ${W}/fp32_dycore_long_RGCP24 ${W}/fp32_dycore_long_RGCP24.json 19 2227)
fp32_set_props(fp32_dycore_RGCP24_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_RGCP24 LABELS long)
fp32_add_test(NAME fp32_dycore_run_long_RGCPR COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_RGCPR' && mkdir -p '${W}/fp32_dycore_long_RGCPR' && '${EXE32}' run '${REF32_RGCPR}/forecast/restart.2026-10-12_12.10.00.nc' '${W}/fp32_dycore_long_RGCPR' --namelist '${REF32_RGCPR}/restart/namelist.atmosphere' --streams '${REF32_RGCPR}/restart/streams.atmosphere' ${RGCPR32_ARGS} --every 0")
fp32_set_props(fp32_dycore_run_long_RGCPR PROPERTIES FIXTURES_SETUP fp32_dycore_long_RGCPR LABELS long TIMEOUT 7200)
fp32_add_test(NAME fp32_dycore_RGCPR_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGCPR}/restart ${W}/fp32_dycore_long_RGCPR ${W}/fp32_dycore_long_RGCPR.json 7 967)
fp32_set_props(fp32_dycore_RGCPR_restart_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_RGCPR LABELS long)

# The Thompson column check in FP32 (tests/thompson_column/run_check.sh with CPPMPAS_COLUMN_FP32=1): MPAS's own
# Thompson path built with MPAS single's flags (build_ref.sh single) and test_thompson_column built on cppmpas_fp32,
# on the same synthetic columns in binary32, compared bit for bit, and thompson_init's module variables and tables
# (the tables of mpas842-sgl-rgcp-002, tables_sgl.sha256)
add_executable(test_thompson_column_fp32 thompson_column/test_thompson_column.cpp)
target_link_libraries(test_thompson_column_fp32 PRIVATE cppmpas_fp32)
add_test(NAME fp32_thompson_column COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_FP32=1
  ${T}/thompson_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS} ${REF32_RGCP}/tables
  ${W}/fp32_thompson_column $<TARGET_FILE:test_thompson_column_fp32>)
set_tests_properties(fp32_thompson_column PROPERTIES FIXTURES_REQUIRED work_dir)

# The MYNN column check in FP32 (tests/mynn_column/run_check.sh with CPPMPAS_COLUMN_FP32=1): MPAS's own MYNN PBL with
# its driver, the physics interface and tendencies built with MPAS single's flags (build_ref.sh single), against
# test_mynn_column built on cppmpas_fp32, every case of the FP64 check in binary32
# unit_mynn_dst_order in float (tests/CMakeLists.txt), both assembler dialects
add_executable(test_mynn_dst_fp32 test_mynn_dst.cpp)
target_link_libraries(test_mynn_dst_fp32 PRIVATE cppmpas_fp32)
add_test(NAME unit_fp32_mynn_dst_order COMMAND test_mynn_dst_fp32)
add_executable(test_mynn_dst_fp32_intel test_mynn_dst.cpp)
target_link_libraries(test_mynn_dst_fp32_intel PRIVATE cppmpas_fp32)
target_compile_options(test_mynn_dst_fp32_intel PRIVATE -masm=intel)
add_test(NAME unit_fp32_mynn_dst_order_intel COMMAND test_mynn_dst_fp32_intel)
add_executable(test_mynn_column_fp32 mynn_column/test_mynn_column.cpp)
target_link_libraries(test_mynn_column_fp32 PRIVATE cppmpas_fp32)
add_test(NAME fp32_mynn_column COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_FP32=1
  ${T}/mynn_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS} ${W}/fp32_mynn_column
  $<TARGET_FILE:test_mynn_column_fp32>)
set_tests_properties(fp32_mynn_column PROPERTIES FIXTURES_REQUIRED work_dir)

# Grell-Freitas's satvap in FP32 (tests/gf_column/satvap_check.sh): MPAS's own function (module_cu_gf.mpas.F built
# with MPAS single's flags) against test_gf_satvap built on cppmpas_fp32, bit for bit, on the binary32 temperatures
# around its ice / water switch (temp2 - 273.155 < -20 in binary32, GF:4130-4131) and every 1/16 K from 180 to 330 K
add_executable(test_gf_satvap_fp32 gf_column/test_gf_satvap.cpp)
target_link_libraries(test_gf_satvap_fp32 PRIVATE cppmpas_fp32)
add_test(NAME fp32_gf_satvap COMMAND ${T}/gf_column/satvap_check.sh ${CPPMPAS_MPAS_SRC} ${W}/fp32_gf_satvap
  $<TARGET_FILE:test_gf_satvap_fp32>)
set_tests_properties(fp32_gf_satvap PROPERTIES FIXTURES_REQUIRED work_dir)

# The CAM radiation column check in FP32 (tests/cam_column/run_check.sh with CPPMPAS_COLUMN_FP32=1): MPAS's own
# camradinit, cloudiness and CAM LW / SW drivers with camrad built with MPAS single's flags (radiation_column/
# build_ref.sh single), against test_cam_column built on cppmpas_fp32: the r8 tables camradinit leaves (binary64) and
# every pool array (binary32) after each step, on the FP64 check's columns
add_executable(test_cam_column_fp32 cam_column/test_cam_column.cpp)
target_link_libraries(test_cam_column_fp32 PRIVATE cppmpas_fp32)
add_test(NAME fp32_cam_column COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_FP32=1
  ${T}/cam_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MPAS_TABLES} ${W}/fp32_cam_column
  $<TARGET_FILE:test_cam_column_fp32>)
set_tests_properties(fp32_cam_column PROPERTIES FIXTURES_REQUIRED work_dir)

# Every refusal of the FP32 build has a test (an input a single-precision reference does not run, refused with the FP32
# message). tests/fp32_edit_namelist.py sets one option of a reference's steps namelist, tests/fp32_edit_init.py writes
# an init file with a variable-resolution meshDensity or another level count. Not tested because nothing reaches them
# alone: config_radt_cld_dcorrlen (accepted only with an exponential overlap, refused for the overlap),
# config_urban_physics (needs Noah-MP, a scheme other than 'suite'), config_frac_seaice = false and
# config_do_DAcycling = true (the namelist table refuses them first).
set(ERR32 ${CMAKE_COMMAND} -E env sh -c)
set(EDIT_NML ${Python3_EXECUTABLE} -I ${T}/fp32_edit_namelist.py)
set(RG32_ARGS --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}')
string(REPLACE ";" " " RG32_ARGS "${RG32_ARGS}")
string(REPLACE ";" " " EDIT_NML_S "${EDIT_NML}")
# RG's namelist with one option: the dycore list of check_dycore_supported, the physics list of check_physics_supported
# (the options the option sets RGSST, RGRE, RGOV and RGOFF verify are accepted), LBCs and the IAU (refused before any
# file is read)
foreach(spec
    "dycore_overlap|physics|config_radt_cld_overlap|'random'|off its default has no verified port in the FP32 build"
    "dycore_microphysics_top|physics|config_microphysics_top|15000.0|off its default has no verified port in the FP32 build"
    "dycore_n_microp|physics|config_n_microp|3|off its default has no verified port in the FP32 build"
    "dycore_greeness|physics|config_greeness_update|'05:00:00'|off its default has no verified port in the FP32 build"
    "physics_sounding|soundings|config_sounding_interval|'01:00:00'|off RG's value has no verified port in the FP32 build"
    "physics_o3climatology|physics|config_o3climatology|false|off RG's value has no verified port in the FP32 build")
  string(REPLACE "|" ";" f "${spec}")
  list(GET f 0 name)
  list(GET f 1 group)
  list(GET f 2 opt)
  list(GET f 3 val)
  list(GET f 4 msg)
  add_test(NAME err_fp32_${name} COMMAND ${ERR32}
    "mkdir -p '${W}' && ${EDIT_NML_S} '${REF32_RG}/steps/namelist.atmosphere' '${W}/err_fp32_${name}.nml' ${group} ${opt} \"${val}\" && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"${msg}\" '${EXE32}' run '${INIT32_RG}' '${W}/err_fp32_${name}' --namelist '${W}/err_fp32_${name}.nml' ${RG32_ARGS}")
endforeach()
# a MYNN option set's value alone with convection_permitting (RGCP's namelist with config_mynn_cloudpdf = 0, one value
# of RGMYP's set, which the FP64 build accepts alone): only whole sets are verified in FP32
add_test(NAME err_fp32_mynn COMMAND ${ERR32}
  "mkdir -p '${W}' && ${EDIT_NML_S} '${REF32_RGCP}/steps/namelist.atmosphere' '${W}/err_fp32_mynn.nml' physics config_mynn_cloudpdf 0 && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"the MYNN option config_mynn_cloudpdf = 0 (a config_mynn_* value off MPAS's default) has no verified port in the FP32 build\" '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/err_fp32_mynn' --namelist '${W}/err_fp32_mynn.nml' ${RGCP32_ARGS} --steps 1")
# convection_permitting with one scheme 'off' that only FP64 references run (RGCP's steps namelist with
# config_lsm_scheme = 'off', RGCPXLSM's change): refused before the run (atm_dycore.cpp fp32_single_change)
add_test(NAME err_fp32_physics_suite COMMAND ${ERR32}
  "mkdir -p '${W}' && ${EDIT_NML_S} '${REF32_RGCP}/steps/namelist.atmosphere' '${W}/err_fp32_physics_suite.nml' physics config_lsm_scheme \"'off'\" && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a scheme other than 'suite' with config_physics_suite = 'convection_permitting' has no verified port in the FP32 build\" '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/err_fp32_physics_suite' --namelist '${W}/err_fp32_physics_suite.nml' ${RGCP32_ARGS} --steps 1")
# meshes: RGCP's init with one cell of meshDensity 0.5 (a variable-resolution mesh with convection_permitting); with 54
# levels; MW's mesh (1600 cells, nCells % 4 = 0) cut to 55 levels with RGCP's namelist
foreach(spec "mesh_density|density|${REF32_RGCP}/init/x1.10242.init.nc|a variable-resolution mesh (meshDensity other than 1) without config_physics_suite = 'mesoscale_reference' has no verified port in the FP32 build"
             "mesh_levels|levels 54|${REF32_RGCP}/init/x1.10242.init.nc|config_physics_suite = 'convection_permitting' with nVertLevels = 54 (every reference with a physics suite has 55 levels) has no verified port"
             "mesh_cells|levels 55 sphere|${INIT32_MW}|a physics suite on a mesh without a single reference's owned cells % 4, nVertLevels (nCellsSolve 1600, nVertLevels 55")
  string(REPLACE "|" ";" f "${spec}")
  list(GET f 0 name)
  list(GET f 1 mode)
  list(GET f 2 init)
  list(GET f 3 msg)
  add_test(NAME err_fp32_${name} COMMAND ${ERR32}
    "mkdir -p '${W}' && rm -f '${W}/err_fp32_${name}.nc' && '${Python3_EXECUTABLE}' -I '${T}/fp32_edit_init.py' '${init}' '${W}/err_fp32_${name}.nc' ${mode} && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"${msg}\" '${EXE32}' run '${W}/err_fp32_${name}.nc' '${W}/err_fp32_${name}' --namelist '${REF32_RGCP}/steps/namelist.atmosphere' ${RGCP32_ARGS} --steps 1")
endforeach()
# Kessler on SC's mesh cut to 39 levels (SC's single references run 40: the sedimentation loop's 4-lane powf over the
# levels then ends in a scalar tail of 3); refused by the rule of both builds (core_atmosphere/atm_dycore.cpp
# check_dycore_supported), before the FP32 build's rule on the owned cells
add_test(NAME err_fp32_kessler_levels COMMAND ${ERR32}
  "mkdir -p '${W}' && rm -f '${W}/err_fp32_kessler_levels.nc' && '${Python3_EXECUTABLE}' -I '${T}/fp32_edit_init.py' '${INIT32_SC}' '${W}/err_fp32_kessler_levels.nc' levels 39 && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"config_microp_scheme = 'mp_kessler' with nVertLevels = 39 (every reference with Kessler has 40 levels) has no verified port\" '${EXE32}' run '${W}/err_fp32_kessler_levels.nc' '${W}/err_fp32_kessler_levels' --namelist '${REF32_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 1")
# New Tiedtke's 15 km with the drivers' float dx_p (tools/cppmpas.cpp run, phys::check_physics_on_mesh, whose margin
# refuses dx < 15000 * (1 + 1e-6) = 15000.015): RG's init with meshDensity 65576.9609 in its first cell (a vector lane
# of driver_convection) and config_len_disp = 240037.734, where the 4-lane powf gives dx 15000.0137 (inside the
# margin) and the scalar powf, like the double pow rounded to float, 15000.0156 (outside it): only the lane refuses
add_test(NAME err_fp32_min_dx_lane COMMAND ${ERR32}
  "d='${W}/err_fp32_min_dx_lane' && rm -rf \"$d\" && mkdir -p \"$d/out\" && '${Python3_EXECUTABLE}' -I '${T}/fp32_edit_init.py' '${INIT32_RG}' \"$d/init.nc\" set meshDensity 65576.9609 && ${EDIT_NML_S} '${REF32_RG}/steps/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_len_disp 240037.734 && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"physics: config_convection_scheme = 'cu_ntiedtke' with a cell whose dx (config_len_disp / meshDensity**0.25) is below 15 km\" '${EXE32}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/namelist.atmosphere\" ${RG32_ARGS} && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# New Tiedtke's 15 km margin (phys::check_physics_on_mesh, 1e-6 of 15 km): RG's uniform init with config_len_disp =
# 15000.0078125 (8 float steps above 15 km), within the margin
add_test(NAME err_fp32_min_dx_margin COMMAND ${ERR32}
  "d='${W}/err_fp32_min_dx_margin' && rm -rf \"$d\" && mkdir -p \"$d/out\" && ${EDIT_NML_S} '${REF32_RG}/steps/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_len_disp 15000.0078125 && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"physics: config_convection_scheme = 'cu_ntiedtke' with a cell whose dx (config_len_disp / meshDensity**0.25) is below 15 km\" '${EXE32}' run '${INIT32_RG}' \"$d/out\" --namelist \"$d/namelist.atmosphere\" ${RG32_ARGS} && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the sphere path's cosf / sinf lanes of atm_initialize_deformation_weights (core_atmosphere/atm_init.cpp): RG's init
# with 3 edges on its first cell (the single executable's scalar loop), with 4 (the first group alone, no remainder
# call) and with 8 (its second group of four lanes)
foreach(n 3 4 8)
  add_test(NAME err_fp32_nedges_${n} COMMAND ${ERR32}
    "d='${W}/err_fp32_nedges_${n}' && rm -rf \"$d\" && mkdir -p \"$d/out\" && '${Python3_EXECUTABLE}' -I '${T}/fp32_edit_init.py' '${INIT32_RG}' \"$d/init.nc\" degree ${n} && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"atm_initialize_deformation_weights: nEdgesOnCell = ${n} (cell 1) on a spherical mesh has no verified port in the FP32 build\" '${EXE32}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF32_RG}/steps/namelist.atmosphere' ${RG32_ARGS} && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
endforeach()
# config_len_disp beyond FLT_MAX (an infinity as the FP32 build's real; MPAS single's real(4) cannot read it)
add_test(NAME err_fp32_len_disp COMMAND ${ERR32}
  "mkdir -p '${W}' && ${EDIT_NML_S} '${REF32_MW}/steps/namelist.atmosphere' '${W}/err_fp32_len_disp.nml' nhyd_model config_len_disp 1.0e40 && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"namelist option config_len_disp = 1.0e40 has no verified port: not finite\" '${EXE32}' run '${INIT32_MW}' '${W}/err_fp32_len_disp' --namelist '${W}/err_fp32_len_disp.nml' --steps 1 --every 0")
# the GOCART aerosols (RGTHAG's FP64 init, nwfa / nifa not zero) with RGTHA's single-precision namelist and tables: no
# single-precision reference has them (tools/cppmpas.cpp run, after physics_core_init)
add_test(NAME err_fp32_gocart COMMAND ${ERR32}
  "mkdir -p '${W}' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"mp_thompson_aerosols with the init's GOCART aerosols (nwfa or nifa not zero) on one rank has no verified port in the FP32 build\" '${EXE32}' run '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgthag-001/RGTHAG/init/x1.10242.init.nc' '${W}/err_fp32_gocart' --namelist '${CPPMPAS_REFS_DIR}/mpas842-sgl-rgtha-002/RGTHA/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${CPPMPAS_REFS_DIR}/mpas842-sgl-rgtha-002/RGTHA/tables' --steps 1 --every 0")
# a restart from an FP64 checkpoint (MW's): MPAS single would round its doubles on reading; no reference runs that
add_test(NAME err_fp32_restart_fp64 COMMAND ${PY} ${T}/expect_error.py
  "an FP64 (double-precision) checkpoint has no verified port as the restart file of the FP32 build"
  ${EXE32} run ${REF_MW}/forecast/restart.0000-01-01_00.30.06.nc ${W}/err_fp32_restart_fp64 --namelist
  ${CMAKE_SOURCE_DIR}/tests/namelists/MW_restart/namelist.atmosphere --steps 1 --every 0)
# a restart on one rank from RGTHAGP4's single-precision checkpoint of a GOCART cold start (12:00, made on 4 ranks):
# its nwfa2d is not that of MPAS's aerosol profiles, refused as the GOCART cold start is (tools/cppmpas.cpp run)
set(_g ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgthagp4-001/RGTHAGP4)
add_test(NAME err_fp32_gocart_restart COMMAND ${ERR32}
  "d='${W}/err_fp32_gocart_restart' && rm -rf \"$d\" && mkdir -p \"$d/out\" && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a restart with mp_thompson_aerosols from a checkpoint whose nwfa2d is not that of MPAS's aerosol profiles\" '${EXE32}' run '${_g}/forecast/restart.2026-10-12_12.00.00.nc' \"$d/out\" --namelist '${_g}/restart/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${_g}/tables' --steps 1 --every 0")
# a real*8 RRTMG table image under the real*4 name (CPPWRF's rrtmg_lw_tables.bin as rrtmg_lw_tables_r4.bin): the shared
# reader would narrow it after the read, which is not MPAS single's table (physics/mpas_atmphys_radiation.cpp
# init_radiation_rrtmg)
add_test(NAME err_fp32_rrtmg_r8_as_r4 COMMAND ${ERR32}
  "d='${W}/err_fp32_rrtmg_r8_as_r4' && rm -rf \"$d\" && mkdir -p \"$d/out\" \"$d/rrtmg\" && ln -s '${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables.bin' \"$d/rrtmg/rrtmg_lw_tables_r4.bin\" && ln -s '${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables_r4.bin' \"$d/rrtmg/rrtmg_sw_tables_r4.bin\" && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"bytes, not the\" '${EXE32}' run '${INIT32_RG}' \"$d/out\" --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg \"$d/rrtmg\"")
# the same with the SW image (rrtmg_sw_tables.bin as rrtmg_sw_tables_r4.bin, the LW image the real*4 one)
add_test(NAME err_fp32_rrtmg_sw_r8_as_r4 COMMAND ${ERR32}
  "d='${W}/err_fp32_rrtmg_sw_r8_as_r4' && rm -rf \"$d\" && mkdir -p \"$d/out\" \"$d/rrtmg\" && ln -s '${CPPMPAS_CPPWRF_RRTMG}/rrtmg_lw_tables_r4.bin' \"$d/rrtmg/rrtmg_lw_tables_r4.bin\" && ln -s '${CPPMPAS_CPPWRF_RRTMG}/rrtmg_sw_tables.bin' \"$d/rrtmg/rrtmg_sw_tables_r4.bin\" && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"init_radiation_sw: \" '${EXE32}' run '${INIT32_RG}' \"$d/out\" --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg \"$d/rrtmg\"")
# the radiation-replay dump of the FP32 build (CPPMPAS_RADIATION_DUMP, RG's single-precision steps for one step): every
# real record holds the build's floats widened to doubles (tests/check_radiation_dump.py), the physics arrays (@...)
# included
add_test(NAME fp32_radiation_dump_RG COMMAND ${ERR32}
  "d='${W}/fp32_radiation_dump_RG' && rm -rf \"$d\" && mkdir -p \"$d/run\" && CPPMPAS_RADIATION_DUMP=\"$d\" '${EXE32}' run '${INIT32_RG}' \"$d/run\" --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 1 --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' && '${Python3_EXECUTABLE}' -I '${T}/check_radiation_dump.py' \"$d/radiation.0.bin\" @pres_p @t_p @qv_p @dz_p glw")
set_tests_properties(err_fp32_len_disp err_fp32_gocart err_fp32_restart_fp64 err_fp32_gocart_restart
  err_fp32_rrtmg_r8_as_r4 err_fp32_rrtmg_sw_r8_as_r4 fp32_radiation_dump_RG PROPERTIES FIXTURES_REQUIRED inputs)
# a variable-resolution limited-area run: RGL's init with one cell of meshDensity 0.5 and RGL's steps namelist
# (mesoscale_reference, config_apply_lbcs = true): the relaxation zones with meshScalingRegional* other than 1. With
# config_h_ScaleWithMesh = false; check_mesh_density_supported refuses it in both builds (err_varres_unscaled_lbcs), and
# with it true as well (err_varres_scaled_lbcs), before the FP32 build's own refusal of such a mesh with boundaries
set(REF32_RGL ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgl-002/RGL)
add_test(NAME err_fp32_mesh_density_lbc COMMAND ${ERR32}
  "mkdir -p '${W}' && rm -f '${W}/err_fp32_mesh_density_lbc.nc' && '${Python3_EXECUTABLE}' -I '${T}/fp32_edit_init.py' '${REF32_RGL}/init/rgl.init.nc' '${W}/err_fp32_mesh_density_lbc.nc' density && ${EDIT_NML_S} '${REF32_RGL}/steps/namelist.atmosphere' '${W}/err_fp32_mesh_density_lbc.nml' nhyd_model config_h_ScaleWithMesh false && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"config_apply_lbcs = true with config_h_ScaleWithMesh = false on a variable-resolution mesh (meshDensity other than 1) has no verified port\" '${EXE32}' run '${W}/err_fp32_mesh_density_lbc.nc' '${W}/err_fp32_mesh_density_lbc' --namelist '${W}/err_fp32_mesh_density_lbc.nml' ${RG32_ARGS} --lbc-dir '${REF32_RGL}/lbc' --lbc-streams '${REF32_RGL}/steps/streams.atmosphere'")
# The option sets on the same package: config_microp_re (RGRE), the buckets and the convection / PBL / radiation
# intervals (RGOV), the convection, GWDO and cloud fraction 'off' with the albedo options off and config_ysu_pblmix
# (RGOFF), and the SST / skin / deep-soil updates (RGSST: 48 h with the surface stream of the reference's sfc/
# directory, the restart run from 24:00 to 48:00)
cppmpas_fp32_rg_case(RGRE mpas842-sgl-rgre-002 ${_s} 165 16 2068 ${_r} 9 1128 7200)
cppmpas_fp32_rg_case(RGOV mpas842-sgl-rgov-002 ${_s} 165 16 2068 ${_r} 9 1128 7200)
cppmpas_fp32_rg_case(RGOFF mpas842-sgl-rgoff-002 ${_s} 165 16 2022 ${_r} 9 1101 7200)
# RGOFF's switches one at a time (RGOS*, RGCPOS*: tests/CMakeLists.txt; mpas842-sgl-rgos{a,b,c}-001,
# rgcpos{a,b,c}-001), the same files and variables as the FP64 references
foreach(_p IN LISTS RGOS_PARTS)
  list(GET RGOS_VARS_${_p} 0 _fv)
  list(GET RGOS_VARS_${_p} 1 _rv)
  cppmpas_fp32_rg_case(RGOS${_p} mpas842-sgl-rgos${RGOS_REL_${_p}}-001 ${_s} 165 16 ${_fv} ${_r} 9 ${_rv} 7200)
  if(NOT _p STREQUAL "YSU")
    list(GET RGCPOS_VARS_${_p} 0 _fv)
    list(GET RGCPOS_VARS_${_p} 1 _rv)
    cppmpas_fp32_rg_case(RGCPOS${_p} mpas842-sgl-rgcpos${RGOS_REL_${_p}}-001 qv,qc,qr,qi,qs,qg,ni,nr 187 16 ${_fv}
      ${_r} 9 ${_rv} 7200 ARGS --thompson '@REF@/tables')
  endif()
endforeach()
cppmpas_fp32_rg_case(RGSST mpas842-sgl-rgsst-002 ${_s} 165 28 3336 restart.2026-10-13_00.00.00.nc 17 1960 14400
  ARGS --sfc-dir '@REF@/sfc' STEPARGS --sfc-streams '@REF@/steps/streams.atmosphere')
# RGDT (x1.40962, the default configuration with config_dt = 480 s and a 09 UTC start, 6 h: no restart run)
cppmpas_fp32_rg_case(RGDT mpas842-sgl-rgdt-002 ${_s} 165 6 821 "" 0 0 7200)
# Noah-MP's option sets RGNMA .. RGNMH (cppmpas-data ci/rgnm: RGNMP's package with other config_noahmp_iopt_*
# values, two cases per reference release)
foreach(_p ab cd ef gh)
  foreach(_c IN ITEMS A B C D E F G H)
    string(TOLOWER ${_c} _l)
    if(_p MATCHES "${_l}")
      cppmpas_fp32_rg_case(RGNM${_c} mpas842-sgl-rgnm${_p}-002 ${_s} 165 16 2198 ${_r} 9 1193 7200)
    endif()
  endforeach()
endforeach()
# RGDEF: MPAS's default configuration on x1.40962 (24 h, the forecast's every stream file; no restart run)
cppmpas_fp32_rg_case(RGDEF mpas842-sgl-rgdef-002 ${_s} 165 15 1772 "" 0 0 14400)
# RGV48 and RGV48L (cppmpas-data ci/rgv48): RG's recipe on the 240-48 km variable-resolution mesh x5.30210 (30210
# cells, 27095 distinct meshDensity values, config_len_disp = 48000 m, dt = 240 s), mesoscale_reference with every
# scheme 'suite'. The single references verify the meshDensity pows (atm_compute_mesh_scaling: the _ZGVbN4vv_powf
# lanes of meshScalingRegionalCell for cells 1-30208 and the scalar powf of 30209-30210; the dx_p of New Tiedtke and
# the cloud fraction, 4-lane, and of YSU-GWDO and the surface layer, scalar) and a physics suite on nCells % 4 = 2
# beside x1.10242. RGV48 (mpas842-sgl-rgv48-002, Intel; -001 AMD identical through refcompare): steps 0-10, the init
# block against initdump.nc (the four meshScaling* arrays among its fields), the 2 h forecast (diag 00:00, history
# 00 / 01 / 02 h, the restart at 01:04)
cppmpas_fp32_rg_case(RGV48 mpas842-sgl-rgv48-002 ${_s} 165 5 702 "" 0 0 3600)
set(REF32_RGV48 ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgv48-002/RGV48)
fp32_add_test(NAME fp32_initdump_run_RGV48 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_RGV48.nc' && '${EXE32}' init '${REF32_RGV48}/init/x5.30210.init.nc' '${W}/fp32_initdump_RGV48.nc' --namelist '${REF32_RGV48}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --fields ${INITDUMP_LIST} --unverified")
fp32_set_props(fp32_initdump_run_RGV48 PROPERTIES FIXTURES_SETUP fp32_initdump_RGV48)
fp32_add_test(NAME fp32_initdump_RGV48_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_RGV48}/steps/initdump.nc
  ${W}/fp32_initdump_RGV48.nc ${INITDUMP_LIST})
fp32_set_props(fp32_initdump_RGV48_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_RGV48)
fp32_gpu_initdump_vs_cpu(RGV48)
# no restart run: a restart run starts its physics alarms at the restart time (mpas_atmphys_manager.F:457-476, the
# radiation from 01:04), so the forecast's later files are not what MPAS's restart run from RGV48's 01:04 (or
# RGV48L's 06:04) checkpoint writes (the FP32 run from 01:04 differs from the 02:00 history in 46 of 59 fields); a
# variable-resolution restart run needs a reference with a restart phase (as RGR's)
# RGV48L (mpas842-sgl-rgv48l-002, Intel, label long): the 12 h forecast as the reference made it (history and diag
# every 3 h, the restart at 06:04: every file of its forecast directory, every variable and attribute)
cppmpas_fp32_rg_case(RGV48L mpas842-sgl-rgv48l-002 ${_s} 0 11 1336 "" 0 0 14400 NOSTEPS)
# The limited-area mesh with lateral boundaries: RGL (steps with the lbc_in stream of the steps run, the 24 h forecast)
# and RGLR (its 24 h forecast and the restart run from 09:00)
cppmpas_fp32_rg_case(RGL mpas842-sgl-rgl-002 ${_s} 165 15 1772 "" 0 0 7200
  ARGS --lbc-dir '@REF@/lbc' STEPARGS --lbc-streams '@REF@/steps/streams.atmosphere')
cppmpas_fp32_rg_case(RGLR mpas842-sgl-rglr-002 ${_s} 0 16 2068 restart.2026-10-12_09.00.00.nc 11 1336 7200 NOSTEPS
  ARGS --lbc-dir '@REF@/lbc')
# RGCPL and RGCPLR: RGL and RGLR with config_physics_suite = 'convection_permitting' (mpas842-sgl-rgcpl-002, both cases)
cppmpas_fp32_rg_case(RGCPL mpas842-sgl-rgcpl-002 qv,qc,qr,qi,qs,qg,ni,nr 187 15 1823 "" 0 0 7200
  ARGS --lbc-dir '@REF@/lbc' --thompson '@REF@/tables' STEPARGS --lbc-streams '@REF@/steps/streams.atmosphere')
cppmpas_fp32_rg_case(RGCPLR mpas842-sgl-rgcpl-002 qv,qc,qr,qi,qs,qg,ni,nr 0 16 2160 restart.2026-10-12_09.00.00.nc 11
  1387 7200 NOSTEPS ARGS --lbc-dir '@REF@/lbc' --thompson '@REF@/tables')
# RGTHA: Thompson with the aerosols (mp_thompson_aerosols) on the single-change package: scalars ni, nr, nc, nifa, nwfa,
# the reference run's Thompson tables, the RRTMG shortwave aerosol optics (aer_opt 3)
cppmpas_fp32_rg_case(RGTHA mpas842-sgl-rgtha-002 qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa 220 16 2121 ${_r} 9 1162 7200
  ARGS --thompson '@REF@/tables')
# RGIAU: the IAU ('on', the 6 h window) on RG's package (mpas842-sgl-rgiau-002: its increments x1.10242.AmB.*.nc in
# single precision, linked under the start and the restart time as the reference runs read them): steps 0-10, the
# 12 h forecast (the restarts at 03:10, 06:20, 09:30) and the restart run from 03:10, inside the window
set(REF32_RGIAU ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgiau-002/RGIAU)
set(RGIAU32_LINKS ${W}/fp32_iau_RGIAU)
add_test(NAME fp32_iau_links_RGIAU COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${RGIAU32_LINKS}' && mkdir -p '${RGIAU32_LINKS}' && test -f '${REF32_RGIAU}/iau/${RGIAU_AMB}' && ln -s '${REF32_RGIAU}/iau/${RGIAU_AMB}' '${RGIAU32_LINKS}/${RGIAU_AMB}' && ln -s '${REF32_RGIAU}/iau/${RGIAU_AMB}' '${RGIAU32_LINKS}/x1.10242.AmB.2026-10-12_03.10.00.nc'")
set_tests_properties(fp32_iau_links_RGIAU PROPERTIES FIXTURES_SETUP fp32_iau_RGIAU FIXTURES_REQUIRED work_dir)
cppmpas_fp32_rg_case(RGIAU mpas842-sgl-rgiau-002 ${_s} 165 13 1928 restart.2026-10-12_03.10.00.nc 5 712 7200
  ARGS --iau-dir '${RGIAU32_LINKS}' STEPARGS --iau-streams '@REF@/steps/streams.atmosphere')
foreach(_t fp32_dycore_run_RGIAU fp32_dycore_run_long_RGIAU fp32_dycore_run_RGIAU_restart
    gpu_fp32_dycore_run_RGIAU gpu_fp32_dycore_run_long_RGIAU gpu_fp32_dycore_run_RGIAU_restart)
  set_property(TEST ${_t} APPEND PROPERTY FIXTURES_REQUIRED fp32_iau_RGIAU)
endforeach()
# RGUGWP: the NOAA-GSL UGWP orographic drag alone on RG24's package (the init's orographic statistics; the restart run
# from 12:10)
cppmpas_fp32_rg_case(RGUGWP mpas842-sgl-rgugwp-002 ${_s} 165 19 2168 restart.2026-10-12_12.10.00.nc 7 920 7200
  ARGS --ugwp-oro-dir '@REF@/init' STEPARGS --ugwp-streams '@REF@/steps/streams.atmosphere')
# RGOML: MPAS's 1-d ocean mixed layer (config_oml1d = true) on RG24's package (the restart run from 12:10)
cppmpas_fp32_rg_case(RGOML mpas842-sgl-rgoml-002 ${_s} 165 19 2168 restart.2026-10-12_12.10.00.nc 7 920 7200)
# RGNGW: the NOAA-GSL UGWP drag with the non-stationary drag and its diagnostics on RG24's package (the orographic
# statistics of the init, ugwp_limb_tau.nc of the package; the restart run from 12:10)
cppmpas_fp32_rg_case(RGNGW mpas842-sgl-rgngw-002 ${_s} 165 24 2278 restart.2026-10-12_12.10.00.nc 9 964 7200
  ARGS --ugwp-oro-dir '@REF@/init' --ugwp-ngw-dir '@REF@/package' STEPARGS --ugwp-streams '@REF@/steps/streams.atmosphere')
# The LES models on the supercell (SC's package with config_les_model; the tke scalar after qv, qc, qr): steps 0-10
# (143 variables), the 601 steps as SC's (the checkpoint at 00:30:03 and output.nc record 1, tke and rainnc included)
# and the restart run from that checkpoint (its 599 steps: output.nc record 2) with the FP64 cases' restart namelists
# (tests/namelists/<case>_restart)
foreach(case SCLES SCTKE)
  string(TOLOWER ${case} _l)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-${_l}-002/${case})
  set(_nml ${CMAKE_SOURCE_DIR}/tests/namelists/${case}_restart/namelist.atmosphere)
  fp32_add_test(NAME fp32_dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/fp32_dycore_${case}' && mkdir -p '${W}/fp32_dycore_${case}' && '${EXE32}' run '${ref}/init/supercell_init.nc' '${W}/fp32_dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 10")
  fp32_set_props(fp32_dycore_run_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_${case} TIMEOUT 900)
  fp32_add_test(NAME fp32_dycore_${case}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/fp32_dycore_${case} ${W}/fp32_dycore_${case}_compare.json 143)
  fp32_set_props(fp32_dycore_${case}_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_${case})
  fp32_gpu_vs_cpu(${case} 143)
  fp32_add_test(NAME fp32_dycore_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/fp32_dycore_long_${case}' && mkdir -p '${W}/fp32_dycore_long_${case}' && '${EXE32}' run '${ref}/init/supercell_init.nc' '${W}/fp32_dycore_long_${case}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${LES_SCALARS} --steps 601 --every 0 --write-at 600,601 --write-fields ${DYCORE_LES_LONG_LIST}")
  fp32_set_props(fp32_dycore_run_long_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_long_${case} LABELS long
    TIMEOUT 7200)
  fp32_add_test(NAME fp32_dycore_${case}_all COMMAND ${CMAKE_COMMAND} -E env sh -c
    "${Python3_EXECUTABLE} -I '${T}/compare_arrays.py' '${ref}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/fp32_dycore_long_${case}/state.0000-01-01_00.30.03.nc' ${DYCORE_LES_RESTART_LIST} && ${Python3_EXECUTABLE} -I '${T}/compare_arrays.py' '${ref}/forecast/output.nc' '${W}/fp32_dycore_long_${case}/state.0000-01-01_00.30.00.nc' ${DYCORE_LES_OUTPUT_LIST} --record 1")
  fp32_set_props(fp32_dycore_${case}_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_${case} LABELS long)
  fp32_add_test(NAME fp32_dycore_restart_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/fp32_dycore_restart_long_${case}' && mkdir -p '${W}/fp32_dycore_restart_long_${case}' && '${EXE32}' run '${ref}/forecast/restart.0000-01-01_00.30.03.nc' '${W}/fp32_dycore_restart_long_${case}' --namelist '${_nml}' --scalars ${LES_SCALARS} --steps 599 --every 0 --write-at 599 --write-fields ${DYCORE_LES_OUTPUT_LIST}")
  fp32_set_props(fp32_dycore_restart_run_long_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_restart_long_${case}
    LABELS long TIMEOUT 7200)
  fp32_add_test(NAME fp32_dycore_restart_${case}_all COMMAND ${PY} ${T}/compare_arrays.py ${ref}/forecast/output.nc
    ${W}/fp32_dycore_restart_long_${case}/state.0000-01-01_01.00.00.nc ${DYCORE_LES_OUTPUT_LIST} --record 2)
  fp32_set_props(fp32_dycore_restart_${case}_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_restart_long_${case}
    LABELS long)
endforeach()
# RGURB: Noah-MP with the urban physics (config_urban_physics = true) on RGDEF's package (x1.40962, 24 h, the restart
# run from 12:00)
cppmpas_fp32_rg_case(RGURB mpas842-sgl-rgurb-002 ${_s} 165 16 2198 ${_r} 9 1193 14400)
# RGCAM: the CAM longwave and shortwave radiation on RG24's package (history every 3 h; the restarts at 12:00 and 24:00,
# the restart run from 12:00): camrad's interface in REAL (coszrs with the 4-lane sinf / cosf, q, lwups' TSK**4), the
# literals without _r8 binary32, abstot / absnxt / emstot stored as REAL between the calls (physics/
# mpas_atmphys_radiation_cam.cpp, physics/cam/)
cppmpas_fp32_rg_case(RGCAM mpas842-sgl-rgcam-002 ${_s} 165 20 2464 ${_r} 9 1128 7200)
# The year end (cppmpas-data ci/rgye, ci/rgsstye; single references of the same names): RG's package from
# 2024-12-30_00:00:00 (a leap year's day 365) across December 31 into January 1 2025: steps 0-10, the 49 h forecast
# (history every 7 h, diagnostics every 3 h, the restart at 2024-12-31_18:00) and the restart run from it to 49:00
# across the year end. RGCAMYE: the CAM radiation (its ozone, aerosol and CO2 year wraps; xtime_s modulo one day at
# 24:00 and 48:00)
set(_ye restart.2024-12-31_18.00.00.nc)
cppmpas_fp32_rg_case(RGYE mpas842-sgl-rgye-001 ${_s} 165 26 2941 ${_ye} 3 504 14400)
cppmpas_fp32_rg_case(RGCAMYE mpas842-sgl-rgcamye-001 ${_s} 165 26 2941 ${_ye} 3 504 14400)
# RGCPYE: convection_permitting (Thompson's tables of the reference)
cppmpas_fp32_rg_case(RGCPYE mpas842-sgl-rgcpye-001 qv,qc,qr,qi,qs,qg,ni,nr 187 26 2998 ${_ye} 3 547 14400
  ARGS --thompson '@REF@/tables')
# RGCPNMPYE: RGCPYE with Noah-MP (its year length 366 then 365, the phenology's months 12 and 1 in the north)
cppmpas_fp32_rg_case(RGCPNMPYE mpas842-sgl-rgcpnmpye-001 qv,qc,qr,qi,qs,qg,ni,nr 187 26 3063 ${_ye} 3 612 14400
  ARGS --thompson '@REF@/tables')
# RGSSTYE: RGSST's package with config_dt = 595 s for 2_00:15:40 (292 steps; history every 73 steps, diagnostics at the
# first step after every 3 h, the surface stream every 6 h): the deep-soil end of the year at 2024-12-31_23:55:50
# with two days accumulated, in the forecast and in the restart run from 2024-12-31_00:17:45 (11 files; its checkpoint
# at the end holds the end of the year's tyear_mean / tyear_accum / ndays_accum)
cppmpas_fp32_rg_case(RGSSTYE mpas842-sgl-rgsstye-001 ${_s} 165 23 2644 restart.2024-12-31_00.17.45.nc 11 1336 14400
  ARGS --sfc-dir '@REF@/sfc' STEPARGS --sfc-streams '@REF@/steps/streams.atmosphere')
# The single changes of convection_permitting on RGCP24's package (cppmpas-data ci/rgcpsc, two cases per release):
# steps 0-10, the 24 h forecast (19 files) and the restart run from the 12:10 checkpoint (7 files); RGCPTHA with the
# aerosol scalars nc, nifa, nwfa (220 step variables)
set(_c12 restart.2026-10-12_12.10.00.nc)
set(_cp qv,qc,qr,qi,qs,qg,ni,nr)
cppmpas_fp32_rg_case(RGCPKF mpas842-sgl-rgcpkftdk-002 ${_cp} 187 19 2220 ${_c12} 7 960 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPTDK mpas842-sgl-rgcpkftdk-002 ${_cp} 187 19 2217 ${_c12} 7 957 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPNTK mpas842-sgl-rgcpntknmp-002 ${_cp} 187 19 2217 ${_c12} 7 957 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPNMP mpas842-sgl-rgcpntknmp-002 ${_cp} 187 19 2292 ${_c12} 7 1032 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPCFT mpas842-sgl-rgcpcfttha-002 ${_cp} 187 19 2227 ${_c12} 7 967 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPTHA mpas842-sgl-rgcpcfttha-002 qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa 220 19 2262 ${_c12} 7 984 7200
  ARGS --thompson '@REF@/tables')
# The option sets with convection_permitting: RGCPOV (the buckets and intervals), RGCPOFF (schemes and albedo options
# off; mpas842-sgl-rgcpovoff-002: the restart run from 12:00), RGCPSST (the SST / skin / deep-soil updates, 48 h with
# the surface stream, the restart run from 24:00), RGCPRE (config_microp_re: Thompson's effective radii in RRTMG, the
# 24 h forecast) and RGCPRRE (its restart run from the 12:10 checkpoint, mpas842-sgl-rgcpre-002)
cppmpas_fp32_rg_case(RGCPOV mpas842-sgl-rgcpovoff-002 ${_cp} 187 16 2160 ${_r} 9 1177 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPOFF mpas842-sgl-rgcpovoff-002 ${_cp} 187 16 2094 ${_r} 9 1140 7200 ARGS --thompson '@REF@/tables')
# RGOV's cadences one part at a time (RGCD*, RGCPCD*: tests/CMakeLists.txt; mpas842-sgl-rgcd{a,b,c,d}-001,
# rgcpcd{a,b,c,d}-001), the same files and variables as the FP64 references
foreach(_p IN LISTS RGCD_PARTS)
  list(GET RGCD_VARS_${_p} 0 _fv)
  list(GET RGCD_VARS_${_p} 1 _rv)
  cppmpas_fp32_rg_case(RGCD${_p} mpas842-sgl-rgcd${RGCD_REL_${_p}}-001 ${_s} 165 16 ${_fv} ${_r} 9 ${_rv} 7200)
  list(GET RGCPCD_VARS_${_p} 0 _fv)
  list(GET RGCPCD_VARS_${_p} 1 _rv)
  cppmpas_fp32_rg_case(RGCPCD${_p} mpas842-sgl-rgcpcd${RGCD_REL_${_p}}-001 ${_cp} 187 16 ${_fv} ${_r} 9 ${_rv} 7200
    ARGS --thompson '@REF@/tables')
endforeach()
cppmpas_fp32_rg_case(RGCPSST mpas842-sgl-rgcpsst-002 ${_cp} 187 28 3436 restart.2026-10-13_00.00.00.nc 17 2017 14400
  ARGS --sfc-dir '@REF@/sfc' --thompson '@REF@/tables' STEPARGS --sfc-streams '@REF@/steps/streams.atmosphere')
# RGSST's surface updates one or two at a time (RGSU*, RGCPSU*: tests/CMakeLists.txt; mpas842-sgl-rgsu*-001,
# rgcpsu*-001), the same files and variables as the FP64 references
foreach(_p IN LISTS RGSU_PARTS)
  string(TOLOWER ${_p} _l)
  set(_a "")
  set(_sa "")
  if(_p MATCHES "S")
    set(_a --sfc-dir '@REF@/sfc')
    set(_sa STEPARGS --sfc-streams '@REF@/steps/streams.atmosphere')
  endif()
  cppmpas_fp32_rg_case(RGSU${_p} mpas842-sgl-rgsu${_l}-001 ${_s} 165 28 3336 restart.2026-10-13_00.00.00.nc 17 1960 14400
    ARGS ${_a} ${_sa})
  cppmpas_fp32_rg_case(RGCPSU${_p} mpas842-sgl-rgcpsu${_l}-001 ${_cp} 187 28 3436 restart.2026-10-13_00.00.00.nc 17 2017
    14400 ARGS ${_a} --thompson '@REF@/tables' ${_sa})
endforeach()
cppmpas_fp32_rg_case(RGCPRE mpas842-sgl-rgcpre-002 ${_cp} 187 19 2227 "" 0 0 7200 ARGS --thompson '@REF@/tables')
set(_ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgcpre-002/RGCPRRE)
fp32_add_test(NAME fp32_dycore_run_RGCPRRE_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGCPRRE_restart' && mkdir -p '${W}/fp32_dycore_RGCPRRE_restart' && '${EXE32}' run '${_ref}/forecast/${_c12}' '${W}/fp32_dycore_RGCPRRE_restart' --namelist '${_ref}/restart/namelist.atmosphere' --streams '${_ref}/restart/streams.atmosphere' --every 0 --scalars ${_cp} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${_ref}/tables'")
fp32_set_props(fp32_dycore_run_RGCPRRE_restart PROPERTIES FIXTURES_SETUP fp32_dycore_RGCPRRE_restart LABELS long
  TIMEOUT 7200)
fp32_add_test(NAME fp32_dycore_RGCPRRE_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${_ref}/restart ${W}/fp32_dycore_RGCPRRE_restart ${W}/fp32_dycore_RGCPRRE_restart.json 7 967)
fp32_set_props(fp32_dycore_RGCPRRE_restart_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGCPRRE_restart LABELS long)
# RGCPCAM: the CAM radiation with convection_permitting (RGCP24's package, the restarts at 12:00 and 24:00, the
# restart run from 12:00)
cppmpas_fp32_rg_case(RGCPCAM mpas842-sgl-rgcpcam-002 qv,qc,qr,qi,qs,qg,ni,nr 187 20 2564 ${_r} 9 1177 7200
  ARGS --thompson '@REF@/tables')
# The MYNN option sets with convection_permitting (cppmpas-data ci/rgmy, two cases per release): RGCP24's package
# with one whole config_mynn_* set, steps 0-10 (187 variables) and the 6 h forecast (RGMYL: 2 h), RGMYT also the
# restart run from 03:10; the Thompson tables of each reference run
cppmpas_fp32_rg_case(RGMYL mpas842-sgl-rgmylp-002 ${_cp} 187 5 827 "" 0 0 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGMYP mpas842-sgl-rgmylp-002 ${_cp} 187 7 1045 "" 0 0 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGMYM mpas842-sgl-rgmymb-002 ${_cp} 187 7 1045 "" 0 0 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGMYB mpas842-sgl-rgmymb-002 ${_cp} 187 7 1045 "" 0 0 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGMYC mpas842-sgl-rgmycd-002 ${_cp} 187 7 1045 "" 0 0 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGMYT mpas842-sgl-rgmyt2-002 ${_cp} 187 7 1045 restart.2026-10-12_03.10.00.nc 3 573 7200
  ARGS --thompson '@REF@/tables')
# RGMY2: MYNN closure 2.0 on RGCP24's package (mpas842-sgl-rgmyt2-002: steps 0-10, the 6 h forecast, as RGMYP)
cppmpas_fp32_rg_case(RGMY2 mpas842-sgl-rgmyt2-002 ${_cp} 187 7 1045 "" 0 0 7200 ARGS --thompson '@REF@/tables')
# The PBL / surface-layer pairs no suite runs (cppmpas-data ci/rgpbl): YSU with the revised (RGCPYSU) or the original
# (RGCPYSO) MM5 surface layer on RGCP24's package (mpas842-sgl-rgcpys-002), MYNN with its surface layer on RG24's
# package (RGMYNN, mpas842-sgl-rgmynn-002: WSM6's scalars and MYNN's ni, no Thompson tables): steps 0-10, the 24 h
# forecast (19 files) and the restart run from the 12:10 checkpoint (7 files)
cppmpas_fp32_rg_case(RGCPYSU mpas842-sgl-rgcpys-002 ${_cp} 187 19 2202 ${_c12} 7 942 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGCPYSO mpas842-sgl-rgcpys-002 ${_cp} 187 19 2202 ${_c12} 7 942 7200 ARGS --thompson '@REF@/tables')
cppmpas_fp32_rg_case(RGMYNN mpas842-sgl-rgmynn-002 qv,qc,qr,qi,qs,qg,ni 176 19 2203 ${_c12} 7 949 7200)
# ---------------------------------------------------------------------------------------------------------------
# FP32 on CUDA (cppmpas_fp32_gpu, CMake options CPPMPAS_ENABLE_CUDA + CPPMPAS_FP32_GPU): the CUDA build's kernels in
# float, with glibc 2.41's float functions and libmvec's 4-lane float lanes on the device (core/libm.hpp). The same
# runs as the CPU FP32 tests above against the same single-precision references at tolerance 0, and the steps and
# the initdump against the CPU FP32 build's own output. Names gpu_<kind>_fp32_*, labels gpu (tests/gpu_test.py:
# skipped without a CUDA build or device, failed with CPPMPAS_GPU_REQUIRED).
add_test(NAME gpu_device_fp32 COMMAND ${GPU32} device)
cppmpas_gpu_props(gpu_device_fp32)
# the float libm / libmvec wrappers and the lane rule on the device against the host (the CPU FP32 path)
if(TARGET cppmpas_fp32_cuda)
  add_executable(test_gpu_libm_fp32 test_gpu_libm_fp32.cu)
  target_link_libraries(test_gpu_libm_fp32 PRIVATE cppmpas_fp32_cuda)
  set_target_properties(test_gpu_libm_fp32 PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_libm_fp32 COMMAND ${GPU32} -- $<TARGET_FILE:test_gpu_libm_fp32> 4194304)
  # the FP32 device code's float comparisons (core/minmax.hpp CPPMPAS_LT32 ...: the integer domain on the device)
  # and the selections they decide, against the host's operators, bit for bit (+-0, NaNs, subnormals, infinities)
  add_executable(test_gpu_cmp32_fp32 test_gpu_cmp32_fp32.cu)
  target_link_libraries(test_gpu_cmp32_fp32 PRIVATE cppmpas_fp32_cuda)
  set_target_properties(test_gpu_cmp32_fp32 PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_cmp32_fp32 COMMAND ${GPU32} -- $<TARGET_FILE:test_gpu_cmp32_fp32>)
  # the FP32 device code has no floating-point min / max instruction (core/minmax.hpp's setp + selp, as FP64) and
  # no CUDA math function: no approximate transcendental PTX instruction (ex2 / lg2 / sin / cos / tanh / rsqrt .approx,
  # div.full, which CUDA's expf, powf, tanhf, the intrinsics ... are built from; tests/check_no_approx.py, on the
  # library's PTX); cuobjdump only, no device needed
  # (and cppmpas_fp32_mpi_gpu's, whose CLI is compiled again with CPPMPAS_WITH_MPI)
  set(_fp32_minmax_bins $<TARGET_FILE:cppmpas_fp32_cuda> $<TARGET_FILE:cppmpas_fp32_gpu>)
  if(TARGET cppmpas_fp32_mpi_gpu)
    list(APPEND _fp32_minmax_bins $<TARGET_FILE:cppmpas_fp32_mpi_gpu>)
  endif()
  add_test(NAME gpu_no_fp_minmax_fp32 COMMAND ${PY} ${T}/check_no_fp_minmax.py ${CPPMPAS_CUOBJDUMP} ${_fp32_minmax_bins})
  add_test(NAME gpu_no_approx_fp32 COMMAND ${PY} ${T}/check_no_approx.py ${CPPMPAS_CUOBJDUMP}
    $<TARGET_FILE:cppmpas_fp32_cuda>)
  # the host code of cppmpas_fp32_gpu imports no float function of the C library and no libmvec function (as
  # unit_fp32_host_libm for cppmpas_fp32): core/glibc_mathf_host.cpp defines them
  add_test(NAME gpu_host_libm_fp32 COMMAND ${PY} ${T}/check_host_libm.py $<TARGET_FILE:cppmpas_fp32_gpu>)
  set_tests_properties(gpu_no_fp_minmax_fp32 gpu_no_approx_fp32 gpu_host_libm_fp32 PROPERTIES LABELS gpu)
else()
  add_test(NAME gpu_libm_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_cmp32_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_no_fp_minmax_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_no_approx_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_host_libm_fp32 COMMAND ${GPU32} device)
  cppmpas_gpu_props(gpu_no_fp_minmax_fp32 gpu_no_approx_fp32 gpu_host_libm_fp32)
endif()
cppmpas_gpu_props(gpu_libm_fp32 gpu_cmp32_fp32)

# the --scalars option of a run as the CPU FP32 test gives it ("-": none)
function(gpu_fp32_scalars out scal)
  if(scal STREQUAL "-")
    set(${out} "" PARENT_SCOPE)
  else()
    set(${out} "--scalars ${scal}" PARENT_SCOPE)
  endif()
endfunction()
# one case: gpu_fp32_case(<case> <init> <ref dir> <run scalars | -> <initdump scalars> <n step vars>): ten steps
# against MPAS and the CPU FP32 run, and the init block (initdump) against MPAS and the CPU FP32 run
function(gpu_fp32_case c init ref rscal scal nvars)
  gpu_fp32_scalars(_rs ${rscal})
  add_test(NAME gpu_dycore_fp32_run_${c} COMMAND ${GPU32} --clean ${W}/gpu_dycore_fp32_${c} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_fp32_${c}' && mkdir -p '${W}/gpu_dycore_fp32_${c}' && '${GEXE32}' run '${init}' '${W}/gpu_dycore_fp32_${c}' --namelist '${ref}/steps/namelist.atmosphere' ${_rs} --steps 10")
  cppmpas_gpu_props(gpu_dycore_fp32_run_${c} FIXTURES_SETUP gpu_dycore_fp32_${c})
  set_tests_properties(gpu_dycore_fp32_run_${c} PROPERTIES TIMEOUT 900)
  add_test(NAME gpu_dycore_fp32_${c}_mpas_compare COMMAND ${GPU32} -- ${PY} ${T}/dycore_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${ref}/steps ${W}/gpu_dycore_fp32_${c} ${W}/gpu_dycore_fp32_${c}_compare.json ${nvars})
  cppmpas_gpu_props(gpu_dycore_fp32_${c}_mpas_compare FIXTURES_REQUIRED gpu_dycore_fp32_${c})
  add_test(NAME gpu_dycore_fp32_${c}_vs_cpu COMMAND ${GPU32} -- ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${W}/fp32_dycore_${c} ${W}/gpu_dycore_fp32_${c} ${W}/gpu_dycore_fp32_${c}_vs_cpu.json ${nvars})
  cppmpas_gpu_props(gpu_dycore_fp32_${c}_vs_cpu FIXTURES_REQUIRED "gpu_dycore_fp32_${c};fp32_dycore_${c}")
  add_test(NAME gpu_initdump_fp32_run_${c} COMMAND ${GPU32} --clean ${W}/gpu_initdump_fp32_${c}.nc -- ${CMAKE_COMMAND} -E env sh -c
    "mkdir -p '${W}' && rm -f '${W}/gpu_initdump_fp32_${c}.nc' && '${GEXE32}' init '${init}' '${W}/gpu_initdump_fp32_${c}.nc' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${scal} --fields ${INITDUMP_LIST}")
  cppmpas_gpu_props(gpu_initdump_fp32_run_${c} FIXTURES_SETUP gpu_initdump_fp32_${c})
  add_test(NAME gpu_initdump_fp32_${c}_all COMMAND ${GPU32} -- ${PY} ${T}/compare_arrays.py ${ref}/steps/initdump.nc
    ${W}/gpu_initdump_fp32_${c}.nc ${INITDUMP_LIST})
  cppmpas_gpu_props(gpu_initdump_fp32_${c}_all FIXTURES_REQUIRED gpu_initdump_fp32_${c})
  add_test(NAME gpu_initdump_fp32_${c}_vs_cpu COMMAND ${GPU32} -- ${PY} ${T}/compare_arrays.py
    ${W}/fp32_initdump_${c}.nc ${W}/gpu_initdump_fp32_${c}.nc ${INITDUMP_LIST})
  cppmpas_gpu_props(gpu_initdump_fp32_${c}_vs_cpu FIXTURES_REQUIRED "gpu_initdump_fp32_${c};fp32_initdump_${c}")
endfunction()
gpu_fp32_case(MW ${INIT32_MW} ${REF32_MW} - qv 110)
gpu_fp32_case(JW ${INIT32_JW} ${REF32_JW} - qv 110)
gpu_fp32_case(SC ${INIT32_SC} ${REF32_SC} qv,qc,qr qv,qc,qr 132)

# a long GPU run (labels gpu, long): gpu_fp32_long(<fixture> <start file> <namelist> <scalars | -> <steps>
# <write-at> <fields> <timeout>)
function(gpu_fp32_long fx start nml scal steps at fields tmo)
  gpu_fp32_scalars(_rs ${scal})
  add_test(NAME gpu_dycore_fp32_run_${fx} COMMAND ${GPU32} --clean ${W}/gpu_dycore_fp32_${fx} -- ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/gpu_dycore_fp32_${fx}' && mkdir -p '${W}/gpu_dycore_fp32_${fx}' && '${GEXE32}' run '${start}' '${W}/gpu_dycore_fp32_${fx}' --namelist '${nml}' ${_rs} --steps ${steps} --every 0 --write-at ${at} --write-fields ${fields}")
  cppmpas_gpu_props(gpu_dycore_fp32_run_${fx} FIXTURES_SETUP gpu_dycore_fp32_${fx} LABELS long)
  set_tests_properties(gpu_dycore_fp32_run_${fx} PROPERTIES TIMEOUT ${tmo})
endfunction()
# gpu_fp32_cmp(<name> <fixture> <reference file> <state file> <fields> [--record N])
function(gpu_fp32_cmp name fx ref out fields)
  add_test(NAME ${name} COMMAND ${GPU32} -- ${PY} ${T}/compare_arrays.py ${ref} ${W}/gpu_dycore_fp32_${fx}/${out}
    ${fields} ${ARGN})
  cppmpas_gpu_props(${name} FIXTURES_REQUIRED gpu_dycore_fp32_${fx} LABELS long)
endfunction()
# MW: the forecast (00:30, 01:00 and the 00:30:06 restart file); the restart run from 00:30:06 (step 0, and 01:00)
gpu_fp32_long(long_MW ${INIT32_MW} ${REF32_MW}/steps/namelist.atmosphere - 600 300,301,600 ${DYCORE_LONG_LIST} 3600)
gpu_fp32_cmp(gpu_dycore_fp32_MW_restart_all long_MW ${RST32_MW} state.0000-01-01_00.30.06.nc ${DYCORE_RESTART_LIST})
gpu_fp32_cmp(gpu_dycore_fp32_MW_output30_all long_MW ${REF32_MW}/forecast/output.nc state.0000-01-01_00.30.00.nc
  ${DYCORE_OUTPUT_LIST} --record 1)
gpu_fp32_cmp(gpu_dycore_fp32_MW_output60_all long_MW ${REF32_MW}/forecast/output.nc state.0000-01-01_01.00.00.nc
  ${DYCORE_OUTPUT_LIST} --record 2)
add_test(NAME gpu_dycore_fp32_restart0_run_MW COMMAND ${GPU32} --clean ${W}/gpu_dycore_fp32_restart0_MW -- ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/gpu_dycore_fp32_restart0_MW' && mkdir -p '${W}/gpu_dycore_fp32_restart0_MW' && '${GEXE32}' run '${RST32_MW}' '${W}/gpu_dycore_fp32_restart0_MW' --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields ${DYCORE_RESTART0_LIST}")
cppmpas_gpu_props(gpu_dycore_fp32_restart0_run_MW FIXTURES_SETUP gpu_dycore_fp32_restart0_MW)
add_test(NAME gpu_dycore_fp32_restart0_MW_all COMMAND ${GPU32} -- ${PY} ${T}/compare_arrays.py ${RST32_MW}
  ${W}/gpu_dycore_fp32_restart0_MW/state.0000-01-01_00.30.06.nc ${DYCORE_RESTART0_LIST})
cppmpas_gpu_props(gpu_dycore_fp32_restart0_MW_all FIXTURES_REQUIRED gpu_dycore_fp32_restart0_MW)
gpu_fp32_long(restart_long_MW ${RST32_MW} ${NML_RST_MW} - 299 299 ${DYCORE_OUTPUT_LIST} 3600)
gpu_fp32_cmp(gpu_dycore_fp32_restart_MW_output60_all restart_long_MW ${REF32_MW}/forecast/output.nc
  state.0000-01-01_01.00.00.nc ${DYCORE_OUTPUT_LIST} --record 2)
# JW: the 24 h forecast (output.nc record 1 and the 00:07:30 restart file of day 2)
gpu_fp32_long(long_JW ${INIT32_JW} ${REF32_JW}/steps/namelist.atmosphere - 193 192,193 ${DYCORE_LONG_LIST} 3600)
gpu_fp32_cmp(gpu_dycore_fp32_JW_restart_all long_JW ${REF32_JW}/forecast/restart.0000-01-02_00.07.30.nc
  state.0000-01-02_00.07.30.nc ${DYCORE_RESTART_LIST})
gpu_fp32_cmp(gpu_dycore_fp32_JW_output24h_all long_JW ${REF32_JW}/forecast/output.nc state.0000-01-02_00.00.00.nc
  ${DYCORE_OUTPUT_LIST} --record 1)
# SC (Kessler): the forecast (00:30 and the 00:30:03 restart file) and the restart run from 00:30:03 (01:00)
gpu_fp32_long(long_SC ${INIT32_SC} ${REF32_SC}/steps/namelist.atmosphere qv,qc,qr 601 600,601 ${DYCORE_SC_LONG_LIST} 3600)
gpu_fp32_cmp(gpu_dycore_fp32_SC_restart_all long_SC ${REF32_SC}/forecast/restart.0000-01-01_00.30.03.nc
  state.0000-01-01_00.30.03.nc ${DYCORE_SC_RESTART_LIST})
gpu_fp32_cmp(gpu_dycore_fp32_SC_output30_all long_SC ${REF32_SC}/forecast/output.nc state.0000-01-01_00.30.00.nc
  ${DYCORE_SC_OUTPUT_LIST} --record 1)
gpu_fp32_long(restart_long_SC ${REF32_SC}/forecast/restart.0000-01-01_00.30.03.nc ${NML_RST_SC} qv,qc,qr 599 599
  ${DYCORE_SC_RST_OUTPUT_LIST} 3600)
gpu_fp32_cmp(gpu_dycore_fp32_restart_SC_all restart_long_SC ${REF32_SC}/forecast/output.nc state.0000-01-01_01.00.00.nc
  ${DYCORE_SC_RST_OUTPUT_LIST} --record 2)
