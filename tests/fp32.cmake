# SPDX-License-Identifier: GPL-3.0-or-later
# The FP32 build (CMake option CPPMPAS_FP32: the executable cppmpas_fp32, real = float) against MPAS-Atmosphere
# 8.4.2's single-precision references (mpas842-sgl-*, PRECISION=single, docs/FP32_PLAN.md) at tolerance 0: the
# same runs as the FP64 dycore tests (ten steps with every step written, the forecast's history and restart files,
# the restart run), with one comparison per file of all its fields. Names start with fp32_.
if(NOT TARGET cppmpas_fp32_cli)
  return()
endif()
set(EXE32 $<TARGET_FILE:cppmpas_fp32_cli>)

# cppmpas_fp32 imports none of the C library's float functions and no libmvec function: every one is glibc 2.41's
# port (core/glibc_mathf_host.cpp, core/libmvec_f4.hpp), whatever the host's libm is
add_test(NAME unit_fp32_host_libm COMMAND ${CMAKE_COMMAND} -E env sh -c
  "! nm -D --undefined-only '${EXE32}' | grep -E ' (_ZGV[a-zA-Z0-9_]*|(exp|log|pow|sin|cos|sincos|tan|atan|atan2|asin|acos|sinh|tanh|log10|erf|tgamma)f)(@|$)'")
# decimal literals whose double is a float rounding midpoint: real(c) of one would round twice (CPPWRF 492d33c9
# tools/fp32_double_rounding.py, src mode over src/ and tools/)
add_test(NAME unit_fp32_double_rounding COMMAND ${PY} ${CMAKE_SOURCE_DIR}/tools/fp32_double_rounding.py
  ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/tools)

set(REF32_MW ${CPPMPAS_REFS_DIR}/mpas842-sgl-mw-001/MW)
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

# the FP32 build refuses what no single-precision reference verifies (atm_dycore.cpp check_dycore_supported): the
# convection_permitting suite (MW's steps namelist with config_physics_suite = 'convection_permitting': refused
# before anything is read)
add_test(NAME err_fp32_physics_suite COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}/err_fp32_physics_suite' && sed \"s/config_physics_suite = 'none'/config_physics_suite = 'convection_permitting'/\" '${REF32_MW}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_suite/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"config_physics_suite = 'convection_permitting' has no verified port in the FP32 build\" '${EXE32}' run '${INIT32_MW}' '${W}/err_fp32_physics_suite/out' --namelist '${W}/err_fp32_physics_suite/namelist.atmosphere' --steps 1")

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
add_test(NAME fp32_dycore_run_RG COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RG' && mkdir -p '${W}/fp32_dycore_RG' && '${EXE32}' run '${INIT32_RG}' '${W}/fp32_dycore_RG' --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 10 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(fp32_dycore_run_RG PROPERTIES FIXTURES_SETUP fp32_dycore_RG TIMEOUT 1800)
add_test(NAME fp32_dycore_RG_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${REF32_RG}/steps
  ${W}/fp32_dycore_RG ${W}/fp32_dycore_RG_compare.json 165)
set_tests_properties(fp32_dycore_RG_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_RG)
add_test(NAME fp32_initdump_run_RG COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_RG.nc' && '${EXE32}' init '${INIT32_RG}' '${W}/fp32_initdump_RG.nc' --namelist '${REF32_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --fields ${INITDUMP_LIST} --unverified")
set_tests_properties(fp32_initdump_run_RG PROPERTIES FIXTURES_SETUP fp32_initdump_RG)
add_test(NAME fp32_initdump_RG_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_RG}/steps/initdump.nc
  ${W}/fp32_initdump_RG.nc ${INITDUMP_LIST})
set_tests_properties(fp32_initdump_RG_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_RG)
add_test(NAME fp32_dycore_run_RG_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RG_streams' && mkdir -p '${W}/fp32_dycore_RG_streams' && '${EXE32}' run '${INIT32_RG}' '${W}/fp32_dycore_RG_streams' --namelist '${REF32_RG}/forecast/namelist.atmosphere' --streams '${REF32_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(fp32_dycore_run_RG_streams PROPERTIES FIXTURES_SETUP fp32_dycore_RG_streams TIMEOUT 1800)
add_test(NAME fp32_dycore_RG_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RG}/forecast ${W}/fp32_dycore_RG_streams ${W}/fp32_dycore_RG_streams.json 5 702)
set_tests_properties(fp32_dycore_RG_streams_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RG_streams)
# RGR (mpas842-sgl-rgr-001): RG's forecast restarted from its 01:10 checkpoint to 02:50 (history and diagnostics every
# 50 min from the restart, a checkpoint at 02:10): every file of the reference's restart/ directory
set(REF32_RGR ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgr-001/RGR)
add_test(NAME fp32_dycore_run_RGR_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGR' && mkdir -p '${W}/fp32_dycore_RGR' && '${EXE32}' run '${REF32_RGR}/forecast/restart.2026-10-12_01.10.00.nc' '${W}/fp32_dycore_RGR' --namelist '${REF32_RGR}/restart/namelist.atmosphere' --streams '${REF32_RGR}/restart/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(fp32_dycore_run_RGR_restart PROPERTIES FIXTURES_SETUP fp32_dycore_RGR TIMEOUT 1800)
add_test(NAME fp32_dycore_RGR_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGR}/restart ${W}/fp32_dycore_RGR ${W}/fp32_dycore_RGR.json 5 712)
set_tests_properties(fp32_dycore_RGR_restart_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGR)
# mesoscale_reference in the FP32 build: only with every scheme 'suite' or one of the single changes the single
# references verify (atm_dycore.cpp fp32_single_change; RG's steps namelist with the CAM radiation, which the FP64
# build runs (RGCAM): refused before the run)
set(edit32 "s/config_physics_suite = 'mesoscale_reference'/&\\n    config_radt_lw_scheme = 'cam_lw'\\n    config_radt_sw_scheme = 'cam_sw'/")
add_test(NAME err_fp32_physics_scheme COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && sed \"${edit32}\" '${REF32_RG}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_scheme.nml' && grep -q cam_lw '${W}/err_fp32_physics_scheme.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference' has no verified port in the FP32 build\" '${EXE32}' run '${INIT32_RG}' '${W}/err_fp32_physics_scheme' --namelist '${W}/err_fp32_physics_scheme.nml' --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
# RG24 (mpas842-sgl-rg24-001, label long): RG's 24 h forecast as the reference made it (history and diagnostics every
# 3 h, the restart file at 12:10): every file of its forecast directory, every variable and attribute
set(REF32_RG24 ${CPPMPAS_REFS_DIR}/mpas842-sgl-rg24-001/RG24)
add_test(NAME fp32_dycore_run_long_RG24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_RG24' && mkdir -p '${W}/fp32_dycore_long_RG24' && '${EXE32}' run '${REF32_RG24}/init/x1.10242.init.nc' '${W}/fp32_dycore_long_RG24' --namelist '${REF32_RG24}/forecast/namelist.atmosphere' --streams '${REF32_RG24}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(fp32_dycore_run_long_RG24 PROPERTIES FIXTURES_SETUP fp32_dycore_long_RG24 LABELS long TIMEOUT 7200)
add_test(NAME fp32_dycore_RG24_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RG24}/forecast ${W}/fp32_dycore_long_RG24 ${W}/fp32_dycore_long_RG24.json 19 2168)
set_tests_properties(fp32_dycore_RG24_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_RG24 LABELS long)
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
#                        <restart files> <restart vars> <timeout>)
function(cppmpas_fp32_rg_case case tag scalars nsteps nfc_files nfc_vars rst nrst_files nrst_vars tmo)
  set(ref ${CPPMPAS_REFS_DIR}/${tag}/${case})
  set(init "${ref}/init/x1.10242.init.nc")
  if(case MATCHES "^RG(DEF|DT|URB)$")
    set(init "${ref}/init/x1.40962.init.nc")
  endif()
  set(args "--scalars ${scalars} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
  add_test(NAME fp32_dycore_run_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/fp32_dycore_${case}' && mkdir -p '${W}/fp32_dycore_${case}' && '${EXE32}' run '${init}' '${W}/fp32_dycore_${case}' --namelist '${ref}/steps/namelist.atmosphere' --steps 10 ${args}")
  set_tests_properties(fp32_dycore_run_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_${case} TIMEOUT 3600)
  add_test(NAME fp32_dycore_${case}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${W}/fp32_dycore_${case} ${W}/fp32_dycore_${case}_compare.json ${nsteps})
  set_tests_properties(fp32_dycore_${case}_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_${case})
  add_test(NAME fp32_dycore_run_long_${case} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "rm -rf '${W}/fp32_dycore_long_${case}' && mkdir -p '${W}/fp32_dycore_long_${case}' && '${EXE32}' run '${init}' '${W}/fp32_dycore_long_${case}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' --every 0 ${args}")
  set_tests_properties(fp32_dycore_run_long_${case} PROPERTIES FIXTURES_SETUP fp32_dycore_long_${case} LABELS long
    TIMEOUT ${tmo})
  add_test(NAME fp32_dycore_${case}_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${W}/fp32_dycore_long_${case} ${W}/fp32_dycore_long_${case}.json ${nfc_files} ${nfc_vars})
  set_tests_properties(fp32_dycore_${case}_streams_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_${case} LABELS long)
  if(NOT rst STREQUAL "")
    add_test(NAME fp32_dycore_run_${case}_restart COMMAND ${CMAKE_COMMAND} -E env sh -c
      "rm -rf '${W}/fp32_dycore_${case}_restart' && mkdir -p '${W}/fp32_dycore_${case}_restart' && '${EXE32}' run '${ref}/forecast/${rst}' '${W}/fp32_dycore_${case}_restart' --namelist '${ref}/restart/namelist.atmosphere' --streams '${ref}/restart/streams.atmosphere' --every 0 ${args}")
    set_tests_properties(fp32_dycore_run_${case}_restart PROPERTIES FIXTURES_SETUP fp32_dycore_${case}_restart
      LABELS long TIMEOUT ${tmo})
    add_test(NAME fp32_dycore_${case}_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/restart ${W}/fp32_dycore_${case}_restart ${W}/fp32_dycore_${case}_restart.json ${nrst_files} ${nrst_vars})
    set_tests_properties(fp32_dycore_${case}_restart_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_${case}_restart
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
