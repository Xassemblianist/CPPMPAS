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
# physics suite (MW's steps namelist with config_physics_suite = 'mesoscale_reference': refused before anything is
# read)
add_test(NAME err_fp32_physics_suite COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}/err_fp32_physics_suite' && sed \"s/config_physics_suite = 'none'/config_physics_suite = 'mesoscale_reference'/\" '${REF32_MW}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_suite/namelist.atmosphere' && ${Python3_EXECUTABLE} -I '${T}/expect_error.py' \"config_physics_suite = 'mesoscale_reference' has no verified port in the FP32 build\" '${EXE32}' run '${INIT32_MW}' '${W}/err_fp32_physics_suite/out' --namelist '${W}/err_fp32_physics_suite/namelist.atmosphere' --steps 1")
