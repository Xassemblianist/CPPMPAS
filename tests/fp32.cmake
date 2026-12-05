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

# the FP32 build refuses what no single-precision reference verifies (atm_dycore.cpp check_dycore_supported):
# convection_permitting with a scheme other than 'suite' (RGCP's steps namelist with config_microp_scheme =
# 'mp_thompson_aerosols', which the FP64 build runs (RGCPTHA): refused before the run)
set(editcp32 "s/config_physics_suite = 'convection_permitting'/&\\n    config_microp_scheme = 'mp_thompson_aerosols'/")
add_test(NAME err_fp32_physics_suite COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && sed \"${editcp32}\" '${REF32_RGCP}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_suite.nml' && grep -q mp_thompson_aerosols '${W}/err_fp32_physics_suite.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a scheme other than 'suite' with config_physics_suite = 'convection_permitting' has no verified port in the FP32 build\" '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/err_fp32_physics_suite' --namelist '${W}/err_fp32_physics_suite.nml' --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF32_RGCP}/tables'")

# mesoscale_reference in the FP32 build: only with every scheme 'suite' and the options at their defaults (RG's
# steps namelist with config_convection_scheme = 'cu_kain_fritsch': refused before the run)
set(edit32 "s/config_physics_suite = 'mesoscale_reference'/&\\n    config_convection_scheme = 'cu_kain_fritsch'/")
add_test(NAME err_fp32_physics_scheme COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && sed \"${edit32}\" '${REF32_RG}/steps/namelist.atmosphere' > '${W}/err_fp32_physics_scheme.nml' && grep -q cu_kain_fritsch '${W}/err_fp32_physics_scheme.nml' && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a scheme other than 'suite' with config_physics_suite = 'mesoscale_reference' has no verified port in the FP32 build\" '${EXE32}' run '${INIT32_RG}' '${W}/err_fp32_physics_scheme' --namelist '${W}/err_fp32_physics_scheme.nml' --scalars qv,qc,qr,qi,qs,qg --steps 1 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
# RG24 (mpas842-sgl-rg24-001, label long): RG's 24 h forecast as the reference made it (history and diagnostics every
# 3 h, the restart file at 12:10): every file of its forecast directory, every variable and attribute
set(REF32_RG24 ${CPPMPAS_REFS_DIR}/mpas842-sgl-rg24-001/RG24)
add_test(NAME fp32_dycore_run_long_RG24 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_long_RG24' && mkdir -p '${W}/fp32_dycore_long_RG24' && '${EXE32}' run '${REF32_RG24}/init/x1.10242.init.nc' '${W}/fp32_dycore_long_RG24' --namelist '${REF32_RG24}/forecast/namelist.atmosphere' --streams '${REF32_RG24}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set_tests_properties(fp32_dycore_run_long_RG24 PROPERTIES FIXTURES_SETUP fp32_dycore_long_RG24 LABELS long TIMEOUT 7200)
add_test(NAME fp32_dycore_RG24_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RG24}/forecast ${W}/fp32_dycore_long_RG24 ${W}/fp32_dycore_long_RG24.json 19 2168)
set_tests_properties(fp32_dycore_RG24_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_long_RG24 LABELS long)

# RGCP (mpas842-sgl-rgcp-002: RG with config_physics_suite = 'convection_permitting': Thompson with n_microp = 7
# sub-steps, Grell-Freitas, the MYNN PBL and surface layer, Noah, RRTMG LW / SW, cloud fraction, GWDO; scalars qv .. qg,
# ni, nr; the Thompson tables of the reference run's tables phase, MPAS single's build_tables): steps 0-10 (every
# variable of the 11 step files), the init block against initdump.nc, and the 2 h forecast as the reference made it
# (diag 00:00, history 00:00 / 01:00 / 02:00, the restart file at 01:10, every variable and attribute)
set(RGCP32_ARGS --scalars qv,qc,qr,qi,qs,qg,ni,nr --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF32_RGCP}/tables')
string(REPLACE ";" " " RGCP32_ARGS "${RGCP32_ARGS}")
add_test(NAME fp32_dycore_run_RGCP COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGCP' && mkdir -p '${W}/fp32_dycore_RGCP' && '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/fp32_dycore_RGCP' --namelist '${REF32_RGCP}/steps/namelist.atmosphere' ${RGCP32_ARGS} --steps 10")
set_tests_properties(fp32_dycore_run_RGCP PROPERTIES FIXTURES_SETUP fp32_dycore_RGCP TIMEOUT 1800)
add_test(NAME fp32_dycore_RGCP_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGCP}/steps ${W}/fp32_dycore_RGCP ${W}/fp32_dycore_RGCP_compare.json 187)
set_tests_properties(fp32_dycore_RGCP_mpas_compare PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGCP)
add_test(NAME fp32_initdump_run_RGCP COMMAND ${CMAKE_COMMAND} -E env sh -c
  "mkdir -p '${W}' && rm -f '${W}/fp32_initdump_RGCP.nc' && '${EXE32}' init '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/fp32_initdump_RGCP.nc' --namelist '${REF32_RGCP}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr --fields ${INITDUMP_LIST} --unverified")
set_tests_properties(fp32_initdump_run_RGCP PROPERTIES FIXTURES_SETUP fp32_initdump_RGCP)
add_test(NAME fp32_initdump_RGCP_all COMMAND ${PY} ${T}/compare_arrays.py ${REF32_RGCP}/steps/initdump.nc
  ${W}/fp32_initdump_RGCP.nc ${INITDUMP_LIST})
set_tests_properties(fp32_initdump_RGCP_all PROPERTIES FIXTURES_REQUIRED fp32_initdump_RGCP)
add_test(NAME fp32_dycore_run_RGCP_streams COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${W}/fp32_dycore_RGCP_streams' && mkdir -p '${W}/fp32_dycore_RGCP_streams' && '${EXE32}' run '${REF32_RGCP}/init/x1.10242.init.nc' '${W}/fp32_dycore_RGCP_streams' --namelist '${REF32_RGCP}/forecast/namelist.atmosphere' --streams '${REF32_RGCP}/forecast/streams.atmosphere' ${RGCP32_ARGS} --every 0")
set_tests_properties(fp32_dycore_run_RGCP_streams PROPERTIES FIXTURES_SETUP fp32_dycore_RGCP_streams TIMEOUT 1800)
add_test(NAME fp32_dycore_RGCP_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${REF32_RGCP}/forecast ${W}/fp32_dycore_RGCP_streams ${W}/fp32_dycore_RGCP_streams.json 5 749)
set_tests_properties(fp32_dycore_RGCP_streams_all PROPERTIES FIXTURES_REQUIRED fp32_dycore_RGCP_streams)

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
add_executable(test_mynn_column_fp32 mynn_column/test_mynn_column.cpp)
target_link_libraries(test_mynn_column_fp32 PRIVATE cppmpas_fp32)
add_test(NAME fp32_mynn_column COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_FP32=1
  ${T}/mynn_column/run_check.sh ${CPPMPAS_MPAS_SRC} ${CPPMPAS_MMM_PHYSICS} ${W}/fp32_mynn_column
  $<TARGET_FILE:test_mynn_column_fp32>)
set_tests_properties(fp32_mynn_column PROPERTIES FIXTURES_REQUIRED work_dir)

