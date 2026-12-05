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

# ---------------------------------------------------------------------------------------------------------------
# FP32 on CUDA (cppmpas_fp32_gpu, CMake options CPPMPAS_ENABLE_CUDA + CPPMPAS_FP32_GPU): the CUDA build's kernels in
# float, with glibc 2.41's float functions and libmvec's 4-lane float lanes on the device (core/libm.hpp). The same
# runs as the CPU FP32 tests above against the same single-precision references at tolerance 0, and the steps and
# the initdump against the CPU FP32 build's own output. Names gpu_<kind>_fp32_*, labels gpu (tests/gpu_test.py:
# skipped without a CUDA build or device, failed with CPPMPAS_GPU_REQUIRED).
if(TARGET cppmpas_fp32_gpu)
  set(GEXE32 $<TARGET_FILE:cppmpas_fp32_gpu>)
else()
  set(GEXE32 NONE)
endif()
set(GPU32 ${PY} ${T}/gpu_test.py ${GEXE32})
add_test(NAME gpu_device_fp32 COMMAND ${GPU32} device)
cppmpas_gpu_props(gpu_device_fp32)
# the float libm / libmvec wrappers and the lane rule on the device against the host (the CPU FP32 path)
if(TARGET cppmpas_fp32_cuda)
  add_executable(test_gpu_libm_fp32 test_gpu_libm_fp32.cu)
  target_link_libraries(test_gpu_libm_fp32 PRIVATE cppmpas_fp32_cuda)
  set_target_properties(test_gpu_libm_fp32 PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  add_test(NAME gpu_libm_fp32 COMMAND ${GPU32} -- $<TARGET_FILE:test_gpu_libm_fp32> 4194304)
  # the FP32 device code has no floating-point min / max instruction (core/minmax.hpp's setp + selp, as FP64) and
  # no CUDA math function: no approximate transcendental PTX instruction (ex2 / lg2 / sin / cos / tanh / rsqrt .approx,
  # div.full, which CUDA's expf, powf, tanhf, the intrinsics ... are built from; tests/check_no_approx.py, on the
  # library's PTX); cuobjdump only, no device needed
  add_test(NAME gpu_no_fp_minmax_fp32 COMMAND ${PY} ${T}/check_no_fp_minmax.py ${CPPMPAS_CUOBJDUMP}
    $<TARGET_FILE:cppmpas_fp32_cuda> $<TARGET_FILE:cppmpas_fp32_gpu>)
  add_test(NAME gpu_no_approx_fp32 COMMAND ${PY} ${T}/check_no_approx.py ${CPPMPAS_CUOBJDUMP}
    $<TARGET_FILE:cppmpas_fp32_cuda>)
  # the host code of cppmpas_fp32_gpu imports no float function of the C library and no libmvec function (as
  # unit_fp32_host_libm for cppmpas_fp32): core/glibc_mathf_host.cpp defines them
  add_test(NAME gpu_host_libm_fp32 COMMAND ${CMAKE_COMMAND} -E env sh -c
    "! nm -D --undefined-only '$<TARGET_FILE:cppmpas_fp32_gpu>' | grep -E ' (_ZGV[a-zA-Z0-9_]*|(exp|log|pow|sin|cos|sincos|tan|atan|atan2|asin|acos|sinh|tanh|log10|erf|tgamma)f)(@|$)'")
  set_tests_properties(gpu_no_fp_minmax_fp32 gpu_no_approx_fp32 gpu_host_libm_fp32 PROPERTIES LABELS gpu)
else()
  add_test(NAME gpu_libm_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_no_fp_minmax_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_no_approx_fp32 COMMAND ${GPU32} device)
  add_test(NAME gpu_host_libm_fp32 COMMAND ${GPU32} device)
  cppmpas_gpu_props(gpu_no_fp_minmax_fp32 gpu_no_approx_fp32 gpu_host_libm_fp32)
endif()
cppmpas_gpu_props(gpu_libm_fp32)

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
