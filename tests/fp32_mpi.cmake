# SPDX-License-Identifier: GPL-3.0-or-later
# The FP32 build on several ranks (CMake options CPPMPAS_FP32 and CPPMPAS_MPI: cppmpas_fp32_mpi, real = float, under
# mpiexec) against MPAS-Atmosphere 8.4.2 PRECISION=single run by MPAS itself on as many ranks with the same partition
# (Xassemblianist/cppmpas-data mpas842-sgl-*p2 / *p4: cppmpas-data's PARALLEL_CASES with flavour single, the init and
# the lbc, iau, sfc and tables phases on one rank), at tolerance 0. The same runs and comparisons as tests/mpi.cmake's
# FP64 ones, named fp32_<FP64 name> (label mpi, the forecasts and restart runs also long); the runs of
# tests/mpi_gpu.cmake (MW, JW, SC on 2 and 4 ranks, RG and RG24 / RGR24 on 2 and 4, RGCP on 4) also on the GPU,
# cppmpas_fp32_mpi_gpu (gpu_fp32_mpi_*, labels gpu and mpi, tests/gpu_test.py: skipped without a CUDA build or device),
# and their steps against cppmpas_fp32_mpi's (gpu_fp32_mpi_dycore_<C>P<N>_vs_cpu).
# What depends on the rank count in MPAS single (docs/FP32_PLAN.md "Several ranks"): the physics' 4-lane loops over
# each rank's owned cells (its..ite), whose scalar tail is nCellsSolve % 4 of each rank; rg_partition's sectors give
# the tails 1 (5121 cells, 2 ranks), 1, 1, 0, 0 (x1.10242 on 4 ranks) and 2, 1, 1, 1 (RGL's 3621 cells on 4 ranks).
if(NOT CPPMPAS_MPI OR NOT TARGET cppmpas_fp32_mpi)
  return()
endif()
set(MPI_EXE32 $<TARGET_FILE:cppmpas_fp32_mpi>)
if(TARGET cppmpas_fp32_mpi_gpu)
  set(MPI_GEXE32 $<TARGET_FILE:cppmpas_fp32_mpi_gpu>)
else()
  set(MPI_GEXE32 NONE)  # tests/gpu_test.py skips before the command runs
endif()

# fp32_mpi_run(<test> <out> <ranks> <fixture> <labels> <timeout> <gpu ON|OFF> <cppmpas arguments...>): mpiexec -n
# <ranks> cppmpas_fp32_mpi into a fresh <out> (FIXTURES_SETUP <fixture>); with gpu ON also gpu_<test>: the same on
# cppmpas_fp32_mpi_gpu, its outputs ${W}/gpu_fp32_mpi_* for ${W}/fp32_mpi_* (FIXTURES_SETUP gpu_<fixture>)
function(fp32_mpi_run name out n fixture labels tmo gpu)
  string(REPLACE ";" " " args "${ARGN}")
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE32}' ${args}")
  set_tests_properties(${name} PROPERTIES FIXTURES_SETUP ${fixture} LABELS "${labels}" PROCESSORS ${n} TIMEOUT ${tmo})
  if(gpu)
    string(REPLACE "${W}/fp32_mpi_" "${W}/gpu_fp32_mpi_" gout "${out}")
    string(REPLACE "${W}/fp32_mpi_" "${W}/gpu_fp32_mpi_" gargs "${args}")
    add_test(NAME gpu_${name} COMMAND ${GPU32} --clean ${gout} -- ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
      "rm -rf '${gout}' && mkdir -p '${gout}' && ${MPIRUN} ${n} '${MPI_GEXE32}' ${gargs}")
    cppmpas_gpu_props(gpu_${name} FIXTURES_SETUP gpu_${fixture} LABELS "${labels}")
    set_tests_properties(gpu_${name} PROPERTIES PROCESSORS ${n} TIMEOUT 7200)
  endif()
endfunction()
# fp32_mpi_check(<test> <fixture> <labels> <gpu ON|OFF> <command...>): a comparison of <fixture>'s output; with gpu ON
# also gpu_<test> of gpu_<fixture>'s
function(fp32_mpi_check name fixture labels gpu)
  add_test(NAME ${name} COMMAND ${ARGN})
  set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${fixture} LABELS "${labels}")
  if(gpu)
    set(g "${ARGN}")
    string(REPLACE "${W}/fp32_mpi_" "${W}/gpu_fp32_mpi_" g "${g}")
    add_test(NAME gpu_${name} COMMAND ${GPU32} -- ${g})
    cppmpas_gpu_props(gpu_${name} FIXTURES_REQUIRED gpu_${fixture} LABELS "${labels}")
  endif()
endfunction()
# fp32_mpi_steps(<id> <ref> <init> <part> <ranks> <nvars> <gpu> <options...>): ten steps from <init>, every step file
# against the reference's steps/ (dycore_compare.py); with gpu ON the GPU twin and the GPU's steps against the CPU's
function(fp32_mpi_steps id ref init part n nvars gpu)
  set(out ${W}/fp32_mpi_dycore_${id})
  fp32_mpi_run(fp32_mpi_dycore_run_${id} ${out} ${n} fp32_mpi_dycore_${id} mpi 1800 ${gpu} run '${init}' '${out}'
    --namelist '${ref}/steps/namelist.atmosphere' ${ARGN} --steps 10 --partition '${part}')
  fp32_mpi_check(fp32_mpi_dycore_${id}_mpas_compare fp32_mpi_dycore_${id} mpi ${gpu} ${PY} ${T}/dycore_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${ref}/steps ${out} ${W}/fp32_mpi_dycore_${id}_compare.json ${nvars})
  if(gpu)
    add_test(NAME gpu_fp32_mpi_dycore_${id}_vs_cpu COMMAND ${GPU32} -- ${PY} ${T}/dycore_compare.py
      ${CPPMPAS_MPAS_COMPARE} ${out} ${W}/gpu_fp32_mpi_dycore_${id} ${W}/gpu_fp32_mpi_dycore_${id}_vs_cpu.json ${nvars})
    cppmpas_gpu_props(gpu_fp32_mpi_dycore_${id}_vs_cpu FIXTURES_REQUIRED
      "fp32_mpi_dycore_${id};gpu_fp32_mpi_dycore_${id}" LABELS mpi)
  endif()
endfunction()
# fp32_mpi_streams(<name> <ref> <input> <dir> <part> <ranks> <files> <variables> <gpu> <options...>): a run with the
# reference's <dir>/ namelist and streams from <input>; every file and variable of <dir>/ (streams_compare.py), label
# long
function(fp32_mpi_streams name ref input dir part n nfiles nvars gpu)
  set(out ${W}/fp32_mpi_dycore_long_${name})
  fp32_mpi_run(fp32_mpi_dycore_run_long_${name} ${out} ${n} fp32_mpi_dycore_long_${name} "mpi;long" 7200 ${gpu} run
    '${input}' '${out}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere'
    ${ARGN} --every 0 --partition '${part}')
  fp32_mpi_check(fp32_mpi_dycore_${name}_all fp32_mpi_dycore_long_${name} "mpi;long" ${gpu} ${PY} ${T}/streams_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${ref}/${dir} ${out} ${W}/fp32_mpi_dycore_long_${name}.json ${nfiles} ${nvars})
endfunction()

# MW, JW, SC on 2 and 4 ranks (NCAR's graph.info.part.N of the case archive; mpas842-sgl-mwp-001 and scp-001 hold
# both rank counts, jwp2-001 / jwp4-001 one each): ten steps, and the forecast run's restart and history fields
foreach(case MW JW SC)
  string(TOLOWER ${case} lc)
  foreach(n 2 4)
    set(id ${case}P${n})
    if(case STREQUAL "JW")
      set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-${lc}p${n}-001/${id})
    else()
      set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-${lc}p-001/${id})
    endif()
    set(init ${ref}/init/${MPI_INIT_${case}})
    set(part ${ref}/package/${MPI_PART_${case}}${n})
    fp32_mpi_steps(${id} ${ref} ${init} ${part} ${n} ${MPI_STEPVARS_${case}} ON --scalars ${SCAL_${case}})
    list(GET MPI_LONG_${case} 0 steps)
    list(GET MPI_LONG_${case} 1 write_at)
    set(lout ${W}/fp32_mpi_dycore_long_${id})
    fp32_mpi_run(fp32_mpi_dycore_run_long_${id} ${lout} ${n} fp32_mpi_dycore_long_${id} "mpi;long" 7200 ON run
      '${init}' '${lout}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --steps ${steps}
      --every 0 --write-at ${write_at} --write-fields ${MPI_LONG_FIELDS_${case}} --partition '${part}')
    foreach(item IN LISTS MPI_FILES_${case})
      string(REPLACE "|" ";" item "${item}")
      list(GET item 0 state)
      list(GET item 1 reffile)
      list(GET item 2 record)
      list(GET item 3 fields)
      string(REGEX REPLACE "^state\\.(.*)\\.nc$" "\\1" stamp "${state}")
      fp32_mpi_check(fp32_mpi_dycore_long_${id}_${stamp} fp32_mpi_dycore_long_${id} "mpi;long" ON ${PY}
        ${T}/compare_arrays.py ${ref}/forecast/${reffile} ${lout}/${state} ${fields} --record ${record})
    endforeach()
  endforeach()
endforeach()
# MW's restart run on 2 and 4 ranks from the checkpoint MPAS single wrote on as many ranks (00:30:06), as
# mpi_dycore_restart*_MWP<N>: the restart stream's fields at step 0, output.nc record 2 after 299 steps (CPU only: the
# GPU build refuses a restart without the physics suite on several ranks)
foreach(n 2 4)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-mwp-001/MWP${n})
  set(rst ${ref}/forecast/restart.0000-01-01_00.30.06.nc)
  set(part ${ref}/package/mtn_wave.graph.info.part.${n})
  set(out ${W}/fp32_mpi_dycore_restart0_MWP${n})
  fp32_mpi_run(fp32_mpi_dycore_restart0_run_MWP${n} ${out} ${n} fp32_mpi_dycore_restart0_MWP${n} mpi 600 OFF run
    '${rst}' '${out}' --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields ${DYCORE_RESTART0_LIST}
    --partition '${part}')
  fp32_mpi_check(fp32_mpi_dycore_restart0_MWP${n} fp32_mpi_dycore_restart0_MWP${n} mpi OFF ${PY} ${T}/compare_arrays.py
    ${rst} ${out}/state.0000-01-01_00.30.06.nc ${DYCORE_RESTART0_LIST})
  set(out ${W}/fp32_mpi_dycore_restart_long_MWP${n})
  fp32_mpi_run(fp32_mpi_dycore_restart_run_long_MWP${n} ${out} ${n} fp32_mpi_dycore_restart_long_MWP${n} "mpi;long"
    1800 OFF run '${rst}' '${out}' --namelist '${NML_RST_MW}' --steps 299 --every 0 --write-at 299 --write-fields
    ${DYCORE_OUTPUT_LIST} --partition '${part}')
  fp32_mpi_check(fp32_mpi_dycore_restart_MWP${n}_output60 fp32_mpi_dycore_restart_long_MWP${n} "mpi;long" OFF ${PY}
    ${T}/compare_arrays.py ${ref}/forecast/output.nc ${out}/state.0000-01-01_01.00.00.nc ${DYCORE_OUTPUT_LIST} --record 2)
endforeach()

# RG (mesoscale_reference) on 2 and 4 ranks (mpas842-sgl-rgp{2,4}-001, rg_partition's longitude sectors): the steps
# (165 variables) and the 2 h forecast with --streams (5 files, 702 variables)
foreach(n 2 4)
  set(id RGP${n})
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgp${n}-001/${id})
  set(part ${ref}/package/x1.10242.graph.info.part.${n})
  fp32_mpi_steps(${id} ${ref} ${ref}/init/x1.10242.init.nc ${part} ${n} 165 ON ${MPI_RG_ARGS})
  set(sout ${W}/fp32_mpi_dycore_${id}_streams)
  fp32_mpi_run(fp32_mpi_dycore_run_${id}_streams ${sout} ${n} fp32_mpi_dycore_${id}_streams mpi 1800 ON run
    '${ref}/init/x1.10242.init.nc' '${sout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams
    '${ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}')
  fp32_mpi_check(fp32_mpi_dycore_${id}_streams_all fp32_mpi_dycore_${id}_streams mpi ON ${PY} ${T}/streams_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast ${sout} ${W}/fp32_mpi_dycore_${id}_streams.json 5 702)
endforeach()
# RG24's 24 h forecast and RGR24's restart run from its 12:10 checkpoint on 2 and 4 ranks (mpas842-sgl-rgr24p{2,4}-001)
foreach(n 2 4)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgr24p${n}-001/RGR24P${n})
  set(part ${ref}/package/x1.10242.graph.info.part.${n})
  fp32_mpi_streams(RG24P${n} ${ref} ${ref}/init/x1.10242.init.nc forecast ${part} ${n} 19 2168 ON ${MPI_RG_ARGS})
  fp32_mpi_streams(RGR24P${n} ${ref} ${ref}/forecast/restart.2026-10-12_12.10.00.nc restart ${part} ${n} 7 920 ON
    ${MPI_RG_ARGS})
endforeach()
# RGCP (convection_permitting) on 4 ranks (mpas842-sgl-rgcpp4-001): the steps (187 variables) and the forecast with
# --streams (5 files, 749 variables)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgcpp4-001/RGCPP4)
set(part ${ref}/package/x1.10242.graph.info.part.4)
fp32_mpi_steps(RGCPP4 ${ref} ${ref}/init/x1.10242.init.nc ${part} 4 187 ON ${MPI_RGCP_ARGS} --thompson '${ref}/tables')
set(sout ${W}/fp32_mpi_dycore_RGCPP4_streams)
fp32_mpi_run(fp32_mpi_dycore_run_RGCPP4_streams ${sout} 4 fp32_mpi_dycore_RGCPP4_streams mpi 1800 ON run
  '${ref}/init/x1.10242.init.nc' '${sout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams
  '${ref}/forecast/streams.atmosphere' ${MPI_RGCP_ARGS} --thompson '${ref}/tables' --every 0 --partition '${part}')
fp32_mpi_check(fp32_mpi_dycore_RGCPP4_streams_all fp32_mpi_dycore_RGCPP4_streams mpi ON ${PY} ${T}/streams_compare.py
  ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast ${sout} ${W}/fp32_mpi_dycore_RGCPP4_streams.json 5 749)

# A rank whose owned cells end in a scalar tail of 3 cells (nCellsSolve % 4 = 3), which no single reference runs: RGP2's
# init and steps namelist with a partition that moves two cells of block 1 to block 0 (5123 + 5119 cells), refused on
# every rank before the first step (atm_dycore.cpp check_dycore_supported)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgp2-001/RGP2)
set(T3 ${W}/fp32_mpi_err_tail3)
add_test(NAME fp32_mpi_err_tail3 COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "a physics suite on a mesh without a single reference's owned cells % 4, nVertLevels (nCellsSolve 51" sh -c
  "rm -rf '${T3}' && mkdir -p '${T3}' && awk '$1 == 1 && n < 2 { print 0; n++; next } { print }' '${ref}/package/x1.10242.graph.info.part.2' > '${T3}/x1.10242.graph.info.part.2' && test \"$(grep -c '^0$' '${T3}/x1.10242.graph.info.part.2')\" = 5123 && ${MPIRUN} 2 '${MPI_EXE32}' run '${ref}/init/x1.10242.init.nc' '${T3}/out' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 1 --partition '${T3}/x1.10242.graph.info.part.2' || exit 1")
set_tests_properties(fp32_mpi_err_tail3 PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir TIMEOUT 600)

# the converse: RGP4's partition gives owned-cell tails of 0 on two ranks (2561, 2561, 2560, 2560), which 4 ranks
# accept (the 4-rank references run them): one step runs (a test of its own, not a fixture, so a refusal fails it) and
# its start and step 1 are the reference's (dycore_compare.py --first 2: 2 files of 15 variables)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgp4-001/RGP4)
set(T0 ${W}/fp32_mpi_tail0_accepted)
add_test(NAME fp32_mpi_tail0_accepted COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "set -e; rm -rf '${T0}' && mkdir -p '${T0}/out' && ${MPIRUN} 4 '${MPI_EXE32}' run '${ref}/init/x1.10242.init.nc' '${T0}/out' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 1 --partition '${ref}/package/x1.10242.graph.info.part.4' && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${ref}/steps' '${T0}/out' '${T0}/compare.json' 30 --first 2")
set_tests_properties(fp32_mpi_tail0_accepted PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir TIMEOUT 900)
# a rank with an owned-cell tail of 2 on 4 ranks, which no 4-rank single reference runs without the lateral boundaries
# (only RGL's 906, 905, 905, 905 with them): RGP4's partition with one cell of block 1 moved to block 0 (2562, 2560,
# 2560, 2560), refused before the first step
set(T2 ${W}/fp32_mpi_err_tail2)
add_test(NAME fp32_mpi_err_tail2 COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "a physics suite on a mesh without a single reference's owned cells % 4, nVertLevels (nCellsSolve 2562, nVertLevels 55, 4 ranks" sh -c
  "rm -rf '${T2}' && mkdir -p '${T2}' && awk '$1 == 1 && n < 1 { print 0; n++; next } { print }' '${ref}/package/x1.10242.graph.info.part.4' > '${T2}/x1.10242.graph.info.part.4' && test \"$(grep -c '^0$' '${T2}/x1.10242.graph.info.part.4')\" = 2562 && ${MPIRUN} 4 '${MPI_EXE32}' run '${ref}/init/x1.10242.init.nc' '${T2}/out' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 1 --partition '${T2}/x1.10242.graph.info.part.4' || exit 1")
set_tests_properties(fp32_mpi_err_tail2 PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir TIMEOUT 600)
# Kessler (SC on 2 ranks) with owned-cell tails 1 and 3: SCP2's partition with one cell of block 1 moved to block 0
# (14041 + 14039 cells; SC's references run 14040 + 14040 and 4 x 7020, tail 0), refused before the first step (by
# whichever rank stops first: the expected text holds both counts' digits)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-scp-001/SCP2)
set(TK ${W}/fp32_mpi_err_kessler_tail)
add_test(NAME fp32_mpi_err_kessler_tail COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "Kessler (config_microp_scheme = 'mp_kessler') on a mesh without SC's owned cells % 4, nVertLevels (nCellsSolve 140" sh -c
  "rm -rf '${TK}' && mkdir -p '${TK}' && awk '$1 == 1 && n < 1 { print 0; n++; next } { print $1 }' '${ref}/package/${MPI_PART_SC}2' > '${TK}/${MPI_PART_SC}2' && test \"$(grep -c '^0$' '${TK}/${MPI_PART_SC}2')\" = 14041 && ${MPIRUN} 2 '${MPI_EXE32}' run '${ref}/init/${MPI_INIT_SC}' '${TK}/out' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_SC} --steps 1 --partition '${TK}/${MPI_PART_SC}2' || exit 1")
set_tests_properties(fp32_mpi_err_kessler_tail PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir TIMEOUT 600)

# The other cases MPAS's FP64 runs verify on 4 ranks (tests/mpi.cmake phases 3 and 4) whose FP32 one-rank runs are
# verified (tests/fp32.cmake), each against MPAS single's own 4-rank run (mpas842-sgl-<case>p4-001), on the CPU:
# RGCP24 / RGCPR, RGL / RGLR, RGCAM, RGOML, RGIAU, the single scheme changes, config_microp_re and the override sets.
# (RGSND and RGCPSND: the soundings are refused in the FP32 build, physics/mpas_atmphys_control.cpp)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgcprp4-001/RGCPRP4)
fp32_mpi_streams(RGCP24P4 ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${ref}/${MPI_RG_PART} 4 19 2227 OFF ${MPI_RGCP_ARGS}
  --thompson '${ref}/tables')
fp32_mpi_streams(RGCPRP4 ${ref} ${ref}/forecast/restart.2026-10-12_12.10.00.nc restart ${ref}/${MPI_RG_PART} 4 7 967 OFF
  ${MPI_RGCP_ARGS} --thompson '${ref}/tables')
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rglp4-001/RGLP4)
fp32_mpi_steps(RGLP4 ${ref} ${ref}/init/rgl.init.nc ${ref}/package/rgl.graph.info.part.4 4 165 OFF ${MPI_RG_ARGS}
  --lbc-streams '${ref}/steps/streams.atmosphere' --lbc-dir '${ref}/lbc')
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rglrp4-001/RGLRP4)
set(part ${ref}/package/rgl.graph.info.part.4)
fp32_mpi_streams(RGLRP4_forecast ${ref} ${ref}/init/rgl.init.nc forecast ${part} 4 16 2068 OFF ${MPI_RG_ARGS}
  --lbc-dir '${ref}/lbc')
fp32_mpi_streams(RGLRP4_restart ${ref} ${ref}/forecast/restart.2026-10-12_09.00.00.nc restart ${part} 4 11 1336 OFF
  ${MPI_RG_ARGS} --lbc-dir '${ref}/lbc')
# fp32_mpi_case(<case> <forecast vars> <restart vars> [THOMPSON] [SFC] [SCALARS s] [STEPVARS n] [FFILES n] [RFILES n]
#               [RESTART stamp] [NOSTEPS] [ARGS options...]): <case>P4 of mpas842-sgl-<case>p4-001 (cppmpas_mpi_case's)
function(fp32_mpi_case case fvars rvars)
  cmake_parse_arguments(O "THOMPSON;SFC;NOSTEPS" "SCALARS;STEPVARS;FFILES;RFILES;RESTART" "ARGS" ${ARGN})
  foreach(d "SCALARS;qv,qc,qr,qi,qs,qg" "STEPVARS;165" "FFILES;16" "RFILES;9" "RESTART;2026-10-12_12.00.00")
    list(GET d 0 key)
    list(GET d 1 value)
    if(NOT O_${key})
      set(O_${key} ${value})
    endif()
  endforeach()
  string(TOLOWER ${case} lc)
  set(id ${case}P4)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-${lc}p4-001/${id})
  set(part ${ref}/${MPI_RG_PART})
  string(REPLACE "@REF@" "${ref}" O_ARGS "${O_ARGS}")
  set(opts --scalars ${O_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' ${O_ARGS})
  if(O_THOMPSON)
    list(APPEND opts --thompson '${ref}/tables')
  endif()
  set(sfc)
  if(O_SFC)
    set(sfc --sfc-dir '${ref}/sfc')
  endif()
  if(NOT O_NOSTEPS)
    if(O_SFC)
      fp32_mpi_steps(${id} ${ref} ${ref}/init/${MPI_RG_INIT} ${part} 4 ${O_STEPVARS} OFF ${opts}
        --sfc-streams '${ref}/steps/streams.atmosphere' ${sfc})
    else()
      fp32_mpi_steps(${id} ${ref} ${ref}/init/${MPI_RG_INIT} ${part} 4 ${O_STEPVARS} OFF ${opts})
    endif()
  endif()
  fp32_mpi_streams(${id}_forecast ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${part} 4 ${O_FFILES} ${fvars} OFF ${opts}
    ${sfc})
  if(rvars)
    fp32_mpi_streams(${id}_restart ${ref} ${ref}/forecast/restart.${O_RESTART}.nc restart ${part} 4 ${O_RFILES}
      ${rvars} OFF ${opts} ${sfc})
  endif()
  if(case MATCHES "^RG(CP)?SST$")
    set_tests_properties(fp32_mpi_dycore_run_long_${id}_forecast fp32_mpi_dycore_run_long_${id}_restart PROPERTIES
      TIMEOUT 10800)
  endif()
endfunction()
# RGCAM and RGOML (steps, forecast, restart run; RGOML restarts from 12:10)
fp32_mpi_case(RGCAM 2464 1128 FFILES 20)
fp32_mpi_case(RGOML 2168 920 FFILES 19 RFILES 7 RESTART 2026-10-12_12.10.00)
# RGIAU: the increment file of the reference's iau phase (single-precision increments) linked under the names the runs
# read (the start time and the restart time 03:10)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgiaup4-001/RGIAUP4)
set(links ${W}/fp32_mpi_iau_RGIAUP4)
add_test(NAME fp32_mpi_iau_links_RGIAUP4 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${links}' && mkdir -p '${links}' && test -f '${ref}/iau/${RGIAU_AMB}' && ln -s '${ref}/iau/${RGIAU_AMB}' '${links}/${RGIAU_AMB}' && ln -s '${ref}/iau/${RGIAU_AMB}' '${links}/x1.10242.AmB.2026-10-12_03.10.00.nc'")
set_tests_properties(fp32_mpi_iau_links_RGIAUP4 PROPERTIES FIXTURES_SETUP fp32_mpi_iau_RGIAUP4 FIXTURES_REQUIRED work_dir
  LABELS mpi)
fp32_mpi_steps(RGIAUP4 ${ref} ${ref}/init/${MPI_RG_INIT} ${ref}/${MPI_RG_PART} 4 165 OFF ${MPI_RG_ARGS}
  --iau-streams '${ref}/steps/streams.atmosphere' --iau-dir '${links}')
fp32_mpi_streams(RGIAUP4_forecast ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${ref}/${MPI_RG_PART} 4 13
  ${RGIAU_FORECAST_VARS} OFF ${MPI_RG_ARGS} --iau-dir '${links}')
fp32_mpi_streams(RGIAUP4_restart ${ref} ${ref}/forecast/restart.2026-10-12_03.10.00.nc restart ${ref}/${MPI_RG_PART} 4 5
  ${RGIAU_RESTART_VARS} OFF ${MPI_RG_ARGS} --iau-dir '${links}')
set_property(TEST fp32_mpi_dycore_run_RGIAUP4 fp32_mpi_dycore_run_long_RGIAUP4_forecast
  fp32_mpi_dycore_run_long_RGIAUP4_restart APPEND PROPERTY FIXTURES_REQUIRED fp32_mpi_iau_RGIAUP4)
# the single scheme changes, config_microp_re and the override sets (the variable counts of tests/mpi.cmake's)
fp32_mpi_case(RGKF 2074 1131)
fp32_mpi_case(RGNMP 2198 1193)
fp32_mpi_case(RGCFT 2068 1128)
fp32_mpi_case(RGSFC 2068 1128)
fp32_mpi_case(RGTDK 2068 1128)
fp32_mpi_case(RGTHA 2121 1162 THOMPSON SCALARS ${MPI_THA_SCALARS} STEPVARS 220)
fp32_mpi_case(RGTHAG 2121 1162 THOMPSON SCALARS ${MPI_THA_SCALARS} STEPVARS 220)
# the GOCART aerosols in FP32 are accepted on several ranks only (tools/cppmpas.cpp; err_fp32_gocart on one rank): one
# step of RGTHAGP4 as a test of its own (a refusal fails it, not only its compares); every rank keeps the init's nwfa
# and nifa (the GOCART branch of init_thompson_aerosols, tests/mpi_aerosols.py check), and the start and step 1 are
# the reference's (dycore_compare.py --first 2: 2 files of 20 variables)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgthagp4-001/RGTHAGP4)
set(TG ${W}/fp32_mpi_gocart_accepted)
add_test(NAME fp32_mpi_gocart_accepted COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "set -e; rm -rf '${TG}' && mkdir -p '${TG}/out' && { ${MPIRUN} 4 '${MPI_EXE32}' run '${ref}/init/${MPI_RG_INIT}' '${TG}/out' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${MPI_THA_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${ref}/tables' --steps 1 --partition '${ref}/${MPI_RG_PART}' > '${TG}/run.log' 2>&1 || { tail -40 '${TG}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/mpi_aerosols.py' check '${TG}/run.log' 4 && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${ref}/steps' '${TG}/out' '${TG}/compare.json' 40 --first 2")
set_tests_properties(fp32_mpi_gocart_accepted PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir TIMEOUT 900)
fp32_mpi_case(RGRE 2068 1128)
fp32_mpi_case(RGOV 2068 1128)
fp32_mpi_case(RGOFF 2022 1101)
fp32_mpi_case(RGCPOV 2160 1177 THOMPSON SCALARS ${RGCP_SCALARS} STEPVARS 187)
fp32_mpi_case(RGCPOFF 2094 1140 THOMPSON SCALARS ${RGCP_SCALARS} STEPVARS 187)
fp32_mpi_case(RGSST 3336 1960 SFC FFILES 28 RFILES 17 RESTART 2026-10-13_00.00.00)
fp32_mpi_case(RGCPSST 3436 2017 THOMPSON SFC SCALARS ${RGCP_SCALARS} STEPVARS 187 FFILES 28 RFILES 17
  RESTART 2026-10-13_00.00.00)
fp32_mpi_case(RGCPRE 2227 "" THOMPSON SCALARS ${RGCP_SCALARS} STEPVARS 187 FFILES 19)
fp32_mpi_case(RGCPRRE 2227 967 THOMPSON SCALARS ${RGCP_SCALARS} NOSTEPS FFILES 19 RFILES 7 RESTART 2026-10-12_12.10.00)

# The host code of cppmpas_fp32_mpi (its own tools/cppmpas.cpp and par_mpi.cpp objects) imports no float function of
# the C library and no libmvec function, as unit_fp32_host_libm checks cppmpas_fp32 (core/glibc_mathf_host.cpp); the
# same for cppmpas_fp32_mpi_gpu (gpu_host_libm_fp32_mpi, label gpu; its device code is in gpu_no_fp_minmax_fp32)
add_test(NAME unit_fp32_mpi_host_libm COMMAND ${PY} ${T}/check_host_libm.py ${MPI_EXE32})
if(TARGET cppmpas_fp32_mpi_gpu)
  add_test(NAME gpu_host_libm_fp32_mpi COMMAND ${PY} ${T}/check_host_libm.py ${MPI_GEXE32})
  set_tests_properties(gpu_host_libm_fp32_mpi PROPERTIES LABELS gpu)
else()
  add_test(NAME gpu_host_libm_fp32_mpi COMMAND ${GPU32} device)
  cppmpas_gpu_props(gpu_host_libm_fp32_mpi)
endif()

# The column work buffer of the FP32 build on 4 ranks (tests/column_budget.cmake's mpi_dycore_RGP4_budget,
# mpi_gpu_dycore_RGP4_budget and mpi_gpu_dycore_RGP4_report for cppmpas_fp32_mpi / cppmpas_fp32_mpi_gpu): RGP4's
# forecast under CPPMPAS_COLUMN_BUDGET_MIB=4 (the float InBuffer instantiations of WSM6 and its reflectivity, YSU, the
# GWDO, the scalar transport and the convective diagnostics, in chunked launches) against mpas842-sgl-rgp4-001's
# forecast (5 files, 702 variables) and each rank's report; on the GPU 4 ranks share the device. Without a budget,
# 4 ranks on one device take the buffer storage too (gpu::store_in_buffer: ranks_sharing_device() > 1, the path every
# gpu_fp32_mpi_* run on one GPU takes): two steps, every rank must report it and a stack of at most 16384 bytes per
# thread
set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgp4-001/RGP4)
set(part ${ref}/package/x1.10242.graph.info.part.4)
foreach(kind cpu gpu)
  if(kind STREQUAL "cpu")
    set(name fp32_mpi_dycore_RGP4_budget)
    set(exe ${MPI_EXE32})
    set(stack "")
  else()
    set(name gpu_fp32_mpi_dycore_RGP4_budget)
    set(exe ${MPI_GEXE32})
    set(stack "--max-stack 16384")
  endif()
  set(_d ${W}/${name})
  set(sh "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { ${MPIRUN} 4 '${exe}' run '${ref}/init/x1.10242.init.nc' '${_d}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}' > '${_d}/run.log' 2>&1 || { tail -60 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/streams_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${ref}/forecast' '${_d}' '${_d}.json' 5 702 && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 4 --budget-mib 4 ${stack}")
  if(kind STREQUAL "cpu")
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} CPPMPAS_COLUMN_BUDGET_MIB=4 sh -c "${sh}")
    set_tests_properties(${name} PROPERTIES LABELS mpi)
  else()
    add_test(NAME ${name} COMMAND ${GPU32} --clean ${_d} -- ${CMAKE_COMMAND} -E env ${MPI_ENV}
      CPPMPAS_COLUMN_BUDGET_MIB=4 sh -c "${sh}")
    cppmpas_gpu_props(${name} LABELS mpi)
  endif()
  set_tests_properties(${name} PROPERTIES PROCESSORS 4 TIMEOUT 3600)
endforeach()
set(_d ${W}/gpu_fp32_mpi_dycore_RGP4_report)
add_test(NAME gpu_fp32_mpi_dycore_RGP4_report COMMAND ${GPU32} --clean ${_d} -- ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { ${MPIRUN} 4 '${MPI_GEXE32}' run '${ref}/init/x1.10242.init.nc' '${_d}' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 2 --every 0 --partition '${part}' > '${_d}/run.log' 2>&1 || { tail -60 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 4 --budget-mib 0 --max-stack 16384")
cppmpas_gpu_props(gpu_fp32_mpi_dycore_RGP4_report LABELS mpi)
set_tests_properties(gpu_fp32_mpi_dycore_RGP4_report PROPERTIES PROCESSORS 4 TIMEOUT 1800)

# the delayed runs on the GPU (CPPMPAS_ASYNC_DELAY, as tests/mpi_gpu.cmake's mpi_gpu_dycore_<C>_async_delay): MW on 2
# ranks and RG on 4, ten steps each against MPAS single's N-rank steps (the float halo buffers read by the host after
# the pack kernels, filled by the host before the unpack kernels)
foreach(c MWP2 RGP4)
  if(c STREQUAL "MWP2")
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-mwp-001/MWP2)
    set(init ${ref}/init/${MPI_INIT_MW})
    set(part ${ref}/package/${MPI_PART_MW}2)
    set(n 2)
    set(opts --scalars ${SCAL_MW})
    set(nv ${MPI_STEPVARS_MW})
  else()
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-sgl-rgp4-001/RGP4)
    set(init ${ref}/init/x1.10242.init.nc)
    set(part ${ref}/package/x1.10242.graph.info.part.4)
    set(n 4)
    set(opts ${MPI_RG_ARGS})
    set(nv 165)
  endif()
  string(REPLACE ";" " " opts "${opts}")
  set(dout ${W}/gpu_fp32_mpi_dycore_${c}_delay)
  add_test(NAME gpu_fp32_mpi_dycore_${c}_async_delay COMMAND ${GPU32} --clean ${dout} -- ${CMAKE_COMMAND} -E env
    ${MPI_ENV} CPPMPAS_ASYNC_DELAY=20000 sh -c
    "set -e; rm -rf '${dout}' && mkdir -p '${dout}' && ${MPIRUN} ${n} '${MPI_GEXE32}' run '${init}' '${dout}' --namelist '${ref}/steps/namelist.atmosphere' ${opts} --steps 10 --partition '${part}' && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${ref}/steps' '${dout}' '${dout}.json' ${nv}")
  cppmpas_gpu_props(gpu_fp32_mpi_dycore_${c}_async_delay LABELS mpi)
  set_tests_properties(gpu_fp32_mpi_dycore_${c}_async_delay PROPERTIES PROCESSORS ${n} TIMEOUT 3600)
endforeach()
