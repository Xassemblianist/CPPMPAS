# SPDX-License-Identifier: GPL-3.0-or-later
# Multi-rank runs on the GPU (CMake options CPPMPAS_MPI and CPPMPAS_ENABLE_CUDA): cppmpas_mpi_gpu under mpiexec, each
# rank's kernels on a device of the node (all ranks on one device when the node has one), the halo exchanges packed
# and unpacked on the device and passed through host buffers (core/halo.hpp). The same runs as tests/mpi.cmake's,
# against the same MPAS N-rank references at tolerance 0, and the step runs against cppmpas_mpi's own output (the
# CPU fixtures of tests/mpi.cmake). Labels "mpi;gpu" (and "long" for the forecasts); each test goes through
# tests/gpu_test.py (skipped without a CUDA build or device, CPPMPAS_GPU_REQUIRED as for every GPU test).
#   mpi_gpu_dycore_run_<C>P<N>        ten steps, every step written (MW, JW, SC, RG on 2 and 4 ranks; RGCP on 4)
#   mpi_gpu_dycore_<C>P<N>_mpas_compare / _vs_cpu    every step file against MPAS's N-rank run / cppmpas_mpi's
#   mpi_gpu_dycore_run_long_<C>P<N>   MW/JW/SC: the forecast run's restart and history fields (as tests/mpi.cmake)
#   mpi_gpu_dycore_run_<C>P<N>_streams / _all        RG(CP): the forecast with --streams, every file and variable
#   mpi_gpu_dycore_run_long_RG24P<N> / RGR24P<N>     RG24's 24 h forecast and RGR24's restart run, every file
#   mpi_gpu_dycore_<C>P<N>_async_delay ten steps with CPPMPAS_ASYNC_DELAY (core/backend.hpp AsyncRegion: the device
#                                     starts late after every wait, as on a GPU other processes share): a host read
#                                     of a halo buffer before its pack kernel ran sends the buffer's earlier bytes
if(NOT CPPMPAS_MPI)
  return()
endif()
if(CPPMPAS_ENABLE_CUDA)
  set(MPI_GPU_EXE $<TARGET_FILE:cppmpas_mpi_gpu>)
else()
  set(MPI_GPU_EXE NONE)  # tests/gpu_test.py skips before the command runs
endif()
# cppmpas_mpi_gpu_run(<test> <out> <ranks> <fixture> <labels> <args...>): mpiexec -n <ranks> cppmpas_mpi_gpu <args> into
# a fresh <out>; FIXTURES_SETUP <fixture>
function(cppmpas_mpi_gpu_run name out n fixture labels)
  string(REPLACE ";" " " args "${ARGN}")
  add_test(NAME ${name} COMMAND ${GPU} --clean ${out} -- ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_GPU_EXE}' ${args}")
  cppmpas_gpu_props(${name} FIXTURES_SETUP ${fixture} LABELS "${labels}")
  set_tests_properties(${name} PROPERTIES PROCESSORS ${n} TIMEOUT 7200)
endfunction()
# a comparison that needs the given fixtures
function(cppmpas_mpi_gpu_check name fixtures labels)
  add_test(NAME ${name} COMMAND ${GPU} -- ${ARGN})
  cppmpas_gpu_props(${name} FIXTURES_REQUIRED "${fixtures}" LABELS "${labels}")
endfunction()

# MW, JW, SC on 2 and 4 ranks (NCAR's graph.info.part.N, the references of tests/mpi.cmake)
foreach(case MW JW SC)
  string(TOLOWER ${case} lc)
  foreach(n 2 4)
    set(id ${case}P${n})
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}p${n}-001/${id})
    set(init ${ref}/init/${MPI_INIT_${case}})
    set(part ${ref}/package/${MPI_PART_${case}}${n})
    set(out ${W}/mpi_gpu_dycore_${id})
    cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_${id} ${out} ${n} mpi_gpu_dycore_${id} mpi run '${init}' '${out}'
      --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --steps 10 --partition '${part}')
    cppmpas_mpi_gpu_check(mpi_gpu_dycore_${id}_mpas_compare mpi_gpu_dycore_${id} mpi ${PY} ${T}/dycore_compare.py
      ${CPPMPAS_MPAS_COMPARE} ${ref}/steps ${out} ${W}/mpi_gpu_dycore_${id}_compare.json ${MPI_STEPVARS_${case}})
    cppmpas_mpi_gpu_check(mpi_gpu_dycore_${id}_vs_cpu "mpi_gpu_dycore_${id};mpi_dycore_${id}" mpi ${PY}
      ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${W}/mpi_dycore_${id} ${out}
      ${W}/mpi_gpu_dycore_${id}_vs_cpu.json ${MPI_STEPVARS_${case}})

    list(GET MPI_LONG_${case} 0 steps)
    list(GET MPI_LONG_${case} 1 write_at)
    set(lout ${W}/mpi_gpu_dycore_long_${id})
    cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_long_${id} ${lout} ${n} mpi_gpu_dycore_long_${id} "mpi;long" run '${init}'
      '${lout}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --steps ${steps} --every 0
      --write-at ${write_at} --write-fields ${MPI_LONG_FIELDS_${case}} --partition '${part}')
    foreach(item IN LISTS MPI_FILES_${case})
      string(REPLACE "|" ";" item "${item}")
      list(GET item 0 state)
      list(GET item 1 reffile)
      list(GET item 2 record)
      list(GET item 3 fields)
      string(REGEX REPLACE "^state\\.(.*)\\.nc$" "\\1" stamp "${state}")
      cppmpas_mpi_gpu_check(mpi_gpu_dycore_long_${id}_${stamp} mpi_gpu_dycore_long_${id} "mpi;long" ${PY}
        ${T}/compare_arrays.py ${ref}/forecast/${reffile} ${lout}/${state} ${fields} --record ${record})
    endforeach()
  endforeach()
endforeach()

# RG on 2 and 4 ranks (rg_partition's longitude sectors): the steps and the forecast with --streams
foreach(n 2 4)
  set(id RGP${n})
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp${n}-001/${id})
  set(part ${ref}/package/x1.10242.graph.info.part.${n})
  set(out ${W}/mpi_gpu_dycore_${id})
  cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_${id} ${out} ${n} mpi_gpu_dycore_${id} mpi run '${ref}/init/x1.10242.init.nc'
    '${out}' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 10 --partition '${part}')
  cppmpas_mpi_gpu_check(mpi_gpu_dycore_${id}_mpas_compare mpi_gpu_dycore_${id} mpi ${PY} ${T}/dycore_compare.py
    ${CPPMPAS_MPAS_COMPARE} ${ref}/steps ${out} ${W}/mpi_gpu_dycore_${id}_compare.json 165)
  cppmpas_mpi_gpu_check(mpi_gpu_dycore_${id}_vs_cpu "mpi_gpu_dycore_${id};mpi_dycore_${id}" mpi ${PY}
    ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE} ${W}/mpi_dycore_${id} ${out} ${W}/mpi_gpu_dycore_${id}_vs_cpu.json 165)
  set(sout ${W}/mpi_gpu_dycore_${id}_streams)
  cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_${id}_streams ${sout} ${n} mpi_gpu_dycore_${id}_streams mpi run
    '${ref}/init/x1.10242.init.nc' '${sout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams
    '${ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}')
  cppmpas_mpi_gpu_check(mpi_gpu_dycore_${id}_streams_all mpi_gpu_dycore_${id}_streams mpi ${PY}
    ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast ${sout} ${W}/mpi_gpu_dycore_${id}_streams.json 5 702)
endforeach()

# RG24's 24 h forecast and RGR24's restart run from its 12:10 checkpoint on 2 and 4 ranks (label long)
foreach(n 2 4)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgr24p${n}-001/RGR24P${n})
  set(part ${ref}/package/x1.10242.graph.info.part.${n})
  set(fout ${W}/mpi_gpu_dycore_long_RG24P${n})
  cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_long_RG24P${n} ${fout} ${n} mpi_gpu_dycore_long_RG24P${n} "mpi;long" run
    '${ref}/init/x1.10242.init.nc' '${fout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams
    '${ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}')
  cppmpas_mpi_gpu_check(mpi_gpu_dycore_RG24P${n}_all mpi_gpu_dycore_long_RG24P${n} "mpi;long" ${PY}
    ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast ${fout} ${W}/mpi_gpu_dycore_long_RG24P${n}.json 19 2168)
  set(rout ${W}/mpi_gpu_dycore_long_RGR24P${n})
  cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_long_RGR24P${n} ${rout} ${n} mpi_gpu_dycore_long_RGR24P${n} "mpi;long" run
    '${ref}/forecast/restart.2026-10-12_12.10.00.nc' '${rout}' --namelist '${ref}/restart/namelist.atmosphere'
    --streams '${ref}/restart/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}')
  cppmpas_mpi_gpu_check(mpi_gpu_dycore_RGR24P${n}_restart_all mpi_gpu_dycore_long_RGR24P${n} "mpi;long" ${PY}
    ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/restart ${rout} ${W}/mpi_gpu_dycore_long_RGR24P${n}.json 7 920)
endforeach()

# RGCP (convection_permitting) on 4 ranks: the steps and the forecast with --streams
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpp4-001/RGCPP4)
set(part ${ref}/package/x1.10242.graph.info.part.4)
set(out ${W}/mpi_gpu_dycore_RGCPP4)
cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_RGCPP4 ${out} 4 mpi_gpu_dycore_RGCPP4 mpi run '${ref}/init/x1.10242.init.nc'
  '${out}' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RGCP_ARGS} --thompson '${ref}/tables' --steps 10
  --partition '${part}')
cppmpas_mpi_gpu_check(mpi_gpu_dycore_RGCPP4_mpas_compare mpi_gpu_dycore_RGCPP4 mpi ${PY} ${T}/dycore_compare.py
  ${CPPMPAS_MPAS_COMPARE} ${ref}/steps ${out} ${W}/mpi_gpu_dycore_RGCPP4_compare.json 187)
set(sout ${W}/mpi_gpu_dycore_RGCPP4_streams)
cppmpas_mpi_gpu_run(mpi_gpu_dycore_run_RGCPP4_streams ${sout} 4 mpi_gpu_dycore_RGCPP4_streams mpi run
  '${ref}/init/x1.10242.init.nc' '${sout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams
  '${ref}/forecast/streams.atmosphere' ${MPI_RGCP_ARGS} --thompson '${ref}/tables' --every 0 --partition '${part}')
cppmpas_mpi_gpu_check(mpi_gpu_dycore_RGCPP4_streams_all mpi_gpu_dycore_RGCPP4_streams mpi ${PY}
  ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast ${sout} ${W}/mpi_gpu_dycore_RGCPP4_streams.json 5 749)

# the delayed runs (CPPMPAS_ASYNC_DELAY, core/backend.hpp): MW on 2 ranks (the dycore's exchanges in atm_srk3's
# AsyncRegion) and RG on 4 ranks (several peers per rank; also 'physics:blten' / 'physics:cuten' in physics_driver's
# region), ten steps each against MPAS's N-rank steps
foreach(c MWP2 RGP4)
  if(c STREQUAL "MWP2")
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-mwp2-001/MWP2)
    set(init ${ref}/init/${MPI_INIT_MW})
    set(part ${ref}/package/${MPI_PART_MW}2)
    set(n 2)
    set(opts --scalars ${SCAL_MW})
    set(nv ${MPI_STEPVARS_MW})
  else()
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp4-001/RGP4)
    set(init ${ref}/init/x1.10242.init.nc)
    set(part ${ref}/package/x1.10242.graph.info.part.4)
    set(n 4)
    set(opts ${MPI_RG_ARGS})
    set(nv 165)
  endif()
  string(REPLACE ";" " " opts "${opts}")
  set(dout ${W}/mpi_gpu_dycore_${c}_delay)
  add_test(NAME mpi_gpu_dycore_${c}_async_delay COMMAND ${GPU} --clean ${dout} -- ${CMAKE_COMMAND} -E env ${MPI_ENV}
    CPPMPAS_ASYNC_DELAY=20000 sh -c
    "set -e; rm -rf '${dout}' && mkdir -p '${dout}' && ${MPIRUN} ${n} '${MPI_GPU_EXE}' run '${init}' '${dout}' --namelist '${ref}/steps/namelist.atmosphere' ${opts} --steps 10 --partition '${part}' && ${Python3_EXECUTABLE} -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${ref}/steps' '${dout}' '${dout}.json' ${nv}")
  cppmpas_gpu_props(mpi_gpu_dycore_${c}_async_delay LABELS mpi)
  set_tests_properties(mpi_gpu_dycore_${c}_async_delay PROPERTIES PROCESSORS ${n} TIMEOUT 3600)
endforeach()

# the N-rank refusals of tests/mpi.cmake's mpi_err_* (phys::check_physics_supported_on_ranks, run by the same driver,
# tools/cppmpas.cpp) on cppmpas_mpi_gpu: the options verified on one rank only, refused on 4 ranks before the run
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp4-001/RGP4)
foreach(item
    "rgmyl|RGMYL|the MYNN option config_mynn_closure = 3.0|qv,qc,qr,qi,qs,qg,ni,nr"
    "rgovlx|RGOVLX|config_radt_cld_overlap = 'exponential_random'|qv,qc,qr,qi,qs,qg"
    "rgcptha|RGCPTHA|config_microp_scheme = 'mp_thompson_aerosols'|qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa"
    "rgnma|RGNMA|config_noahmp_iopt_dveg = 1|qv,qc,qr,qi,qs,qg"
    "rgxmp|RGXMP|config_microp_scheme = 'off'|qv,qc,qi")
  string(REPLACE "|" ";" item "${item}")
  list(GET item 0 name)
  list(GET item 1 case)
  list(GET item 2 text)
  list(GET item 3 scalars)
  add_test(NAME mpi_gpu_err_${name} COMMAND ${GPU} -- ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
    "physics: ${text} on 4 ranks has no verified port" sh -c
    "${MPIRUN} 4 '${MPI_GPU_EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/x_dir' --namelist '${NML}/${case}/steps/namelist.atmosphere' --scalars ${scalars} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --partition '${ref}/${MPI_RG_PART}' || exit 1")
  cppmpas_gpu_props(mpi_gpu_err_${name} FIXTURES_REQUIRED work_dir LABELS mpi)
  set_tests_properties(mpi_gpu_err_${name} PROPERTIES PROCESSORS 4)
endforeach()
# configurations cppmpas_mpi accepts on several ranks and no test here runs (check_physics_supported_on_ranks with
# gpu: RG's options on 2 and 4 ranks, RGCP's on 4 from an init file): RGKF's Kain-Fritsch on 4 ranks (RGKFP4 is a
# CPU-build run only), refused on cppmpas_mpi_gpu before the run
add_test(NAME mpi_gpu_err_rgkf_gpu COMMAND ${GPU} -- ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "physics: config_convection_scheme = 'cu_kain_fritsch' on 4 ranks of the GPU build has no verified port" sh -c
  "${MPIRUN} 4 '${MPI_GPU_EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/x_dir' --namelist '${NML}/RGKF/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --partition '${ref}/${MPI_RG_PART}' || exit 1")
cppmpas_gpu_props(mpi_gpu_err_rgkf_gpu FIXTURES_REQUIRED work_dir LABELS mpi)
set_tests_properties(mpi_gpu_err_rgkf_gpu PROPERTIES PROCESSORS 4)
