# SPDX-License-Identifier: GPL-3.0-or-later
# The column work budget (core/column_work.hpp column_store_for, core/gpu_budget.hpp): the kernels with the largest
# local-memory frames (WSM6 and its reflectivity, YSU, the GWDO, the scalar transport, the convective diagnostics)
# keep their arrays in the column work buffer when several ranks share a device, or under CPPMPAS_COLUMN_BUDGET_MIB,
# which also caps the buffer, so the columns of a launch go in chunks of what it holds. A chunk changes no value: every
# run below is compared with MPAS's own run at tolerance 0, and tests/check_column_budget.py reads each rank's report
# (the buffer within the budget, launches chunked; on the GPU, the stack reservation at most 16384 bytes per thread).
#   unit_gpu_budget                 core/gpu_budget.hpp: ranks per device, shares, buffer sizes, cache limit, stack check
#   dycore_RG_budget                RG's forecast with --streams (5 files, 702 variables), one rank, budget 4 MiB (CPU:
#                                   the host buffer of the same launches)
#   gpu_dycore_RG_budget            the same on the GPU
#   mpi_dycore_RGP4_budget          RGP4's forecast with --streams on 4 ranks against mpas842-dbl-rgp4-001 (cppmpas_mpi)
#   mpi_gpu_dycore_RGP4_budget      the same with cppmpas_mpi_gpu: 4 ranks on one device, each with a 4 MiB buffer
#   mpi_gpu_dycore_RGP4_report      two steps of RGP4 on 4 ranks without a budget: the buffer storage, the stack
add_executable(test_gpu_budget test_gpu_budget.cpp)
target_link_libraries(test_gpu_budget PRIVATE cppmpas)
add_test(NAME unit_gpu_budget COMMAND test_gpu_budget)

set(BUDGET_MIB 4)
set(BUDGET_RG_ARGS --streams '${REF_RG}/forecast/streams.atmosphere' --scalars qv,qc,qr,qi,qs,qg --every 0 --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}')
string(REPLACE ";" " " BUDGET_RG_ARGS "${BUDGET_RG_ARGS}")
# RG's forecast under the budget, then every stream file against the reference and the report
set(_d ${W}/dycore_RG_budget)
add_test(NAME dycore_RG_budget COMMAND ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_BUDGET_MIB=${BUDGET_MIB} sh -c
  "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${_d}' --namelist '${REF_RG}/forecast/namelist.atmosphere' ${BUDGET_RG_ARGS} > '${_d}/run.log' 2>&1 || { tail -40 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/streams_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RG}/forecast' '${_d}' '${_d}.json' 5 702 && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 1 --budget-mib ${BUDGET_MIB}")
set_tests_properties(dycore_RG_budget PROPERTIES TIMEOUT 1800)
set(_d ${W}/gpu_dycore_RG_budget)
add_test(NAME gpu_dycore_RG_budget COMMAND ${GPU} --clean ${_d} -- ${CMAKE_COMMAND} -E env CPPMPAS_COLUMN_BUDGET_MIB=${BUDGET_MIB} sh -c
  "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { '${GEXE}' run '${REF_RG}/init/x1.10242.init.nc' '${_d}' --namelist '${REF_RG}/forecast/namelist.atmosphere' ${BUDGET_RG_ARGS} > '${_d}/run.log' 2>&1 || { tail -40 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/streams_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${REF_RG}/forecast' '${_d}' '${_d}.json' 5 702 && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 1 --budget-mib ${BUDGET_MIB} --max-stack 16384")
cppmpas_gpu_props(gpu_dycore_RG_budget)
set_tests_properties(gpu_dycore_RG_budget PROPERTIES TIMEOUT 1800)

if(NOT CPPMPAS_MPI)
  return()
endif()
set(_ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp4-001/RGP4)
set(_part ${_ref}/package/x1.10242.graph.info.part.4)
set(_args '${_ref}/init/x1.10242.init.nc' '<OUT>' --namelist '${_ref}/forecast/namelist.atmosphere' --streams '${_ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${_part}')
string(REPLACE ";" " " _args "${_args}")
foreach(kind cpu gpu)
  if(kind STREQUAL "cpu")
    set(name mpi_dycore_RGP4_budget)
    set(exe ${MPI_EXE})
    set(stack "")
  else()
    set(name mpi_gpu_dycore_RGP4_budget)
    set(exe ${MPI_GPU_EXE})
    set(stack "--max-stack 16384")
  endif()
  set(_d ${W}/${name})
  string(REPLACE "<OUT>" "${_d}" args "${_args}")
  set(sh "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { ${MPIRUN} 4 '${exe}' run ${args} > '${_d}/run.log' 2>&1 || { tail -60 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/streams_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${_ref}/forecast' '${_d}' '${_d}.json' 5 702 && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 4 --budget-mib ${BUDGET_MIB} ${stack}")
  if(kind STREQUAL "cpu")
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} CPPMPAS_COLUMN_BUDGET_MIB=${BUDGET_MIB} sh -c "${sh}")
    set_tests_properties(${name} PROPERTIES LABELS mpi)
  else()
    add_test(NAME ${name} COMMAND ${GPU} --clean ${_d} -- ${CMAKE_COMMAND} -E env ${MPI_ENV}
      CPPMPAS_COLUMN_BUDGET_MIB=${BUDGET_MIB} sh -c "${sh}")
    cppmpas_gpu_props(${name} LABELS mpi)
  endif()
  set_tests_properties(${name} PROPERTIES PROCESSORS 4 TIMEOUT 3600)
endforeach()

# 4 ranks on one device without a budget: two steps of RGP4 (WSM6, YSU, the GWDO and the scalar transport run in
# every step), then every rank must report the buffer storage and a stack reservation of at most 16384 bytes per
# thread (with their local arrays these kernels would reserve up to 49216 bytes for every resident thread in each rank:
# 10382 MiB per rank on an A100, more than 4 ranks' shares of its 40 GB)
if(CPPMPAS_ENABLE_CUDA)
  set(_d ${W}/mpi_gpu_dycore_RGP4_report)
  string(REPLACE "<OUT>" "${_d}" args "'${_ref}/init/x1.10242.init.nc' '<OUT>' --namelist '${_ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 2 --every 0 --partition '${_part}'")
  add_test(NAME mpi_gpu_dycore_RGP4_report COMMAND ${GPU} --clean ${_d} -- ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "set -e; rm -rf '${_d}' && mkdir -p '${_d}' && { ${MPIRUN} 4 '${MPI_GPU_EXE}' run ${args} > '${_d}/run.log' 2>&1 || { tail -60 '${_d}/run.log'; exit 1; }; } && ${Python3_EXECUTABLE} -I '${T}/check_column_budget.py' '${_d}/run.log' --ranks 4 --budget-mib 0 --max-stack 16384")
  cppmpas_gpu_props(mpi_gpu_dycore_RGP4_report LABELS mpi)
  set_tests_properties(mpi_gpu_dycore_RGP4_report PROPERTIES PROCESSORS 4 TIMEOUT 1800)
endif()
