# SPDX-License-Identifier: GPL-3.0-or-later
# Multi-rank runs (CMake option CPPMPAS_MPI): cppmpas_mpi under mpiexec on 2 and 4 ranks against MPAS's own runs on as
# many ranks with the same partition (Xassemblianist/cppmpas-data mpas842-dbl-{mw,jw,sc}p{2,4}-001: MPAS's steps and
# forecast on N ranks with NCAR's graph.info.part.N of the case archive; the init on one rank, so the init file is the
# one-rank case's). Label "mpi" (and "long" for the forecast runs); PROCESSORS = the ranks.
#   mpi_dycore_run_<C>P<N>          ten steps, every step written (the references' steps/ run)
#   mpi_dycore_order_run_<C>P<N>    no step: the three init fields MPAS writes as local indices of the rank that owns
#                                   the edge / cell (advCellsForEdge, nAdvCellsForEdge, nearestRelaxationCell =
#                                   nCells+1: not reindexed on output), which only MPAS's own block numbering reproduces
#   mpi_dycore_<C>P<N>_local_order  those fields against MPAS's N-rank initdump.nc
#   mpi_dycore_<C>P<N>_mpas_compare every step file against MPAS's N-rank run, tools/mpas_compare.py and the global
#                                   attributes (history = 'mpirun -n N ./atmosphere_model')
#   mpi_dycore_<C>P<N>_vs_1rank     the values against MPAS's one-rank reference (MPAS's N-rank and one-rank runs are
#                                   identical in every value for these cases, refcompare runs in docs/REFERENCES.md);
#                                   on a difference: the first field, step and element, owned or in a halo
#                                   (tests/mpi_compare.py)
#   mpi_dycore_run_long_<C>P<N> ... the forecast run's restart and history fields at tolerance 0
if(NOT CPPMPAS_MPI)
  return()
endif()
set(MPI_EXE $<TARGET_FILE:cppmpas_mpi>)
# as the references run (cppmpas-data ci/ref.py): Open MPI's ob1 / sm transports, ranks may share cores; no binding,
# so that concurrent tests do not pile on the same cores; the shared-memory segments in /tmp (a container's /dev/shm
# is small)
set(MPI_ENV OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm OMPI_MCA_btl_sm_backing_directory=/tmp)
set(MPIRUN "'${MPIEXEC_EXECUTABLE}' --allow-run-as-root --oversubscribe --bind-to none -n")
set(MPI_INIT_MW mtn_wave_init.nc)
set(MPI_INIT_SC supercell_init.nc)
set(MPI_INIT_JW x1.40962.init.nc)
set(MPI_PART_MW mtn_wave.graph.info.part.)
set(MPI_PART_SC supercell.graph.info.part.)
set(MPI_PART_JW x1.40962.graph.info.part.)
set(MPI_STEPVARS_MW 110)
set(MPI_STEPVARS_JW 110)
set(MPI_STEPVARS_SC 132)
# the forecast run: steps, --write-at, the restart file and history records compared, the field lists
set(MPI_LONG_MW 600 300,301,600)
set(MPI_LONG_JW 193 192,193)
set(MPI_LONG_SC 601 600,601)
set(MPI_LONG_FIELDS_MW ${DYCORE_LONG_LIST})
set(MPI_LONG_FIELDS_JW ${DYCORE_LONG_LIST})
set(MPI_LONG_FIELDS_SC ${DYCORE_SC_LONG_LIST})
string(REPLACE ";" "," MPI_RESTART_LIST "${DYCORE_RESTART_FIELDS}")
string(REPLACE ";" "," MPI_OUTPUT_LIST "${DYCORE_OUTPUT_FIELDS}")
string(REPLACE ";" "," MPI_SC_RESTART_LIST "${DYCORE_SC_RESTART_FIELDS}")
string(REPLACE ";" "," MPI_SC_OUTPUT_LIST "${DYCORE_SC_OUTPUT_FIELDS}")
# (state file, reference file, record, fields) per compared file of the forecast run
set(MPI_FILES_MW "state.0000-01-01_00.30.06.nc|restart.0000-01-01_00.30.06.nc|0|${MPI_RESTART_LIST}"
  "state.0000-01-01_00.30.00.nc|output.nc|1|${MPI_OUTPUT_LIST}" "state.0000-01-01_01.00.00.nc|output.nc|2|${MPI_OUTPUT_LIST}")
set(MPI_FILES_JW "state.0000-01-02_00.07.30.nc|restart.0000-01-02_00.07.30.nc|0|${MPI_RESTART_LIST}"
  "state.0000-01-02_00.00.00.nc|output.nc|1|${MPI_OUTPUT_LIST}")
set(MPI_FILES_SC "state.0000-01-01_00.30.03.nc|restart.0000-01-01_00.30.03.nc|0|${MPI_SC_RESTART_LIST}"
  "state.0000-01-01_00.30.00.nc|output.nc|1|${MPI_SC_OUTPUT_LIST}")

foreach(case MW JW SC)
  string(TOLOWER ${case} lc)
  foreach(n 2 4)
    set(id ${case}P${n})
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}p${n}-001/${id})
    set(init ${ref}/init/${MPI_INIT_${case}})
    set(part ${ref}/package/${MPI_PART_${case}}${n})
    set(out ${W}/mpi_dycore_${id})
    add_test(NAME mpi_dycore_run_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
      "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${init}' '${out}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --steps 10 --partition '${part}'")
    set_tests_properties(mpi_dycore_run_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_${id} LABELS mpi PROCESSORS ${n}
      TIMEOUT 1800)
    add_test(NAME mpi_dycore_${id}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
      ${ref}/steps ${out} ${W}/mpi_dycore_${id}_compare.json ${MPI_STEPVARS_${case}})
    add_test(NAME mpi_dycore_${id}_vs_1rank COMMAND ${PY} ${T}/mpi_compare.py ${REF_${case}}/steps ${out} ${part}
      ${init} step.*.nc ${MPI_STEPVARS_${case}})
    set_tests_properties(mpi_dycore_${id}_mpas_compare mpi_dycore_${id}_vs_1rank PROPERTIES
      FIXTURES_REQUIRED mpi_dycore_${id} LABELS mpi)
    set(oout ${W}/mpi_dycore_order_${id})
    add_test(NAME mpi_dycore_order_run_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
      "rm -rf '${oout}' && mkdir -p '${oout}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${init}' '${oout}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --steps 0 --every 0 --write-at 0 --write-fields advCellsForEdge,nAdvCellsForEdge,nearestRelaxationCell --partition '${part}'")
    set_tests_properties(mpi_dycore_order_run_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_order_${id} LABELS mpi
      PROCESSORS ${n} TIMEOUT 1800)
    add_test(NAME mpi_dycore_${id}_local_order COMMAND ${PY} ${T}/compare_arrays.py ${ref}/steps/initdump.nc
      ${oout}/state.0000-01-01_00.00.00.nc advCellsForEdge,nAdvCellsForEdge,nearestRelaxationCell)
    set_tests_properties(mpi_dycore_${id}_local_order PROPERTIES FIXTURES_REQUIRED mpi_dycore_order_${id} LABELS mpi)

    list(GET MPI_LONG_${case} 0 steps)
    list(GET MPI_LONG_${case} 1 write_at)
    set(lout ${W}/mpi_dycore_long_${id})
    add_test(NAME mpi_dycore_run_long_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
      "rm -rf '${lout}' && mkdir -p '${lout}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${init}' '${lout}' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${SCAL_${case}} --steps ${steps} --every 0 --write-at ${write_at} --write-fields ${MPI_LONG_FIELDS_${case}} --partition '${part}'")
    set_tests_properties(mpi_dycore_run_long_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_long_${id} LABELS "mpi;long"
      PROCESSORS ${n} TIMEOUT 7200)
    foreach(item IN LISTS MPI_FILES_${case})
      string(REPLACE "|" ";" item "${item}")
      list(GET item 0 state)
      list(GET item 1 reffile)
      list(GET item 2 record)
      list(GET item 3 fields)
      string(REGEX REPLACE "^state\\.(.*)\\.nc$" "\\1" stamp "${state}")
      add_test(NAME mpi_dycore_long_${id}_${stamp} COMMAND ${PY} ${T}/compare_arrays.py ${ref}/forecast/${reffile}
        ${lout}/${state} ${fields} --record ${record})
      set_tests_properties(mpi_dycore_long_${id}_${stamp} PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_${id}
        LABELS "mpi;long")
    endforeach()
  endforeach()
endforeach()

# the paths not ported on several ranks are refused before anything is written (2 ranks, MW's partition)
set(MPI_REF_MWP2 ${CPPMPAS_REFS_DIR}/mpas842-dbl-mwp2-001/MWP2)
# (an error ends every rank through MPI_Abort; mpiexec's status is then any non-zero value: 1 here)
function(cppmpas_mpi_error_test name text)
  string(REPLACE ";" "' '" args "${ARGN}")
  add_test(NAME mpi_err_${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py "${text}"
    sh -c "${MPIRUN} 2 '${MPI_EXE}' '${args}' || exit 1")
  set_tests_properties(mpi_err_${name} PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)
endfunction()
cppmpas_mpi_error_test(restart "a restart (config_do_restart = true) is not ported on several ranks" run ${RST_MW}
  ${W}/x_dir --namelist ${NML_RST_MW} --steps 1 --partition ${MPI_REF_MWP2}/package/mtn_wave.graph.info.part.2)
cppmpas_mpi_error_test(no_partition "--partition FILE (config_block_decomp_file_prefix + 2) is required" run
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc ${W}/x_dir --namelist ${MPI_REF_MWP2}/steps/namelist.atmosphere --steps 1)
cppmpas_mpi_error_test(partition_name "reads mtn_wave.graph.info.part.2 (config_block_decomp_file_prefix + N)" run
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc ${W}/x_dir --namelist ${MPI_REF_MWP2}/steps/namelist.atmosphere --steps 1
  --partition ${CPPMPAS_REFS_DIR}/mpas842-dbl-mwp4-001/MWP4/package/mtn_wave.graph.info.part.4)
cppmpas_mpi_error_test(command "cppmpas info on 2 ranks: only run is ported on several ranks" info
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc)
