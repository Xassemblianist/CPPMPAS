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
cppmpas_mpi_error_test(no_partition "--partition FILE (config_block_decomp_file_prefix + 2) is required" run
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc ${W}/x_dir --namelist ${MPI_REF_MWP2}/steps/namelist.atmosphere --steps 1)
cppmpas_mpi_error_test(partition_name "reads mtn_wave.graph.info.part.2 (config_block_decomp_file_prefix + N)" run
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc ${W}/x_dir --namelist ${MPI_REF_MWP2}/steps/namelist.atmosphere --steps 1
  --partition ${CPPMPAS_REFS_DIR}/mpas842-dbl-mwp4-001/MWP4/package/mtn_wave.graph.info.part.4)
cppmpas_mpi_error_test(command "cppmpas info on 2 ranks: only run is ported on several ranks" info
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc)

# RG, the mesoscale_reference physics, on 2 and 4 ranks (mpas842-dbl-rgp{2,4}-001: RG's steps and forecast on N ranks,
# cppmpas-data rg_partition's longitude sectors of x1.10242, the init on one rank). MPAS's N-rank values differ from
# its one-rank run's (docs/STATUS.md: the libmvec tail at the last owned cell of a rank that owns an odd number of
# cells), so the runs are compared with MPAS's own N-rank references only:
#   mpi_dycore_run_RGP<N>            ten steps, every step written
#   mpi_dycore_RGP<N>_mpas_compare   every step file against the reference's (tools/mpas_compare.py, 165 variables)
#   mpi_dycore_run_RGP<N>_streams    the forecast run with --streams (history every 1 h, diagnostics every 3 h, the
#                                    checkpoint at 01:10 written from the ranks' owned elements)
#   mpi_dycore_RGP<N>_streams_<file> / _all  every file, variable and attribute, and restart_timestamp
set(MPI_RG_STREAM_FILES diag.2026-10-12_00.00.00 history.2026-10-12_00.00.00 history.2026-10-12_01.00.00
  history.2026-10-12_02.00.00 restart.2026-10-12_01.10.00)
set(MPI_RG_ARGS --scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}')
string(REPLACE ";" " " MPI_RG_ARGS "${MPI_RG_ARGS}")
foreach(n 2 4)
  set(id RGP${n})
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp${n}-001/${id})
  set(part ${ref}/package/x1.10242.graph.info.part.${n})
  set(out ${W}/mpi_dycore_${id})
  add_test(NAME mpi_dycore_run_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${out}' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 10 --partition '${part}'")
  set_tests_properties(mpi_dycore_run_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_${id} LABELS mpi PROCESSORS ${n}
    TIMEOUT 1800)
  add_test(NAME mpi_dycore_${id}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${out} ${W}/mpi_dycore_${id}_compare.json 165)
  set_tests_properties(mpi_dycore_${id}_mpas_compare PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id} LABELS mpi)
  set(sout ${W}/mpi_dycore_${id}_streams)
  add_test(NAME mpi_dycore_run_${id}_streams COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${sout}' && mkdir -p '${sout}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${sout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}'")
  set_tests_properties(mpi_dycore_run_${id}_streams PROPERTIES FIXTURES_SETUP mpi_dycore_${id}_streams LABELS mpi
    PROCESSORS ${n} TIMEOUT 1800)
  foreach(file IN LISTS MPI_RG_STREAM_FILES)
    add_test(NAME mpi_dycore_${id}_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast/${file}.nc
      ${sout}/${file}.nc)
    set_tests_properties(mpi_dycore_${id}_streams_${file} PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id}_streams
      LABELS mpi)
  endforeach()
  add_test(NAME mpi_dycore_${id}_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${sout} ${W}/mpi_dycore_${id}_streams.json 5 702)
  set_tests_properties(mpi_dycore_${id}_streams_all PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id}_streams LABELS mpi)
endforeach()

# RG24 and RGR24 on 2 and 4 ranks (label long; mpas842-dbl-rgr24p{2,4}-001: RG24's 24 h forecast and the restart from
# its 12:10 checkpoint, both on N ranks): the forecast from the init file with --streams (history and diagnostics every
# 3 h, the checkpoint at 12:10), every file against the reference's forecast/; the restart run on N ranks from the
# reference's 12:10 checkpoint (written by MPAS on N ranks; read as MPAS's restart stream reads it: every element of
# the block, halos included, from its global record) to 24:00, every file against the reference's restart/
set(MPI_RG24_STAMPS 2026-10-12_00.00.00 2026-10-12_03.00.00 2026-10-12_06.00.00 2026-10-12_09.00.00
  2026-10-12_12.00.00 2026-10-12_15.00.00 2026-10-12_18.00.00 2026-10-12_21.00.00 2026-10-13_00.00.00)
set(MPI_RG24_FILES restart.2026-10-12_12.10.00)
foreach(stamp IN LISTS MPI_RG24_STAMPS)
  list(APPEND MPI_RG24_FILES history.${stamp} diag.${stamp})
endforeach()
set(MPI_RGR24_FILES diag.2026-10-12_15.10.00 diag.2026-10-12_18.10.00 diag.2026-10-12_21.10.00
  history.2026-10-12_15.10.00 history.2026-10-12_18.10.00 history.2026-10-12_21.10.00 restart.2026-10-13_00.00.00)
foreach(n 2 4)
  set(id RGR24P${n})
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgr24p${n}-001/${id})
  set(part ${ref}/package/x1.10242.graph.info.part.${n})
  set(fout ${W}/mpi_dycore_long_RG24P${n})
  add_test(NAME mpi_dycore_run_long_RG24P${n} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${fout}' && mkdir -p '${fout}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${fout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}'")
  set_tests_properties(mpi_dycore_run_long_RG24P${n} PROPERTIES FIXTURES_SETUP mpi_dycore_long_RG24P${n}
    LABELS "mpi;long" PROCESSORS ${n} TIMEOUT 7200)
  foreach(file IN LISTS MPI_RG24_FILES)
    add_test(NAME mpi_dycore_RG24P${n}_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast/${file}.nc
      ${fout}/${file}.nc)
    set_tests_properties(mpi_dycore_RG24P${n}_${file} PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_RG24P${n}
      LABELS "mpi;long")
  endforeach()
  add_test(NAME mpi_dycore_RG24P${n}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/forecast ${fout} ${W}/mpi_dycore_long_RG24P${n}.json 19 2168)
  set_tests_properties(mpi_dycore_RG24P${n}_all PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_RG24P${n}
    LABELS "mpi;long")
  set(rout ${W}/mpi_dycore_long_${id})
  add_test(NAME mpi_dycore_run_long_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${rout}' && mkdir -p '${rout}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${ref}/forecast/restart.2026-10-12_12.10.00.nc' '${rout}' --namelist '${ref}/restart/namelist.atmosphere' --streams '${ref}/restart/streams.atmosphere' ${MPI_RG_ARGS} --every 0 --partition '${part}'")
  set_tests_properties(mpi_dycore_run_long_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_long_${id} LABELS "mpi;long"
    PROCESSORS ${n} TIMEOUT 3600)
  foreach(file IN LISTS MPI_RGR24_FILES)
    add_test(NAME mpi_dycore_${id}_restart_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE} ${ref}/restart/${file}.nc
      ${rout}/${file}.nc)
    set_tests_properties(mpi_dycore_${id}_restart_${file} PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_${id}
      LABELS "mpi;long")
  endforeach()
  add_test(NAME mpi_dycore_${id}_restart_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/restart ${rout} ${W}/mpi_dycore_long_${id}.json 7 920)
  set_tests_properties(mpi_dycore_${id}_restart_all PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_${id}
    LABELS "mpi;long")
endforeach()

# RGCP, the convection_permitting physics (Thompson, Grell-Freitas, MYNN), on 4 ranks (mpas842-dbl-rgcpp4-001: RGCP's
# steps and forecast on 4 ranks, its Thompson tables built on one rank): the steps (187 variables) and the forecast
# with --streams (5 files, 749 variables), as RGP<N>'s
set(MPI_RGCP_ARGS --scalars qv,qc,qr,qi,qs,qg,ni,nr --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}')
string(REPLACE ";" " " MPI_RGCP_ARGS "${MPI_RGCP_ARGS}")
set(id RGCPP4)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpp4-001/${id})
set(part ${ref}/package/x1.10242.graph.info.part.4)
set(out ${W}/mpi_dycore_${id})
add_test(NAME mpi_dycore_run_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${out}' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RGCP_ARGS} --thompson '${ref}/tables' --steps 10 --partition '${part}'")
set_tests_properties(mpi_dycore_run_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_${id} LABELS mpi PROCESSORS 4
  TIMEOUT 1800)
add_test(NAME mpi_dycore_${id}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${ref}/steps ${out} ${W}/mpi_dycore_${id}_compare.json 187)
set_tests_properties(mpi_dycore_${id}_mpas_compare PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id} LABELS mpi)
set(sout ${W}/mpi_dycore_${id}_streams)
add_test(NAME mpi_dycore_run_${id}_streams COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${sout}' && mkdir -p '${sout}' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${sout}' --namelist '${ref}/forecast/namelist.atmosphere' --streams '${ref}/forecast/streams.atmosphere' ${MPI_RGCP_ARGS} --thompson '${ref}/tables' --every 0 --partition '${part}'")
set_tests_properties(mpi_dycore_run_${id}_streams PROPERTIES FIXTURES_SETUP mpi_dycore_${id}_streams LABELS mpi
  PROCESSORS 4 TIMEOUT 1800)
foreach(file IN LISTS MPI_RG_STREAM_FILES)
  add_test(NAME mpi_dycore_${id}_streams_${file} COMMAND ${PY} ${CPPMPAS_MPAS_COMPARE} ${ref}/forecast/${file}.nc
    ${sout}/${file}.nc)
  set_tests_properties(mpi_dycore_${id}_streams_${file} PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id}_streams
    LABELS mpi)
endforeach()
add_test(NAME mpi_dycore_${id}_streams_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
  ${ref}/forecast ${sout} ${W}/mpi_dycore_${id}_streams.json 5 749)
set_tests_properties(mpi_dycore_${id}_streams_all PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id}_streams LABELS mpi)

# the dycore's --streams on several ranks: refused as on one rank (no verified port of the streams without the physics
# suite)
set(MPI_REF_RGP2 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp2-001/RGP2)
cppmpas_mpi_error_test(streams_dycore "only the physics suite's runs have a verified port of the streams" run
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc ${W}/x_dir --namelist ${MPI_REF_MWP2}/forecast/namelist.atmosphere --streams
  ${MPI_REF_MWP2}/forecast/streams.atmosphere --partition ${MPI_REF_MWP2}/package/mtn_wave.graph.info.part.2)

# a rank with fewer than 18 owned cells and the physics suite (tools/cppmpas.cpp run): RG's init on 2 ranks with a
# partition file that gives rank 0 the first 10 cells and rank 1 the others
add_test(NAME mpi_err_tiny_rank COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "a rank with fewer than 18 owned cells has no verified port with the physics suite" sh -c
  "d='${W}/mpi_err_tiny_rank' && rm -rf \"$d\" && mkdir -p \"$d/out\" && awk 'BEGIN { for (i = 1; i <= 10242; ++i) print (i <= 10 ? 0 : 1) }' > \"$d/x1.10242.graph.info.part.2\" && ${MPIRUN} 2 '${MPI_EXE}' run '${MPI_REF_RGP2}/init/x1.10242.init.nc' \"$d/out\" --namelist '${MPI_REF_RGP2}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 1 --every 0 --partition \"$d/x1.10242.graph.info.part.2\" || exit 1")
set_tests_properties(mpi_err_tiny_rank PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)

# a namelist missing on rank 1 (each rank in its own directory, the namelist named relative to it): refused as an
# input MPAS reads on rank 0 only, before any rank reads it (tools/cppmpas.cpp run, par::check_same_on_ranks)
add_test(NAME mpi_err_namelist_rank_local COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "the namelist namelist.atmosphere is missing on some ranks or differs between them" sh -c
  "d='${W}/mpi_err_namelist_rank_local' && rm -rf \"$d\" && mkdir -p \"$d/d0\" \"$d/d1\" \"$d/out\" && cp '${MPI_REF_RGP2}/steps/namelist.atmosphere' \"$d/d0/\" && ${MPIRUN} 2 sh -c \"cd '$d/d'\\$OMPI_COMM_WORLD_RANK && exec '${MPI_EXE}' run '${MPI_REF_RGP2}/init/x1.10242.init.nc' '$d/out' --namelist namelist.atmosphere ${MPI_RG_ARGS} --steps 1 --every 0 --partition '${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2'\" || exit 1")
set_tests_properties(mpi_err_namelist_rank_local PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)

# physics_compatibility_check on several ranks (mpas_atmphys_control.F:459-533): var2d's maximum over the ranks
# (mpas_dmpar_max_real, :498). RG's init with var2d = 0 on the cells of block 1 (tests/mpi_var2d.py): MPAS runs it, as
# block 0 holds var2d > 0; the start (no step) must pass on both ranks.
set(MPI_VAR2D ${W}/mpi_var2d)
add_test(NAME mpi_physics_check_var2d COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${MPI_VAR2D}' && mkdir -p '${MPI_VAR2D}/out' && ${Python3_EXECUTABLE} -I '${T}/mpi_var2d.py' '${MPI_REF_RGP2}/init/x1.10242.init.nc' '${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2' 1 '${MPI_VAR2D}/x1.10242.init.nc' && ${MPIRUN} 2 '${MPI_EXE}' run '${MPI_VAR2D}/x1.10242.init.nc' '${MPI_VAR2D}/out' --namelist '${MPI_REF_RGP2}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 0 --every 0 --partition '${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2'")
set_tests_properties(mpi_physics_check_var2d PROPERTIES LABELS mpi PROCESSORS 2 TIMEOUT 600)

# CAM's mxaerl on several ranks (aerosol_init, mpas_atmphys_camrad_init.F:470-482): the maximum over the ranks of each
# rank's own maximum (mpas_dmpar_max_int, :480). RG's init with rho_base * 0.85 above level 1 on the cells of block 1
# (tests/mpi_mxaerl.py: their pressure_base is below 9.e04 there), RGCAM's steps namelist, the start on 4 ranks (no
# step; RGCAM's N-rank reference is RGCAMP4): block 1's own maximum is smaller than block 0's, and every rank limits
# the aerosol to the maximum over the ranks
set(MPI_MXAERL ${W}/mpi_mxaerl)
set(MPI_REF_RGP4 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp4-001/RGP4)
add_test(NAME mpi_physics_cam_mxaerl COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${MPI_MXAERL}' && mkdir -p '${MPI_MXAERL}/out' && ${Python3_EXECUTABLE} -I '${T}/mpi_mxaerl.py' prepare '${MPI_REF_RGP4}/init/x1.10242.init.nc' '${MPI_REF_RGP4}/package/x1.10242.graph.info.part.4' 1 '${MPI_MXAERL}/x1.10242.init.nc' && ${MPIRUN} 4 '${MPI_EXE}' run '${MPI_MXAERL}/x1.10242.init.nc' '${MPI_MXAERL}/out' --namelist '${CMAKE_SOURCE_DIR}/tests/namelists/RGCAM/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 0 --every 0 --partition '${MPI_REF_RGP4}/package/x1.10242.graph.info.part.4' > '${MPI_MXAERL}/run.log' 2>&1 && ${Python3_EXECUTABLE} -I '${T}/mpi_mxaerl.py' check '${MPI_MXAERL}/run.log' 4")
set_tests_properties(mpi_physics_cam_mxaerl PROPERTIES LABELS mpi PROCESSORS 4 TIMEOUT 600)

# Phase 3 (label mpi; the forecast and restart runs also long): MPAS's own runs on 4 ranks (cppmpas-data
# PARALLEL_CASES, rg_partition's longitude sectors; the init, lbc, iau and tables phases on one rank) of
#   RGCPRP4  RGCP24's 24 h forecast and the convection_permitting restart from its 12:10 checkpoint to 24:00 (MYNN,
#            Thompson and Grell-Freitas state through the checkpoint MPAS wrote on 4 ranks)
#   RGLP4    the limited-area RGL's steps 0-10 (and the local indices of nearestRelaxationCell); RGLRP4: RGLR's 24 h
#            forecast and its restart from 09:00 (the lbc_in records read per block element, the zones on owned cells)
#   RGCAMP4, RGOMLP4, RGIAUP4  the single changes' steps, forecast and restart run
#   RGSNDP4  RGSND's 24 h forecast and the soundings (each written by the rank whose block search ends on an owned cell)
# every file and variable against the reference's (tools/mpas_compare.py through streams_compare.py, and
# restart_timestamp); the steps with dycore_compare.py.
# cppmpas_mpi_steps(<id> <ref> <part> <ranks> <nvars> <opts...>): ten steps from the reference's init, every step file
function(cppmpas_mpi_steps id ref init part n nvars)
  string(REPLACE ";" " " opts "${ARGN}")
  set(out ${W}/mpi_dycore_${id})
  add_test(NAME mpi_dycore_run_${id} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${init}' '${out}' --namelist '${ref}/steps/namelist.atmosphere' ${opts} --steps 10 --partition '${part}'")
  set_tests_properties(mpi_dycore_run_${id} PROPERTIES FIXTURES_SETUP mpi_dycore_${id} LABELS mpi PROCESSORS ${n}
    TIMEOUT 1800)
  add_test(NAME mpi_dycore_${id}_mpas_compare COMMAND ${PY} ${T}/dycore_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/steps ${out} ${W}/mpi_dycore_${id}_compare.json ${nvars})
  set_tests_properties(mpi_dycore_${id}_mpas_compare PROPERTIES FIXTURES_REQUIRED mpi_dycore_${id} LABELS mpi)
endfunction()
# cppmpas_mpi_streams(<name> <ref> <input> <dir> <part> <ranks> <files> <variables> <opts...>): a run with the
# reference's <dir>/ namelist and streams from <input>, every file of <dir>/ (label long)
function(cppmpas_mpi_streams name ref input dir part n nfiles nvars)
  string(REPLACE ";" " " opts "${ARGN}")
  set(out ${W}/mpi_dycore_long_${name})
  add_test(NAME mpi_dycore_run_long_${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${input}' '${out}' --namelist '${ref}/${dir}/namelist.atmosphere' --streams '${ref}/${dir}/streams.atmosphere' ${opts} --every 0 --partition '${part}'")
  set_tests_properties(mpi_dycore_run_long_${name} PROPERTIES FIXTURES_SETUP mpi_dycore_long_${name}
    LABELS "mpi;long" PROCESSORS ${n} TIMEOUT 7200)
  add_test(NAME mpi_dycore_${name}_all COMMAND ${PY} ${T}/streams_compare.py ${CPPMPAS_MPAS_COMPARE}
    ${ref}/${dir} ${out} ${W}/mpi_dycore_long_${name}.json ${nfiles} ${nvars})
  set_tests_properties(mpi_dycore_${name}_all PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_${name} LABELS "mpi;long")
endfunction()
set(MPI_RG_INIT x1.10242.init.nc)
set(MPI_RG_PART package/x1.10242.graph.info.part.4)

# RGCP24 / RGCPR on 4 ranks
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcprp4-001/RGCPRP4)
cppmpas_mpi_streams(RGCP24P4 ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${ref}/${MPI_RG_PART} 4 19 2227 ${MPI_RGCP_ARGS}
  --thompson '${ref}/tables')
cppmpas_mpi_streams(RGCPRP4 ${ref} ${ref}/forecast/restart.2026-10-12_12.10.00.nc restart ${ref}/${MPI_RG_PART} 4 7 967
  ${MPI_RGCP_ARGS} --thompson '${ref}/tables')

# RGL / RGLR on 4 ranks (the lbc_in files of the reference's lbc phase, --lbc-dir)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rglp4-001/RGLP4)
set(part ${ref}/package/rgl.graph.info.part.4)
cppmpas_mpi_steps(RGLP4 ${ref} ${ref}/init/rgl.init.nc ${part} 4 165 ${MPI_RG_ARGS}
  --lbc-streams '${ref}/steps/streams.atmosphere' --lbc-dir '${ref}/lbc')
set(oout ${W}/mpi_dycore_order_RGLP4)
add_test(NAME mpi_dycore_order_run_RGLP4 COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${oout}' && mkdir -p '${oout}' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/rgl.init.nc' '${oout}' --namelist '${ref}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --lbc-streams '${ref}/steps/streams.atmosphere' --lbc-dir '${ref}/lbc' --steps 0 --every 0 --write-at 0 --write-fields advCellsForEdge,nAdvCellsForEdge,nearestRelaxationCell --partition '${part}'")
set_tests_properties(mpi_dycore_order_run_RGLP4 PROPERTIES FIXTURES_SETUP mpi_dycore_order_RGLP4 LABELS mpi
  PROCESSORS 4 TIMEOUT 1800)
add_test(NAME mpi_dycore_RGLP4_local_order COMMAND ${PY} ${T}/compare_arrays.py ${ref}/steps/initdump.nc
  ${oout}/state.2026-10-12_00.00.00.nc advCellsForEdge,nAdvCellsForEdge,nearestRelaxationCell)
set_tests_properties(mpi_dycore_RGLP4_local_order PROPERTIES FIXTURES_REQUIRED mpi_dycore_order_RGLP4 LABELS mpi)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rglrp4-001/RGLRP4)
set(part ${ref}/package/rgl.graph.info.part.4)
cppmpas_mpi_streams(RGLRP4_forecast ${ref} ${ref}/init/rgl.init.nc forecast ${part} 4 16 2068 ${MPI_RG_ARGS}
  --lbc-dir '${ref}/lbc')
cppmpas_mpi_streams(RGLRP4_restart ${ref} ${ref}/forecast/restart.2026-10-12_09.00.00.nc restart ${part} 4 11 1336
  ${MPI_RG_ARGS} --lbc-dir '${ref}/lbc')

# RGCAM, RGOML on 4 ranks
foreach(c RGCAM RGOML)
  string(TOLOWER ${c} lc)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}p4-001/${c}P4)
  if(c STREQUAL "RGCAM")
    set(fr 20 2464 restart.2026-10-12_12.00.00 9 1128)
  else()
    set(fr 19 2168 restart.2026-10-12_12.10.00 7 920)
  endif()
  list(GET fr 0 ff)
  list(GET fr 1 fv)
  list(GET fr 2 rst)
  list(GET fr 3 rf)
  list(GET fr 4 rv)
  cppmpas_mpi_steps(${c}P4 ${ref} ${ref}/init/${MPI_RG_INIT} ${ref}/${MPI_RG_PART} 4 165 ${MPI_RG_ARGS})
  cppmpas_mpi_streams(${c}P4_forecast ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${ref}/${MPI_RG_PART} 4 ${ff} ${fv}
    ${MPI_RG_ARGS})
  cppmpas_mpi_streams(${c}P4_restart ${ref} ${ref}/forecast/${rst}.nc restart ${ref}/${MPI_RG_PART} 4 ${rf} ${rv}
    ${MPI_RG_ARGS})
endforeach()

# RGIAU on 4 ranks: the increment file of the reference's iau phase linked under the names the runs read (the start
# time and the restart time 03:10), as iau_links_RGIAU
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgiaup4-001/RGIAUP4)
set(links ${W}/iau_RGIAUP4)
add_test(NAME mpi_iau_links_RGIAUP4 COMMAND ${CMAKE_COMMAND} -E env sh -c
  "rm -rf '${links}' && mkdir -p '${links}' && test -f '${ref}/iau/${RGIAU_AMB}' && ln -s '${ref}/iau/${RGIAU_AMB}' '${links}/${RGIAU_AMB}' && ln -s '${ref}/iau/${RGIAU_AMB}' '${links}/x1.10242.AmB.2026-10-12_03.10.00.nc'")
set_tests_properties(mpi_iau_links_RGIAUP4 PROPERTIES FIXTURES_SETUP iau_RGIAUP4 FIXTURES_REQUIRED work_dir LABELS mpi)
cppmpas_mpi_steps(RGIAUP4 ${ref} ${ref}/init/${MPI_RG_INIT} ${ref}/${MPI_RG_PART} 4 165 ${MPI_RG_ARGS}
  --iau-streams '${ref}/steps/streams.atmosphere' --iau-dir '${links}')
cppmpas_mpi_streams(RGIAUP4_forecast ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${ref}/${MPI_RG_PART} 4 13
  ${RGIAU_FORECAST_VARS} ${MPI_RG_ARGS} --iau-dir '${links}')
cppmpas_mpi_streams(RGIAUP4_restart ${ref} ${ref}/forecast/restart.2026-10-12_03.10.00.nc restart ${ref}/${MPI_RG_PART}
  4 5 ${RGIAU_RESTART_VARS} ${MPI_RG_ARGS} --iau-dir '${links}')
set_tests_properties(mpi_dycore_run_RGIAUP4 mpi_dycore_run_long_RGIAUP4_forecast mpi_dycore_run_long_RGIAUP4_restart
  PROPERTIES FIXTURES_REQUIRED iau_RGIAUP4)

# RGSND on 4 ranks: the forecast's 19 files and the 275 sounding files byte for byte
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgsndp4-001/RGSNDP4)
cppmpas_mpi_streams(RGSNDP4 ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${ref}/${MPI_RG_PART} 4 19 2168 ${MPI_RG_ARGS})
add_test(NAME mpi_dycore_RGSNDP4_soundings COMMAND ${PY} ${T}/compare_soundings.py ${ref}/forecast
  ${W}/mpi_dycore_long_RGSNDP4 275)
set_tests_properties(mpi_dycore_RGSNDP4_soundings PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_RGSNDP4
  LABELS "mpi;long")

# Phase 4 (label mpi; the forecast and restart runs also long): MPAS's own runs on 4 ranks (cppmpas-data
# PARALLEL_CASES; the init, sfc and tables phases on one rank) of
#   RGKFP4, RGNMPP4, RGCFTP4, RGSFCP4, RGTDKP4, RGTHAP4  the single scheme changes of mesoscale_reference (and
#   RGTHAGP4                                             RGTHAP4 with the init's GOCART aerosols)
#   RGREP4, RGCPREP4, RGCPRREP4                          config_microp_re (WSM6's and Thompson's radii in RRTMG)
#   RGSSTP4, RGOVP4, RGOFFP4, RGCPSSTP4, RGCPOVP4, RGCPOFFP4  the override sets (RGSST's surface file read per block
#                                                        element, --sfc-streams for the steps)
#   RGCPSNDP4                                            the soundings with convection_permitting (RGCPSND: RGSND with
#                                                        CP_NAMELIST and the tables phase)
# each with its steps (dycore_compare.py), its forecast and its restart run (every file and variable through
# streams_compare.py, and restart_timestamp); and the dycore's restart run on 2 and 4 ranks (MW).
# cppmpas_mpi_case(<case> <fvars> <rvars> [THOMPSON] [SFC] [SCALARS s] [STEPVARS n] [FFILES n] [RFILES n]
#                  [RESTART stamp] [NOSTEPS]): <case>P4 of mpas842-dbl-<case>p4-001
function(cppmpas_mpi_case case fvars rvars)
  cmake_parse_arguments(O "THOMPSON;SFC;NOSTEPS" "SCALARS;STEPVARS;FFILES;RFILES;RESTART;TIMEOUT" "" ${ARGN})
  foreach(d "SCALARS;qv,qc,qr,qi,qs,qg" "STEPVARS;165" "FFILES;16" "RFILES;9" "RESTART;2026-10-12_12.00.00" "TIMEOUT;7200")
    list(GET d 0 key)
    list(GET d 1 value)
    if(NOT O_${key})
      set(O_${key} ${value})
    endif()
  endforeach()
  string(TOLOWER ${case} lc)
  set(id ${case}P4)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-${lc}p4-001/${id})
  set(part ${ref}/${MPI_RG_PART})
  set(opts --scalars ${O_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}')
  if(O_THOMPSON)
    list(APPEND opts --thompson '${ref}/tables')
  endif()
  set(sfc)
  if(O_SFC)
    set(sfc --sfc-dir '${ref}/sfc')
  endif()
  if(NOT O_NOSTEPS)
    if(O_SFC)
      cppmpas_mpi_steps(${id} ${ref} ${ref}/init/${MPI_RG_INIT} ${part} 4 ${O_STEPVARS} ${opts}
        --sfc-streams '${ref}/steps/streams.atmosphere' ${sfc})
    else()
      cppmpas_mpi_steps(${id} ${ref} ${ref}/init/${MPI_RG_INIT} ${part} 4 ${O_STEPVARS} ${opts})
    endif()
  endif()
  cppmpas_mpi_streams(${id}_forecast ${ref} ${ref}/init/${MPI_RG_INIT} forecast ${part} 4 ${O_FFILES} ${fvars} ${opts}
    ${sfc})
  set_tests_properties(mpi_dycore_run_long_${id}_forecast PROPERTIES TIMEOUT ${O_TIMEOUT})
  if(rvars)
    cppmpas_mpi_streams(${id}_restart ${ref} ${ref}/forecast/restart.${O_RESTART}.nc restart ${part} 4 ${O_RFILES}
      ${rvars} ${opts} ${sfc})
    set_tests_properties(mpi_dycore_run_long_${id}_restart PROPERTIES TIMEOUT ${O_TIMEOUT})
  endif()
endfunction()
set(MPI_THA_SCALARS qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa)
cppmpas_mpi_case(RGKF 2074 1131)
cppmpas_mpi_case(RGNMP 2198 1193)
cppmpas_mpi_case(RGCFT 2068 1128)
cppmpas_mpi_case(RGSFC 2068 1128)
cppmpas_mpi_case(RGTDK 2068 1128)
cppmpas_mpi_case(RGTHA 2121 1162 THOMPSON SCALARS ${MPI_THA_SCALARS} STEPVARS 220)
# RGTHAGP4: RGTHAG (the init's GOCART aerosols, kept on every rank) on 4 ranks
cppmpas_mpi_case(RGTHAG 2121 1162 THOMPSON SCALARS ${MPI_THA_SCALARS} STEPVARS 220)
cppmpas_mpi_case(RGRE 2068 1128)
cppmpas_mpi_case(RGOV 2068 1128)
cppmpas_mpi_case(RGOFF 2022 1101)
cppmpas_mpi_case(RGCPOV 2160 1177 THOMPSON SCALARS ${RGCP_SCALARS} STEPVARS 187)
cppmpas_mpi_case(RGCPOFF 2094 1140 THOMPSON SCALARS ${RGCP_SCALARS} STEPVARS 187)
# RGSST / RGCPSST: 48 h, history every 6 h and diag every 3 h, the restarts at 24:00 and 48:00; the restart run from
# 24:00 to 48:00
cppmpas_mpi_case(RGSST 3336 1960 SFC FFILES 28 RFILES 17 RESTART 2026-10-13_00.00.00 TIMEOUT 10800)
cppmpas_mpi_case(RGCPSST 3436 2017 THOMPSON SFC SCALARS ${RGCP_SCALARS} STEPVARS 187 FFILES 28 RFILES 17
  RESTART 2026-10-13_00.00.00 TIMEOUT 10800)
# RGCPRE: RGCP24's steps and 24 h forecast (history and diag every 3 h, the restart at 12:10); RGCPRRE: that forecast
# and the restart from 12:10 to 24:00 (no steps)
cppmpas_mpi_case(RGCPRE 2227 "" THOMPSON SCALARS ${RGCP_SCALARS} STEPVARS 187 FFILES 19)
cppmpas_mpi_case(RGCPRRE 2227 967 THOMPSON SCALARS ${RGCP_SCALARS} NOSTEPS FFILES 19 RFILES 7
  RESTART 2026-10-12_12.10.00)
# RGCPSND: the 24 h forecast's 19 files and the 275 sounding files byte for byte
cppmpas_mpi_case(RGCPSND 2227 "" THOMPSON SCALARS ${RGCP_SCALARS} NOSTEPS FFILES 19)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpsndp4-001/RGCPSNDP4)
add_test(NAME mpi_dycore_RGCPSNDP4_soundings COMMAND ${PY} ${T}/compare_soundings.py ${ref}/forecast
  ${W}/mpi_dycore_long_RGCPSNDP4_forecast 275)
set_tests_properties(mpi_dycore_RGCPSNDP4_soundings PROPERTIES FIXTURES_REQUIRED mpi_dycore_long_RGCPSNDP4_forecast
  LABELS "mpi;long")

# the Thompson aerosols' initial range on several ranks (init_thompson_aerosols_forMPAS,
# mpas_atmphys_init_microphysics.F:169-230): the minimum and maximum of nwfa (and of nifa) over the ranks
# (mpas_dmpar_min_real / mpas_dmpar_max_real, :176-177, 207-208) decide on every rank whether the climatology is kept.
# RGTHA's init with nwfa = 1.e9 on the cells of block 0 only (tests/mpi_aerosols.py), its steps namelist, the start on 4
# ranks (no step): every rank keeps nwfa ('climatological GOCART data') and nifa
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgthap4-001/RGTHAP4)
set(MPI_AERO ${W}/mpi_aerosols)
add_test(NAME mpi_physics_thompson_aerosols COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${MPI_AERO}' && mkdir -p '${MPI_AERO}/out' && ${Python3_EXECUTABLE} -I '${T}/mpi_aerosols.py' prepare '${ref}/init/${MPI_RG_INIT}' '${ref}/${MPI_RG_PART}' 0 '${MPI_AERO}/${MPI_RG_INIT}' && ${MPIRUN} 4 '${MPI_EXE}' run '${MPI_AERO}/${MPI_RG_INIT}' '${MPI_AERO}/out' --namelist '${ref}/steps/namelist.atmosphere' --scalars ${MPI_THA_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${ref}/tables' --steps 0 --every 0 --partition '${ref}/${MPI_RG_PART}' > '${MPI_AERO}/run.log' 2>&1 && ${Python3_EXECUTABLE} -I '${T}/mpi_aerosols.py' check '${MPI_AERO}/run.log' 4")
set_tests_properties(mpi_physics_thompson_aerosols PROPERTIES LABELS mpi PROCESSORS 4 TIMEOUT 600)

# the dycore's restart run on 2 and 4 ranks (MW): from the checkpoint at 00:30:06 that MPAS wrote on as many ranks
# (mpas842-dbl-mwp{2,4}-001's forecast; the restart stream's fields of each block element from their global record),
# with tests/namelists/MW_restart: at step 0 the fields the restart stream holds, and after 299 steps (01:00:00) every
# field of the reference forecast's output.nc record 2 the port holds, as dycore_restart_run_long_MW on one rank
foreach(n 2 4)
  set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-mwp${n}-001/MWP${n})
  set(rst ${ref}/forecast/restart.0000-01-01_00.30.06.nc)
  set(part ${ref}/package/mtn_wave.graph.info.part.${n})
  set(out ${W}/mpi_dycore_restart0_MWP${n})
  add_test(NAME mpi_dycore_restart0_run_MWP${n} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${rst}' '${out}' --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields ${DYCORE_RESTART0_LIST} --partition '${part}'")
  set_tests_properties(mpi_dycore_restart0_run_MWP${n} PROPERTIES FIXTURES_SETUP mpi_dycore_restart0_MWP${n}
    LABELS mpi PROCESSORS ${n} TIMEOUT 600)
  add_test(NAME mpi_dycore_restart0_MWP${n} COMMAND ${PY} ${T}/compare_arrays.py ${rst}
    ${out}/state.0000-01-01_00.30.06.nc ${DYCORE_RESTART0_LIST})
  set_tests_properties(mpi_dycore_restart0_MWP${n} PROPERTIES FIXTURES_REQUIRED mpi_dycore_restart0_MWP${n}
    LABELS mpi)
  set(out ${W}/mpi_dycore_restart_long_MWP${n})
  add_test(NAME mpi_dycore_restart_run_long_MWP${n} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
    "rm -rf '${out}' && mkdir -p '${out}' && ${MPIRUN} ${n} '${MPI_EXE}' run '${rst}' '${out}' --namelist '${NML_RST_MW}' --steps 299 --every 0 --write-at 299 --write-fields ${DYCORE_OUTPUT_LIST} --partition '${part}'")
  set_tests_properties(mpi_dycore_restart_run_long_MWP${n} PROPERTIES FIXTURES_SETUP mpi_dycore_restart_long_MWP${n}
    LABELS "mpi;long" PROCESSORS ${n} TIMEOUT 1800)
  add_test(NAME mpi_dycore_restart_MWP${n}_output60 COMMAND ${PY} ${T}/compare_arrays.py ${ref}/forecast/output.nc
    ${out}/state.0000-01-01_01.00.00.nc ${DYCORE_OUTPUT_LIST} --record 2)
  set_tests_properties(mpi_dycore_restart_MWP${n}_output60 PROPERTIES FIXTURES_REQUIRED
    mpi_dycore_restart_long_MWP${n} LABELS "mpi;long")
endforeach()

# still refused on several ranks (the limited-area runs have N-rank runs with RG's own options only): RGL's steps
# namelist with convection_permitting, with RGKF's convection, and without the physics suite (4 ranks, RGLP4's init and
# partition)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rglp4-001/RGLP4)
set(MPI_LBC_ERR ${W}/mpi_lbc_err)
foreach(c cp kf none)
  if(c STREQUAL "cp")
    set(sed "s/config_physics_suite = 'mesoscale_reference'/config_physics_suite = 'convection_permitting'/")
    set(grep "config_physics_suite = 'convection_permitting'")
    set(text "config_apply_lbcs = true with convection_permitting on 4 ranks has no verified port")
    set(extra "--scalars qv,qc,qr,qi,qs,qg,ni,nr --thompson '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcprp4-001/RGCPRP4/tables'")
  elseif(c STREQUAL "kf")
    set(sed "s/config_physics_suite = 'mesoscale_reference'/config_physics_suite = 'mesoscale_reference'\\n    config_convection_scheme = 'cu_kain_fritsch'/")
    set(grep "config_convection_scheme = 'cu_kain_fritsch'")
    set(text "config_apply_lbcs = true with a scheme change on 4 ranks has no verified port")
    set(extra "--scalars qv,qc,qr,qi,qs,qg")
  else()
    set(sed "s/config_physics_suite = 'mesoscale_reference'/config_physics_suite = 'none'/")
    set(grep "config_physics_suite = 'none'")
    set(text "a limited-area run (config_apply_lbcs = true) without the physics suite is not ported on several ranks")
    set(extra "--scalars qv")
  endif()
  add_test(NAME mpi_err_lbc_${c} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py "${text}" sh -c
    "mkdir -p '${MPI_LBC_ERR}/${c}' && sed \"${sed}\" '${ref}/steps/namelist.atmosphere' > '${MPI_LBC_ERR}/${c}/namelist.atmosphere' && grep -q \"${grep}\" '${MPI_LBC_ERR}/${c}/namelist.atmosphere' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/rgl.init.nc' '${W}/x_dir' --namelist '${MPI_LBC_ERR}/${c}/namelist.atmosphere' ${extra} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --lbc-streams '${ref}/steps/streams.atmosphere' --lbc-dir '${ref}/lbc' --partition '${ref}/package/rgl.graph.info.part.4' --steps 1 || exit 1")
  set_tests_properties(mpi_err_lbc_${c} PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir)
endforeach()

# options accepted on one rank that no N-rank run covers, refused on several ranks (phys::check_physics_supported_on_ranks)
# with the namelists of their one-rank references (tests/namelists): the config_mynn_* options (RGMYL), the cloud overlap
# (RGOVLX), config_microphysics_top (RGMPT), config_n_microp (RGNMIC), the greenness cadence (RGGRN), RGCPTHA and the
# config_noahmp_iopt_* options (RGNMA), RGOV's parts (RGCDCU, RGCPCDPBL: one-rank runs only) on 4
# ranks (RGP4's init and partition: the run is refused before the init file is read); an LES model (SCLES) and SC's
# Kessler restart on 2 ranks (SCP2's)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp4-001/RGP4)
set(NML ${CMAKE_SOURCE_DIR}/tests/namelists)
foreach(item
    "rgmyl|RGMYL|the MYNN option config_mynn_closure = 3.0|qv,qc,qr,qi,qs,qg,ni,nr"
    "rgovlx|RGOVLX|config_radt_cld_overlap = 'exponential_random'|qv,qc,qr,qi,qs,qg"
    "rgmpt|RGMPT|config_microphysics_top /= 45000|qv,qc,qr,qi,qs,qg"
    "rgnmic|RGNMIC|config_n_microp = 3|qv,qc,qr,qi,qs,qg"
    "rggrn|RGGRN|config_greeness_update = '05:00:00'|qv,qc,qr,qi,qs,qg"
    "rgcptha|RGCPTHA|config_microp_scheme = 'mp_thompson_aerosols'|qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa"
    "rgnma|RGNMA|config_noahmp_iopt_dveg = 1|qv,qc,qr,qi,qs,qg"
    "rgxlw|RGXLW|config_radt_lw_scheme = 'off'|qv,qc,qr,qi,qs,qg"
    "rgxmp|RGXMP|config_microp_scheme = 'off'|qv,qc,qi"
    "rgxlsm|RGXLSM|config_lsm_scheme = 'off'|qv,qc,qr,qi,qs,qg"
    "rgmy2|RGMY2|the MYNN option config_mynn_closure = 2.0|qv,qc,qr,qi,qs,qg,ni,nr"
    "rgcdcu|RGCDCU|the physics cadences and bucket sizes config_conv_interval = '00:30:00' (RGCDCU's part of RGOV's set)|qv,qc,qr,qi,qs,qg"
    "rgcpcdpbl|RGCPCDPBL|the physics cadences and bucket sizes config_pbl_interval = '00:24:00' (RGCDPBL's part of RGOV's set)|qv,qc,qr,qi,qs,qg,ni,nr")
  string(REPLACE "|" ";" item "${item}")
  list(GET item 0 name)
  list(GET item 1 case)
  list(GET item 2 text)
  list(GET item 3 scalars)
  add_test(NAME mpi_err_${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
    "physics: ${text} on 4 ranks has no verified port" sh -c
    "${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/x_dir' --namelist '${NML}/${case}/steps/namelist.atmosphere' --scalars ${scalars} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --partition '${ref}/${MPI_RG_PART}' || exit 1")
  set_tests_properties(mpi_err_${name} PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir)
endforeach()
# config_urban_physics = true (RGURB's namelist, its x1.40962 partition prefix turned into x1.10242's for RGP4's init and
# partition) on 4 ranks: RGURB has a one-rank run only
add_test(NAME mpi_err_rgurb COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "physics: config_urban_physics = true on 4 ranks has no verified port" sh -c
  "mkdir -p '${W}/mpi_err_rgurb' && sed \"s/'x1.40962.graph.info.part.'/'x1.10242.graph.info.part.'/\" '${NML}/RGURB/steps/namelist.atmosphere' > '${W}/mpi_err_rgurb/namelist.atmosphere' && grep -q \"'x1.10242.graph.info.part.'\" '${W}/mpi_err_rgurb/namelist.atmosphere' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/x_dir' --namelist '${W}/mpi_err_rgurb/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --partition '${ref}/${MPI_RG_PART}' || exit 1")
set_tests_properties(mpi_err_rgurb PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir)
# RGKFSND's soundings (RGKF's namelist with RGSND's interval) on 4 ranks: a one-rank run only (RGSNDP4 and RGCPSNDP4
# verify the soundings on 4 ranks with each suite's own schemes)
add_test(NAME mpi_err_rgkfsnd COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "physics: config_convection_scheme = 'cu_kain_fritsch' with config_sounding_interval = '01:00:00' on 4 ranks has no verified port" sh -c
  "mkdir -p '${W}/mpi_err_rgkfsnd' && sed \"s/config_sounding_interval = 'none'/config_sounding_interval = '01:00:00'/\" '${NML}/RGKF/steps/namelist.atmosphere' > '${W}/mpi_err_rgkfsnd/namelist.atmosphere' && grep -q \"config_sounding_interval = '01:00:00'\" '${W}/mpi_err_rgkfsnd/namelist.atmosphere' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${W}/x_dir' --namelist '${W}/mpi_err_rgkfsnd/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --partition '${ref}/${MPI_RG_PART}' || exit 1")
set_tests_properties(mpi_err_rgkfsnd PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir)
set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-scp2-001/SCP2)
cppmpas_mpi_error_test(les "physics: an LES model (config_les_model = '3d_smagorinsky') on 2 ranks has no verified port" run
  ${ref}/init/${MPI_INIT_SC} ${W}/x_dir --namelist ${NML}/SCLES/steps/namelist.atmosphere --scalars qv,qc,qr,tke
  --steps 1 --partition ${ref}/package/${MPI_PART_SC}2)
cppmpas_mpi_error_test(sc_restart
  "physics: config_do_restart = true with config_microp_scheme = 'mp_kessler' on 2 ranks has no verified port" run
  ${ref}/init/${MPI_INIT_SC} ${W}/x_dir --namelist ${NML}/SC_restart/namelist.atmosphere --scalars qv,qc,qr
  --steps 1 --partition ${ref}/package/${MPI_PART_SC}2)

# December 14 .. January 17 on several ranks: RGCAMYE's configuration (RGCAM's steps namelist, RGCAMP4's 4-rank
# set-up; tools/cppmpas.cpp: the year-end references run one rank) with RGP4's init moved to 2026-12-30
add_test(NAME mpi_err_year_end_p4 COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "a physics run that reaches 2026-12-30_00:00:00 (December 14 .. January 17) in a configuration no year-end reference runs" sh -c
  "rm -rf '${W}/mpi_err_year_end_p4' && mkdir -p '${W}/mpi_err_year_end_p4/out' && ${Python3_EXECUTABLE} -I '${T}/fp32_edit_init.py' '${MPI_REF_RGP4}/init/x1.10242.init.nc' '${W}/mpi_err_year_end_p4/init.nc' text xtime 2026-12-30_00:00:00 && sed 's/2026-10-12_00:00:00/2026-12-30_00:00:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGCAM/steps/namelist.atmosphere' > '${W}/mpi_err_year_end_p4/namelist.atmosphere' && grep -q 2026-12-30 '${W}/mpi_err_year_end_p4/namelist.atmosphere' && ${MPIRUN} 4 '${MPI_EXE}' run '${W}/mpi_err_year_end_p4/init.nc' '${W}/mpi_err_year_end_p4/out' --namelist '${W}/mpi_err_year_end_p4/namelist.atmosphere' ${MPI_RG_ARGS} --steps 1 --every 0 --partition '${MPI_REF_RGP4}/package/x1.10242.graph.info.part.4' || exit 1")
set_tests_properties(mpi_err_year_end_p4 PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir)

# the output fields that no reference on several ranks writes with the run's schemes, all of a scheme's in one request, on 4
# ranks: CAM's (RGCAMP4's set-up), MYNN's exchange coefficients (RGCPP4), the aerosol optical depths (RGTHAP4), the effective
# radii (RGREP4). The first name of the request is the one refused
foreach(spec "|m_ps,m_hybi|RGCAM|qv,qc,qr,qi,qs,qg" "_mynn|kzh,kzm,kzq||${RGCP_SCALARS}"
             "_aerosols|taod5502d,taod5503d|RGTHA|${MPI_THA_SCALARS}" "_radii|rre_cloud,rre_ice,rre_snow|RGRE|qv,qc,qr,qi,qs,qg")
  string(REPLACE "|" ";" f "${spec}")
  list(GET f 0 name)
  list(GET f 1 fields)
  list(GET f 2 nml)
  list(GET f 3 scalars)
  string(REGEX REPLACE ",.*" "" first "${fields}")
  set(ref ${MPI_REF_RGP4})
  set(opts "")
  set(namelist ${CMAKE_SOURCE_DIR}/tests/namelists/${nml}/steps/namelist.atmosphere)
  if(name STREQUAL "_mynn")
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpp4-001/RGCPP4)
    set(namelist ${ref}/steps/namelist.atmosphere)
    set(opts "--thompson '${ref}/tables'")
  elseif(name STREQUAL "_aerosols")
    set(ref ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgthap4-001/RGTHAP4)
    set(opts "--thompson '${ref}/tables'")
  endif()
  set(d ${W}/mpi_err_one_rank${name})
  add_test(NAME mpi_err_write_fields_one_rank${name} COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
    "variable '${first}' on 4 ranks: no reference on several ranks writes it with this run's schemes" sh -c
    "rm -rf '${d}' && mkdir -p '${d}' && ${MPIRUN} 4 '${MPI_EXE}' run '${ref}/init/x1.10242.init.nc' '${d}' --namelist '${namelist}' --scalars ${scalars} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' ${opts} --steps 0 --every 0 --write-at 0 --write-fields u,${fields} --partition '${ref}/package/x1.10242.graph.info.part.4' || exit 1")
  set_tests_properties(mpi_err_write_fields_one_rank${name} PROPERTIES LABELS mpi PROCESSORS 4 FIXTURES_REQUIRED work_dir)
endforeach()

# a config_block_decomp_file_prefix with a directory and a run on a rank count other than 2 and 4: refused at the
# start (no reference uses either)
add_test(NAME mpi_err_partition_dir COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "config_block_decomp_file_prefix = 'parts/mtn_wave.graph.info.part.' with a directory has no verified port" sh -c
  "mkdir -p '${W}/mpi_partition_dir' && sed \"s#config_block_decomp_file_prefix = 'mtn_wave.graph.info.part.'#config_block_decomp_file_prefix = 'parts/mtn_wave.graph.info.part.'#\" '${MPI_REF_MWP2}/steps/namelist.atmosphere' > '${W}/mpi_partition_dir/namelist.atmosphere' && grep -q \"'parts/mtn_wave\" '${W}/mpi_partition_dir/namelist.atmosphere' && ${MPIRUN} 2 '${MPI_EXE}' run '${MPI_REF_MWP2}/init/mtn_wave_init.nc' '${W}/x_dir' --namelist '${W}/mpi_partition_dir/namelist.atmosphere' --steps 1 --partition '${MPI_REF_MWP2}/package/mtn_wave.graph.info.part.2' || exit 1")
set_tests_properties(mpi_err_partition_dir PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)
add_test(NAME mpi_err_ranks_3 COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "run on 3 ranks: only 2 and 4 ranks have a verified port" sh -c
  "${MPIRUN} 3 '${MPI_EXE}' run '${MPI_REF_MWP2}/init/mtn_wave_init.nc' '${W}/x_dir' --namelist '${MPI_REF_MWP2}/steps/namelist.atmosphere' --steps 1 || exit 1")
set_tests_properties(mpi_err_ranks_3 PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)
add_test(NAME mpi_err_ranks_10 COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "run on 10 ranks: only 2 and 4 ranks have a verified port" sh -c
  "${MPIRUN} 10 '${MPI_EXE}' run '${MPI_REF_MWP2}/init/mtn_wave_init.nc' '${W}/x_dir' --namelist '${MPI_REF_MWP2}/steps/namelist.atmosphere' --steps 1 || exit 1")
set_tests_properties(mpi_err_ranks_10 PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)
