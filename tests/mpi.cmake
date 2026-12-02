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
cppmpas_mpi_error_test(restart "a restart (config_do_restart = true) without the physics suite is not ported on several ranks" run ${RST_MW}
  ${W}/x_dir --namelist ${NML_RST_MW} --steps 1 --partition ${MPI_REF_MWP2}/package/mtn_wave.graph.info.part.2)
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

# the physics configurations not verified on several ranks are refused before anything is written (2 ranks, RGP2's
# init and partition): RGCPOV's convection_permitting with RGOV's cadences, RGOV's cadences, a scheme change (RGKF's
# cu_kain_fritsch), convection_permitting with a restart (RGCP's 01:10 checkpoint, RGCPR's restart namelist); and the
# dycore runs' --streams (MW's forecast streams)
set(MPI_REF_RGP2 ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgp2-001/RGP2)
set(MPI_RGP2_RUN run ${MPI_REF_RGP2}/init/x1.10242.init.nc ${W}/x_dir --tables ${CPPMPAS_MPAS_TABLES} --rrtmg
  ${CPPMPAS_CPPWRF_RRTMG} --partition ${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2 --steps 1)
cppmpas_mpi_error_test(cp "RGOV's cadences on 2 ranks has no verified port"
  ${MPI_RGP2_RUN} --namelist ${CMAKE_SOURCE_DIR}/tests/namelists/RGCPOV/steps/namelist.atmosphere
  --scalars qv,qc,qr,qi,qs,qg,ni,nr)
cppmpas_mpi_error_test(rgov "RGOV's cadences on 2 ranks has no verified port"
  ${MPI_RGP2_RUN} --namelist ${CMAKE_SOURCE_DIR}/tests/namelists/RGOV/steps/namelist.atmosphere
  --scalars qv,qc,qr,qi,qs,qg)
cppmpas_mpi_error_test(rgkf "config_convection_scheme = 'cu_kain_fritsch' on 2 ranks has no verified port"
  ${MPI_RGP2_RUN} --namelist ${CMAKE_SOURCE_DIR}/tests/namelists/RGKF/steps/namelist.atmosphere
  --scalars qv,qc,qr,qi,qs,qg)
# (RGCPR's restart namelist started at RGCPP4's checkpoint time, 01:10)
set(MPI_CP_RESTART ${W}/mpi_cp_restart)
add_test(NAME mpi_err_cp_restart COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} ${PY} ${T}/expect_error.py
  "a restart with convection_permitting on 2 ranks has no verified port" sh -c
  "mkdir -p '${MPI_CP_RESTART}' && sed 's/2026-10-12_12:10:00/2026-10-12_01:10:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPR_restart/namelist.atmosphere' > '${MPI_CP_RESTART}/namelist.atmosphere' && ${MPIRUN} 2 '${MPI_EXE}' run '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpp4-001/RGCPP4/forecast/restart.2026-10-12_01.10.00.nc' '${W}/x_dir' --namelist '${MPI_CP_RESTART}/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg,ni,nr --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --partition '${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2' --steps 1 || exit 1")
set_tests_properties(mpi_err_cp_restart PROPERTIES LABELS mpi PROCESSORS 2 FIXTURES_REQUIRED work_dir)
cppmpas_mpi_error_test(streams_dycore "--streams without the physics suite is not ported on several ranks" run
  ${MPI_REF_MWP2}/init/mtn_wave_init.nc ${W}/x_dir --namelist ${MPI_REF_MWP2}/forecast/namelist.atmosphere --streams
  ${MPI_REF_MWP2}/forecast/streams.atmosphere --partition ${MPI_REF_MWP2}/package/mtn_wave.graph.info.part.2)

# physics_compatibility_check on several ranks (mpas_atmphys_control.F:459-533): var2d's maximum over the ranks
# (mpas_dmpar_max_real, :498). RG's init with var2d = 0 on the cells of block 1 (tests/mpi_var2d.py): MPAS runs it, as
# block 0 holds var2d > 0; the start (no step) must pass on both ranks.
set(MPI_VAR2D ${W}/mpi_var2d)
add_test(NAME mpi_physics_check_var2d COMMAND ${CMAKE_COMMAND} -E env ${MPI_ENV} sh -c
  "rm -rf '${MPI_VAR2D}' && mkdir -p '${MPI_VAR2D}/out' && ${Python3_EXECUTABLE} -I '${T}/mpi_var2d.py' '${MPI_REF_RGP2}/init/x1.10242.init.nc' '${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2' 1 '${MPI_VAR2D}/x1.10242.init.nc' && ${MPIRUN} 2 '${MPI_EXE}' run '${MPI_VAR2D}/x1.10242.init.nc' '${MPI_VAR2D}/out' --namelist '${MPI_REF_RGP2}/steps/namelist.atmosphere' ${MPI_RG_ARGS} --steps 0 --every 0 --partition '${MPI_REF_RGP2}/package/x1.10242.graph.info.part.2'")
set_tests_properties(mpi_physics_check_var2d PROPERTIES LABELS mpi PROCESSORS 2 TIMEOUT 600)
