# SPDX-License-Identifier: GPL-3.0-or-later
# Configurations that no reference runs and that the run refuses before it writes anything: the accepted-path review of
# 1.1.0 (planar meshes with physics, mesh densities, variable resolution with the mesh scaling, custom output fields,
# --write-at with the diagnostics alarm, the calendar's year end, the non-stationary drag's day table, fine grids,
# Thompson's microphysics top, the land-use dataset). Included by tests/CMakeLists.txt (EXE, PY, T, W and the reference
# variables are its own). Each test names the refusal it reaches (tests/expect_error.py: an ERROR line with the text).
set(EDIT_INIT ${Python3_EXECUTABLE} -I ${T}/fp32_edit_init.py)
string(REPLACE ";" " " EDIT_INIT_S "${EDIT_INIT}")
set(EDIT_NML_R ${Python3_EXECUTABLE} -I ${T}/fp32_edit_namelist.py)
string(REPLACE ";" " " EDIT_NML_RS "${EDIT_NML_R}")
set(EXPECT_S "'${Python3_EXECUTABLE}' -I '${T}/expect_error.py'")
set(RG_ARGS "--scalars qv,qc,qr,qi,qs,qg --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'")
set(RGCP_ARGS "--scalars ${RGCP_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${REF_RGCP}/tables'")
function(cppmpas_refusal name script)
  add_test(NAME err_${name} COMMAND ${CMAKE_COMMAND} -E env sh -c
    "set -e; d='${W}/err_${name}'; rm -rf \"$d\"; mkdir -p \"$d/out\"; ${script}")
  set_tests_properties(err_${name} PROPERTIES FIXTURES_REQUIRED inputs)
endfunction()

# a physics suite on MW's planar mesh (on_a_sphere = NO; RGKF's steps namelist): tools/cppmpas.cpp run
cppmpas_refusal(planar_physics
  "${EXPECT_S} \"config_physics_suite = 'mesoscale_reference' on a planar mesh (on_a_sphere = NO) has no verified port\" '${EXE}' run '${INIT_MW}' \"$d/out\" --namelist '${CMAKE_SOURCE_DIR}/tests/namelists/RGKF/steps/namelist.atmosphere' ${RG_ARGS} --steps 1")
# bdyMaskCell outside 0 .. 7 (MW's init with -1 in the first cell): io/mpas_reader.cpp
cppmpas_refusal(bdymask_range
  "${EDIT_INIT_S} '${INIT_MW}' \"$d/init.nc\" set bdyMaskCell -1 && ${EXPECT_S} \"bdyMaskCell = -1 outside 0 .. 7 has no verified port\" '${EXE}' info \"$d/init.nc\"")
# meshDensity 0 in one cell (MW): check_mesh_density_supported
cppmpas_refusal(mesh_density_zero
  "${EDIT_INIT_S} '${INIT_MW}' \"$d/init.nc\" set meshDensity 0 && ${EXPECT_S} \"meshDensity that is not positive and finite has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 1 --every 0")
# the mesh scaling on a variable-resolution mesh without a physics suite (MW's init with meshDensity 0.5 in one cell,
# its namelist with config_h_ScaleWithMesh = true) and with the lateral boundaries (RGL's init, the same edit)
cppmpas_refusal(varres_scaled_no_physics
  "${EDIT_INIT_S} '${INIT_MW}' \"$d/init.nc\" density && ${EDIT_NML_RS} '${REF_MW}/steps/namelist.atmosphere' \"$d/nml\" nhyd_model config_h_ScaleWithMesh true && ${EXPECT_S} \"config_h_ScaleWithMesh = true on a variable-resolution mesh (meshDensity other than 1) without a physics suite has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" --steps 1 --every 0")
cppmpas_refusal(varres_scaled_lbcs
  "${EDIT_INIT_S} '${REF_RGL}/init/rgl.init.nc' \"$d/init.nc\" density && ${EXPECT_S} \"config_apply_lbcs = true with config_h_ScaleWithMesh on a variable-resolution mesh (meshDensity other than 1) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RGL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' ${RG_ARGS} --steps 1")
# the same limited-area run with config_h_ScaleWithMesh = false (up to 1.2.1 refused by the dynamics options' whole set only)
cppmpas_refusal(varres_unscaled_lbcs
  "${EDIT_INIT_S} '${REF_RGL}/init/rgl.init.nc' \"$d/init.nc\" density && ${EDIT_NML_RS} '${REF_RGL}/steps/namelist.atmosphere' \"$d/nml\" nhyd_model config_h_ScaleWithMesh false && ${EXPECT_S} \"config_apply_lbcs = true with config_h_ScaleWithMesh = false on a variable-resolution mesh (meshDensity other than 1) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' ${RG_ARGS} --steps 1")
# RGL's steps with config_ysu_pblmix = true (YSU's top-down mixing, RGOSYSU: on one rank without boundaries only): no
# limited-area run has it (tools/cppmpas.cpp check_lbc_options_supported)
cppmpas_refusal(lbc_ysu_pblmix
  "${EDIT_NML_RS} '${REF_RGL}/steps/namelist.atmosphere' \"$d/nml\" physics config_ysu_pblmix true && grep -q 'config_ysu_pblmix = true' \"$d/nml\" && ${EXPECT_S} \"config_apply_lbcs = true with config_ysu_pblmix = true has no verified port\" '${EXE}' run '${REF_RGL}/init/rgl.init.nc' \"$d/out\" --namelist \"$d/nml\" --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' ${RG_ARGS} --steps 1 --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# RGCDBK's and RGCPCDBK's own steps runs (config_bucket_update '00:50:00' with the Registry bucket sizes): no bucket
# fills in their references, so the bucket alarm is not verified with these sizes (phys::cadence_set; INT121 review)
foreach(_c RGCDBK RGCPCDBK)
  string(TOLOWER ${_c} _l)
  if(_c STREQUAL "RGCDBK")
    set(_args "${RG_ARGS}")
  else()
    set(_args "--scalars ${RGCP_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpcdc-001/RGCPCDBK/tables'")
  endif()
  set(_r ${CPPMPAS_REFS_DIR}/mpas842-dbl-${_l}-001)
  string(REPLACE "bk-001" "c-001" _r "${_r}")
  cppmpas_refusal(${_l}
    "${EXPECT_S} \"the physics cadences and bucket sizes config_bucket_update = '00:50:00' (verified: RGOV's whole set\" '${EXE}' run '${_r}/${_c}/init/x1.10242.init.nc' \"$d/out\" --namelist '${_r}/${_c}/steps/namelist.atmosphere' ${_args} --steps 1 --every 0")
endforeach()
# --write-at with --streams (MW's steps streams file)
cppmpas_refusal(write_at_streams
  "${EXPECT_S} \"run: --write-at with --streams has no verified port\" '${EXE}' run '${INIT_MW}' \"$d/out\" --namelist '${REF_MW}/steps/namelist.atmosphere' --streams '${REF_MW}/steps/streams.atmosphere' --steps 1 --every 0 --write-at 1 --write-fields u")
# relhum_500hPa at step 1 without --streams (RG): the diagnostics alarm (l_diags) never rings
cppmpas_refusal(write_fields_l_diags
  "${EXPECT_S} \"run: --write-fields relhum_500hPa at --write-at 1 (after the start) without --streams has no verified port\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 0 --write-at 1 --write-fields u,relhum_500hPa")
# pool fields outside MPAS's default streams that no port holds (mp_top_level, kept in the physics state; cqu, the
# dycore's) and a persistence=\"scratch\" field (tend_ru_physics): io/mpas_reader.cpp field_ref
cppmpas_refusal(write_fields_unheld
  "${EXPECT_S} \"variable 'mp_top_level' (var_struct tend_physics) is in none of MPAS's default streams and no port holds it\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields u,mp_top_level")
# the converse: a pool field outside the default streams that a physics port keeps in the pools and a reference stream
# writes (MYNN's TKE budget dqke and qwt, which RGMYB's history stream writes with config_mynn_tkebudget = 1), and
# MYNN's qke and edmf_a (restart stream), written at the start of RGMYB's forecast (0 steps) and equal to MPAS's
# history file of the start (tests/compare_arrays.py: values, type, dimensions, attributes)
add_test(NAME write_fields_port_pool COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/write_fields_port_pool'; r='${CPPMPAS_REFS_DIR}/mpas842-dbl-rgmyb-001/RGMYB'; rm -rf \"$d\"; mkdir -p \"$d/out\"; '${EXE}' run \"$r/init/x1.10242.init.nc\" \"$d/out\" --namelist \"$r/forecast/namelist.atmosphere\" --scalars ${RGCP_SCALARS} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson \"$r/tables\" --steps 0 --every 0 --write-at 0 --write-fields u,dqke,qwt,qke,edmf_a; '${Python3_EXECUTABLE}' -I '${T}/compare_arrays.py' \"$r/forecast/history.2026-10-12_00.00.00.nc\" \"$d/out/state.2026-10-12_00.00.00.nc\" u,dqke,qwt,qke,edmf_a")
set_tests_properties(write_fields_port_pool PROPERTIES FIXTURES_REQUIRED inputs)
# a pool field that a port holds outside the default streams and that no reference stream writes (east, which
# init_dirs_forphys sets in every physics run; io/mpas_reader.cpp check_field_writable)
cppmpas_refusal(write_fields_uncompared
  "${EXPECT_S} \"variable 'east' (var_struct mesh) is held by a port of this run but is in none of MPAS's default streams and no reference stream writes it\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields u,east && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(write_fields_scratch
  "${EXPECT_S} \"variable 'tend_ru_physics' has persistence=\\\"scratch\\\"\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields tend_ru_physics")
# the diagnostics without a port (core_atmosphere/diagnostics/mpas_atm_diagnostics.hpp unported_diagnostic_field),
# refused before the run although a physics port keeps the field in the pools: dtheta_dt_mp, whose writing makes MPAS
# run the PV budget (mpas_pv_diagnostics.F:123-125, 147-149), and tend_u_phys at a step after the start (the budget
# changes it in place; no reference writes it), where the step file of step 0 would otherwise be written first
cppmpas_refusal(write_fields_pv_budget
  "${EXPECT_S} \"variable 'dtheta_dt_mp': writing it makes MPAS run pv_diagnostics_compute's\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields u,dtheta_dt_mp")
cppmpas_refusal(write_fields_tend_u_phys
  "${EXPECT_S} \"variable 'tend_u_phys': no reference writes it\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 --write-at 1 --write-fields u,tend_u_phys && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the edge tendencies of the PBL and the convection on a limited-area mesh (RGL), accepted without a comparison up to 1.2.1
cppmpas_refusal(write_fields_lbc_pbl_edge
  "${EXPECT_S} \"variable 'rublten_Edge' on a limited-area mesh (no limited-area reference writes it)\" '${EXE}' run '${REF_RGL}/init/rgl.init.nc' \"$d/out\" --namelist '${REF_RGL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' ${RG_ARGS} --steps 1 --every 1 --write-at 1 --write-fields u,rublten_Edge && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(write_fields_lbc_cu_edge
  "${EXPECT_S} \"variable 'rucuten_Edge' on a limited-area mesh (no limited-area reference writes it)\" '${EXE}' run '${REF_RGL}/init/rgl.init.nc' \"$d/out\" --namelist '${REF_RGL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' ${RG_ARGS} --steps 1 --every 1 --write-at 1 --write-fields u,rucuten_Edge && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a pool field with a dimension no written file has (RGNGW's LATS: ngw_input's lat, read from ugwp_limb_tau.nc by
# ugwp_physics_init): refused before the run, not when its file is written (io/mpas_reader.hpp check_field_writable)
cppmpas_refusal(write_fields_ngw_dims
  "${EXPECT_S} \"variable 'LATS' has the dimension 'lat', which CPPMPAS writes in no file\" '${EXE}' run '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGNGW}/steps/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields u,LATS --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package' && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a var_array other than scalars in a stream (aerosols, Registry.xml:1752-1790): refused with its reason
cppmpas_refusal(stream_var_array_aerosols
  "cp '${REF_RG}/forecast/'stream_list.* \"$d/\" && sed 's|</streams>|<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y-$M-$D_$h.$m.$s.nc\" output_interval=\"0_00:10:00\"><var_array name=\"aerosols\"/></stream>\\n</streams>|' '${REF_RG}/forecast/streams.atmosphere' > \"$d/streams.atmosphere\" && grep -q 'name=\"aerosols\"' \"$d/streams.atmosphere\" && ${EDIT_NML_RS} '${REF_RG}/forecast/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_run_duration \"'0_00:10:00'\" && ${EXPECT_S} \"streams: the var_array 'aerosols' of stream 'extra' has no verified port\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/namelist.atmosphere\" --streams \"$d/streams.atmosphere\" ${RG_ARGS} --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a stream added to the forecast's streams.atmosphere that names cqu: refused before any file is written
cppmpas_refusal(stream_field_unheld
  "cp '${REF_RG}/forecast/'stream_list.* \"$d/\" && sed 's|</streams>|<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y-$M-$D_$h.$m.$s.nc\" output_interval=\"0_00:10:00\"><var name=\"cqu\"/></stream>\\n</streams>|' '${REF_RG}/forecast/streams.atmosphere' > \"$d/streams.atmosphere\" && grep -q 'name=\"cqu\"' \"$d/streams.atmosphere\" && ${EDIT_NML_RS} '${REF_RG}/forecast/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_run_duration \"'0_00:10:00'\" && ${EXPECT_S} \"variable 'cqu' (var_struct diag) is in none of MPAS's default streams and no port holds it\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/namelist.atmosphere\" --streams \"$d/streams.atmosphere\" ${RG_ARGS} --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the calendar without a reference (tools/cppmpas.cpp run; the year end itself is verified by the RGYE references):
# RG's init and steps namelist moved to 2099-12-31 with steps to 2100-01-01 (a year divisible by 100; the last step
# only), and to 2024-12-30 with config_dt = one day and
# steps to February 16 2025 (49 steps: get_julgmt's saved leap-year February in a common year; the long step keeps
# an accepting build's run short)
cppmpas_refusal(physics_century
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2099-12-31_00:00:00 && sed 's/2026-10-12_00:00:00/2099-12-31_00:00:00/' '${REF_RG}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2099-12-31 \"$d/nml\" && ${EXPECT_S} \"a physics run that reaches 2100-01-01_00:00:00 (a year divisible by 100\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 145 --every 0")
cppmpas_refusal(physics_leap_feb
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2024-12-30_00:00:00 && sed 's/2026-10-12_00:00:00/2024-12-30_00:00:00/' '${REF_RG}/steps/namelist.atmosphere' > \"$d/a.nml\" && grep -q 2024-12-30 \"$d/a.nml\" && ${EDIT_NML_RS} \"$d/a.nml\" \"$d/nml\" nhyd_model config_dt 86400.0 && ${EXPECT_S} \"a physics run that reaches 2025-02-16_00:00:00 after a leap year\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 49 --every 0")
# the deep-soil end of the year before any end of a day (tyear_accum / ndays_accum = 0 / 0): RGSST's init and steps
# namelist moved to 2026-12-31_12:02:00 with config_dt = 595 s (the step at 23:56:00 lies in the last dt/2 of the
# year; a cold start)
cppmpas_refusal(deepsoil_year_end
  "${EDIT_INIT_S} '${REF_RGSST}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-12-31_12:02:00 && sed 's/2026-10-12_00:00:00/2026-12-31_12:02:00/' '${REF_RGSST}/steps/namelist.atmosphere' > \"$d/a.nml\" && grep -q 2026-12-31_12:02 \"$d/a.nml\" && ${EDIT_NML_RS} \"$d/a.nml\" \"$d/nml\" nhyd_model config_dt 595.0 && ${EXPECT_S} \"config_deepsoiltemp_update = true with the end of the year at 2026-12-31_23:56:00 before any end of a day\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" --sfc-streams '${REF_RGSST}/steps/streams.atmosphere' --sfc-dir '${REF_RGSST}/sfc' ${RG_ARGS} --steps 80 --every 0")
# the window counts the times physics reads the date (the start, each step's start), not the last step's end: RG's
# init with RGOVLN's steps namelist (outside phys::year_end_set: refused on December 14) moved to December 13 23:50,
# one step of its 600 s (physics at 23:50; the run ends on December 14 00:00). No reference has that date: step 0's
# fields, which the date does not reach before the first step, equal rg-004's step 0 (tests/compare_arrays.py), and
# step 1's file holds xtime 2026-12-14_00:00:00 and only finite values (tests/check_step_file.py)
add_test(NAME physics_year_end_last_step COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/physics_year_end_last_step'; rm -rf \"$d\"; mkdir -p \"$d/out\"; ${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-12-13_23:50:00 && sed 's/2026-10-12_00:00:00/2026-12-13_23:50:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGOVLN/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2026-12-13_23:50:00 \"$d/nml\" && '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 1 && ls \"$d/out\" && '${Python3_EXECUTABLE}' -I '${T}/compare_arrays.py' '${REF_RG}/steps/step.2026-10-12_00.00.00.nc' \"$d/out/step.2026-12-13_23.50.00.nc\" u,w,rho_zz,theta_m,rho,theta,pressure_p,qv,qc,qr,qi,qs,qg && '${Python3_EXECUTABLE}' -I '${T}/check_step_file.py' \"$d/out/step.2026-12-14_00.00.00.nc\" 2026-12-14_00:00:00")
set_tests_properties(physics_year_end_last_step PROPERTIES FIXTURES_REQUIRED inputs)
# the non-stationary drag's day table (RGNGW): ugwp_limb_tau.nc with DAYS + 300 (October 12 lies before DAYS(1)) and
# with DAYS - 300 (after the last DAYS)
foreach(spec "ngw_days|300" "ngw_days_after|-300")
  string(REPLACE "|" ";" f "${spec}")
  list(GET f 0 name)
  list(GET f 1 shift)
  cppmpas_refusal(${name}
    "mkdir -p \"$d/ngw\" && ${EDIT_INIT_S} '${REF_RGNGW}/package/ugwp_limb_tau.nc' \"$d/ngw/ugwp_limb_tau.nc\" add DAYS ${shift} && ${EXPECT_S} \"config_ngw_scheme = true with a julian day outside DAYS(1) .. DAYS(ndays)\" '${EXE}' run '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGNGW}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 0 --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir \"$d/ngw\"")
endforeach()
# the last physics step's julian day at the last DAYS: ugwp_limb_tau.nc with DAYS - 90 (DAYS(ndays) = 285), RGNGW's
# 145 steps from October 12 (day 284.0) to October 13 00:00 (285.0, not before DAYS(ndays))
cppmpas_refusal(ngw_days_last
  "mkdir -p \"$d/ngw\" && ${EDIT_INIT_S} '${REF_RGNGW}/package/ugwp_limb_tau.nc' \"$d/ngw/ugwp_limb_tau.nc\" add DAYS -90 && ${EXPECT_S} \"config_ngw_scheme = true with a julian day outside DAYS(1) .. DAYS(ndays)\" '${EXE}' run '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGNGW}/steps/namelist.atmosphere' ${RG_ARGS} --steps 145 --every 0 --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir \"$d/ngw\"")
# December 14 .. January 17 in a configuration no year-end reference runs (tools/cppmpas.cpp, phys::year_end_set):
# RGNGW's init and steps namelist moved to 2026-12-30 (the non-stationary drag across the year end, no RGNGWYE)
cppmpas_refusal(year_end_ngw
  "${EDIT_INIT_S} '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-12-30_00:00:00 && sed 's/2026-10-12_00:00:00/2026-12-30_00:00:00/' '${REF_RGNGW}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2026-12-30 \"$d/nml\" && ${EXPECT_S} \"a physics run that reaches 2026-12-30_00:00:00 (December 14 .. January 17) in a configuration no year-end reference runs\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 290 --every 0 --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package'")
# the window's other clauses: January (RG's init and RGOVLN's steps namelist, outside phys::year_end_set, moved to
# 2027-01-10), RGOVLELYE's configuration in December (its steps namelist moved to 2024-12-20: its reference starts on
# January 1) and RGYE's configuration with the lateral boundaries (RGL's init and steps namelist moved to 2026-12-30;
# the 4-rank RGYE configuration: tests/mpi.cmake mpi_err_year_end_p4)
cppmpas_refusal(year_end_january
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2027-01-10_00:00:00 && sed 's/2026-10-12_00:00:00/2027-01-10_00:00:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGOVLN/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2027-01-10 \"$d/nml\" && ${EXPECT_S} \"a physics run that reaches 2027-01-10_00:00:00 (December 14 .. January 17) in a configuration no year-end reference runs\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(year_end_ovlel_december
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2024-12-20_00:00:00 && sed 's/2025-01-01_00:00:00/2024-12-20_00:00:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGOVLELYE/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2024-12-20 \"$d/nml\" && ${EXPECT_S} \"a physics run that reaches 2024-12-20_00:00:00 (December 14 .. January 17) in a configuration no year-end reference runs\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(year_end_lbcs
  "${EDIT_INIT_S} '${REF_RGL}/init/rgl.init.nc' \"$d/init.nc\" text xtime 2026-12-30_00:00:00 && sed 's/2026-10-12_00:00:00/2026-12-30_00:00:00/' '${REF_RGL}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2026-12-30 \"$d/nml\" && ${EXPECT_S} \"a physics run that reaches 2026-12-30_00:00:00 (December 14 .. January 17) in a configuration no year-end reference runs\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir '${REF_RGL}/lbc' ${RG_ARGS} --steps 1 --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# Noah-MP's southern phenology wrap (June 16 .. July 17): RG's init and RGCPNMP's steps namelist moved to 2026-06-20
cppmpas_refusal(noahmp_june
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-06-20_00:00:00 && sed 's/2026-10-12_00:00:00/2026-06-20_00:00:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPNMP/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2026-06-20 \"$d/nml\" && ${EXPECT_S} \"(June 16 .. July 17: the southern phenology's months 12 and 1)\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RGCP_ARGS} --steps 1 --every 0")
# the latitude-varying decorrelation length with 'exponential_random' on a day <= 181: RG's init and RGOVLXL's steps
# namelist moved to 2026-02-10 (RGOVLELYE runs 'exponential' only)
cppmpas_refusal(dcorrlen_january
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-02-10_00:00:00 && sed 's/2026-10-12_00:00:00/2026-02-10_00:00:00/' '${CMAKE_SOURCE_DIR}/tests/namelists/RGOVLXL/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2026-02-10 \"$d/nml\" && ${EXPECT_S} \"config_radt_cld_dcorrlen = 'latitude_varying' with config_radt_cld_overlap = 'exponential_random' in a run that reaches 2026-02-10_00:00:00\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 0")
# CAM outside its CO2 years (RGCAM's init and steps namelist moved to 1868), and CAM past one day with a config_dt
# that is not whole minutes (RGCAM's steps namelist with 590 s, 148 steps: the last at 24:05:30)
cppmpas_refusal(cam_co2_year
  "${EDIT_INIT_S} '${REF_RGCAM}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 1868-10-12_00:00:00 && sed 's/2026-10-12_00:00:00/1868-10-12_00:00:00/' '${REF_RGCAM}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 1868-10-12 \"$d/nml\" && ${EXPECT_S} \"the CAM radiation in the year 1868\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 0")
cppmpas_refusal(cam_past_day_dt
  "${EDIT_NML_RS} '${REF_RGCAM}/steps/namelist.atmosphere' \"$d/nml\" nhyd_model config_dt 590.0 && ${EXPECT_S} \"the CAM radiation with a step one day or more after the start and a config_dt that is not a whole number of minutes\" '${EXE}' run '${REF_RGCAM}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 148 --every 0")
# the deep-soil end of a common year (yrday = 365): RGSST's init and steps namelist moved to 2026-12-31 with
# config_dt = 595 s (an end of a day at 00:00, the end of the year at 23:57:55)
cppmpas_refusal(deepsoil_common_year
  "${EDIT_INIT_S} '${REF_RGSST}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-12-31_00:00:00 && sed 's/2026-10-12_00:00:00/2026-12-31_00:00:00/' '${REF_RGSST}/steps/namelist.atmosphere' > \"$d/a.nml\" && grep -q 2026-12-31_00:00 \"$d/a.nml\" && ${EDIT_NML_RS} \"$d/a.nml\" \"$d/nml\" nhyd_model config_dt 595.0 && ${EXPECT_S} \"config_deepsoiltemp_update = true with the end of the year at 2026-12-31_23:57:55 in a common year\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" --sfc-streams '${REF_RGSST}/steps/streams.atmosphere' --sfc-dir '${REF_RGSST}/sfc' ${RG_ARGS} --steps 150 --every 0")
# fine grids (RGCP's steps namelist with config_len_disp 5, 6 and 10 km on x1.10242): the surface layer's subgrid
# wind, Grell-Freitas's plume fraction, MYNN's scale awareness (physics/mpas_atmphys_control.cpp check_physics_on_mesh)
foreach(spec "5000|config_sfclayer_scheme = 'sf_mynn' with a cell whose dx" "6000|config_convection_scheme = 'cu_grell_freitas' with a cell whose dx"
             "10000|config_pbl_scheme = 'bl_mynn' with a cell whose dx")
  string(REPLACE "|" ";" f "${spec}")
  list(GET f 0 len)
  list(GET f 1 msg)
  cppmpas_refusal(fine_dx_${len}
    "${EDIT_NML_RS} '${REF_RGCP}/steps/namelist.atmosphere' \"$d/nml\" nhyd_model config_len_disp ${len}.0 && ${EXPECT_S} \"${msg}\" '${EXE}' run '${REF_RGCP}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/nml\" ${RGCP_ARGS} --steps 1 --every 0")
endforeach()
# Kain-Fritsch (RGCPKF's namelist) at 120 km: its references have cells of 240 km (its closure time)
cppmpas_refusal(fine_dx_RGCPKF_120000
  "${EDIT_NML_RS} '${CMAKE_SOURCE_DIR}/tests/namelists/RGCPKF/steps/namelist.atmosphere' \"$d/nml\" nhyd_model config_len_disp 120000.0 && ${EXPECT_S} \"config_convection_scheme = 'cu_kain_fritsch' with a cell whose dx (config_len_disp / meshDensity**0.25) is below 240 km\" '${EXE}' run '${REF_RGCP}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/nml\" ${RGCP_ARGS} --steps 1 --every 0")
# Thompson's microphysics top below the model top: RGCP's init with its layers 1.6 times as thick (rdzw / 1.6, dzu
# * 1.6: the 30 km top at 48 km for physics_init's mp_top_level, below the 50 km atm_compute_damping_coefs refuses)
cppmpas_refusal(thompson_mp_top
  "${EDIT_INIT_S} '${REF_RGCP}/init/x1.10242.init.nc' \"$d/a.nc\" scale rdzw 0.625 && ${EDIT_INIT_S} \"$d/a.nc\" \"$d/init.nc\" scale dzu 1.6 && ${EXPECT_S} \"run: mp_thompson with mp_top_level\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RGCP}/steps/namelist.atmosphere' ${RGCP_ARGS} --steps 1 --every 0")
# the land-use dataset USGS (RG's init with mminlu = 'USGS'): physics_core_init
cppmpas_refusal(mminlu_usgs
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" text mminlu USGS && ${EXPECT_S} \"the land-use dataset mminlu = 'USGS' (not MODIFIED_IGBP_MODIS_NOAH) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 0")

# GPU build: RGCPTHAG (the GOCART aerosols with convection_permitting) has no GPU run; refused there. Runs in a GPU
# session (tests/gpu_test.py skips it without a device)
add_test(NAME gpu_err_RGCPTHAG COMMAND ${PY} ${T}/gpu_test.py ${GEXE} -- ${PY} ${T}/expect_error.py
  "mp_thompson_aerosols with the init's GOCART aerosols and convection_permitting (RGCPTHAG) has no verified port in the GPU build"
  ${GEXE} run ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/init/x1.10242.init.nc ${W}/gpu_err_RGCPTHAG
  --namelist ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/steps/namelist.atmosphere --steps 1
  --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --tables ${CPPMPAS_MPAS_TABLES} --rrtmg ${CPPMPAS_CPPWRF_RRTMG}
  --thompson ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/tables)
cppmpas_gpu_props(gpu_err_RGCPTHAG FIXTURES_REQUIRED inputs)
# GPU build: a restart with convection_permitting from RGCPTHAG's 12:10 checkpoint of its GOCART cold start (made by
# MPAS): its nwfa2d over the aerosol profile's is 0.12 .. 399, outside 1/2 .. 2, refused before anything is written
# (tools/cppmpas.cpp run, phys::aerosol_emission_profile_ratio; the CPU FP64 build does not take this branch)
add_test(NAME gpu_err_RGCPTHAG_restart COMMAND ${PY} ${T}/gpu_test.py ${GEXE} -- ${CMAKE_COMMAND} -E env sh -c
  "d='${W}/gpu_err_RGCPTHAG_restart' && rm -rf \"$d\" && mkdir -p \"$d/out\" && '${Python3_EXECUTABLE}' -I '${T}/expect_error.py' \"a restart with mp_thompson_aerosols from a checkpoint whose nwfa2d is not that of MPAS's aerosol profiles\" '${GEXE}' run '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/forecast/restart.2026-10-12_12.10.00.nc' \"$d/out\" --namelist '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/restart/namelist.atmosphere' --steps 1 --every 0 --scalars qv,qc,qr,qi,qs,qg,ni,nr,nc,nifa,nwfa --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --thompson '${CPPMPAS_REFS_DIR}/mpas842-dbl-rgcpthag-001/RGCPTHAG/tables' && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_gpu_props(gpu_err_RGCPTHAG_restart FIXTURES_REQUIRED inputs)

# The attributes of a field read from the input or restart file (io/mpas_writer.cpp field_atts): MPAS writes the
# field's Registry attribute list, in Registry order, with the values the file has (mpas_io_streams.F:4315-4363); the
# file's own order and its other attributes are not written. The checkpoint's field with its attributes reversed, each
# text value changed and an extra attribute (tests/field_atts.py), restarted with no step and written at 0: MW's u (a
# state field) and RGR's skintemp (a physics field of the pools); an attribute that is a number where the Registry's
# is text is refused
set(FATTS ${Python3_EXECUTABLE} -I ${T}/field_atts.py)
string(REPLACE ";" " " FATTS_S "${FATTS}")
add_test(NAME dycore_MW_field_atts COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/dycore_MW_field_atts'; rm -rf \"$d\"; mkdir -p \"$d/out\"; ${FATTS_S} edit '${RST_MW}' \"$d/restart.0000-01-01_00.30.06.nc\" u && '${EXE}' run \"$d/restart.0000-01-01_00.30.06.nc\" \"$d/out\" --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields u && ${FATTS_S} check \"$d/restart.0000-01-01_00.30.06.nc\" \"$d/out/state.0000-01-01_00.30.06.nc\" u units,long_name")
add_test(NAME dycore_RGR_field_atts COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/dycore_RGR_field_atts'; rm -rf \"$d\"; mkdir -p \"$d/out\"; ${FATTS_S} edit '${REF_RGR}/forecast/restart.2026-10-12_01.10.00.nc' \"$d/restart.2026-10-12_01.10.00.nc\" skintemp && '${EXE}' run \"$d/restart.2026-10-12_01.10.00.nc\" \"$d/out\" --namelist '${REF_RGR}/restart/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields skintemp && ${FATTS_S} check \"$d/restart.2026-10-12_01.10.00.nc\" \"$d/out/state.2026-10-12_01.10.00.nc\" skintemp units,long_name")
cppmpas_refusal(field_atts_numeric
  "${FATTS_S} numeric '${RST_MW}' \"$d/restart.0000-01-01_00.30.06.nc\" u units && ${EXPECT_S} \"attribute u:units of the input file is not text (the Registry's is): no verified port\" '${EXE}' run \"$d/restart.0000-01-01_00.30.06.nc\" \"$d/out\" --namelist '${NML_RST_MW}' --steps 0 --every 0 --write-at 0 --write-fields u")
set_tests_properties(dycore_MW_field_atts dycore_RGR_field_atts PROPERTIES FIXTURES_REQUIRED work_dir TIMEOUT 1800)

# Noah-MP's soil composition absent from the init file (RGNMP's init without soilcomp and soilcl1-4, which
# config_noahmp_iopt_soil = 1 reads nowhere, mpas_atmphys_lsm_noahmpinit.F:309-320), its dimension nSoilComps kept:
# MPAS warns, keeps the fields its sf_noahmp_in package allocated at their Registry default 0 and writes them where a
# stream names them. RGNMP's steps run (10 steps): every step file equals rgnmp-001's (tests/dycore_compare.py, 165
# variables; the --write-at file moved aside first), and the five fields written at step 10 hold +0
# (io/mpas_reader.cpp read_stream_pools)
set(DROP ${Python3_EXECUTABLE} -I ${T}/drop_fields.py)
string(REPLACE ";" " " DROP_S "${DROP}")
set(_r ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgnmp-001/RGNMP)
set(_soil soilcomp,soilcl1,soilcl2,soilcl3,soilcl4)
add_test(NAME dycore_RGNMP_soil_absent COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/dycore_RGNMP_soil_absent'; rm -rf \"$d\"; mkdir -p \"$d/out\" \"$d/w\"; ${DROP_S} drop '${_r}/init/x1.10242.init.nc' \"$d/x1.10242.init.nc\" ${_soil}; '${EXE}' run \"$d/x1.10242.init.nc\" \"$d/out\" --namelist '${_r}/steps/namelist.atmosphere' --steps 10 --write-at 10 --write-fields ${_soil} ${RG_ARGS}; mv \"$d\"/out/state.*.nc \"$d/w/\"; '${Python3_EXECUTABLE}' -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${_r}/steps' \"$d/out\" \"$d/compare.json\" 165; set -- \"$d\"/w/state.*.nc; test $# -eq 1; ${DROP_S} zero \"$1\" ${_soil}")
set_tests_properties(dycore_RGNMP_soil_absent PROPERTIES FIXTURES_REQUIRED work_dir TIMEOUT 3600)
# the same init without nSoilComps too: MPAS stops before it reads a field (mpas_bootstrapping.F:629-640, an active
# field of the input stream dimensioned by a dimension the file lacks); refused, nothing written
cppmpas_refusal(input_dim_absent
  "${DROP_S} drop '${_r}/init/x1.10242.init.nc' \"$d/x1.10242.init.nc\" ${_soil} nSoilComps && ${EXPECT_S} \"At least one fields to be read from the 'input' stream is dimensioned by 'nSoilComps', but the 'nSoilComps' dimension is not defined in the file\" '${EXE}' run \"$d/x1.10242.init.nc\" \"$d/out\" --namelist '${_r}/steps/namelist.atmosphere' --steps 1 --every 1 ${RG_ARGS} && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a restart file without isltyp (RGNMP's 12:00 checkpoint): MPAS keeps the default 0 and its first physics step reads
# the soil tables at index 0 (the range checks run on a cold start only); refused, nothing written
cppmpas_refusal(restart_field_absent
  "${DROP_S} drop '${_r}/forecast/restart.2026-10-12_12.00.00.nc' \"$d/restart.2026-10-12_12.00.00.nc\" isltyp && ${EXPECT_S} \"the restart stream reads isltyp, which the file lacks\" '${EXE}' run \"$d/restart.2026-10-12_12.00.00.nc\" \"$d/out\" --namelist '${_r}/restart/namelist.atmosphere' --steps 1 --every 1 ${RG_ARGS} && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a restart file without an active scalar constituent (RGNMP's 12:00 checkpoint without qc): read_mpas_restart refuses
# it before anything is written (io/mpas_restart.cpp)
cppmpas_refusal(restart_scalar_absent
  "${DROP_S} drop '${_r}/forecast/restart.2026-10-12_12.00.00.nc' \"$d/restart.2026-10-12_12.00.00.nc\" qc && ${EXPECT_S} \"the restart stream reads qc, which the file lacks\" '${EXE}' run \"$d/restart.2026-10-12_12.00.00.nc\" \"$d/out\" --namelist '${_r}/restart/namelist.atmosphere' --steps 1 --every 1 ${RG_ARGS} && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")

# Refusals that a run met only at a step after the start (after step 0's files): asked before the run now
# (tools/cppmpas.cpp), each with nothing written
# t_isobaric alone at --write-at 1 (RG): MPAS's isobaric diagnostics read their temperature array uninitialised
cppmpas_refusal(write_fields_t_isobaric
  "${EXPECT_S} \"run: --write-fields with t_isobaric / meanT_500_300 but no temperature_*hPa, relhum_*hPa, dewpoint_*hPa or mslp field\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 --write-at 1 --write-fields t_isobaric && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the same with --streams: a stream every 10 min with t_isobaric alone (RG's forecast streams, 10 min): at the start the
# diagnostics stream writes mslp too, at 00:10 the added stream alone rings
cppmpas_refusal(streams_t_isobaric
  "cp '${REF_RG}/forecast/'stream_list.* \"$d/\" && sed 's|</streams>|<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y-$M-$D_$h.$m.$s.nc\" output_interval=\"0_00:10:00\"><var name=\"t_isobaric\"/></stream>\\n</streams>|' '${REF_RG}/forecast/streams.atmosphere' > \"$d/streams.atmosphere\" && grep -q 'name=\"t_isobaric\"' \"$d/streams.atmosphere\" && ${EDIT_NML_RS} '${REF_RG}/forecast/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_run_duration \"'0_00:10:00'\" && ${EXPECT_S} \"run --streams: the streams written at 2026-10-12_00:10:00 have t_isobaric / meanT_500_300 but no\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/namelist.atmosphere\" --streams \"$d/streams.atmosphere\" ${RG_ARGS} --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# an input attribute without a verified port at --write-at 1 (MW's checkpoint with zgrid:units a number; zgrid is in
# no step file, so step 0's would be written first)
cppmpas_refusal(field_atts_numeric_later
  "${FATTS_S} numeric '${RST_MW}' \"$d/restart.0000-01-01_00.30.06.nc\" zgrid units && ${EXPECT_S} \"attribute zgrid:units of the input file is not text (the Registry's is): no verified port\" '${EXE}' run \"$d/restart.0000-01-01_00.30.06.nc\" \"$d/out\" --namelist '${NML_RST_MW}' --steps 1 --every 1 --write-at 1 --write-fields zgrid && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a field named twice in --write-fields (MW, --write-at 1)
cppmpas_refusal(write_fields_twice
  "${EXPECT_S} \"history: field u is listed twice\" '${EXE}' run '${INIT_MW}' \"$d/out\" --namelist '${REF_MW}/steps/namelist.atmosphere' --steps 1 --every 1 --write-at 1 --write-fields u,theta,u && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# an output stream whose every field belongs to an inactive package (Noah-MP's tvxy in RG's sf_noah run)
cppmpas_refusal(streams_package_emptied
  "cp '${REF_RG}/forecast/'stream_list.* \"$d/\" && sed 's|</streams>|<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y-$M-$D_$h.$m.$s.nc\" output_interval=\"0_00:10:00\"><var name=\"tvxy\"/></stream>\\n</streams>|' '${REF_RG}/forecast/streams.atmosphere' > \"$d/streams.atmosphere\" && grep -q 'name=\"tvxy\"' \"$d/streams.atmosphere\" && ${EDIT_NML_RS} '${REF_RG}/forecast/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_run_duration \"'0_00:10:00'\" && ${EXPECT_S} \"run --streams: stream 'extra' writes at 2026-10-12_00:00:00 but none of its fields is active in this run\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/namelist.atmosphere\" --streams \"$d/streams.atmosphere\" ${RG_ARGS} --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a constituent named alone in a stream (<var name=\"qv\"/>): MPAS's stream manager rejects the streams file
cppmpas_refusal(stream_var_constituent
  "cp '${REF_RG}/forecast/'stream_list.* \"$d/\" && sed 's|</streams>|<stream name=\"extra\" type=\"output\" filename_template=\"extra.$Y-$M-$D_$h.$m.$s.nc\" output_interval=\"0_00:10:00\"><var name=\"qv\"/></stream>\\n</streams>|' '${REF_RG}/forecast/streams.atmosphere' > \"$d/streams.atmosphere\" && grep -q 'name=\"qv\"' \"$d/streams.atmosphere\" && ${EDIT_NML_RS} '${REF_RG}/forecast/namelist.atmosphere' \"$d/namelist.atmosphere\" nhyd_model config_run_duration \"'0_00:10:00'\" && ${EXPECT_S} \"streams: field 'qv' of stream 'extra' is a constituent of the var_array 'scalars'\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/namelist.atmosphere\" --streams \"$d/streams.atmosphere\" ${RG_ARGS} --every 0 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the lbc_in file of the first step's read missing (RGL's steps run with the start's file only)
cppmpas_refusal(lbc_file_missing
  "mkdir -p \"$d/lbc\" && cp '${REF_RGL}/lbc/lbc.2026-10-12_00.00.00.nc' \"$d/lbc/\" && ${EXPECT_S} \": cannot open: \" '${EXE}' run '${REF_RGL}/init/rgl.init.nc' \"$d/out\" --namelist '${REF_RGL}/steps/namelist.atmosphere' --lbc-streams '${REF_RGL}/steps/streams.atmosphere' --lbc-dir \"$d/lbc\" ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# UGWP's tapered drag below 13 km (RGNGW's steps namelist with config_len_disp 12 km)
cppmpas_refusal(ugwp_fine_dx
  "${EDIT_NML_RS} '${REF_RGNGW}/steps/namelist.atmosphere' \"$d/nml\" nhyd_model config_len_disp 12000.0 && ${EXPECT_S} \"config_gwdo_scheme = 'bl_ugwp_gwdo' with a cell whose dx (config_len_disp / meshDensity**0.25) is below 13 km\" '${EXE}' run '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 1 --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package' && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the CAM radiation in 2101, past its co2 data (RGCAM's init and steps namelist moved to 2101)
cppmpas_refusal(cam_year
  "${EDIT_INIT_S} '${REF_RGCAM}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2101-10-12_00:00:00 && sed 's/2026-10-12_00:00:00/2101-10-12_00:00:00/' '${REF_RGCAM}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2101-10-12_00:00:00 \"$d/nml\" && ${EXPECT_S} \"the CAM radiation in the year 2101\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# OZONE_PLEV.TBL's first two pressures swapped (the reference tables otherwise): RRTMG LW's o3vmr diagnostic
cppmpas_refusal(ozone_plev_unordered
  "mkdir -p \"$d/tables\" && ln -s '${CPPMPAS_MPAS_TABLES}'/* \"$d/tables/\" && rm \"$d/tables/OZONE_PLEV.TBL\" && '${Python3_EXECUTABLE}' -I -c 'import sys; t = open(sys.argv[1]).read().split(); t[0], t[1] = t[1], t[0]; open(sys.argv[2], \"w\").write(chr(10).join(t) + chr(10))' '${CPPMPAS_MPAS_TABLES}/OZONE_PLEV.TBL' \"$d/tables/OZONE_PLEV.TBL\" && ${EXPECT_S} \"OZONE_PLEV.TBL's pressures not ordered\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --tables \"$d/tables\" --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# RRTMG LW's 128-layer cap with a high pressure at the model top (RG's init with rho times 20: 184 LW layers):
# refused before step 0 is written (physics/mpas_atmphys_levels.cpp check_rrtmg_lw_layers)
cppmpas_refusal(rrtmg_lw_layers
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" scale rho 20 && ${EXPECT_S} \"config_radt_lw_scheme = 'rrtmg_lw' with \" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a physics suite with a level count other than the 55 of every reference with one (RG's and RGCP's inits cut to 54
# levels), and Kessler with one other than SC's 40 (cut to 39), accepted in FP64 without a comparison up to 1.2.1
# (core_atmosphere/atm_dycore.cpp check_dycore_supported)
cppmpas_refusal(suite_levels
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" levels 54 && ${EXPECT_S} \"config_physics_suite = 'mesoscale_reference' with nVertLevels = 54 (every reference with a physics suite has 55 levels) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(suite_levels_cp
  "${EDIT_INIT_S} '${REF_RGCP}/init/x1.10242.init.nc' \"$d/init.nc\" levels 54 && ${EXPECT_S} \"config_physics_suite = 'convection_permitting' with nVertLevels = 54 (every reference with a physics suite has 55 levels) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RGCP}/steps/namelist.atmosphere' ${RGCP_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(kessler_levels
  "${EDIT_INIT_S} '${INIT_SC}' \"$d/init.nc\" levels 39 && ${EXPECT_S} \"config_microp_scheme = 'mp_kessler' with nVertLevels = 39 (every reference with Kessler has 40 levels) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# a physics suite with a model top other than the 30 km of every reference with one (RG's init with zgrid times 0.9: 27 km;
# RGCP's times 1.001: 30030 m), accepted in both precisions without a comparison up to 1.2.1 (core_atmosphere/atm_dycore.cpp
# check_model_top_supported)
cppmpas_refusal(suite_top
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" scale zgrid 0.9 && ${EXPECT_S} \"config_physics_suite = 'mesoscale_reference' with the model top at 27000.000000 m (every reference with a physics suite has it at 30000 m) has no verified port\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(suite_top_cp
  "${EDIT_INIT_S} '${REF_RGCP}/init/x1.10242.init.nc' \"$d/init.nc\" scale zgrid 1.001 && ${EXPECT_S} \"config_physics_suite = 'convection_permitting' with the model top at 300\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RGCP}/steps/namelist.atmosphere' ${RGCP_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# Kessler with a model top other than SC's 20 km (zgrid times 1.1: 22 km)
cppmpas_refusal(kessler_top
  "${EDIT_INIT_S} '${INIT_SC}' \"$d/init.nc\" scale zgrid 1.1 && ${EXPECT_S} \"config_microp_scheme = 'mp_kessler' with the model top at 22000\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_SC}/steps/namelist.atmosphere' --scalars qv,qc,qr --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# cold-start init file lacking ivgtyp (sf_noah with default config_sfc_snowalbedo = true): refused before step 0
cppmpas_refusal(input_ivgtyp_absent
  "${DROP_S} drop '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" ivgtyp && ${EXPECT_S} \"IVGTYP below 1 on a land cell\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# cold-start init file lacking xland (defaults to 0, neither 1 nor 2): refused before step 0
cppmpas_refusal(input_xland_absent
  "${DROP_S} drop '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" xland && ${EXPECT_S} \"neither 1 nor 2; missing from the input file\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# the surface stream's file missing with config_sst_update = true (RGSST's steps run with an empty --sfc-dir):
# refused before step 0 is written (io/mpas_streams.cpp check_surface_reads)
cppmpas_refusal(surface_file_missing
  "mkdir -p \"$d/sfc\" && ${EXPECT_S} \"x1.10242.sfc_update.nc: cannot open: \" '${EXE}' run '${REF_RGSST}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGSST}/steps/namelist.atmosphere' --sfc-streams '${REF_RGSST}/steps/streams.atmosphere' --sfc-dir \"$d/sfc\" ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# nMonths != 12 in the init file (RG's init with nMonths cut to 6): refused before step 0 is written
cppmpas_refusal(nmonths_not_12
  "'${Python3_EXECUTABLE}' -I -c 'import sys, netCDF4 as nc; a = nc.Dataset(sys.argv[1]); b = nc.Dataset(sys.argv[2], \"w\", format=a.data_model); a.set_auto_maskandscale(False); a.set_auto_chartostring(False); b.setncatts({k: a.getncattr(k) for k in a.ncattrs()}); [b.createDimension(n, None if d.isunlimited() else (6 if n == \"nMonths\" else len(d))) for n, d in a.dimensions.items()]; [(o := b.createVariable(n, v.dtype, v.dimensions), o.setncatts({k: v.getncattr(k) for k in v.ncattrs()}), o.set_auto_maskandscale(False), o.set_auto_chartostring(False), o.__setitem__(Ellipsis, v[tuple(slice(0, 6 if d == \"nMonths\" else len(a.dimensions[d])) for d in v.dimensions)] if v.dimensions else v[...])) for n, v in a.variables.items()]; a.close(); b.close()' '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" && ${EXPECT_S} \"physics_core_init: nMonths = 6 != 12\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# RG's init with the first cell's lowest interface at -1000 m (a lowest layer far above 300 m: New Tiedtke's undefined
# itopde, cu_ntiedtke.F90:2616-2648) and at 29900 m (interface nVertLevels-2 less than 500 m above it: YSU get_pblh past its exit safeguard,
# bl_ysu.F90:1625-1686): physics/mpas_atmphys_levels.cpp check_physics_column_heights, before anything is written
# (--every 1: a refusal after step 0 would leave step_0000.nc in out/)
cppmpas_refusal(ntiedtke_bottom_layer
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" set zgrid -1000 && ${EXPECT_S} \"config_convection_scheme = 'cu_ntiedtke' with a lowest layer 300 m or thicker\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
cppmpas_refusal(ysu_low_top
  "${EDIT_INIT_S} '${REF_RG}/init/x1.10242.init.nc' \"$d/init.nc\" set zgrid 29900 && ${EXPECT_S} \"config_pbl_scheme = 'bl_ysu' with interface nVertLevels-2 at most 500 m above the ground\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 1 --every 1 && entries=$(ls -A \"$d/out\") && test -z \"$entries\"")
# RGNMP's steps 0-2 with its NoahmpTable.TBL written in other forms that gfortran's namelist read gives the same
# values (CSOIL_DATA 2.00D+6, SLOPE_DATA's last two values as 2*0.0, a second SLOPE_DATA assignment with a null first
# value and the stock second, NROOT's first MODIS value, the group RGNMP's MODIFIED_IGBP_MODIS_NOAH land use reads, as
# 0.4D+1): the table is read as MPAS reads it
# (physics/mpas_atmphys_driver_lsm_noahmp.cpp noahmp_table_as_read, the rewritten copy read by the shared reader), so
# the steps are rgnmp-001's
set(_r ${CPPMPAS_REFS_DIR}/mpas842-dbl-rgnmp-001/RGNMP)
add_test(NAME dycore_RGNMP_table_forms COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/dycore_RGNMP_table_forms'; rm -rf \"$d\"; mkdir -p \"$d/out\" \"$d/tables\"; for f in '${CPPMPAS_MPAS_TABLES}'/*; do ln -s \"$f\" \"$d/tables/\"; done; rm \"$d/tables/NoahmpTable.TBL\"; sed -e 's/^ CSOIL_DATA   = 2.00E+6 / CSOIL_DATA   = 2.00D+6 /' -e 's/^\\( SLOPE_DATA   = 0.1, 0.6, 1.0, 0.35, 0.55, 0.8, 0.63,\\) 0.0, 0.0 /\\1 2*0.0 \\n SLOPE_DATA = , 0.6 /' -e 's/^ NROOT    =     4,/ NROOT    =     0.4D+1,/' '${CPPMPAS_MPAS_TABLES}/NoahmpTable.TBL' > \"$d/tables/NoahmpTable.TBL\"; grep -q 'CSOIL_DATA   = 2.00D+6' \"$d/tables/NoahmpTable.TBL\"; grep -q '0.63, 2\\*0.0' \"$d/tables/NoahmpTable.TBL\"; grep -q '^ SLOPE_DATA = , 0.6' \"$d/tables/NoahmpTable.TBL\"; grep -q '^ NROOT    =     0.4D+1,      4,' \"$d/tables/NoahmpTable.TBL\"; '${EXE}' run '${_r}/init/x1.10242.init.nc' \"$d/out\" --namelist '${_r}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --tables \"$d/tables\" --rrtmg '${CPPMPAS_CPPWRF_RRTMG}' --steps 2; '${Python3_EXECUTABLE}' -I '${T}/dycore_compare.py' '${CPPMPAS_MPAS_COMPARE}' '${_r}/steps' \"$d/out\" \"$d/compare.json\" 45 --first 3")
set_tests_properties(dycore_RGNMP_table_forms PROPERTIES FIXTURES_REQUIRED inputs TIMEOUT 1800)
