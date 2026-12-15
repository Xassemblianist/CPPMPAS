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
# the converse: a pool field outside the default streams that a physics port keeps in the pools (MYNN's TKE budget
# dqke with RGCP's convection_permitting, which the RGMY* streams write) is written, not refused
add_test(NAME write_fields_port_pool COMMAND ${CMAKE_COMMAND} -E env sh -c
  "set -e; d='${W}/write_fields_port_pool'; rm -rf \"$d\"; mkdir -p \"$d/out\"; '${EXE}' run '${REF_RGCP}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGCP}/steps/namelist.atmosphere' ${RGCP_ARGS} --steps 0 --every 0 --write-at 0 --write-fields u,dqke")
set_tests_properties(write_fields_port_pool PROPERTIES FIXTURES_REQUIRED inputs)
cppmpas_refusal(write_fields_scratch
  "${EXPECT_S} \"variable 'tend_ru_physics' has persistence=\\\"scratch\\\"\" '${EXE}' run '${REF_RG}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RG}/steps/namelist.atmosphere' ${RG_ARGS} --steps 0 --every 0 --write-at 0 --write-fields tend_ru_physics")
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
  "mkdir -p \"$d/ngw\" && ${EDIT_INIT_S} '${REF_RGNGW}/package/ugwp_limb_tau.nc' \"$d/ngw/ugwp_limb_tau.nc\" add DAYS -90 && ${EXPECT_S} \"config_ngw_scheme = true with a julian day outside DAYS(1) .. DAYS(ndays)\" '${EXE}' run '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/out\" --namelist '${REF_RGNGW}/steps/namelist.atmosphere' ${RG_ARGS} --steps 145 --every 0 --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package'")
# December 14 .. January 17 in a configuration no year-end reference runs (tools/cppmpas.cpp, phys::year_end_set):
# RGNGW's init and steps namelist moved to 2026-12-30 (the non-stationary drag across the year end, no RGNGWYE)
cppmpas_refusal(year_end_ngw
  "${EDIT_INIT_S} '${REF_RGNGW}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 2026-12-30_00:00:00 && sed 's/2026-10-12_00:00:00/2026-12-30_00:00:00/' '${REF_RGNGW}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 2026-12-30 \"$d/nml\" && ${EXPECT_S} \"a physics run that reaches 2026-12-30_00:00:00 (December 14 .. January 17) in a configuration no year-end reference runs\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 290 --every 0 --ugwp-streams '${REF_RGNGW}/steps/streams.atmosphere' --ugwp-oro-dir '${REF_RGNGW}/init' --ugwp-ngw-dir '${REF_RGNGW}/package'")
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
  "${EDIT_INIT_S} '${REF_RGCAM}/init/x1.10242.init.nc' \"$d/init.nc\" text xtime 1868-10-12_00:00:00 && sed 's/2026-10-12_00:00:00/1868-10-12_00:00:00/' '${REF_RGCAM}/steps/namelist.atmosphere' > \"$d/nml\" && grep -q 1868-10-12 \"$d/nml\" && ${EXPECT_S} \"(CO2 data of 1869 .. 2101 for the year and the next)\" '${EXE}' run \"$d/init.nc\" \"$d/out\" --namelist \"$d/nml\" ${RG_ARGS} --steps 1 --every 0")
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
