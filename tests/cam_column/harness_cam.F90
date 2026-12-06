! SPDX-License-Identifier: GPL-3.0-or-later
! Column driver of MPAS's own CAM radiation (cam_lw, cam_sw) with its cloudiness and ozone (run_check.sh, objects of
! tests/radiation_column/build_ref.sh): reads the pool arrays and the mpas_atmphys_vars arrays MPAS_to_physics fills
! from in.bin (tests/cam_column/columns_cam.py; the record reader of tests/radiation_column/harness.F90's module
! recio, compiled from that file), sets the module variables physics_run_init sets for the CAM schemes (one rank, one
! thread: its..ite = 1..nCellsSolve; mpas_atmphys_manager.F:713-731: cam_abs_dim1 = 4, cam_abs_dim2 = nVertLevels + 1,
! num_aerosols = 12, num_aerlevels = 29), runs physics_init's radiation initialisation (mpas_atmphys_init.F:397,
! 428-449: init_o3climatology, then init_radiation_sw, which calls camradinit once for cam_sw; CAM_ABS_DATA.DBL,
! CAM_AEROPT_DATA.DBL and OZONE_*.TBL from the working directory), then per step what physics_timetracker
! (mpas_atmphys_manager.F:199-212, 318-328: doabsems from the step's flag) and physics_driver
! (mpas_atmphys_driver.F:202-246) do for radiation, and writes columns.py's snapshots to out.bin.
program cam_column_ref
  use mpas_kind_types
  use mpas_pool_routines
  use mpas_derived_types
  use mpas_atmphys_vars
  use mpas_atmphys_manager, only: gmt, curr_julday, julday, year
  use mpas_atmphys_o3climatology, only: init_o3climatology
  use mpas_atmphys_driver_cloudiness, only: allocate_cloudiness, deallocate_cloudiness, driver_cloudiness
  use mpas_atmphys_driver_radiation_sw, only: allocate_radiation_sw, deallocate_radiation_sw, driver_radiation_sw, &
                                              init_radiation_sw
  use mpas_atmphys_driver_radiation_lw, only: allocate_radiation_lw, deallocate_radiation_lw, driver_radiation_lw
  use module_ra_cam_support, only: estbl, estblh2o, pcf, tmin, tmax, epsqs, tmelt, gravit, rga, gravmks, cpair, &
    epsilo, sslp, stebol, rgsslp, dpfo3, dpfco2, cplos, cplol, mwdry, mwco2, amd, amco2, p0, c16, c17, c26, c27, &
    mxaerl, ksul, wsul, gsul, ksslt, wsslt, gsslt, kcphil, wcphil, gcphil, kbg, wbg, gbg, kcphob, wcphob, gcphob, &
    kcb, wcb, gcb, kvolc, wvolc, gvolc, kdst, wdst, gdst, ah2onw, eh2onw, ah2ow, cn_ah2ow, cn_eh2ow, ln_ah2ow, ln_eh2ow
  use recio
  implicit none
  type(mpas_pool_type) :: configs, mesh, state, diag, diag_physics, atm_input, sfc_input, tend_physics
  type(dm_info) :: dminfo
  character(len=512) :: fin, fout
  integer :: hdr(10), nC, nV, nsteps, step
  integer, target :: d_nCells, d_nCellsSolve, d_nVertLevels, d_nOzn, d_nMonths, d_nAerLevels
  integer, target :: i_sul = 1, i_sslt = 2, i_dust1 = 3, i_dust2 = 4, i_dust3 = 5, i_dust4 = 6, i_ocpho = 7, &
                     i_bcpho = 8, i_ocphi = 9, i_bcphi = 10, i_bg = 11, i_volc = 12
  real(kind=RKIND), target :: len_disp
  logical, target :: o3clim_cfg, microp_re = .false.
  character(len=StrKIND), target :: microp = 'mp_wsm6', radt_lw = 'cam_lw', radt_sw = 'cam_sw', &
    radt_cld = 'cld_fraction', overlap = 'maximum_random', dcorrlen = 'constant'
  real(kind=RKIND), pointer :: tm(:,:)
  real(kind=RKIND) :: xtime_s

  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(10, file=trim(fin), access='stream', form='unformatted', status='old', convert='little_endian')
  call read_all(10)
  close(10)
  hdr = recs(rec_index('hdr'))%iv(1:10)
  nC = hdr(1); nV = hdr(2); nsteps = hdr(3)
  if (hdr(9) /= 1) stop 'in.bin is not a CAM case (hdr(9) /= 1)'
  o3clim_cfg = hdr(8) == 1
  len_disp = recs(rec_index('dtl'))%r(3)
  tm(1:5, 1:nsteps) => recs(rec_index('time'))%r

  d_nCells = nC + 1; d_nCellsSolve = nC; d_nVertLevels = nV; d_nOzn = hdr(4); d_nMonths = hdr(5); d_nAerLevels = 29
  call reg_i0('nCells', d_nCells); call reg_i0('nCellsSolve', d_nCellsSolve)
  call reg_i0('nVertLevels', d_nVertLevels); call reg_i0('nOznLevels', d_nOzn); call reg_i0('nMonths', d_nMonths)
  call reg_i0('nAerLevels', d_nAerLevels)
  call reg_i0('index_sul', i_sul); call reg_i0('index_sslt', i_sslt); call reg_i0('index_dust1', i_dust1)
  call reg_i0('index_dust2', i_dust2); call reg_i0('index_dust3', i_dust3); call reg_i0('index_dust4', i_dust4)
  call reg_i0('index_ocpho', i_ocpho); call reg_i0('index_bcpho', i_bcpho); call reg_i0('index_ocphi', i_ocphi)
  call reg_i0('index_bcphi', i_bcphi); call reg_i0('index_bg', i_bg); call reg_i0('index_volc', i_volc)
  call reg_cc('config_microp_scheme', microp); call reg_cc('config_radt_lw_scheme', radt_lw)
  call reg_cc('config_radt_sw_scheme', radt_sw); call reg_cc('config_radt_cld_scheme', radt_cld)
  call reg_cc('config_radt_cld_overlap', overlap); call reg_cc('config_radt_cld_dcorrlen', dcorrlen)
  call reg_cl('config_o3climatology', o3clim_cfg); call reg_cl('config_microp_re', microp_re)
  call reg_cr('config_len_disp', len_disp)

  ! physics_run_init (mpas_atmphys_manager.F:466-490, 661-669, 713-731, 737)
  ims = 1; ime = nC; jms = 1; jme = 1; kms = 1; kme = nV + 1
  ids = ims; ide = ime + 1; jds = jms; jde = jme + 1; kds = kms; kde = kme
  its = ims; ite = ime; jts = jms; jte = jme; kts = kms; kte = kme - 1
  dt_radtsw = recs(rec_index('dtl'))%r(1)
  dt_radtlw = recs(rec_index('dtl'))%r(2)
  dt_dyn = 600.0_RKIND
  num_months = d_nMonths
  num_oznlevels = d_nOzn
  doabsems = .false.
  cam_abs_dim1 = 4
  cam_abs_dim2 = nV + 1
  num_aerosols = 12
  num_aerLevels = d_nAerLevels
  has_reqc = 0; has_reqi = 0; has_reqs = 0
  f_qc = .true.; f_qr = .true.; f_qi = .true.; f_qs = .true.; f_qg = .true.

  allocate(pres_hyd_p(ims:ime,kms:kme,jms:jme), pres2_hyd_p(ims:ime,kms:kme,jms:jme), pi_p(ims:ime,kms:kme,jms:jme))
  allocate(t_p(ims:ime,kms:kme,jms:jme), t2_p(ims:ime,kms:kme,jms:jme), dz_p(ims:ime,kms:kme,jms:jme))
  allocate(pres_p(ims:ime,kms:kme,jms:jme), qv_p(ims:ime,kms:kme,jms:jme), qc_p(ims:ime,kms:kme,jms:jme))
  allocate(qi_p(ims:ime,kms:kme,jms:jme), qs_p(ims:ime,kms:kme,jms:jme), qr_p(ims:ime,kms:kme,jms:jme))
  allocate(qg_p(ims:ime,kms:kme,jms:jme), zmid_p(ims:ime,kms:kme,jms:jme), rho_p(ims:ime,kms:kme,jms:jme))
  pres_hyd_p = 0; pres2_hyd_p = 0; pi_p = 0; t_p = 0; t2_p = 0; dz_p = 0; pres_p = 0
  qv_p = 0; qc_p = 0; qi_p = 0; qs_p = 0; qr_p = 0; qg_p = 0; zmid_p = 0; rho_p = 0
  call setv('@pres_hyd_p', pres_hyd_p, nV); call setv('@pres2_hyd_p', pres2_hyd_p, nV + 1)
  call setv('@pi_p', pi_p, nV); call setv('@t_p', t_p, nV); call setv('@t2_p', t2_p, nV + 1)
  call setv('@dz_p', dz_p, nV); call setv('@pres_p', pres_p, nV)
  call setv('@qv_p', qv_p, nV); call setv('@qc_p', qc_p, nV); call setv('@qi_p', qi_p, nV); call setv('@qs_p', qs_p, nV)
  call setv('@qr_p', qr_p, nV); call setv('@qg_p', qg_p, nV); call setv('@zmid_p', zmid_p, nV)
  call setv('@rho_p', rho_p, nV)

  ! physics_init (mpas_atmphys_init.F:397, 428-449)
  if (o3clim_cfg) call init_o3climatology(mesh, atm_input)
  call init_radiation_sw(dminfo, configs, mesh, atm_input, diag, diag_physics, state, 1)

  open(11, file=trim(fout), access='stream', form='unformatted', status='replace', convert='little_endian')
  ! the module tables camradinit leaves (radini, radaeini, esinti / gestbl, aerosol_init, aer_optics_initialize)
  call marker(11, '#T', 0)
  call put(11, 't_estbl', estbl); call put(11, 't_estblh2o', estblh2o); call put(11, 't_pcf', pcf)
  call put(11, 't_scalars', [tmin, tmax, epsqs, tmelt, gravit, rga, gravmks, cpair, epsilo, sslp, stebol, rgsslp, &
    dpfo3, dpfco2, cplos, cplol, mwdry, mwco2, amd, amco2, p0, c16, c17, c26, c27, real(mxaerl, 8)])
  call put(11, 't_ksul', reshape(ksul, [size(ksul)])); call put(11, 't_wsul', reshape(wsul, [size(wsul)]))
  call put(11, 't_gsul', reshape(gsul, [size(gsul)])); call put(11, 't_ksslt', reshape(ksslt, [size(ksslt)]))
  call put(11, 't_wsslt', reshape(wsslt, [size(wsslt)])); call put(11, 't_gsslt', reshape(gsslt, [size(gsslt)]))
  call put(11, 't_kcphil', reshape(kcphil, [size(kcphil)])); call put(11, 't_wcphil', reshape(wcphil, [size(wcphil)]))
  call put(11, 't_gcphil', reshape(gcphil, [size(gcphil)]))
  call put(11, 't_opt19', [kbg, wbg, gbg, kcphob, wcphob, gcphob, kcb, wcb, gcb, kvolc, wvolc, gvolc])
  call put(11, 't_dst', [reshape(kdst, [size(kdst)]), reshape(wdst, [size(wdst)]), reshape(gdst, [size(gdst)])])
  call put(11, 't_h2o', [sum(ah2onw), sum(eh2onw), sum(ah2ow), sum(cn_ah2ow), sum(cn_eh2ow), sum(ln_ah2ow), &
    sum(ln_eh2ow), ah2onw(3,4,5,6,7), eh2onw(10,10,25,21,7), ln_eh2ow(1,1,1,1,1)])
  call marker(11, '#I', 0)
  call dump_all(11)
  do step = 1, nsteps
    xtime_s = tm(1, step)
    julday = nint(tm(2, step)); curr_julday = tm(3, step); gmt = tm(4, step); year = 2026
    doabsems = tm(5, step) == 1.0_RKIND
    call allocate_cloudiness
    call driver_cloudiness(configs, mesh, diag_physics, sfc_input, 1, nC)
    call allocate_radiation_sw(configs, xtime_s)
    call driver_radiation_sw(step, configs, mesh, state, 1, diag_physics, atm_input, sfc_input, tend_physics, &
                             xtime_s, 1, nC)
    call allocate_radiation_lw(configs, xtime_s)
    call driver_radiation_lw(xtime_s, configs, mesh, state, 1, diag_physics, atm_input, sfc_input, tend_physics, &
                             1, nC)
    call deallocate_cloudiness
    call deallocate_radiation_sw(configs)
    call deallocate_radiation_lw(configs)
    call marker(11, '#S', step)
    call dump_all(11)
  end do
  close(11)
contains
  subroutine put(u, name, a)  ! a record of columns.py's format: float64 (CAM's r8 tables), one dimension; kind 0 in
    ! the double build, 2 (float64 whatever the build's reals) in the single one
    integer, intent(in) :: u
    character(len=*), intent(in) :: name
    real(kind=8), intent(in) :: a(:)
    character(len=32) :: nm
    nm = name
    write(u) nm, merge(0_4, 2_4, RKIND == 8), 1_4, int(size(a), 4), 1_4, 1_4, 1_4, a
  end subroutine
  subroutine setv(name, a, nk)
    character(len=*), intent(in) :: name
    real(kind=RKIND), intent(inout) :: a(:,:,:)
    integer, intent(in) :: nk
    integer :: r
    r = rec_index(name)
    a(1:nC, 1:nk, 1) = reshape(recs(r)%r, [nC, nk])
  end subroutine
end program cam_column_ref
