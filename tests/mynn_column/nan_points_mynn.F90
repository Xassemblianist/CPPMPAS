! SPDX-License-Identifier: GPL-3.0-or-later
! The Fortran side of nan_points_mynn_ref.cpp: bl_mynn_init as MPAS's init_pbl calls it (mpas_atmphys_driver_pbl.F
! 746-747, mpas_atmphys_constants) and DMP_mf with the arguments bl_mynn_run passes for the scalar plumes (chemistry
! off: one zero species, mix_chem false; qc and qi present, no number concentrations, spp_pbl 0). Compiled by
! run_check.sh against the module files of build_ref.sh; it only moves data.
subroutine npm_init() bind(C, name='npm_init')
  use mpas_atmphys_constants
  use bl_mynn, only: bl_mynn_init
  implicit none
  character(len=512) :: errmsg
  integer :: errflg
  call bl_mynn_init(cp,cpv,cice,cliq,ep_1,ep_2,gravity,karman,P0,R_d,R_v,svp1,svp2,svp3,svpt0, &
                    xlf,xls,xlv,errmsg,errflg)
end subroutine npm_init

subroutine npm_dmp(kte, dt, zw, dz, p, rho, mom, tke, scal, u, v, w, th, thl, thv, tk, qt, qv, qc, qke, &
                   qnc, qni, qnwfa, qnifa, qnbca, exner, vt, vq, sgm, ust, flt, fltv, flq, flqv, pblh, kpbl, dx, &
                   landsea, ts, edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, s_aw, s_awthl, s_awqt, &
                   s_awqv, s_awqc, s_awu, s_awv, s_awqke, s_awqnc, s_awqni, s_awqnwfa, s_awqnifa, s_awqnbca, &
                   sub_thl, sub_sqv, sub_u, sub_v, det_thl, det_sqv, det_sqc, det_u, det_v, qc_bl1d, cldfra_bl1d, &
                   qc_bl1d_old, cldfra_bl1d_old, psig_shcu, maxwidth, ktop, maxmf, ztop, rstoch) bind(C, name='npm_dmp')
  use ccpp_kind_types, only: kind_phys
  use bl_mynn_subroutines, only: dmp_mf
  implicit none
  integer, value :: kte
  integer, intent(in) :: mom, tke, scal, kpbl
  real(kind_phys), intent(in) :: dt, ust, flt, fltv, flq, flqv, pblh, dx, landsea, ts, psig_shcu
  real(kind_phys), dimension(kte+1) :: zw, s_aw, s_awthl, s_awqt, s_awqv, s_awqc, s_awu, s_awv, s_awqke, s_awqnc, &
       s_awqni, s_awqnwfa, s_awqnifa, s_awqnbca
  real(kind_phys), dimension(kte) :: dz, p, rho, u, v, w, th, thl, thv, tk, qt, qv, qc, qke, qnc, qni, qnwfa, &
       qnifa, qnbca, exner, vt, vq, sgm, edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, sub_thl, sub_sqv, &
       sub_u, sub_v, det_thl, det_sqv, det_sqc, det_u, det_v, qc_bl1d, cldfra_bl1d, qc_bl1d_old, cldfra_bl1d_old, &
       rstoch
  real(kind_phys) :: maxwidth, maxmf, ztop
  integer :: ktop
  real(kind_phys) :: chem1(kte, 1), s_awchem1(kte+1, 1)
  logical :: lmom, ltke, lscal, fqc, fqi, fqnc, fqni, fqnwfa, fqnifa, fqnbca
  lmom = mom /= 0; ltke = tke /= 0; lscal = scal /= 0
  fqc = .true.; fqi = .true.; fqnc = .false.; fqni = .false.; fqnwfa = .false.; fqnifa = .false.; fqnbca = .false.
  chem1 = 0.; s_awchem1 = 0.
  call dmp_mf(1, 1, kte, dt, zw, dz, p, rho, lmom, ltke, lscal, u, v, w, th, thl, thv, tk, qt, qv, qc, qke, &
       qnc, qni, qnwfa, qnifa, qnbca, exner, vt, vq, sgm, ust, flt, fltv, flq, flqv, pblh, kpbl, dx, landsea, ts, &
       edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, s_aw, s_awthl, s_awqt, s_awqv, s_awqc, s_awu, s_awv, &
       s_awqke, s_awqnc, s_awqni, s_awqnwfa, s_awqnifa, s_awqnbca, sub_thl, sub_sqv, sub_u, sub_v, det_thl, &
       det_sqv, det_sqc, det_u, det_v, 1, chem1, s_awchem1, .false., qc_bl1d, cldfra_bl1d, qc_bl1d_old, &
       cldfra_bl1d_old, fqc, fqi, fqnc, fqni, fqnwfa, fqnifa, fqnbca, psig_shcu, maxwidth, ktop, maxmf, ztop, &
       0, rstoch)
end subroutine npm_dmp
