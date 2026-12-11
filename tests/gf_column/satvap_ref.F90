! SPDX-License-Identifier: GPL-3.0-or-later
! MPAS's own satvap (module_cu_gf.mpas.F, GF:4126-4149, built with MPAS single's flags by satvap_check.sh) on the
! binary32 temperatures of standard input (one bit pattern per line, an integer): one line "bits satvap-bits" each.
program satvap_ref
  use module_cu_gf, only: satvap
  implicit none
  integer :: b, e, ios
  real :: t
  do
    read(*, *, iostat=ios) b
    if (ios /= 0) exit
    t = transfer(b, t)
    e = transfer(satvap(t), e)
    write(*, '(i0, 1x, i0)') b, e
  end do
end program satvap_ref
