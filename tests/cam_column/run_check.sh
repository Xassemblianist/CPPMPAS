#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The CAM radiation column check: MPAS's own camradinit, driver_cloudiness ('cld_fraction'), driver_radiation_sw
# ('cam_sw') and driver_radiation_lw ('cam_lw') with camrad (physics_wrf/module_ra_cam.F, module_ra_cam_support.F),
# built with the reference compiler and flags (tests/radiation_column/build_ref.sh), and CPPMPAS's (test_cam_column)
# on the same synthetic columns, compared bit for bit.
#   run_check.sh <mpas src> <MPAS build tables dir> <work dir> <test_cam_column> [case ...]
# The tables dir holds CAM_ABS_DATA.DBL, CAM_AEROPT_DATA.DBL and OZONE_*.TBL of the reference build (cppmpas-data
# mpas-build asset, bin/../tables). A case is nCellsSolve:nVertLevels:nsteps:seed:o3climatology (columns_cam.py).
# An odd and an even column count put the last column in a libmvec pair or in the scalar tail of the vectorised loops.
set -euo pipefail
mpas=$1; tables=$2; work=$(realpath -m "$3"); cpp=$(realpath "$4"); shift 4
here=$(dirname "$(realpath "$0")")
rc_dir=$(realpath "$here/../radiation_column")
cases=${*:-"1:55:6:1:1 2:55:6:2:1 3:55:6:3:1 16:55:6:4:1 17:55:6:5:1 8:41:3:6:0"}
mkdir -p "$work"
# CPPMPAS_COLUMN_FP32=1: the FP32 check (MPAS PRECISION=single: build_ref.sh single, binary32 reals in in.bin / out.bin,
# CAM's r8 tables binary64; test_cam_column of cppmpas_fp32)
prec=""; R8="-fdefault-real-8 -fdefault-double-8"
[ "${CPPMPAS_COLUMN_FP32:-}" = 1 ] && { prec=single; R8=""; }
"$rc_dir/build_ref.sh" "$mpas" "$work/ref" $prec > "$work/build_ref.log" 2>&1 || { cat "$work/build_ref.log"; echo "FAIL: reference build"; exit 1; }
head -1 "$work/build_ref.log"
(
  cd "$work/ref"
  # the record reader of the RRTMG harness (its module recio), then this harness on the same MPAS objects
  sed -n '/^module recio/,/^end module recio/p' "$rc_dir/harness.F90" > recio.F90
  flags="-O1 -ffree-line-length-none -fconvert=big-endian $R8"
  gfortran $flags -c recio.F90
  gfortran $flags -c "$here/harness_cam.F90"
  gfortran -o cam_column_ref harness_cam.o recio.o mpas_atmphys_driver_radiation_lw.o mpas_atmphys_driver_radiation_sw.o \
    mpas_atmphys_driver_cloudiness.o mpas_atmphys_o3climatology.o mpas_atmphys_rrtmg_swinit.o mpas_atmphys_rrtmg_lwinit.o \
    mpas_atmphys_camrad_init.o module_mp_thompson_aerosols.o module_mp_thompson_cldfra3.o module_ra_cam.o \
    module_ra_cam_support.o module_ra_rrtmg_sw_aerosols.o module_ra_rrtmg_sw.o module_ra_rrtmg_lw.o \
    module_ra_rrtmg_vinterp.o mpas_atmphys_vars.o mpas_atmphys_date_time.o mpas_atmphys_functions.o \
    mpas_atmphys_utilities.o mpas_atmphys_constants.o stubs.o mpas_constants.o mpas_kind_types.o -lm
) > "$work/build_harness.log" 2>&1 || { cat "$work/build_harness.log"; echo "FAIL: harness build"; exit 1; }
mkdir -p "$work/run"
for f in CAM_ABS_DATA.DBL CAM_AEROPT_DATA.DBL OZONE_DAT.TBL OZONE_LAT.TBL OZONE_PLEV.TBL; do
  [ -f "$tables/$f" ] || { echo "FAIL: no $tables/$f"; exit 1; }
  ln -sf "$(realpath "$tables/$f")" "$work/run/$f"
done
rc=0
for c in $cases; do
  IFS=: read -r nc nv ns seed oz <<< "$c"
  in=$work/in_$c.bin
  rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin" "$work/ref_$c.log"  # no file of an earlier run can stand in
  python3 -I "$here/columns_cam.py" make "$in" "$nc" "$nv" "$ns" "$seed" "$oz" || { echo "FAIL: columns $c"; rc=1; continue; }
  (cd "$work/run" && "$work/ref/cam_column_ref" "$in" "$work/ref_$c.bin" > "$work/ref_$c.log" 2>&1) || { cat "$work/ref_$c.log"; echo "FAIL: reference run $c"; rc=1; continue; }
  "$cpp" "$in" "$work/cpp_$c.bin" "$work/run" || { echo "FAIL: CPPMPAS run $c"; rc=1; continue; }
  echo -n "case $c: "
  if python3 -I "$here/columns_cam.py" compare "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"; then
    rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"  # kept when they differ
  else
    rc=1
  fi
done
[ $rc = 0 ] && echo "CAM column check: PASS" || echo "CAM column check: FAIL"
exit $rc
