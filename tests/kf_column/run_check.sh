#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The Kain-Fritsch column check: MPAS's own init_convection, MPAS_to_physics, update_convection_step1,
# driver_convection (cu_kain_fritsch), update_convection_step2 and physics_get_tend (build_ref.sh, gfortran with the
# reference flags) and CPPMPAS's (test_kf_column) on the same synthetic columns, compared bit for bit.
#   run_check.sh <mpas src> <mmm-physics a4baf7f tree> <work dir> <test_kf_column> [case ...]
# A case is nCellsSolve:nVertLevels:nsteps:seed:len_disp:restart:w0scale:dt (columns.py). The default list has odd and
# even cell counts (1, 2, 3, 7, 20, 64, 63 cells) and every level count mod 4 of the ES loop's vectors (55 levels as
# RG, 56, 41, 42 and 25), RG's len_disp 240 km and 60 km, cold starts and restarts (nca carried: columns skipped and
# counting down), several steps (the relaxation time nca running out and convection triggered again), RG's dt 720 s
# and 300 s.
set -euo pipefail
mpas=$1; mmm=$2; work=$3; cpp=$4; shift 4
here=$(dirname "$(realpath "$0")")
cases=${*:-"1:55:3:1:240000:0:0.1:720 2:55:3:2:240000:0:0.1:720 3:56:4:3:240000:1:0.05:720 7:55:6:4:240000:0:0.2:720 20:41:6:5:60000:0:0.1:300 64:55:6:6:240000:1:0.1:720 63:42:4:7:240000:0:0.3:720 64:56:3:8:60000:1:0.02:300 21:25:3:9:240000:0:0.1:720 64:55:8:10:240000:0:0.05:720"}
mkdir -p "$work"
"$here/build_ref.sh" "$mpas" "$mmm" "$work/ref" > "$work/build_ref.log" 2>&1 || { cat "$work/build_ref.log"; echo "FAIL: reference build"; exit 1; }
head -1 "$work/build_ref.log"
[ -n "${cases// /}" ] || { echo "FAIL: no case"; exit 1; }
rc=0
ncase=0
"$cpp" guards || { echo "FAIL: the cu_kain_fritsch hard errors"; rc=1; }
for c in $cases; do
  IFS=: read -r nc nv ns seed ld rs w0 dt <<< "$c"
  in=$work/in_$c.bin
  rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin" "$work/ref_$c.log"  # no file of an earlier run can stand in
  python3 -I "$here/columns.py" make "$in" "$nc" "$nv" "$ns" "$seed" "$ld" "$rs" "$w0" "$dt" || { echo "FAIL: columns $c"; rc=1; continue; }
  "$work/ref/kf_column_ref" "$in" "$work/ref_$c.bin" > "$work/ref_$c.log" 2>&1 || { cat "$work/ref_$c.log"; echo "FAIL: reference run $c"; rc=1; continue; }
  "$cpp" "$in" "$work/cpp_$c.bin" || { echo "FAIL: CPPMPAS run $c"; rc=1; continue; }
  ncase=$((ncase + 1))
  echo -n "case $c: "
  python3 -I "$here/columns.py" stats "$work/ref_$c.bin" "$nc" "$dt" || { echo "FAIL: stats $c"; rc=1; }
  if python3 -I "$here/columns.py" compare "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"; then
    rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"  # kept when they differ
  else
    rc=1
  fi
done
[ $ncase -ge 1 ] || rc=1
[ $rc = 0 ] && echo "kf column check: PASS" || echo "kf column check: FAIL"
exit $rc
