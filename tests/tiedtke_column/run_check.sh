#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The Tiedtke column check: MPAS's own MPAS_to_physics, driver_convection (cu_tiedtke), update_convection_step2 and
# physics_get_tend (build_ref.sh, gfortran with the reference flags) and CPPMPAS's (test_tiedtke_column) on the same
# synthetic columns, compared bit for bit.
#   run_check.sh <mpas src> <mmm-physics a4baf7f tree> <work dir> <test_tiedtke_column> [case ...]
# A case is nCellsSolve:nVertLevels:nsteps:seed:restart:dry:dt (columns.py). The default list has odd and even cell
# counts (1, 2, 3, 7, 20, 63, 64 cells: the 2-lane exp of tiecnv's conversion loop, its odd last column and lq = 1),
# 55 levels as RG and 56, 41, 25, cold starts (initflag = 1, then 0) and restarts (initflag = 0 from the first step),
# a dry row in which no column convects (cumastr_new's icum = 0 return), RG's dt 720 s and 300 s.
set -euo pipefail
mpas=$1; mmm=$2; work=$3; cpp=$4; shift 4
here=$(dirname "$(realpath "$0")")
cases=${*:-"1:55:3:1:0:0:720 2:55:3:2:0:0:720 3:56:4:3:1:0:720 7:55:5:4:0:0:720 20:41:4:5:0:0:300 63:55:4:6:1:0:720 64:55:6:7:0:0:720 64:56:3:8:0:1:720 21:25:3:9:0:0:720 64:55:4:10:1:0:300"}
mkdir -p "$work"
"$here/build_ref.sh" "$mpas" "$mmm" "$work/ref" > "$work/build_ref.log" 2>&1 || { cat "$work/build_ref.log"; echo "FAIL: reference build"; exit 1; }
head -1 "$work/build_ref.log"
[ -n "${cases// /}" ] || { echo "FAIL: no case"; exit 1; }
rc=0
ncase=0
"$cpp" guards || { echo "FAIL: the cu_tiedtke hard errors"; rc=1; }
for c in $cases; do
  IFS=: read -r nc nv ns seed rs dry dt <<< "$c"
  in=$work/in_$c.bin
  rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin" "$work/ref_$c.log"  # no file of an earlier run can stand in
  python3 -I "$here/columns.py" make "$in" "$nc" "$nv" "$ns" "$seed" "$rs" "$dry" "$dt" || { echo "FAIL: columns $c"; rc=1; continue; }
  "$work/ref/tiedtke_column_ref" "$in" "$work/ref_$c.bin" > "$work/ref_$c.log" 2>&1 || { cat "$work/ref_$c.log"; echo "FAIL: reference run $c"; rc=1; continue; }
  "$cpp" "$in" "$work/cpp_$c.bin" || { echo "FAIL: CPPMPAS run $c"; rc=1; continue; }
  ncase=$((ncase + 1))
  echo -n "case $c: "
  python3 -I "$here/columns.py" stats "$work/ref_$c.bin" "$nc" || { echo "FAIL: stats $c"; rc=1; }
  if python3 -I "$here/columns.py" compare "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"; then
    rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"  # kept when they differ
  else
    rc=1
  fi
done
[ $ncase -ge 1 ] || rc=1
[ $rc = 0 ] && echo "tiedtke column check: PASS" || echo "tiedtke column check: FAIL"
exit $rc
