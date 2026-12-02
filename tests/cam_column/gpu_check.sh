#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The CAM radiation's column kernel on the device against the CPU port, bit for bit: test_cam_column (the CPU build)
# and test_gpu_cam_column (the CUDA build of the same source: camrad's columns as one kernel, one thread per column,
# mpas_atmphys_radiation_cam.cpp CamColumnKernel) on the same synthetic columns (columns_cam.py, the cases of
# run_check.sh), every record of every step compared; then the device again with CPPMPAS_COLUMN_CHUNK=3 (launches of at
# most 3 columns in the column work buffer, core/column_work.hpp: the chunks group columns, the bits are the same).
# The CPU port itself is compared with MPAS's own code by run_check.sh (cam_column).
#   gpu_check.sh <work dir> <MPAS build tables dir> <test_cam_column> <test_gpu_cam_column> [case ...]
set -euo pipefail
work=$(realpath -m "$1"); tables=$2; cpu=$(realpath "$3"); gpu=$(realpath "$4"); shift 4
here=$(dirname "$(realpath "$0")")
cases=${*:-"1:55:6:1:1 2:55:6:2:1 3:55:6:3:1 16:55:6:4:1 17:55:6:5:1 8:41:3:6:0"}
mkdir -p "$work/run"
for f in CAM_ABS_DATA.DBL CAM_AEROPT_DATA.DBL OZONE_DAT.TBL OZONE_LAT.TBL OZONE_PLEV.TBL; do
  [ -f "$tables/$f" ] || { echo "FAIL: no $tables/$f"; exit 1; }
  ln -sf "$(realpath "$tables/$f")" "$work/run/$f"
done
rc=0
for c in $cases; do
  IFS=: read -r nc nv ns seed oz <<< "$c"
  in=$work/in_$c.bin
  rm -f "$in" "$work/cpu_$c.bin" "$work/gpu_$c.bin" "$work/gpu3_$c.bin"  # no file of an earlier run can stand in
  python3 -I "$here/columns_cam.py" make "$in" "$nc" "$nv" "$ns" "$seed" "$oz" || { echo "FAIL: columns $c"; rc=1; continue; }
  "$cpu" "$in" "$work/cpu_$c.bin" "$work/run" || { echo "FAIL: CPU run $c"; rc=1; continue; }
  "$gpu" "$in" "$work/gpu_$c.bin" "$work/run" || { echo "FAIL: GPU run $c"; rc=1; continue; }
  CPPMPAS_COLUMN_CHUNK=3 "$gpu" "$in" "$work/gpu3_$c.bin" "$work/run" || { echo "FAIL: GPU run $c (chunks of 3)"; rc=1; continue; }
  ok=1
  for g in gpu gpu3; do
    echo -n "case $c, $g against the CPU: "
    python3 -I "$here/columns_cam.py" compare "$in" "$work/cpu_$c.bin" "$work/${g}_$c.bin" || ok=0
    cmp -s "$work/cpu_$c.bin" "$work/${g}_$c.bin" || { echo "  the files differ (cmp)"; ok=0; }
  done
  if [ $ok = 1 ]; then
    rm -f "$in" "$work/cpu_$c.bin" "$work/gpu_$c.bin" "$work/gpu3_$c.bin"  # kept when they differ
  else
    rc=1
  fi
done
[ $rc = 0 ] && echo "CAM column GPU check: PASS" || echo "CAM column GPU check: FAIL"
exit $rc
