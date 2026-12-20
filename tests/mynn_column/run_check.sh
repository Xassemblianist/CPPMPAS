#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The MYNN PBL column check: MPAS's own MPAS_to_physics, init_pbl, driver_pbl (bl_mynn) and physics_get_tend
# (build_ref.sh, gfortran with the reference flags) and CPPMPAS's (test_mynn_column) on the same synthetic columns,
# compared bit for bit at every step.
#   run_check.sh <mpas src> <mmm-physics a4baf7f tree> <work dir> <test_mynn_column> [case ...]
# A case is nCellsSolve:nVertLevels:nsteps:seed:restart:dacycling:cu:radt:scaleaware:dheat_opt:len_disp[:mynn[:aers[:inj]]]
# (columns.py; mynn: 0 for MPAS's defaults, a set L, P, M, B, C, D, T of the references or name=value pairs joined by
# '+'; aers 1: mp_thompson_aerosols, MYNN mixes nc, nifa and nwfa). The default list: 1, 2, 3, 7, 16 and 64 cells (the 1-trip loops, one pair, odd tails, long loops),
# 55 levels as RG, 41 and 56 levels (odd and even trip counts of the dissipative-heating lanes, k = 1..nVertLevels-1)
# and 100 (mynn::kMaxLevels; a first layer thin enough for DMP_mf's superadiabatic test above k = 1), the first
# step (initflag = 1: mym_initialize) and later ones, a restart (initflag = 0 from the first step), DA cycling, the
# convection branches of physics_get_tend (cu_grell_freitas as convection_permitting, off, cu_kain_fritsch),
# radiation on and off, config_len_disp 240 km (the scale-aware path at 240 km), 12 km, 3 km and 500 m
# (Psig_bl < 1), config_mynn_scaleaware 0 and config_mynn_dheat_opt 0, and the config_mynn_* sets of the references
# RGMYL, RGMYP, RGMYM, RGMYB, RGMYC and RGMYT (with a restart), and edmf_dd (D, refused in the model) on 5 cells
# without a stratocumulus top (DDMF_JPL's branch there reads an unset value in MPAS); with mp_thompson_aerosols 1, 7,
# 19 (the vectorised nc / nifa / nwfa copies of PI:413-421 with an odd last cell), 24 and 64 cells, a restart and the
# convection off, and with each of the sets L, P (mixscalars 0: no nc / nifa / nwfa solver, BS:3656, 3695, 3737,
# 4021), M, B, C (mixclouds 0: bl_mynn_cloudmix off, no solver and no rncblten / rnifablten / rnwfablten, BM:1097-1116)
# and T (a restart): the code of these combinations against MPAS's (the model refuses them: no reference run).
# 512:55:6:50 and :51: 512 cells, 6 steps with a strong wind and qke (columns.py, seeds 50, 51): the dissipative
# heating's libmvec lanes change rthblten at a few levels.
# :N0, :N5, :N11, :Z0 and the TKE budget cases (tkebudget=1 :N3, set B :Z5: bl_mynn_tkebudget's copy of mym_turbulence's loop in the
# object): a quiet NaN (both signs) or a -0.0 in one input of each cell (columns.py inject; restarts, so that the
# MYNN state's injections are read, but :N11): the NaN's
# way through each MIN / MAX (the compiled MPAS returns the source operand of minsd / maxsd) and each negation.
# Before the cases, `test_mynn_column nanpoints` against nan_points.c (MPAS's own phim, phih, scale_aware, get_pblh
# from the reference objects) on NaN inputs, and `test_mynn_column nanpoints_mynn` against nan_points_mynn_ref.cpp
# (mym_predict, mynn_tendencies, mym_condensation, DMP_mf: nan_points_mynn.hpp).
set -euo pipefail
[ $# -ge 4 ] || { echo "FAIL: usage: run_check.sh <mpas src> <mmm-physics> <work dir> <test_mynn_column> (CPPMPAS_MPAS_SRC / CPPMPAS_MMM_PHYSICS unset?)"; exit 1; }
mpas=$1; mmm=$2; work=$3; cpp=$4; shift 4
[ -f "$mpas/src/core_atmosphere/physics/mpas_atmphys_driver_pbl.F" ] || { echo "FAIL: no MPAS v8.4.2 source tree at '$mpas' (CPPMPAS_MPAS_SRC)"; exit 1; }
[ -f "$mmm/bl_mynn.F90" ] || { echo "FAIL: no MMM-physics a4baf7f tree at '$mmm' (CPPMPAS_MMM_PHYSICS)"; exit 1; }
here=$(dirname "$(realpath "$0")")
cases=${*:-"1:55:3:1:0:0:1:1:1:1:240000 2:55:3:2:0:0:1:1:1:1:240000 3:55:3:3:0:0:0:0:1:1:240000 7:55:3:4:0:0:1:1:1:1:240000 64:55:3:5:0:0:1:1:1:1:240000 64:41:3:6:0:0:2:1:1:1:240000 63:56:3:7:0:0:1:0:1:1:240000 9:55:2:8:1:0:1:1:1:1:240000 16:55:2:9:0:1:1:1:1:1:240000 24:55:3:10:0:0:1:1:1:1:3000 8:41:2:11:0:0:0:1:0:0:240000 33:56:2:12:1:0:1:1:1:1:12000 24:55:2:13:0:0:1:1:1:1:500 16:100:2:14:0:0:1:1:1:1:240000 16:55:3:15:0:0:1:1:1:1:240000:L 16:55:3:16:0:0:1:1:1:1:240000:P 16:55:3:17:0:0:1:1:1:1:3000:M 16:55:3:18:0:0:1:1:1:1:12000:B 16:55:3:19:0:0:1:1:1:1:3000:C 5:55:3:20:0:0:1:1:1:1:240000:D 9:55:2:21:1:0:1:1:1:1:240000:T 1:55:3:31:0:0:1:1:1:1:240000:0:1 7:55:3:32:0:0:1:1:1:1:240000:0:1 19:55:3:33:0:0:1:1:1:1:240000:0:1 64:56:3:34:0:0:1:0:1:1:3000:0:1 9:55:2:35:1:0:1:1:1:1:240000:0:1 24:55:2:36:0:0:0:1:1:1:12000:0:1 16:55:3:37:0:0:1:1:1:1:240000:L:1 16:55:3:38:0:0:1:1:1:1:240000:P:1 16:55:3:39:0:0:1:1:1:1:3000:M:1 16:55:3:40:0:0:1:1:1:1:12000:B:1 16:55:3:41:0:0:1:1:1:1:3000:C:1 9:55:2:42:1:0:1:1:1:1:240000:T:1 512:55:6:50:1:0:1:1:1:1:240000 512:55:6:51:1:0:1:1:1:1:240000 40:55:3:60:1:0:1:1:1:1:240000:0:0:N0 33:56:2:61:1:0:1:1:1:1:12000:0:0:N5 21:55:3:62:0:0:0:1:1:1:3000:0:0:N11 24:55:3:63:1:0:1:1:1:1:240000:0:0:Z0 48:55:3:64:1:0:1:1:1:1:240000:tkebudget=1:0:N3 40:55:3:66:1:0:1:1:1:1:12000:B:0:Z5"}
mkdir -p "$work"
# CPPMPAS_COLUMN_FP32=1: the FP32 check (MPAS PRECISION=single: build_ref.sh single, binary32 in.bin / out.bin,
# test_mynn_column of cppmpas_fp32)
prec=""; [ "${CPPMPAS_COLUMN_FP32:-}" = 1 ] && prec=single
"$here/build_ref.sh" "$mpas" "$mmm" "$work/ref" $prec > "$work/build_ref.log" 2>&1 || { cat "$work/build_ref.log"; echo "FAIL: reference build"; exit 1; }
head -1 "$work/build_ref.log"
[ -n "${cases// /}" ] || { echo "FAIL: no case"; exit 1; }
rc=0
ncase=0
"$cpp" guards || { echo "FAIL: the mynn hard errors"; rc=1; }
# the NaN points: MPAS's routines from the reference objects (nan_points.c) against the port, line by line
np_def=""; [ "$prec" = single ] && np_def=-DNAN_POINTS_SINGLE
rm -f "$work/nan_points_ref" "$work/np_ref.txt" "$work/np_cpp.txt"
if ${CC:-cc} -O1 $np_def -o "$work/nan_points_ref" "$here/nan_points.c" "$work/ref/bl_mynn_subroutines.o" \
    "$work/ref/mynn_shared.o" "$work/ref/ccpp_kind_types.o" -lgfortran -lm > "$work/nan_points_build.log" 2>&1 &&
   "$work/nan_points_ref" > "$work/np_ref.txt" && "$cpp" nanpoints > "$work/np_cpp.txt" && [ -s "$work/np_ref.txt" ]; then
  if [ "$(wc -l < "$work/np_ref.txt")" -ne 44 ]; then
    echo "FAIL: nan points: $(wc -l < "$work/np_ref.txt") lines, 44 expected"; rc=1
  elif cmp -s "$work/np_ref.txt" "$work/np_cpp.txt"; then
    echo "nan points: $(wc -l < "$work/np_ref.txt") values IDENTICAL"
  else
    diff "$work/np_ref.txt" "$work/np_cpp.txt" | head -20; echo "FAIL: nan points differ"; rc=1
  fi
else
  cat "$work/nan_points_build.log"; echo "FAIL: nan points did not run"; rc=1
fi
# the MYNN NaN points (nan_points_mynn.hpp): MPAS's mym_predict, mynn_tendencies, mym_condensation and DMP_mf from
# the reference objects (nan_points_mynn_ref.cpp, nan_points_mynn.F90) against the port, line by line
r8="-fdefault-real-8 -fdefault-double-8"; [ "$prec" = single ] && r8=""
rm -f "$work/nan_points_mynn_ref" "$work/npm_ref.txt" "$work/npm_cpp.txt"
# mym_length is a local symbol of the object: a copy with it global (the code unchanged) for nan_points_mynn_ref
if (cd "$work/ref" && gfortran -O1 -ffree-line-length-none $r8 -c "$here/nan_points_mynn.F90" -o nan_points_mynn.o &&
    objcopy --globalize-symbol=__bl_mynn_subroutines_MOD_mym_length bl_mynn_subroutines.o bl_mynn_subroutines_g.o) \
     > "$work/nan_points_mynn_build.log" 2>&1 &&
   ${CXX:-c++} -std=c++20 -O1 -ffp-contract=off $np_def -o "$work/nan_points_mynn_ref" "$here/nan_points_mynn_ref.cpp" \
     "$work/ref/nan_points_mynn.o" "$work/ref/bl_mynn.o" "$work/ref/bl_mynn_subroutines_g.o" "$work/ref/mynn_shared.o" \
     "$work/ref/ccpp_kind_types.o" "$work/ref/mpas_atmphys_constants.o" "$work/ref/mpas_constants.o" \
     "$work/ref/mpas_kind_types.o" -lgfortran -lm >> "$work/nan_points_mynn_build.log" 2>&1 &&
   "$work/nan_points_mynn_ref" > "$work/npm_ref.txt" && "$cpp" nanpoints_mynn > "$work/npm_cpp.txt" && [ -s "$work/npm_ref.txt" ]; then
  if [ "$(wc -l < "$work/npm_ref.txt")" -ne 3477 ]; then
    echo "FAIL: mynn nan points: $(wc -l < "$work/npm_ref.txt") lines, 3477 expected"; rc=1
  elif cmp -s "$work/npm_ref.txt" "$work/npm_cpp.txt"; then
    echo "mynn nan points: $(wc -l < "$work/npm_ref.txt") lines IDENTICAL"
  else
    diff "$work/npm_ref.txt" "$work/npm_cpp.txt" | head -20; echo "FAIL: mynn nan points differ"; rc=1
  fi
else
  cat "$work/nan_points_mynn_build.log"; echo "FAIL: mynn nan points did not run"; rc=1
fi
for c in $cases; do
  IFS=: read -r nc nv ns seed rs da cu rad sa dh ld my ae inj <<< "$c"
  in=$work/in_$c.bin
  rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin" "$work/ref_$c.log"  # no file of an earlier run can stand in
  python3 -I "$here/columns.py" make "$in" "$nc" "$nv" "$ns" "$seed" "$rs" "$da" "$cu" "$rad" "$sa" "$dh" "$ld" "${my:-0}" "${ae:-0}" "${inj:-0}" || { echo "FAIL: columns $c"; rc=1; continue; }
  "$work/ref/mynn_column_ref" "$in" "$work/ref_$c.bin" > "$work/ref_$c.log" 2>&1 || { cat "$work/ref_$c.log"; echo "FAIL: reference run $c"; rc=1; continue; }
  "$cpp" "$in" "$work/cpp_$c.bin" || { echo "FAIL: CPPMPAS run $c"; rc=1; continue; }
  ncase=$((ncase + 1))
  echo -n "case $c: "
  if python3 -I "$here/columns.py" compare "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"; then
    rm -f "$in" "$work/ref_$c.bin" "$work/cpp_$c.bin"  # kept when they differ
  else
    rc=1
  fi
done
[ $ncase -ge 1 ] || { echo "FAIL: no case ran"; rc=1; }
[ $rc = 0 ] && echo "mynn column check: PASS" || echo "mynn column check: FAIL"
exit $rc
