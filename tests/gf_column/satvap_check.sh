#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Grell-Freitas's satvap in FP32 (MPAS PRECISION=single): MPAS's own function (module_cu_gf.mpas.F, which uses no
# module, built whole with MPAS single's flags: no -fdefault-real-8 / -fdefault-double-8) and CPPMPAS's
# (test_gf_satvap of cppmpas_fp32) on the same binary32 temperatures, compared bit for bit:
#   satvap_check.sh <mpas src> <work dir> <test_gf_satvap>
# The temperatures: the 201 binary32 values around 273.155 - 20 (GF:4130-4131: temp = temp2 - 273.155 is a REAL(4)
# subtraction, exact there, so temp2 = 253.15499877929688 gives temp = -20 exactly, not below -20: the water
# formula; the binary32 value below it the ice formula; a double subtraction rounded to binary32 would give
# -20.0000019, the ice formula) and every 1/16 K from 180 K to 330 K.
set -euo pipefail
[ $# -eq 3 ] || { echo "FAIL: usage: satvap_check.sh <mpas src> <work dir> <test_gf_satvap>"; exit 1; }
mpas=$1; work=$2; cpp=$3; here=$(dirname "$(realpath "$0")")
gf=$mpas/src/core_atmosphere/physics/physics_wrf/module_cu_gf.mpas.F
[ -f "$gf" ] || { echo "FAIL: no MPAS v8.4.2 source tree at '$mpas' (CPPMPAS_MPAS_SRC)"; exit 1; }
case "$(gfortran -dumpfullversion)" in 14.2.*) ;; *) echo "FAIL: gfortran $(gfortran -dumpfullversion), the reference is 14.2"; exit 1;; esac
rm -rf "$work"; mkdir -p "$work"; cd "$work"
FFLAGS="-O3 -ffree-line-length-none -fconvert=big-endian -ffree-form"
CPP="-D_MPI -DCORE_ATMOSPHERE -DMPAS_NAMELIST_SUFFIX=atmosphere -DMPAS_EXE_NAME=atmosphere_model -DSINGLE_PRECISION -DMPAS_NATIVE_TIMERS -DMPAS_GIT_VERSION=v8.4.2 -DMPAS_BUILD_TARGET=gfortran -DMPAS_SMIOL_SUPPORT -DMPAS_USE_MPI_F08"
gfortran $FFLAGS $CPP -Dmpas -c "$gf" > build_ref.log 2>&1 || { cat build_ref.log; echo "FAIL: reference build"; exit 1; }
gfortran -O1 -ffree-line-length-none -c "$here/satvap_ref.F90" >> build_ref.log 2>&1 || { cat build_ref.log; echo "FAIL: harness build"; exit 1; }
gfortran -o satvap_ref satvap_ref.o module_cu_gf.mpas.o -lm >> build_ref.log 2>&1 || { cat build_ref.log; echo "FAIL: link"; exit 1; }
python3 -I - > temps.txt <<'PY'
import numpy as np
t = np.float32(np.float32(273.155) - np.float32(20.0))
assert float(t) == 253.15499877929688, float(t)
b = int(t.view(np.int32))
for k in range(-100, 101):
    print(b + k)
for x in np.arange(180.0, 330.0, 1.0 / 16.0, dtype=np.float64):
    print(int(np.float32(x).view(np.int32)))
PY
./satvap_ref < temps.txt > ref.txt
"$cpp" < temps.txt > cpp.txt
n=$(wc -l < temps.txt)
[ "$(wc -l < ref.txt)" = "$n" ] && [ "$(wc -l < cpp.txt)" = "$n" ] || { echo "FAIL: $n temperatures, ref $(wc -l < ref.txt) lines, cpp $(wc -l < cpp.txt)"; exit 1; }
if cmp -s ref.txt cpp.txt; then
  echo "gf satvap check: $n temperatures IDENTICAL: PASS"
else
  diff ref.txt cpp.txt | head -5
  echo "gf satvap check: FAIL ($(diff ref.txt cpp.txt | grep -c '^<') of $n differ)"
  exit 1
fi
