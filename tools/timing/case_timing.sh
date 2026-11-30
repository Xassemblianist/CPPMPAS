#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Time a forecast of a reference case on a larger mesh with CPPMPAS and with MPAS 8.4.2, one run at a time, and compare
# every stream file the run writes with the reference's at tolerance 0 (tools/mpas_compare.py). rg24_timing.sh's
# method (timed.py), for these cases:
#   RG120_6h    mpas842-dbl-rg120l-001: x1.40962, mesoscale_reference, dt 720 s, the first 6 h of its 48 h forecast
#               (history and diag at 00, 03, 06 UTC)
#   RGCP120_6h  mpas842-dbl-rgcp120-001: x1.40962, convection_permitting, dt 720 s, the first 6 h of its 24 h forecast
#   RG60_2h     mpas842-dbl-rg60-001: x1.163842, mesoscale_reference, dt 360 s, its whole 2 h forecast (diag 00,
#               history 00/01/02, restart 01:06)
# A shorter run is the reference's forecast namelist with only config_run_duration changed: the files it writes are
# the reference's files of the same name, and they are compared by compare_run.py (config_run_duration's global
# attribute holds the shorter duration; every variable and every other attribute is compared at tolerance 0).
#
# usage: tools/timing/case_timing.sh <case> <set>...   sets: gpu, cpu (CPPMPAS), mpas1, mpasN (MPAS on N MPI ranks)
# environment:
#   SRC      this source tree               BUILD   the CPPMPAS build (cppmpas, cppmpas_gpu)
#   REFS     the directory of the extracted references (CPPMPAS_REFS_DIR)
#   WORK     scratch: inputs/, runs/, timing/, compare/
#   TABLES   the physics tables (as CPPMPAS_MPAS_TABLES)   RRTMG  CPPWRF's rrtmg tables (as CPPMPAS_CPPWRF_RRTMG)
#   PRELOAD  the Intel libmvec preload of the reference runs (cppmpas-data ci/mvec_intel)
#   MPAS_EXE atmosphere_model, built as cppmpas-data ci/build.sh builds it; MPAS_TABLES its *TBL *DATA* files
#   MPIEXEC  mpiexec; PARTS  a directory with <mesh>.graph.info.part.N (made from the package's graph.info when missing)
#   PYTHON   a python3 with netCDF4 and numpy;   NRUNS  runs per set (3);   TIMERS=1  CPPMPAS_TIMERS for CPPMPAS
# Each run writes WORK/timing/<case>-<set>-<i>.json (timed.py, the CPPMPAS timer table in its run.log) and
# WORK/compare/<case>-<set>-<i>.log; the outputs are deleted after the comparison.
set -uo pipefail
: "${SRC:?}" "${REFS:?}" "${WORK:?}"
PY=${PYTHON:-python3}
N=${NRUNS:-3}
export LC_ALL=C TZ=UTC OMP_NUM_THREADS=1
ulimit -s unlimited 2>/dev/null || ulimit -s "$(ulimit -Hs)"
case=${1:?case}; shift
d0=2026-10-12
case $case in
  RG120_6h) ref=$REFS/mpas842-dbl-rg120l-001/RG120L mesh=x1.40962 dur=0_06:00:00 scalars=qv,qc,qr,qi,qs,qg thompson=
            files="diag.${d0}_00.00.00 diag.${d0}_03.00.00 diag.${d0}_06.00.00 history.${d0}_00.00.00 history.${d0}_03.00.00 history.${d0}_06.00.00" ;;
  RGCP120_6h) ref=$REFS/mpas842-dbl-rgcp120-001/RGCP120 mesh=x1.40962 dur=0_06:00:00 scalars=qv,qc,qr,qi,qs,qg,ni,nr
            thompson=$REFS/mpas842-dbl-rgcp120-001/RGCP120/tables
            files="diag.${d0}_00.00.00 diag.${d0}_03.00.00 diag.${d0}_06.00.00 history.${d0}_00.00.00 history.${d0}_03.00.00 history.${d0}_06.00.00" ;;
  RG60_2h) ref=$REFS/mpas842-dbl-rg60-001/RG60 mesh=x1.163842 dur= scalars=qv,qc,qr,qi,qs,qg thompson=
            files="diag.${d0}_00.00.00 history.${d0}_00.00.00 history.${d0}_01.00.00 history.${d0}_02.00.00 restart.${d0}_01.06.00" ;;
  *) echo "unknown case $case"; exit 2 ;;
esac
# the forecast's namelist with the case's run duration, its streams and stream lists
I=$WORK/inputs/$case
mkdir -p "$I" "$WORK/runs" "$WORK/timing" "$WORK/compare"
cp "$ref"/forecast/streams.atmosphere "$ref"/forecast/stream_list.atmosphere.* "$I"/
if [ -n "$dur" ]; then
  sed -E "s/^( *config_run_duration *= *)'[^']*'/\1'$dur'/" "$ref/forecast/namelist.atmosphere" > "$I/namelist.atmosphere"
  grep -q "config_run_duration = '$dur'" "$I/namelist.atmosphere" || { echo "$case: run duration not set"; exit 2; }
else
  cp "$ref/forecast/namelist.atmosphere" "$I/"
fi
mpas_dir() {
  rm -rf "$1" && mkdir -p "$1"
  cp "$I"/* "$1"/
  ln -s "$ref/init/$mesh.init.nc" "$1/$mesh.init.nc"
  for t in "${MPAS_TABLES:?}"/*; do ln -s "$t" "$1"/; done
  if [ -n "$thompson" ]; then for t in "$thompson"/*.DBL; do ln -sf "$t" "$1"/; done; fi
}
for set in "$@"; do
  for i in $(seq 1 "$N"); do
    name=$case-$set-$i R=$WORK/runs/$name
    case $set in
      gpu|cpu)
        rm -rf "$R" && mkdir -p "$R"
        if [ "$set" = gpu ]; then X=${BUILD:?}/cppmpas_gpu pre=; else X=${BUILD:?}/cppmpas pre=${PRELOAD:-}; fi
        th=(); [ -n "$thompson" ] && th=(--thompson "$thompson")
        tm=; [ "${TIMERS:-0}" = 1 ] && tm=1
        CPPMPAS_TIMERS=$tm LD_PRELOAD=$pre "$PY" -I "$SRC/tools/timing/timed.py" "$name" "$R" "$WORK/timing" \
          "$X" run "$ref/init/$mesh.init.nc" "$R" --namelist "$I/namelist.atmosphere" \
          --streams "$I/streams.atmosphere" --scalars "$scalars" --every 0 --tables "${TABLES:?}" \
          --rrtmg "${RRTMG:?}" "${th[@]}" ;;
      mpas[0-9]*)
        n=${set#mpas}; mpas_dir "$R"
        if [ "$n" -gt 1 ]; then
          P=${PARTS:-$WORK/parts}/$mesh.graph.info.part.$n
          if [ ! -f "$P" ]; then
            mkdir -p "$(dirname "$P")"
            cp "$ref/package/$mesh.graph.info" "$(dirname "$P")/"
            (cd "$(dirname "$P")" && gpmetis -minconn -contig -niter=200 "$mesh.graph.info" "$n" > "gpmetis.$n.log")
          fi
          cp "$P" "$R"/
        fi
        btl=self; [ "$n" -gt 1 ] && btl=self,sm
        hw=; [ "$n" -gt "$(nproc --all)" ] && { echo "$n ranks > $(nproc --all) CPUs"; exit 2; }
        [ "$n" -gt "$(( $(nproc --all) / 2 ))" ] && hw=--use-hwthread-cpus
        OMPI_MCA_pml=ob1 OMPI_MCA_btl=$btl LD_PRELOAD=${PRELOAD:?} "$PY" -I "$SRC/tools/timing/timed.py" "$name" "$R" \
          "$WORK/timing" "${MPIEXEC:-mpiexec}" --allow-run-as-root -n "$n" $hw --bind-to core \
          -x LD_PRELOAD -x OMPI_MCA_pml -x OMPI_MCA_btl "${MPAS_EXE:?}" ;;
      *) echo "unknown set $set"; exit 2 ;;
    esac
    cp "$R/log.atmosphere.0000.out" "$WORK/timing/$name.log.atmosphere.0000.out" 2>/dev/null
    cp "$R/run.log" "$WORK/timing/$name.run.log" 2>/dev/null
    rm -f "$R/$mesh.init.nc"
    rc=0
    cmp_py=$SRC/tools/mpas_compare.py; [ -n "$dur" ] && cmp_py=$SRC/tools/timing/compare_run.py
    for f in $files; do
      "$PY" -I "$cmp_py" "$ref/forecast/$f.nc" "$R/$f.nc" >> "$WORK/compare/$name.log" 2>&1 || rc=1
    done
    echo "$name compare rc=$rc" | tee -a "$WORK/compare/$name.log"
    rm -f "$R"/*.nc
  done
done
