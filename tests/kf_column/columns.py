# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic columns for the Kain-Fritsch column check: tests/gf_column/columns.py's columns and file format with
Kain-Fritsch's own pool arrays (nca, w0avg) and the restart flag.

  columns.py make <in.bin> <nCellsSolve> <nVertLevels> <nsteps> <seed> <len_disp> <restart> <w0scale> <dt>
  columns.py compare <in.bin> <ref out.bin> <cpp out.bin>
  columns.py stats <ref out.bin> <nCellsSolve> <dt>

restart: 0 a cold start (init_convection sets nca = -100), 1 a restart (nca as in.bin gives it: some cells with
convection still active, nca >= 0.5 dt, which skip KF_eta_PARA and count down in update_convection_step1, some about
to expire, some < 0); w0scale: the amplitude of the initial w0avg (m/s; KF's trigger reads it, DTLCL = 4.64 WKL**0.33
with WKL = w0avg dx / 25 km); dt: config_dt (dt_cu = dt, n_cu = 1). The GF columns' regimes (gf_column/columns.py)
give deep tropical and continental soundings, stable dry ones, an elevated moist layer over a stable boundary layer
and trade-wind cumulus under an inversion (Kain-Fritsch's shallow branch).
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location("gf_columns", Path(__file__).parent.parent / "gf_column" / "columns.py")
gf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gf)


def make(path, nC, nV, nsteps, seed, len_disp, restart, w0scale, dt):
    gf.make(path, nC, nV, nsteps, seed, len_disp, 0, 0, 8, dt)
    rng = np.random.default_rng(seed + 1000)
    recs = gf.records(path)
    nCt = nC + 2
    with open(path, "wb") as o:
        for name, kind, dims, x in recs:
            a = x.view("<f8" if kind == 0 else "<i4").reshape(dims[::-1])
            if name == "hdr":
                a = a.copy()
                a[7] = restart
            gf.put(o, name, a, kind)
        # nca: on a restart, active convection (>= 0.5 dt, KF_eta_PARA skipped), about to expire (0 < nca < 1.5 dt),
        # and none (< 0)
        nca = np.where(rng.uniform(size=nCt + 1) < 0.4, rng.uniform(0.5 * dt, 3600.0, nCt + 1),
                       np.where(rng.uniform(size=nCt + 1) < 0.5, rng.uniform(1.0, 1.5 * dt, nCt + 1), -100.0))
        gf.put(o, "nca", nca)
        zw = np.linspace(0.0, 1.0, nV)
        w0 = w0scale * (rng.uniform(-0.3, 1.0, (nCt + 1, 1)) * np.sin(np.pi * zw)[None, :]
                        + 0.1 * rng.uniform(-1, 1, (nCt + 1, nV)))
        gf.put(o, "w0avg", w0)


def stats(path, nC, dt):
    last = {}
    for name, kind, dims, x in gf.records(path):
        if name.startswith("#"):
            continue
        last[name] = (dims, x.view("<f8") if kind == 0 else x)
    rc = last["raincv"][1][:nC]
    nca = last["nca"][1][:nC]
    cb = last["cubot"][1][:nC]
    print(f"raincv > 0 in {int((rc > 0).sum())} of {nC} cells, nca >= 0.5 dt in {int((nca >= 0.5 * dt).sum())}, "
          f"nca = dt (shallow, cudt*60) in {int((nca == dt).sum())}, cubot < kte+1 in {int((cb < cb.max()).sum())}")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "make":
        a = sys.argv[2:]
        make(a[0], int(a[1]), int(a[2]), int(a[3]), int(a[4]), float(a[5]), int(a[6]), float(a[7]), float(a[8]))
    elif cmd == "compare":
        sys.exit(gf.compare(sys.argv[2], sys.argv[3], sys.argv[4]))
    elif cmd == "stats":
        stats(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]))
    else:
        sys.exit(f"unknown command {cmd}")
