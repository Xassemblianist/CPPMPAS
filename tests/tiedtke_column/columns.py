# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic columns for the Tiedtke column check: tests/gf_column/columns.py's columns and file format with the
restart flag and a dry variant.

  columns.py make <in.bin> <nCellsSolve> <nVertLevels> <nsteps> <seed> <restart> <dry> <dt>
  columns.py compare <in.bin> <ref out.bin> <cpp out.bin>
  columns.py stats <ref out.bin> <nCellsSolve>

restart: 0 a cold start (initflag = 1 in the first step: no qvften / qvpblten), 1 a restart (config_do_restart:
initflag = 0 from the first step); dry: 1 makes every column dry and stable (water vapour x 0.02, the moisture
tendencies <= 0), so that no column of the row convects and cumastr_new returns after the first ascent (icum = 0);
dt: config_dt (dt_cu = dt, n_cu = 1). The GF columns' regimes (gf_column/columns.py) give deep tropical and
continental soundings (Tiedtke's penetrative type 1), stable dry ones, an elevated moist layer over a stable boundary
layer (midlevel type 3) and trade-wind cumulus under an inversion (shallow type 2), with negative and -0.0 water.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location("gf_columns", Path(__file__).parent.parent / "gf_column" / "columns.py")
gf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gf)


def make(path, nC, nV, nsteps, seed, restart, dry, dt):
    gf.make(path, nC, nV, nsteps, seed, 240000.0, 0, 0, 8, dt)
    recs = gf.records(path)
    with open(path, "wb") as o:
        for name, kind, dims, x in recs:
            a = x.view("<f8" if kind == 0 else "<i4").reshape(dims[::-1]).copy()
            if name == "hdr":
                a[7] = restart
            if dry and name == "scalars":
                a[..., 0] = a[..., 0] * 0.02
            if dry and name in ("rqvdynten", "rqvblten"):
                a = -np.abs(a)
            if dry and name == "qfx":
                a = a * 0.0
            gf.put(o, name, a, kind)


def stats(path, nC):
    last = {}
    for name, kind, dims, x in gf.records(path):
        if name.startswith("#"):
            continue
        last[name] = (dims, x.view("<f8") if kind == 0 else x)
    rc = last["raincv"][1][:nC]
    print(f"raincv > 0 in {int((rc > 0).sum())} of {nC} cells")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "make":
        a = sys.argv[2:]
        make(a[0], int(a[1]), int(a[2]), int(a[3]), int(a[4]), int(a[5]), int(a[6]), float(a[7]))
    elif cmd == "compare":
        sys.exit(gf.compare(sys.argv[2], sys.argv[3], sys.argv[4]))
    elif cmd == "stats":
        stats(sys.argv[2], int(sys.argv[3]))
    else:
        sys.exit(f"unknown command {cmd}")
