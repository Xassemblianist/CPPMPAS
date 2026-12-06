# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic columns for the CAM radiation column check (tests/cam_column/run_check.sh), and the comparison of the
two programs' outputs.
  columns_cam.py make <in.bin> <nCellsSolve> <nVertLevels> <nsteps> <seed> <o3climatology>
  columns_cam.py compare <in.bin> <ref out.bin> <cpp out.bin>
The columns, surfaces and times of tests/radiation_column/columns.py (its make, with the overlap 'maximum_random'
and the constant decorrelation length the CAM drivers do not read), with what the CAM drivers read besides them:
  - "time" (5, nsteps): xtime_s, julday, curr_julday, gmt and doabsems (1 when xtime_s is a multiple of 6 h: the CAM
    alarm of config_camrad_abs_update = '06:00:00' from the start, mpas_atmphys_manager.F:318-328, 567-574);
  - the state's aerosols (12, nAerLevels = 29, nCells + 1), diag_physics m_hybi (29, nCells + 1) and m_ps (nCells + 1):
    zero, camradinit's aerosol_init sets them; diag pressure_base (nVertLevels, nCells + 1): the cells' pressures
    with a perturbation (aerosol_init counts the levels at or below 900 hPa: mxaerl);
  - "@qr_p", "@qg_p", "@zmid_p", "@rho_p" of MPAS_to_physics (camrad's qr3d, qg3d, z, rho_phy).
The year is 2026 (the co2 of yrdata). The file format is columns.py's; compare is columns.py's compare. With
CPPMPAS_COLUMN_FP32=1 (the FP32 check) the reals are binary32, CAM's r8 tables (kind 2) binary64.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location(
    "radiation_columns", Path(__file__).resolve().parents[1] / "radiation_column" / "columns.py")
cols = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cols)

NAER, NAERLEV = 12, 29


def make(path, nC, nV, nsteps, seed, o3clim):
    base = Path(path).with_suffix(".base")
    cols.make(str(base), nC, nV, nsteps, seed, 2, 0, o3clim)
    recs = cols.records(str(base))
    base.unlink()
    rng = np.random.default_rng(seed + 1000)
    ncell = nC + 2
    arr = {}
    for name, kind, dims, data in recs:
        a = data.view({0: cols.FT, 1: "<i4", 2: "<f8"}[kind]).reshape(dims[::-1])
        arr[name] = (kind, a)
    pres = arr["@pres_hyd_p"][1].T  # (nC, nV)
    t = arr["@t_p"][1].T
    qv = arr["@qv_p"][1].T
    qc = arr["@qc_p"][1].T
    dz = arr["@dz_p"][1].T
    tm = arr["time"][1]  # (nsteps, 4)
    tm5 = np.zeros((nsteps, 5))
    tm5[:, :4] = tm
    tm5[:, 4] = [1.0 if x % 21600.0 == 0.0 else 0.0 for x in tm[:, 0]]
    pb = np.zeros((ncell, nV))
    pb[:nC] = pres * rng.uniform(0.98, 1.02, pres.shape)
    pb[:nC, 0] = np.maximum(pb[:nC, 0], 9.05e4)  # a level at or below 900 hPa in every column: mxaerl > 0
    qr = np.where(qc > 1e-4, qc * rng.uniform(0.0, 0.5, qc.shape), 0.0)
    qg = np.zeros_like(qc)
    zw = np.concatenate([np.zeros((nC, 1)), np.cumsum(dz, axis=1)], axis=1) + rng.uniform(0, 2000, (nC, 1))
    zmid = 0.5 * (zw[:, 1:] + zw[:, :-1])
    rho = pres / (cols.RGAS * t) * (1.0 + qv)
    with open(path, "wb") as o:
        for name, kind, dims, data in recs:
            if name == "hdr":
                h = arr["hdr"][1].copy()
                h[8] = 1  # the CAM schemes
                cols.put(o, "hdr", h, kind=1)
            elif name == "time":
                cols.put(o, "time", tm5)
            elif name == "aerosols":
                cols.put(o, "aerosols", np.zeros((ncell, NAERLEV, NAER)))
            elif name == "m_hybi":
                cols.put(o, "m_hybi", np.zeros((ncell, NAERLEV)))
            elif name.startswith("@"):
                continue
            else:
                cols.put(o, name, arr[name][1], kind=kind)
        cols.put(o, "pressure_base", pb)
        for name, kind, dims, data in recs:
            if name.startswith("@"):
                cols.put(o, name, arr[name][1])
        for n, a in [("@qr_p", qr), ("@qg_p", qg), ("@zmid_p", zmid), ("@rho_p", rho)]:
            cols.put(o, n, np.ascontiguousarray(a.T))


if __name__ == "__main__":
    if sys.argv[1] == "make":
        make(sys.argv[2], *map(int, sys.argv[3:8]))
    else:
        sys.exit(cols.compare(sys.argv[2], sys.argv[3], sys.argv[4]))
