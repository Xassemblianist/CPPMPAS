#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""An init file read as a grid (`cppmpas info <init>` without --init): its vertical fields (dimension nVertLevels or
nVertLevelsP1) are left out (src/io/mpas_reader.cpp). The check writes a copy of the init file without any variable
of a vertical dimension (same NetCDF format, dimensions and attributes) and runs `info` on both: every line but the
first (the file name) must be the same, the number of fields read included, and that number must be above 0. A
loader that kept a vertical field of the init file would read more fields from it than from the copy.

usage: check_grid_of_init.py <cppmpas> <init.nc> <work dir>
"""
import subprocess
import sys
from pathlib import Path

import netCDF4 as nc

VERTICAL = {"nVertLevels", "nVertLevelsP1"}


def strip(src, dst):
    with nc.Dataset(src) as a, nc.Dataset(dst, "w", format=a.data_model) as b:
        a.set_auto_maskandscale(False)
        b.set_fill_off()
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, d in a.dimensions.items():
            b.createDimension(name, None if d.isunlimited() else len(d))
        kept = 0
        for name, v in a.variables.items():
            if VERTICAL & set(v.dimensions):
                continue
            w = b.createVariable(name, v.datatype, v.dimensions)
            w.set_auto_maskandscale(False)
            w.setncatts({k: v.getncattr(k) for k in v.ncattrs()})
            w[...] = v[...]
            kept += 1
    return kept


def info(exe, path):
    r = subprocess.run([exe, "info", str(path)], capture_output=True, text=True)
    return r.returncode, r.stdout.splitlines(), r.stderr


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        return 2
    exe, init, work = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=True)
    grid = work / ("grid_of_" + init.name)
    grid.unlink(missing_ok=True)
    strip(init, grid)
    ra, la, ea = info(exe, init)
    rb, lb, eb = info(exe, grid)
    grid.unlink()
    print("\n".join(la))
    if ra != 0 or rb != 0:
        print(f"FAIL info exited {ra} on {init.name}, {rb} on the copy without vertical fields\n{ea}{eb}")
        return 1
    n = [l for l in la if l.startswith("fields read ")]
    if len(n) != 1 or int(n[0].split()[-1]) < 1:
        print(f"FAIL no 'fields read N' line with N > 0 for {init.name}")
        return 1
    if la[1:] != lb[1:]:
        for x, y in zip(la[1:], lb[1:]):
            if x != y:
                print(f"FAIL init file: {x!r}\n     copy without vertical fields: {y!r}")
        if len(la) != len(lb):
            print(f"FAIL {len(la)} lines of info for the init file, {len(lb)} for the copy")
        return 1
    print(f"ok   the init file read as a grid reads what the copy without vertical fields reads ({n[0]})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
