#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A step file of a run no reference has (physics_year_end_last_step): its one record holds the given xtime, and every
floating-point variable has at least one value, all of them finite. A missing file, a file that is not classic-format
NetCDF (what cppmpas writes), a file shorter than its header says (tools/mpas_compare.py's header check), another
xtime, a variable with no value or a NaN or infinity is a failure.

usage: check_step_file.py <file.nc> <xtime>
"""
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import mpas_compare  # noqa: E402  (its raw header reader)


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    path, want = sys.argv[1], sys.argv[2]
    try:
        h = mpas_compare.classic_header(path)
    except (OSError, mpas_compare.InputError) as e:
        print(f"FAIL {path}: {e}")
        return 1
    if h is None:
        print(f"FAIL {path}: not a classic-format NetCDF file")
        return 1
    with nc.Dataset(path) as f:
        f.set_auto_maskandscale(False)
        f.set_auto_chartostring(False)
        if "xtime" not in f.variables or f.dimensions["Time"].size != 1:
            print(f"FAIL {path}: no xtime or not one record")
            return 1
        xt = bytes(np.asarray(f.variables["xtime"][0]).tobytes()).decode("ascii", "replace").rstrip(" \0")
        if xt != want:
            print(f"FAIL {path}: xtime '{xt}', expected '{want}'")
            return 1
        n = 0
        for name, v in f.variables.items():
            if v.dtype.kind != "f":
                continue
            a = np.asarray(v[...])
            if a.size == 0 or not np.all(np.isfinite(a)):
                print(f"FAIL {path}: {name} has no value or a value that is not finite")
                return 1
            n += 1
    if n == 0:
        print(f"FAIL {path}: no floating-point variable")
        return 1
    print(f"OK {path}: xtime {want}, {n} floating-point variables finite")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
