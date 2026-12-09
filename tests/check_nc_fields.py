#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A file written by `cppmpas init --fields ...` holds the fields asked for: it opens as NetCDF and every named
variable is in it with at least one value. A missing file, a file that is not classic-format NetCDF (what cppmpas
writes), a file shorter than its header says (tools/mpas_compare.py's header check), a missing variable or one with
no value is a failure.

usage: check_nc_fields.py <file.nc> <var>[,<var>...]
"""
import sys
from pathlib import Path

import netCDF4 as nc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import mpas_compare  # noqa: E402  (its raw header reader)


def main():
    if len(sys.argv) != 3 or not sys.argv[2]:
        print(__doc__)
        return 2
    path, names = sys.argv[1], sys.argv[2].split(",")
    try:
        h = mpas_compare.classic_header(path)
    except (mpas_compare.InputError, OSError) as exc:
        print(f"FAIL {path}: {exc}")
        return 1
    if h is None:
        print(f"FAIL {path}: not a classic-format NetCDF file")
        return 1
    problems = mpas_compare.header_problems(Path(path), h)
    for p in problems:
        print(f"FAIL {path}: {p}")
    if problems:
        return 1
    try:
        d = nc.Dataset(path)
    except (OSError, RuntimeError) as exc:
        print(f"FAIL {path}: not a NetCDF file ({exc})")
        return 1
    bad = 0
    with d:
        for n in names:
            if n not in d.variables:
                print(f"FAIL {path}: no variable {n}")
                bad += 1
            elif d.variables[n].size == 0:
                print(f"FAIL {path}: {n} has no value")
                bad += 1
            else:
                v = d.variables[n]
                print(f"ok   {n} {v.dimensions} {v.dtype}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
