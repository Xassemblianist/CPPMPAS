#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A file written by `cppmpas init --fields ...` holds the fields asked for: it opens as NetCDF and every named
variable is in it with at least one value. A missing file, a file that is not NetCDF, a missing variable or one with
no value is a failure.

usage: check_nc_fields.py <file.nc> <var>[,<var>...]
"""
import sys

import netCDF4 as nc


def main():
    if len(sys.argv) != 3 or not sys.argv[2]:
        print(__doc__)
        return 2
    path, names = sys.argv[1], sys.argv[2].split(",")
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
