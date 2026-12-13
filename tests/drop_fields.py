#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Fields absent from an init file (dycore_RGNMP_soil_absent): copy an MPAS file without some variables, and check
that a written file holds variables whose every value is the Registry default 0.

usage: drop_fields.py drop <in.nc> <out.nc> <var>[,<var>...]
       drop_fields.py zero <file.nc> <var>[,<var>...]
"""
import sys

import netCDF4 as nc
import numpy as np


def drop(src, dst, names):
    with nc.Dataset(src) as a, nc.Dataset(dst, "w", format=a.data_model) as b:
        a.set_auto_maskandscale(False)
        a.set_auto_chartostring(False)
        missing = [n for n in names if n not in a.variables]
        if missing:
            print(f"FAIL {src} has no variable {', '.join(missing)}")
            return 1
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, dim in a.dimensions.items():
            b.createDimension(name, None if dim.isunlimited() else len(dim))
        for name, var in a.variables.items():
            if name in names:
                continue
            out = b.createVariable(name, var.dtype, var.dimensions)
            out.setncatts({k: var.getncattr(k) for k in var.ncattrs()})
            out.set_auto_maskandscale(False)
            out.set_auto_chartostring(False)
            out[...] = var[...]
    return 0


def zero(path, names):
    with nc.Dataset(path) as f:
        f.set_auto_maskandscale(False)
        for n in names:
            if n not in f.variables:
                print(f"FAIL {path} has no variable {n}")
                return 1
            v = np.asarray(f.variables[n][...])
            if v.size == 0 or np.any(v != 0) or np.any(np.signbit(v)):
                print(f"FAIL {path}: {n} is not +0 everywhere")
                return 1
    print(f"OK {path}: {', '.join(names)} are +0 everywhere")
    return 0


def main():
    if len(sys.argv) == 5 and sys.argv[1] == "drop":
        return drop(sys.argv[2], sys.argv[3], sys.argv[4].split(","))
    if len(sys.argv) == 4 and sys.argv[1] == "zero":
        return zero(sys.argv[2], sys.argv[3].split(","))
    print(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
