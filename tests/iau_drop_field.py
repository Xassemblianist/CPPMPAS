#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Copy an MPAS 'iau' stream file (dimensions, global attributes, variables with their attributes and values, in the
same NetCDF format) without one variable, for the refusal test err_RGIAU_nofield.

usage: iau_drop_field.py <in.nc> <out.nc> <variable>
"""
import sys

import netCDF4 as nc


def main():
    src, dst, drop = sys.argv[1:4]
    with nc.Dataset(src) as a, nc.Dataset(dst, "w", format=a.data_model) as b:
        a.set_auto_maskandscale(False)
        a.set_auto_chartostring(False)
        if drop not in a.variables:
            print(f"{src} has no variable {drop}")
            return 1
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, dim in a.dimensions.items():
            b.createDimension(name, None if dim.isunlimited() else len(dim))
        for name, var in a.variables.items():
            if name == drop:
                continue
            out = b.createVariable(name, var.dtype, var.dimensions)
            out.setncatts({k: var.getncattr(k) for k in var.ncattrs()})
            out.set_auto_maskandscale(False)
            out.set_auto_chartostring(False)
            out[...] = var[...]
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
