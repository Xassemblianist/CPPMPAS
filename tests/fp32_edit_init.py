#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Copy an MPAS init file (dimensions, global attributes, variables with their attributes and values, the same NetCDF
format) with one change, for the FP32 refusal tests of tests/fp32.cmake:

  fp32_edit_init.py <in.nc> <out.nc> density        meshDensity of the first cell 0.5 (a variable-resolution mesh)
  fp32_edit_init.py <in.nc> <out.nc> levels <N>     nVertLevels = N (nVertLevelsP1 = N + 1): every variable on those
                                                    dimensions keeps its first N (N + 1) levels; N <= the file's
"""
import sys

import netCDF4 as nc


def main():
    src, dst, mode = sys.argv[1:4]
    nlev = int(sys.argv[4]) if mode == "levels" else None
    if mode not in ("density", "levels"):
        print(f"unknown mode {mode}")
        return 2
    with nc.Dataset(src) as a, nc.Dataset(dst, "w", format=a.data_model) as b:
        a.set_auto_maskandscale(False)
        a.set_auto_chartostring(False)
        if mode == "levels" and not 1 <= nlev <= len(a.dimensions["nVertLevels"]):
            print(f"{src}: nVertLevels {len(a.dimensions['nVertLevels'])}, asked {nlev}")
            return 1
        new = {"nVertLevels": nlev, "nVertLevelsP1": None if nlev is None else nlev + 1}
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, dim in a.dimensions.items():
            n = new.get(name) if mode == "levels" and name in new else len(dim)
            b.createDimension(name, None if dim.isunlimited() else n)
        for name, var in a.variables.items():
            out = b.createVariable(name, var.dtype, var.dimensions)
            out.setncatts({k: var.getncattr(k) for k in var.ncattrs()})
            out.set_auto_maskandscale(False)
            out.set_auto_chartostring(False)
            idx = tuple(slice(0, len(a.dimensions[d]) if b.dimensions[d].isunlimited() else len(b.dimensions[d]))
                        for d in var.dimensions)
            out[...] = var[idx] if var.dimensions else var[...]
        if mode == "density":
            b.variables["meshDensity"][0] = 0.5
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
