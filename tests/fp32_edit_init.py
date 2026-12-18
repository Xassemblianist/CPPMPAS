#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Copy an MPAS init file (dimensions, global attributes, variables with their attributes and values, the same NetCDF
format) with one change, for the refusal tests of tests/fp32.cmake and tests/refusals.cmake:

  fp32_edit_init.py <in.nc> <out.nc> density        meshDensity of the first cell 0.5 (a variable-resolution mesh)
  fp32_edit_init.py <in.nc> <out.nc> levels <N>     nVertLevels = N (nVertLevelsP1 = N + 1): every variable on those
                                                    dimensions keeps its first N (N + 1) levels; N <= the file's
  fp32_edit_init.py <in.nc> <out.nc> levels <N> sphere   the same with the global attribute on_a_sphere = 'YES' (a
                                                    planar mesh read as a sphere's, for a refusal reached after the
                                                    planar-mesh one)
  fp32_edit_init.py <in.nc> <out.nc> set <var> <v>  the first value of the numeric variable var set to v
  fp32_edit_init.py <in.nc> <out.nc> scale <var> <f>  every value of the numeric variable var times f
  fp32_edit_init.py <in.nc> <out.nc> add <var> <v>  v added to every value of the numeric variable var
  fp32_edit_init.py <in.nc> <out.nc> text <var> <s>  every record of the character variable var set to s (blank
                                                    padded)
  fp32_edit_init.py <in.nc> <out.nc> degree <N>     nEdgesOnCell of the first cell N (<= maxEdges); its cellsOnCell,
                                                    edgesOnCell and verticesOnCell slots beyond the file's count
                                                    repeat its first ones (indices the reader accepts)
"""
import sys

import netCDF4 as nc


def main():
    src, dst, mode = sys.argv[1:4]
    nlev = int(sys.argv[4]) if mode == "levels" else None
    if mode not in ("density", "levels", "set", "scale", "add", "text", "degree"):
        print(f"unknown mode {mode}")
        return 2
    sphere = mode == "levels" and len(sys.argv) == 6 and sys.argv[5] == "sphere"
    if mode == "levels" and len(sys.argv) != 5 and not sphere:
        print("levels: needs N [sphere]")
        return 2
    if mode == "degree" and len(sys.argv) != 5:
        print("degree: needs N")
        return 2
    if mode in ("set", "scale", "add", "text") and len(sys.argv) != 6:
        print(f"{mode}: needs a variable and a value")
        return 2
    with nc.Dataset(src) as a, nc.Dataset(dst, "w", format=a.data_model) as b:
        a.set_auto_maskandscale(False)
        a.set_auto_chartostring(False)
        if mode == "levels" and not 1 <= nlev <= len(a.dimensions["nVertLevels"]):
            print(f"{src}: nVertLevels {len(a.dimensions['nVertLevels'])}, asked {nlev}")
            return 1
        new = {"nVertLevels": nlev, "nVertLevelsP1": None if nlev is None else nlev + 1}
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        if sphere:
            b.setncattr("on_a_sphere", "YES")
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
        if mode == "degree":
            n, old = int(sys.argv[4]), int(a.variables["nEdgesOnCell"][0])
            if not 1 <= n <= len(a.dimensions["maxEdges"]):
                print(f"{src}: maxEdges {len(a.dimensions['maxEdges'])}, asked {n}")
                return 1
            b.variables["nEdgesOnCell"][0] = n
            for name in ("cellsOnCell", "edgesOnCell", "verticesOnCell"):
                row = a.variables[name][0, :]
                for j in range(old, n):
                    row[j] = row[j % old]
                b.variables[name][0, :] = row
        if mode in ("set", "scale", "add", "text"):
            name, val = sys.argv[4], sys.argv[5]
            if name not in b.variables:
                print(f"{src}: no variable {name}")
                return 1
            v = b.variables[name]
            if mode == "text":
                if v.dtype.kind != "S" or not v.dimensions:
                    print(f"{src}: {name} is not a character variable")
                    return 1
                n = v.shape[-1]
                if len(val) > n:
                    print(f"{src}: '{val}' is longer than {name}'s {n} characters")
                    return 1
                row = [c.encode() for c in val.ljust(n)]
                if len(v.dimensions) == 1:
                    v[:] = row
                else:
                    for r in range(v.shape[0]):
                        v[r, :] = row
            else:
                if v.dtype.kind not in "fiu":
                    print(f"{src}: {name} is not numeric")
                    return 1
                x = v[...]
                if mode == "set":
                    x.flat[0] = float(val)
                elif mode == "scale":
                    x = x * float(val)
                else:
                    x = x + float(val)
                v[...] = x.astype(v.dtype)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
