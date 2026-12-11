#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The attributes of a field MPAS reads from its input or restart stream, for dycore_RGNMP_restart_fillvalue.

  pool_atts.py edit <in.nc> <out.nc> <variable> <attribute> <value>
      a copy of in.nc whose variable has a double attribute (one value) set to value in place: the same file, the
      attributes in the same order (the NetCDF C library's nc_put_att_double on the attribute the file has; the
      netCDF4 module refuses to set a _FillValue after the variable's creation)
  pool_atts.py check <in.nc> <out.nc> <variable>
      the variable's attributes in out.nc are in.nc's: the same names in the same order, types and values

MPAS reads each attribute of a field's Registry attribute list from the file (mpas_io_streams.F:4346-4360,
put_get_field_atts; a real one such as _FillValue with mpas_io.F:4653-4800) and an output stream writes that list
(:4329-4344): a field of a restart file written by MPAS (the Registry's attributes, in its order) is written back with
the file's values.
"""
import ctypes
import ctypes.util
import shutil
import sys

import netCDF4 as nc
import numpy as np

NC_WRITE, NC_DOUBLE = 0x0001, 6


def atts(path, var):
    with nc.Dataset(path) as d:
        if var not in d.variables:
            raise SystemExit(f"FAIL: {path} has no variable {var}")
        v = d.variables[var]
        v.set_auto_maskandscale(False)
        out = []
        for k in v.ncattrs():
            a = v.getncattr(k)
            out.append((k, type(a).__name__, np.asarray(a).dtype.str, np.asarray(a).tolist()))
        return out


def edit(src, dst, var, att, value):
    shutil.copyfile(src, dst)
    name = ctypes.util.find_library("netcdf")
    if not name:
        raise SystemExit("FAIL: no NetCDF C library")
    lib = ctypes.CDLL(name)
    ncid, varid = ctypes.c_int(), ctypes.c_int()
    xtype, length = ctypes.c_int(), ctypes.c_size_t()

    def ok(rc, what):
        if rc != 0:
            lib.nc_strerror.restype = ctypes.c_char_p
            raise SystemExit(f"FAIL: {what}: {lib.nc_strerror(rc).decode()}")

    ok(lib.nc_open(dst.encode(), NC_WRITE, ctypes.byref(ncid)), f"open {dst}")
    ok(lib.nc_inq_varid(ncid, var.encode(), ctypes.byref(varid)), f"variable {var}")
    ok(lib.nc_inq_att(ncid, varid, att.encode(), ctypes.byref(xtype), ctypes.byref(length)), f"{var}:{att}")
    if xtype.value != NC_DOUBLE or length.value != 1:
        raise SystemExit(f"FAIL: {var}:{att} is not one double (type {xtype.value}, length {length.value})")
    before = atts(src, var)
    ok(lib.nc_redef(ncid), "redef")
    x = ctypes.c_double(float(value))
    ok(lib.nc_put_att_double(ncid, varid, att.encode(), NC_DOUBLE, ctypes.c_size_t(1), ctypes.byref(x)), "put_att")
    ok(lib.nc_close(ncid), "close")
    after = atts(dst, var)
    want = [(k, t, s, float(value) if k == att else v) for k, t, s, v in before]
    if after != want:
        raise SystemExit(f"FAIL: {dst} {var} attributes {after}, expected {want}")
    print(f"{dst}: {var}:{att} = {float(value)!r}, attributes {[k for k, *_ in after]}")
    return 0


def check(src, out, var):
    a, b = atts(src, var), atts(out, var)
    if a != b:
        print(f"FAIL: {out} {var} attributes {b}, the input's {a}")
        return 1
    print(f"{var}: the {len(a)} attributes of the input ({', '.join(f'{k} = {v!r}' for k, _, _, v in a)}): SAME")
    return 0


def main():
    if len(sys.argv) == 7 and sys.argv[1] == "edit":
        return edit(*sys.argv[2:7])
    if len(sys.argv) == 5 and sys.argv[1] == "check":
        return check(*sys.argv[2:5])
    raise SystemExit(__doc__)


if __name__ == "__main__":
    raise SystemExit(main())
