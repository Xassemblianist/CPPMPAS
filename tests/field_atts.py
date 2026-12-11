#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The attributes of a field MPAS reads from its input or restart file and writes again (io/mpas_writer.cpp
field_atts), for the dycore_*_field_atts and err_field_atts_* tests:

  field_atts.py edit <in.nc> <out.nc> <variable>
      a copy of in.nc whose variable has its attributes in reverse order, the text 'edited' appended to each text
      attribute, and an extra text attribute cppmpas_extra (not in MPAS's Registry)
  field_atts.py numeric <in.nc> <out.nc> <variable> <attribute>
      a copy of in.nc whose variable's text attribute is a double (1.0) instead
  field_atts.py check <edited.nc> <out.nc> <variable> <names>
      the variable's attributes in out.nc are exactly <names> (comma-separated, MPAS's Registry order), each with the
      edited file's value and type: MPAS writes its Registry attribute list with the values the input file has
      (mpas_io_streams.F:4315-4363), not the file's order or its other attributes
"""
import shutil
import sys

import netCDF4 as nc
import numpy as np


def atts(path, var):
    with nc.Dataset(path) as d:
        if var not in d.variables:
            raise SystemExit(f"FAIL: {path} has no variable {var}")
        v = d.variables[var]
        v.set_auto_maskandscale(False)
        return [(k, np.asarray(v.getncattr(k)).dtype.str, np.asarray(v.getncattr(k)).tolist()) for k in v.ncattrs()]


def rewrite(src, dst, var, change):
    shutil.copyfile(src, dst)
    with nc.Dataset(dst, "a") as d:
        v = d.variables[var]
        old = [(k, v.getncattr(k)) for k in v.ncattrs()]
        if any(k == "_FillValue" for k, _ in old):
            raise SystemExit(f"FAIL: {var} has a _FillValue (the netCDF4 module cannot set it again)")
        for k, _ in old:
            v.delncattr(k)
        for k, a in change(old):
            v.setncattr(k, a)


def main():
    if len(sys.argv) == 5 and sys.argv[1] == "edit":
        _, _, src, dst, var = sys.argv

        def change(old):
            return [(k, a + " edited" if isinstance(a, str) else a) for k, a in reversed(old)] + \
                [("cppmpas_extra", "not in the Registry")]
        rewrite(src, dst, var, change)
        print(f"{dst}: {var} attributes {[k for k, *_ in atts(dst, var)]}")
        return 0
    if len(sys.argv) == 6 and sys.argv[1] == "numeric":
        _, _, src, dst, var, att = sys.argv

        def change(old):
            if att not in [k for k, _ in old]:
                raise SystemExit(f"FAIL: {var} has no attribute {att}")
            return [(k, np.float64(1.0) if k == att else a) for k, a in old]
        rewrite(src, dst, var, change)
        print(f"{dst}: {var}:{att} = 1.0 (a double)")
        return 0
    if len(sys.argv) == 6 and sys.argv[1] == "check":
        _, _, edited, out, var, names = sys.argv
        e = {k: (t, x) for k, t, x in atts(edited, var)}
        want = [(k, *e[k]) for k in names.split(",")]
        got = atts(out, var)
        if got != want:
            print(f"FAIL: {out} {var} attributes {got}, expected {want}")
            return 1
        print(f"{var}: {', '.join(f'{k} = {x!r}' for k, _, x in got)}: the Registry's list with the input's values")
        return 0
    raise SystemExit(__doc__)


if __name__ == "__main__":
    raise SystemExit(main())
