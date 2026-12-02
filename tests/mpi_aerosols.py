#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The multi-rank check of the Thompson aerosols' initial range (init_thompson_aerosols_forMPAS,
mpas_atmphys_init_microphysics.F:169-230): each rank takes the minimum and maximum of nwfa (and of nifa) over its owned
cells, MPAS the minimum and maximum of those over the ranks (mpas_dmpar_min_real / mpas_dmpar_max_real, :176-177,
207-208), and every rank keeps the field ('climatological GOCART data') unless both are zero.

  mpi_aerosols.py prepare INIT PARTITION BLOCK OUT
      a copy of INIT (which holds no nwfa or nifa: RGTHA's init) with nwfa = 1.e9 and nifa = -1 at every level of the
      cells that BLOCK owns and 0 elsewhere: on the other blocks both are zero, so a rank's own range alone would
      compute the exponential profiles there; nwfa needs the maximum over the ranks, nifa the minimum
  mpi_aerosols.py check LOG RANKS
      the log of a run on RANKS ranks (every rank's 'MPAS log:' lines): every rank keeps both fields
"""
import shutil
import sys

import netCDF4 as nc
import numpy as np


def prepare(init, partition, block, out):
    owner = np.array([int(x) for x in open(partition).read().split()])
    shutil.copyfile(init, out)
    with nc.Dataset(out, "r+") as d:
        d.set_auto_maskandscale(False)
        for name in ("nwfa", "nifa"):
            if name in d.variables:
                raise SystemExit(f"{init} already holds {name}")
        qv = d["qv"]
        if qv.dimensions != ("Time", "nCells", "nVertLevels") or qv.shape[1] != owner.size:
            raise SystemExit(f"{init}: qv is {qv.dimensions} {qv.shape}, the partition has {owner.size} cells")
        for name, value in (("nwfa", 1.e9), ("nifa", -1.)):
            v = d.createVariable(name, "f8", qv.dimensions)
            a = np.zeros(qv.shape)
            a[0, owner == block, :] = value
            v[:] = a
    print(f"nwfa = 1.e9, nifa = -1 on the {int((owner == block).sum())} cells of block {block}, 0 elsewhere")


def check(log, ranks):
    text = open(log, errors="replace").read()
    bad = 0
    for name in ("nwfa", "nifa"):
        kept = text.count(f"--- initialize {name} using the climatological GOCART data.")
        made = text.count(f"--- initialize {name} using an exponential distribution")
        print(f"{name}: kept on {kept} ranks, the exponential profile on {made}")
        if kept != ranks or made:
            print(f"every one of the {ranks} ranks must keep {name} (its range over the ranks is not zero)")
            bad = 1
    return bad


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "prepare":
        prepare(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5])
        return 0
    if len(sys.argv) == 4 and sys.argv[1] == "check":
        return check(sys.argv[2], int(sys.argv[3]))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
