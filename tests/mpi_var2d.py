#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A copy of an init file whose var2d (the GWDO's orographic standard deviation) is 0 on every cell that one block of a
partition owns, for the multi-rank check of physics_compatibility_check (mpas_atmphys_control.F:459-533): MPAS takes
the maximum of var2d over the ranks (mpas_dmpar_max_real, :498), so a run whose other blocks hold var2d > 0 passes the
check on every rank; a rank that looked only at its own cells would stop with the GWDO error.

usage: mpi_var2d.py INIT PARTITION BLOCK OUT
"""
import shutil
import sys

import netCDF4 as nc
import numpy as np


def main():
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    init, partition, block, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    owner = np.array([int(x) for x in open(partition).read().split()])
    shutil.copyfile(init, out)
    with nc.Dataset(out, "r+") as d:
        d.set_auto_maskandscale(False)
        v = d["var2d"]
        a = np.asarray(v[:])
        if a.shape[-1] != owner.size:
            raise SystemExit(f"{init}: var2d has {a.shape[-1]} cells, the partition {owner.size}")
        a[..., owner == block] = 0.0
        if not (a[..., owner != block] > 0).any():
            raise SystemExit("the other blocks hold no var2d > 0: the check would fail on every rank")
        v[:] = a
    print(f"var2d = 0 on the {int((owner == block).sum())} cells of block {block}")


if __name__ == "__main__":
    main()
