#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The multi-rank check of CAM's mxaerl (aerosol_init, mpas_atmphys_camrad_init.F:470-482): each rank counts the levels
of its owned cells with pressure_base >= 9.e04, takes the maximum over its cells and then the maximum over the ranks
(mpas_dmpar_max_int, :480); the log names each rank's own maximum ('AEROSOLS:mxaerl on node') and the global one
('Background aerosol limited to bottom ... model interfaces').

  mpi_mxaerl.py prepare INIT PARTITION BLOCK OUT
      a copy of INIT whose rho_base is 0.85 times its value at every level k > 1 on the cells that BLOCK owns: their
      pressure_base there (atm_init_coupled_diagnostics, from rho_base * theta_base to the power cp/cv) is below 9.e04,
      so that block's own maximum is at most 1, while every other block keeps RG's
  mpi_mxaerl.py check LOG RANKS
      the log of a run on RANKS ranks (every rank's 'MPAS log:' lines): exactly one pair of lines per rank (RANKS
      own maxima and RANKS limits; the lines carry no rank number, so the counts stand for the ranks), the ranks' own
      maxima differ, and every rank limits the aerosol to their maximum
"""
import re
import shutil
import sys

import netCDF4 as nc
import numpy as np


def prepare(init, partition, block, out):
    owner = np.array([int(x) for x in open(partition).read().split()])
    shutil.copyfile(init, out)
    with nc.Dataset(out, "r+") as d:
        d.set_auto_maskandscale(False)
        v = d["rho_base"]
        a = np.asarray(v[:])  # (Time, nCells, nVertLevels)
        if a.shape[1] != owner.size:
            raise SystemExit(f"{init}: rho_base has {a.shape[1]} cells, the partition {owner.size}")
        cells = a[0, owner == block, :]
        cells[:, 1:] = cells[:, 1:] * 0.85
        a[0, owner == block, :] = cells
        v[:] = a
    print(f"rho_base * 0.85 above level 1 on the {int((owner == block).sum())} cells of block {block}")


def check(log, ranks):
    text = open(log, errors="replace").read()
    # (the ranks write their lines to one stream: a line's pieces may interleave with another rank's, a value not)
    own = [int(x) for x in re.findall(r"--- AEROSOLS:mxaerl on node = (\d+)", text)]
    lim = [int(x) for x in re.findall(r"AEROSOLS:Background aerosol limited to bottom (\d+) model", text)]
    print(f"the ranks' own maxima {own}, the limits {lim}")
    if ranks < 2 or len(own) != ranks or len(lim) != ranks:
        print(f"expected one pair of lines per rank on each of the {ranks} ranks (several ranks)")
        return 1
    if len(set(own)) < 2:
        print("every rank has the same own maximum: the check proves nothing")
        return 1
    if set(lim) != {max(own)}:
        print(f"every rank must limit the aerosol to the maximum over the ranks, {max(own)}")
        return 1
    return 0


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "prepare":
        prepare(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5])
        return 0
    if len(sys.argv) == 4 and sys.argv[1] == "check":
        return check(sys.argv[2], int(sys.argv[3]))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
