#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Values of a multi-rank run against a reference: every variable of every reference file matching GLOB in REF_DIR
against the candidate file of the same name in CAND_DIR, raw bytes (tolerance 0; -0.0 differs from +0.0). Global
attributes are not compared (a one-rank reference's `history` names one rank; dycore_compare.py compares them with a
reference of the same number of ranks). On a difference it reports the first one: the file (files in name order, the
step files' order in time), the variable, the first differing element (global ID and level), both values and their
distance in ULPs, the rank that owns the element in PARTITION (config_block_decomp_file_prefix + N), and whether the
element lies in another rank's halo (within two cells of another block: halo cells, or an edge / a vertex touching
one) or inside its block. INIT is the case's init file (cellsOnCell, cellsOnEdge, cellsOnVertex). A run that compares
fewer than N variables is a failure, and so are a variable with no value, a candidate file matching GLOB that the
reference lacks, a candidate variable the reference file lacks, and a candidate that is the reference file itself (the
same directory, or a link).

usage: mpi_compare.py REF_DIR CAND_DIR PARTITION INIT GLOB N
Exit status: 0 identical, 1 differences, 2 usage or input error.
"""
import os
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np


def ulps(a, b):
    def ordered(v):
        i = int(np.array(v, dtype=np.float64).view(np.int64))
        return i if i >= 0 else -(2 ** 63) - i - 1
    return abs(ordered(a) - ordered(b))


def locate(init, owner, dim, gid):
    """Owner rank of element gid (1-based) of dimension dim, and whether it is near another block."""
    with nc.Dataset(init) as d:
        d.set_auto_maskandscale(False)
        coc = np.asarray(d["cellsOnCell"][:])
        noc = np.asarray(d["nEdgesOnCell"][:])

        def ring(c):  # the cells within two cells of c (1-based IDs)
            out = {c}
            for _ in range(2):
                out |= {int(x) for y in list(out) for x in coc[y - 1][:noc[y - 1]] if x > 0}
            return out

        if dim == "nCells":
            cells = [gid]
        elif dim == "nEdges":
            cells = [int(c) for c in np.asarray(d["cellsOnEdge"][gid - 1]) if c > 0]
        elif dim == "nVertices":
            cells = [int(c) for c in np.asarray(d["cellsOnVertex"][gid - 1]) if c > 0]
        else:
            return "an element without a mesh dimension"
    rank = owner[cells[0] - 1]
    near = {owner[c - 1] for c0 in cells for c in ring(c0)} - {rank}
    where = f"in another rank's halo (ranks {sorted(near)})" if near else "inside its block (in no other rank's halo)"
    return f"owned by rank {rank}, {where}"


def main(argv):
    if len(argv) != 6:
        print(__doc__)
        return 2
    ref_dir, cand_dir, partition, init, pattern, want = Path(argv[0]), Path(argv[1]), Path(argv[2]), Path(argv[3]), argv[4], int(argv[5])
    owner = [int(x) for x in partition.read_text().split()]
    files = sorted(ref_dir.glob(pattern))
    if not files:
        print(f"ERROR no reference file {pattern} in {ref_dir}")
        return 2
    extra = sorted({p.name for p in cand_dir.glob(pattern)} - {p.name for p in files})
    if extra:
        print(f"ERROR the candidate has files the reference lacks: {extra[:5]}")
        return 1
    compared = 0
    for ref in files:
        cand = cand_dir / ref.name
        if not cand.is_file():
            print(f"ERROR {cand} missing")
            return 1
        if os.path.samefile(ref, cand):
            print(f"ERROR {cand} is the reference file {ref} (the same directory or a link)")
            return 2
        with nc.Dataset(ref) as a, nc.Dataset(cand) as b:
            for ds in (a, b):
                ds.set_auto_maskandscale(False)
                ds.set_auto_chartostring(False)
            only = sorted(set(b.variables) - set(a.variables))
            if only:
                print(f"DIFF {ref.name}: variables only in the candidate: {only[:5]}")
                return 1
            for name, va in a.variables.items():
                if name not in b.variables:
                    print(f"DIFF {ref.name} {name}: not in the candidate")
                    return 1
                vb = b.variables[name]
                x, y = np.asarray(va[...]), np.asarray(vb[...])
                compared += 1
                if x.dtype != y.dtype or x.shape != y.shape or va.dimensions != vb.dimensions:
                    print(f"DIFF {ref.name} {name}: type, shape or dimensions {x.dtype}{x.shape} | {y.dtype}{y.shape}")
                    return 1
                if x.size == 0:
                    print(f"DIFF {ref.name} {name}: no value (shape {x.shape}): nothing to compare")
                    return 1
                if x.tobytes() == y.tobytes():
                    continue
                # first difference in file order (Time, element, level, ...)
                xb = x.reshape(-1).view(np.uint8).reshape(x.size, -1) if x.size else x
                yb = y.reshape(-1).view(np.uint8).reshape(y.size, -1) if y.size else y
                flat = int(np.argmax(np.any(xb != yb, axis=1)))
                index = np.unravel_index(flat, x.shape)
                dims = list(va.dimensions)
                parts = [f"{d}={i + 1}" for d, i in zip(dims, index)]
                elem = next(((d, int(i) + 1) for d, i in zip(dims, index) if d in ("nCells", "nEdges", "nVertices")), None)
                msg = f"FIRST DIFF {ref.name} {name} at {', '.join(parts)}: reference {x.flat[flat]!r} candidate {y.flat[flat]!r}"
                if x.dtype.kind == "f":
                    msg += f" ({ulps(x.flat[flat], y.flat[flat])} ULP)"
                if elem:
                    msg += f"; {elem[0]} {elem[1]} " + locate(init, owner, elem[0], elem[1])
                ndiff = int(np.count_nonzero(np.any(xb != yb, axis=1)))
                print(msg + f"; {ndiff} of {x.size} values differ")
                return 1
    print(f"SAME {compared} variables in {len(files)} files")
    if compared < want:
        print(f"ERROR compared {compared} variables, expected at least {want}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
