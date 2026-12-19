#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a radiation-replay dump (CPPMPAS_RADIATION_DUMP, physics/mpas_atmphys_radiation.cpp write_radiation_dump)
written by the FP32 build: every record parses to the end of the file (name[32], kind int32, count int64, then count
elements of 8 bytes for reals, 4 for integers, 1 for text), and every real is a float widened to a double (the FP32
build's values are floats; a float array written as doubles would give values that are not).

usage: check_radiation_dump.py <radiation.N.bin> [record ...]   (records that must be present)"""
import struct
import sys

import numpy as np


def main():
    path, want = sys.argv[1], sys.argv[2:]
    data = open(path, "rb").read()
    pos, seen, bad = 0, [], []
    while pos < len(data):
        if pos + 44 > len(data):
            print(f"FAIL {path}: a record header cut at byte {pos}")
            return 1
        name = data[pos:pos + 32].split(b"\0", 1)[0].decode()
        kind, count = struct.unpack_from("<iq", data, pos + 32)
        pos += 44
        elem = {0: 8, 1: 4, 2: 1}.get(kind)
        if elem is None or count < 0 or pos + elem * count > len(data):
            print(f"FAIL {path}: record {name}: kind {kind}, count {count} past the end of the file")
            return 1
        if kind == 0:
            x = np.frombuffer(data, dtype="<f8", count=count, offset=pos)
            narrow = x.astype(np.float32).astype(np.float64)
            off = np.flatnonzero(~((narrow == x) | (np.isnan(x) & np.isnan(narrow))))
            if off.size:
                bad.append(f"{name}: {off.size} of {count} values are not floats (first {x[off[0]]!r} at {off[0]})")
        seen.append(name)
        pos += elem * count
    missing = [w for w in want if w not in seen]
    for b in bad:
        print("FAIL", b)
    if missing:
        print("FAIL missing records:", " ".join(missing))
    if bad or missing:
        return 1
    print(f"OK {path}: {len(seen)} records, every real a float")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
