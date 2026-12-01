#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the sounding files of a run with a reference run directory, byte for byte.

Every *.snd file of the reference directory (mpas_soundings.F soundings_compute: one per station each time the
sounding alarm rings) must be in the candidate directory with the same bytes, the candidate may hold no other *.snd
file, and the reference must hold exactly the given number of them.

usage: compare_soundings.py <reference dir> <candidate dir> <files>
"""
import sys
from pathlib import Path


def main():
    ref, cand, count = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
    left = {p.name: p for p in ref.glob("*.snd") if p.is_file()}
    right = {p.name: p for p in cand.glob("*.snd") if p.is_file()}
    bad = 0
    if len(left) != count:
        print(f"the reference holds {len(left)} sounding files, expected {count}")
        bad += 1
    for name in sorted(left.keys() - right.keys()):
        print(f"MISSING {name}")
        bad += 1
    for name in sorted(right.keys() - left.keys()):
        print(f"EXTRA {name}")
        bad += 1
    same = 0
    for name in sorted(left.keys() & right.keys()):
        a, b = left[name].read_bytes(), right[name].read_bytes()
        if a == b:
            same += 1
            continue
        bad += 1
        la, lb = a.decode("latin-1").splitlines(), b.decode("latin-1").splitlines()
        first = next((i for i in range(max(len(la), len(lb)))
                      if i >= len(la) or i >= len(lb) or la[i] != lb[i]), None)
        print(f"DIFF {name} line {first + 1}:")
        print(f"  reference: {la[first] if first < len(la) else '<none>'!r}")
        print(f"  candidate: {lb[first] if first < len(lb) else '<none>'!r}")
    print(f"SAME {same} of {len(left)} sounding files")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
