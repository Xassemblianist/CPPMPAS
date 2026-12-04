#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the column-work reports of a run under CPPMPAS_COLUMN_BUDGET_MIB (core/column_work.hpp; the line each rank
writes to stderr at the end of `cppmpas run`, tools/cppmpas.cpp): one report per rank, the budget the run was given,
the buffer storage in use, a column work buffer within the budget, and launches chunked (the budget smaller than the
columns of a launch). --max-stack: the CUDA build's report also gives the stack reservation, which must stay at or
below that many bytes per thread (the kernels with large frames keep their arrays in the buffer). --budget-mib 0: a
run without a budget whose ranks share a device (the buffer storage in use; no budget, so no chunk is required).

usage: check_column_budget.py <log> --ranks N --budget-mib B [--max-stack BYTES]
"""
import argparse
import re
import sys

LINE = re.compile(r"rank (\d+): .*column budget (\d+) MiB, column work buffer ([0-9.]+) MiB, (\d+) of (\d+) column "
                  r"calls chunked \((\d+) launches\), buffer storage (yes|no)(?:, stack (\d+) bytes per thread)?")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("log")
    ap.add_argument("--ranks", type=int, required=True)
    ap.add_argument("--budget-mib", type=int, required=True)
    ap.add_argument("--max-stack", type=int)
    a = ap.parse_args()
    with open(a.log, errors="replace") as f:
        text = f.read()
    seen = {}
    bad = []
    for m in LINE.finditer(text):
        r = int(m.group(1))
        if r in seen:
            bad.append(f"rank {r}: two reports")
        seen[r] = m
    if sorted(seen) != list(range(a.ranks)):
        bad.append(f"reports of ranks {sorted(seen)}, expected 0..{a.ranks - 1}")
    for r, m in sorted(seen.items()):
        budget, buf = int(m.group(2)), float(m.group(3))
        chunked, calls, launches = int(m.group(4)), int(m.group(5)), int(m.group(6))
        print(f"rank {r}: budget {budget} MiB, buffer {buf:.3f} MiB, {chunked} of {calls} calls chunked, "
              f"{launches} launches, storage {m.group(7)}, stack {m.group(8)}")
        if budget != a.budget_mib:
            bad.append(f"rank {r}: budget {budget} MiB, expected {a.budget_mib}")
        if m.group(7) != "yes":
            bad.append(f"rank {r}: the buffer storage is not in use")
        if a.budget_mib > 0:
            if not 0 < buf <= a.budget_mib:
                bad.append(f"rank {r}: column work buffer {buf} MiB outside (0, {a.budget_mib}]")
            if chunked < 1 or launches <= calls:
                bad.append(f"rank {r}: no chunked launch ({chunked} of {calls} calls, {launches} launches)")
        elif buf <= 0:
            bad.append(f"rank {r}: no column work buffer")
        if a.max_stack is not None:
            if m.group(8) is None:
                bad.append(f"rank {r}: no stack reservation in the report")
            elif int(m.group(8)) > a.max_stack:
                bad.append(f"rank {r}: stack {m.group(8)} bytes per thread, more than {a.max_stack}")
    for b in bad:
        print("FAIL", b)
    print("column budget:", "FAILED" if bad else "OK")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
