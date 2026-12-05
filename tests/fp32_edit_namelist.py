#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Copy a namelist.atmosphere with one option set, for the FP32 refusal tests of tests/fp32.cmake:

  fp32_edit_namelist.py <in> <out> <group> <option> <value>

The option's line is replaced when the file has it, else added as the first line of &<group> (which must exist)."""
import re
import sys


def main():
    src, dst, group, opt, val = sys.argv[1:6]
    lines = open(src).read().split("\n")
    pat = re.compile(r"^\s*" + re.escape(opt) + r"\s*=")
    hits = [i for i, l in enumerate(lines) if pat.match(l)]
    if len(hits) > 1:
        print(f"{src}: {opt} {len(hits)} times")
        return 1
    if hits:
        lines[hits[0]] = f"    {opt} = {val}"
    else:
        g = [i for i, l in enumerate(lines) if l.strip().lower() == "&" + group.lower()]
        if len(g) != 1:
            print(f"{src}: no &{group}")
            return 1
        lines.insert(g[0] + 1, f"    {opt} = {val}")
    open(dst, "w").write("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
