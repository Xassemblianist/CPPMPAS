#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Require that the device code of the CUDA build has no floating-point min / max instruction.

nvcc turns a C++ selection such as `x < 0. ? x : 0.` into PTX min.f64 / max.f64, which order -0.0 below +0.0 and
return the non-NaN operand, unlike the CPU's minsd / maxsd (core/minmax.hpp). Every device selection goes through
core/minmax.hpp's PTX setp + selp instead, so the PTX that cuobjdump extracts from the given files (the CUDA library,
cppmpas_gpu) must hold no min / max of .f64 or .f32 (any modifier), and their SASS (what ptxas made of it) no
DMNMX / FMNMX / HMNMX2 and no DSETP.MIN / DSETP.MAX (sm_80 and later build min.f64 from DSETP.MIN and a select). A
file without PTX (a build for real architectures only) is checked on its SASS alone. Every file must yield SASS
(cuobjdump -sass succeeds with at least one instruction): ptxas is where a setp + selp pair can be folded into
FMNMX / DMNMX, so a clean PTX alone proves nothing about the code that runs. Only function bodies count as PTX
functions (a declaration ending in ';' is not one), and a cuobjdump -ptx that fails is a failure (a build for real
architectures only exits 0 with no PTX).

usage: check_no_fp_minmax.py <cuobjdump> <file>...
"""
import re
import subprocess
import sys

PTX_MINMAX = re.compile(r"^\s*(?:@!?%p\d+\s+)?(min|max)(\.[a-zA-Z0-9]+)*\.(f64|f32|f16|bf16)\b")
# FP64 min / max in SASS: DMNMX, or DSETP.MIN / DSETP.MAX with a select (sm_80: min.f64 is DSETP.MIN.AND + FSEL)
SASS_MINMAX = re.compile(r"\b(DMNMX|FMNMX|HMNMX2|DSETP\.MIN|DSETP\.MAX)\b")


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    tool, files = sys.argv[1], sys.argv[2:]
    bad = 0
    for f in files:
        rc, ptx = run([tool, "-ptx", f])
        # function bodies only (a header followed by '{'): a declaration ending in ';' has no instruction to check
        funcs = len(re.findall(r"^\s*(?:\.visible\s+|\.weak\s+)?\.(?:entry|func)\b[^;{]*\{", ptx, re.M))
        if rc != 0:
            # a build for real architectures only exits 0 with no PTX: a non-zero status is a tool or file error
            print(f"{f}: cuobjdump -ptx failed (status {rc})")
            bad += 1
        elif funcs > 0:
            hits, fn = [], "?"
            for ln in ptx.split("\n"):
                m = re.match(r"^\s*(?:\.visible\s+|\.weak\s+)?\.(?:entry|func)\s+(?:\([^)]*\)\s*)?([A-Za-z_0-9$]+)", ln)
                if m:
                    fn = m.group(1)
                if PTX_MINMAX.match(ln):
                    hits.append(f"{fn}: {ln.strip()}")
            print(f"{f}: PTX of {funcs} functions, {len(hits)} floating-point min/max instructions")
            for h in hits[:40]:
                print("  " + h)
            bad += len(hits)
        rc, sass = run([tool, "-sass", f])
        n = len(re.findall(r"^\s*/\*[0-9a-f]{4}\*/", sass, re.M))
        if rc != 0 or n == 0:
            print(f"{f}: no SASS (cuobjdump -sass status {rc}, {n} instructions): what ptxas made of the PTX is unchecked")
            bad += 1
        else:
            hits = [ln.strip() for ln in sass.split("\n") if SASS_MINMAX.search(ln)]
            print(f"{f}: SASS of {n} instructions, {len(hits)} FP min/max (DMNMX, FMNMX, HMNMX2, DSETP.MIN/MAX)")
            for h in hits[:40]:
                print("  " + h)
            bad += len(hits)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
