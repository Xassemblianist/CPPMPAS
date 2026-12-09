#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Require that the device code of a CUDA build calls no CUDA math function: its PTX holds no approximate instruction.

The device computes MPAS's libm calls with glibc's ports (core/libm.hpp: core/glibc_math.hpp, glibc_mathf.hpp,
libmvec_x86.hpp, libmvec_f4.hpp), which are IEEE additions, multiplications, divisions (div.rn), square roots
(sqrt.rn), fused multiply-adds where libm has one (fma.rn) and integer operations. CUDA's own float and double math
differ from glibc's, and some of them are built from PTX's approximate transcendental instructions: ex2.approx,
lg2.approx, sin.approx, cos.approx, tanh.approx, rsqrt.approx, sqrt.approx, div.full (the intrinsics __expf, __logf,
__sinf, __fdividef, rsqrtf ...; with this build's flags, nvcc 12.4 sm_75, also expf, tanhf and erff, which use
ex2.approx). A kernel that called std::exp(float) or an intrinsic in place of libm::exp brings one into the PTX.
CUDA's logf, log10f, powf, sinf, atanf and the double functions are polynomials of IEEE operations (measured, same
flags) and leave no trace here, so this check is necessary, not sufficient: tests/test_gpu_libm*.cu compare the
wrappers' results, and the GPU tests the model's output. Not counted: div.approx and rcp.approx, which CUDA's fmodf
uses for its quotient estimate before the exact correction (fmodf's result is exact, as glibc's: RRTMG's MOD and
Noah-MP's call it, std::fmod), and the MUFU instructions ptxas expands div.rn / sqrt.rn into (exact, SASS only).
The PTX is what nvcc wrote (cuobjdump -ptx), so the files given must hold PTX (the static CUDA library does; an
executable built for real architectures holds SASS only).

usage: check_no_approx.py <cuobjdump> <file>...
"""
import re
import subprocess
import sys

APPROX = re.compile(r"^\s*(?:@!?%p\d+\s+)?((?:(?:ex2|lg2|sin|cos|tanh|rsqrt|sqrt)\.approx|div\.full)[a-z0-9.]*)\b")


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    tool, files = sys.argv[1], sys.argv[2:]
    bad = 0
    for f in files:
        r = subprocess.run([tool, "-ptx", f], capture_output=True, text=True)
        ptx = r.stdout
        # function bodies only (a header followed by '{'): a declaration ending in ';' has no instruction to check
        funcs = len(re.findall(r"^\s*(?:\.visible\s+|\.weak\s+)?\.(?:entry|func)\b[^;{]*\{", ptx, re.M))
        if r.returncode != 0 or funcs == 0:
            print(f"{f}: no PTX (cuobjdump exit {r.returncode}): nothing to check, a failure")
            bad += 1
            continue
        hits, fn = {}, "?"
        for ln in ptx.split("\n"):
            m = re.match(r"^\s*(?:\.visible\s+|\.weak\s+)?\.(?:entry|func)\s+(?:\([^)]*\)\s*)?([A-Za-z_0-9$]+)", ln)
            if m:
                fn = m.group(1)
            m = APPROX.match(ln)
            if m:
                hits.setdefault(m.group(1), []).append(fn)
        n = sum(len(v) for v in hits.values())
        print(f"{f}: PTX of {funcs} functions, {n} approximate instructions")
        for op, fns in sorted(hits.items()):
            print(f"  {op}: {len(fns)} (first in {fns[0]})")
        bad += n
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
