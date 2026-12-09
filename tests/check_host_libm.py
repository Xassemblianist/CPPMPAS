#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The host code of an FP32 executable imports none of the C library's float functions that glibc 2.41's ports replace
(core/glibc_mathf_host.cpp) and no libmvec function (core/libmvec_f4.hpp): `nm -D --undefined-only` of the
executable must succeed and list at least one import (a dynamic executable imports from libc), and none of them may
be one of those functions. A missing, empty or non-ELF file, or an nm that fails, is a failure (not "no import").

usage: check_host_libm.py <executable>
"""
import re
import subprocess
import sys
from pathlib import Path

FORBIDDEN = re.compile(r"^(_ZGV[A-Za-z0-9_]*|(exp|log|pow|sin|cos|sincos|tan|atan|atan2|asin|acos|sinh|tanh|log10|erf"
                       r"|tgamma)f)(@.*)?$")


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    exe = Path(sys.argv[1])
    if not exe.is_file() or exe.stat().st_size == 0:
        print(f"FAIL {exe}: missing or empty")
        return 1
    with open(exe, "rb") as f:
        if f.read(4) != b"\x7fELF":
            print(f"FAIL {exe}: not an ELF file")
            return 1
    r = subprocess.run(["nm", "-D", "--undefined-only", str(exe)], capture_output=True, text=True)
    if r.returncode != 0:
        print(f"FAIL nm exited {r.returncode}: {r.stderr.strip()}")
        return 1
    syms = [ln.split()[-1] for ln in r.stdout.splitlines() if ln.strip()]
    if not syms:
        print(f"FAIL {exe}: nm lists no undefined dynamic symbol (not a dynamic executable?)")
        return 1
    bad = sorted(s for s in syms if FORBIDDEN.match(s))
    print(f"{exe.name}: {len(syms)} imported symbols, {len(bad)} float libm / libmvec imports")
    for s in bad:
        print(f"  {s}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
