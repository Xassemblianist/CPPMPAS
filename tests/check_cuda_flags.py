#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The compile flags CMake wrote for the CUDA targets (flags.make of the Makefile generators) hold no flag that
changes floating-point results, and every CUDA translation unit gets the strict flags.

For each flags.make given: every flag assignment line ('<LANG>_FLAGS = ...', and a source's own flags, which CMake
records as '# Custom flags: <object>_FLAGS = ...' and nvcc gets after CUDA_FLAGS) must not match REGEX, the refused-flag
pattern of the top-level CMakeLists.txt (_cppmpas_fp_bad, matched as CMake does: on ' <flags> ', so a flag is found
only between separators and a path such as -I/x/Ofast_y is not one). Each CUDA_FLAGS line must hold the strict flags
'--fmad=false --ftz=false --prec-div=true --prec-sqrt=true -Xcompiler=-ffp-contract=off', after '-O3 -DNDEBUG'
when the line has them. A missing or empty file, or a file with no CUDA_FLAGS line, is a failure.

With --release-flags=F (the build's cached CMAKE_CUDA_FLAGS_RELEASE in a Release build), each CUDA_FLAGS line must
also hold F, before the strict flags: a project line that replaced the Release flags (dropping CMake's -DNDEBUG or
the user's) leaves no refused flag behind, but not F.

usage: check_cuda_flags.py <REGEX> [--release-flags=F] <flags.make>...
"""
import re
import sys
from pathlib import Path

ASSIGN = re.compile(r"^(?:#\s*Custom flags:\s*)?(\S*FLAGS)\s*=(.*)$")
STRICT = "--fmad=false --ftz=false --prec-div=true --prec-sqrt=true -Xcompiler=-ffp-contract=off"


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    try:
        bad_rx = re.compile(sys.argv[1])
    except re.error as exc:
        print(f"FAIL the refused-flag pattern does not compile: {exc}")
        return 2
    files, release = sys.argv[2:], None
    if files and files[0].startswith("--release-flags="):
        release = files.pop(0)[len("--release-flags="):].strip() or None
    if not files:
        print("FAIL no flags.make given")
        return 2
    bad = 0
    for f in map(Path, files):
        if not f.is_file() or f.stat().st_size == 0:
            print(f"FAIL {f}: missing or empty")
            bad += 1
            continue
        ncuda = 0
        for no, ln in enumerate(f.read_text().splitlines(), 1):
            m = ASSIGN.match(ln.strip())
            if not m:
                continue
            name, rhs = m.group(1), m.group(2)
            hit = bad_rx.search(f" {rhs} ")
            if hit:
                print(f"FAIL {f}:{no}: {name} holds '{hit.group(1)}', which changes floating-point results")
                bad += 1
            if name == "CUDA_FLAGS":
                ncuda += 1
                i = rhs.find(STRICT)
                if i < 0:
                    print(f"FAIL {f}:{no}: CUDA_FLAGS lacks the strict flags '{STRICT}'")
                    bad += 1
                elif "-O3 -DNDEBUG" in rhs and rhs.find("-O3 -DNDEBUG") > i:
                    print(f"FAIL {f}:{no}: the strict flags come before -O3 -DNDEBUG")
                    bad += 1
                elif release and (f" {release} " not in f" {rhs} " or f" {rhs} ".find(f" {release} ") > i + 1):
                    print(f"FAIL {f}:{no}: CUDA_FLAGS lacks the Release flags '{release}' before the strict flags")
                    bad += 1
        if ncuda == 0:
            print(f"FAIL {f}: no CUDA_FLAGS line")
            bad += 1
        else:
            print(f"{f.parent.name}: {ncuda} CUDA_FLAGS line(s) checked")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
