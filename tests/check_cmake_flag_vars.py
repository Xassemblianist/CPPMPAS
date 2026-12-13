#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""No CMake file of the project writes a compile-flag variable: CMAKE_<LANG>_FLAGS and CMAKE_<LANG>_FLAGS_<CONFIG>
(CUDA, CXX, C, Fortran, any configuration) belong to the user and to CMake. The project adds its flags as compile
options (add_compile_options, target_compile_options), which follow these variables on the compiler's command line,
and checks the variables' values (cppmpas_check_fp_variables, tests/check_fp_flags.py, tests/check_cuda_flags.py).
A `set(CMAKE_CUDA_FLAGS_RELEASE "-O3")` would replace CMake's Release flags "-O3 -DNDEBUG" and whatever the user gave
without any refused flag appearing (nothing for those checks to see), and only in the CUDA build: this scan of the
source finds it in every build, the CPU one included.

Every command that can write a variable (set, unset, string, list, math, separate_arguments, set_property, file,
get_property, get_*_property, get_filename_component, cmake_path, option) is refused when one of its unquoted
arguments is such a variable's name; a quoted argument, a ${...} reference and a comment are not writes.

usage: check_cmake_flag_vars.py <source dir>   (CMakeLists.txt files and *.cmake files below it, build trees skipped)
"""
import re
import sys
from pathlib import Path

FLAGS_VAR = re.compile(r"^CMAKE_[A-Za-z]+_FLAGS(_[A-Za-z0-9_]+)?$")
WRITERS = {"set", "unset", "string", "list", "math", "separate_arguments", "set_property", "file", "get_property",
           "get_target_property", "get_directory_property", "get_source_file_property", "get_test_property",
           "get_filename_component", "cmake_path", "option"}
CALL = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(")


def strip_comments(text):
    """the text with # comments blanked (a # inside a quoted argument stays)"""
    out, q = [], False
    i = 0
    while i < len(text):
        c = text[i]
        if c == "\\" and q:
            out.append(text[i:i + 2])
            i += 2
            continue
        if c == '"':
            q = not q
        if c == "#" and not q:
            j = text.find("\n", i)
            j = len(text) if j < 0 else j
            out.append(" " * (j - i))
            i = j
            continue
        out.append(c)
        i += 1
    return "".join(out)


def arguments(text, start):
    """the unquoted arguments of the call whose '(' is at start (nested parentheses kept), and the end index"""
    depth, i, args, cur, q = 1, start + 1, [], "", False
    while i < len(text) and depth:
        c = text[i]
        if q:
            if c == "\\":
                i += 2
                continue
            if c == '"':
                q = False
            i += 1
            continue
        if c == '"':
            q = True
            cur = ""
        elif c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                break
        elif c.isspace():
            if cur:
                args.append(cur)
            cur = ""
            i += 1
            continue
        if not q and c not in '"()':
            cur += c
        i += 1
    if cur:
        args.append(cur)
    return args, i


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    root = Path(sys.argv[1])
    files = [p for p in sorted(root.rglob("*")) if p.is_file() and (p.name == "CMakeLists.txt" or p.suffix == ".cmake")
             and not any(part.startswith("build") or part == ".git" or part == "CMakeFiles" for part in p.relative_to(root).parts[:-1])]
    if not (root / "CMakeLists.txt").is_file():
        print(f"FAIL {root}: no CMakeLists.txt")
        return 1
    bad = 0
    for f in files:
        text = strip_comments(f.read_text())
        for m in CALL.finditer(text):
            if m.group(1).lower() not in WRITERS:
                continue
            args, _ = arguments(text, m.end() - 1)
            for a in args:
                if FLAGS_VAR.match(a):
                    no = text.count("\n", 0, m.start()) + 1
                    print(f"FAIL {f.relative_to(root)}:{no}: {m.group(1)}(...) writes {a}")
                    bad += 1
    print(f"{len(files)} CMake files scanned, {bad} writes of a CMAKE_<LANG>_FLAGS variable")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
