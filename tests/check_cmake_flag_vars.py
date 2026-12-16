#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""No CMake file of the project writes a compile-flag variable: CMAKE_<LANG>_FLAGS, CMAKE_<LANG>_FLAGS_<CONFIG> and
the linker flag variables (CMAKE_EXE_LINKER_FLAGS ...) belong to the user and to CMake, as do the environment's
CFLAGS / CXXFLAGS / CUDAFLAGS / FFLAGS / LDFLAGS / NVCC_PREPEND_FLAGS / NVCC_APPEND_FLAGS. The project adds its flags
as compile options (add_compile_options, target_compile_options), which follow these variables on the compiler's
command line, and checks the variables' values (cppmpas_check_fp_variables, tests/check_fp_flags.py,
tests/check_cuda_flags.py). A `set(CMAKE_CUDA_FLAGS_RELEASE "-O3")` would replace CMake's Release flags
"-O3 -DNDEBUG" and the user's without a refused flag appearing, and only in the CUDA build: this scan of the source
finds it in every build, the CPU one included. (A name computed at run time, set(${v} ..), is caught at configure
time: cppmpas_check_fp_variables refuses a flag variable whose value differs from its cache entry.)

The files: every CMakeLists.txt and *.cmake below the source dir (build trees, directories holding a CMakeCache.txt,
and .git skipped) and every file one of them include()s. They are read as CMake reads them: # line comments,
#[[ ]] / #[=[ ]=] bracket comments, "quoted" (escapes) and [[ ]] / [=[ ]=] bracket arguments. An argument whose text
is such a variable's name, ENV{name} of one of those environment variables, or a computed name (CMAKE_..._FLAGS with
a ${..} in it) is refused in every command but the read-only ones (if, elseif, while, message, add_test,
set_tests_properties) and a foreach's list items.

usage: check_cmake_flag_vars.py <source dir> | --selftest   (--selftest: each way of writing a flag variable below is
       found, in a scratch tree, and the project's own forms are not)
"""
import re
import sys
from pathlib import Path

FLAGS_VAR = re.compile(r"^CMAKE_[A-Za-z_]+_FLAGS(_[A-Za-z0-9_]+)?$")
ENV_VAR = re.compile(r"^ENV\{(CFLAGS|CXXFLAGS|CUDAFLAGS|FFLAGS|LDFLAGS|NVCC_PREPEND_FLAGS|NVCC_APPEND_FLAGS)\}$")
COMPUTED = re.compile(r"CMAKE_.*FLAGS|FLAGS.*\$\{|\$\{.*FLAGS")
READ_ONLY = {"if", "elseif", "while", "message", "add_test", "set_tests_properties"}
IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def bracket_close(text, i):
    """for '[' at i opening a bracket argument [=*[, the index after its ]=*], or None"""
    m = re.match(r"\[(=*)\[", text[i:])
    if not m:
        return None
    end = text.find("]" + m.group(1) + "]", i + len(m.group(0)))
    return len(text) if end < 0 else end + len(m.group(1)) + 2


def commands(text):
    """(name, [argument texts], line) of every command invocation"""
    out, i, n = [], 0, len(text)
    while i < n:
        c = text[i]
        if c == "#":
            j = bracket_close(text, i + 1) if text[i + 1:i + 2] == "[" else None
            if j is None:
                j = text.find("\n", i)
                j = n if j < 0 else j
            i = j
            continue
        m = IDENT.match(text, i)
        if m and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_")):
            k = m.end()
            while k < n and text[k] in " \t":
                k += 1
            if k < n and text[k] == "(":
                args, i = arguments(text, k)
                out.append((m.group(0), args, text.count("\n", 0, m.start()) + 1))
                continue
            i = m.end()
            continue
        if c == '"':
            i = quoted(text, i)[1]
            continue
        i += 1
    return out


def quoted(text, i):
    """the content of the quoted argument at i and the index after it"""
    j, s = i + 1, []
    while j < len(text) and text[j] != '"':
        if text[j] == "\\" and j + 1 < len(text):
            s.append(text[j + 1])
            j += 2
            continue
        s.append(text[j])
        j += 1
    return "".join(s), j + 1


def arguments(text, k):
    """the arguments of the call whose '(' is at k (each argument's text), and the index after its ')'"""
    args, cur, depth, i, n = [], "", 1, k + 1, len(text)
    while i < n:
        c = text[i]
        if c == "#":
            j = bracket_close(text, i + 1) if text[i + 1:i + 2] == "[" else None
            if j is None:
                j = text.find("\n", i)
                j = n if j < 0 else j
            if cur:
                args.append(cur)
                cur = ""
            i = j
            continue
        if c == '"' and not cur:
            s, i = quoted(text, i)
            args.append(s)
            continue
        if c == "[" and not cur and bracket_close(text, i) is not None:
            m = re.match(r"\[(=*)\[", text[i:])
            j = bracket_close(text, i)
            args.append(text[i + len(m.group(0)):j - len(m.group(1)) - 2])
            i = j
            continue
        if c == "\\" and i + 1 < n:
            nxt = text[i + 1]
            cur += {"t": "\t", "r": "\r", "n": "\n"}.get(nxt, nxt if not nxt.isalnum() else text[i:i + 2])
            i += 2
            continue
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 0:
                if cur:
                    args.append(cur)
                return args, i + 1
        if c.isspace():
            if cur:
                args.append(cur)
            cur = ""
        elif c not in "()":
            cur += c
        i += 1
    if cur:
        args.append(cur)
    return args, n


def is_build_tree(p):
    return (p / "CMakeCache.txt").is_file() or p.name in (".git", "CMakeFiles")


WRITES = ['set(CMAKE_CUDA_FLAGS_RELEASE "-O3")', 'set("CMAKE_CUDA_FLAGS_RELEASE" "-O3")',
          'set([[CMAKE_CUDA_FLAGS_RELEASE]] "-O3")', 'set([=[CMAKE_CXX_FLAGS]=] "")', 'set(CMAKE_${l}_FLAGS_RELEASE "-O3")',
          'set(x [=["]=])\nset(\n # "\n CMAKE_CUDA_FLAGS_RELEASE "-O3"\n)', 'string(APPEND CMAKE_CXX_FLAGS " -O2")',
          'cmake_language(CALL set CMAKE_CUDA_FLAGS_RELEASE "-O3")',
          'execute_process(COMMAND true OUTPUT_VARIABLE CMAKE_CUDA_FLAGS_RELEASE)',
          'cmake_parse_arguments(CMAKE_CUDA_FLAGS "" "RELEASE" "" RELEASE "-O3")',
          'foreach(CMAKE_CUDA_FLAGS_RELEASE IN ITEMS "-O3")\nendforeach()', 'find_program(CMAKE_CUDA_FLAGS_RELEASE nvcc)',
          'set(ENV{CUDAFLAGS} "-O3")', 'set(CMAKE_EXE_LINKER_FLAGS "")', 'unset(CMAKE_CXX_FLAGS CACHE)',
          'include(flags.inc)', 'include(build_x/f.cmake)',
          'set(CMAKE\\_CUDA\\_FLAGS\\_RELEASE "-O3")',
          'set(ENV{${x}FLAGS} "-O3")',
          'set(CMAKE_CUDA_FLAGS_RELEASE "-O3" CACHE STRING "" FORCE)']
KEEPS = ['foreach(_var CMAKE_CUDA_FLAGS CMAKE_CUDA_FLAGS_RELEASE)\nendforeach()',
         'if(_v MATCHES "^CMAKE_[A-Za-z]+_FLAGS")\nendif()', 'add_compile_options(-O2)  # set(CMAKE_CXX_FLAGS -O2)',
         'message(STATUS "CMAKE_CXX_FLAGS")', 'set(x "-DCMAKE_CXX_FLAGS_RELEASE=-O2")', '#[[ set(CMAKE_CXX_FLAGS -O2) ]]']


def selftest():
    import tempfile
    bad = 0
    with tempfile.TemporaryDirectory() as td:
        for i, body in enumerate(WRITES + KEEPS):
            d = Path(td) / f"c{i}"
            d.mkdir()
            (d / "CMakeLists.txt").write_text("project(x)\n" + body + "\n")
            if "include(" in body:  # an included file of any name, a directory whose name starts with build
                (d / "build_x").mkdir()
                (d / "flags.inc").write_text('set(CMAKE_CXX_FLAGS "-O2")\n')
                (d / "build_x" / "f.cmake").write_text('set(CMAKE_CUDA_FLAGS "-O3")\n')
            got = scan(d, quiet=True)
            want = i < len(WRITES)
            if bool(got) != want:
                print(f"FAIL selftest: {body!r} {'not found' if want else 'refused'}")
                bad += 1
    print(f"selftest: {len(WRITES)} writes, {len(KEEPS)} non-writes, {bad} wrong")
    return 1 if bad else 0


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    if sys.argv[1] == "--selftest":
        return selftest()
    root = Path(sys.argv[1]).resolve()
    return 1 if scan(root) else 0


def scan(root, quiet=False):
    root = Path(root).resolve()
    if not (root / "CMakeLists.txt").is_file():
        print(f"FAIL {root}: no CMakeLists.txt")
        return 1
    todo, seen = [], set()

    def walk(d):
        if is_build_tree(d):
            return
        for p in sorted(d.iterdir()):
            if p.is_dir() and not p.is_symlink():
                walk(p)
            elif p.is_file() and (p.name == "CMakeLists.txt" or p.suffix == ".cmake"):
                todo.append(p)
    walk(root)
    bad, nfiles = 0, 0
    while todo:
        f = todo.pop(0)
        if f in seen or not f.is_file():
            continue
        seen.add(f)
        nfiles += 1
        for name, args, line in commands(f.read_text(errors="replace")):
            low = name.lower()
            if low == "include" and args:  # the included file, with the directory variables a file can name
                inc = args[0].replace("${CMAKE_CURRENT_SOURCE_DIR}", str(f.parent)).replace(
                    "${CMAKE_CURRENT_LIST_DIR}", str(f.parent)).replace("${CMAKE_SOURCE_DIR}", str(root))
                if "${" not in inc:
                    p = Path(inc) if Path(inc).is_absolute() else f.parent / inc
                    todo.append(p.resolve())
            if low in READ_ONLY:
                continue
            for i, a in enumerate(args):
                if low == "foreach" and i > 0:
                    continue
                if (FLAGS_VAR.match(a) or ENV_VAR.match(a)
                        or ("${" in a and ((COMPUTED.search(a) and "CMAKE_" in a) or a.startswith("ENV{")))):
                    if not quiet:
                        print(f"FAIL {f.relative_to(root) if f.is_relative_to(root) else f}:{line}: {name}(...) writes {a}")
                    bad += 1
    if not quiet:
        print(f"{nfiles} CMake files scanned, {bad} writes of a flag variable")
    return bad


if __name__ == "__main__":
    sys.exit(main())
