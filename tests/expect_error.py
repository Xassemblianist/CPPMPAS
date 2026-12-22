#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a command that must fail with exit status 1 and an 'ERROR:' line containing the given text after its 'ERROR:'
(tools/cppmpas.cpp prints the error as one line that starts with 'ERROR: '), or (--warning) succeed with exit status 0
and an 'MPAS warning:' line containing it. The text elsewhere in stderr (a log line, a note, a warning) next to an
unrelated error does not count.

usage: expect_error.py [--warning] "<expected text>" <command> [args...]
"""
import subprocess
import sys


def main():
    warning = len(sys.argv) > 1 and sys.argv[1] == "--warning"
    args = sys.argv[2:] if warning else sys.argv[1:]
    expected, cmd = args[0], args[1:]
    if not expected.strip():
        print("expect_error.py: the expected text is empty")
        return 2
    r = subprocess.run(cmd, capture_output=True, text=True)
    # Open MPI's abort message can end with a NUL right before the other rank's 'ERROR:': a NUL ends a line here
    msg = r.stderr.replace("\0", "\n").strip()
    print(msg)
    if warning:
        if r.returncode != 0 or not any(l.startswith("MPAS warning:") and expected in l for l in msg.splitlines()):
            print(f"FAIL: exit {r.returncode}, expected success with an MPAS warning containing {expected!r}")
            return 1
        return 0
    if r.returncode != 1 or not any(l.startswith("ERROR:") and expected in l[len("ERROR:"):] for l in msg.splitlines()):
        print(f"FAIL: exit {r.returncode}, expected an 'ERROR:' line containing {expected!r}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
