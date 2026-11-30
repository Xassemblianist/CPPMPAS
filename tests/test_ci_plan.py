#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""ci/plan.py --cases: every top-level alternative must select a test that checks something (a misspelt alternative
or one that selects only a fixture setup stops the plan instead of silently running fewer tests)"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

PLAN = Path(__file__).resolve().parents[1] / "ci" / "plan.py"


def test(name, **props):
    return {"name": name, "command": ["true"], "properties": [{"name": k, "value": v} for k, v in props.items()]}


TESTS = [test("unit_a", LABELS=[]), test("dycore_run_X", FIXTURES_SETUP=["fx"]),
         test("dycore_X_steps", FIXTURES_REQUIRED=["fx"]), test("dycore_Y_streams", LABELS=["long"])]
CASES = [("^unit_", 0), ("^unit_|dycore_X", 0), ("^(unit_a|dycore_X_steps)$", 0), ("unit_[ab|c]", 0),
         ("^unit_|dycore_Z", 1), ("^unit_|dycore_run_X", 1), ("^unit_|dycore_Y", 1)]


def main():
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        tj = Path(d) / "tests.json"
        tj.write_text(json.dumps({"tests": TESTS}))
        for cases, want in CASES:
            r = subprocess.run([sys.executable, "-I", str(PLAN), str(tj), "short", str(Path(d) / "plan"),
                                "--src-root", str(PLAN.parents[1]), "--cases", cases], capture_output=True, text=True)
            got = 0 if r.returncode == 0 else 1
            refused = "selects no test beyond fixture setups" in r.stderr
            ok = got == want and (want == 0 or refused)
            print(f"{'ok  ' if ok else 'FAIL'} --cases {cases!r}: exit {r.returncode} {r.stderr.strip()[-120:]}")
            bad += not ok
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
