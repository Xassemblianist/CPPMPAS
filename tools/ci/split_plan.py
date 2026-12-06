#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Split a CPU suite selection whose plan has more test jobs than one GitHub matrix holds (256) into parts, each a
--cases regular expression of its own run (tools/ci/ci_submit.sh).

usage: split_plan.py <tests.json> <short|long|all> <cases regex or ""> <source tree of the commit> [--max-jobs N]

The parts go by the case of a test: the first '_'-separated word of its name that starts with a capital letter
(dycore_RGCP_steps, fp32_dycore_run_RGCP, gpu_fp32_dycore_RGCP_vs_cpu: RGCP; unit_dycore: none). A model run and its
comparisons name the same case, so a case's fixture groups stay in one part (ci/plan.py pulls a fixture setup into
any part that needs it, so a group split over two parts would still be complete, only run twice). Part i < n selects
the tests whose case is one of its cases; the last part every other test of the selection (its cases and the tests
without a case), so the parts are disjoint and together are the selection, by construction; this is checked on every
selected name. The cases are spread over the parts by their share of the full plan's jobs (largest first, onto the
part with the fewest), and every part is planned with the commit's own ci/plan.py (the plan the workflow makes):
when a part still has more than --max-jobs jobs, one part more. Prints one regular expression per line (each wraps
the given cases regex in a lookahead, so a part selects only what the selection selects).
"""
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

LEAD = r"(?:[^A-Z_][^_]*_)*"  # the words before the case: none starts with a capital letter
CASE_RE = re.compile(LEAD + r"([A-Z][^_]*)(?:_|$)")


def case_of(name):
    m = CASE_RE.match(name)
    return m.group(1) if m else ""


def labels_of(t):
    return next((p["value"] for p in t.get("properties", []) if p["name"] == "LABELS"), [])


def regex(cases_rx, keys, last_others=None):
    pre = "^" + (f"(?=.*?(?:{cases_rx}))" if cases_rx else "")
    if last_others is None:
        return pre + LEAD + "(?:" + "|".join(re.escape(k) for k in sorted(keys)) + ")(?:_|$)"
    if not last_others:
        return pre
    return pre + "(?!" + LEAD + "(?:" + "|".join(re.escape(k) for k in sorted(last_others)) + ")(?:_|$))"


def plan(src, tests_json, labels, rx, out):
    r = subprocess.run([sys.executable, str(src / "ci" / "plan.py"), str(tests_json), labels, str(out),
                        "--src-root", str(src)] + (["--cases", rx] if rx else []), capture_output=True, text=True)
    if r.returncode != 0:
        return None, (r.stdout + r.stderr).strip().splitlines()[-1:]
    return json.loads((out / "matrix.json").read_text())["include"], []


def main():
    args = sys.argv[1:]
    max_jobs = 256
    if "--max-jobs" in args:
        i = args.index("--max-jobs")
        max_jobs = int(args[i + 1])
        del args[i:i + 2]
    if len(args) != 4:
        sys.exit(__doc__)
    tests_json, labels, cases_rx, src = Path(args[0]), args[1], args[2], Path(args[3])
    tests = json.loads(tests_json.read_text())["tests"]
    sel = [t["name"] for t in tests
           if (labels == "all" or (labels == "long") == ("long" in labels_of(t))) and re.search(cases_rx, t["name"])]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        full, err = plan(src, tests_json, labels, cases_rx, tmp / "full")
        if full is None:
            sys.exit(f"split_plan.py: ci/plan.py failed on the whole selection: {err}")
        # each case's share of the jobs: a job counts for its cases in proportion to their tests in it
        weight = {}
        for job in full:
            names = (tmp / "full" / job["tests"]).read_text().split()
            for n in names:
                weight[case_of(n)] = weight.get(case_of(n), 0.0) + 1.0 / len(names)
        for n in sel:
            weight.setdefault(case_of(n), 0.0)
        keyed = sorted((k for k in weight if k), key=lambda k: (-weight[k], k))
        nparts = max(2, math.ceil(len(full) / max_jobs))
        while nparts <= max(2, len(keyed)):
            load = [0.0] * nparts
            load[-1] = weight.get("", 0.0)  # the tests without a case are in the last part
            parts = [[] for _ in range(nparts)]
            for k in keyed:
                i = min(range(nparts), key=lambda j: (load[j], j))
                parts[i].append(k)
                load[i] += weight[k]
            if any(not p for p in parts[:-1]):
                break
            others = [k for p in parts[:-1] for k in p]
            rxs = [regex(cases_rx, p) for p in parts[:-1]] + [regex(cases_rx, None, others)]
            # disjoint and complete on the selection, and nothing outside it
            for t in tests:
                hits = sum(1 for r in rxs if re.search(r, t["name"]))
                want = 1 if t["name"] in sel else 0
                if hits != want:
                    sys.exit(f"split_plan.py: {t['name']} is selected by {hits} parts (want {want})")
            sizes, ok = [], True
            for i, r in enumerate(rxs):
                m, err = plan(src, tests_json, labels, r, tmp / f"p{i}")
                if m is None or len(m) > max_jobs:
                    ok = False
                    break
                sizes.append(len(m))
            if ok:
                print(f"split_plan.py: {len(full)} jobs -> {nparts} parts of {', '.join(map(str, sizes))} jobs",
                      file=sys.stderr)
                print("\n".join(rxs))
                return 0
            nparts += 1
    sys.exit(f"split_plan.py: no split into parts of at most {max_jobs} jobs")


if __name__ == "__main__":
    sys.exit(main())
