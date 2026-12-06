#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The CPU suite (.github/workflows/cpu_suite.yml) of any local commit, without pushing it: a commit that is not on
# origin/main travels as a git bundle (only the objects origin/main lacks) uploaded under a unique name to the `jobs`
# release of Xassemblianist/cppmpas-data; the workflow's build job fetches it, checks its SHA-256 and checks the
# commit out (ci/fetch_bundle.sh). The asset is deleted again whatever the outcome (also on an error or Ctrl-C).
#
#   tools/ci/ci_submit.sh [COMMIT] [--labels short|long|all] [--no-wait] [--hours H] [--out DIR]
#       [--workflow-ref REF] [--max-parallel N] [--cache-salt S] [--cases REGEX]
#
# COMMIT: default HEAD. --labels: the tests to run (default all; short: without the label long). The script waits
# for the run (at most --hours, default 3), downloads its summary (the artifact "summary") to --out (default
# ${TMPDIR:-/tmp}/cppmpas-ci/<run id>) and prints it (per label: tests, passed, skipped, failed, not run). Exit 0
# only when the run succeeded and its summary says PASSED for this commit. A plan of more than 256 test jobs (GitHub's
# matrix limit) is split: the first run is cancelled after its build job has planned, and the selection runs as
# parts of at most 256 jobs, each a run with its own --cases (tools/ci/split_plan.py: by the tests' cases, disjoint,
# together the selection) and its share of --max-parallel; each part's summary goes to <out>/part<i>/summary and
# the merged one (summary.json: commit, passed over all parts, the parts, the summed counts) to <out>/summary. It
# polls GitHub every 5 minutes (the API limit is shared by every worker of both projects). --no-wait: wait only
# until the build job has fetched the bundle (then delete it), print the run's URL and exit (1 when the build job or
# its fetch of the bundle has already failed); it does not split. --workflow-ref: the branch whose cpu_suite.yml
# runs (default main). The commit under test brings everything else: its ci/ (the image, the build, the plan with
# ci/data.tsv and ci/costs.tsv, the data checks, the test runner, the summary), so a new reference release in
# ci/data.tsv or a planner change is tested without being on main. --max-parallel: test jobs at once (default 20, at
# most 20; fewer when other jobs of the project run: its share is about 20 runners; CPPWRF runs its full CIs
# elsewhere). --cache-salt: appended to every cache key of the run, so that nothing
# restores (a run that must not need the cache); afterwards delete the entries it saved: `gh cache delete <key>
# -R Xassemblianist/CPPMPAS` for every key of `gh cache list -R Xassemblianist/CPPMPAS --key cpu-suite-` with S in it.
# --cases: a Python regular expression; only the tests of --labels whose name it matches (re.search), with the
# fixture setups they need (a branch runs the cases it touches; the full suite runs on the merged main).
# Needs gh, logged in with the rights to start CPPMPAS's workflows and upload to cppmpas-data's releases.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
GH_REPO_SRC=${CPPMPAS_CI_REPO:-Xassemblianist/CPPMPAS}
DATA=Xassemblianist/cppmpas-data
CASES= COMMIT=HEAD LABELS=all WAIT=1 HOURS=3 OUT= WREF=main MAXP=20 SALT=
while [ $# -gt 0 ]; do
  case $1 in
    --labels) LABELS=$2; shift 2 ;; --no-wait) WAIT=0; shift ;; --hours) HOURS=$2; shift 2 ;;
    --out) OUT=$2; shift 2 ;; --workflow-ref) WREF=$2; shift 2 ;; --max-parallel) MAXP=$2; shift 2 ;;
    --cache-salt) SALT=$2; shift 2 ;; --cases) CASES=$2; shift 2 ;;
    -*) sed -n '3,31p' "$0"; exit 2 ;;
    *) COMMIT=$1; shift ;;
  esac
done
case $LABELS in all|short|long) ;; *) echo "[ci_submit] --labels: all, short or long"; exit 2 ;; esac
[[ $MAXP =~ ^[0-9]+$ ]] && [ "$MAXP" -ge 1 ] && [ "$MAXP" -le 20 ] || { echo "[ci_submit] --max-parallel: 1 to 20"; exit 2; }
[[ $SALT =~ ^[A-Za-z0-9._]*$ ]] || { echo "[ci_submit] --cache-salt: letters, digits, . and _"; exit 2; }
SHA=$(git -C "$REPO" rev-parse --verify "$COMMIT^{commit}")
git -C "$REPO" fetch -q origin main 2> /dev/null || echo "[ci_submit] note: git fetch origin failed; origin/main as known locally"
BASE=$(git -C "$REPO" rev-parse origin/main)
TAG="ci-$(date +%Y%m%d-%H%M%S)-${SHA:0:8}-$(od -An -N2 -tx1 /dev/urandom | tr -d ' \n')"
BUNDLE= BSHA= TMPD=
cleanup() {
  [ -z "$TMPD" ] || rm -rf "$TMPD"
  if [ -n "$BUNDLE" ]; then
    if gh release delete-asset jobs "$BUNDLE" -R "$DATA" -y > /dev/null 2>&1; then
      echo "[ci_submit] bundle $BUNDLE deleted"
    else
      echo "[ci_submit] WARNING: could not delete $BUNDLE: gh release delete-asset jobs $BUNDLE -R $DATA -y"
    fi
    BUNDLE=
  fi
}
trap cleanup EXIT
trap 'exit 130' INT TERM
if ! git -C "$REPO" merge-base --is-ancestor "$SHA" "$BASE"; then
  # git bundle's own format (v2), without touching any ref: the boundary commits (on origin/main) as prerequisites,
  # the commit as refs/heads/ci, then a thin pack of the objects origin/main lacks
  TMPD=$(mktemp -d)
  F=$TMPD/$TAG.bundle
  { echo "# v2 git bundle"
    git -C "$REPO" rev-list --boundary "$SHA" "^$BASE" | sed -n 's/^-\(.*\)/-\1/p'
    echo "$SHA refs/heads/ci"; echo
    printf '%s\n^%s\n' "$SHA" "$BASE" | git -C "$REPO" pack-objects --revs --thin --stdout --delta-base-offset -q
  } > "$F"
  git -C "$REPO" bundle verify -q "$F" > /dev/null 2>&1 || { echo "[ci_submit] the bundle does not verify"; exit 1; }
  BSHA=$(sha256sum "$F" | cut -d' ' -f1)
  gh release view jobs -R "$DATA" > /dev/null 2>&1 ||
    gh release create jobs -R "$DATA" --title jobs --latest=false --prerelease \
      --notes "git bundles of CPPMPAS commits under test (tools/ci/ci_submit.sh; deleted after each run)" > /dev/null
  BUNDLE=$TAG.bundle  # from here on the trap deletes it
  gh release upload jobs "$F" -R "$DATA" > /dev/null
  echo "[ci_submit] bundle $BUNDLE ($(stat -c %s "$F") bytes, sha256 ${BSHA:0:16}, $(git -C "$REPO" rev-list --count "$SHA" "^$BASE") commits on origin/main ${BASE:0:8})"
fi
MAXJOBS=256  # GitHub's limit of jobs in one matrix
dispatch() {  # dispatch <tag> <cases> <max parallel>: start a run of the workflow, print its id
  gh workflow run cpu_suite.yml -R "$GH_REPO_SRC" --ref "$WREF" -f ref="$SHA" -f labels="$LABELS" \
    -f bundle="${BUNDLE:-}" -f bundle_sha256="$BSHA" -f tag="$1" -f max_parallel="$3" \
    ${SALT:+-f cache_salt="$SALT"} ${2:+-f cases="$2"} > /dev/null
  local run= _
  for _ in $(seq 30); do  # the run of this dispatch, by its name
    sleep 5
    run=$(gh run list -R "$GH_REPO_SRC" --workflow cpu_suite.yml --limit 30 --json databaseId,displayTitle \
          --jq ".[] | select(.displayTitle == \"$1\") | .databaseId" | head -1)
    [ -n "$run" ] && break
  done
  [ -n "$run" ] || { echo "[ci_submit] the run $1 did not appear" >&2; return 1; }
  echo "$run"
}
RUN=$(dispatch "$TAG" "$CASES" "$MAXP") || exit 1
URL=https://github.com/$GH_REPO_SRC/actions/runs/$RUN
echo "[ci_submit] commit ${SHA:0:8} ($LABELS), run $RUN: $URL"
build_state() {  # the run's jobs (JSON) -> the build job's state: failed, done (succeeded), fetched (the source is
  # checked out) or waiting
  jq -r '[.jobs[] | select(.name == "build")][0] as $b | [$b.steps[]? | select(.name == "source from the bundle"
           and .status == "completed")][0] as $f
         | if $b == null then "waiting"
           elif ($b.status == "completed" and $b.conclusion != "success") or ($f != null and $f.conclusion != "success" and $f.conclusion != "skipped")
           then "failed"
           elif $b.status == "completed" then "done"
           elif $f != null then "fetched"
           else "waiting" end'
}
# A plan of more than 256 test jobs does not fit one run (GitHub's matrix limit: its test job never starts). When the
# first run's build job has made its plan (the artifact "plan") and it is larger, that run is cancelled and the
# selection is split into parts of at most 256 jobs by the cases of the tests (tools/ci/split_plan.py, with the
# commit's own ci/plan.py on that plan's test list), each part a run of its own with its --cases (the selection's
# cases in a lookahead) and its share of --max-parallel; their summaries are merged below. --no-wait does not split.
RUNS=("$RUN") PARTS=("$CASES") checked=0
split_runs() {
  local n rx i np
  [ -n "$TMPD" ] || TMPD=$(mktemp -d)
  mkdir -p "$TMPD/plan1" "$TMPD/src"
  gh run download "$RUN" -R "$GH_REPO_SRC" -n plan -D "$TMPD/plan1" > /dev/null 2>&1 ||
    { echo "[ci_submit] could not download the plan of run $RUN; not split"; return 0; }
  n=$(jq '.include | length' "$TMPD/plan1/matrix.json")
  [ "$n" -gt "$MAXJOBS" ] || return 0
  echo "[ci_submit] the plan has $n test jobs (GitHub runs at most $MAXJOBS in one matrix): run $RUN cancelled, split"
  gh run cancel "$RUN" -R "$GH_REPO_SRC" > /dev/null 2>&1 || true
  git -C "$REPO" archive "$SHA" | tar -x -C "$TMPD/src"
  mapfile -t PARTS < <(python3 "$REPO/tools/ci/split_plan.py" "$TMPD/plan1/tests.json" "$LABELS" "$CASES" "$TMPD/src" \
                       --max-jobs "$MAXJOBS") && [ "${#PARTS[@]}" -ge 2 ] ||
    { echo "[ci_submit] tools/ci/split_plan.py found no split"; exit 1; }
  np=$(( MAXP / ${#PARTS[@]} )); [ "$np" -ge 1 ] || np=1
  RUNS=()
  for i in "${!PARTS[@]}"; do
    rx=$(dispatch "$TAG-p$((i + 1))of${#PARTS[@]}" "${PARTS[$i]}" "$np") || exit 1
    RUNS+=("$rx")
    echo "[ci_submit] part $((i + 1))/${#PARTS[@]}: run $rx (max parallel $np): https://github.com/$GH_REPO_SRC/actions/runs/$rx"
  done
}
t0=$SECONDS last=
while :; do  # every 5 minutes (the GitHub API limit, 5000 requests an hour, is shared by every worker of both
  # projects): one list of the runs' states, and the first run's jobs until its plan is checked (or the bundle is
  # still needed for --no-wait)
  sleep 300 & wait $!  # (a signal interrupts the wait at once, so the trap deletes the bundle at once)
  states=$(gh run list -R "$GH_REPO_SRC" --workflow cpu_suite.yml --limit 100 --json databaseId,status,conclusion \
           2> /dev/null || echo '[]')
  open=0 line=
  for r in "${RUNS[@]}"; do
    st=$(jq -r --argjson r "$r" '.[] | select(.databaseId == $r) | .status + " " + .conclusion' <<< "$states")
    [ -n "$st" ] || st=$(gh run view "$r" -R "$GH_REPO_SRC" --json status,conclusion --jq '.status + " " + .conclusion' \
                         2> /dev/null || echo "unknown ")  # not among the newest 100 runs
    [[ $st == completed* ]] || open=$((open + 1))
    line="$line run $r: ${st:-unknown};"
  done
  [ "$line" = "$last" ] || { echo "[ci_submit] $(date +%H:%M)$line"; last=$line; }
  if [ "$checked" = 0 ] || [ "$WAIT" = 0 ]; then
    jobs=$(gh run view "$RUN" -R "$GH_REPO_SRC" --json jobs 2> /dev/null || echo '{"jobs":[]}')
    build=$(build_state <<< "$jobs")
    if [ "$WAIT" = 0 ]; then  # the bundle is needed until the build job has checked the commit out
      if [ "$build" = failed ]; then
        cleanup; echo "[ci_submit] the build job failed (or its fetch of the bundle did): $URL"; exit 1
      fi
      [ -n "$BUNDLE" ] && [ "$build" = waiting ] || { cleanup; echo "[ci_submit] not waiting for the suite: $URL"; exit 0; }
    elif [ "$build" = done ]; then
      checked=1
      split_runs
      [ "${#RUNS[@]}" -gt 1 ] && open=${#RUNS[@]}
    elif [ "$build" = failed ]; then
      checked=1
    fi
  fi
  [ "$open" -gt 0 ] || break
  [ $((SECONDS - t0)) -lt $((HOURS * 3600)) ] || { echo "[ci_submit] still running after $HOURS h: ${RUNS[*]}"; exit 1; }
done
cleanup
OUT=${OUT:-${TMPDIR:-/tmp}/cppmpas-ci/${RUNS[0]}}
mkdir -p "$OUT"
fail=0
for i in "${!RUNS[@]}"; do  # each run's summary (and its own checks)
  r=${RUNS[$i]} rx=${PARTS[$i]}
  u=https://github.com/$GH_REPO_SRC/actions/runs/$r
  d=$OUT/summary; [ "${#RUNS[@]}" -gt 1 ] && d=$OUT/part$((i + 1))/summary
  mkdir -p "$(dirname "$d")"; echo "$u" > "$(dirname "$d")/run.txt"
  st=$(gh run view "$r" -R "$GH_REPO_SRC" --json conclusion --jq .conclusion 2> /dev/null || echo unknown)
  ok=0
  for _ in 1 2 3 4 5; do  # the artifact can take a moment to be listed after the run ends
    rm -rf "$d"
    gh run download "$r" -R "$GH_REPO_SRC" -n summary -D "$d" > /dev/null 2>&1 && ok=1 && break
    sleep 20
  done
  [ $ok = 1 ] || { echo "[ci_submit] no summary artifact (run $st): $u"; fail=1; continue; }
  cat "$d/summary.md"
  echo "[ci_submit] summary in $d; run conclusion: $st; $u"
  tested=$(jq -r '.commit // ""' "$d/summary.json")
  [ "$tested" = "$SHA" ] || { echo "[ci_submit] the run tested ${tested:-an unknown commit}, not $SHA"; fail=1; }
  # a run of a workflow that records its selection: it must be the one asked for (a filtered run is not the full suite)
  if jq -e 'has("cases")' "$d/summary.json" > /dev/null; then
    [ "$(jq -r .cases "$d/summary.json")" = "$rx" ] && [ "$(jq -r .labels "$d/summary.json")" = "$LABELS" ] ||
      { echo "[ci_submit] the run's labels/cases are not the ones asked for"; fail=1; }
  fi
  [ "$st" = success ] && [ "$(jq -r .passed "$d/summary.json")" = true ] || fail=1
done
if [ "${#RUNS[@]}" -gt 1 ]; then
  # the merged summary: the parts are disjoint and together the selection (split_plan.py checks it), so the commit
  # passed when every part ran it and passed
  parts=$(for i in "${!RUNS[@]}"; do
            f=$OUT/part$((i + 1))/summary/summary.json; [ -s "$f" ] || f=/dev/null
            jq -n --argjson r "${RUNS[$i]}" --arg x "${PARTS[$i]}" --slurpfile s "$f" \
              '{run: $r, cases: $x, commit: ($s[0].commit // ""), passed: ($s[0].passed // false),
                counts: ($s[0].counts // {}), problems: ($s[0].problems // ["no summary"])}'
          done | jq -s .)
  mkdir -p "$OUT/summary"
  jq -n --arg c "$SHA" --arg l "$LABELS" --arg x "$CASES" --argjson p "$parts" --argjson f "$fail" '
    {commit: $c, labels: $l, cases: $x, parts: $p,
     passed: ($f == 0 and ($p | all(.passed and .commit == $c))),
     counts: (reduce ($p[].counts | to_entries[]) as $e ({}; .[$e.key] = ((.[$e.key] // {}) as $o
              | reduce ($e.value | to_entries[]) as $v ($o; .[$v.key] = ((.[$v.key] // 0) + $v.value))))),
     problems: [$p[].problems[]]}' > "$OUT/summary/summary.json"
  {
    echo "# CPPMPAS CPU suite, ${#RUNS[@]} runs"; echo
    echo "**$(jq -r 'if .passed then "PASSED" else "FAILED" end' "$OUT/summary/summary.json")**"; echo
    echo "Commit: \`$SHA\` ($LABELS${CASES:+, cases $CASES}); runs: ${RUNS[*]}"; echo
    echo "| label | tests | passed | skipped | failed | not run | missing | error |"
    echo "|---|---:|---:|---:|---:|---:|---:|---:|"
    jq -r '.counts | to_entries | sort_by(.key)[] | "| \(.key) | \(.value.tests) | \(.value.passed) | \(.value.skipped) | \(.value.failed) | \(.value["not run"]) | \(.value.missing) | \(.value.error) |"' "$OUT/summary/summary.json"
  } > "$OUT/summary/summary.md"
  echo; cat "$OUT/summary/summary.md"
  echo "[ci_submit] merged summary in $OUT/summary"
  [ "$(jq -r .passed "$OUT/summary/summary.json")" = true ] || fail=1
fi
[ -z "${CASES:-}" ] || echo "[ci_submit] cases $CASES: a filtered run, not the full suite"
[ "$fail" = 0 ]
