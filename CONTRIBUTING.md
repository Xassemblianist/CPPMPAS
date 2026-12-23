# Contributing to CPPMPAS

Open a pull request on GitHub. Describe the change and list the cases and checks you ran. For a build failure or
an output difference, include the backend, a small reproducing case and the first difference you found.
[GitHub Issues](https://github.com/Xassemblianist/CPPMPAS/issues) · [Security reporting](SECURITY.md)

## Porting rules

1. Preserve bit identity with the pinned MPAS-Atmosphere v8.4.2 reference on CPU and CUDA. A one-bit difference in any compared field or time is a bug.
2. Verify each capability against the reference at tolerance 0. Bisect differences by step and field, then compare internal array dumps.
3. Port the Fortran statement by statement, name the routine, and preserve operation order, parentheses, branches and loop order.

See [CONSTITUTION.md](CONSTITUTION.md).

## Building and testing

From the repository root, build and run these checks without downloading reference data. The comparison checks
need Python 3 with `netCDF4` and `numpy`. The libm test uses the glibc 2.41 reference environment on an x86-64 CPU
with AVX2 and FMA. `unit_gpu_probe` tests device-probe logic and runs in a CPU build.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
local_tests='unit_decomp|unit_backend|unit_gpu_probe|compare_unit|compare_mutants|compare_arrays_unit'
local_tests+='|cmake_fp_flags|cmake_rejects_Ofast|cmake_rejects_ffast-math|mutation_check_unit|ci_plan_cases|namelist_free'
local_tests+='|hardening_(views|sfclayrev|ntclamp|raw|thin|seaice|capacity|radius|prep|wsm6_1km)'
ctest --test-dir build --output-on-failure -R "^($local_tests)$"
ctest --test-dir build --output-on-failure -R '^unit_libm$'
ctest --test-dir build --output-on-failure -R '^unit_fp32_(host_libm|double_rounding)$'   # the FP32 build (default ON)
```

CTest adds the `make_work_dir` fixture where needed. For model changes, run the affected reference checks on each
backend and report the case names and results. A CUDA build can also run these checks without reference data.
[Test definitions](tests/CMakeLists.txt)

```bash
ctest --test-dir build-cuda --output-on-failure \
  -R '^(gpu_device|gpu_skip_without_device|gpu_backend|gpu_libm|gpu_mvec_log|gpu_minmax|gpu_no_fp_minmax)$'
ctest --test-dir build-cuda --output-on-failure \
  -R '^(gpu_device_fp32|gpu_libm_fp32|gpu_no_fp_minmax_fp32|gpu_no_approx_fp32|gpu_cmp32_fp32)$'
```

### Reference suites

The full CPU suite uses Debian 13 (glibc 2.41, g++ and gfortran 14.2), Python 3 with `netCDF4` and `numpy`,
and an x86-64 CPU with AVX2 and FMA. Install a comma-decimal locale such as `de_DE.UTF-8` for
`unit_namelist_locale`. See [ci/Dockerfile](ci/Dockerfile) and [ci/debian-packages.txt](ci/debian-packages.txt).

[ci/data.sh](ci/data.sh) fetches and verifies data from [ci/data.tsv](ci/data.tsv). Use GitHub CLI and zstd.
From the repository root, fetch the common inputs and the tags for the tests you select. This example fetches RG24.

```bash
data="$PWD/../cppmpas-test-data"
ci/data.sh fetch common "$data/download-common"
ci/data.sh extract common "$data/download-common" "$data"
tag=mpas842-dbl-rg24-001
ci/data.sh fetch "$tag" "$data/download-$tag"
ci/data.sh extract "$tag" "$data/download-$tag" "$data"
```

Set the CMake cache paths for the extracted data. [Reference build script](ci/build.sh)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCPPMPAS_CASES_DIR="$data/cases" \
  -DCPPMPAS_REFS_DIR="$data/refs" \
  -DCPPMPAS_MPAS_REGISTRY="$data/mpas_src/src/core_atmosphere/Registry.xml" \
  -DCPPMPAS_MPAS_SRC="$data/mpas_src" \
  -DCPPMPAS_MMM_PHYSICS="$data/mmm" \
  -DCPPMPAS_MPAS_TABLES="$data/mpasbuild/tables" \
  -DCPPMPAS_NOAH_TABLES="$data/mpasbuild/tables" \
  -DCPPMPAS_CPPWRF_RRTMG="$data/rrtmg"
cmake --build build --parallel
```

Use `ci/mvec_intel` from the [pinned cppmpas-data checkout](https://github.com/Xassemblianist/cppmpas-data/tree/6065fe34c6cc846f2153a314dc28ffcb425192d8/ci/mvec_intel).
Set `mvec` to the absolute path to that directory. Build and load the preload. [Build script](ci/build.sh) · [Test runner](ci/run_tests.sh)

```bash
(cd "$mvec" && sha256sum -c SHA256SUMS)
g++ -std=c++20 -O2 -ffp-contract=off -fPIC -shared -I "$mvec" \
  "$mvec/tests/phys/libmvec_intel.cpp" -o "$PWD/build/libmvec_intel.so"
LD_PRELOAD="$PWD/build/libmvec_intel.so" ctest --test-dir build --output-on-failure -LE 'long|gpu'
LD_PRELOAD="$PWD/build/libmvec_intel.so" ctest --test-dir build --output-on-failure -L long -LE gpu
```

A full suite run needs every reference listed in `ci/data.tsv`.
For a CUDA suite build, use `-DCPPMPAS_ENABLE_CUDA=ON`. Add `-DCPPMPAS_GPU_REQUIRED=ON` to make a missing
CUDA device a test failure. [Test definitions](tests/CMakeLists.txt)

## GPU code and provenance

- Keep the strict floating-point settings in [CMakeLists.txt](CMakeLists.txt). Use `sel_lt`, `sel_gt`, `sel_min`
  and `sel_max` from [src/core/minmax.hpp](src/core/minmax.hpp) for device floating-point selections. The
  `gpu_no_fp_minmax` test checks for floating-point min/max instructions in SASS and in PTX when available.
- Inside an `AsyncRegion`, call `gpu::synchronize` before the host reads memory written by a queued kernel.
  [Backend contract](src/core/backend.hpp)
- Follow the surrounding code style. Put an `SPDX-License-Identifier` header on new source files and record
  third-party origins and terms in [THIRD_PARTY.md](THIRD_PARTY.md).
- Record changes to shared code in [SHARED_WITH_CPPWRF.md](SHARED_WITH_CPPWRF.md).

## Maintainer CI

The workflow [`cpu_suite`](.github/workflows/cpu_suite.yml) runs the CPU suite in the Debian 13 image of the
references (glibc 2.41, gcc and gfortran 14.2). It builds the Release CPU build and the Intel `libmvec` preload, and
fetches every input from cppmpas-data. Each input is checked against its SHA-256 in [ci/data.tsv](ci/data.tsv).
The Actions cache keeps small, frequently used inputs. Test jobs download missing inputs from their releases.
The planner splits the tests into parallel jobs, and CTest runs under the preload. [CI planner](ci/plan.py)

```bash
gh workflow run cpu_suite.yml -f ref=main -f labels=short   # or labels=long
gh run list --workflow cpu_suite.yml -L 1
```

The run fails if any test fails or does not run. The `summary` artifact lists the counts per label and every
failing test. GPU tests exit 77 and count as skipped on the CPU build. One workflow run takes at most
256 test jobs (GitHub's matrix limit). With the FP32 tests the `all` plan is larger (315 jobs at `058745a`), so a
dispatch with all tests fails without running them. A push to `main` therefore starts only the *main check*: the build and
the unit, namelist and refusal tests (`^unit_|^namelist_|^err_`). Its run is named so, and it does not stand for the full
suite. Run the full suite through
`tools/ci/ci_submit.sh`, which splits the plan into runs of at most 256 jobs (`tools/ci/split_plan.py`) and merges
their summaries.

Maintainers with workflow dispatch access to CPPMPAS and release-upload access to `Xassemblianist/cppmpas-data`
can test an unpushed commit with
[tools/ci/ci_submit.sh](tools/ci/ci_submit.sh).

```bash
tools/ci/ci_submit.sh [COMMIT] [--labels short|long|all] [--no-wait]
```

It uploads a git bundle of the commits `origin/main` lacks to the `jobs` release of cppmpas-data under a unique
name, starts `cpu_suite` with it (the build job checks its SHA-256 and checks the commit out,
[ci/fetch_bundle.sh](ci/fetch_bundle.sh)), waits, prints the summary and deletes the bundle whatever the outcome.

Only the workflow file (and `ci/fetch_bundle.sh`) comes from the workflow's ref (`--workflow-ref`, default `main`).
The image, build, planner, input manifests, test runner and summary come from the commit under test. The workflow
checks the image SHA-256 and reads all JUnit results. It requires every job to succeed, at least one CPU test to
run, every selected CPU test to pass and GPU tests to skip.

## License for contributions

Contributions are licensed under GPL-3.0-or-later, CPPMPAS's licence, and every external contributor also accepts the
[Contributor License Agreement](#contributor-license-agreement) (CLA.md); a contribution stays available under the
GPL-3.0-or-later.

## Contributor License Agreement

Every external contributor must accept the [Contributor License Agreement](CLA.md) (version 1.0) before their contribution can be merged. You keep the copyright to your work; the CLA is a license grant, not a copyright assignment.

The CLA allows the project maintainer, Ömer Kaan Yılmaz, to use, modify, distribute and sublicense your contribution under any terms, including commercial or proprietary licenses, in CPPMPAS and other products. Contributions included in CPPMPAS remain publicly available under GPL-3.0-or-later.

If your employer has rights to your work, make sure you meet the requirements in Section 3(c) of the CLA. Submit third-party material separately and identify its source, license and restrictions as described in Section 3(d).

To sign, post a separate comment on the pull request, from your own GitHub account, containing only the following text:

```text
I have read the CLA Document version 1.0 and I hereby sign the CLA
```

The CLA check records your signature (your GitHub username and numeric user ID, the CLA version and the SHA-256 checksum of its text, the pull request, the comment and its timestamps) in `signatures/cla-1.0.json` on the repository's public `cla-signatures` branch, and updates the pull request's `CLA` status. Every author of the pull request's commits needs a GitHub account linked to the commit e-mail address, including co-authors named in `Co-authored-by:` trailers, and each of them signs. You only need to sign once per repository for this version of the CLA. If you have already signed and another pull request still shows a failing CLA check, comment `/cla recheck` on that pull request. If you are contributing on behalf of an employer or organization, email [omer@cppwrf.org](mailto:omer@cppwrf.org) before submitting.
