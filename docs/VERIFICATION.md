# Verification at `01e9511`

`01e9511` is the verified code of the FP64 1.0.0 release (the tag adds only the documents and the version number). The CPU and GPU results below
are final for this sha. Earlier complete GPU runs are listed under [Earlier GPU runs](#earlier-gpu-runs).

## The claim

The claim is a verification method: for every verified configuration, the output has **no unexplained bit of
difference from a pinned MPAS executable**. Comparisons use tolerance 0, and `-0.0` differs from `+0.0`.

| Part of the reference | Value |
| --- | --- |
| Source | MPAS-Atmosphere v8.4.2 |
| Build | MPAS's own `gfortran` Makefile target with `PRECISION=double` (`-O3 -fdefault-real-8 -fdefault-double-8`) |
| Compiler and system | gfortran 14.2, Debian 13, glibc 2.41 |
| Ranks | One, except the `*p2` / `*p4` references, which are MPAS's own runs on 2 or 4 ranks |
| Preload | Intel `libmvec` for vector `log` and `log10` in the real-data references |
| Record | Each archive's `provenance.json`; checksums in the [reference index](REFERENCES.md) |

The claim covers this executable, not every build of the source. Another compiler, other flags or MPAS's default
single-precision build change MPAS's own bits. The FP32 build against MPAS's `PRECISION=single` executable is on the
1.1.0 candidate, not on `01e9511`: see [FP32 (1.1.0 candidate)](#fp32-110-candidate).

## CPU

Run [47456695388](https://github.com/Xassemblianist/CPPMPAS/actions/runs/47456695388) is the full CPU workflow on
`01e9511`. It passed. No CPU test failed, was skipped, or did not run.

| CTest label | CPU tests passed | GPU tests skipped (CPU build) |
| --- | ---: | ---: |
| Short suite | 2,860 / 2,860 | 1,994 |
| Long suite | 2,086 / 2,086 | 553 |
| **Total** | **4,946 / 4,946** | **2,547** |

The workflow ran 203 test jobs. It builds `cppmpas` and `cppmpas_mpi`, so the counts include the several-rank MPI
tests. A GPU test exits with the skip code in a CPU build and is counted as skipped, never as passed.
[CPU workflow](../.github/workflows/cpu_suite.yml) · [Maintainer CI](../CONTRIBUTING.md#maintainer-ci)

The suite reads 119 reference archives, each checked against its SHA-256 before use.
[Data manifest](../ci/data.tsv)

## CUDA

The FP64 CUDA build at `01e9511` passed every GPU test, with reference comparisons at tolerance 0. No bit
differed. The runs used one NVIDIA A100-SXM4-40GB (`sm_80`) on a GCP VM, driver 590.48.01. The Release build used
nvcc 13.0.48, g++ 14 and Open MPI, with `-DCPPMPAS_GPU_REQUIRED=ON -DCPPMPAS_MPI=ON`, built fresh on each VM.

| CTest group | GPU tests passed | CPU fixtures passed |
| --- | ---: | ---: |
| Device and backend checks | 6 / 6 | 0 / 0 |
| Small-mesh short suite | 1,943 / 1,943 | 73 / 73 |
| Small-mesh long suite | 452 / 452 | 37 / 37 |
| Large-mesh forecasts | 10 / 10 | 0 / 0 |
| Large-mesh comparisons | 89 / 89 | 4 / 4 |
| **One-rank total** | **2,500 / 2,500** | **114 / 114** |
| Delayed-launch sweep (`CPPMPAS_ASYNC_DELAY=20000`) | 1,867 / 1,867 | 2 / 2 |
| One-rank runs under `CPPMPAS_COLUMN_BUDGET_MIB=4` (RGCP, RGRE, RGL) | 604 / 604 | 3 / 3 |
| MPI with CUDA, 2 and 4 ranks on the one GPU | 70 / 70 | 9 / 9 |
| MPI with CUDA, delayed launches | 42 / 42 | 0 / 0 |
| GPU mutants killed (live mutants) | 82 / 83 | |

The GPU mutants are 0-97: 83 live, 15 stale. Mutant 35 skips the Noah land-surface kernel on the device. Its
fixture, `gpu_dycore_run_RG`, failed under it ("z/L outside the psim / psih lookup"), so its target tests did not
run. The bug is caught, but by the fixture, so it is not counted as killed. Its target list should name the fixture.
Under every budget run, every column call ran in chunks.

The device checks include `gpu_no_fp_minmax`: the device code holds no FP64 `min` / `max` instruction.
RGXT, RGCPTHAG and RGTHAGP4 have no GPU test at `01e9511`.

## MPI with CUDA

`cppmpas_mpi_gpu` runs each rank's kernels on a GPU of its node. Every verified run had all ranks on one GPU.

- **Result at `01e9511`.** All 70 MPI with CUDA tests passed on one A100-SXM4-40GB, the 4-rank RG runs included
  (42 short, 28 long), and 42 of 42 short tests with delayed launches. No bit differed.
- **Result at `72b3a1f`** (the per-rank device shares, merged into `01e9511`). All 68 MPI with CUDA tests
  passed on one A100-SXM4-40GB: MW, JW, SC and RG on 2 and 4 ranks, RG24 and RGR24 on 2 and 4 ranks, and RGCP on
  4 ranks. No bit differed.
- **Memory.** Before `72b3a1f`, the 4-rank RG runs ran out of device memory on the 40 GB A100. Each rank's context
  reserved 10,382 MiB of stack for the WSM6 kernel. No bit differed in the runs that fit. At `72b3a1f` the 4-rank
  RG24 run peaked at 2,626 MiB per rank, sampled once a second.

## Earlier GPU runs

Each row is a complete run of the named set on one NVIDIA A100-SXM4-40GB (`sm_80`). Comparisons used tolerance 0.
All four commits are ancestors of `01e9511`.

| Commit | One-rank GPU tests | Delayed-launch sweep | MPI with CUDA | GPU mutants killed |
| --- | ---: | ---: | --- | --- |
| `b4a43b8` | 2,309 / 2,309 | 1,813 / 1,813 | not built | 21 / 21 (64-69, 71-85) |
| `7cd9176` | 2,427 / 2,427 | 1,845 / 1,845 | 32 / 38 short, 21 / 28 long: the 4-rank RG runs ran out of memory; 3 SC long tests on 4 ranks left out | 23 / 23 (64-69, 71-87) |
| `1d7b5d7` | 2,435 / 2,435 | 1,845 / 1,845 | 2 ranks: 19 / 19 short, 19 / 19 delayed, 14 / 14 long; 4 ranks left out | 23 / 23 (64-69, 71-87) |
| `72b3a1f` | 1,619 / 1,619 (a selection) | not run | 68 / 68 | 10 / 10 (88-97) |

At `72b3a1f`, the one-rank runs of RGCP, RGRE and RGL under a 4 MiB column budget also passed 604 of 604
comparisons against the normal references. Every column call ran in chunks.

## Mutation tests

A test counts only if a deliberate one-line bug makes it fail. A mutant is such a bug.
[CPU mutants](../tests/mutation_check.py) · [GPU mutants](../tests/gpu_mutation_check.py)

| Set | Mutants | Killed | Survive | Retired | State |
| --- | ---: | ---: | ---: | ---: | --- |
| CPU 0-1183, full sweep at `1d7b5d7` | 1,184 | 1,149 | 2 | 33 | Complete |
| CPU 1184-1243, added after the sweep | 60 | 60 | 0 | 0 | Each run once, on the branch that added it |
| GPU 0-97 at `01e9511` | 98 | 82 | 1 (35, caught by its fixture) | | Complete: 83 live, 15 stale |

- **Survivors.** Mutant 601 turns off the writer's branch for the pool fields' input attributes. The fallback writes
  the same values unless an input file's attributes are not the Registry's keys in order. Mutant 751 lowers MYNN's
  unstable `psih` cap from 0.9 to 0.8. No tested column reaches the cap. Neither is proven equivalent.
- **Retired.** 28 mutants had no fragment left in the source. 5 were proven equivalent (67, 249, 250, 389, 559).
  The indices are kept.
- **Tests strengthened by the sweep.** `unit_io_core`, `unit_dycore`, and new `gf_column` and `sfmynn_column`
  cases now kill mutants 374, 406, 450, 451, 701 and 750, which survived at first.

## Speed

These are whole-run wall times, including initialization and output. Each table compares runs on one machine only.
Every timed CPPMPAS run's output matched its reference at tolerance 0.

**MPAS and CPPMPAS on the same machine.** One VM with an AMD EPYC 9B45 (24 cores, 48 threads) and one NVIDIA RTX
PRO 6000 Blackwell. RG24 (24 h, 10,242 cells), CPPMPAS at `3ca63da`, median of three runs.
[Source: timing report](../tools/timing/README.md#first-measurement-2026-11-27-main-3ca63da)

| Configuration | Median wall time (s) |
| --- | ---: |
| CPPMPAS, GPU | 173.6 |
| CPPMPAS, CPU, 1 thread | 700.9 |
| MPAS, 1 rank | 704.6 |
| MPAS, 24 ranks | 61.2 |

On this small mesh the GPU was 4.06 times as fast as MPAS on one rank, and MPAS on 24 cores was 2.84 times as fast
as the GPU. `3ca63da` still waited for the device after every kernel launch. MPAS's 24-rank output differs from its
one-rank output, as MPAS's results depend on the number of ranks.

**CPPMPAS on one A100.** One VM with one NVIDIA A100-SXM4-40GB. 6 h forecasts on x1.40962 (40,962 cells), mean of
three runs. Only CPPMPAS was timed on this VM.
[Source: timing report](../tools/timing/README.md#cppmpas-a100-timing)

| Case | `ab21efb` (s) | `c072a36` (s) | Ratio |
| --- | ---: | ---: | ---: |
| RG120 | 219.26 | 34.07 | 6.4 |
| RGCP120 | 256.20 | 76.77 | 3.3 |

MPAS has no timing on the same hardware for the 40,962-cell mesh, so no MPAS comparison is given for it. No timing
was taken at `01e9511`.

## FP32 (1.1.0 candidate)

This section is about the 1.1.0 candidate (the FP64 1.0.1 code with the FP32 build merged; its sha and full CPU run
are in the [changelog](../CHANGELOG.md)), not about `01e9511`. The FP32 build (`cppmpas_fp32`, real = float; on CUDA `cppmpas_fp32_gpu`) is compared at tolerance 0 with
MPAS-Atmosphere 8.4.2 built with `make gfortran CORE=atmosphere PRECISION=single` (MPAS's default precision), with the
Intel `libmvec` preload of its 4-lane float functions (cppmpas-data `ci/mvec_intel_r4`). The single-precision
references are the `mpas842-sgl-*` releases of the [reference index](REFERENCES.md#single-precision-references); their
AMD and Intel runs are identical (refcompare). How the build reproduces MPAS single is in [the FP32 plan](FP32_PLAN.md).

**CPU.** The cases below pass at tolerance 0 on the CPU (their GPU twins are skipped in the CPU build): the full CPU
workflow at `7291958` (runs 47616350150 and 47616360851, one plan split in two) passed 5,273 of 5,307 CPU tests,
every FP64 test among them; the 34 others were the FP32 runs without the physics suite and their comparisons,
refused by two option checks that compared a float with a double literal. After the fixes (`40ef8f8`, `ad8698b`)
run 47648917532 passed those cases' FP32 tests with the unit, namelist, error and init tests (240 of 240).

| Group | Cases (each: steps 0-10, the forecast's every stream file and, where the reference has one, the restart run) |
| --- | --- |
| Idealized | MW, JW, SC (Kessler), the LES models SCLES and SCTKE |
| `mesoscale_reference` | RG, RGR, RG24; the single changes RGKF, RGTDK, RGNMP, RGCFT, RGSFC, RGTHA, RGUGWP, RGNGW, RGCAM, RGMYNN; the option sets RGRE, RGOV, RGOFF, RGSST, RGIAU, RGOML, RGNMA .. RGNMH; x1.40962: RGDT, RGDEF, RGURB; the limited area RGL, RGLR |
| `convection_permitting` | RGCP, RGCP24, RGCPR; the single changes RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPTHA, RGCPCAM, RGCPYSU, RGCPYSO; the option sets RGCPOV, RGCPOFF, RGCPSST, RGCPRE, RGCPRRE; the limited area RGCPL, RGCPLR; the MYNN sets RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT, RGMY2 |
| Column checks | `fp32_thompson_column`, `fp32_mynn_column`, `fp32_cam_column` (MPAS's own scheme code built with MPAS single's flags) |

**CUDA.** Every CPU FP32 test of a real-data case has a GPU twin (`gpu_<name>`), and the steps and init blocks are
also compared with the CPU FP32 run's (`gpu_fp32_*_vs_cpu`). Proven so far, on one Colab Tesla T4 (`sm_75`, driver
580.82.07, nvcc 13.0.88), before the merge: MW, JW and SC at `be287fd` (39 of 39 GPU tests; the float libm, the
float selections and no approximate or min / max instruction in the device code), and RG, RGR, RG24, RGCP, RGCP24,
RGCPR and the 30 single-change, option-set and LES cases of `mesoscale_reference` at `3a8c0b2` (263 of 263 GPU tests:
5 checks, 40 MW / JW / SC tests, 218 real-data twins); no bit differed from MPAS single or from the CPU FP32 run.
The GPU twins of the cases merged later (the CAM radiation, the `convection_permitting` single changes and option
sets, RGCPL / RGCPLR, the MYNN sets, RGCPYSU, RGCPYSO, RGMYNN) and the GPU proof of the candidate itself are not run yet.

**Not in FP32.** One rank only (no single-precision multi-rank reference; CMake refuses an FP32 MPI build). The
schemes 'off' other than the convection, the GWDO and the cloud fraction (RGXLW .. RGCPXLSM), the soundings, the
ozone climatology off, a variable-resolution mesh and any mesh other than x1.10242, x1.40962 or RGL's limited area
with a physics suite are refused, each with an `err_fp32_*` test. RGXT, RGCPTHAG, the overlap, greenness and
microphysics-top options, and RGV48 have no single-precision reference.

## Known gaps

| Gap | Detail |
| --- | --- |
| GPU proof over several builds | The small-mesh long suite ran on two builds of `01e9511` (92 tests on one VM, 360 on another). The MPI with CUDA, budget and small-mesh short sets ran on the first of these builds; the sweep, the large meshes and the mutants on the second. Each was a clean build of the same sha; the executables' checksums differ between the two builds. |
| GPU mutant 35 | Caught only by its fixture's failure, not by a target test, so not counted as killed. Its target list lacks the fixture. |
| GPU mutants 0-63 | They predate `b4a43b8`. The GPU runs at `b4a43b8`, `7cd9176`, `1d7b5d7` and `72b3a1f` ran only the mutants of new device code, not these. The run on `01e9511` ran every live one among 0-97 (83). |
| Stale GPU mutants | 15 of the 98 do not match exactly one source line at `01e9511` (3 and 38 match two, 63 three, the rest none): 3, 11, 13, 14, 15, 38, 40, 43, 44, 48, 49, 50, 53, 63, 70. Mutants 94-97 repeat 40, 43, 44 and 50 on the new lines. |
| GPU code without a mutant | The UGWP device code and the device code added for RGCPTHA and the MYNN options have no GPU mutant. Their comparisons with the references and the CPU build cover them. |
| CPU survivors | 601 and 751 survive and are not proven equivalent. |
| Stale CPU mutants | 7 match no source line at `01e9511` and are not retired: 398, 540, 1072, 1134, 1165, 1166, 1194. Later mutants repeat 398 (1243), 540 (1226), 1134 (1229), and 1072 and 1194 (1211-1214). The refusal that 1165 and 1166 tested was removed. |
| CPU sweep and the candidate | The sweep ran at `1d7b5d7`, not at `01e9511`. Mutants 1184-1243 were not run again after their merges. |
| GPU stack check | `stack_fits` refuses a stack reservation larger than a rank's share of the device. It is unit-tested, but no GPU run reaches its call. The managed cache's per-rank limit is unit-tested only. |
| MPI rank counts | Only 2 and 4 ranks are verified and accepted, each on the partition its reference names. On 2 ranks only MW, JW, SC, RG, RG24 and RGR24 are verified. |
| MPI with CUDA scope | MW, JW and SC without restart, RG's options on 2 and 4 ranks, RGCP on 4 ranks. All ranks shared one GPU. No run used several GPUs. |
| A 4-rank report check | `mpi_gpu_dycore_RGP4_budget` failed once, in a run not counted above, on its report check while its outputs were identical: the 4 ranks' report lines are not single atomic writes, so in the shared log one line can land inside another and the check misses that rank. It passed on rerun. |
| Mesh sizes | Verified meshes: x1.10242 (10,242 cells, 240 km), x1.40962 (40,962 cells, 120 km), x5.30210 (30,210 cells, 240-48 km), a 3,621-cell regional mesh, and the idealized mountain-wave and supercell meshes. No larger mesh is in the suite. |
| Variable resolution | x5.30210 is verified with `mesoscale_reference` on one rank only. |
| Forecast length | The longest verified forecasts are 48 h (RGSST, RGCPSST and their 4-rank runs, RG120L). |
| Cases without GPU tests | RGXT, RGCPTHAG, RGTHAGP4. |
| Combinations | Scheme and option changes are verified one at a time. Other combinations are refused. |

See the case catalog for the options and limits of each case. [Case catalog](STATUS.md) ·
[Reference releases](REFERENCES.md)
