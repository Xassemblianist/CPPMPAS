# Verification at `058745a`

`058745a` is the verified code of the 1.1.0 release. 1.1.0 (`0616516`) differs from `058745a` only in the documents, `CONSTITUTION.md`, the version number, `tests/` and `ci/`; `src/` is the same. The
results below are for this sha, in FP64 and in FP32, unless a row names another commit. The results of the FP64 1.0
release (`01e9511`) are under [Earlier GPU runs](#earlier-gpu-runs).

## The claim

The claim is a verification method: for every verified configuration, the output has **no unexplained bit of
difference from a pinned MPAS executable**. Comparisons use tolerance 0, and `-0.0` differs from `+0.0`.

| Part of the reference | Value |
| --- | --- |
| Source | MPAS-Atmosphere v8.4.2 |
| FP64 build | MPAS's own `gfortran` Makefile target with `PRECISION=double` (`-O3 -fdefault-real-8 -fdefault-double-8`) |
| FP32 build | The same target with `PRECISION=single` (MPAS's default precision) |
| Compiler and system | gfortran 14.2, Debian 13, glibc 2.41 |
| Ranks | One, except the FP64 `*p2` / `*p4` references, which are MPAS's own runs on 2 or 4 ranks |
| Preload | Intel `libmvec`: vector `log` and `log10` in the real-data FP64 references; `ci/mvec_intel_r4` (4-lane `powf`, 2-lane `log` / `log10`, the rsqrtps / rcpps functions) in every FP32 reference |
| Record | Each archive's `provenance.json`; checksums in the [reference index](REFERENCES.md) |

The claim covers these two executables, not every build of the source. Another compiler or other flags change MPAS's
own bits. CPPMPAS builds the two precisions as separate executables: `cppmpas` and `cppmpas_fp32` on the CPU,
`cppmpas_gpu` and `cppmpas_fp32_gpu` on CUDA. See [FP32](#fp32).

## CPU

The full CPU workflow on `058745a` has a plan of 315 test jobs, more than the 256 GitHub accepts per run, so it ran
as two runs, each planned for its half of the tests: [47775619863](https://github.com/Xassemblianist/CPPMPAS/actions/runs/47775619863) (171 jobs)
and [47775638822](https://github.com/Xassemblianist/CPPMPAS/actions/runs/47775638822) (168 jobs). Both passed. No
CPU test failed, was skipped, or did not run.

| CTest label | CPU tests passed | GPU tests skipped (CPU build) |
| --- | ---: | ---: |
| Short suite | 3,009 / 3,009 | 2,191 |
| Long suite | 2,298 / 2,298 | 765 |
| **Total** | **5,307 / 5,307** | **2,956** |

The counts include the FP64 and FP32 tests, and the several-rank MPI tests of `cppmpas_mpi`. A GPU test exits with
the skip code in a CPU build and is counted as skipped, never as passed.

The full CPU workflow on `0616516` (the 1.1.0 tag) also passed: all 5,309 CPU tests, runs
[48710149758](https://github.com/Xassemblianist/CPPMPAS/actions/runs/48710149758) and
[48710167409](https://github.com/Xassemblianist/CPPMPAS/actions/runs/48710167409). The two tests added since `058745a`
are `dycore_RGNMP_restart_fillvalue` and `fp32_gf_satvap`, for mutation survivors (below).
[CPU workflow](../.github/workflows/cpu_suite.yml) · [Maintainer CI](../CONTRIBUTING.md#maintainer-ci)

The suite reads 167 reference archives (119 FP64, 48 single precision), each checked against its SHA-256 before use.
[Data manifest](../ci/data.tsv)

## CUDA (FP64)

The FP64 CUDA build at `058745a` passed every GPU test, with reference comparisons at tolerance 0. No bit differed.
The runs used one NVIDIA A100-SXM4-40GB (`sm_80`) on Colab, driver 580.82.07. The Release build used nvcc 13.0.88,
g++ 14.4 and Open MPI 5, with `-DCPPMPAS_GPU_REQUIRED=ON -DCPPMPAS_MPI=ON -DCPPMPAS_FP32=OFF`. One build served
every set. Its executables were the same after every mutant batch.

| CTest group | GPU tests passed | CPU fixtures passed |
| --- | ---: | ---: |
| Device and backend checks | 6 / 6 | 0 / 0 |
| Small-mesh short suite | 1,943 / 1,943 | 74 / 74 |
| Small-mesh long suite | 452 / 452 | 37 / 37 |
| Large-mesh forecasts | 10 / 10 | 0 / 0 |
| Large-mesh comparisons | 89 / 89 | 4 / 4 |
| **One-rank total** | **2,500 / 2,500** | |
| Delayed-launch sweep (`CPPMPAS_ASYNC_DELAY=20000`) | 1,867 / 1,867 | 2 / 2 |
| One-rank runs under `CPPMPAS_COLUMN_BUDGET_MIB=4` (RGCP, RGRE, RGL) | 604 / 604 | 3 / 3 |
| MPI with CUDA, 2 and 4 ranks on the one GPU | 70 / 70 | 9 / 9 |
| MPI with CUDA, delayed launches | 42 / 42 | 0 / 0 |
| GPU mutants 0-97 killed (live mutants) | 76 / 77 | |

Mutant 35 skips the Noah land-surface kernel on the device. Its fixture, `gpu_dycore_run_RG`, failed under it
("z/L outside the psim / psih lookup"), so its target tests did not run. The bug is caught, but by the fixture, so it
is not counted as killed. 21 of the mutants 0-97 were stale in that run; they have been retargeted since (see [Known gaps](#known-gaps)).
Under every budget run, every column call ran in chunks.

The device checks include `gpu_no_fp_minmax`: the device code holds no FP64 `min` / `max` instruction.
On one rank, RGXT and RGCPTHAG have no GPU test. On several ranks, only the cases under MPI with CUDA scope have one.

**Other GPUs.** On one NVIDIA L4 (`sm_89`), 757 of 837 selected FP64 GPU tests ran at `058745a` and passed: the
checks, CAM, every MYNN set (52 of 52), RGCP, RGCPR, RGCP24 and eight other RGCP* cases. The other 80 (twelve RGCP*
cases) were cut by the run's time limit. All of them passed on the A100 (above).
On an RTX PRO 6000 Blackwell (`sm_120`), `gpu_no_fp_minmax` passed at `058745a`: 0 FP64 `min` / `max` instructions in
PTX and SASS. The 52 FP64 MYNN GPU tests passed there at `058745a` ([FP32](#fp32), `sm_120` row); no other FP64
case has run on `sm_120` at `058745a`.

**1.0.x on `sm_120`.** In the 1.0.x code, nvcc for `sm_120` merged MYNN's `sqc > 0 || sqi > 0` test into one FP64
`max.f64` instruction. `gpu_no_fp_minmax` would fail there. For `sm_80` nvcc keeps the two comparisons, so the A100
proofs of 1.0.x are not affected. 1.1.0 makes this test with order-preserving comparisons: 0 FP64 `min` / `max`
instructions on `sm_120` at `058745a` (above).

## MPI with CUDA

`cppmpas_mpi_gpu` runs each rank's kernels on a GPU of its node. Every verified run had all ranks on one GPU.

- **Result at `058745a`.** All 70 MPI with CUDA tests passed on one A100-SXM4-40GB, the 4-rank RG runs included
  (42 short, 28 long), and 42 of 42 short tests with delayed launches. No bit differed.
- **Result at `72b3a1f`** (the per-rank device shares). All 68 MPI with CUDA tests passed on one A100-SXM4-40GB: MW,
  JW, SC and RG on 2 and 4 ranks, RG24 and RGR24 on 2 and 4 ranks, and RGCP on 4 ranks. No bit differed.
- **Memory.** Before `72b3a1f`, the 4-rank RG runs ran out of device memory on the 40 GB A100. Each rank's context
  reserved 10,382 MiB of stack for the WSM6 kernel. No bit differed in the runs that fit. At `72b3a1f` the 4-rank
  RG24 run peaked at 2,626 MiB per rank, sampled once a second.

## FP32

The FP32 build is compared at tolerance 0 with MPAS-Atmosphere 8.4.2 built with
`make gfortran CORE=atmosphere PRECISION=single`, with the Intel `libmvec` preload cppmpas-data `ci/mvec_intel_r4` (4-lane
`powf`, 2-lane `log` / `log10`, the rsqrtps / rcpps functions). The single-precision references are the `mpas842-sgl-*` releases of the
[reference index](REFERENCES.md#single-precision-references). For 33 of the 48 an AMD and an Intel run are identical (refcompare); the other
15 record no such run. How the build
reproduces MPAS single is in [the FP32 plan](FP32_PLAN.md).

| Executable | Backend | CMake |
| --- | --- | --- |
| `cppmpas_fp32` | CPU, real = float | `CPPMPAS_FP32` (default ON) |
| `cppmpas_fp32_gpu` | CUDA, real = float | `CPPMPAS_FP32_GPU` (default ON) with `CPPMPAS_ENABLE_CUDA` |

The FP64 executables are built from the same sources and do not depend on the `CPPMPAS_FP32` / `CPPMPAS_FP32_GPU`
options.

**CPU.** Every case below passes at tolerance 0 in the full CPU workflow at `0616516` (runs 48710149758 and
48710167409, above), and every case but `fp32_gf_satvap`, added since, at `058745a`.

| Group | Cases (per case what its reference has: steps 0-10, the forecast's stream files or selected fields, the restart run) |
| --- | --- |
| Idealized | MW, JW, SC (Kessler), the LES models SCLES and SCTKE |
| `mesoscale_reference` | RG, RGR, RG24; the single changes RGKF, RGTDK, RGNMP, RGCFT, RGSFC, RGTHA, RGUGWP, RGNGW, RGCAM, RGMYNN; the option sets RGRE, RGOV, RGOFF, RGSST, RGIAU, RGOML, RGNMA .. RGNMH; RGOFF's switches alone RGOSCU, RGOSGW, RGOSCLD, RGOSALB, RGOSSNO, RGOSYSU; x1.40962: RGDT, RGDEF, RGURB; the limited area RGL, RGLR |
| `convection_permitting` | RGCP, RGCP24, RGCPR; the single changes RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPTHA, RGCPCAM, RGCPYSU, RGCPYSO; the option sets RGCPOV, RGCPOFF, RGCPSST, RGCPRE, RGCPRRE; RGCPOFF's switches alone RGCPOSCU, RGCPOSGW, RGCPOSCLD, RGCPOSALB, RGCPOSSNO; the limited area RGCPL, RGCPLR; the MYNN sets RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT, RGMY2 |
| Column checks | `fp32_thompson_column`, `fp32_mynn_column`, `fp32_cam_column`, `fp32_gf_satvap` (MPAS's own scheme code built with MPAS single's flags) |

**CUDA.** Every CPU FP32 test of a real-data case and of SCLES / SCTKE has a GPU twin (`gpu_<name>`); MW, JW and
SC have their own GPU tests. The steps and init blocks are also compared with the CPU FP32 run's
(`gpu_fp32_*_vs_cpu`). The checks: `gpu_device_fp32` (the kernels run on the device), `gpu_libm_fp32` (the float
libm on the device against the host), `gpu_cmp32_fp32` (the float comparisons on the device against the host, bit
for bit), `gpu_no_fp_minmax_fp32` (no float `min` / `max` instruction), `gpu_no_approx_fp32` (no approximate PTX
instruction other than the `div.approx` / `rcp.approx` of CUDA's exact `fmodf`) and `gpu_host_libm_fp32` (the host code imports no float libm function). There are 409 FP32 GPU tests:
6 checks, 34 MW / JW / SC tests, 14 SCLES / SCTKE twins and 355 real-data twins.

| GPU | Commit | Tests | Result |
| --- | --- | --- | --- |
| NVIDIA L4 (`sm_89`), Colab, driver 580.82.07, nvcc 13.0.88 | `058745a` | All 409 FP32 GPU tests | **409 / 409**, no bit difference; GPU mutants 100, 102, 103, 104 killed |
| Tesla T4 (`sm_75`), Colab, driver 580.82.07, nvcc 13.0.88 | `be287fd`, `3a8c0b2` (before the merge) | MW, JW, SC (39 GPU tests: 5 checks, 34 case tests); MW, JW, SC with RG, RGR, RG24, RGCP, RGCP24, RGCPR, the `mesoscale_reference` single changes of that commit (not RGCAM, then refused, nor RGMYNN, added later), its option sets, RGDT, RGDEF, RGURB, RGL, RGLR and the LES models SCLES, SCTKE (257 GPU tests: 5 checks, 34 MW / JW / SC tests, 218 twins; with 6 CPU fixtures 263 ctest entries) | 39 / 39 and 257 / 257, no bit difference |
| RTX PRO 6000 Blackwell (`sm_120`), driver 620.70.06, nvcc 13.0.88 | `058745a` | `gpu_no_fp_minmax_fp32`, `gpu_no_fp_minmax`, `gpu_cmp32_fp32`; GPU mutant 102; the MYNN GPU tests (44 FP32, 52 FP64) | 3 / 3 passed (0 float and 0 FP64 `min` / `max` instructions); mutant 102 killed; **96 / 96** MYNN GPU tests, no bit difference (`CPPMPAS_RRTMG_CHUNK=1024`, below) |
| RTX PRO 6000 Blackwell Server Edition (`sm_120`), sandboxed container, driver 620.70.06, nvcc 13.0.88, `CPPMPAS_RRTMG_CHUNK=1024` | `058745a` | 409 FP32 GPU tests (63 CPU fixtures) | 409 / 409, no bit difference |
| RTX PRO 6000 Blackwell (`sm_120`), Colab G4, driver 580.82.07, nvcc 13.0.88 | `f9646d6` (before the fixes) | 408 FP32 GPU tests | 393 / 408, no bit difference; two defects, fixed in `058745a` (below) |

The two defects at `f9646d6`: ptxas folded plain float clamps into float `min` / `max` instructions (389 `FMNMX` on
`sm_120`), and the FP32 CAM kernel read two double arrays from host memory on the device. `058745a` makes those FP32 device
comparisons in the integer domain and keeps those arrays in managed memory. The same clamps gave 381 `FMNMX` for `sm_80`,
`sm_89` and `sm_90`; `sm_75` keeps a compare and a select. With the fix (`b3bf6a3`, in `058745a`) the FP32 device
code has 0 float `min` / `max` instructions on `sm_75`, `sm_80`, `sm_89`, `sm_90` and `sm_120` (per-file compile
scan, nvcc 13.1.115).

The `sm_120` runs at `058745a` (the MYNN set and then the full FP32 set) ran in a sandboxed container (gVisor). There one `cudaMallocManaged` of 2 GiB or
more did not return, and RRTMG's chunk buffers are that large on this GPU. The runs set `CPPMPAS_RRTMG_CHUNK=1024`.
The chunk only groups columns into launches; the bits do not depend on it (`gpu_radiation_RG_*_chunk7`). All 409 FP32 GPU tests passed
there at `058745a`.

**Refused in FP32.** The `err_fp32_*` tests cover the refusals; `tests/fp32.cmake` names the few that no input reaches
alone, and CMake refuses an FP32 MPI build.

| Refused | Why |
| --- | --- |
| A case on several ranks without a single-precision N-rank reference | Since 1.2 `cppmpas_fp32_mpi` runs the 2- and 4-rank cases of the `mpas842-sgl-*p2` / `*p4` references; a physics suite with an owned-cell tail of 3 is refused on any rank count. |
| A variable-resolution mesh (meshDensity other than 1) without mesoscale_reference, or with lateral boundaries | The single references RGV48 / RGV48L run mesoscale_reference on x5.30210 without boundaries. |
| A physics suite on a mesh whose owned cells per rank % 4 is not a tail of a reference with that rank count (2 on one rank, 1 with the lateral boundaries; 1 on 2 ranks; 0 or 1 on 4 ranks, 1 or 2 with the lateral boundaries), with fewer than 18 cells on a rank, or not 55 levels; Kessler other than SC's tail 0 with 40 levels | The physics' 4-lane loops over each rank's owned cells leave nCellsSolve % 4 scalar cells; only the tails, rank counts and level counts the single references run are accepted. |
| The longwave radiation, the microphysics or the land surface `off` (RGXLW .. RGCPXLSM) | FP64 references only. |
| The soundings, the ozone climatology off | No single reference. |
| The cloud overlap, greenness, microphysics-top and `config_n_microp` options (RGOVL*, RGGRN, RGMPT, RGNMIC) | No single reference. |

**Accepted in FP32 without a single-precision run of exactly that configuration**, as in FP64 ([STATUS](STATUS.md)):
a verified suite or change on another accepted mesh (RG120, RG120L, RGCP120 on x1.40962: FP64 references only), the
free clock and time-step options (RGLY, RGXT: FP64 references only) and an init file with the GOCART aerosols
(RGTHAG, RGCPTHAG: FP64 references only).

## Earlier GPU runs

Each row is a complete run of the named set on one NVIDIA A100-SXM4-40GB (`sm_80`). Comparisons used tolerance 0.
Every commit is an ancestor of `058745a`.

| Commit | One-rank GPU tests | Delayed-launch sweep | MPI with CUDA | GPU mutants killed |
| --- | ---: | ---: | --- | --- |
| `b4a43b8` | 2,309 / 2,309 | 1,813 / 1,813 | not built | 21 / 21 (64-69, 71-85) |
| `7cd9176` | 2,427 / 2,427 | 1,845 / 1,845 | 32 / 38 short, 21 / 28 long: the 4-rank RG runs ran out of memory; 3 SC long tests on 4 ranks left out | 23 / 23 (64-69, 71-87) |
| `1d7b5d7` | 2,435 / 2,435 | 1,845 / 1,845 | 2 ranks: 19 / 19 short, 19 / 19 delayed, 14 / 14 long; 4 ranks left out | 23 / 23 (64-69, 71-87) |
| `72b3a1f` | 1,619 / 1,619 (a selection) | not run | 68 / 68 | 10 / 10 (88-97) |
| `01e9511` (1.0.0) | 2,500 / 2,500 | 1,867 / 1,867 | 70 / 70, 42 / 42 delayed | 82 / 83 live (0-97) |
| `f9646d6` (FP32 merged) | 2,500 / 2,500 | 1,867 / 1,867 | 70 / 70, 42 / 42 delayed | 76 / 77 live (0-97) |

At `01e9511` the CPU workflow passed all 4,946 CPU tests (run 47456695388). The GPU sets of `01e9511` and of
`f9646d6` each ran on two clean builds of the same sha on two VMs.

## Mutation tests

A test counts only if a deliberate one-line bug makes it fail. A mutant is such a bug.
[CPU mutants](../tests/mutation_check.py) · [GPU mutants](../tests/gpu_mutation_check.py)

| Set | Mutants | Result | State |
| --- | ---: | --- | --- |
| CPU 0-1311, full sweep on the 1.1.0 code (source = `058745a`) | 1,312 | 1,263 killed in the sweep; the 5 survivors then triaged: 601, 751, 1266 and 1269 killed by new tests, 1289 retired as unreachable | 1,267 live, all killed; 45 retired; 0 stale; one GitHub run per mutant |
| GPU 0-97 (FP64) at `058745a` | 98 | 76 killed, 1 caught by its fixture (35) | 21 stale at the run; these and 35 retargeted since and run on an L4 at `058745a`: 21 killed, 48 equivalent ([Known gaps](#known-gaps)) |
| GPU 98-104 (FP32 and the managed copies) | 7 | 98, 99, 101 killed at `f9646d6` (`sm_120`); 100, 102, 103, 104 killed at `058745a` (`sm_89`); 102 also killed on `sm_120` | All 7 killed |

- **Survivors.** None. The sweep left five; each was then killed by a new test or retired: 601 (the writer's
  branch for the pool fields' input attributes) by `dycore_RGNMP_restart_fillvalue`, 751 (MYNN's unstable `psih` cap)
  by a new `sfmynn_column` case that reaches the cap, 1266 (FP32 MYNN dissipative heating without the vector lanes) by
  two new `fp32_mynn_column` cases, and 1269 (an FP32 GF constant as double) by `fp32_gf_satvap`; 1289 is unreachable
  (the namelist lets only verified selectors through) and is retired. 1266 and 1269 were killed on their branch but
  are rarely observable in the RGCP runs, so they now have column tests.
- **Retired.** 45 in all: mutants whose code was removed or whose refusal no longer exists, duplicates, 6
  proven equivalent (67, 249, 250, 389, 559, 831) and 1 unreachable (1289). The indices are kept.
- **Stale.** None: every CPU and GPU fragment matches exactly one source line. 248 CPU mutants made stale by the FP32
  literal rewrites (`0.5 *` became `real(0.5) *`) and by code moves were retargeted to the same statement or retired,
  and 22 GPU mutants were retargeted: the 21 stale ones and 35, whose target list gained its fixture. See [Known gaps](#known-gaps).

## Speed

These are whole-run wall times, including initialization and output. Each table compares runs on one machine only.
Every timed CPPMPAS run's output matched its reference at tolerance 0. All timings are FP64.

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
was taken at `058745a`, and the FP32 build has no timing.

## Known gaps

| Gap | Detail |
| --- | --- |
| Sandboxed container runtimes | Under a sandboxed runtime such as gVisor, one `cudaMallocManaged` of 2 GiB or more can hang. RRTMG's chunk buffers reach that size on a GPU with about 20 GB or more free. Set `CPPMPAS_RRTMG_CHUNK=1024`; the results are unchanged. The code does not cap the allocation itself. |
| FP64 MYNN in 1.0.x on `sm_120` | One `max.f64` instruction in the MYNN device code (above). Fixed in 1.1.0. The A100 proofs of 1.0.x are not affected. |
| GPU mutant 35 | At `058745a` caught only by its fixture's failure, not by a target test, so not counted as killed. Its target list then lacked the fixture `gpu_dycore_run_RG` (added since, below). |
| GPU mutant 48 | The 22 retargeted GPU mutants (3, 11, 13-15, 18, 19, 22, 23, 35, 37, 38, 40, 43-45, 48-50, 53, 63, 70) ran on one NVIDIA L4 (`sm_89`) at `058745a`: 21 killed, 35 now by `gpu_dycore_run_RG`. Mutant 48 survives and is equivalent: it changes the stored `kupper` of the isobaric interpolation (`interp_tofixed_pressure`), which is only the start of the next level's scan and the `ku` of a column without a match; the output levels increase in pressure and each column's input pressures increase with `kk`, so no match moves to a lower `kk`, and a column without a match takes the above-top or below-ground branch, which does not read `ku`. A new GPU mutant on the interpolation itself is planned. |
| GPU mutant 112 | `fmax0_src` written as a plain conditional on the device (FP32): survives and is equivalent on the toolchains run. On `sm_75` and `sm_80` ptxas keeps `setp` + `selp`, and on `sm_120` with CUDA 13.0.88 (RTX PRO 6000, at `eeab4b21`) `gpu_no_fp_minmax_fp32` passed with the mutant, so no `FMNMX` appears there either. The index is kept. |
| Internal fields in custom output | MPAS's default streams (input, restart, output, diagnostics, diag_ugwp) are verified. Since 1.2 a stream added to `streams.atmosphere`, or `--write-fields`, that names a field of the physics pools outside those streams which no port of the run allocates before the run (for example `mp_top_level`, `tend_u`, `ruAvg`, `cqu`; also `tend_u_phys`, and `dtheta_dt_mp`, whose writing makes MPAS run the unported PV budget, and fields with a dimension no written file has, such as `LATS`) is refused before the run writes anything, and so is one of MPAS's `persistence="scratch"` variables (`tend_ru_physics`, `tend_rtheta_physics`, `tend_rho_physics`, `tend_uzonal`, `tend_umerid`), which MPAS leaves out. Without `--streams`, `relhum`, `relhum_*hPa` and `refl10cm*` are refused at a `--write-at` step after the start (no diagnostics alarm), and `--write-at` is refused together with `--streams`. |
| FP32 restart from an FP64 checkpoint | In 1.1.0 `cppmpas_fp32` stopped with a NetCDF type error when a Noah-MP restart read a checkpoint written by an FP64 run. Since 1.2 any FP32 restart from an FP64 checkpoint is refused before the file is read (no reference runs it). Restart FP32 runs from FP32 checkpoints. |
| Constitution rule 4 (from 1.2) | From 1.2 a value counts as verified only if a case runs it where it changes the compared output and a mutant of it makes that case fail. 1.1.0 is not yet audited value by value against this rule. Unproven under it: a verified change on another quasi-uniform mesh size, the free clock and time-step options, the paths of the accepted-path review below, and any accepted option value whose case has no mutant that fails on it. |
| Accepted-path review | A review at `058745a` listed configurations the startup checks accepted without a run of exactly that configuration. Since 1.2 these are refused: a physics suite on a planar mesh; the GOCART aerosols in the FP32 build on one rank and, with `convection_permitting`, in the GPU build; `meshDensity` that is not positive and finite; the mesh scaling on a variable-resolution mesh without a physics suite or with the lateral boundaries; physics dates from December 14 to January 17 in any configuration but the five the year-end references run (RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE, one rank, FP64 and FP32, and RGOVLELYE on January 1 .. 17 in FP64; the window counts the times physics reads the date, the start and each step's start); a year divisible by 100, February 16 or later after a leap year, Noah-MP from June 16 to July 17, the latitude-varying decorrelation length with `exponential_random` on days 1 .. 181, CAM outside 1869 .. 2100 or past one day with a `config_dt` that is not whole minutes, the deep-soil end of a common year or before any end of a day; a non-stationary drag date outside the drag table; cells finer than the surface layers' 5 km, Grell-Freitas's 6.1 km or MYNN's 12 km thresholds; Thompson with the microphysics top below the model top; a land-use dataset other than `MODIFIED_IGBP_MODIS_NOAH`; `bdyMaskCell` outside 0 .. 7; a rank with fewer than 18 cells with physics; a `config_len_disp` beyond the float range in the FP32 build. The FP32 mesh scaling of a variable-resolution mesh is verified since 1.2 by RGV48's single references (`mpas842-sgl-rgv48-002`, `rgv48l-002`), except its third scalar tail cell (nCells % 4 = 3) and meshes of fewer than 4 cells, which are refused. Kept as documented kinds: a verified change on another mesh and the free clock and time step. |
| GPU code without a mutant | The UGWP device code and the device code added for RGCPTHA and the MYNN options have no GPU mutant. Their comparisons with the references and the CPU build cover them. |
| GPU memory on shared or partitioned GPUs | A review lists robustness gaps in the GPU memory handling, not in the results: the RRTMG chunk buffer can exceed 2 GiB in one allocation, the per-rank share assumes ranks map to devices by local rank (MIG or per-rank `CUDA_VISIBLE_DEVICES` can break it), the managed cache is not released before some device allocations, and UGWP / NGW reserve a large CUDA stack. These can stop a run with an out-of-memory error; they do not change bits. |
| GPU stack check | `stack_fits` refuses a stack reservation larger than a rank's share of the device. It is unit-tested, but no GPU run reaches its refusal. The managed cache's per-rank limit is unit-tested only. |
| A 4-rank report check | `mpi_gpu_dycore_RGP4_budget` can fail its report check while its outputs are identical: the 4 ranks' report lines are not single atomic writes, so in the shared log one line can land inside another and the check misses that rank. The GPU runner reruns that test alone once. |
| FP32 scope | One rank only. The FP32 refusals are listed under [FP32](#fp32). |
| MPI rank counts | Only 2 and 4 ranks are accepted; each is verified on the partition its reference names. On 2 ranks only MW, JW, SC, RG, RG24 and RGR24 are verified. |
| MPI with CUDA scope | MW, JW and SC without restart, RG, RG24 and RGR24 (`mesoscale_reference` with its own schemes) on 2 and 4 ranks, RGCP on 4 ranks. All ranks shared one GPU. No run used several GPUs. |
| Mesh sizes | Verified meshes: x1.10242 (10,242 cells, 240 km), x1.40962 (40,962 cells, 120 km), x5.30210 (30,210 cells, 240-48 km), a 3,621-cell regional mesh, and the idealized mountain-wave and supercell meshes. No larger mesh is in the suite. |
| Variable resolution | x5.30210 is verified in FP64 with `mesoscale_reference` on one rank only. |
| Forecast length | The longest verified forecasts are 49 h (the year-end cases RGYE, RGCPYE, RGCPNMPYE, RGCAMYE and RGSSTYE, one rank) and 48 h (RGSST, RGCPSST and their 4-rank runs, RG120L). |
| Cases without GPU tests | One rank: RGXT, RGCPTHAG. Several ranks: every case not under MPI with CUDA scope, RGTHAGP4 among them. |
| Combinations | Scheme and option changes are verified one at a time. Other combinations are refused, except the two documented kinds and the paths of the accepted-path review above. |

See the case catalog for the options and limits of each case. [Case catalog](STATUS.md) ·
[Reference releases](REFERENCES.md)
