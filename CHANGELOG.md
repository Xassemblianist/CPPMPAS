# Changelog

The dates below are milestone commit dates.

## Unreleased (1.2)

- **RGOV's physics cadences one part at a time.** New references RGCD* / RGCPCD* (both suites, FP64 and FP32, Intel
  and AMD identical) verify each part of RGOV's set alone at RGOV's values: the LW interval `01:00:00`, both
  radiation intervals, `config_conv_interval = '00:30:00'`, `config_pbl_interval = '00:24:00'` and
  `config_bucket_update = '00:50:00'` with the Registry or RGOV's bucket sizes, each with its restart run, on one
  rank. These are accepted; RGOV's whole set is now accepted only at RGOV's own values (any value of the set was
  accepted before). The SW interval alone stays refused: MPAS 8.4.2 stops at the first LW step without an SW step.
- **The physics across the year end.** The year-end references (RG's analysis staged at 2024-12-30, a leap year's
  day 365, into January 1 2025, each with a restart run across the year end; FP64 and FP32) verify five
  configurations across December 14 .. January 17: RGYE (`mesoscale_reference`), RGCPYE (`convection_permitting`),
  RGCPNMPYE (with Noah-MP's defaults), RGCAMYE (the CAM radiation, also past one day) and RGSSTYE (the SST, diurnal
  SST and deep-soil updates with `config_dt = 595` s, the deep-soil end of the year). They cover the monthly
  climatologies' December-January interpolation, the ozone, aerosol and CO2 climatologies' year wrap and leap day,
  Noah-MP's year length and northern phenology months, the landuse season of an autumn cold start and the surface
  update file across the year. RGOVLELYE (FP64, no restart) verifies the latitude-varying decorrelation length with
  the `exponential` overlap on January 1. Every other configuration (another option or scheme change, several ranks,
  a limited area, UGWP's non-stationary drag, ...) stays refused across December 14 .. January 17. A 'surface'
  stream whose interval is not a multiple of `config_dt` is accepted (RGSSTYE); CAM past one day is accepted for a
  `config_dt` of whole minutes. Newly refused, with no reference: a physics run that reaches a year divisible by 100,
  a run from a leap year into February 16 or later of the next year (MPAS's `get_julgmt` keeps the leap February),
  Noah-MP (dveg 1, 3, 4) from June 16 to July 17 (the southern phenology wrap), the latitude-varying decorrelation
  length with `exponential_random` on days 1 .. 181, CAM outside its CO2 years 1869 .. 2100, the deep-soil end of the
  year in a common year or before any end of a day since a cold start or a checkpoint with `ndays_accum = 0`.
- **More refusals before step 0.** Stops the drivers met only at the first step, after step 0 was written, are now
  refused before the run writes anything: RRTMG with more than 127 levels, or with more than 128 LW layers from the
  initial state's model-top pressure; `cu_tiedtke` below 12 levels; Kessler above 128 levels; a restart file without
  an active scalar constituent; an input whose `xland` is neither 1 nor 2, or whose `ivgtyp` lies outside the
  vegetation table on Noah's land cells; a missing 'surface' stream file, record or field with `config_sst_update`;
  `nMonths` other than 12. At configure time a CMake file that forces a compiler or linker flag variable into the
  cache is refused.
- **Refusals of the accepted-path review.** Configurations that no reference runs and that 1.1.0 accepted are now
  refused before a run writes anything: custom output fields of the physics pools outside MPAS's default streams
  that no port holds, `persistence="scratch"` variables, l_diags diagnostics at a `--write-at` step without
  `--streams`, `--write-at` with `--streams`, a physics suite on a planar mesh, the GOCART aerosols in the FP32 build on one rank
  (and RGCPTHAG in the GPU build), non-positive `meshDensity`, the mesh scaling of a variable-resolution mesh without
  physics or with the lateral boundaries, a non-stationary drag date
  outside its table, fine grids below the surface-layer, Grell-Freitas and MYNN thresholds, Thompson with the
  microphysics top below the model top, a land-use dataset other than MODIFIED_IGBP_MODIS_NOAH, `bdyMaskCell`
  outside 0 .. 7, physics on a rank with fewer than 18 cells and, in the FP32 build, a `config_len_disp` beyond the
  float range and a restart from an FP64 checkpoint. MYNN's surface-layer lookup refuses a z/L that `int()` cannot
  convert, and `topdown_cloudrad` a PBL top within 3 (with a cloud 4) levels of the model top. No computed value of a
  verified case changes.
- **Output fields decided by the pools.** The pool fields outside MPAS's default streams that a run writes are those
  its physics ports allocate before the run (the same pool accessors the routines use; the hand list of 1.2's first
  draft is gone). Refused before the run instead of during it: `tend_u_phys` (no reference writes it) and
  `dtheta_dt_mp` (writing it makes MPAS run the PV budget, which has no port), and a field with a dimension no written
  file has (`LATS`, `DAYS`, `ABSMF` of the non-stationary drag). A Noah-MP cold start whose init file lacks
  `soilcomp` / `soilcl1-4` writes them at the Registry default 0, as MPAS does, instead of refusing the restart stream.
  The year-end window counts the physics steps' times (the last step's start), not the run's end.
- **FP32 on variable-resolution meshes and other mesh sizes.** `cppmpas_fp32` runs a variable-resolution mesh with
  `mesoscale_reference` on one rank, bit-identical to the single-precision references RGV48 and RGV48L
  (`mpas842-sgl-rgv48-002`, `mpas842-sgl-rgv48l-002`, x5.30210), and a physics suite on any mesh with nCells % 4 = 1 or
  2 and 55 levels. Two FP32 lane rules read from the single executable: `meshScalingRegionalCell`'s `_ZGVbN4vv_powf`
  lanes with a scalar tail of nCells % 4 cells, and camrad's pressure logs (`lnpint`, `lnpmid`) in four lanes. Still
  refused in FP32: a variable-resolution mesh without `mesoscale_reference` or with lateral boundaries, a physics suite
  with nCells % 4 = 0 or 3 or another level count, and the mesh scaling's third tail cell. FP64 is unchanged.
- **FP32 on several ranks.** `cppmpas_fp32_mpi` (and `cppmpas_fp32_mpi_gpu` on CUDA) runs the 2- and 4-rank cases of
  MPAS `PRECISION=single`'s own N-rank references (`mpas842-sgl-*p2` / `*p4`: MW, JW, SC, RG, RG24, RGR24, RGCP and
  22 4-rank cases), bit-identical on the CPU. The physics' 4-lane tail rule takes each rank's owned cells: tails 1
  and 2, and 0 on several ranks; 3 is refused. The GPU twins have not run yet.

## 1.1.0 (2026-12-11)

Verified code `058745a`. 1.1.0 differs from `058745a` only in the documents, `CONSTITUTION.md`, the version number, `tests/` and `ci/`; `src/` is the same, so the GPU proofs of `058745a` stand for it. 1.1.0 adds the FP32 build to
1.0.1 (the FP32 work also touched source shared with FP64, and the FP64 GPU suite ran again at `058745a`; the intended
FP64 changes are MYNN's `sm_120` comparison, below, and a host check that the CAM kernel's arrays are device-visible
before its launch, `9b7ab59`): `cppmpas_fp32` (real = float) and, on CUDA, `cppmpas_fp32_gpu`, bit-identical to
MPAS-Atmosphere 8.4.2 `PRECISION=single` at tolerance 0 on one rank, in every verified configuration. [Verification results](docs/VERIFICATION.md)

Limits, before the features: FP32 runs on one rank only; FP32 refuses variable-resolution meshes, a physics suite on
another mesh size than x1.10242, x1.40962 or RGL's limited area, and the scheme-off cases RGXLW .. RGCPXLSM. Under a
sandboxed container runtime such as gVisor, set `CPPMPAS_RRTMG_CHUNK=1024` (results unchanged). A custom output
stream that names one of MPAS's internal `diag` / `tend` / `tend_physics` fields can write zeros or a variable MPAS
leaves out, and an FP32 Noah-MP restart cannot read an FP64 checkpoint; neither is refused yet. [Known gaps](docs/VERIFICATION.md#known-gaps)

- **Release proof.** The full CPU workflow passed every CPU test, FP64 and FP32, at `058745a` and at `0616516`
  (counts and runs: [CPU](docs/VERIFICATION.md#cpu)). At `058745a`, on one A100 (`sm_80`), all 2,500 one-rank FP64 GPU tests,
  1,867 delayed-launch checks, 604 column-budget checks and 70 MPI with CUDA tests (42 also with delayed launches)
  passed, and 76 of the 77 live FP64 GPU mutants were killed (35 is caught by its fixture). On one L4 (`sm_89`), all
  409 FP32 GPU tests passed, and the GPU mutants 100, 102, 103 and 104 were killed. On `sm_120`, all 409 FP32 GPU
  tests passed, the checks for float and FP64 `min` / `max` instructions passed, and all 96 MYNN GPU tests (52 FP64, 44 FP32).
- **FP32 on the CPU.** MW, JW, SC, the LES models, RG, RGR, RG24, RGCP, RGCP24, RGCPR and the single changes, option
  sets and MYNN sets of both suites listed in the [case catalog](docs/STATUS.md), each with its `mpas842-sgl-*`
  reference; the Thompson, MYNN and CAM column checks and GF's `satvap` check in FP32. Other configurations are refused in the FP32 build
  (the `err_fp32_*` tests), except those accepted without a run of exactly that configuration, as in FP64
  ([STATUS](docs/STATUS.md)).
- **FP32 on CUDA.** A GPU twin of every real-data and LES FP32 test, the MW, JW and SC GPU tests, and the checks
  `gpu_device_fp32`, `gpu_libm_fp32`, `gpu_cmp32_fp32`, `gpu_no_fp_minmax_fp32`, `gpu_no_approx_fp32` and
  `gpu_host_libm_fp32`. The float comparisons of the FP32 device code that ptxas had folded into `FMNMX` on `sm_80`
  and later are made in the integer domain (`b3bf6a3`). FP32 CAM keeps its two
  double arrays in managed memory (`9b7ab59`).
- **FP64 on `sm_120`.** MYNN's `sqc > 0 || sqi > 0` test compiled to one `max.f64` instruction for `sm_120` in 1.0.x.
  It now uses order-preserving comparisons (`b3bf6a3`). The A100 proofs of 1.0.x are not affected. The fix
  leaves the rest of the FP64 PTX unchanged (one file differs only in a path hash).
- **Fixes in the FP32 merge.** Two option checks of 1.0 compared a float with a double literal and refused the FP32
  runs without a physics suite (`40ef8f8`, `ad8698b`; FP64 unchanged).
- **Mutation tests.** Every stale CPU and GPU mutant was retargeted to its statement or retired; the full CPU sweep
  killed 1,263 of 1,268; the five survivors were then triaged: 601, 751, 1266 and 1269 are killed by new tests and the
  unreachable 1289 is retired, so every live CPU mutant is killed. Of the 22 retargeted GPU
  mutants (35 included), run on an L4, 21 are killed and 48 is equivalent (reason in the known gaps).
- **Tests.** Checks that could pass on a missing, empty or partial result now fail, and every planned CI job must
  report each of its tests; an empty test selection fails.
- **CI.** `tools/ci/ci_submit.sh` splits a plan of more than 256 test jobs (GitHub's matrix limit) into runs of at most
  256 jobs by the tests' cases (`tools/ci/split_plan.py`) and merges their summaries.
- **Citation.** The Zenodo concept DOI [10.5281/zenodo.24886515](https://doi.org/10.5281/zenodo.24886515) in the README
  and `CITATION.cff`.

## 1.0.1 (2026-12-06)

Documents only, for the archived release: `CITATION.cff` with the version and date. The code and every result are
those of 1.0.0.

## 1.0.0 (2026-12-06)

Verified code `01e9511` (the tag adds only the documents and the version number). The claim is a verification method: no unexplained bit of difference from the pinned
MPAS-Atmosphere v8.4.2 `PRECISION=double` executable, in every verified configuration.
[Verification results](docs/VERIFICATION.md)

Limits, before the features: meshes up to 40,962 cells are verified; MPI runs on 2 and 4 ranks only; one GPU;
scheme and option changes one at a time; FP64 only. An FP32 identity build is in progress and is not in 1.0.
[Known gaps](docs/VERIFICATION.md#known-gaps)

- **Release proof.** At `01e9511`, the CPU workflow passed all 4,946 CPU tests (run 47456695388). On one A100, all
  2,500 one-rank GPU tests, 1,867 delayed-launch checks and 70 MPI with CUDA tests passed, and 82 of the 83 live GPU
  mutants were killed. The full CPU mutation sweep at `1d7b5d7` ran 1,184 mutants: 1,149 killed, 2 survive
  (601, 751), 33 retired.
- **2026-12-05** — Merged the review fixes (`01e9511`): the physics clock modulo one day (RGXT), GOCART aerosols
  with `convection_permitting` and on 4 ranks (RGCPTHAG, RGTHAGP4), only 2 and 4 MPI ranks accepted, output files
  that exist are left as MPAS leaves them, and refusals of branches no reference reaches. Merged the mutation
  sweep's stronger tests (`0e607e8`).
- **2026-12-04** — Added the PBL and surface-layer pairs no suite runs (RGCPYSU, RGCPYSO, RGMYNN; `5c523c2`), one
  scheme off with either suite and MYNN closure 2.0 (RGX*, RGCPX*, RGMY2; `c6dfb3c`), and the refusal audit of
  the configuration checks (`e32e86b`). MPI ranks that share one GPU now keep to their share of its memory
  (`f121d44`): at `72b3a1f`, all 68 MPI with CUDA tests passed on one A100-SXM4-40GB, the 4-rank RG runs included.
- **2026-12-03** — Added the NOAA-GSL UGWP drag (RGUGWP, RGNGW; `4a52779`), urban physics with Noah-MP (RGURB;
  `72a3e52`), the single scheme changes of `convection_permitting` (`cdee9ec`) and GOCART-initialised aerosols
  (RGTHAG; `823d9cd`). At `1d7b5d7`, the full A100 GPU suite passed 2,435 one-rank GPU tests.
- **2026-12-02** — Added MPI with CUDA (`cppmpas_mpi_gpu`, `8dea7ea`) and the Noah-MP options (RGNMA ... RGNMH;
  `834d05a`).

## Before 1.0

- **2026-12-02** — Added MPI runs on the CPU (`cppmpas_mpi`, `2cf85f6`): MW, JW, SC, RG and its physics
  configurations, RGCP and the limited-area cases on 2 or 4 ranks. Added the clock (`bee16d0`), soundings
  (`38fb7d4`), CAM radiation (`364ef59`, `a9ea0e9`), the ocean mixed layer (`5b5beb1`), IAU (`11b1efd`),
  limited-area `convection_permitting` (`6f18445`), the LES models (`3f7f817`), the small physics options
  (`233aba8`), the MYNN options (`4df6917`) and aerosol-aware Thompson with `convection_permitting` (`4fa2570`).
  At `b4a43b8`, the full A100 GPU suite passed 2,309 GPU tests and the CPU workflow passed 4,099 CPU tests.
  [Verification results](docs/VERIFICATION.md)
- **2026-12-01** — Added the `convection_permitting` restart (`a1f78d6`), effective radii (`5eb0d4e`,
  `30b3df7`), the override sets with `convection_permitting` (`b774394`) and the limited-area restart
  (`e603b27`).
- **2026-11-30** — Added the original Tiedtke convection, Thompson cloud fraction, original MM5 surface
  layer and aerosol-aware Thompson. The full A100 GPU suite passed at `6fb43ae`, including RGTHA.
  [Verification results](docs/VERIFICATION.md)
- **2026-11-29** — Verified the convection-permitting suite on CUDA (`f28a2ac`) and the larger-mesh cases
  on an A100 (`3915231`). Added limited-area boundaries (`651493c`), surface updates (`62df379`),
  Kain–Fritsch (`f86fa3f`) and Noah-MP (`ab2cbde`).
- **2026-11-28** — Verified real-data restarts with mesoscale physics (`b77ee29`, `8fb35ef`).
  Added GitHub CPU CI using the pinned reference environment (`a76e60a`).
- **2026-11-27** — Verified RG24 forecast streams on CUDA, including device radiation
  (`ae8f129`, `47961a2`).
- **2026-11-26** — Verified initialization and the FP64 dynamical core on the mountain wave,
  baroclinic wave and supercell cases (`4ab6e17`, `fe48279`, `c69df36`, `892e48b`).
