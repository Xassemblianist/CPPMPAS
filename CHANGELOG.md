# Changelog

The dates below are milestone commit dates.

## 1.2.0 (TODO(release): date)

Candidate `4c9682d6` (TODO(release): the release commit). 1.2.0 adds to 1.1.0 the FP32 build on 2 and 4 MPI ranks
and on the variable-resolution mesh, the year end for the configurations of the year-end references, and refusals
before the run of every configuration a review of 1.1.0 found accepted without a reference. Every compared output
equals its MPAS reference at tolerance 0, in FP64 and in FP32 separately. [Verification results](docs/VERIFICATION.md#120-candidate)

Limits, before the features: the GPU suite of the year-end work has not finished (TODO(release)); the 1.2 GPU runs
used `sm_80` and `sm_120` only, the FP64 suite in full on `sm_80`. Mutants 0-1311 were not swept again, and 28 CPU
mutant fragments are stale. Across December 14 .. January 17 only the year-end configurations run. A custom stream
may still write 65 pool fields of 1.1.0 that no reference stream compares. A few accepted paths stay open (a time
step larger than an alarm interval, the IAU with `nsteps_iau = 0`, physics on one rank of fewer than 18 cells, a
restart on the variable-resolution mesh). [Known gaps](docs/VERIFICATION.md#known-gaps)

- **Release proof.** The full CPU workflow passed every CPU test, FP64 and FP32, at `982757b7`; at `4c9682d6`, which
  adds FP32 host refusals, the refusal and unit tests passed (TODO(release): its full CPU workflow). The full GPU
  suite passed at `eeab4b21` on one A100 (`sm_80`), FP64 and FP32, the MPI with CUDA runs of both precisions
  included; on an RTX PRO 6000 Blackwell (`sm_120`) every FP32 GPU test and the FP64 MYNN and RGCP GPU tests passed
  too. Counts and runs: [CPU](docs/VERIFICATION.md#cpu-at-the-120-candidate),
  [CUDA](docs/VERIFICATION.md#cuda-at-the-120-candidate).
- **FP32 on several ranks.** `cppmpas_fp32_mpi` (CMake `CPPMPAS_FP32` with `CPPMPAS_MPI`) and, on CUDA,
  `cppmpas_fp32_mpi_gpu` run the 2- and 4-rank cases of MPAS `PRECISION=single`'s own N-rank references
  (`mpas842-sgl-*p2` / `*p4`), bit-identical; on the GPU, with all ranks on one GPU, the cases of the MPI with CUDA
  scope (MW, JW, SC, RG, RG24, RGR24, RGCP). MPAS single's
  N-rank results differ from its one-rank results where a rank's owned cells end in a different 4-lane tail; the
  port follows each rank's tail and accepts a physics suite only with the tails, rank counts and level count the
  references run, and Kessler only with SC's tail and level count. CMake no longer refuses an FP32 MPI build.
  [Cases](docs/FP32_PLAN.md#several-ranks)
- **FP32 on the variable-resolution mesh.** `cppmpas_fp32` runs x5.30210 with `mesoscale_reference` on one rank,
  bit-identical to the single-precision references RGV48 and RGV48L. Two lane rules read from the single
  executable: the mesh scaling's 4-lane `powf` with a scalar tail of nCells % 4 cells, and CAM's pressure logs in
  four lanes. FP64 is unchanged. The FP32 build refuses the GOCART aerosols on one rank (verified on 4), a spherical
  cell with fewer than 4 or more than 7 edges, a `config_len_disp` beyond the float range and a restart from an FP64
  checkpoint, and its fine-grid thresholds take the drivers' own float cell spacing.
  [Refused in FP32](docs/VERIFICATION.md#fp32)
- **The year end.** The year-end references (RG's analysis staged at 2024-12-30, across the end of the leap year
  2024, each with a restart run across the year end; FP64 and FP32) verify RGYE, RGCPYE, RGCPNMPYE, RGCAMYE (the CAM
  radiation, also past one day) and RGSSTYE (the SST and deep-soil updates and the deep-soil end of the year), and
  RGOVLELYE (FP64) the latitude-varying decorrelation length on January 1. 1.1.0 accepted physics dates across the
  year end without a reference; 1.2 accepts December 14 .. January 17 for these configurations only, and refuses
  further dates no reference runs (a year divisible by 100, a common year from February 16 after a leap year, and
  others).
  [The year end](docs/VERIFICATION.md#the-year-end)
- **Refusals.** The configurations a review of 1.1.0 found accepted without a reference, and the stops the drivers
  met after step 0 had been written, are refused before the run writes anything: custom output fields no reference
  compares, a planar mesh with physics, fine grids below the schemes' thresholds, Thompson's microphysics top below
  the model top, another land-use dataset, the level counts at which a driver stops, inputs and restart files
  without a field the run reads, and others; the GPU build refuses RGCPTHAG. MYNN's surface-layer lookup and
  `topdown_cloudrad` stop a run where MPAS's own result is undefined. No computed value of a verified case changes.
  [Refusals added in 1.2](docs/VERIFICATION.md#refusals-added-in-12)
- **Output fields.** The pool fields a run writes outside MPAS's default streams are those its physics ports
  allocate before the run, within the list 1.1.0 wrote; `tend_u_phys`, `dtheta_dt_mp` and the non-stationary drag's
  `LATS`, `DAYS`, `ABSMF` are refused before the run instead of failing during it. A Noah-MP cold start whose init
  file lacks `soilcomp` / `soilcl1-4` writes them at the Registry default 0, as MPAS does. Field attributes follow
  the Registry's list with the file's values. [Field attributes](docs/VERIFICATION.md#field-attributes)
- **MYNN with NaN and signed zeros.** MYNN's `min` / `max` and negations take the operand order of MPAS's compiled
  code, read from the reference objects, so a NaN or a signed zero decides as in MPAS in more places; finite results
  are unchanged. Column tests inject NaN and -0.0. [Known gaps](docs/VERIFICATION.md#known-gaps)
- **GPU.** `fmax0_src` and the 1 km reflectivity maximum use the order-preserving selection on the device (no result
  differed before), and `gpu_no_fp_minmax` / `gpu_no_fp_minmax_fp32` also scan the MPI with CUDA executables.
- **Build checks.** A CMake file that writes or forces a compiler or linker flag variable is refused at configure
  time (`unit_cmake_flag_vars`, `cmake_flag_vars_shadow`).
- **Mutation tests.** CPU mutants 1312-1436 were added for 1.2, each, but the retired, killed in its own GitHub run
  when added or renumbered; `tests/mutation_check.py` names stale fragments in a `STALE` table. GPU mutants 105-112 were added;
  112 is equivalent on the toolchains run. [Mutation tests](docs/VERIFICATION.md#mutation-tests-at-the-120-candidate)
- **References.** 44 reference archives were added: 6 FP64 (the year end) and 38 single precision (RGV48, RGV48L,
  31 N-rank runs, 5 year-end runs). [Reference releases](docs/REFERENCES.md)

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
