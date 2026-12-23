# Changelog

The dates below are release or milestone dates.

## 1.2.2 (2026-12-24)

Release commit: the one tagged `v1.2.2`. 1.2.2 refuses five settings that 1.2.0 and 1.2.1 accepted although no MPAS run covers
them. The first two concern the most users: **physics with a number of vertical levels other than 55 (Kessler: 40), and physics
with a model top other than 30 km (Kessler: 20 km).** The results of these settings were never compared with MPAS. We do not know
of any wrong result, but nothing shows that they are right. 1.2.2 stops with an error message that names the setting. No reference
case uses one of them, and no numerical code changed.

If you ran one of these settings with 1.2.1 or an earlier version, treat the result (for the output fields, only those fields) as
unverified.

- **A physics suite with a number of vertical levels (`nVertLevels`) other than 55, or Kessler with one other than 40.** If you ran
  physics with another number of levels, the result was never compared with MPAS. Every reference with
  `mesoscale_reference` or `convection_permitting` has 55 levels, every one with Kessler 40. The FP64 build accepted 4 to 100
  levels with both suites as they come (up to 128 with some other schemes and with Kessler) in 1.2.1, earlier versions accepted other
  counts too, and no document said so (only `config_microp_scheme = 'off'` already required 55). The FP32 builds of 1.2.0 and 1.2.1
  refused other counts, 1.1.0's only with a physics suite, not with Kessler. The dynamics without physics stays free: its references
  have 26 levels (JW) and 70 (MW). Comparisons with MPAS at other level counts are being made for a later version.
- **A physics suite with a model top (`zgrid` at the highest interface) other than 30 km, or Kessler with one other than 20 km**,
  by more than 1 m. 30 km is the default of MPAS's `init_atmosphere` (`config_ztop = 30000`) and the top of every reference with a
  physics suite, 20 km the top of every reference with Kessler (the supercell); both builds accepted other tops, and no document said
  so. With a suite the top changes the number of layers RRTMG's longwave radiation adds above the model (2 or 3 at 30 km). The dynamics
  without physics is not concerned.
- **Kain-Fritsch on cells below 240 km** (`config_convection_scheme = 'cu_kain_fritsch'`; the cell size is
  `config_len_disp / meshDensity**0.25`). 1.2.0 and 1.2.1 accepted it above 5 km, x1.40962 (120 km) included, and
  earlier versions at any cell size. Its references (RGKF, RGKFP4, RGKFSND and RGCPKF) have cells of 240 km. The scheme's
  closure time, the cell size divided by the wind, is cut to 1800-3600 s: at 240 km it is 3600 s in ordinary winds, on finer
  meshes it takes values, and a branch of the feedback, that no reference has compared.
- **`rublten_Edge` and `rucuten_Edge` written on a limited-area mesh.** These are the wind tendencies on edges from the
  boundary layer and from the convection, in a custom output stream or `--write-fields`. No limited-area reference writes
  them; at the outer edges they average with a cell outside the mesh. The forecast itself is not affected.
  1.2.1 named this gap; 1.2.2 refuses the output.
- **Several ranks: output fields that no reference on several ranks writes.** `kzh`, `kzm` and `kzq` with the MYNN boundary layer,
  `taod5502d` and `taod5503d` with `mp_thompson_aerosols`, `rre_cloud`, `rre_ice` and `rre_snow` with `config_microp_re`,
  `m_hybi` and `m_ps` with the CAM radiation. The forecast itself is not affected.

- **One refusal says what it means.** Lateral boundaries on a mesh with a `meshDensity` other than 1 and
  `config_h_ScaleWithMesh = false` were refused before too, in FP64 by the check of the dynamics options as a whole set; the
  message now names the setting.
- **Verified on the CPU.** The release commit's own full CPU workflow is linked in the release notes.
  [Verification of 1.2.2](docs/VERIFICATION.md#122-release)
- **CUDA.** The device code is 1.2.1's: compiled with nvcc 12.4 for `sm_75`, the device code of the one-rank FP64 and FP32 GPU
  programs of 1.2.1 and 1.2.2 holds the same machine instructions. No GPU test was repeated;
  [1.2.1's GPU results](docs/VERIFICATION.md#cuda-for-the-121-release) stand for the device code.
- **Mutation tests.** CPU mutants 1551-1559, one or two for each changed check: the listed tests
  failed for each. [What each run showed](docs/VERIFICATION.md#122-release)
- **Known gap named.** Thompson's collection-efficiency tables can be read out of bounds, as in MPAS
  ([known gaps](docs/VERIFICATION.md#known-gaps)).
- **1.2.1's entry corrected.** The entry below, the verification page, the status page and the README said some things about
  1.2.1 wrongly or too broadly; 1.2.1's code is as it was. Corrected: which GPU tests were repeated after YSU's
  change (not all of YSU's cases), which output streams and table values 1.2.1 refuses, RGCPOFF's five switches (all five
  together are accepted), RGOV's whole set at another `config_dt` or on a variable-resolution mesh (newly refused in 1.2.1, not
  still), the inputs of `nanpoints_mynn` (finite values and NaN, no signed zeros), and that the new cases are verified on
  x1.10242 only but accepted on other quasi-uniform meshes too.
- **A push to `main`** now starts a check of selected tests, named so. The full suite has more jobs than GitHub takes in one
  run, so the run a push started before could not begin its tests and showed as failed. The full suite of a release runs in
  parts ([CONTRIBUTING.md](CONTRIBUTING.md#maintainer-ci)).

## 1.2.1 (2026-12-23)

Archived as [10.5281/zenodo.25554967](https://doi.org/10.5281/zenodo.25554967).
Release commit: the one tagged `v1.2.1`. 1.2.1 adds to 1.2.0 (`475d0ff9`, archived as
[10.5281/zenodo.25444421](https://doi.org/10.5281/zenodo.25444421)) the parts of three option sets, each verified
alone on one rank, stricter input reading and a few review fixes. [Verification of 1.2.1](docs/VERIFICATION.md#121-release)

Limits, before the features: the new cases are verified on one rank and on x1.10242 only, and accepted on one rank
only. The full GPU suite was not repeated for
1.2.1: one A100 session ran the new cases and the tests of the device code that changed.

- **CPU.** The full CPU workflow passed at `7b658117`: 7,175/7,175 CPU tests (3,388 short,
  3,787 long; runs 50884599422, 50884626168, 50884652136). After it, two host loops were rewritten
  for CUDA 12's nvcc (no change in behaviour); the other commits change only tests, version metadata and
  documents. The release commit's own full CPU workflow is linked in the release notes.
- **CUDA.** On a Colab A100 (`sm_80`) at `7b658117`, 1,640 FP64 and 429 FP32 GPU tests passed, none failed: the new cases,
  the refusals, RGSST's streams, the MYNN sets (RGMY*) and `convection_permitting` cases (RGCP*) for MYNN's changed device
  code (`src/physics/bl_mynn.hpp`), and for YSU's (`src/physics/bl_ysu.hpp`) RG and the new cases, among them RGOSYSU, which
  runs the changed top-down mixing. One RG test was left out of the batches and passed separately. **Not repeated on a GPU
  after YSU's change:** its other cases (RGOFF, RG24, RGR, RG120, RGV48, RGL, RGP2, RGP4 and the single changes of
  `mesoscale_reference`), the delayed-launch and column-budget runs, and `sm_120`. The change replaces two clamps by error
  stops; the finite path is the same code. 22 GPU mutants were killed. [CUDA for 1.2.1](docs/VERIFICATION.md#cuda-for-the-121-release)
- **RGOV's physics cadences one part at a time.** New references RGCD* / RGCPCD* (both suites, FP64 and FP32; the
  Intel and AMD runs of each of the 16 archives identical by refcompare) verify five parts of RGOV's set alone at
  RGOV's values: the LW interval `01:00:00` (RGCDLW), both radiation intervals (RGCDRAD),
  `config_conv_interval = '00:30:00'` (RGCDCU), `config_pbl_interval = '00:24:00'` (RGCDPBL) and
  `config_bucket_update = '00:50:00'` with RGOV's bucket sizes (RGCDBS), each with its 24 h forecast and its restart
  run from 12:00. These are accepted on one rank at `config_dt = 720` on a quasi-uniform mesh. RGOV's whole set is now
  accepted only at RGOV's own values (in 1.2.0 any value of the five intervals was accepted when all five changed).
  Still refused: the SW interval alone (MPAS 8.4.2 itself stops at the first LW step without an SW step), the bucket
  alarm with the Registry bucket sizes (RGCDBK, RGCPCDBK: no bucket fills in their runs, so they do not verify the
  alarm), two parts together, the parts on several ranks, and a part at another `config_dt` or on a
  variable-resolution mesh. Newly refused: RGOV's whole set at another `config_dt` or on a variable-resolution mesh (1.2.0
  accepted both).
- **RGOFF's switches one at a time.** New references RGOS* / RGCPOS* (both suites, FP64 and FP32; the 12 Intel / AMD
  pairs identical by refcompare) verify each of RGOFF's switches alone, the others at the suite's schemes and
  Registry defaults: the convection off, the gravity-wave drag off, the cloud fraction off (`cld_incidence`),
  `config_sfc_albedo = false`, `config_sfc_snowalbedo = false` and (with `mesoscale_reference`)
  `config_ysu_pblmix = true`: 11 configurations, each with its 24 h forecast and its restart run from 12:00. These are
  accepted on one rank. Two to five of RGOFF's six switches together (with `convection_permitting`, two to four of RGCPOFF's
  five) and a single switch on several ranks stay refused.
- **RGSST's surface updates one or two at a time.** New references RGSU* / RGCPSU* (both suites, FP64 and FP32)
  verify any one or two of `config_sst_update`, `config_sstdiurn_update` and `config_deepsoiltemp_update` with the
  others false: RGSUS, RGSUD, RGSUT, RGSUSD, RGSUST, RGSUDT and their `convection_permitting` twins, 12
  configurations, each with the 48 h forecast and the restart run from 24:00. These are accepted on one rank (only
  all three were before). Intel and AMD runs: the 12 FP32 pairs identical; of the 12 FP64 pairs, 10 identical and
  2 (rgsut, rgcpsut) identical in their NetCDF files, with one recipe file present only in the AMD package. On several
  ranks only all three stay accepted (RGSSTP4, RGCPSSTP4); a part with another override set, or in the December 14 ..
  January 17 window, stays refused.
- **Inputs read as MPAS reads them, or refused before the run.**
  - Matched: list-directed reals in `OZONE_*.TBL` and `NoahmpTable.TBL` (exponent letters `e`, `d`, `q` and a bare
    sign, `r*c` repeats, read in the C locale); `NoahmpTable.TBL` read as gfortran reads a namelist group (null
    values, a later assignment overriding an earlier one, several assignments on a record, a name after values or
    split from its `=`, `r*` before a quoted value, `=` inside quotes; `NROOT` truncated as MPAS does); trailing
    blanks of character namelist values; MPAS's filename templates (`mpas_expand_string`), absolute input file
    names and XML entities in stream attributes; blanks and `+` in time-interval parts; trailing blanks of stream
    package names. The physics intervals use the streams' interval reader.
  - Refused: a scheduled output stream whose own `packages` are all inactive, if it is `diagnostics` or `restart` or lists
    an active field that MPAS's diagnostics query; an output `filename_template` that is absolute or names no file, and a
    `$` token where one file is read; XML character references above 2^31 - 1; inputs that differ between ranks (namelist, partition, streams, sounding locations, table
    directories), with the namelist compared before any file is read; CAM ozone pressures out of order; a
    fractional second in an `lbc_in` `xtime`; an interval such as `'10:00:'`, more than one `_`, a `-` in the day
    part or a part above 9 digits; in `OZONE_*.TBL` and `NoahmpTable.TBL` NaN, infinite or overflowing values and `\v` /
    `\f`; in `NoahmpTable.TBL` also doubled quotes, a quoted value for a REAL or INTEGER key, a real value for an INTEGER key,
    INTEGER overflow, subscripted names and a second group of the same name; an FP32 build given the FP64 RRTMG
    LW or SW table images.
  - Column heights where MPAS reads outside its arrays: New Tiedtke with a lowest layer of 300 m or more,
    Kain-Fritsch with one of 250 m or more, YSU with interface `nVertLevels-2` at most 500 m above the ground.
  - The fine-grid margins of New Tiedtke (15 km), the surface layers (5 km) and MYNN (12 km) are `1e-6` (they were
    `1e-9`, below one float step at 15 km).
  - FP32: a spherical cell with 4 edges is refused (5, 6 and 7 are accepted: the references run cells of those
    degrees).
  - A restart with `mp_thompson_aerosols` from a checkpoint of a GOCART cold start is refused where the cold start
    is (FP32 on one rank; the GPU build with `convection_permitting`): the restart compares the checkpoint's
    `nwfa2d` with MPAS's aerosol profile (bounds 1/2 .. 2).
  - The FP32 radiation dump (`CPPMPAS_RADIATION_DUMP`) writes its pressure, temperature and moisture arrays widened
    to 8-byte doubles like its other real records. Before, FP32 wrote 8 bytes for each 4-byte value and so read
    past the end of these arrays.
- **Review fixes.** RGCDBK and RGCPCDBK are refused (above). `config_ysu_pblmix = true` with lateral boundaries is
  refused. YSU's top-down mixing stops with an error where MPAS reads below or above its column (`bl_ysu.F90:765`,
  `:851-852`; it was clamped). An explicit `config_radt_cld_scheme = 'cld_incidence'` is kept as written, as MPAS
  keeps it.
- **MYNN with NaN.** More of MYNN's operations take the operand order of MPAS's compiled code (read from the
  reference objects): the packed and the scalar copies of the diffusion bounds, the interior `a(k)` terms as `Q - P`,
  `MIN(sqw2, qsat)`, the cloud PDF's `sgm` clamps, `DMP_mf`'s `maxwidth` clamps, `mym_length`'s mass-flux `MAX`, the
  NaN-skipping `MAXVAL`, and the product and sum chains of `tridiag2` and `thl`'s `d(1)`. Finite results are
  unchanged. `nanpoints_mynn` compares MPAS's own routines (from the reference objects) with the port on finite and signed NaN
  inputs, 3,477 output lines in each of FP64 and FP32 (`mynn_column`, `fp32_mynn_column`).
- **MPI.** The MPI executables write a rank's `ERROR` line in one write, so another rank's log lines can no longer
  split it (seen in `mpi_err_streams_dycore`).
- **Tests.** The Thompson column harness forces 0.005 kg/kg of cloud water (0.08 put the drop diameter outside
  MPAS's collection-efficiency tables, where MPAS's own result is undefined). New GPU test
  `gpu_err_RGCPTHAG_restart` and GPU mutants 113-115.
- **Mutation tests.** CPU mutants 1441-1550 are new; 109 of the 110 are killed on GitHub at the commits listed in
  [the verification](docs/VERIFICATION.md#mutation-tests-for-the-121-release), and 1445 is stale.
- **References.** The [reference index](docs/REFERENCES.md) adds 52 archives (26 FP64, 26 FP32).

## 1.2.0 (2026-12-20)

Archived as [10.5281/zenodo.25444421](https://doi.org/10.5281/zenodo.25444421). The v1.2.0 tag adds FP32 MPI and variable-resolution cases, year-end comparisons and selected startup checks.

- **CPU.** At `0f8ff008`, all [5,661 CPU tests](docs/VERIFICATION.md#cpu-for-the-120-release) passed
  (3,203 short and 2,458 long).
- **CUDA.** The [full GPU suite](docs/VERIFICATION.md#cuda-for-the-120-release) passed at `4bcb73ab` on a
  Colab A100 (`sm_80`), including 86/86 year-end tests and 456/456 FP32 tests plus 65/65 FP32 MPI tests.
  Of 102 FP64 mutants, 100 were killed, one was equivalent and one failed to build as expected.
  All 10 applicable FP32 mutants were killed. The later FP32 host checks for edge counts and minimum
  spacing at `0f8ff008` were tested on CPU alone.
- **Limits.** The [known gaps](docs/VERIFICATION.md#known-gaps) include untested combinations, the FP64
  small-mesh case on one rank, zero-step IAU and variable-resolution restarts.
- **FP32 on several ranks.** `cppmpas_fp32_mpi` (CMake `CPPMPAS_FP32` with `CPPMPAS_MPI`) and, on CUDA,
  `cppmpas_fp32_mpi_gpu` support MPI. CPU tests compare with MPAS single on the same partition.
  Each rank's owned-cell count determines the scalar remainder of four-lane loops. See [MPI cases and the
  shared-GPU subset](docs/FP32_PLAN.md#several-ranks).
- **FP32 on the variable-resolution mesh.** `cppmpas_fp32` runs x5.30210 with `mesoscale_reference` on one rank,
  bit-identical to the single-precision references RGV48 and RGV48L. Two lane rules read from the single
  executable include the mesh scaling's four-lane `powf` and CAM's pressure logarithms grouped by four
  columns. [FP32 checks and gaps](docs/VERIFICATION.md#fp32) cover one-rank GOCART cold starts,
  spherical edge counts, float spacing and range, and restart precision. See the [lane evidence](docs/FP32_PLAN.md).
- **Year end.** FP64 comparisons include crossings into 2025 and a January overlap case.
  FP32 comparisons cover the five crossings. The calendar checks include a restriction from February 16
  in a common year following a leap year in the same run. See [dates, restarts and mutation evidence](docs/VERIFICATION.md#the-year-end).
- **Input checks.** New checks cover selected field requests, missing inputs, planar meshes with physics,
  scheme-specific spacing and level limits, and RGCPTHAG cold starts on GPU. MYNN and inverted-pressure
  checks depend on runtime state. See [refusals added in 1.2](docs/VERIFICATION.md#refusals-added-in-12).
- **Output fields.** Custom writes use the [pool field allow-list](docs/VERIFICATION.md#known-gaps).
  At Noah-MP cold start, missing `soilcomp` and `soilcl1-4` default to zero when the required dimensions
  are present. See [field attributes](docs/VERIFICATION.md#field-attributes).
- **MYNN with NaN and signed zeros.** MYNN's `min` / `max` and negations take the operand order of MPAS's compiled
  code, read from the reference objects, so a NaN or a signed zero decides as in MPAS in more places; finite results
  are unchanged. Column tests inject NaN and -0.0. [Known gaps](docs/VERIFICATION.md#known-gaps)
- **GPU.** `fmax0_src` and the 1 km reflectivity maximum use the order-preserving selection on the device (no result
  differed before), and `gpu_no_fp_minmax` / `gpu_no_fp_minmax_fp32` also scan the MPI with CUDA executables.
- **Build checks.** Configure checks flag values against cache and initialization values.
  A separate [source scan](docs/VERIFICATION.md#refusals-added-in-12) looks for writes.
- **Mutation tests.** See [1.2 additions, stale fragments and GPU scan results](docs/VERIFICATION.md#mutation-tests-for-the-120-release).
- **References.** The [reference index](docs/REFERENCES.md) adds 44 archives. Six are FP64 year-end
  archives. FP32 adds two variable-resolution, 31 MPI and five year-end archives.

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
