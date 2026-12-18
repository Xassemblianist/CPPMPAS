# Verification

This page records the verification of the [1.2.0 candidate](#120-candidate) and of 1.1.0. The sections from
[CPU](#cpu) to [Speed](#speed) are 1.1.0's: its verified code is `058745a`, and 1.1.0 (`0616516`)
differs from `058745a` in the documents, `CONSTITUTION.md`, the version number, `tests/` and `ci/`; `src/` is the
same. Their results are for `058745a`, in FP64 and in FP32, unless a row names another commit; the [FP32](#fp32)
section marks what 1.2 adds. The results of the FP64 1.0 release (`01e9511`) are under
[Earlier GPU runs](#earlier-gpu-runs). The [known gaps](#known-gaps) describe the 1.2.0 candidate.

## The claim

The claim is a verification method: for every verified configuration, the output has **no unexplained bit of
difference from a pinned MPAS executable**. Comparisons use tolerance 0, and `-0.0` differs from `+0.0`.

| Part of the reference | Value |
| --- | --- |
| Source | MPAS-Atmosphere v8.4.2 |
| FP64 build | MPAS's own `gfortran` Makefile target with `PRECISION=double` (`-O3 -fdefault-real-8 -fdefault-double-8`) |
| FP32 build | The same target with `PRECISION=single` (MPAS's default precision) |
| Compiler and system | gfortran 14.2, Debian 13, glibc 2.41 |
| Ranks | One, except the `*p2` / `*p4` references (FP64; since 1.2 also single precision), which are MPAS's own runs on 2 or 4 ranks |
| Preload | Intel `libmvec`: vector `log` and `log10` in the real-data FP64 references; `ci/mvec_intel_r4` (4-lane `powf`, 2-lane `log` / `log10`, the rsqrtps / rcpps functions) in every FP32 reference |
| Record | Each archive's `provenance.json`; checksums in the [reference index](REFERENCES.md) |

The claim covers these two executables, not every build of the source. Another compiler or other flags change MPAS's
own bits. CPPMPAS builds the two precisions as separate executables: `cppmpas`, `cppmpas_mpi`, `cppmpas_fp32` and
(since 1.2) `cppmpas_fp32_mpi` on the CPU, `cppmpas_gpu`, `cppmpas_mpi_gpu`, `cppmpas_fp32_gpu` and (since 1.2)
`cppmpas_fp32_mpi_gpu` on CUDA. See [FP32](#fp32).

## 1.2.0 candidate

What 1.2.0 changes is in the [changelog](../CHANGELOG.md). This section records what was compared, per commit:
`4c9682d6` is the candidate, `982757b7` its parent (`4c9682d6` adds FP32 host refusals, their tests and mutants, and
no device code), and `eeab4b21` an earlier commit of the same line, before the year-end work and the refusals of
`982757b7`. TODO(release): the release commit, if it is not `4c9682d6`.

### CPU at the 1.2.0 candidate

The full CPU workflow on `982757b7` has a plan of 387 test jobs (run
[49887772539](https://github.com/Xassemblianist/CPPMPAS/actions/runs/49887772539)), more than the 256 GitHub accepts
per run, so it ran as two runs, each planned for its part of the tests:
[49888894125](https://github.com/Xassemblianist/CPPMPAS/actions/runs/49888894125) and
[49888921799](https://github.com/Xassemblianist/CPPMPAS/actions/runs/49888921799). Both passed. No CPU test failed,
was skipped, or did not run.

| CTest label | CPU tests passed | GPU tests skipped (CPU build) |
| --- | ---: | ---: |
| Short suite | 3,196 / 3,196 | 2,272 |
| Long suite | 2,458 / 2,458 | 850 |
| **Total** | **5,654 / 5,654** | **3,122** |

The counts include the FP64 and FP32 tests and the several-rank tests of `cppmpas_mpi` and `cppmpas_fp32_mpi`.

On `4c9682d6` the CPU tests whose names match `^err_fp32_|^unit_|^namelist_|^err_|^init_|^fp32_initdump` passed,
279 of 279 (run [50224803625](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50224803625)), the three new
refusal tests and `fp32_initdump_RGV48_all` among them. TODO(release): the full CPU workflow on `4c9682d6` (runs
50228038283 and 50228053876) had not finished when this page was written.

The suite reads 211 reference archives (125 FP64, 86 single precision), each checked against its SHA-256 before
use. [Data manifest](../ci/data.tsv)

### CUDA at the 1.2.0 candidate

TODO(release): the full GPU suite of `982757b7`'s code (run on `4bcb73ab`, which adds tests and comments to
`982757b7`) had not finished when this page was written. Its counts, the GPU tests of the year-end cases among them,
go here. Until then the GPU results of this line are those of `eeab4b21` below; they do not cover the year-end
configurations, which `eeab4b21` refused.

**`eeab4b21` on `sm_80`.** One NVIDIA A100-SXM4-40GB on Colab, driver 580.82.07, nvcc 13.0.88, both precisions in
one session. The source on the machine was checked against `git archive eeab4b21`, and the FP64 executables were the
same after every mutant batch. No test failed and no bit differed.

| CTest group | GPU tests passed |
| --- | ---: |
| FP64: device and backend checks | 6 / 6 |
| FP64: small-mesh short suite | 1,946 / 1,946 |
| FP64: small-mesh long suite | 452 / 452 |
| FP64: large-mesh forecasts | 10 / 10 |
| FP64: large-mesh comparisons | 89 / 89 |
| **FP64 one-rank total** | **2,503 / 2,503** |
| FP64: delayed-launch sweep (`CPPMPAS_ASYNC_DELAY=20000`) | 1,870 / 1,870 |
| FP64: one-rank runs under `CPPMPAS_COLUMN_BUDGET_MIB=4` (RGCP, RGRE, RGL) | 604 / 604 |
| FP64: MPI with CUDA, 2 and 4 ranks on the one GPU | 70 / 70 |
| FP64: MPI with CUDA, delayed launches | 42 / 42 |
| FP32: one rank | 421 / 421 |
| FP32: MPI with CUDA (`gpu_fp32_mpi_*`), 2 and 4 ranks on the one GPU | 65 / 65 |

The CPU fixtures these groups pull in passed (146 FP64, 76 FP32), and so did the host checks that the CUDA build
adds (`unit_cmake_flag_vars`, its self-test, `cmake_flag_vars_shadow`, `unit_mynn_dst_order` and
`unit_fp32_mynn_dst_order` with their Intel-syntax variants). The FP64 one-rank tests include the GPU twins of the
1.2 refusal and guard tests, `gpu_err_RGCPTHAG`, `gpu_hardening_sfmynn` and `gpu_hardening_mynntd`. The FP32 MPI set
has MW, JW, SC, RG, RG24 and RGR24 on 2 and 4 ranks and RGCP on 4, their steps against the CPU's, RGP4's
column-budget, report and delayed-launch tests and MWP2's delayed-launch test.

**`eeab4b21` on `sm_120`.** One RTX PRO 6000 Blackwell Server Edition (Colab G4), driver 580.82.07, nvcc 13.0.88.
All 486 FP32 GPU tests passed (421 one rank, 65 MPI with CUDA), and the 830 FP64 GPU tests whose names match
`^gpu_.*(RGCP|RGMY|mynn)`. The instruction checks `gpu_no_fp_minmax` and `gpu_no_fp_minmax_fp32` (no FP64 or float
`min` / `max` instruction in the SASS) passed, and so did `gpu_minmax` and `gpu_cmp32_fp32` (the device's
comparisons against the host). No other FP64 GPU test ran on `sm_120` at `eeab4b21`.

None of these runs used an `sm_89` or `sm_75` GPU.

### Mutation tests at the 1.2.0 candidate

[CPU mutants](../tests/mutation_check.py) · [GPU mutants](../tests/gpu_mutation_check.py)

| Set | Mutants | Result | State at `4c9682d6` |
| --- | ---: | --- | --- |
| CPU 1312-1436, added for 1.2 | 125 | Each, but the retired, killed by its target tests in its own GitHub run (one mutated commit per run), when it was added or renumbered | 4 retired, 10 stale (below) |
| CPU 0-1311 | 1,312 | Not swept again since 1.1.0 | 47 retired (1.1.0's 45, 601 and 1228), 18 stale (below) |
| GPU, FP64 build: 0-97, 104-107 | 102 | At `eeab4b21` on `sm_80`: 100 killed; 48 survives and is equivalent; 10 does not build | Every fragment found once |
| GPU, FP32 build: 98-103, 108-111 | 10 | At `eeab4b21` on `sm_80`: 10 killed; 102 also killed on `sm_120` | Every fragment found once |
| GPU 112 (FP32, `sm_120`) | 1 | At `eeab4b21` on `sm_120`: survives and is equivalent | Kept, see [known gaps](#known-gaps) |

- **GPU mutants.** Of the 100 FP64 kills, 83 was killed by `gpu_cam_column` while its other target,
  `gpu_dycore_RGCAM_vs_cpu`, did not run behind its fixture. Mutant 10 sets `CMAKE_CUDA_FLAGS_RELEASE` in
  `CMakeLists.txt`; since 1.2 a CUDA configure refuses that, so the mutated tree does not build (CPU mutant 1356,
  the same edit, is killed by `unit_cmake_flag_vars`).
- **Retired since 1.1.0.** 601 (the writer's copy of the pool fields' attributes is gone; mutant 1339 tests the
  `_FillValue` read), 1228 and 1322 (the refusals of CAM past one day and of December 14 .. January 17, which the
  year-end references replaced), 1405 (unreachable: a year-crossing run with the non-stationary drag is refused
  first), 1416 and 1420 (equivalent: the ozone climatologies' day 365 as day 0 gives the same bits). 51 in all.
- **Stale.** 28 CPU fragments are found 0 times at `4c9682d6`: their statements were rewritten or removed by 1.2
  changes. The `STALE` table of `tests/mutation_check.py` names 15 with the reason and, where one exists, the mutant
  that took the statement over (282, 475, 611, 707, 856, 1312, 1313, 1315, 1345, 1346, 1351, 1352, 1353, 1366, 1373);
  13 are not yet marked (5, 53, 152, 217, 284, 374, 428, 671, 875, 1272, 1273, 1274, 1292). A stale mutant is not
  run until it is retargeted or retired.

### Refusals added in 1.2

1.2 refuses configurations that no reference runs, and stops the drivers met during a run before the run writes
anything. The table lists them for both builds unless a row names one. "Before step 0" means that the refusal comes
before any output file is written; the two MYNN guards come during the run.

| Refused | Why | Tests |
| --- | --- | --- |
| A pool field outside MPAS's default streams (input, restart, output, diagnostics, `diag_ugwp`) in a custom stream or `--write-fields`, unless the run's ports allocate it before the run and it is one of the 65 fields of `kPoolFieldsOutsideDefaultStreams` (`src/io/mpas_reader.cpp`) | MPAS computes the others outside the pools (`mp_top_level`, `tend_u`, `ruAvg`, `cqu`) or no reference stream writes them | `err_write_fields_unheld`, `err_stream_field_unheld`, `err_write_fields_uncompared`; accepted: `write_fields_port_pool` (compared with MPAS's RGMYB history) |
| `tend_u_phys`; `dtheta_dt_mp` | No reference writes `tend_u_phys`; writing `dtheta_dt_mp` makes MPAS run the PV budget, which has no port | `err_write_fields_tend_u_phys`, `err_write_fields_pv_budget` |
| A field with a dimension no written file defines (`LATS`, `DAYS`, `ABSMF` of the non-stationary drag) | The writer has no port of those dimensions | `err_write_fields_ngw_dims` |
| A `persistence="scratch"` variable (`tend_ru_physics`, `tend_rtheta_physics`, `tend_rho_physics`, `tend_uzonal`, `tend_umerid`) | MPAS leaves them out of its streams | `err_write_fields_scratch` |
| A constituent of a `var_array` named alone in a stream (`<var name="qv"/>`), and `<var_array name="aerosols"/>` | MPAS's stream parser rejects the first; no reference stream writes the second | `err_stream_var_constituent`, `err_stream_var_array_aerosols` |
| A stream whose fields all belong to inactive packages; a field named twice; `t_isobaric` / `meanT_500_300` without the field that fills them; `relhum`, `relhum_*hPa` and `refl10cm*` at a `--write-at` step after the start without `--streams`; `--write-at` with `--streams` | The run would stop at the write, MPAS's duplicate-field warning has no port, or no reference writes them (no diagnostics alarm) | `err_streams_package_emptied`, `err_write_fields_twice`, `err_write_fields_t_isobaric`, `err_streams_t_isobaric`, `err_write_fields_l_diags`, `err_write_at_streams` |
| An input without a dimension of an active field of an active input stream; a restart file without a field of the restart stream or without an active scalar constituent; a lateral-boundary file of the run that is missing | MPAS stops on the first; every restart file MPAS writes holds them; the run would fail after step 0 | `err_input_dim_absent`, `err_restart_field_absent`, `err_restart_scalar_absent`, `err_lbc_file_missing` |
| An input whose `xland` is neither 1 nor 2, or whose `ivgtyp` lies outside the vegetation table on Noah's land cells; with `config_sst_update`, a missing 'surface' file, record or field anywhere in the run; `nMonths` other than 12 | The drivers would stop or read outside a table after step 0 | `err_input_xland_absent`, `err_input_ivgtyp_absent`, `err_surface_file_missing`, `err_nmonths_not_12` |
| A field attribute the writer cannot represent: a number for a text attribute, text with a NUL or of more than 512 characters, a `_FillValue` that is not one real or integer | See [field attributes](#field-attributes) | `err_field_atts_numeric`, `err_field_atts_numeric_later` |
| A level count at which a scheme's driver stops (the bounds in `src/physics/mpas_atmphys_levels.cpp`: RRTMG above 127 levels or 128 longwave layers from the initial model-top pressure, `cu_tiedtke` below 12, ...); Kessler above 128 levels; more than 64 ozone levels or unordered `OZONE_PLEV.TBL` pressures; the CAM radiation in a year outside 1869 .. 2100 | Checked by the drivers at the first physics step in MPAS | `err_rrtmg_lw_layers`, `err_tiedtke_levels`, `unit_physics_levels`, `unit_microphysics`, `err_ozone_plev_unordered`, `err_cam_year` |
| A physics suite on a planar mesh | Every physics reference runs on a sphere | `err_planar_physics` |
| `meshDensity` that is not positive and finite; the mesh scaling of a variable-resolution mesh without a physics suite or with the lateral boundaries | No reference runs them | `err_mesh_density_zero`, `err_varres_scaled_no_physics`, `err_varres_scaled_lbcs` |
| Cells finer than the surface layers' 5 km, Grell-Freitas's 6.1 km, MYNN's 12 km or UGWP's 13 km thresholds | The fine-grid branches have no reference | `err_fine_dx_5000`, `err_fine_dx_6000`, `err_fine_dx_10000`, `err_ugwp_fine_dx` |
| Thompson with the microphysics top below the model top | No Thompson reference runs it | `err_thompson_mp_top` |
| `bdyMaskCell` outside 0 .. 7 (when the file is read) | Out of the mask's range | `err_bdymask_range` |
| A land-use dataset other than `MODIFIED_IGBP_MODIS_NOAH` (a blank `mminlu`, which means USGS, included) | No reference runs another table | `err_mminlu_usgs` |
| Physics on several ranks with fewer than 18 owned cells on a rank | No reference runs a rank that small | `mpi_err_tiny_rank` |
| A non-stationary drag date outside `DAYS(1)` .. `DAYS(ndays)` of its table (the last day itself included) | MPAS divides 0 by 0 before the first day and leaves an index undefined after the last | `err_ngw_days`, `err_ngw_days_after`, `err_ngw_days_last` |
| The dates of [the year end](#the-year-end) | No reference runs them | listed there |
| GPU build: the GOCART aerosols with `convection_permitting` (RGCPTHAG, cold start) | No GPU run of RGCPTHAG | `gpu_err_RGCPTHAG` |
| FP32 build: the configurations of [Refused in FP32](#fp32) marked "since 1.2" | No single-precision reference runs them | listed there |
| At configure time, a CMake file that writes or forces a compiler or linker flag variable | Such a write can override the strict floating-point flags | `unit_cmake_flag_vars`, `cmake_flag_vars_shadow`, `err_cmake_flag_vars_force` |
| During the run: MYNN's surface-layer lookup with `s = ±100 z/L` NaN or not strictly between -2147483648 and 2147483647 | `int()` of such a value is undefined, and the CPU and the GPU convert it differently | `hardening_sfmynn`, `gpu_hardening_sfmynn` |
| During the run: MYNN's `topdown_cloudrad` with `kpbl + 3 > kte`, or `kpbl + 4 > kte` with a cloud | The scheme would read past the model top | `hardening_mynntd`, `gpu_hardening_mynntd` |

No computed value of a verified case changes with these refusals.

### The year end

The physics reads the date in branches that wrap at the end of the year: the monthly climatologies' interpolation
between December and January (`monthly_interp_to_date`), the RRTMG and CAM ozone and the CAM aerosol climatologies'
year wrap and leap day, CAM's CO2 of the next year, Noah-MP's year length and phenology months, the landuse season
and the deep-soil temperature's end of the year. The climatologies' December-January branches lie inside
December 14 .. January 17; the other date branches are checked one by one (below).

Before step 0, a physics run takes its start and then one time a day up to the start of its last step, and the
date checks below apply at each of these times (both builds; a run without a physics suite is not checked):

- **December 14 .. January 17** is accepted for the five configurations of the year-end references RGYE
  (`mesoscale_reference`), RGCPYE (`convection_permitting`), RGCPNMPYE (with Noah-MP's defaults), RGCAMYE (the CAM
  radiation) and RGSSTYE (the SST, diurnal SST and deep-soil updates), each with every other option at its value in
  those references, on one rank without the lateral boundaries, and their restarts; and in January for RGOVLELYE
  (the `exponential` overlap with the latitude-varying decorrelation length, FP64; the FP32 build refuses that
  option). Every other configuration is refused there (`err_year_end_ngw`; `physics_year_end_last_step` runs a
  configuration outside that set whose one step starts on December 13 and ends on December 14 00:00).
- **Refused on any date:** a year divisible by 100; February 16 or later of a common year after a leap year in the
  same run (MPAS's `get_julgmt` keeps the leap February); Noah-MP with `dveg` 1, 3 or 4 from June 16 to July 17 (the
  southern phenology's wrap); the latitude-varying decorrelation length with another overlap than `exponential` on
  days 1 .. 181; CAM past one day with a `config_dt` that is not whole minutes; the deep-soil end of a common year, or
  of any year before an end of a day since a cold start or a checkpoint with `ndays_accum = 0` (0 / 0 in MPAS)
  (`err_physics_century`, `err_physics_leap_feb`, `err_noahmp_june`, `err_dcorrlen_january`, `err_cam_past_day_dt`,
  `err_deepsoil_common_year`, `err_deepsoil_year_end`, `err_deepsoil_restart_zero`).

The year-end references start from RG's analysis staged at 2024-12-30 00 UTC (RGOVLELYE at 2025-01-01) and run
across the end of the leap year 2024 into 2025: steps 0-10, a 49 h forecast and a restart run across the year end
(RGSSTYE with `config_dt = 595` s, which reaches the deep-soil end of the year; RGOVLELYE steps and 6 h). Each has
an FP64 and a single-precision reference (RGOVLELYE: FP64), and an AMD run identical to the Intel one
([reference index](REFERENCES.md)). Every year-end comparison matched at tolerance 0 at its first run. A 'surface' stream whose interval is
not a multiple of `config_dt` is accepted since 1.2 (RGSSTYE). The accepted year-end configurations are not tied to
the years or the mesh of the references ([known gaps](#known-gaps)).

### Field attributes

Every written field read from the input or restart file carries the attribute list of its MPAS Registry entry, in
the Registry's order. An attribute the file has takes the file's value (text trimmed; a real `_FillValue`, float or
double in the file, converted to the build's real; an integer `_FillValue` as an integer); attributes the Registry
does not list are dropped, and Registry attributes the file lacks keep the Registry's value. An attribute the writer
cannot represent is refused before the run (table above). Tests: `dycore_MW_field_atts`, `dycore_RGR_field_atts`,
`dycore_RGNMP_restart_fillvalue`, `err_field_atts_numeric`, `err_field_atts_numeric_later`.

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
[reference index](REFERENCES.md#single-precision-references): 48 at 1.1.0, 86 at the 1.2.0 candidate. For 42 of
the 86 (33 of the 48) the index records an AMD and an Intel run that are identical (refcompare); the others record no
such run. How the build reproduces MPAS single is in [the FP32 plan](FP32_PLAN.md).

| Executable | Backend | CMake |
| --- | --- | --- |
| `cppmpas_fp32` | CPU, real = float | `CPPMPAS_FP32` (default ON) |
| `cppmpas_fp32_gpu` | CUDA, real = float | `CPPMPAS_FP32_GPU` (default ON) with `CPPMPAS_ENABLE_CUDA` |
| `cppmpas_fp32_mpi` (since 1.2) | CPU, real = float, 2 or 4 MPI ranks | `CPPMPAS_FP32` with `CPPMPAS_MPI` |
| `cppmpas_fp32_mpi_gpu` (since 1.2) | CUDA, real = float, 2 or 4 MPI ranks on one GPU | `CPPMPAS_FP32` and `CPPMPAS_FP32_GPU` with `CPPMPAS_ENABLE_CUDA` and `CPPMPAS_MPI` |

The FP64 executables are built from the same sources and do not depend on the `CPPMPAS_FP32` / `CPPMPAS_FP32_GPU`
options.

**CPU.** Every case below passes at tolerance 0 in the full CPU workflow at `0616516` (runs 48710149758 and
48710167409, above), and every case but `fp32_gf_satvap`, added since, at `058745a`. The rows marked 1.2 passed in
the [full CPU workflow at `982757b7`](#cpu-at-the-120-candidate), with every other row.

| Group | Cases (per case what its reference has: steps 0-10, the forecast's stream files or selected fields, the restart run) |
| --- | --- |
| Idealized | MW, JW, SC (Kessler), the LES models SCLES and SCTKE |
| `mesoscale_reference` | RG, RGR, RG24; the single changes RGKF, RGTDK, RGNMP, RGCFT, RGSFC, RGTHA, RGUGWP, RGNGW, RGCAM, RGMYNN; the option sets RGRE, RGOV, RGOFF, RGSST, RGIAU, RGOML, RGNMA .. RGNMH; x1.40962: RGDT, RGDEF, RGURB; the limited area RGL, RGLR |
| `convection_permitting` | RGCP, RGCP24, RGCPR; the single changes RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPTHA, RGCPCAM, RGCPYSU, RGCPYSO; the option sets RGCPOV, RGCPOFF, RGCPSST, RGCPRE, RGCPRRE; the limited area RGCPL, RGCPLR; the MYNN sets RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT, RGMY2 |
| Column checks | `fp32_thompson_column`, `fp32_mynn_column`, `fp32_cam_column`, `fp32_gf_satvap` (MPAS's own scheme code built with MPAS single's flags) |
| Variable resolution | x5.30210 is verified with `mesoscale_reference` on one rank, in FP64 and since 1.2 in FP32. No restart reference on it: MPAS's restart run starts the physics alarms at the restart time, so the forecast is no reference for a restart. |
| Year end (1.2) | RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE ([the year end](#the-year-end)) |
| Several ranks (1.2) | `cppmpas_fp32_mpi`: the 2- and 4-rank cases of the `mpas842-sgl-*p2` / `*p4` references ([list](FP32_PLAN.md#several-ranks)) |

**CUDA.** Every CPU FP32 test of a real-data case and of SCLES / SCTKE has a GPU twin (`gpu_<name>`); MW, JW and
SC have their own GPU tests. The steps and init blocks are also compared with the CPU FP32 run's
(`gpu_fp32_*_vs_cpu`). The checks: `gpu_device_fp32` (the kernels run on the device), `gpu_libm_fp32` (the float
libm on the device against the host), `gpu_cmp32_fp32` (the float comparisons on the device against the host, bit
for bit), `gpu_no_fp_minmax_fp32` (no float `min` / `max` instruction), `gpu_no_approx_fp32` (no approximate PTX
instruction other than the `div.approx` / `rcp.approx` of CUDA's exact `fmodf`) and `gpu_host_libm_fp32` (the host code imports no float libm function). At `058745a` there were 409 FP32 GPU tests:
6 checks, 34 MW / JW / SC tests, 14 SCLES / SCTKE twins and 355 real-data twins; the table below is 1.1.0's. Since
1.2, `cppmpas_fp32_mpi_gpu` runs the `gpu_fp32_mpi_*` tests; the 1.2 runs are under
[CUDA at the 1.2.0 candidate](#cuda-at-the-120-candidate).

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

**Refused in FP32.** The `err_fp32_*` tests (and on several ranks the `fp32_mpi_err_*` tests) cover the refusals;
`tests/fp32.cmake` names the few that no input reaches alone. 1.1.0 ran FP32 on one rank; since 1.2
`cppmpas_fp32_mpi` runs 2 and 4 ranks under the rules below.

| Refused | Why |
| --- | --- |
| A case on several ranks without a single-precision N-rank reference | `cppmpas_fp32_mpi` runs the 2- and 4-rank cases of the `mpas842-sgl-*p2` / `*p4` references. |
| A variable-resolution mesh (meshDensity other than 1) without mesoscale_reference, with lateral boundaries, or on several ranks | The single references RGV48 / RGV48L run mesoscale_reference on x5.30210 on one rank without boundaries. |
| Since 1.2: with `config_h_ScaleWithMesh`, a meshDensity other than 1 in the third scalar tail cell of the mesh scaling (nCells % 4 = 3), or anywhere on a mesh of fewer than 4 cells | RGV48 (30,210 cells, tail 2) runs the 4-lane `powf` and two tail cells (`unit_fp32_mesh_scaling_tail`). |
| Since 1.2: on a spherical mesh, a cell with fewer than 4 or more than 7 edges | The deformation weights' `cosf` / `sinf` lanes: the references run cells of 5, 6 and 7 edges (`err_fp32_nedges_3`, `err_fp32_nedges_8`). |
| A physics suite on a mesh whose owned cells per rank % 4 is not a tail of a reference with that rank count (2 on one rank, 1 with the lateral boundaries; 1 on 2 ranks; 0 or 1 on 4 ranks, 1 or 2 with the lateral boundaries), with fewer than 18 cells on a rank, or not 55 levels; Kessler other than SC's tail 0 with 40 levels | The physics' 4-lane loops over each rank's owned cells leave nCellsSolve % 4 scalar cells; only the tails, rank counts and level counts the single references run are accepted. |
| The longwave radiation, the microphysics or the land surface `off` (RGXLW .. RGCPXLSM) | FP64 references only. |
| The soundings, the ozone climatology off | No single reference. |
| The cloud overlap, greenness, microphysics-top and `config_n_microp` options (RGOVL*, RGGRN, RGMPT, RGNMIC) | No single reference. |
| Since 1.2: the GOCART aerosols on one rank (RGTHAG, RGCPTHAG) | FP64 references only. On 4 ranks RGTHAG is verified (`mpas842-sgl-rgthagp4-001`; `err_fp32_gocart`, `fp32_mpi_gocart_accepted`). |
| Since 1.2: a `config_len_disp` beyond the float range | `err_fp32_len_disp`. |
| Since 1.2: a restart from an FP64 checkpoint | Refused before the file is read; 1.1.0 stopped with a NetCDF type error in a Noah-MP restart (`err_fp32_restart_fp64`). |

Since 1.2 the fine-grid thresholds (New Tiedtke's 15 km, the surface layers' 5 km, MYNN's 12 km) take the drivers'
own float `dx`, the smaller of the scalar and the 4-lane `powf`: a double `pow` rounded to float can lie one float
above 15 km where a lane gives one below (`err_fp32_min_dx_lane`).

**Accepted in FP32 without a single-precision run of exactly that configuration**, as in FP64 ([STATUS](STATUS.md)):
a verified suite or change on another accepted mesh (RG120, RG120L, RGCP120 on x1.40962: FP64 references only), the
free clock and time-step options (RGLY, RGXT: FP64 references only) and, since 1.2, the year-end configurations of
[the year end](#the-year-end) on other years and meshes, as in FP64. 1.1.0 also accepted an init file with the GOCART
aerosols on one rank (RGTHAG, RGCPTHAG: FP64 references only); 1.2 refuses it.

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
| GPU architectures of 1.2 | The 1.2 GPU runs used `sm_80` (the full suite at `eeab4b21`) and `sm_120` (FP32's full GPU suite and the FP64 MYNN / RGCP tests at `eeab4b21`); [details](#cuda-at-the-120-candidate). The rest of the FP64 GPU suite has not run on `sm_120` since 1.1.0, and no 1.2 run used `sm_89` or `sm_75`. |
| GPU mutant 10 | It sets `CMAKE_CUDA_FLAGS_RELEASE` in `CMakeLists.txt`, which a CUDA configure refuses since 1.2, so `tests/gpu_mutation_check.py` reports it as not building rather than as killed; the harness has no marker for an expected configure failure. CPU mutant 1356, the same edit, is killed by `unit_cmake_flag_vars`. |
| CPU mutation sweep | No full CPU sweep of mutants 0-1311 has run since 1.1.0, and 28 fragments are stale at the 1.2.0 candidate ([mutation tests](#mutation-tests-at-the-120-candidate)). |
| MYNN with NaN or signed zeros | Since 1.2 MYNN's `min` / `max` and negations take MPAS's operand order also where a NaN or a signed zero decides the result (read from the reference objects; finite results unchanged). Still different from MPAS for a NaN's sign or for which of two NaNs survives: `theta_m` and `qfx` at some levels, the FP32 `u` / `v` edge tendencies, closure 3.0 with the TKE budget, and set B. The variable-against-variable `min` / `max` sites (about 230 per precision) and the order of commutative additions and products are not audited for NaN. |
| Internal fields in custom output | MPAS's default streams (input, restart, output, diagnostics, `diag_ugwp`) are verified. Since 1.2 a custom stream or `--write-fields` is refused before the run when it names a field outside those streams that no reference compares ([refusals](#refusals-added-in-12)), with one exception: the 65 pool fields of `kPoolFieldsOutsideDefaultStreams` (`src/io/mpas_reader.cpp`), which 1.1.0 also wrote, are accepted when the run's ports allocate them. Of these, MYNN's budget fields `dqke`, `qbuoy`, `qdiss`, `qshear` and `qwt` are compared with MPAS (the RGMY* history streams, `write_fields_port_pool`), and the UGWP orographic statistics are the values read from the input; the others (radiation fluxes, `cldfrac`, `kzh` / `kzm` / `kzq`, `refl10cm`, `rre_*`, `taod*`, ...) are written by no reference stream. The UGWP orographic fields, read outside the stream reader, carry the Registry's attributes, not the file's. |
| Field-attribute refusals | The refusals of a NUL, of text longer than 512 characters and of a `_FillValue` that is not one real or integer have no test; the refusal of a number for a text attribute has (`err_field_atts_numeric`, `err_field_atts_numeric_later`). |
| Constitution rule 4 (from 1.2) | From 1.2 a value counts as verified only if a case runs it where it changes the compared output and a mutant of it makes that case fail. 1.1.0 is not yet audited value by value against this rule. Unproven under it: a verified change on another quasi-uniform mesh size, the free clock and time-step options, the open items of the accepted-path review below, the [stale mutants](#mutation-tests-at-the-120-candidate), and any accepted option value whose case has no mutant that fails on it. The FP32 suite's level check (55 levels) has no live mutant (1273, 1292 and 1346 are stale), and no test distinguishes CAM's FP32 four-lane rule for `lnpint` / `lnpmid` from the two-lane rule ([FP32 plan](FP32_PLAN.md)). |
| Accepted-path review | A review at `058745a` listed configurations the startup checks accepted without a run of exactly that configuration. Since 1.2 they are refused ([refusals](#refusals-added-in-12)), except these open items, accepted in both builds: a time step larger than an alarm interval; the IAU with a time step larger than half its window (`nsteps_iau = 0`); physics on one rank with fewer than 18 cells (refused on several ranks); a restart on the variable-resolution mesh, and that mesh with options other than RGV48's that the startup checks accept (no reference of either); Noah with 5 to 8 soil levels; Noah-MP's `soil = 3` with `soilcomp` absent and `nSoilComps` present (MPAS's zeros path, no reference). The year-end configurations are accepted on any years and on any accepted mesh, while their references run 2024 into 2025 on x1.10242 ([the year end](#the-year-end)). Kept as documented kinds: a verified change on another mesh and the free clock and time step. |
| GPU code without a mutant | The UGWP device code and the device code added for RGCPTHA and the MYNN options have no GPU mutant. Their comparisons with the references and the CPU build cover them. |
| GPU memory on shared or partitioned GPUs | A review lists robustness gaps in the GPU memory handling, not in the results: the RRTMG chunk buffer can exceed 2 GiB in one allocation, the per-rank share assumes ranks map to devices by local rank (MIG or per-rank `CUDA_VISIBLE_DEVICES` can break it), the managed cache is not released before some device allocations, and UGWP / NGW reserve a large CUDA stack. These can stop a run with an out-of-memory error; they do not change bits. |
| GPU stack check | `stack_fits` refuses a stack reservation larger than a rank's share of the device. It is unit-tested, but no GPU run reaches its refusal. The managed cache's per-rank limit is unit-tested only. |
| A 4-rank report check | `mpi_gpu_dycore_RGP4_budget` can fail its report check while its outputs are identical: the 4 ranks' report lines are not single atomic writes, so in the shared log one line can land inside another and the check misses that rank. The GPU runner reruns that test alone once. |
| FP32 scope | 1, 2 or 4 ranks; the FP32 refusals are listed under [FP32](#fp32), and the open items on several ranks in the [FP32 plan](FP32_PLAN.md#several-ranks). |
| MPI rank counts | Only 2 and 4 ranks are accepted; each is verified on the partition its reference names. On 2 ranks only MW, JW, SC, RG, RG24 and RGR24 are verified. |
| MPI with CUDA scope | MW, JW and SC without restart, RG, RG24 and RGR24 (`mesoscale_reference` with its own schemes) on 2 and 4 ranks, RGCP on 4 ranks; since 1.2 the same cases in FP32 (`cppmpas_fp32_mpi_gpu`). All ranks shared one GPU. No run used several GPUs. |
| Mesh sizes | Verified meshes: x1.10242 (10,242 cells, 240 km), x1.40962 (40,962 cells, 120 km), x5.30210 (30,210 cells, 240-48 km), a 3,621-cell regional mesh, and the idealized mountain-wave and supercell meshes. No larger mesh is in the suite. |
| Variable resolution | x5.30210 is verified in FP64 with `mesoscale_reference` on one rank only. |
| Forecast length | The longest verified forecasts are 49 h (the year-end cases RGYE, RGCPYE, RGCPNMPYE, RGCAMYE) and 48 h (RGSST, RGCPSST and their 4-rank runs, RG120L; RGSSTYE 48:15:40). <!-- TODO(release): check RGSSTYE's length against 4bcb73ab's comment, which counts it among the 49 h cases --> |
| Cases without GPU tests | One rank: RGXT (RGCPTHAG is refused in the GPU build since 1.2). Several ranks: every case not under MPI with CUDA scope, RGTHAGP4 among them, and RGCP24P4, which `cppmpas_mpi_gpu` accepts with the free clock. The year-end cases' GPU tests have not run yet (TODO(release): the GPU run of `4bcb73ab`). |
| Combinations | Scheme and option changes are verified one at a time. Other combinations are refused, except the two documented kinds and the paths of the accepted-path review above. |
| Debug outputs | `cppmpas`'s `state.*.nc` dumps (the tests' field files) carry no `config_*` attributes. `CPPMPAS_RADIATION_DUMP` (the radiation-replay test's dump) names its file by the time only, so on several ranks the ranks write the same file. Neither changes a result. |

See the case catalog for the options and limits of each case. [Case catalog](STATUS.md) ·
[Reference releases](REFERENCES.md)
