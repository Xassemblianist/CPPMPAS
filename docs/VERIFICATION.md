# Verification

This page records the verification of the [1.2.2 release](#122-release), of the [1.2.1 release](#121-release), of the [1.2.0 release](#120-release)
and of 1.1.0. The sections from
[CPU](#cpu) to [Speed](#speed) are 1.1.0's: its verified code is `058745a`, and 1.1.0 (`0616516`)
differs from `058745a` in the documents, `CONSTITUTION.md`, the version number, `tests/` and `ci/`; `src/` is the
same. Their results are for `058745a`, in FP64 and in FP32, unless a row names another commit; the [FP32](#fp32)
section marks what 1.2 adds. The results of the FP64 1.0 release (`01e9511`) are under
[Earlier GPU runs](#earlier-gpu-runs). The [known gaps](#known-gaps) describe the 1.2.2 release.

## The claim

Each comparison uses the pinned executable for its precision and tolerance 0, distinguishing `-0.0` from `+0.0`.
A pass establishes agreement for the inputs and outputs compared. [Rule 4](../CONSTITUTION.md) also requires an
active effect on compared output and a mutant of that effect that makes the case fail. See [known gaps](#known-gaps).

| Part of the reference | Value |
| --- | --- |
| Source | MPAS-Atmosphere v8.4.2 |
| FP64 build | MPAS's own `gfortran` Makefile target with `PRECISION=double` (`-O3 -fdefault-real-8 -fdefault-double-8`) |
| FP32 build | The same target with `PRECISION=single` (MPAS's default precision) |
| Compiler and system | gfortran 14.2, Debian 13, glibc 2.41 |
| Ranks | One or, for [MPI references](REFERENCES.md), two or four on the recorded partition |
| Preload | Intel `libmvec`: vector `log` and `log10` in the real-data FP64 references; `ci/mvec_intel_r4` (4-lane `powf`, 2-lane `log` / `log10`, the rsqrtps / rcpps functions) in every FP32 reference |
| Record | Each archive's `provenance.json`; checksums in the [reference index](REFERENCES.md) |

The claim covers these two executables, not every build of the source. Another compiler or other flags change MPAS's
own bits. CPPMPAS builds the two precisions as separate executables: `cppmpas`, `cppmpas_mpi`, `cppmpas_fp32` and
(since 1.2) `cppmpas_fp32_mpi` on the CPU, `cppmpas_gpu`, `cppmpas_mpi_gpu`, `cppmpas_fp32_gpu` and (since 1.2)
`cppmpas_fp32_mpi_gpu` on CUDA. See [FP32](#fp32).

## 1.2.2 release

The release commit is the one tagged `v1.2.2`. 1.2.2 is 1.2.1 (`2d22bc21`) with the refusals below, their tests, the check that a
push to `main` starts, and the documents. 1.2.1 accepted five of them without a comparison with MPAS and refused the other
(lateral boundaries, below) with other messages. The changed functions
are host code: `check_dycore_supported` (the level counts), `check_model_top_supported` (new), `check_physics_on_mesh`, `check_mesh_density_supported`,
`check_field_writable` and `physics_register_pool_fields` (it notes which fields the one before it refuses on several ranks).

**Level counts of the references.** The archives of the references the suite uses hold 55 levels in every case with a physics suite, 40 in
every case with Kessler (SC, SCLES, SCTKE and SC on 2 and 4 ranks), 26 in JW's and 70 in MW's (without physics), read from the
NetCDF headers in the archives, in those with several cases from the first one. The model top is `config_ztop = 30000` in every
`init_atmosphere` namelist of the references with a physics suite, and `zgrid` ends at 30,000 m in the eight init files read for
it (RGSST, RGUGWP, RGYE and RGSSTYE on x1.10242, RGDEF and RGDT on x1.40962, RGV48 on x5.30210, RGL limited-area). In the
init files of every Kessler reference it ends at 20,000 m; MW's top is 21 km, JW's 45 km. So the new checks refuse no reference case.

**CPU.** The release commit's own full CPU workflow is linked in the release notes. Mutants 1551-1554 ran at
`c2fae907`, 1556 and 1557 (the level counts, added after them) at `185b5fb4`, and 1555, 1558, 1559 and the CUDA comparison at `c45fdfd8`,
the last commit that changes code: it added Kessler's model top and corrected the list of fields for several ranks. What came after
a mutant's commit does not touch the check it removes; the commits after `c45fdfd8` change only documents.

**CUDA.** `cppmpas_gpu` and `cppmpas_fp32_gpu` of 1.2.1 and of `c45fdfd8` were compiled with nvcc 12.4.131 (g++ 13.3, `sm_75`)
and their device code compared with `cuobjdump -sass` (the host code differs, by the checks): 579 (FP64) and 589 (FP32) device functions, every line the same except
the numbers nvcc puts into internal function names at each compilation. The MPI GPU programs were not compiled. No GPU test ran
on 1.2.2; [1.2.1's results](#cuda-for-the-121-release) stand for the device code.

| CPU mutants | Result |
| --- | --- |
| 1551 (Kain-Fritsch below 240 km) | Killed (run 51286686103): `unit_namelist` misses the refusal, and `err_fine_dx_RGCPKF_120000` runs to its end |
| 1552, 1553 (the edge tendencies on a limited-area mesh) | Killed (runs 51286722187, 51286757806): the program runs to its end and writes the field (1552: both tests; 1553: `rucuten_Edge`'s) |
| 1554 (boundaries, `meshDensity` other than 1, no mesh scaling) | Killed (run 51286795326): `unit_dycore` misses the refusal. The two program tests fail by the message only: other checks still refuse the run, in FP64 the one of the dynamics options as a whole set, in FP32 the build's own |
| 1555 (output fields on several ranks) | Killed (run 51344384132): each of the four 4-rank programs runs to its end and writes the fields, as 1.2.1 did |
| 1556 (a physics suite with other than 55 levels) | Killed (run 51323537862): `unit_dycore` misses the refusals, `err_suite_levels` and `err_suite_levels_cp` run to their end with 54 levels, and `err_fp32_mesh_levels` runs up to its first output file |
| 1557 (Kessler with other than 40 levels) | Killed (run 51323550812): `unit_dycore` misses the refusals, and `err_kessler_levels` runs to its end with 39 levels |
| 1558 (the model top) | Killed (run 51344426840): `unit_dycore` misses the refusals, and `err_suite_top` (27 km), `err_suite_top_cp` (30,030 m) and `err_kessler_top` (22 km) run to their end |
| 1559 (the model top with Kessler) | Killed (run 51344466813): `unit_dycore` misses the refusals, and `err_kessler_top` runs to its end |
| 1344 (the FP32 build's own refusal of 1554's setting) | Retired: the refusal of both builds now comes first, so it is never reached |

### Refusals added in 1.2.2

Both precisions unless a row says otherwise.

| Refused | Why | Tests |
| --- | --- | --- |
| A physics suite with `nVertLevels` other than 55; Kessler with one other than 40. Before, FP64 accepted 4 to 100 levels with the suites' own schemes and up to 128 with some others and with Kessler (`config_microp_scheme = 'off'` already required 55); FP32 refused them since 1.2.0 (1.1.0 with a suite only) | Every reference with a suite has 55 levels, every one with Kessler 40. Loops over the levels take other branches (vector lanes and scalar tails) at other counts, and no run of MPAS compares them. The dynamics without physics stays free (references at 26 and 70 levels) | `unit_dycore`, `err_suite_levels`, `err_suite_levels_cp`, `err_kessler_levels`, `err_fp32_mesh_levels`, `err_fp32_kessler_levels` |
| A physics suite with the model top (`zgrid` at `nVertLevels + 1`) more than 1 m from 30,000 m in any cell, Kessler with one more than 1 m from 20,000 m; both precisions accepted any top below 50 km before | Every reference with a suite has it at 30 km, every one with Kessler at 20 km. With a suite it sets the number of layers RRTMG's longwave adds above the model, `max(nint(p_top / 4 hPa), 1)`: 2 or 3 at 30 km, about 14 at 20 km | `unit_dycore`, `err_suite_top`, `err_suite_top_cp`, `err_kessler_top` |
| `cu_kain_fritsch` with a cell whose `config_len_disp / meshDensity**0.25` is below 240 km (margin `1e-6`) | Its references run 240 km. The closure time `dx / wind` is cut to 1800-3600 s (`module_cu_kfeta.F:1319-1322`): there it leaves 3600 s only in winds above 66.7 m/s, at 120 km already above 33 m/s; where `dx / wind` is shorter than the time used, the feedback ends early (`:2247`) | `unit_namelist`, `err_fine_dx_RGCPKF_120000` |
| `rublten_Edge`, `rucuten_Edge` on a limited-area mesh | No limited-area reference writes them. An outer edge averages a cell with a missing one (`mpas_atmphys_todynamics.F:534-550`), and the boundary code replaces the tendencies they enter, so the other comparisons cannot show an error in them | `err_write_fields_lbc_pbl_edge`, `err_write_fields_lbc_cu_edge` |
| `config_apply_lbcs = true` with a `meshDensity` other than 1 and `config_h_ScaleWithMesh = false` (1.2.1 refused it too, with other messages: a physics suite is accepted only with RG's dynamics options, which have `true`, and boundaries only with a physics suite) | The limited-area references are cut from a quasi-uniform mesh, `meshDensity` 1 | `unit_dycore`, `err_varres_unscaled_lbcs`, `err_fp32_mesh_density_lbc` |
| On several ranks: `kzh`, `kzm` and `kzq` with MYNN, `taod5502d` / `taod5503d` with `mp_thompson_aerosols`, `rre_*` with `config_microp_re`, `m_hybi` and `m_ps` with the CAM radiation | No reference on several ranks writes them, and these schemes give them other values than their default | `mpi_err_write_fields_one_rank`, `mpi_err_write_fields_one_rank_mynn`, `mpi_err_write_fields_one_rank_aerosols`, `mpi_err_write_fields_one_rank_radii` |

## 1.2.1 release

The release commit is the one tagged `v1.2.1`. See the [changelog](../CHANGELOG.md). 1.2.1 is 1.2.0
(`475d0ff9`) with five branches merged on the integration branch, a review round and an MPI error-line fix. Its last
verified code commit is `7b658117`. One later commit rewrites two host loops (a list of option names and one of table
directories, `src/physics/mpas_atmphys_control.cpp` and `tools/cppmpas.cpp`) in a form CUDA 12's nvcc accepts, with no
change in what they do; the others change no source file: GPU tests and GPU mutants
(`tests/refusals.cmake`, `tests/gpu_mutation_check.py`), one test checker that now reads an `ERROR` line right after a
NUL byte from Open MPI (`tests/expect_error.py`), the version number and the documents.

### CPU for the 1.2.1 release

| Commit | What ran | Result |
| --- | --- | --- |
| `88a88d79` (the four first merges, the MYNN merge and the review round) | Full CPU workflow, runs [50758574986](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50758574986), [50758594636](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50758594636), [50758615792](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50758615792) | **6,479/6,479** CPU tests (3,328 short, 3,151 long), FP64 and FP32, MPI included |
| `7522a85e` (RGSU* / RGCPSU* merged) | Selected cases (the `88a88d79` selection plus `RG(CP)?SU`), runs 50835875516, 50835907745 | 2,335/2,336 (1,730/1,730 long, 605/606 short); `mpi_err_streams_dycore` failed: another rank's log line split the right refusal's `ERROR` line |
| `7b658117` (that line written in one piece; the commit of the GPU session) | Full CPU workflow, runs [50884599422](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50884599422), [50884626168](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50884626168), [50884652136](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50884652136) | **7,175/7,175** CPU tests (3,388 short, 3,787 long), FP64 and FP32, MPI included |
| `7a69117b` (the RGSU* branch before its merge) | Full CPU workflow, runs 50616226977 and 50616238683 | Passed; 50616238683 on its second attempt (the first lost the job of three MPI SCP4 long tests, which wrote no result) |

The suite reads 263 reference archives (151 FP64, 112 single precision), each checked against its SHA-256 before
use. [Data manifest](../ci/data.tsv)

### CUDA for the 1.2.1 release

**Selected tests at `7b658117` on a Colab A100 (`sm_80`), December 22, 2026.** One NVIDIA A100-SXM4-40GB, driver
580.82.07, CUDA 13.0.88, both precisions in one session. The source on the machine matched the commit archive; the GPU
tests and mutants added after `7b658117` (`tests/refusals.cmake`, `tests/gpu_mutation_check.py`) were laid over copies of
the test files. No test failed and no bit differed.

| Group | Passed |
| --- | ---: |
| FP64: refusals, the new cases, MYNN, YSU and MPI (`mpi_gpu`) with RGCP (8 batches) | 1,640/1,640 |
| FP32: the same areas (4 batches) | 429/429 |
| FP64 device, `libm` and min/max checks | 6/6 |
| FP32 device, `libm` and min/max checks | 6/6 |
| CUDA CMake flag checks | 21/21 |
| FP32 refusal tests (`err_fp32_*`) repeated with `cppmpas_fp32_gpu` | 26/26 |

| Selection across the batches | FP64 | FP32 |
| --- | ---: | ---: |
| RGCD* / RGCPCD* | 70/70 | 70/70 |
| RGOS* / RGCPOS* | 77/77 | 77/77 |
| RGSU* / RGCPSU* | 84/84 | 84/84 |
| MYNN's device code: RGMY* / RGCP* | 957/957 | 282/282 |
| YSU's device code: RG | 525/526 | 9/9 |
| RGCPTHA (FP64: its restart tests) | 9/9 | 7/7 |
| RGSST streams | 16/16 | 14/14 |

- **Device code changed since 1.2.0:** MYNN (`src/physics/bl_mynn.hpp`: the NaN operand orders and the product and
  sum chains of [the changelog](../CHANGELOG.md)) and YSU (`src/physics/bl_ysu.hpp`: two clamps of the top-down
  mixing are now `kernel_fail` errors; the finite path is unchanged). In `tools/cppmpas.cpp` the GPU build with
  `convection_permitting` checks a restart's `nwfa2d` (a host check). Everything else that changed is host code.
- **The missing RG test** is `gpu_radiation_dump_RG_async_delay`: the batches' name filter left it out. It ran as the target of
  GPU mutant 78, whose harness requires it to pass on the unmutated source before and after the mutants; it did.
- **After the session** two host loops were rewritten so that CUDA 12 compiles them (above); no GPU test ran after that.
- **Not repeated at `7b658117`:** the rest of the full GPU suite (the idealized cases, the other schemes, the delayed-launch
  sweep, the column-budget runs and the large meshes), and any run on `sm_120`. Of YSU's cases,
  whose device code changed, RGOFF, RG24, RGR, RG120, RGV48, RGL, RGP2, RGP4 and the single changes of `mesoscale_reference`
  were not repeated; RG and the new cases were, among them RGOSYSU, which runs the changed top-down mixing. The last results are
  [1.2.0's](#cuda-for-the-120-release), at `4bcb73ab` and, on `sm_120`, `eeab4b21`.

### Mutation tests for the 1.2.1 release

[CPU mutants](../tests/mutation_check.py) · [GPU mutants](../tests/gpu_mutation_check.py)

The catalog now has 1,551 CPU entries (0-1550). Each new mutant ran as one mutated commit on GitHub with the cases
of its target tests (`tools/ci/ci_submit.sh --cases`), at the commit the table names.

| Set | Mutants | Result |
| --- | ---: | --- |
| 1441-1448 (RGCD* rows and refusals) | 8 | 1441-1446 killed at `297ec589` after retargeting to the run fixtures (at `10cd631d` their compare tests did not run behind the refused fixture); 1447, 1448 killed at `10cd631d`; 1445 (RGCDBK's row) stale since `b7dea635` refuses RGCDBK |
| 1449-1455 (RGOS* switches) | 7 | Killed at `10cd631d` |
| 1456-1492 (input forms, column heights, FP32 refusals, GOCART restart) | 37 | Killed at `10cd631d` |
| 1493-1500 (MYNN NaN order) | 8 | Killed at `297ec589` |
| 1501-1542 (review round) | 42 | Killed at `297ec589`, except 1505 and 1534. 1505 survived RGCDBK's forecasts (so RGCDBK is refused) and was killed at `b7dea635` on RGCDBS's; 1534 was killed at `0efec6a7` and again at `88a88d79` (its first kill did not count: the test failed without the mutant too). 1518 was killed again at `b7dea635` on the new CLI tests |
| 1543 (RGCDBK / RGCPCDBK refused) | 1 | Killed at `b7dea635` |
| 1544-1550 (RGSU* rows and the N-rank refusal) | 7 | Killed at `7522a85e` |
| 1438 (FP32 lane spacing) | 1 | Retargeted, killed again on the input-forms branch |
| GPU 113-115 (YSU's two refusals; the GPU build's restart check) | 3 | Killed at `7b658117` on the A100, by `gpu_hardening_ysutop` and `gpu_err_RGCPTHAG_restart` |
| GPU, selected from the catalog | 19 | FP64 4, 21-23, 32, 47, 53-56, 61, 64, 65, 78, 105-107; FP32 100, 102: killed in the same session; every restored executable was identical to the unmutated one |

No CPU mutant ran at `7b658117`, which changes only how the MPI build writes its error line. The `namelist_free` mutants
(892-900, 960, 963, 984, 1007, 1019, 1022, 1159, 1202) were not rerun on the review round's commits; only the two
`cld_incidence` cases of that test changed. Stale since 1.2.0: 11 more CPU fragments (184, 939, 940, 941, 1186,
1239, 1327, 1329, 1439, 1440, 1445), so 39 in all at `7b658117` (15 in the `STALE` table, 24 not marked). They stay
listed and are not run.

### Refusals and input forms added in 1.2.1

Both precisions unless a row says otherwise.

| Refused | Why | Tests |
| --- | --- | --- |
| RGOV's set or a part at a `config_dt` other than 720, or on a variable-resolution mesh | The 42 RGOV, RGCPOV, RGCD* and RGCPCD* namelists run x1.10242 at 720 s; the alarms ring at other steps at another time step | `unit_namelist` |
| A part of RGOV's set (RGCD*), RGOFF's set (RGOS*) or RGSST's set (RGSU*) on several ranks; two parts of RGOV's set, two to five of RGOFF's six switches or two to four of RGCPOFF's five, together; a part with another override set | No reference runs them | `unit_namelist`, `mpi_err_rgcdcu`, `mpi_err_rgcpcdpbl` |
| RGCDBK, RGCPCDBK (the bucket alarm with the Registry sizes) | No bucket fills in their runs, so the alarm is not verified | `err_rgcdbk`, `err_rgcpcdbk` |
| `config_ysu_pblmix = true` with lateral boundaries | No limited-area reference runs it | `err_lbc_ysu_pblmix` |
| YSU's top-down mixing with the PBL top below the first level or a cloud at the level below the model top (a run-time error) | MPAS reads `za(i,0)` (`bl_ysu.F90:765`) or level kte+1 (`:851-852`) | `hardening_ysutop` (GPU: `gpu_hardening_ysutop`) |
| New Tiedtke with a lowest layer of 300 m or more; Kain-Fritsch with 250 m or more; YSU with interface `nVertLevels-2` at most 500 m above the ground | MPAS leaves `itopde` undefined, reads `Z0(0)`, or searches past the column | `unit_physics_levels`, `err_ntiedtke_bottom_layer`, `err_ysu_low_top` |
| A scheduled output stream whose own `packages` are all inactive, if it is `diagnostics` or `restart` or lists an active field that MPAS's diagnostics query | MPAS keeps such a stream's alarm and its diagnostics answer to it; no port | `unit_inputs` |
| A namelist, partition, streams file, `sounding_locations.txt` or table directory that differs between ranks | MPAS reads on rank 0 and broadcasts | `unit_inputs`, `mpi_err_namelist_rank_local` |
| CAM ozone pressures out of order | MPAS's multi-column search differs from the per-column port there | `unit_physics_levels` |
| A fractional second in an `lbc_in` `xtime` | MPAS uses the fraction; the port does not | `unit_inputs` |
| Interval forms MPAS stops on or reads otherwise: an empty part (`'10:00:'`), more than one `_`, a `-` in the day part, a part above 9 digits | MPAS aborts or reads them as months or years | `unit_inputs` |
| An output `filename_template` that is absolute or names no file; a `$` token where one file is read; XML character references above 2^31 - 1 | The files are written in the output directory; the others have no port | `unit_inputs` |
| `NoahmpTable.TBL` and `OZONE_*.TBL` values that are NaN, infinite, overflow, or contain `\v` / `\f`; in `NoahmpTable.TBL` doubled quotes, a quoted value of a REAL or INTEGER key, a real value of an INTEGER key, a subscripted name, a second group of the same name, an INTEGER overflow, a null element no assignment sets | gfortran stops or reads them otherwise | `unit_inputs`, `unit_fp32_inputs` |
| FP32: the FP64 RRTMG LW or SW table image | MPAS single builds its tables in single precision | `err_fp32_rrtmg_r8_as_r4`, `err_fp32_rrtmg_sw_r8_as_r4` |
| FP32: a spherical cell with 4 edges (5 to 7 accepted) | No reference has one | `err_fp32_nedges_4` |
| FP32 on one rank, and the GPU build with `convection_permitting`: a restart with `mp_thompson_aerosols` whose checkpoint `nwfa2d` over MPAS's aerosol profile lies outside 1/2 .. 2 (a GOCART cold start's checkpoint) | The cold start is refused there, and MPAS skips the aerosol init on a restart (`mpas_atmphys_init_microphysics.F:140-142`) | `err_fp32_gocart_restart`, `unit_inputs`; GPU: `gpu_err_RGCPTHAG_restart` |

Matched rather than refused (unit tests in `unit_inputs` and `unit_fp32_inputs`; end to end in
`dycore_RGNMP_table_forms` and `dycore_RGSST_interval_forms`): list-directed reals with `d` / `q` exponents, a bare
exponent sign and `r*c` repeats; `NoahmpTable.TBL` read as gfortran reads a namelist group (nulls, later
assignments, several per record, a name after values or split from its `=`, `r*"..."`, `=` inside quotes, `NROOT`
truncated); trailing blanks of character values and of stream package names; `mpas_expand_string` filename
templates, absolute input names and XML entities; blanks and `+` in interval parts; an explicit
`config_radt_cld_scheme = 'cld_incidence'` kept as written. The fine-grid margins are `1e-6` in both precisions.
These forms were checked against gfortran 14.2 probes or the MPAS 8.4.2 source; no reference archive runs them.

## 1.2.0 release

The release commit is the v1.2.0 tag. See the [changelog](../CHANGELOG.md).
Full CPU CI ran at `0f8ff008`. The GPU suite and applicable GPU mutants ran on its parent, `4bcb73ab`.
The code changes between them are host-side FP32 refusal checks for edge counts in the
`atm_init.cpp` loop and minimum spacing (`min_dx` in `tools/cppmpas.cpp`). These checks also apply
to CUDA executables. Their tests (`err_fp32_nedges_3`, `err_fp32_nedges_8` and `err_fp32_min_dx_lane`)
ran on CPU alone. The GPU suite did not run again at `0f8ff008`. CLA commit `8bad5c65` changes no model code.

### CPU for the 1.2.0 release

At `0f8ff008`, [50448015851](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50448015851) and
[50448027648](https://github.com/Xassemblianist/CPPMPAS/actions/runs/50448027648) passed **5,661/5,661 CPU tests**
across FP64 and FP32, including MPI. The totals were 3,203 short and 2,458 long.

The suite reads 211 reference archives (125 FP64, 86 single precision), each checked against its SHA-256 before
use. [Data manifest](../ci/data.tsv)

### CUDA for the 1.2.0 release

**Full suite at `4bcb73ab` on a Colab A100 (`sm_80`).** All groups passed on December 18, 2026
(NVIDIA A100-SXM4-40GB, driver 580.82.07, CUDA 13.0.88). The source matched the commit archive.
The FP32 MPI group uses the name prefix `gpu_fp32_mpi_`. Other FP32 tests include static checks,
among them the host symbol scan of the MPI executable. The groups and selections overlap.

| Group | Passed |
| --- | ---: |
| FP32 outside the MPI name group (batches of 44, 154, 181 and 77) | 456/456 |
| FP32 MPI on one GPU | 65/65 |
| FP32 CPU fixtures | 81/81 |
| FP32 extra checks | 2/2 |
| FP64 quick checks | 6/6 |
| FP64 small meshes, short | 1,964/1,964 |
| FP64 small meshes, long | 485/485 |
| FP64 MPI, short | 42/42 |
| FP64 MPI, delayed | 42/42 |
| FP64 MPI, long | 28/28 |
| FP64 column budget | 604/604 |
| FP64 delayed launches | 1,882/1,882 |
| FP64 large meshes, runs | 10/10 |
| FP64 large meshes, comparisons | 89/89 |

The extra FP64 checks also passed. The run record gives no separate count for them.

| Selection across the suite | Passed |
| --- | ---: |
| Year-end GPU tests across both precisions (excludes 22 CPU fixtures) | 86/86 |
| GPU refusal and hardening tests | 17/17 |
| GPU min/max checks | 3/3 |
| CUDA CMake flag checks | 24/24 |
| RG, RGCP, RGMY and RGMYB smoke tests | 370/370 |
| FP32 MPI name group | 65/65 |
| RG dycore, initial-state and radiation tests | 2,191/2,191 |
| Earlier RG selection | 1,132/1,132 |

See [GPU mutant results](#mutation-tests-for-the-120-release) for both A100 sessions.
The following runs at `eeab4b21` predate the year-end cases.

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
| FP32 outside the MPI name group, including static checks | 421 / 421 |
| FP32: MPI with CUDA (`gpu_fp32_mpi_*`), 2 and 4 ranks on the one GPU | 65 / 65 |

The CPU fixtures these groups pull in passed (146 FP64, 76 FP32), and so did the host checks that the CUDA build
adds (`unit_cmake_flag_vars`, its self-test, `cmake_flag_vars_shadow`, `unit_mynn_dst_order` and
`unit_fp32_mynn_dst_order` with their Intel-syntax variants). The FP64 one-rank tests include the GPU twins of the
1.2 refusal and guard tests, `gpu_err_RGCPTHAG`, `gpu_hardening_sfmynn` and `gpu_hardening_mynntd`. The FP32 MPI set
has MW, JW, SC, RG, RG24 and RGR24 on 2 and 4 ranks and RGCP on 4, their steps against the CPU's, RGP4's
column-budget, report and delayed-launch tests and MWP2's delayed-launch test.

**`eeab4b21` on `sm_120`.** One RTX PRO 6000 Blackwell Server Edition (Colab G4), driver 580.82.07, nvcc 13.0.88.
All 486 FP32 GPU tests passed (65 in `gpu_fp32_mpi_*`, 421 others including static checks), and the 830 FP64 GPU tests whose names match
`^gpu_.*(RGCP|RGMY|mynn)`. The instruction checks `gpu_no_fp_minmax` and `gpu_no_fp_minmax_fp32` (no FP64 or float
`min` / `max` instruction in the SASS) passed, and so did `gpu_minmax` and `gpu_cmp32_fp32` (the device's
comparisons against the host). The name filter excludes `mpi_gpu_*`. No other FP64 GPU test ran on `sm_120` at `eeab4b21`.

None of these runs used an `sm_89` or `sm_75` GPU.

### Mutation tests for the 1.2.0 release

[CPU mutants](../tests/mutation_check.py) · [GPU mutants](../tests/gpu_mutation_check.py)

| Set | Mutants | Result | State |
| --- | ---: | --- | --- |
| CPU 1312–1433 | 122 | Live entries killed by target tests when added or renumbered | 4 retired, 10 stale |
| CPU 1434–1437 at `4bcb73ab` | 4 | Year-end refusals killed all four in runs 50216486792, 50216499824, 50216513032 and 50216526672, respectively | Same IDs at `0f8ff008` |
| CPU 1438–1440 at `0f8ff008` | 3 | FP32 spacing and edge-count mutants killed as 1434–1436 on the `4c9682d6` line | Renumbered after the year-end entries |
| CPU 0-1311 | 1,312 | Not swept again since 1.1.0 | 47 retired (1.1.0's 45, 601 and 1228), 18 stale (below) |
| GPU, FP64 build: 0–97, 104–107 | 102 | At `4bcb73ab` on `sm_80`, 100 killed | Mutant 48 survived as equivalent. Mutant 10 failed to build as expected at CUDA configuration. |
| GPU, FP32 build: 98–103, 108–111 | 10 | At `4bcb73ab` on `sm_80`, all 10 killed | 112 applies to `sm_120` alone |
| GPU 112 (FP32, `sm_120`) | 1 | At `eeab4b21` on `sm_120`: survived the instruction scan | Kept, see [known gaps](#known-gaps) |

- **GPU mutants at `4bcb73ab`.** The first Colab A100 session ran 97 of 102 FP64 mutants and all 10
  applicable FP32 mutants. A reference download failed. On December 19 a second Colab A100 session
  (`sm_80`) killed FP64 mutants 5, 6, 30, 59 and 89 on every target. The restored build matched the
  unmutated build in each session. The second session also passed 6/6 quick checks.
  Of the 100 FP64 kills, mutant 83 was killed by `gpu_cam_column` while its other target,
  `gpu_dycore_RGCAM_vs_cpu`, did not run behind its fixture. Mutant 10 sets `CMAKE_CUDA_FLAGS_RELEASE` in
  `CMakeLists.txt`; since 1.2 a CUDA configure refuses that, so the mutated tree does not build (CPU mutant 1356,
  the same edit, is killed by `unit_cmake_flag_vars`).
- **Retired since 1.1.0.** 601 (the writer's copy of the pool fields' attributes is gone; mutant 1339 tests the
  `_FillValue` read), 1228 and 1322 (the refusals of CAM past one day and of December 14 .. January 17, which the
  year-end references replaced), 1405 (unreachable: a year-crossing run with the non-stationary drag is refused
  first), 1416 and 1420 (equivalent: the ozone climatologies' day 365 as day 0 gives the same bits). 51 in all.
- **Stale.** 28 CPU fragments are absent at `0f8ff008`: their statements were rewritten or removed by 1.2
  changes. The `STALE` table of `tests/mutation_check.py` names 15 with the reason and, where one exists, the mutant
  that took the statement over (282, 475, 611, 707, 856, 1312, 1313, 1315, 1345, 1346, 1351, 1352, 1353, 1366, 1373);
  13 are not yet marked (5, 53, 152, 217, 284, 374, 428, 671, 875, 1272, 1273, 1274, 1292). A stale mutant is not
  run until it is retargeted or retired.

### Refusals added in 1.2

The table lists selected checks in both precisions unless indicated. Startup checks do not require a matching
reference for every accepted input. Write checks cover requested fields and streams scheduled to write during
the run. The two MYNN checks and the `o3vmr` stop for pressure increasing upward depend on runtime state.

| Refused | Why | Tests |
| --- | --- | --- |
| A pool field outside MPAS's default streams (input, restart, output, diagnostics, `diag_ugwp`) in a scheduled custom write or `--write-fields`, unless the run's ports allocate it before the run and it is listed in `kPoolFieldsOutsideDefaultStreams` (`src/io/mpas_reader.cpp`) | MPAS computes the others outside the pools (`mp_top_level`, `tend_u`, `ruAvg`, `cqu`) or no reference stream writes them | `err_write_fields_unheld`, `err_stream_field_unheld`, `err_write_fields_uncompared`; accepted: `write_fields_port_pool` (compared with MPAS's RGMYB history) |
| `tend_u_phys`; `dtheta_dt_mp` | No reference writes `tend_u_phys`; writing `dtheta_dt_mp` makes MPAS run the PV budget, which has no port | `err_write_fields_tend_u_phys`, `err_write_fields_pv_budget` |
| A field with a dimension no written file defines (`LATS`, `DAYS`, `ABSMF` of the non-stationary drag) | The writer has no port of those dimensions | `err_write_fields_ngw_dims` |
| A `persistence="scratch"` variable (`tend_ru_physics`, `tend_rtheta_physics`, `tend_rho_physics`, `tend_uzonal`, `tend_umerid`) | MPAS leaves them out of its streams | `err_write_fields_scratch` |
| A constituent of a `var_array` named alone in a stream (`<var name="qv"/>`), and `<var_array name="aerosols"/>` | MPAS's stream parser rejects the first; no reference stream writes the second | `err_stream_var_constituent`, `err_stream_var_array_aerosols` |
| A scheduled output stream whose fields all belong to inactive packages; a field named twice; `t_isobaric` / `meanT_500_300` without the field that fills them; `relhum`, `relhum_*hPa` and `refl10cm*` at a `--write-at` step after the start without `--streams`; `--write-at` with `--streams` | The run would stop at the write, MPAS's duplicate-field warning has no port, or no reference writes them (no diagnostics alarm) | `err_streams_package_emptied`, `err_write_fields_twice`, `err_write_fields_t_isobaric`, `err_streams_t_isobaric`, `err_write_fields_l_diags`, `err_write_at_streams` |
| An input without a dimension of an active field of an active input stream; a restart file without a field of the restart stream or without an active scalar constituent; a lateral-boundary file of the run that is missing | MPAS stops on the first; every restart file MPAS writes holds them; the run would fail after step 0 | `err_input_dim_absent`, `err_restart_field_absent`, `err_restart_scalar_absent`, `err_lbc_file_missing` |
| An input whose `xland` is neither 1 nor 2, or whose `ivgtyp` lies outside the vegetation table at Noah cold start (all cells with `config_sfc_snowalbedo` off, land cells with it on); with `config_sst_update`, a missing 'surface' file, record or field anywhere in the run; `nMonths` other than 12 | The drivers would stop or read outside a table after step 0 | `err_input_xland_absent`, `err_input_ivgtyp_absent`, `err_surface_file_missing`, `err_nmonths_not_12` |
| A Registry-listed attribute of a requested write that fails the writer's text or fill-value checks | See [field attributes](#field-attributes) | `err_field_atts_numeric`, `err_field_atts_numeric_later` |
| Kessler above 128 levels | NOT-REACHED in CPPMPAS. Its fixed work arrays hold 128 levels. MPAS uses the caller's bounds. | `unit_microphysics` |
| Scheme limits in `src/physics/mpas_atmphys_levels.cpp` include RRTMG above 127 levels or 128 longwave layers from the initial model-top pressure and `cu_tiedtke` below 12 levels (the level limits are reached by no run since 1.2.2, which takes 55 levels only). RRTMG ozone climatology rejects more than 64 levels and, with longwave RRTMG, decreases in supplied `OZONE_PLEV.TBL` pressures (equality passes). CAM requires CO2 entries for the year and the next, giving a start-year range of 1869–2100, subject to the separate century check | Driver and table limits at physics startup | `err_rrtmg_lw_layers`, `unit_physics_levels`, `err_ozone_plev_unordered`, `err_cam_year` |
| A physics suite on a planar mesh | Every physics reference runs on a sphere | `err_planar_physics` |
| `meshDensity` that is not positive and finite; the mesh scaling of a variable-resolution mesh without a physics suite or with the lateral boundaries | No reference runs them | `err_mesh_density_zero`, `err_varres_scaled_no_physics`, `err_varres_scaled_lbcs` |
| Minimum spacing in metres with `m = 1 + 1e-9` (`1 + 1e-6` since 1.2.1) and the corresponding scheme active, `dx < 13000` (UGWP), `dx < 6100` (Grell–Freitas), `dx < 15000 × m` (New Tiedtke), `dx < 12000 × m` (MYNN) or `dx ≤ 5000 × m` (surface layer). Kain–Fritsch: [240 km since 1.2.2](#refusals-added-in-122). Exact FP32 values of 15, 12 and 5 km fail their respective checks | The fine-grid branches have no reference | `err_fine_dx_5000`, `err_fine_dx_6000`, `err_fine_dx_10000`, `err_ugwp_fine_dx` |
| Thompson with the microphysics top below the model top | No Thompson reference runs it | `err_thompson_mp_top` |
| `bdyMaskCell` outside 0 .. 7 (when the file is read) | Out of the mask's range | `err_bdymask_range` |
| A land-use dataset other than `MODIFIED_IGBP_MODIS_NOAH` (a blank `mminlu`, which means USGS, included) | No reference runs another table | `err_mminlu_usgs` |
| Physics on several ranks with fewer than 18 owned cells on a rank | No reference runs a rank that small | `mpi_err_tiny_rank` |
| A non-stationary drag step start outside `DAYS(1) ≤ Julian day < DAYS(ndays)` | MPAS divides 0 by 0 below the lower bound and leaves an index undefined at or above the upper bound | `err_ngw_days`, `err_ngw_days_after`, `err_ngw_days_last` |
| Dates or steps failing the [calendar checks](#the-year-end) | Depends on scheme and clock | Listed below |
| GPU build: `convection_permitting` with nonzero initial `nwfa` or `nifa` in aerosol-aware Thompson (RGCPTHAG cold start). Since 1.2.1 also a restart from a checkpoint whose `nwfa2d` is not that of MPAS's aerosol profiles (the [1.2.1 refusals](#refusals-and-input-forms-added-in-121)); a checkpoint of a cold start with GOCART `nifa` alone keeps no trace of it and is not detected | No GPU run of RGCPTHAG | `gpu_err_RGCPTHAG`, `gpu_err_RGCPTHAG_restart` (since 1.2.1, not yet run) |
| FP32 build: the configurations of [Refused in FP32](#fp32) marked "since 1.2" | No single-precision reference runs them | listed there |
| At configure time, compiler or linker flags differing from their cached values or cache entries differing from the saved or initial values | A same-value assignment can pass. `unit_cmake_flag_vars` separately scans project source for writes | `unit_cmake_flag_vars`, `cmake_flag_vars_shadow`, `err_cmake_flag_vars_force` |
| During the run: MYNN's surface-layer lookup with `s = ±100 z/L` NaN or not strictly between -2147483648 and 2147483647 | NaN and out-of-range conversions are unsafe. The lower endpoint gives an invalid index and the upper risks overflow in `nzol + 1` | `hardening_sfmynn`, `gpu_hardening_sfmynn` |
| During the run: MYNN's `topdown_cloudrad` with `kpbl + 3 > kte`, or `kpbl + 4 > kte` with a cloud | The scheme would read past the model top | `hardening_mynntd`, `gpu_hardening_mynntd` |

See [CPU comparisons](#cpu-for-the-120-release) and [remaining gaps](#known-gaps).

### The year end

The physics reads the date in branches that wrap at the end of the year: the monthly climatologies' interpolation
between December and January (`monthly_interp_to_date`), the RRTMG and CAM ozone and the CAM aerosol climatologies'
year wrap and leap day, CAM's CO2 of the next year, Noah-MP's year length and phenology months, the landuse season
and the deep-soil temperature's end of the year. The climatologies' December-January branches lie inside
December 14 .. January 17; the other date branches are checked one by one (below).

Before step 0, the physics calendar checks sample the start, daily offsets and the start of the last step,
including a final partial day. The following two rules apply at those samples in each precision.

- **December 14 .. January 17** is accepted for the five configurations of the year-end references RGYE
  (`mesoscale_reference`), RGCPYE (`convection_permitting`), RGCPNMPYE (with Noah-MP's defaults), RGCAMYE (the CAM
  radiation) and RGSSTYE (SST, diurnal SST and deep-soil updates), subject to the scheme and option checks in
  `year_end_set`, on one rank without lateral boundaries, including restarts. January also allows RGOVLELYE
  (FP64 exponential overlap with latitude-varying decorrelation length, also on one rank without boundaries).
  FP32 refuses that option. See `err_year_end_ngw` and `physics_year_end_last_step`. The latter allows a
  step outside these sets from December 13 at 23:50 to December 14 at 00:00.
- **Other refusals at sampled dates.** A year divisible by 100; February 16 or later of a common year after a leap year in the
  same run (MPAS's `get_julgmt` keeps the leap February); Noah-MP with `dveg` 1, 3 or 4 from June 16 to July 17 (the
  southern phenology's wrap); the latitude-varying decorrelation length with another overlap than `exponential` on
  days 1 .. 181 (`err_physics_century`, `err_physics_leap_feb`, `err_noahmp_june`, `err_dcorrlen_january`).

CAM checks once for `(steps − 1) × dt ≥ 86400` seconds together with `dt % 60 != 0` and refuses that
combination (`err_cam_past_day_dt`). Deep-soil updates check every step start. They reject a common-year
end or a year end with zero accumulated days, including after a cold start or a checkpoint with
`ndays_accum = 0` before a daily accumulation (`err_deepsoil_common_year`, `err_deepsoil_year_end`,
`err_deepsoil_restart_zero`). Non-stationary drag checks the [table bounds](#refusals-added-in-12) over all step starts.
The window does not require the reference year or mesh. Other calendar, scheme, mesh and boundary checks still apply.

**CPU comparisons.** The crossing cases use RG's analysis staged at 2024-12-30 00 UTC on x1.10242.
Each crossing compares steps 0–10, forecast output and a restart across New Year against its own [reference](REFERENCES.md).

| Cases | Forecast and checkpoint | FP64 | FP32 |
| --- | --- | --- | --- |
| RGYE, RGCPYE, RGCPNMPYE, RGCAMYE | 49 h, restart from hour 42 | Matched | Matched |
| RGSSTYE | 292 × 595 s = 48:15:40, restart from December 31 00:17:45 | Matched | Matched |
| RGOVLELYE | January 1, 2025, steps 0–10 and 6 h, no crossing or restart comparison | Matched | Option refused |

RGSSTYE reaches the deep-soil year end at 23:55:50 on December 31. Its surface interval is not a multiple of `dt`.

**Mutation evidence.** FP64 forecast comparisons caught changes to monthly interpolation and land-use season
(RGYE 1415, 1417), Noah-MP phenology (RGCPNMPYE 1418) and decorrelation length (RGOVLELYE 1419).
The RGSSTYE restart comparison caught the deep-soil change (1421). Mutants 1422 and 1423 stopped RGYE
and RGCAMYE during forecast setup. Mutants 1416 and 1420 were retired as equivalent. CAM recomputes the
values zeroed at midnight before output. Neither catalog has a dedicated RGCPYE or FP32 year-end target.
These results do not establish active effects for every option, restart or year.

### Field attributes

For requested fields and streams scheduled to write, the writer follows Registry attribute order and defaults.
For fields read through the stream reader, matching input or restart attributes override defaults. Unlisted
attributes are dropped. Text must be `NC_CHAR`, at most 512 bytes and free of NULs, and is trimmed. An integer
`_FillValue` requires one `NC_INT`, a real one a single `NC_FLOAT` or `NC_DOUBLE` converted to the build precision.
UGWP orographic fields bypass the stream reader and retain Registry attributes. Tests include
`dycore_MW_field_atts`, `dycore_RGR_field_atts`,
`dycore_RGNMP_restart_fillvalue`, `err_field_atts_numeric`, `err_field_atts_numeric_later`.

## CPU

The following 1.1.0 run IDs, totals and timings are historical records. Some lack independent run summaries.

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
The budget check requires at least one chunked call per rank and more launches than calls.
It does not establish that every call ran in chunks.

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
[reference index](REFERENCES.md#single-precision-references): 48 at 1.1.0, 86 for the 1.2.0 release and 112 for
1.2.1. For 68 of the 112 (42 of the 86, 33 of the 48) the index records an AMD and an Intel run that are identical
(refcompare); the others record no such run. How the build reproduces MPAS single is in [the FP32 plan](FP32_PLAN.md).

| Executable | Backend | CMake |
| --- | --- | --- |
| `cppmpas_fp32` | CPU, real = float | `CPPMPAS_FP32` (default ON) |
| `cppmpas_fp32_gpu` | CUDA, real = float | `CPPMPAS_FP32_GPU` (default ON) with `CPPMPAS_ENABLE_CUDA` |
| `cppmpas_fp32_mpi` (since 1.2) | CPU, real = float, 2 or 4 MPI ranks | `CPPMPAS_FP32` with `CPPMPAS_MPI` |
| `cppmpas_fp32_mpi_gpu` (since 1.2) | CUDA, real = float, 2 or 4 MPI ranks on one GPU | `CPPMPAS_FP32` and `CPPMPAS_FP32_GPU` with `CPPMPAS_ENABLE_CUDA` and `CPPMPAS_MPI` |

The FP64 executables are built from the same sources and do not depend on the `CPPMPAS_FP32` / `CPPMPAS_FP32_GPU`
options.

**CPU.** The rows passed in the [1.2 workflow](#cpu-for-the-120-release), except the parts of 1.2.1 (RGSU*,
RGCD*, RGOS* and their `convection_permitting` twins), which passed in the [1.2.1 runs](#cpu-for-the-121-release)
(RGCD* and RGOS* at `88a88d79`; RGSU* at `7a69117b` on their branch and in the cases run of `7522a85e`). The
historical results at
`0616516` and `058745a` exclude variable resolution, year end and several ranks in FP32. The latter commit
also predates `fp32_gf_satvap`.

| Group | Cases (per case what its reference has: steps 0-10, the forecast's stream files or selected fields, the restart run) |
| --- | --- |
| Idealized | MW, JW, SC (Kessler), the LES models SCLES and SCTKE |
| `mesoscale_reference` | RG, RGR, RG24; the single changes RGKF, RGTDK, RGNMP, RGCFT, RGSFC, RGTHA, RGUGWP, RGNGW, RGCAM, RGMYNN; the option sets RGRE, RGOV, RGOFF, RGSST, RGIAU, RGSST's parts RGSUS, RGSUD, RGSUT, RGSUSD, RGSUST, RGSUDT, RGOML, RGNMA .. RGNMH; RGOV's parts RGCDLW, RGCDRAD, RGCDCU, RGCDPBL, RGCDBS; RGOFF's switches alone RGOSCU, RGOSGW, RGOSCLD, RGOSALB, RGOSSNO, RGOSYSU; x1.40962: RGDT, RGDEF, RGURB; the limited area RGL, RGLR |
| `convection_permitting` | RGCP, RGCP24, RGCPR; the single changes RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPTHA, RGCPCAM, RGCPYSU, RGCPYSO; the option sets RGCPOV, RGCPOFF, RGCPSST, RGCPRE, RGCPRRE; RGCPSST's parts RGCPSUS, RGCPSUD, RGCPSUT, RGCPSUSD, RGCPSUST, RGCPSUDT; RGCPOV's parts RGCPCDLW, RGCPCDRAD, RGCPCDCU, RGCPCDPBL, RGCPCDBS; RGCPOFF's switches alone RGCPOSCU, RGCPOSGW, RGCPOSCLD, RGCPOSALB, RGCPOSSNO; the limited area RGCPL, RGCPLR; the MYNN sets RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT, RGMY2 |
| Column checks | `fp32_thompson_column`, `fp32_mynn_column`, `fp32_cam_column`, `fp32_gf_satvap` (MPAS's own scheme code built with MPAS single's flags) |
| Variable resolution (1.2) | RGV48 and RGV48L on x5.30210 with `mesoscale_reference` on one rank. See [restart gap](#known-gaps). |
| Year end (1.2) | RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE ([the year end](#the-year-end)) |
| Several ranks (1.2) | `cppmpas_fp32_mpi` against MPAS single on the same [ranks and partitions](FP32_PLAN.md#several-ranks) |

**CUDA.** One-rank real-data and SCLES / SCTKE comparisons have GPU counterparts. Both backends
share the RGIAU links fixture. MW, JW and SC have separate GPU tests. Direct comparisons with CPU FP32
include steps and, among real-data cases, the initial states of RG, RGCP and RGV48.
`gpu_device_fp32` checks device execution. `gpu_libm_fp32` and `gpu_cmp32_fp32` compare device results
with the host. `gpu_no_fp_minmax_fp32` checks for float `min` / `max` instructions.
`gpu_no_approx_fp32` scans selected PTX opcodes. It skips all `div.approx` and `rcp.approx` instructions
and cannot rule out CUDA math implemented with ordinary IEEE operations. `gpu_host_libm_fp32` screens
[listed float and vector imports](FP32_PLAN.md#how-cppmpas-builds-it). System operations such as `sqrtf` and
`fmodf` remain allowed. At `058745a` there were 409 FP32 GPU tests:
6 checks, 34 MW / JW / SC tests, 14 SCLES / SCTKE twins and 355 real-data twins; the table below is 1.1.0's. Since
1.2, `cppmpas_fp32_mpi_gpu` runs the `gpu_fp32_mpi_*` tests; the 1.2 runs are under
[CUDA for the 1.2.0 release](#cuda-for-the-120-release).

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

**Refused in FP32.** Examples include `err_fp32_*`, `fp32_mpi_err_*` and unit tests. Some checks cannot
be reached in isolation. 1.1.0 ran FP32 on one rank. Since 1.2
`cppmpas_fp32_mpi` runs 2 and 4 ranks under the rules below.

| Refused | Why |
| --- | --- |
| MPI rank counts outside 1, 2 and 4, or `--partition` on one rank | Further scheme, mesh and backend restrictions apply. See [MPI comparisons](FP32_PLAN.md#several-ranks) and [accepted gaps](#known-gaps). |
| A variable-resolution mesh (meshDensity other than 1) without mesoscale_reference, with lateral boundaries, or on several ranks | The single references RGV48 / RGV48L run mesoscale_reference on x5.30210 on one rank without boundaries. See [additional scheme exclusions](STATUS.md#mesh-and-clock-limits). |
| Since 1.2: with `config_h_ScaleWithMesh`, a meshDensity other than 1 in the third scalar tail cell of the mesh scaling (nCells % 4 = 3), or anywhere on a mesh of fewer than 4 cells | RGV48 (30,210 cells, tail 2) runs the 4-lane `powf` and two tail cells (`unit_fp32_mesh_scaling_tail`). |
| Since 1.2: on a spherical mesh, a cell with fewer than 4 or more than 7 edges; since 1.2.1 fewer than 5 | The deformation weights' `cosf` / `sinf` lanes: the references run cells of 5, 6 and 7 edges (`err_fp32_nedges_3`, `err_fp32_nedges_4`, `err_fp32_nedges_8`). |
| A physics suite with fewer than 18 owned cells per rank, a level count other than 55 or an unsupported tail. Kessler requires at least four owned cells per rank, tail 0 and 40 levels. | The tail is `nCellsSolve % 4`. Without lateral boundaries, suite tails are 2 on one rank, 1 on two ranks and 0 or 1 on four ranks. With boundaries, tails are 1 on one rank and 1 or 2 on four ranks. Two ranks with boundaries are refused. |
| The longwave radiation, the microphysics or the land surface `off` (RGXLW .. RGCPXLSM) | FP64 references only. |
| The soundings, the ozone climatology off | No single reference. |
| The cloud overlap, greenness, microphysics-top and `config_n_microp` options (RGOVL*, RGGRN, RGMPT, RGNMIC) | No single reference. |
| Since 1.2, one-rank cold starts with nonzero initial `nwfa` or `nifa` in aerosol-aware Thompson (RGTHAG, RGCPTHAG) | The FP32 GOCART comparison is RGTHAGP4, `mesoscale_reference` on four CPU ranks (`mpas842-sgl-rgthagp4-001`, `err_fp32_gocart`, `fp32_mpi_gocart_accepted`). Since 1.2.1 a one-rank restart from a checkpoint whose `nwfa2d` is not that of MPAS's aerosol profiles is refused too (`err_fp32_gocart_restart`). |
| Since 1.2: a `config_len_disp` beyond the float range | `err_fp32_len_disp`. |
| Since 1.2: a restart from an FP64 checkpoint | The reader opens the file, checks `Time` and rejects `NC_DOUBLE` for `u` before loading fields. 1.1.0 stopped with a NetCDF type error in a Noah-MP restart (`err_fp32_restart_fp64`). |

Since 1.2 the fine-grid thresholds (New Tiedtke's 15 km, the surface layers' 5 km, MYNN's 12 km) take the drivers'
own float `dx`, the smaller of the scalar and the 4-lane `powf`: a double `pow` rounded to float can lie one float
above 15 km where a lane gives one below (`err_fp32_min_dx_lane`).

**Accepted in FP32 without a single-precision run of exactly that configuration**, as in FP64 ([STATUS](STATUS.md)):
examples include alternate meshes (RG120, RG120L, RGCP120 have FP64 references), free clocks and time steps
(RGLY, RGXT have FP64 references), and [year-end sets](#the-year-end) on other dates or meshes subject to
the remaining guards. See [known gaps](#known-gaps).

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
| GPU mutant 112 | At `eeab4b21` on `sm_120` with CUDA 13.0.88, replacing FP32 `fmax0_src` with a conditional passed `gpu_no_fp_minmax_fp32`. The catalog classifies it as equivalent for this toolchain. The scan checks instructions, leaving numerical equivalence unproven. The `sm_80` sweep omitted 112. |
| GPU architectures of 1.2 | At `eeab4b21` the `sm_120` FP64 case results cover the [name filter](#cuda-for-the-120-release), excluding `mpi_gpu_*`. See that section for separate FP32 results and `sm_80` coverage. |
| GPU mutant 10 | It sets `CMAKE_CUDA_FLAGS_RELEASE` in `CMakeLists.txt`, which a CUDA configure refuses since 1.2, so `tests/gpu_mutation_check.py` reports it as not building rather than as killed; the harness has no marker for an expected configure failure. CPU mutant 1356, the same edit, is killed by `unit_cmake_flag_vars`. |
| CPU mutation sweep | No full CPU sweep of mutants 0-1311 has run since 1.1.0. 28 fragments were stale for the 1.2.0 release ([mutation tests](#mutation-tests-for-the-120-release)) and 39 are for 1.2.1 and 1.2.2 ([1.2.1 mutants](#mutation-tests-for-the-121-release)). |
| MYNN with NaN or signed zeros | Since 1.2 MYNN's `min` / `max` and negations take MPAS's operand order also where a NaN or a signed zero decides the result (read from the reference objects; finite results unchanged). Still different from MPAS for a NaN's sign or for which of two NaNs survives: `theta_m` and `qfx` at some levels, the FP32 `u` / `v` edge tendencies, closure 3.0 with the TKE budget, and set B. The variable-against-variable `min` / `max` sites (about 230 per precision) and the order of commutative additions and products are not audited for NaN. |
| Internal fields in custom output | For [requested writes](#refusals-added-in-12) outside the default streams, `kPoolFieldsOutsideDefaultStreams` allows 65 pool fields when allocated. Of these, MYNN's budget fields `dqke`, `qbuoy`, `qdiss`, `qshear` and `qwt` are compared with MPAS (the RGMY* history streams, `write_fields_port_pool`), and the UGWP orographic statistics are the values read from the input; the others (radiation fluxes, `cldfrac`, `kzh` / `kzm` / `kzq`, `refl10cm`, `rre_*`, `taod*`, ...) are written by no reference stream; [on several ranks](#refusals-added-in-122) some of them are refused since 1.2.2. See [attribute handling](#field-attributes). |
| Field-attribute refusals | The refusals of a NUL, of text longer than 512 bytes and of a `_FillValue` of the wrong type or length have no test; the refusal of a number for a text attribute has (`err_field_atts_numeric`, `err_field_atts_numeric_later`). |
| Constitution rule 4 (from 1.2) | The [active-effect requirement](#the-claim) applies from 1.2. Version 1.1.0 is not yet audited value by value against this rule. Unproven under it: a tested change on another quasi-uniform mesh size, the free clock and time-step options, the accepted inputs below, the [stale mutants](#mutation-tests-for-the-120-release), and any accepted option value whose case has no mutant that fails on it. No test distinguishes CAM's FP32 four-lane rule for `lnpint` / `lnpmid` from the two-lane rule or distinguishes Thompson's FP32 reflectivity log grouping ([FP32 plan](FP32_PLAN.md)). |
| Accepted inputs without exact comparisons | Examples in both precisions include a step longer than an alarm interval, variable-resolution restarts or additional allowed options, Noah with 5–8 soil levels, and Noah-MP `soil = 3` with `nSoilComps` present but `soilcomp` absent. The [year-end checks](#the-year-end) leave some other years and meshes open. |
| IAU | With the 21,600 s window, `nsteps_iau = lround(21600 / dt)` is zero for `dt > 43200` s. At 43,200 s it rounds to one. The zero-step case remains open. |
| Small physics ranks | FP64 can accept fewer than 18 cells on one rank. MPI checks every rank, and [FP32](#fp32) enforces the minimum even on one rank. |
| GPU mutation coverage | UGWP, RGCPTHA and the MYNN option arithmetic lack dedicated GPU mutants. `gpu_hardening_mynntd` targets the MYNN top-down vertical bound. It does not test sensitivity to changes in the arithmetic. |
| GPU memory on shared or partitioned GPUs | A review lists robustness gaps in the GPU memory handling, not in the results: the RRTMG chunk buffer can exceed 2 GiB in one allocation, the per-rank share assumes ranks map to devices by local rank (MIG or per-rank `CUDA_VISIBLE_DEVICES` can break it), the managed cache is not released before some device allocations, and UGWP / NGW reserve a large CUDA stack. These can stop a run with an out-of-memory error; they do not change bits. |
| GPU stack check | `stack_fits` refuses a stack reservation larger than a rank's share of the device. It is unit-tested, but no GPU run reaches its refusal. The managed cache's per-rank limit is unit-tested only. |
| A 4-rank report check | In `mpi_gpu_dycore_RGP4_budget`, interleaved report lines can hide a rank and fail the check even when outputs match. The in-tree wrapper runs the command once and propagates failures. |
| FP32 scope | 1, 2 or 4 ranks; the FP32 refusals are listed under [FP32](#fp32), and the open items on several ranks in the [FP32 plan](FP32_PLAN.md#several-ranks). |
| MPI rank counts | Comparisons use the reference partition on two or four ranks. Two-rank cases are MW, JW, SC, RG, RG24 and RGR24. |
| MPI with CUDA scope | MW, JW and SC without restart, RG, RG24 and RGR24 (`mesoscale_reference` with its own schemes) on 2 and 4 ranks, RGCP on 4 ranks; since 1.2 the same cases in FP32 (`cppmpas_fp32_mpi_gpu`). All ranks shared one GPU. No run used several GPUs. |
| Mesh sizes | Meshes in the suite include x1.10242 (10,242 cells, 240 km), x1.40962 (40,962 cells, 120 km), x5.30210 (30,210 cells, 240-48 km), a 3,621-cell regional mesh, and the idealized mountain-wave and supercell meshes. No larger mesh is in the suite. |
| Variable resolution | FP64 comparisons cover x5.30210 with `mesoscale_reference` on one rank. See [FP32 additions](#fp32). There is no restart reference. MPAS restarts its physics alarms at the checkpoint, so the continuous forecast cannot stand in for a restart comparison. |
| Forecast length | See [year-end durations](#the-year-end). The 48 h group includes RGSST, RGCPSST, their four-rank runs and RG120L. |
| Thompson's cloud drop bins | Where rain or snow collects cloud water whose median volume drop diameter is 101 µm or more, MPAS reads its collection-efficiency tables `t_Efrw` / `t_Efsw` (100 bins of 1 µm) out of bounds (`module_mp_thompson.F:1994`, `:2183`) and its result is undefined. CPPMPAS reads out of bounds there too, without a message. A stop at that condition needs a change of device code and is planned for 1.3.0. |
| Order of variables in restart files | A restart file written by a physics run holds the same variables, dimensions, types, attributes and values as MPAS's, but the variables and dimensions are not in MPAS's order. Found after 1.2.0; the comparator pairs variables by name and did not check the order. Reading by name is not affected. |
| GPU coverage gaps | 1.2.1's GPU session ran the new cases and the tests of the changed device code, not the full GPU suite, and only on `sm_80` ([CUDA for 1.2.1](#cuda-for-the-121-release)). RGXT lacks a GPU test. See the [RGCPTHAG cold-start check](#refusals-added-in-12). MPI GPU comparisons exclude RGTHAGP4 and RGCP24P4. The free clock allows RGCP24P4. The FP32 host checks of `0f8ff008`, never run on a GPU in 1.2.0, passed with the GPU executable in 1.2.1's session. |
| Combinations | Cases compare individual changes or specified groups. Acceptance does not establish agreement for other combinations, free clocks or different meshes. |
| Debug outputs | `cppmpas`'s `state.*.nc` dumps (the tests' field files) carry no `config_*` attributes. `CPPMPAS_RADIATION_DUMP` (the radiation-replay test's dump) names its file by the time only, so on several ranks the ranks write the same file. Neither changes a result. |

See the case catalog for the options and limits of each case. [Case catalog](STATUS.md) ·
[Reference releases](REFERENCES.md)
