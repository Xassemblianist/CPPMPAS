# CPPMPAS

A C++20/CUDA port of MPAS-Atmosphere v8.4.2. CPPMPAS is **bit-identical** (tolerance 0) to the pinned FP64
Fortran reference in the verified configurations below. The project is in pre-release development (version 0.0.1).

CPPMPAS is the sister project of [CPPWRF](https://github.com/Xassemblianist/CPPWRF), a C++20/CUDA port of WRF-ARW 4.8.0.
Its CPU and CUDA builds match the gfortran 14.2 and glibc 2.41 references at tolerance 0 in verified configurations.
The FP64 reference uses WRF `-r8` (`real*8`). The FP32 identity reference uses the default WRF `real*4` build.
The [CPPWRF changelog](https://github.com/Xassemblianist/CPPWRF/blob/main/CHANGELOG.md) lists v1.6.2.
CPPWRF v1.6.1 passed 465 CUDA FP64 checks and 63 CUDA FP32 identity checks on Colab G4, and all 40 CPU CI jobs.
CPPWRF v1.6.0 passed 567 CPU suite checks (519 FP64 and 48 FP32).
[CPPWRF verification results](https://github.com/Xassemblianist/CPPWRF#how-it-is-verified)

## Status

On `main` (`6fb43ae`), the CPU and CUDA FP64 builds are bit-identical (tolerance 0) to MPAS-Atmosphere 8.4.2 for
the cases below. The reference was built with gfortran 14.2, `-O3 -fdefault-real-8 -fdefault-double-8`, on glibc 2.41
and run on one rank. The real-data references use the Intel `libmvec` preload.

The preload is part of the reference. Unmodified MPAS itself gives different results on Intel and AMD CPUs, because
glibc's vector `log` uses `rcpps`, whose result differs between the two vendors. The RG references
`mpas842-dbl-rg-001` and `-002` (AMD) differ from `-003` (Intel). With the preload, Intel and AMD runs match
in the RG reference cross-check. See [docs/REFERENCES.md](docs/REFERENCES.md).

- **RG24.** The 24 h real-data forecast on the x1.10242 mesh uses the full `mesoscale_reference` suite. Both
  builds match `mpas842-dbl-rg24-001` bit for bit across all 19 history, diagnostics and restart files and
  all 2168 variables. The comparison excludes only the value of the random `file_id` global attribute.
  It compares the attribute's presence, type and position, and it compares `parent_id`.
- **GPU.** At `6fb43ae`, all 2,067 GPU tests passed on an NVIDIA A100-SXM4-40GB (`sm_80`), including RGTHA's
  steps, forecast and restart. The Release build used nvcc 13.0 and g++ 14.4. The run used CUDA runtime 13.0,
  CUDA driver API 13.1 and driver 590.48.01. See [verification results](docs/VERIFICATION.md).
  The dycore, physics schemes, radiation kernels and diagnostics kernels run on the device. Physics
  initialization, the greenness update, scalar solar setup (`radconst`), the isobaric level arrays,
  the `refl10cm_1km_max` reset, the clock and stream I/O (including LBC and surface updates) run on the host.
  See [tests/gpu_test.py](tests/gpu_test.py).
- **GPU timing.** On one A100-SXM4-40GB VM, CPPMPAS `c072a36` ran the 6 h RG120 and RGCP120 forecasts
  6.4× and 3.3× as fast as earlier CPPMPAS `ab21efb`, respectively. Each comparison uses the mean of
  three whole-run wall times with history and diagnostics output enabled.
  See [timing conditions and results](tools/timing/README.md#cppmpas-a100-timing).
- **RG.** Both builds match `mpas842-dbl-rg-004` for the checked fields at steps 0 through 10 and all
  702 variables in the 5 forecast stream files.
- **RGCP, RGCP24.** RG and RG24 with the `convection_permitting` suite (Thompson, Grell-Freitas, MYNN
  PBL and surface layer, YSU GWDO, Noah, RRTMG). The CPU build matches `mpas842-dbl-rgcp-001` in every field at
  steps 0 through 10 and in all 749 variables of its 5 forecast stream files, and `mpas842-dbl-rgcp24-001` in all
  19 history, diagnostics and restart files and 2227 variables. The CUDA build matches the same references
  (RGCP's steps, forecast checkpoint, histories and streams, and RGCP24's 19 files and 2227 variables),
  with the schemes' level arrays in a device work buffer (`src/core/column_work.hpp`). Both builds also match the
  checked steps and 24 h forecast of RGCP120 on x1.40962 against `mpas842-dbl-rgcp120-001`.
- **RGCPR (restart with `convection_permitting`).** RGCP24's forecast restarted from its 12:10 checkpoint to
  24:00 with the trial's Thompson tables. The CPU build matches `mpas842-dbl-rgcpr-001` in all 967
  variables of its 7 stream files (history and diagnostics at 15:10, 18:10 and 21:10, restart at 24:00). A
  `convection_permitting` restart is accepted with RGCP24's options only; the overrides stay refused.
- **RGKF (Kain-Fritsch).** RG's mesh with MPAS's generated default namelist and streams and
  `config_convection_scheme = 'cu_kain_fritsch'` (CPPWRF's Kain-Fritsch kernel with MPAS's parameters,
  `src/physics/cu_kf.hpp`). Against `mpas842-dbl-rgkf-001`: steps 0 through 10 (165 variables), the 24 h forecast
  (16 files, 2074 variables) and the restart run from the 12:00 checkpoint (9 files, 1131 variables).
- **RGNMP (Noah-MP).** The same set-up with `config_lsm_scheme = 'sf_noahmp'` as the only physics override and
  the 23 `config_noahmp_iopt_*` options at their Registry defaults. Both builds match `mpas842-dbl-rgnmp-001` at
  steps 0 through 10, in the 24 h forecast and in the restart run from the 12:00 checkpoint.
- **RGCFT (Thompson cloud fraction).** RG's mesh with MPAS's generated default namelist and streams and
  `config_radt_cld_scheme = 'cld_fraction_thompson'` (`cal_cldfra3`, `src/physics/mp_thompson_cldfra3.hpp`, which
  also changes the radiation's cloud water and ice). Against `mpas842-dbl-rgcft-001`: steps 0 through 10, the 24 h
  forecast and the restart run from the 12:00 checkpoint.
- **RGSFC (MM5 surface layer).** The same set-up with `config_sfclayer_scheme = 'sf_monin_obukhov'` (the original
  MM5 Monin-Obukhov scheme of `module_sf_sfclay.F`, `src/physics/sf_sfclay.hpp`). Against `mpas842-dbl-rgsfc-001`:
  steps 0 through 10, the 24 h forecast and the restart run from the 12:00 checkpoint.
- **RGTDK (original Tiedtke).** RG's mesh with MPAS's generated default namelist and streams and
  `config_convection_scheme = 'cu_tiedtke'` (CPPWRF's Tiedtke column kernel with MPAS's -O3 exp lanes and MIN / MAX
  order, `src/physics/cu_tiedtke.hpp`, under MPAS's own `cu_tiedtke` wrapper). Against `mpas842-dbl-rgtdk-001`:
  steps 0 through 10 (165 variables), the 24 h forecast (16 files, 2068 variables) and the restart run from the
  12:00 checkpoint (9 files, 1128 variables).
- **RGSST (surface updates).** With `config_sst_update`, `config_sstdiurn_update` and `config_deepsoiltemp_update`
  enabled, both builds match `mpas842-dbl-rgsst-001` at steps 0 through 10, in the 48 h forecast and in the restart
  run from 24:00. The periodic `surface` stream reads `sst` and `xice` from one file at an interval that is a
  whole multiple of the time step (6 h in the reference).
- **RGOV (physics intervals and buckets).** The LW radiation, SW radiation, convection and PBL intervals are
  01:00:00, 00:20:00, 00:30:00 and 00:24:00, respectively. Bucket rollover uses 00:50:00, 2 mm for each rain bucket
  and 5e6 for the radiation bucket. Both builds match `mpas842-dbl-rgov-001` at steps 0 through 10, in the 24 h
  forecast and in the restart run from 12:00.
- **RGOFF (scheme and surface switches).** Convection, GWDO and cloud fraction are set to `off` (cloud fraction
  resolves to `cld_incidence` with radiation active), `config_sfc_albedo` and `config_sfc_snowalbedo` are false,
  and `config_ysu_pblmix` is true. Both builds match `mpas842-dbl-rgoff-001` at steps 0 through 10, in the 24 h
  forecast and in the restart run from 12:00.
- **RGTHA (aerosol-aware Thompson).** RG's mesh with MPAS's generated default namelist and streams and
  `config_microp_scheme = 'mp_thompson_aerosols'`: MPAS's Thompson scheme with its aerosol-aware paths (droplet
  activation from `CCN_ACTIVATE_DATA`, DeMott and Koop ice nucleation, wet scavenging, `src/physics/mp_thompson.hpp`),
  the scalars `nc`, `nifa`, `nwfa`, MPAS's initial aerosol profiles, and the RRTMG shortwave aerosol optics of
  `aer_opt = 3` (`gt_aod`, `calc_aerosol_rrtmg_sw`, `src/physics/ra_rrtmg_sw_aerosols.hpp`). Against
  `mpas842-dbl-rgtha-001`: steps 0 through 10 (220 variables), the 24 h forecast (16 files, 2121 variables) and the
  restart run from the 12:00 checkpoint (9 files, 1162 variables).
- **RGRE, RGCPRE (the microphysics' effective radii).** `config_microp_re = true`: the microphysics computes
  `re_cloud`, `re_ice` and `re_snow` (WSM6's `mp_wsm6_effectRad_run`, `src/physics/module_mp_wsm6.cpp`; Thompson's
  `calc_effectRad`, `src/physics/mp_thompson.hpp`) and RRTMG LW and SW use them instead of their own radii, with the
  snow in the cloud optics (`inflg = iceflg = 5`, `src/physics/module_ra_rrtmg.cpp`). RGRE is RG's mesh with MPAS's
  generated default namelist and streams (WSM6); against `mpas842-dbl-rgre-001`: steps 0 through 10 (165
  variables), the 24 h forecast (16 files, 2068 variables) and the restart run from the 12:00 checkpoint (9 files,
  1128 variables). RGCPRE is RGCP24 with the same option (Thompson); against `mpas842-dbl-rgcpre-001`: steps 0
  through 10 (187 variables) and the 24 h forecast (19 files, 2227 variables). A convection_permitting restart with it
  is refused, as without it.
- **RGR (restart with physics).** A restart run with `mesoscale_reference` physics from the 01:10 checkpoint
  matches `mpas842-dbl-rgr-001` in all 712 variables of its 5 stream files (history and diagnostics at 02:00 and
  02:50, restart at 02:10) on the CPU and the GPU. RGR24, the long restart from RG24's 12:10 checkpoint to 24:00,
  matches `mpas842-dbl-rgr24-001` in all 920 variables of its 7 stream files (history and diagnostics at 15:10,
  18:10 and 21:10, restart at 24:00) on the CPU and the GPU. In `mpas842-dbl-rgr-001`, 45 of the 99 history
  variables at 02:00 differ between MPAS's restart and uninterrupted forecast. The reference's `RGR/continuity.txt`
  records this comparison. The restart resets the alarms to 01:10, so radiation runs at 01:10 and 01:40
  instead of 01:30. [RGR reference recipe and results](https://github.com/Xassemblianist/cppmpas-data#restart-reference)
- **Device MIN / MAX.** nvcc can compile a C++ selection with a constant operand to PTX `min.f64` / `max.f64`, which
  order -0.0 below +0.0, unlike the CPU's `minsd` / `maxsd`. `src/core/minmax.hpp` provides PTX `setp` + `selp`
  selections that preserve operand order. `gpu_no_fp_minmax` checks the CUDA library and `cppmpas_gpu` for
  floating-point min / max instructions in SASS and in PTX when present.
- **Idealized cases.** MW (mountain wave), JW (Jablonowski–Williamson baroclinic wave) and SC (supercell with
  Kessler microphysics) match on the CPU and GPU for the 57 initdump fields per case, the tested initial
  restart-stream fields, and the checked fields at steps 0 through 10.
  - MW matches the checked output fields at 30 and 60 min and the restart fields at 00:30:06. A run that
    reads that restart matches the checked output fields at 01:00:00.
  - JW matches the checked output fields at 24 h and the restart fields at 24:07:30.
  - SC matches the checked output fields at 30 min and the restart fields at 00:30:03.
- **RG120, RGV48.** Both builds match steps 0 through 10 and the forecast streams on the 120 km x1.40962
  mesh (RG120) and the 240–48 km x5.30210 variable-resolution mesh (RGV48), and the longer forecasts RG120L
  (48 h) and RGV48L (12 h). With `config_h_ScaleWithMesh = .true.`, the port refuses an odd number of cells
  when the last cell's `meshDensity` differs from 1.
- **RGL (limited area).** Both builds match steps 0 through 10 and the 24 h forecast against `mpas842-dbl-rgl-001`
  on a 3,621-cell region cut from x1.40962. The CPU also matches the checked initial fields. With
  `config_apply_lbcs = .true.`, the `lbc_in` stream requires `packages="limited_area"`,
  `filename_interval="input_interval"` and an input interval that is a whole multiple of the time step (6 h in RGL).
  The port refuses lateral boundaries with restart runs, coupled dynamics and transport, or scalar advection disabled.
- **MPAS's own default configuration (RGDEF, RGDT; both builds).** `cppmpas run` takes the namelist.atmosphere and
  streams that MPAS's `namelist_gen` and `streams_gen` generate (dt 720 s, `config_len_disp` from the mesh, 6 h
  history, 3 h diagnostics, the daily restart) on the x1.40962 mesh, changed only in the start time and a 24 h run,
  and matches `mpas842-dbl-rgdef-001` in every file and variable; RGDT (dt 480 s, a 09 UTC start) matches
  `mpas842-dbl-rgdt-001`. `config_dt` takes whole seconds from 1 to 86400, the start time is
  `YYYY-MM-DD_hh:mm:ss` with valid fields (February 29 is refused), and the run duration takes `[D_]hh:mm:ss`,
  `mm:ss` or `ss` and must cover a positive whole number of steps. `config_len_disp` takes any finite value (zero
  or negative uses the mesh's `nominalMinDc`), `config_block_decomp_file_prefix` takes any quoted string (unused on
  one rank), and the output intervals can vary. Physics schemes may be named explicitly when both the resolved
  schemes and the surface-layer package match a verified configuration (src/core/namelist.cpp). Every other
  namelist value still needs a verified port.
- **Refused configurations.** The port refuses `config_start_time = 'file'` and `config_stop_time` other than
  `'none'`. With `mesoscale_reference`, the RGSST switches, RGOV intervals and RGOFF switches are each accepted
  only as a complete set, one set at a time. RGKF, RGNMP, RGCFT, RGSFC, RGTDK and RGTHA each change one scheme
  in that suite, and `config_microp_re = true` (RGRE; with `convection_permitting`, RGCPRE) is one more single change.
  The port refuses combinations of these changes with one another or with the RGSST, RGOV or RGOFF sets. Both real-data suites require microphysics, PBL, longwave and shortwave radiation, the land surface and
  the surface layer. `convection_permitting` also requires convection, GWDO and cloud fraction. It refuses DA
  cycling, surface updates, non-default physics intervals, bucket rollover and fixed albedos.
- **CPU suites.** With the Intel `libmvec` preload, run `ctest -LE long` and `ctest -L long` for the short and
  long suites, respectively. The CPU build skips the GPU tests.

Open work includes MPI and multi-GPU runs, and performance work.

## Build and tests

Build with a C++20 compiler, CMake 3.24 or later, NetCDF-C development files and Python 3.
For the CUDA executable, add `-DCPPMPAS_ENABLE_CUDA=ON` and use CUDA Toolkit 12.1 or later.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

The full CPU suite uses Debian 13 (glibc 2.41, g++ and gfortran 14.2), Python 3 with `netCDF4` and `numpy`,
and an x86-64 CPU with AVX2 and FMA. Install a comma-decimal locale such as `de_DE.UTF-8` for
`unit_namelist_locale`. See [ci/Dockerfile](ci/Dockerfile) and [ci/debian-packages.txt](ci/debian-packages.txt).

[ci/data.sh](ci/data.sh) fetches and verifies data from [ci/data.tsv](ci/data.tsv). Use GitHub CLI and zstd.
From the repository root, fetch the common inputs and then each reference tag needed by the tests you select.
For example:

```bash
data="$PWD/../cppmpas-test-data"
ci/data.sh fetch common "$data/download-common"
ci/data.sh extract common "$data/download-common" "$data"
tag=mpas842-dbl-rg24-001
ci/data.sh fetch "$tag" "$data/download-$tag"
ci/data.sh extract "$tag" "$data/download-$tag" "$data"
```

Configure the test data paths as in [ci/build.sh](ci/build.sh):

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
Set `mvec` to the absolute path to that directory. Build and load the preload as in
[ci/build.sh](ci/build.sh) and [ci/run_tests.sh](ci/run_tests.sh).

```bash
(cd "$mvec" && sha256sum -c SHA256SUMS)
g++ -std=c++20 -O2 -ffp-contract=off -fPIC -shared -I "$mvec" \
  "$mvec/tests/phys/libmvec_intel.cpp" -o "$PWD/build/libmvec_intel.so"
LD_PRELOAD="$PWD/build/libmvec_intel.so" ctest --test-dir build --output-on-failure -LE 'long|gpu'
LD_PRELOAD="$PWD/build/libmvec_intel.so" ctest --test-dir build --output-on-failure -L long -LE gpu
```

### CPU suite on GitHub runners

The workflow [`cpu_suite`](.github/workflows/cpu_suite.yml) runs the CPU suite in the Debian 13 image of the
references (glibc 2.41, gcc and gfortran 14.2). It builds the Release CPU build and the Intel `libmvec` preload, and
fetches every input from cppmpas-data. Each input is checked against its SHA-256 in [ci/data.tsv](ci/data.tsv).
Only the small, often used inputs are kept in the Actions cache; a test job downloads every input the cache does not
give from its release, so an evicted cache entry never fails a run. The tests are split into parallel jobs ([ci/plan.py](ci/plan.py)), and ctest runs under the
preload:

```bash
gh workflow run cpu_suite.yml -f ref=main -f labels=all   # or use labels=short or labels=long
gh run list --workflow cpu_suite.yml -L 1
```

The run fails if any test fails or does not run. The `summary` artifact lists the counts per label and every
failing test. This is a CPU build, so the GPU tests exit 77; they are counted as skipped, never as passed. Pushes to
`main` run `all`.

Maintainers with release-upload access to `Xassemblianist/cppmpas-data` can test an unpushed commit with
[tools/ci/ci_submit.sh](tools/ci/ci_submit.sh).

```bash
tools/ci/ci_submit.sh [COMMIT] [--labels short|long|all] [--no-wait]
```

It uploads a git bundle of the commits `origin/main` lacks to the `jobs` release of cppmpas-data under a unique
name, starts `cpu_suite` with it (the build job checks its SHA-256 and checks the commit out,
[ci/fetch_bundle.sh](ci/fetch_bundle.sh)), waits, prints the summary and deletes the bundle whatever the outcome.

Only the workflow file (and `ci/fetch_bundle.sh`) comes from the workflow's ref (`--workflow-ref`, default `main`).
Everything else in `ci/` comes from the commit under test: the image, the build, the plan with `ci/data.tsv` and
`ci/costs.tsv`, the data checks, the test runner and the summary. So a commit that adds a reference release to
`ci/data.tsv`, or changes the planner, is tested as it is. The workflow file keeps its own checks: the image's
SHA-256, and a verdict that reads every JUnit result itself (each selected CPU test passed, each GPU test skipped, at
least one CPU test, every job succeeded).

## Run

This example runs RG24 with the data paths above. Use `build/cppmpas_gpu` for the CUDA build.

```bash
ref="$data/refs/mpas842-dbl-rg24-001/RG24"
build/cppmpas run "$ref/init/x1.10242.init.nc" "$data/run-rg24" \
  --namelist "$ref/forecast/namelist.atmosphere" \
  --streams "$ref/forecast/streams.atmosphere" \
  --scalars qv,qc,qr,qi,qs,qg --every 0 \
  --tables "$data/mpasbuild/tables" --rrtmg "$data/rrtmg"
```

Keep the stream lists next to `streams.atmosphere`. With `--streams`, the namelist sets the run duration.
Use the scalar list for the chosen namelist. For `mp_thompson` or `mp_thompson_aerosols`, also pass
`--thompson` with the matching reference's Thompson tables directory.

## Goal

- Reproduce the pinned MPAS-Atmosphere v8.4.2 FP64 reference (gfortran 14.2 and glibc 2.41) bit for bit in
  verified configurations. Check fields and output times at tolerance 0.
- Fast on NVIDIA GPUs, from one GPU to several (MPI), without giving up identity.
- One code base for CPU and GPU, readable C++ with the Fortran routine it reproduces named at each port.

## Plan

Steps 2–5 are complete for the verified FP64 cases above. Step 1's source mapping is complete. Benchmarking
MPAS with OpenACC remains open.

1. **Feasibility map.** Which MPAS-Atmosphere physics schemes are the WRF schemes CPPWRF already reproduces, which
   differ, and what the unstructured Voronoi-mesh dynamical core (data layout, halos, the split-explicit solver) needs.
   Measure the reference model's CPU and GPU (OpenACC) performance on standard meshes.
2. **Reference and harness.** A reproducible build of the pinned MPAS release, reference runs, and the comparison
   harness (CPPWRF's exact comparator and mutation-tested checks, adapted to MPAS's mesh files and streams).
3. **Mesh and I/O.** Reading MPAS meshes and initial conditions, writing output MPAS tools read.
4. **Dynamical core.** The atmosphere solver on the CPU in FP64, identical to MPAS real\*8, then on the GPU.
5. **Physics.** The physics suites, reusing CPPWRF's verified ports where MPAS calls the same code.
6. **FP32 identity, multi-GPU, performance.**

## MPAS-Atmosphere v8.4.2 and CPPWRF

- The `mesoscale_reference` schemes have CPPWRF counterparts. CPPMPAS verifies the MPAS wrappers and
  pinned MMM-physics versions against MPAS output.
- The `convection_permitting` suite uses MPAS's WRF-v4.1.4-based Thompson scheme, its Grell–Freitas wrapper
  and MMM-physics MYNN. These have MPAS-specific ports.
- Shared physics takes MPAS constants as parameters where needed. For example, MPAS uses gravity of
  9.80616 m s⁻² and WRF uses 9.81 m s⁻².
- CPPMPAS reads MPAS mesh, initial-condition and lateral-boundary files. Its split-explicit solver preserves
  the order of the edge sums on MPAS's unstructured Voronoi C-grid.

## Method (from CPPWRF)

- The reference is the Fortran model as built and run under [Status](#status), including vectorised loops and the exact
  libm and libmvec routines it calls; GPU builds use device ports of the same glibc functions.
- Any difference is a bug until it is explained, and the explanation lands in the harness as a test.
- Ideas that would change results are kept for a separate fork.

## License

Copyright (C) 2026 Ömer Kaan Yılmaz. Project-owned CPPMPAS code is licensed under GPL-3.0-or-later; see [LICENSE](LICENSE). Third-party components—including MPAS-Atmosphere v8.4.2, NCAR MMM-physics, WRF-lineage modules, GNU C Library (LGPL-2.1-or-later), AER RRTMG (non-commercial), and UCAR Noah-MP (non-commercial)—remain under their upstream terms in [THIRD_PARTY.md](THIRD_PARTY.md), which includes a GNU GPLv3 section 7 additional permission for AER RRTMG and UCAR Noah-MP (as distributed with those modules, CPPMPAS may be used, modified, and redistributed free of charge, but not sold). MPAS-Atmosphere is developed by NCAR/UCAR and LANL/LANS; CPPMPAS is an independent port and is not affiliated with or endorsed by NCAR, UCAR, or LANS.

Upstream copyright notices, license texts, and derivative-work attributions for MPAS-Atmosphere, NCAR MMM-physics, WRF-lineage modules, AER RRTMG, UCAR Noah-MP, and glibc are recorded in [THIRD_PARTY.md](THIRD_PARTY.md) and in the SPDX headers of the derived files.

See [CONTRIBUTING.md](CONTRIBUTING.md) to contribute. Use [GitHub Issues](https://github.com/Xassemblianist/CPPMPAS/issues)
for questions and bug reports. See [SECURITY.md](SECURITY.md) for private vulnerability reporting.

## Author

Ömer Kaan Yılmaz
