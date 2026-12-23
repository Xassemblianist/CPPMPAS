# CPPMPAS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24886515.svg)](https://doi.org/10.5281/zenodo.24886515)

CPPMPAS is a C++20 port of MPAS-Atmosphere v8.4.2 in FP64 (`PRECISION=double`) and FP32 (`PRECISION=single`). One
source tree builds `cppmpas` for the CPU with optional OpenMP, `cppmpas_mpi` for several MPI ranks on the CPU,
`cppmpas_gpu` for one NVIDIA GPU, and `cppmpas_mpi_gpu` for several ranks on a GPU. The FP32 build makes separate
executables: `cppmpas_fp32` for the CPU, `cppmpas_fp32_gpu` for one GPU and, since 1.2, `cppmpas_fp32_mpi` and
`cppmpas_fp32_mpi_gpu` for several ranks. The GPU backend is CUDA.

This page describes the [1.2.2 release](CHANGELOG.md). It refuses a few settings that 1.2.1 accepted although no MPAS
run covers them, above all physics with a number of vertical levels other than 55 (Kessler: 40) or with a model top
other than 30 km (Kessler: 20 km), and changes no numerical code. 1.2.1 added to 1.2.0 the parts of three option sets,
each compared alone on one rank (RGOV's physics intervals and buckets, RGOFF's scheme and surface switches, RGSST's
surface updates), stricter input reading and review fixes. 1.2.0 added FP32 comparisons on two and four MPI ranks and
on a variable-resolution mesh, year-end cases and additional input checks.

`cppmpas run` reads MPAS initial-condition or restart NetCDF files, `namelist.atmosphere`, and `streams.atmosphere`.
It also reads lateral-boundary and surface-update files for the configurations that use them. It accepts CDF-1,
CDF-2 and CDF-5 inputs and writes history, diagnostics and restart streams in CDF-5. A restart checkpoint also
writes `restart_timestamp`.

CPPMPAS follows the same statement-by-statement method as its sister project, CPPWRF, a port of WRF-ARW v4.8.0.
[CPPWRF v1.8.1 release notes](https://github.com/Xassemblianist/CPPWRF/releases/tag/v1.8.1)

## What is claimed

The reference tests compare selected outputs with a pinned MPAS executable at tolerance 0.
Every compared value must match, including the sign of zero. See [what a pass establishes](docs/VERIFICATION.md#the-claim).

The reference recipe is MPAS-Atmosphere v8.4.2's own `gfortran` Makefile target with MPAS's own flags
(`PRECISION=double`: `-O3 -fdefault-real-8 -fdefault-double-8`), built with gfortran 14.2 in a Debian 13 container
(glibc 2.41) whose image and package snapshot are pinned, with nothing tuned. The FP32 reference is the same target
built with `PRECISION=single`.

- **FP64.** `cppmpas` is compared with the double-precision executable. Its vector math includes two-lane calls.
- **FP32.** `cppmpas_fp32` is compared with the single-precision executable, MPAS's default.
  Its vector math includes four-lane `powf` and two-lane double-precision logarithms.
  The FP32 build runs fewer configurations than the FP64 build (below).
- **The preload.** Unmodified MPAS gives different results on Intel and AMD CPUs, because glibc's vector `log`
  uses `rcpps`. The real-data references run with an Intel `libmvec` preload that provides the same vector `log`
  and `log10` on either vendor. See the [RG cross-check](docs/STATUS.md) and the
  [FP32 preload and recorded vendor pairs](docs/REFERENCES.md#single-precision-references).
- **Several ranks.** MPAS results can depend on the rank count and partition. Comparisons use the same
  rank count and partition as the reference.

## Status

- **1.2.2.** 1.2.1 with more settings refused ([which](CHANGELOG.md)). The release commit's own full CPU workflow is
  linked in the release notes. No GPU test was repeated: the device code is 1.2.1's.
- **1.2.1.** The full CPU workflow passed at `7b658117`
  ([7,175 CPU tests](docs/VERIFICATION.md#cpu-for-the-121-release): 3,388 short and 3,787 long).
  On an A100, the GPU tests of the new cases, of MYNN's cases and, for YSU, of RG and the new cases passed (1,640 FP64, 429 FP32);
  YSU's other cases and the rest of the GPU suite were not repeated ([CUDA for 1.2.1](docs/VERIFICATION.md#cuda-for-the-121-release)).
  The items below are 1.2.0's.
- **CPU.** At `0f8ff008`, all [5,661 CPU tests](docs/VERIFICATION.md#cpu-for-the-120-release) passed (3,203 short and 2,458 long).
  FP64 cases are listed [below](#what-is-ported). [FP32 comparisons](docs/VERIFICATION.md#fp32) include
  RGV48, RGV48L and five year-end cases (RGYE, RGCPYE, RGCPNMPYE, RGCAMYE and RGSSTYE).
- **MPI.** CPU comparisons use two or four ranks on the reference partition.
  See the [FP64 catalog](docs/STATUS.md) and [FP32 cases](docs/FP32_PLAN.md#several-ranks).
- **CUDA.** At `4bcb73ab` on a Colab A100 (`sm_80`), the [full GPU suite](docs/VERIFICATION.md#cuda-for-the-120-release)
  passed, including 86/86 year-end tests. FP32 passed 456/456 tests plus 65/65 in the MPI group.
  The later FP32 host checks for edge counts and minimum spacing ran on CPU alone.
- **Mutation tests.** The [1.1.0 sweep](docs/VERIFICATION.md#mutation-tests) left five survivors.
  Follow-up tests killed four and one was retired. See [1.2 additions and stale fragments](docs/VERIFICATION.md#mutation-tests-for-the-120-release).

## Limits

- **Mesh size.** See [mesh sizes in the suite](docs/VERIFICATION.md#known-gaps).
- **Vertical levels and model top.** 55 levels and a top at 30 km with a physics suite, 40 levels and a top at 20 km with
  Kessler, as in the references; others are refused ([since 1.2.2](docs/VERIFICATION.md#refusals-added-in-122)). The dynamics without physics is free
  (compared at 26 and 70 levels).
- **Ranks.** Use one rank without `--partition`, or two or four with a partition. Variable resolution requires one rank.
- **GPUs.** One GPU. No run has used several GPUs. HIP is not supported.
- **Combinations.** The [case catalog](docs/STATUS.md) describes individual changes and option sets.
  Startup checks allow some untested combinations. See [known gaps](docs/VERIFICATION.md#known-gaps).
  The parts of RGOV's, RGOFF's and RGSST's sets (1.2.1) are accepted on one rank only; RGOV's set and its parts
  only at `config_dt = 720` on a quasi-uniform mesh (their references run x1.10242).
- **FP32.** [Mesh and scheme checks](docs/VERIFICATION.md#fp32) depend on rank count, owned cells,
  vertical levels and lateral boundaries.
- **Year end.** [Calendar checks](docs/VERIFICATION.md#the-year-end) restrict physics configurations at
  sampled dates near New Year. A forecast ending at the boundary can pass.
- **Sandboxed runtimes.** Under a sandboxed container runtime such as gVisor, one managed allocation of 2 GiB or more
  can hang. Set `CPPMPAS_RRTMG_CHUNK=1024` there; the results are unchanged. [Known gaps](docs/VERIFICATION.md#known-gaps)
- **Custom output streams.** Requested writes depend on field allocation and the
  [pool field allow-list and comparison limits](docs/VERIFICATION.md#known-gaps).
- **Initialization.** `init_atmosphere` is not ported. Use MPAS's own; CPPMPAS reads its files unchanged.

## Quick build

Use a C++20 compiler, CMake 3.24 or later, NetCDF-C development files and Python 3. The comparison tool also
needs `netCDF4` and `numpy`. The CUDA build needs NVIDIA CUDA Toolkit 12.1 or later.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel

cmake -S . -B build-cuda -DCMAKE_BUILD_TYPE=Release -DCPPMPAS_ENABLE_CUDA=ON
cmake --build build-cuda --parallel
./build-cuda/cppmpas_gpu device
```

Set `-DCPPMPAS_OPENMP=ON` for OpenMP on the CPU and `-DCPPMPAS_MPI=ON` to also build `cppmpas_mpi`. With both
`CPPMPAS_MPI` and `CPPMPAS_ENABLE_CUDA`, the build also makes `cppmpas_mpi_gpu`. `CPPMPAS_FP32` (default ON) builds
`cppmpas_fp32`, and `CPPMPAS_FP32_GPU` (default ON) with CUDA builds `cppmpas_fp32_gpu`. With `CPPMPAS_MPI` the
FP32 build also makes `cppmpas_fp32_mpi`, and with CUDA `cppmpas_fp32_mpi_gpu`.
`CMAKE_CUDA_ARCHITECTURES` defaults to `native`.

Run a published MPAS case and compare the output at tolerance 0. [Quick start](docs/QUICKSTART.md)

## What is ported

The table lists representative FP64 cases and [reference archives](docs/REFERENCES.md).
See the [full CPU workflow](docs/VERIFICATION.md#cpu-for-the-120-release) for 1.2 comparisons.
GPU rows describe test scope. See [CUDA results by revision](docs/VERIFICATION.md#cuda-for-the-120-release)
and the [RGCPTHAG cold-start check](docs/VERIFICATION.md#refusals-added-in-12).
[FP32 cases](docs/VERIFICATION.md#fp32) are listed separately.

| Capability | Configuration compared | Case and reference release |
| --- | --- | --- |
| Dynamical core | Split-explicit RK3, scalar transport, horizontal dissipation and wind reconstruction | MW (`mpas842-dbl-mw-001`), RG (`mpas842-dbl-rg-004`) |
| `mesoscale_reference` suite | Standard MPAS suite on real-data forecasts | RG24 (`mpas842-dbl-rg24-001`) |
| `convection_permitting` suite | Standard MPAS suite with reference Thompson tables | RGCP24 (`mpas842-dbl-rgcp24-001`), RGCP120 (`mpas842-dbl-rgcp120-001`) |
| `none` suite | Idealized dynamics, including the Kessler option in SC | MW (`mpas842-dbl-mw-001`), JW (`mpas842-dbl-jw-001`), SC (`mpas842-dbl-sc-001`) |
| WSM6 microphysics | `mp_wsm6` | RG24 (`mpas842-dbl-rg24-001`) |
| Thompson microphysics | `mp_thompson` | RGCP24 (`mpas842-dbl-rgcp24-001`) |
| Aerosol-aware Thompson microphysics | `mp_thompson_aerosols` with RRTMG shortwave aerosol optics (`aer_opt = 3`) | RGTHA (`mpas842-dbl-rgtha-001`), RGTHAG with GOCART aerosols (`mpas842-dbl-rgthag-001`), RGCPTHAG with `convection_permitting` and its restart (`mpas842-dbl-rgcpthag-001`) |
| Aerosol-aware Thompson with `convection_permitting` | `mp_thompson_aerosols` with the MYNN PBL mixing `nc`, `nifa` and `nwfa`, and its restart from 12:10 | RGCPTHA (`mpas842-dbl-rgcptha-001`) |
| Single scheme changes with `convection_permitting` | Kain-Fritsch, Tiedtke, New Tiedtke, Noah-MP, the Thompson cloud fraction or CAM radiation in place of the suite's scheme, each with its restart | RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM (`mpas842-dbl-rgcp*-001`) |
| PBL / surface-layer pairs no suite runs | `convection_permitting` with the YSU PBL and the revised or the original MM5 surface layer; `mesoscale_reference` with the MYNN PBL (and so the MYNN surface layer), each with its restart | RGCPYSU, RGCPYSO, RGMYNN (`mpas842-dbl-rgcpysu-001`, `-rgcpyso-001`, `-rgmynn-001`) |
| Kessler microphysics | `mp_kessler` | SC (`mpas842-dbl-sc-001`) |
| New Tiedtke convection | `cu_ntiedtke` | RG24 (`mpas842-dbl-rg24-001`) |
| Grell–Freitas convection | `cu_grell_freitas` | RGCP24 (`mpas842-dbl-rgcp24-001`) |
| Kain–Fritsch convection | `cu_kain_fritsch`, cells of 240 km or more | RGKF (`mpas842-dbl-rgkf-001`) |
| Original Tiedtke convection | `cu_tiedtke` | RGTDK (`mpas842-dbl-rgtdk-001`) |
| YSU planetary boundary layer | `bl_ysu` | RG24 (`mpas842-dbl-rg24-001`) |
| MYNN planetary boundary layer | `bl_mynn` | RGCP24 (`mpas842-dbl-rgcp24-001`) |
| YSU gravity-wave drag | `bl_ysu_gwdo` | RG24 (`mpas842-dbl-rg24-001`), RGCP24 (`mpas842-dbl-rgcp24-001`) |
| NOAA-GSL UGWP gravity-wave drag | `bl_ugwp_gwdo` (orographic mesoscale, blocking, small-scale and form drag); with `config_ngw_scheme` and `config_ugwp_diags` together, the non-stationary drag and the `diag_ugwp` stream. `mesoscale_reference` only | RGUGWP (`mpas842-dbl-rgugwp-001`), RGNGW (`mpas842-dbl-rgngw-001`) |
| RRTMG longwave radiation | `rrtmg_lw` | RG24 (`mpas842-dbl-rg24-001`), RGCP24 (`mpas842-dbl-rgcp24-001`) |
| RRTMG shortwave radiation | `rrtmg_sw` | RG24 (`mpas842-dbl-rg24-001`), RGCP24 (`mpas842-dbl-rgcp24-001`) |
| CAM longwave and shortwave radiation | `cam_lw` with `cam_sw` | RGCAM (`mpas842-dbl-rgcam-001`) |
| Cloud fraction | `cld_fraction` | RG24 (`mpas842-dbl-rg24-001`), RGCP24 (`mpas842-dbl-rgcp24-001`) |
| Thompson cloud fraction | `cld_fraction_thompson` | RGCFT (`mpas842-dbl-rgcft-001`) |
| Effective radii | `config_microp_re` passes WSM6 or Thompson radii to RRTMG | RGRE (`mpas842-dbl-rgre-001`), RGCPRE (`mpas842-dbl-rgcpre-001`) |
| Revised MM5 surface layer | `sf_monin_obukhov_rev` | RG24 (`mpas842-dbl-rg24-001`) |
| MYNN surface layer | `sf_mynn` | RGCP24 (`mpas842-dbl-rgcp24-001`) |
| MYNN PBL options | `config_mynn_*` sets with `convection_permitting` (each set only whole; `edmf_dd` refused) | RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT, RGMY2 (closure 2.0) (`mpas842-dbl-rgmy*-001`) |
| Original MM5 surface layer | `sf_monin_obukhov` | RGSFC (`mpas842-dbl-rgsfc-001`) |
| Noah land surface | `sf_noah` | RG24 (`mpas842-dbl-rg24-001`), RGCP24 (`mpas842-dbl-rgcp24-001`) |
| Noah-MP land surface | `sf_noahmp` with Registry defaults | RGNMP (`mpas842-dbl-rgnmp-001`) |
| Noah-MP options | the `config_noahmp_iopt_*` values MPAS runs, each case's set only whole (not `runsrf` 8, `runsub` 5) | RGNMA ... RGNMH (`mpas842-dbl-rgnm{ab,cd,ef,gh}-001`) |
| Urban physics | `config_urban_physics = true` with Noah-MP (Registry defaults; MPAS runs no urban canopy model) | RGURB (`mpas842-dbl-rgurb-001`) |
| Surface updates | SST, diurnal SST and deep-soil temperature updates, all three or any one or two of them, with either suite | RGSST (`mpas842-dbl-rgsst-001`), RGCPSST (`mpas842-dbl-rgcpsst-001`), RGSU* / RGCPSU* (`mpas842-dbl-rg{,cp}su{s,d,t,sd,st,dt}-001`) |
| Ocean mixed layer | 1-d ocean mixed layer (`config_oml1d`) with `mesoscale_reference`, with its restart | RGOML (`mpas842-dbl-rgoml-001`) |
| Cloud overlap and small physics options | RRTMG cloud overlap `none`, `random`, `maximum`, `exponential`, `exponential_random`, the latitude-varying decorrelation length, `config_microphysics_top`, `config_greeness_update` (with its restart), each alone with `mesoscale_reference`. RGNMIC checks compatibility with `config_n_microp = 3`, which MPAS 8.4.2 ignores | RGOVL* (`mpas842-dbl-rgovl-001`, `mpas842-dbl-rgove-001`), RGMPT, RGNMIC, RGGRN (`mpas842-dbl-rgmpg-001`) |
| Physics intervals and buckets | Alternate physics intervals and rain and radiation bucket rollover, with either suite: RGOV's whole set or one part of it at RGOV's values (the bucket alarm only with RGOV's bucket sizes) | RGOV (`mpas842-dbl-rgov-001`), RGCPOV (`mpas842-dbl-rgcpov-001`); the parts RGCD*, RGCPCD* (`mpas842-dbl-rgcd{a,b,c,d}-001`, `mpas842-dbl-rgcpcd{a,b,c,d}-001`) |
| Scheme and surface switches | Convection and gravity-wave drag off, `cld_incidence`, albedo and YSU mixing switches, with either suite: RGOFF's whole set or each switch alone (one rank) | RGOFF (`mpas842-dbl-rgoff-001`), RGCPOFF (`mpas842-dbl-rgcpoff-001`); each switch alone RGOS*, RGCPOS* (`mpas842-dbl-rgos{a,b,c}-001`, `mpas842-dbl-rgcpos{a,b,c}-001`) |
| Single schemes off | The longwave radiation, the microphysics or the land surface `off`, each alone with either suite (cold start, one rank; microphysics off requires 10,242 cells and 55 levels, verified on x1.10242; shortwave radiation and PBL off stop MPAS itself and stay refused) | RGXLW, RGXMP, RGXLSM, RGCPXLW, RGCPXMP, RGCPXLSM (`mpas842-dbl-rg{,cp}x*-001`) |
| Global meshes | Quasi-uniform 240 km `x1.10242` and 120 km `x1.40962` | RG24 (`mpas842-dbl-rg24-001`), RG120L (`mpas842-dbl-rg120l-001`) |
| Variable-resolution mesh | 240–48 km `x5.30210` with mesh scaling | RGV48 (`mpas842-dbl-rgv48-001`), RGV48L (`mpas842-dbl-rgv48l-001`) |
| Limited-area mesh | 3,621-cell cut of `x1.40962` with `lbc_in`, cold start, with either suite (each with its own schemes) | RGL (`mpas842-dbl-rgl-001`), RGCPL (`mpas842-dbl-rgcpl-001`) |
| Idealized meshes | Mountain wave, baroclinic wave and supercell | MW (`mpas842-dbl-mw-001`), JW (`mpas842-dbl-jw-001`), SC (`mpas842-dbl-sc-001`) |
| Namelist and output streams | MPAS-generated defaults, with tested changes to time step and start time. History, diagnostics and restart output | RGDEF (`mpas842-dbl-rgdef-001`), RGDT (`mpas842-dbl-rgdt-001`) |
| Clock | A leap-year run across February 29 that ends by `config_stop_time`, and a restart whose start time comes from `restart_timestamp` (`config_start_time = 'file'`); a run past 24 h with a 588 s time step (the physics clock modulo one day) | RGLY (`mpas842-dbl-rgly-001`), RGXT (`mpas842-dbl-rgxt-001`) |
| Year end | Five forecasts and restarts across 2024 into 2025, plus a January 1 overlap case without a restart. See [durations and active effects](docs/VERIFICATION.md#the-year-end) | RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE (`mpas842-dbl-rg*ye-001`), RGOVLELYE (`mpas842-dbl-rgovlelye-001`) |
| Restart | Mountain wave and `mesoscale_reference`, and the single-scheme changes and option sets with a restart reference (the restarts STATUS lists as refused stay refused) | MW (`mpas842-dbl-mw-001`), RGR24 (`mpas842-dbl-rgr24-001`), RGNMP (`mpas842-dbl-rgnmp-001`) |
| Limited-area restart | Restart of RGL and RGCPL from 09:00, between two boundary records (`lbc_in` with `reference_time`) | RGLR (`mpas842-dbl-rglr-001`), RGCPLR (`mpas842-dbl-rgcplr-001`) |
| `convection_permitting` restart | Restart from RGCP24’s 12:10 checkpoint with its options and Thompson tables, and from RGCPRE’s with `config_microp_re = true` | RGCPR (`mpas842-dbl-rgcpr-001`), RGCPRRE (`mpas842-dbl-rgcprre-001`) |
| Incremental analysis update | `config_IAU_option = 'on'` with the default 6 h window, a 12 h forecast and a restart inside the window | RGIAU (`mpas842-dbl-rgiau-001`) |
| LES models | `config_les_model = '3d_smagorinsky'`, and `'prognostic_1.5_order'` with the `tke` scalar, specified surface fluxes and `config_mix_scalars`, on the supercell; restart from the 00:30:03 checkpoint | SCLES (`mpas842-dbl-scles-001`), SCTKE (`mpas842-dbl-sctke-001`) |
| Soundings | `config_sounding_interval` with the stations of `sounding_locations.txt`, text files byte for byte, with `mesoscale_reference` (its own schemes or Kain-Fritsch) and `convection_permitting` and the other options at their defaults | RGSND (`mpas842-dbl-rgsnd-001`), RGKFSND (`mpas842-dbl-rgkfsnd-001`), RGCPSND (`mpas842-dbl-rgcpsnd-001`) |
| Several MPI ranks | `cppmpas_mpi` on 4 ranks: MW, JW and SC, and MW's restart; RG with `mesoscale_reference`, its restart and the single scheme changes with four-rank references; the override sets with either suite; RGCP with `convection_permitting` and its restart; RGL and RGLR; CAM, OML, IAU, the soundings of RGSND and RGCPSND; RGTHAG's GOCART init. Two-rank comparisons (MW, JW, SC, RG, RG24, RGR24). CPU build | RGP2, RGP4 (`mpas842-dbl-rgp{2,4}-001`), RGR24P4 (`mpas842-dbl-rgr24p4-001`), RGCPRP4 (`mpas842-dbl-rgcprp4-001`), RGLRP4 (`mpas842-dbl-rglrp4-001`) and the other MPI archives |
| MPI with CUDA | `cppmpas_mpi_gpu` on 2 or 4 ranks that share one GPU: MW, JW and SC without restart; RG, RG24 and RGR24; RGCP on 4 ranks. See [coverage gaps](docs/VERIFICATION.md#known-gaps) | RGP2, RGP4 (`mpas842-dbl-rgp{2,4}-001`), RGR24P2, RGR24P4 (`mpas842-dbl-rgr24p{2,4}-001`), RGCPP4 (`mpas842-dbl-rgcpp4-001`) |
| GPU suite | One NVIDIA GPU. The suite includes steps, forecasts and restarts, and a sweep with delayed kernel launches | RGTHA (`mpas842-dbl-rgtha-001`), RG24 (`mpas842-dbl-rg24-001`), RGR24 (`mpas842-dbl-rgr24-001`) |

See the [case catalog](docs/STATUS.md) for the exact switches and restart limits of each suite.

## Speed

The [historical FP64 measurements](docs/VERIFICATION.md#speed) identify which runs used the same
machine for MPAS and CPPMPAS. See the [timing report](tools/timing/README.md) for the method.

## Documentation

- [Quick start](docs/QUICKSTART.md) runs the two-hour RG forecast and compares all five NetCDF stream files with MPAS.
- [Case catalog](docs/STATUS.md) lists the results and refused configurations.
- [Reference releases](docs/REFERENCES.md) lists the data, mesh sizes and archive checksums.
- [Verification results](docs/VERIFICATION.md) records the measured runs, the mutation tests and the known gaps.
- [FP32 plan](docs/FP32_PLAN.md) explains how the FP32 build reproduces MPAS single precision, and what is left.
- [Timing report](tools/timing/README.md) gives the timing method and conditions.
- [1.0 scope](docs/ROADMAP_1.0.md) says what 1.0 contained.
- [Changelog](CHANGELOG.md) lists the changes by date.
- [Contributing](CONTRIBUTING.md) covers local tests and the maintainer CI workflow.

## Design

The split-explicit solver preserves the order of edge sums on MPAS’s unstructured Voronoi C-grid. The physics
uses MPAS wrappers and the pinned MMM-physics versions. Shared CPPWRF kernels take MPAS constants where needed,
including gravity of 9.80616 m s⁻². [Shared code ledger](SHARED_WITH_CPPWRF.md)

CPU and CUDA builds use strict floating-point settings. CUDA uses device ports of the reference’s glibc math, in
double and in float, and preserves the reference’s min/max operand order. The FP32 device code makes the float
comparisons that ptxas folded in the integer domain, and `gpu_no_fp_minmax_fp32` checks that no float `min` / `max` instruction is left. The dycore, physics, radiation and diagnostics kernels run on
the GPU. Physics initialization, scalar setup and stream I/O run on the host. CUDA pools managed allocations
and uses a chunked device buffer for column work. On a shared GPU, each rank budgets its cache and
column buffer separately. Total allocations can exceed its share and exhaust device memory.
Where the device supports concurrent managed access, `AsyncRegion` queues kernels on one stream and waits at the
end. [CUDA test coverage](docs/STATUS.md)

## Citation

Cite CPPMPAS using its [concept DOI](https://doi.org/10.5281/zenodo.24886515). Version 1.2.1 is archived as
[10.5281/zenodo.25554967](https://doi.org/10.5281/zenodo.25554967), version 1.2.0 as
[10.5281/zenodo.25444421](https://doi.org/10.5281/zenodo.25444421). See [CITATION.cff](CITATION.cff) for the
citation metadata.

## License

Copyright (C) 2026 Ömer Kaan Yılmaz. Project-owned CPPMPAS code is licensed under GPL-3.0-or-later. See [LICENSE](LICENSE).

CPPMPAS is an independent port. It is not affiliated with or endorsed by NCAR, UCAR or LANS. Third-party notices,
terms and the GPLv3 section 7 additional permission for AER RRTMG and UCAR Noah-MP are in [THIRD_PARTY.md](THIRD_PARTY.md).

Contact omer@cppwrf.org. Use [GitHub Issues](https://github.com/Xassemblianist/CPPMPAS/issues) for questions and bug
reports. See [SECURITY.md](SECURITY.md) for private vulnerability reporting.
