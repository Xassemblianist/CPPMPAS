# CPPMPAS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24886515.svg)](https://doi.org/10.5281/zenodo.24886515)

CPPMPAS is a C++20 port of MPAS-Atmosphere v8.4.2 in FP64 (`PRECISION=double`) and FP32 (`PRECISION=single`). One
source tree builds `cppmpas` for the CPU with optional OpenMP, `cppmpas_mpi` for several MPI ranks on the CPU,
`cppmpas_gpu` for one NVIDIA GPU, and `cppmpas_mpi_gpu` for several ranks on a GPU. The FP32 build makes separate
executables: `cppmpas_fp32` for the CPU, `cppmpas_fp32_gpu` for one GPU and, since 1.2, `cppmpas_fp32_mpi` and
`cppmpas_fp32_mpi_gpu` for several ranks. The GPU backend is CUDA.

This page describes CPPMPAS 1.2.0, candidate `4c9682d6` (TODO(release): the release commit). 1.2.0 adds to 1.1.0
the FP32 build on 2 and 4 MPI ranks and on the variable-resolution mesh, the year end for the configurations of the
year-end references, and refusals before the run of the configurations that 1.1.0 accepted without a reference.
[Changelog](CHANGELOG.md)

`cppmpas run` reads MPAS initial-condition or restart NetCDF files, `namelist.atmosphere`, and `streams.atmosphere`.
It also reads lateral-boundary and surface-update files for the configurations that use them. It accepts CDF-1,
CDF-2 and CDF-5 inputs and writes history, diagnostics and restart streams in CDF-5. A restart checkpoint also
writes `restart_timestamp`.

CPPMPAS follows the same statement-by-statement method as its sister project, CPPWRF, a port of WRF-ARW v4.8.0.
[CPPWRF v1.8.1 release notes](https://github.com/Xassemblianist/CPPWRF/releases/tag/v1.8.1)

## What is claimed

CPPMPAS claims a verification method, not a result: for every verified configuration, its output has **no
unexplained bit of difference from a pinned MPAS executable**. Every compared value is equal at tolerance 0, and
`-0.0` differs from `+0.0`.

The reference recipe is MPAS-Atmosphere v8.4.2's own `gfortran` Makefile target with MPAS's own flags
(`PRECISION=double`: `-O3 -fdefault-real-8 -fdefault-double-8`), built with gfortran 14.2 in a Debian 13 container
(glibc 2.41) whose image and package snapshot are pinned, with nothing tuned. The FP32 reference is the same target
built with `PRECISION=single`. Tolerance 0 is the one test of a port
that needs no judgment, because any tolerance can hide a real error behind the growth of rounding differences.
Because the bits are equal, the port's results for exactly the verified configurations are MPAS's results.

- **One executable per precision, not every build.** The port follows the code that this compiler generated,
  including which loops call the 2-lane (FP32: 4-lane) `libmvec` routines. Another compiler or other flags change MPAS's own bits, and the port
  does not match that build.
- **Two precisions, two executables.** `cppmpas` matches MPAS built with `PRECISION=double`. `cppmpas_fp32`
  matches MPAS built with `PRECISION=single`, MPAS's default. Each is compared with its own reference executable.
  The FP32 build runs fewer configurations than the FP64 build (below).
- **The preload.** Unmodified MPAS gives different results on Intel and AMD CPUs, because glibc's vector `log`
  uses `rcpps`. The real-data references run with an Intel `libmvec` preload that provides the same vector `log`
  and `log10` on either vendor; with it, Intel and AMD runs match. The FP32 references preload Intel's 4-lane `powf`,
  2-lane `log` / `log10` and the rsqrtps / rcpps functions in the same way.
  [Why the preload is part of the reference](docs/STATUS.md)
- **Several ranks.** MPAS's own results depend on the number of ranks and on the partition. The port matches
  MPAS's own run on the same number of ranks and the same partition.

## Status

- **CPU.** The full CPU workflow passed every CPU test, FP64 and FP32, at `982757b7`, the parent of the 1.2.0
  candidate (TODO(release): at the release commit). Every reference comparison uses tolerance 0.
  [Verification results](docs/VERIFICATION.md) · [Reference releases](docs/REFERENCES.md)
- **MPI.** `cppmpas_mpi` and, since 1.2, `cppmpas_fp32_mpi` run the CPU builds on several ranks. The verified runs
  use 2 and 4 ranks and match MPAS's own runs on the same number of ranks at tolerance 0. Only 2 and 4 ranks are accepted, and on 2 ranks only the
  configurations the 2-rank references run, apart from the exceptions under [Limits](#limits). The CPU tests include these.
- **CUDA.** At `eeab4b21`, an earlier commit of the 1.2 line, the full GPU suite passed on one NVIDIA
  A100-SXM4-40GB (`sm_80`), FP64 and FP32, and every FP32 GPU test also on an RTX PRO 6000 Blackwell (`sm_120`).
  TODO(release): the GPU suite of the candidate's code, the year-end cases included.
  [CUDA results](docs/VERIFICATION.md#cuda-at-the-120-candidate)
- **MPI with CUDA.** `cppmpas_mpi_gpu` runs MW, JW and SC (without restart) and RG, RG24 and RGR24 (`mesoscale_reference`
  with its own schemes) on 2 and 4 ranks and RGCP on 4 ranks, with every rank on one GPU, and since 1.2
  `cppmpas_fp32_mpi_gpu` the same cases in FP32. Both passed at `eeab4b21` on one A100-SXM4-40GB.
- **FP32.** On the CPU the FP32 executables are bit-identical to MPAS 8.4.2 `PRECISION=single` at tolerance 0 for MW, JW, SC,
  the LES models, RG and RGCP with their restarts, the single changes, option sets and MYNN sets of both suites, and
  since 1.2 the variable-resolution RGV48 and RGV48L, the year-end cases and the 2- and 4-rank cases of MPAS single's
  N-rank references; the GPU results are under CUDA above. 1.1.0's FP32 GPU tests passed on an L4 (`sm_89`) and an RTX PRO 6000 Blackwell (`sm_120`);
  earlier commits passed on a Tesla T4 (`sm_75`). [FP32 results](docs/VERIFICATION.md#fp32)
- **Mutation tests.** The full CPU sweep on the 1.1.0 code killed every live mutant. Each CPU mutant added for 1.2 (but four retired)
  was killed in its own GitHub run, but no full sweep has run since 1.1.0, and 28 CPU fragments are stale at the
  candidate. [Mutation results](docs/VERIFICATION.md#mutation-tests-at-the-120-candidate)

## Limits

- **Mesh size.** The largest verified meshes are x1.40962 (40,962 cells, 120 km) and x5.30210 (30,210 cells,
  240-48 km). No larger mesh is in the test suite.
- **Ranks.** Only 2 and 4 MPI ranks. A variable-resolution mesh runs on one rank only.
- **GPUs.** One GPU. No run has used several GPUs. HIP is not supported.
- **Combinations.** Scheme and option changes are verified one at a time. The startup checks refuse the
  unverified values and combinations, except two documented kinds: a verified change on another quasi-uniform mesh
  size, and the free clock and time-step options with a verified change. Since 1.2 the further accepted but
  unverified paths that a review at `058745a` listed are refused, apart from open items in the
  [known gaps](docs/VERIFICATION.md#known-gaps). From 1.2, a value
  counts as verified only with a case where it changes the output and a mutant of it that fails (constitution rule 4). [Case catalog and configuration limits](docs/STATUS.md)
- **FP32.** 1, 2 or 4 ranks (`cppmpas_fp32_mpi`, the cases MPAS single ran on those ranks). A variable-resolution mesh
  with mesoscale_reference on one rank; a physics suite only with the owned-cell tails (cells per rank % 4), rank
  counts and level count (55) that the single references run; and no `off` scheme other than the convection, the
  GWDO and the cloud fraction. [FP32 refusals](docs/VERIFICATION.md#fp32)
- **Year end.** A physics run whose dates touch December 14 .. January 17 is accepted only for the configurations of
  the year-end references, on one rank without lateral boundaries. [The year end](docs/VERIFICATION.md#the-year-end)
- **Sandboxed runtimes.** Under a sandboxed container runtime such as gVisor, one managed allocation of 2 GiB or more
  can hang. Set `CPPMPAS_RRTMG_CHUNK=1024` there; the results are unchanged. [Known gaps](docs/VERIFICATION.md#known-gaps)
- **Custom output streams.** MPAS's default streams are verified. Since 1.2 a custom stream that names a field no
  reference compares is refused before the run, except 65 pool fields that 1.1.0 also wrote.
  [Known gaps](docs/VERIFICATION.md#known-gaps)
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

The table gives representative verification cases. Release tags point to the [reference catalog](docs/REFERENCES.md).
The table is the FP64 build. In the full CPU workflow ([runs](docs/VERIFICATION.md#cpu)), the CPU build matches
every case in the table. The CUDA build has GPU tests for every one-rank case in the table except RGXT (and
RGCPTHAG, which it refuses since 1.2); at `eeab4b21` it matched every case it tested, and the year-end cases' GPU
tests have not run yet (TODO(release)). The MPI row is the CPU build, and the MPI with CUDA row lists what
`cppmpas_mpi_gpu` runs. The FP32 cases are listed under [FP32 results](docs/VERIFICATION.md#fp32).

| Capability | Verified configuration | Case and reference release |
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
| Kain–Fritsch convection | `cu_kain_fritsch` | RGKF (`mpas842-dbl-rgkf-001`) |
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
| Surface updates | SST, diurnal SST and deep-soil temperature updates, with either suite | RGSST (`mpas842-dbl-rgsst-001`), RGCPSST (`mpas842-dbl-rgcpsst-001`) |
| Ocean mixed layer | 1-d ocean mixed layer (`config_oml1d`) with `mesoscale_reference`, with its restart | RGOML (`mpas842-dbl-rgoml-001`) |
| Cloud overlap and small physics options | RRTMG cloud overlap `none`, `random`, `maximum`, `exponential`, `exponential_random`, the latitude-varying decorrelation length, `config_microphysics_top`, `config_n_microp`, `config_greeness_update` (with its restart), each alone with `mesoscale_reference` | RGOVL* (`mpas842-dbl-rgovl-001`, `mpas842-dbl-rgove-001`), RGMPT, RGNMIC, RGGRN (`mpas842-dbl-rgmpg-001`) |
| Physics intervals and buckets | Alternate physics intervals and rain and radiation bucket rollover, with either suite | RGOV (`mpas842-dbl-rgov-001`), RGCPOV (`mpas842-dbl-rgcpov-001`) |
| Scheme and surface switches | Convection and gravity-wave drag off, `cld_incidence`, albedo and YSU mixing switches, with either suite | RGOFF (`mpas842-dbl-rgoff-001`), RGCPOFF (`mpas842-dbl-rgcpoff-001`) |
| Single schemes off | The longwave radiation, the microphysics or the land surface `off`, each alone with either suite (cold start, one rank; the microphysics off on x1.10242 only; shortwave radiation and PBL off stop MPAS itself and stay refused) | RGXLW, RGXMP, RGXLSM, RGCPXLW, RGCPXMP, RGCPXLSM (`mpas842-dbl-rg{,cp}x*-001`) |
| Global meshes | Quasi-uniform 240 km `x1.10242` and 120 km `x1.40962` | RG24 (`mpas842-dbl-rg24-001`), RG120L (`mpas842-dbl-rg120l-001`) |
| Variable-resolution mesh | 240–48 km `x5.30210` with mesh scaling | RGV48 (`mpas842-dbl-rgv48-001`), RGV48L (`mpas842-dbl-rgv48l-001`) |
| Limited-area mesh | 3,621-cell cut of `x1.40962` with `lbc_in`, cold start, with either suite (each with its own schemes) | RGL (`mpas842-dbl-rgl-001`), RGCPL (`mpas842-dbl-rgcpl-001`) |
| Idealized meshes | Mountain wave, baroclinic wave and supercell | MW (`mpas842-dbl-mw-001`), JW (`mpas842-dbl-jw-001`), SC (`mpas842-dbl-sc-001`) |
| Namelist and output streams | MPAS-generated defaults, with tested changes to time step and start time. History, diagnostics and restart output | RGDEF (`mpas842-dbl-rgdef-001`), RGDT (`mpas842-dbl-rgdt-001`) |
| Clock | A leap-year run across February 29 that ends by `config_stop_time`, and a restart whose start time comes from `restart_timestamp` (`config_start_time = 'file'`); a run past 24 h with a 588 s time step (the physics clock modulo one day) | RGLY (`mpas842-dbl-rgly-001`), RGXT (`mpas842-dbl-rgxt-001`) |
| Year end | Physics across December 14 .. January 17 (a leap year into a common year): `mesoscale_reference`, `convection_permitting`, Noah-MP's defaults with it, the CAM radiation, the SST and deep-soil updates (the end of a leap year), each with a restart across the year end; the latitude-varying decorrelation length (`exponential`) on January 1. Other configurations are refused in that window | RGYE, RGCPYE, RGCPNMPYE, RGCAMYE, RGSSTYE (`mpas842-dbl-rg*ye-001`), RGOVLELYE (`mpas842-dbl-rgovlelye-001`) |
| Restart | Mountain wave and `mesoscale_reference`, and the single-scheme changes and option sets with a restart reference (the restarts STATUS lists as refused stay refused) | MW (`mpas842-dbl-mw-001`), RGR24 (`mpas842-dbl-rgr24-001`), RGNMP (`mpas842-dbl-rgnmp-001`) |
| Limited-area restart | Restart of RGL and RGCPL from 09:00, between two boundary records (`lbc_in` with `reference_time`) | RGLR (`mpas842-dbl-rglr-001`), RGCPLR (`mpas842-dbl-rgcplr-001`) |
| `convection_permitting` restart | Restart from RGCP24’s 12:10 checkpoint with its options and Thompson tables, and from RGCPRE’s with `config_microp_re = true` | RGCPR (`mpas842-dbl-rgcpr-001`), RGCPRRE (`mpas842-dbl-rgcprre-001`) |
| Incremental analysis update | `config_IAU_option = 'on'` with the default 6 h window, a 12 h forecast and a restart inside the window | RGIAU (`mpas842-dbl-rgiau-001`) |
| LES models | `config_les_model = '3d_smagorinsky'`, and `'prognostic_1.5_order'` with the `tke` scalar, specified surface fluxes and `config_mix_scalars`, on the supercell; restart from the 00:30:03 checkpoint | SCLES (`mpas842-dbl-scles-001`), SCTKE (`mpas842-dbl-sctke-001`) |
| Soundings | `config_sounding_interval` with the stations of `sounding_locations.txt`, text files byte for byte, with `mesoscale_reference` (its own schemes or Kain-Fritsch) and `convection_permitting` and the other options at their defaults | RGSND (`mpas842-dbl-rgsnd-001`), RGKFSND (`mpas842-dbl-rgkfsnd-001`), RGCPSND (`mpas842-dbl-rgcpsnd-001`) |
| Several MPI ranks | `cppmpas_mpi` on 4 ranks: MW, JW and SC, and MW's restart; RG with `mesoscale_reference`, its restart and the single scheme changes not verified on one rank only; the override sets with either suite; RGCP with `convection_permitting` and its restart; RGL and RGLR; CAM, OML, IAU, the soundings of RGSND and RGCPSND; RGTHAG's GOCART init. On 2 ranks only what the 2-rank references run (MW, JW, SC, RG, RG24, RGR24). CPU build | RGP2, RGP4 (`mpas842-dbl-rgp{2,4}-001`), RGR24P4 (`mpas842-dbl-rgr24p4-001`), RGCPRP4 (`mpas842-dbl-rgcprp4-001`), RGLRP4 (`mpas842-dbl-rglrp4-001`) and the other `*p2` / `*p4` releases |
| MPI with CUDA | `cppmpas_mpi_gpu` on 2 or 4 ranks that share one GPU: MW, JW and SC without restart; RG, RG24 and RGR24; RGCP on 4 ranks. Every other several-rank configuration is refused there, except the open items of the [accepted-path review](docs/VERIFICATION.md#known-gaps) | RGP2, RGP4 (`mpas842-dbl-rgp{2,4}-001`), RGR24P2, RGR24P4 (`mpas842-dbl-rgr24p{2,4}-001`), RGCPP4 (`mpas842-dbl-rgcpp4-001`) |
| GPU suite | One NVIDIA GPU. The suite includes steps, forecasts and restarts, and a sweep with delayed kernel launches | RGTHA (`mpas842-dbl-rgtha-001`), RG24 (`mpas842-dbl-rg24-001`), RGR24 (`mpas842-dbl-rgr24-001`) |

The single-scheme overrides are verified one at a time with `mesoscale_reference`. RGSST, RGOV and RGOFF each
verify a complete set of switches, and RGCPSST, RGCPOV and RGCPOFF the same sets with `convection_permitting`. See the [case catalog](docs/STATUS.md) for exact options and restart limits.

## Speed

Correctness has priority, and the timing record is small. All timings are FP64. The one measurement with MPAS and CPPMPAS on the same
machine is RG24 on the 10,242-cell mesh at `3ca63da`, on a VM with 24 CPU cores and one NVIDIA RTX PRO 6000
Blackwell. There the GPU was 4.06 times as fast as MPAS on one rank, and MPAS on 24 ranks was 2.84 times as fast as
the GPU. On the 40,962-cell mesh only CPPMPAS was timed on one A100, so no MPAS comparison is given for it.
[Speed measurements and their conditions](docs/VERIFICATION.md#speed) · [Timing report](tools/timing/README.md)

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
and uses a chunked device buffer for column work. Ranks that share a GPU each keep to their share of its memory.
Where the device supports concurrent managed access, `AsyncRegion` queues kernels on one stream and waits at the
end. [CUDA test coverage](docs/STATUS.md)

## Citation

Cite CPPMPAS with its concept DOI, which covers every version: [10.5281/zenodo.24886515](https://doi.org/10.5281/zenodo.24886515) (1.0.1: [10.5281/zenodo.24886516](https://doi.org/10.5281/zenodo.24886516); 1.1.0 and 1.2.0: on the Zenodo record of the concept DOI). The citation metadata are in [CITATION.cff](CITATION.cff).

## License

Copyright (C) 2026 Ömer Kaan Yılmaz. Project-owned CPPMPAS code is licensed under GPL-3.0-or-later. See [LICENSE](LICENSE).

CPPMPAS is an independent port. It is not affiliated with or endorsed by NCAR, UCAR or LANS. Third-party notices,
terms and the GPLv3 section 7 additional permission for AER RRTMG and UCAR Noah-MP are in [THIRD_PARTY.md](THIRD_PARTY.md).

Contact omer@cppwrf.org. Use [GitHub Issues](https://github.com/Xassemblianist/CPPMPAS/issues) for questions and bug
reports. See [SECURITY.md](SECURITY.md) for private vulnerability reporting.
