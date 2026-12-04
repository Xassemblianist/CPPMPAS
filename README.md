# CPPMPAS

CPPMPAS is a C++20 port of MPAS-Atmosphere v8.4.2 in FP64 (`PRECISION=double`). One source tree builds `cppmpas`
for the CPU with optional OpenMP, `cppmpas_mpi` for several MPI ranks on the CPU, and `cppmpas_gpu` for one NVIDIA
GPU. The GPU backend is CUDA. The project is in pre-release development (0.0.1).

`cppmpas run` reads MPAS initial-condition or restart NetCDF files, `namelist.atmosphere`, and `streams.atmosphere`.
It also reads lateral-boundary and surface-update files for the configurations that use them. It accepts CDF-1,
CDF-2 and CDF-5 inputs and writes history, diagnostics and restart streams in CDF-5. A restart checkpoint also
writes `restart_timestamp`.

CPPMPAS follows the same statement-by-statement method as its sister project, CPPWRF, a port of WRF-ARW v4.8.0.
CPPWRF v1.6.1 passed 465 CUDA FP64 checks and 63 CUDA FP32 identity checks on Colab G4, and all 40 CPU CI jobs.
CPPWRF v1.6.0 passed 567 CPU suite checks (519 FP64 and 48 FP32). [CPPWRF verification results](https://github.com/Xassemblianist/CPPWRF#how-it-is-verified)

## Status

- **CPU.** Verified configurations match the pinned single-rank MPAS-Atmosphere v8.4.2 FP64 reference at tolerance 0.
  The reference uses gfortran 14.2 with `-O3 -fdefault-real-8 -fdefault-double-8` on Debian 13 (glibc 2.41).
  Real-data references use the Intel `libmvec` preload for vector `log` and `log10`. At `b4a43b8`, the CPU
  workflow passed all 4,099 CPU tests. [Reference releases](docs/REFERENCES.md)
- **MPI.** `cppmpas_mpi` runs the CPU build on several ranks. The verified runs use 2 and 4 ranks and match MPAS's
  own runs on the same number of ranks at tolerance 0; only 2 and 4 ranks are accepted, and on 2 ranks only the
  configurations the 2-rank references run.
- **CUDA.** At `b4a43b8`, all 2,309 GPU tests passed on one NVIDIA A100-SXM4-40GB (`sm_80`).
  Reference comparisons used tolerance 0. [Verification results](docs/VERIFICATION.md)
- **Scope.** Builds are FP64 only. The CPU build runs on one rank, or on several with MPI. CUDA builds use one
  NVIDIA GPU on one rank. MPI with CUDA, multi-GPU runs and HIP are not yet supported. The startup checks reject
  unported namelist values and enforce scheme restrictions. [Case catalog and configuration limits](docs/STATUS.md)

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

Set `-DCPPMPAS_OPENMP=ON` for OpenMP on the CPU and `-DCPPMPAS_MPI=ON` to also build `cppmpas_mpi`.
`CMAKE_CUDA_ARCHITECTURES` defaults to `native`.

Run a published MPAS case and compare the output at tolerance 0. [Quick start](docs/QUICKSTART.md)

## What is ported

The table gives representative verification cases. Release tags point to the [reference catalog](docs/REFERENCES.md).
At `b4a43b8`, the CPU and CUDA builds both match each case, except the MPI row, which is the CPU build alone.

| Capability | Verified configuration | Case and reference release |
| --- | --- | --- |
| Dynamical core | Split-explicit RK3, scalar transport, horizontal dissipation and wind reconstruction | MW (`mpas842-dbl-mw-001`), RG (`mpas842-dbl-rg-004`) |
| `mesoscale_reference` suite | Standard MPAS suite on real-data forecasts | RG24 (`mpas842-dbl-rg24-001`) |
| `convection_permitting` suite | Standard MPAS suite with reference Thompson tables | RGCP24 (`mpas842-dbl-rgcp24-001`), RGCP120 (`mpas842-dbl-rgcp120-001`) |
| `none` suite | Idealized dynamics, including the Kessler option in SC | MW (`mpas842-dbl-mw-001`), JW (`mpas842-dbl-jw-001`), SC (`mpas842-dbl-sc-001`) |
| WSM6 microphysics | `mp_wsm6` | RG24 (`mpas842-dbl-rg24-001`) |
| Thompson microphysics | `mp_thompson` | RGCP24 (`mpas842-dbl-rgcp24-001`) |
| Aerosol-aware Thompson microphysics | `mp_thompson_aerosols` with RRTMG shortwave aerosol optics (`aer_opt = 3`) | RGTHA (`mpas842-dbl-rgtha-001`), RGTHAG with GOCART aerosols (`mpas842-dbl-rgthag-001`; RGTHAG: CPU match recorded, CUDA checks defined) |
| Aerosol-aware Thompson with `convection_permitting` | `mp_thompson_aerosols` with the MYNN PBL mixing `nc`, `nifa` and `nwfa`, and its restart from 12:10 | RGCPTHA (`mpas842-dbl-rgcptha-001`) |
| Single scheme changes with `convection_permitting` | Kain-Fritsch, Tiedtke, New Tiedtke, Noah-MP, the Thompson cloud fraction or CAM radiation in place of the suite's scheme, each with its restart. CPU match recorded, CUDA checks defined | RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM (`mpas842-dbl-rgcp*-001`) |
| PBL / surface-layer pairs no suite runs | `convection_permitting` with the YSU PBL and the revised or the original MM5 surface layer; `mesoscale_reference` with the MYNN PBL (and so the MYNN surface layer), each with its restart. CPU match recorded, CUDA checks defined | RGCPYSU, RGCPYSO, RGMYNN (`mpas842-dbl-rgcpysu-001`, `-rgcpyso-001`, `-rgmynn-001`) |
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
| Urban physics | `config_urban_physics = true` with Noah-MP (Registry defaults; MPAS runs no urban canopy model). CPU match recorded, CUDA checks defined | RGURB (`mpas842-dbl-rgurb-001`) |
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
| Clock | A leap-year run across February 29 that ends by `config_stop_time`, and a restart whose start time comes from `restart_timestamp` (`config_start_time = 'file'`) | RGLY (`mpas842-dbl-rgly-001`) |
| Restart | Mountain wave and `mesoscale_reference`, including the supported single-scheme overrides | MW (`mpas842-dbl-mw-001`), RGR24 (`mpas842-dbl-rgr24-001`), RGNMP (`mpas842-dbl-rgnmp-001`) |
| Limited-area restart | Restart of RGL and RGCPL from 09:00, between two boundary records (`lbc_in` with `reference_time`) | RGLR (`mpas842-dbl-rglr-001`), RGCPLR (`mpas842-dbl-rgcplr-001`) |
| `convection_permitting` restart | Restart from RGCP24’s 12:10 checkpoint with its options and Thompson tables, and from RGCPRE’s with `config_microp_re = true` | RGCPR (`mpas842-dbl-rgcpr-001`), RGCPRRE (`mpas842-dbl-rgcprre-001`) |
| Incremental analysis update | `config_IAU_option = 'on'` with the default 6 h window, a 12 h forecast and a restart inside the window | RGIAU (`mpas842-dbl-rgiau-001`) |
| LES models | `config_les_model = '3d_smagorinsky'`, and `'prognostic_1.5_order'` with the `tke` scalar, specified surface fluxes and `config_mix_scalars`, on the supercell; restart from the 00:30:03 checkpoint | SCLES (`mpas842-dbl-scles-001`), SCTKE (`mpas842-dbl-sctke-001`) |
| Soundings | `config_sounding_interval` with the stations of `sounding_locations.txt`, text files byte for byte, with `mesoscale_reference` (its own schemes or Kain-Fritsch) and `convection_permitting` and the other options at their defaults. CPU match recorded, CUDA checks defined | RGSND (`mpas842-dbl-rgsnd-001`), RGKFSND (`mpas842-dbl-rgkfsnd-001`), RGCPSND (`mpas842-dbl-rgcpsnd-001`) |
| Several MPI ranks | `cppmpas_mpi` on 2 or 4 ranks: MW, JW and SC, and MW's restart; RG with `mesoscale_reference`, its single scheme changes and restart; the override sets with either suite; RGCP with `convection_permitting` and its restart; RGL and RGLR; CAM, OML, IAU and soundings. CPU build | RGP2, RGP4 (`mpas842-dbl-rgp{2,4}-001`), RGR24P4 (`mpas842-dbl-rgr24p4-001`), RGCPRP4 (`mpas842-dbl-rgcprp4-001`), RGLRP4 (`mpas842-dbl-rglrp4-001`) and the other `*p2` / `*p4` releases |
| GPU status | One NVIDIA GPU. The A100 suite at `b4a43b8` includes steps, forecasts and restarts, and a sweep with delayed kernel launches | RGTHA (`mpas842-dbl-rgtha-001`), RG24 (`mpas842-dbl-rg24-001`), RGR24 (`mpas842-dbl-rgr24-001`) |

The single-scheme overrides are verified one at a time with `mesoscale_reference`. RGSST, RGOV and RGOFF each
verify a complete set of switches, and RGCPSST, RGCPOV and RGCPOFF the same sets with `convection_permitting`. See the [case catalog](docs/STATUS.md) for exact options and restart limits.

## Documentation

- [Quick start](docs/QUICKSTART.md) runs the two-hour RG forecast and compares all five NetCDF stream files with MPAS.
- [Case catalog](docs/STATUS.md) lists the results and refused configurations.
- [Reference releases](docs/REFERENCES.md) lists the data, mesh sizes and archive checksums.
- [Verification results](docs/VERIFICATION.md) and the [timing report](tools/timing/README.md) record the measured runs.
- [Contributing](CONTRIBUTING.md) covers local tests and the maintainer CI workflow.

## Design

The split-explicit solver preserves the order of edge sums on MPAS’s unstructured Voronoi C-grid. The physics
uses MPAS wrappers and the pinned MMM-physics versions. Shared CPPWRF kernels take MPAS constants where needed,
including gravity of 9.80616 m s⁻². [Shared code ledger](SHARED_WITH_CPPWRF.md)

CPU and CUDA builds use strict floating-point settings. CUDA uses device ports of the reference’s glibc math and
preserves the reference’s min/max operand order. The dycore, physics, radiation and diagnostics kernels run on
the GPU. Physics initialization, scalar setup and stream I/O run on the host. CUDA pools managed allocations
and uses a chunked device buffer for column work. Where the device supports concurrent managed access,
`AsyncRegion` queues kernels on one stream and waits at the end. [CUDA test coverage](docs/STATUS.md)

## License

Copyright (C) 2026 Ömer Kaan Yılmaz. Project-owned CPPMPAS code is licensed under GPL-3.0-or-later. See [LICENSE](LICENSE).

CPPMPAS is an independent port. It is not affiliated with or endorsed by NCAR, UCAR or LANS. Third-party notices,
terms and the GPLv3 section 7 additional permission for AER RRTMG and UCAR Noah-MP are in [THIRD_PARTY.md](THIRD_PARTY.md).

Contact omer@cppwrf.org. Use [GitHub Issues](https://github.com/Xassemblianist/CPPMPAS/issues) for questions and bug
reports. See [SECURITY.md](SECURITY.md) for private vulnerability reporting.
