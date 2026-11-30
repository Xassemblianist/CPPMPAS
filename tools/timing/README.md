# Forecast timing

`rg24_timing.sh` times RG24 (mpas842-dbl-rg24-001: 24 h on x1.10242, 240 km, 55 levels, `mesoscale_reference`,
144 steps of 600 s, 48 radiation calls, 19 stream files) with CPPMPAS and with MPAS 8.4.2. It runs one model at a
time and compares every run's outputs with the reference at tolerance 0. `timed.py` measures one run. The header of
the script lists its inputs.

The RG24 measurements use whole-run wall time. Leave `CPPMPAS_TIMERS` unset to reproduce them.
The breakdown comes from the output files' modification times:
- "init" is the time to the first output (reading the init file, the setup, the 00:00 history and diag files).
- "per step" is (last output - first output) / 144. It includes the physics, the radiation and the output
  writes of the 3-hourly files and the 12:10 restart.

MPAS's own timers (log.atmosphere.0000.out, MPAS_NATIVE_TIMERS) give the same split for MPAS.

## First measurement (2026-11-27, main 3ca63da)

Machine: one Colab G4 VM.
- CPU: AMD EPYC 9B45, 24 cores / 48 threads, 176 GB.
- GPU: NVIDIA RTX PRO 6000 Blackwell Server Edition (sm_120), driver 580.82.07.

CPPMPAS build: Release, conda g++ 14.4 (`-O3`), nvcc 13.0.88 (`--fmad=false`), and the 13.1 libcudart that the VM's
loader picks.

MPAS build: as cppmpas-data ci/build.sh builds it, with conda-forge's gfortran 14.2.0, Open MPI 5.0.11, netCDF 4.10.1,
netCDF-Fortran 4.6.4 and PnetCDF 1.14.1. The flags are `-O3 ... -fdefault-real-8 -fdefault-double-8`, with SMIOL. It
runs with the Intel libmvec preload.

Wall times, 3 runs each, in seconds:

| configuration | runs | median | init | per step | outputs vs rg24-001 |
|---|---|---|---|---|---|
| CPPMPAS, GPU | 173.6, 173.6, 173.4 | 173.6 | 4.2 | 1.18 | identical (19 files, 2168 variables) |
| MPAS, 1 rank | 700.8, 704.6, 708.0 | 704.6 | 4.1 | 4.84 | identical |
| MPAS, 24 ranks (1 per core) | 61.1, 61.2, 61.3 | 61.2 | 1.5 | 0.41 | differ from the one-rank run, the same way in all 3 runs |
| MPAS, 48 ranks (2 per core) | 65.1, 65.6, 65.2 | 65.2 | 2.0 | 0.44 | differ from the one-rank run, the same way in all 3 runs |
| CPPMPAS, CPU, 1 thread | 701.1, 700.9, 700.6 | 700.9 | 3.9 | 4.84 | identical |

How the GPU compares, from the medians:
- It is 4.06 times faster than MPAS on one rank.
- MPAS on 24 cores is 2.84 times faster than the GPU.

Caveats:
- This is one VM, and Colab VMs are noisy.
- A 10242-cell mesh is far too small to fill this GPU.
- At `3ca63da`, CPPMPAS synchronized after every kernel launch. This predates asynchronous launches.
- MPAS's partition files are NCAR's (x1.10242.tar.gz), and its multi-rank outputs are not bit-identical to the
  one-rank reference.

## CPPMPAS A100 timing

[case_timing.sh](case_timing.sh) ran 6 h forecasts on x1.40962 with a 720 s time step. RG120 used
`mesoscale_reference` and RGCP120 used `convection_permitting`. Each used its reference streams with history
and diagnostics at 00, 03 and 06 UTC. Per-step dumps and region timers were disabled. All output comparisons
against the reference passed at tolerance 0.

The Release builds used nvcc 13.0, g++ 14.4 and `sm_80`. Each run had exclusive use of one NVIDIA A100-SXM4-40GB
with CUDA runtime 13.0, CUDA driver API 13.1 and driver 590.48.01. These are whole-run wall times in seconds,
including initialization and output. All timed executables were CPPMPAS.

| Case | CPPMPAS commit | Three runs (s) | Mean (s) |
| --- | --- | --- | ---: |
| RG120 | `ab21efb` | 219.18, 219.42, 219.17 | 219.26 |
| RG120 | `c072a36` | 35.33, 33.55, 33.32 | 34.07 |
| RG120 | `6fb43ae` | 32.65, 32.80, 30.12 | 31.86 |
| RGCP120 | `ab21efb` | 256.24, 256.13, 256.22 | 256.20 |
| RGCP120 | `c072a36` | 78.79, 75.85, 75.66 | 76.77 |
| RGCP120 | `6fb43ae` | 88.02, 75.96, 85.76 | 83.25 |

On the same VM, `c072a36` was 6.4× as fast as `ab21efb` on RG120 and 3.3× on RGCP120 by mean wall time.
`6fb43ae` ran on a separate VM with the same GPU model. Relative to `c072a36`, its mean was 6% lower on RG120
and 8% higher on RGCP120. The cause of the RGCP120 spread was not isolated.

## Region timers (CPPMPAS_TIMERS)

`CPPMPAS_TIMERS=1 cppmpas[_gpu] run ...` prints, at the end of the run, a table of wall-clock regions to stderr under
the names of MPAS's own timers (log.atmosphere.0000.out with MPAS_NATIVE_TIMERS): total time, initialize, time
integration, physics driver and its schemes, the dycore routines, microphysics, diagnostic_fields, stream_output
(core/timers.hpp). In the CUDA build the device is waited for at every region boundary when the timers are on, so a
timed run is a little slower than an untimed one; the wall times above come from runs with region timers disabled. The
CPPMPAS scheme regions hold the whole driver (the conversions from and to MPAS's arrays included), MPAS's only the
scheme call. With CPPMPAS_TIMERS disabled, the regions mark NVTX ranges for a profiler (nsys) without adding device waits.
