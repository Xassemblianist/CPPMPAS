# FP32: bit identity with MPAS-Atmosphere 8.4.2 PRECISION=single

The target: CPPMPAS's FP32 build gives the same bits as MPAS-Atmosphere 8.4.2 built with
`make gfortran CORE=atmosphere PRECISION=single` (the MPAS default), on the CPU and on CUDA, at tolerance 0, as the
FP64 build does for PRECISION=double (CONSTITUTION.md). This file is the plan and its state.

## What MPAS single precision is

- `RKIND = selected_real_kind(6)` (mpas_kind_types.F:24-28) and no `-fdefault-real-8 -fdefault-double-8`: every
  `real(kind=RKIND)` and every default `real` is binary32, and so is every literal without a kind suffix and every
  `real()` / `**` / intrinsic on them. The dycore (core_atmosphere/dynamics), mpas_atm_core.F, the operators and
  init_atmosphere's case routines have no `R8KIND`, no `d0` literal and no `dble()`: they are binary32 throughout.
- What stays binary64: `R8KIND` (the timers, mpas_atm_core.F:69, 652-655; the timekeeping's own integer/fraction
  arithmetic), `double precision` declarations (Thompson: 56 of them, mp_radar), CAM radiation (`r8 = R8KIND`,
  module_ra_cam_support.F:10), UGWP's `kind_phys8`. UGWP's `kind_phys` is RKIND (binary32). RRTMG's `kind_rb` is
  `kind(1.0)` (binary32). WRF physics written with `real` is binary32, as in WRF real\*4.
- Constants: `mpas_constants.F` parameters are folded by gfortran in binary32, one correctly rounded operation per
  node; pi from `acos(-1.)` / `2.*asin(1.)` is the float nearest pi (0x1.921fb6p+1).
- Namelist reals are read by libgfortran into binary32 with strtof (one rounding); real attributes are written as
  NC_FLOAT (checked in mpas842-sgl-mw-001: `sphere_radius = 6371229.f`, `config_dt = 6.f`).
- I/O: every real field is NC_FLOAT (`Time` too); a double variable of an input file (grid.nc, the GFS-derived
  files) is read and rounded to the nearest float (mpas_io.F:1933-1948).
- libm (objdump of the asset `mpas-8.4.2-single-7be24aab...`, `nm -D`): the scalar float functions acosf, asinf,
  atanf, atan2f, cosf, sinf, sincosf, erff, expf, logf, log10f, powf, tanf, tanhf (glibc 2.41: the FMA variants of
  expf / logf / powf / sinf / cosf on AVX2+FMA CPUs, CORE-MATH's correctly rounded code for the others); the 4-lane
  SSE4 libmvec functions `_ZGVbN4v_{expf,logf,sinf,cosf,atanf}` and `_ZGVbN4vv_powf`; and, from the binary64 parts,
  atan, cos, exp, log, log10, pow and `_ZGVbN2v_{cos,exp,log,log10}`, `_ZGVbN2vv_pow`. init_atmosphere also calls
  `_ZGVbN2v_acos` and `_ZGVbN2v_sin`.
- Vectorised loops: gfortran -O3 (SSE2, no -march) vectorises float loops 4 lanes wide. The same loops that call
  libmvec in the double build call the 4-lane functions in the single build (the call-site tables of both assets
  match routine by routine), with up to 3 scalar remainder iterations instead of 1. The vector path's guards differ
  per loop and between the precisions: e.g. atm_init_coupled_diagnostics vectorises its exner loop only for
  nVertLevels >= 33 in single precision (nVertLevels >= 3 in double), atm_recover_large_step_variables for
  nVertLevels >= 4. Each lane rule is read from the single executable, site by site.
- `_ZGVbN4vv_powf` (like the double log / log10, and acos / asin / tan) starts from `rcpps`, whose bits differ
  between Intel and AMD. The single references preload CPPWRF's Intel versions (cppmpas-data `ci/mvec_intel_r4`,
  CPPWRF 492d33c9 tests/phys/libmvec_intel.cpp), so AMD and Intel runners give the same references, and CPPMPAS's
  4-lane powf is Intel's (core/libmvec_f4.hpp, Intel rcpps table).

## How CPPMPAS builds it

- `real` is a build choice (src/core/precision.hpp): `CPPMPAS_SINGLE_PRECISION` makes it `float`. CMake option
  `CPPMPAS_FP32` (default ON) builds the library `cppmpas_fp32` and the executable `cppmpas_fp32` from the same
  sources beside the FP64 ones, which are unchanged; `CPPMPAS_SINGLE_PRECISION=ON` builds the main targets in FP32
  instead (no tests). With the CUDA backend, `CPPMPAS_FP32_GPU` (default ON) also builds `cppmpas_fp32_cuda` and the
  executable `cppmpas_fp32_gpu` (FP32 on CUDA, below); `CPPMPAS_SINGLE_PRECISION` with CUDA makes `cppmpas_gpu` float.
- Literals: every floating literal of the dycore, operator and I/O code is `real(c)` (an identity in FP64); a
  decimal whose double is a float rounding midpoint would round twice (CPPWRF tools/fp32_double_rounding.py checks
  for it). The FP32 compile of these sources has no `-Wdouble-promotion` / `-Wfloat-conversion` hit outside the
  intended ones (namelist defaults, pi).
- libm: src/core/libm.hpp's float overloads call CPPWRF's glibc 2.41 float ports (core/glibc_mathf.hpp, CPPWRF
  492d33c9) and one lane of libmvec's 4-lane functions (core/libmvec_f4.hpp); `libm::mvec_lane(i, n)` is the
  4-lane (FP32) or 2-lane (FP64) rule, and a site's extra guard (e.g. nVertLevels >= 33) is written there. The FP32
  executable defines the C float functions with the ports (core/glibc_mathf_host.cpp), so nothing depends on the
  host's libm.
- I/O: `kNcReal` (NC_FLOAT in FP32), `NcFile::get_real` / `put_float` / `put_att_real`; the reader takes double
  input variables in FP32 and rounds them as MPAS does; namelist and Registry-default reals go through
  `c_strtoreal` (strtof in FP32).
- Refusals: the FP32 build refuses every configuration the single references do not verify
  (atm_dycore.cpp check_dycore_supported: the physics suites, LES, LBCs, the IAU; SC's Kessler is verified);
  the physics code compiles in FP32 but is unverified, and UGWP, Kain-Fritsch tables and CAM's r8 copies throw.

## FP32 on CUDA

`cppmpas_fp32_gpu` is the CUDA build of the same sources with real = float: the same kernels, launches and order as
`cppmpas_gpu`, and the CUDA build's arithmetic flags (`--fmad=false --ftz=false --prec-div=true --prec-sqrt=true`, no
fast math), so every float addition, multiplication, division and square root is the CPU FP32 build's IEEE operation.
The device computes MPAS's float libm calls with the CPU FP32 build's functions: core/libm.hpp's float overloads call
glibc 2.41's float ports (core/glibc_mathf.hpp: expf, logf, powf, sinf, cosf as libm's FMA variants with their fused
multiply-adds as fma(), the CORE-MATH functions) and one lane of libmvec's 4-lane float functions (core/libmvec_f4.hpp,
Intel's rcpps in powf, the masked lanes through the scalar ports), with the same lane rule `libm::mvec_lane` (kLanes =
4). These headers are CPPWRF's, whose CUDA FP32 identity build proved them on the device against the host for every
float input (CPPWRF docs/FP32_IDENTITY.md). The float selections are core/minmax.hpp's setp + selp. The host code of
`cppmpas_fp32_gpu` defines the C library's float functions with the same ports (core/glibc_mathf_host.cpp), as
`cppmpas_fp32` does.

Checks (tests/fp32.cmake, label gpu): `gpu_libm_fp32` (every float wrapper and the lane rule on the device against the
host: special values, 2^22 float bit patterns, pairs for powf / atan2f), `gpu_no_fp_minmax_fp32` (no min / max
instruction in the FP32 device code) and `gpu_no_approx_fp32` (no approximate PTX instruction, so no CUDA math
function), and MW, JW and SC on the GPU as on the CPU: `gpu_dycore_fp32_<case>_mpas_compare` / `_vs_cpu` (ten steps
against mpas842-sgl-* and against the CPU FP32 run), `gpu_initdump_fp32_<case>_all` / `_vs_cpu`, and (label long) the
forecasts' history and restart files and the restart runs (`gpu_dycore_fp32_*_all`).

## Order of cases and effort (one worker; honest estimates)

| Phase | Content | Effort |
| --- | --- | --- |
| 1 | this plan; references MW, JW, SC (AMD + Intel) and one RG single; build switch; MW, JW, SC on the CPU (steps, forecast, restart); CI cases | 3-5 days |
| 2 | RG (mesoscale_reference): WSM6, New Tiedtke, YSU, GWDO, revised MM5 surface layer, Noah, RRTMG LW/SW, the MPAS physics interface and drivers in float; reuse CPPWRF's verified FP32 kernels where MPAS's code is WRF's; every vectorised physics loop's 4-lane rule | 1.5-2.5 weeks |
| 3 | convection_permitting (Thompson with its double precision parts, Grell-Freitas, MYNN) and the single scheme changes (KF, Tiedtke, Noah-MP, CAM with its r8 parts, UGWP, OML, sounding, isobaric / convective diagnostics), restarts, IAU, LBCs, LES, multi-rank | 2-4 weeks |
| 4 | CUDA FP32 identity: the same kernels in float with --fmad=false, glibc's float ports and the 4-lane lanes on the device (CPPWRF has both), the float min / max selections; GPU proof of every FP32 case | 1-2 weeks plus GPU time |

Bottlenecks: each vectorised loop's lane rule and guard must be read from the single executable (they are not the
double build's); physics init tables folded by gfortran in binary32 (CPPWRF's experience: Thompson, WSM6, MYNN
constants); the remaining compile-only physics paths. FP32 breadth equal to FP64's is not reachable by 2026-12-20.

## State

Verified on the CPU at tolerance 0 (tests/fp32.cmake): MW (mpas842-sgl-mw-001: steps 0-10, initdump, the 1 h
forecast's history and restart files, the restart run), JW (mpas842-sgl-jw-002: steps, initdump, 24 h forecast)
and SC with Kessler (mpas842-sgl-sc-002: steps, initdump, 30 min forecast, restart run). AMD and Intel references
are identical (refcompare). mpas842-sgl-rg-001 / -002 (RG, mesoscale_reference) exist for phase 2. Lane rules read
from the single executable so far: atm_recover_large_step_variables, atm_init_coupled_diagnostics,
atm_initialize_deformation_weights (sphere path), Kessler's sedimentation and production loops (n >= 4).
CUDA: `cppmpas_fp32_gpu` compiles (nvcc, sm_75) and its GPU tests for MW, JW and SC are defined (above); the GPU run
that proves them is pending.
